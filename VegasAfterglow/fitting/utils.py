"""Utility functions and classes for afterglow model fitting."""

import logging
import math
import os
import types
from concurrent.futures import ThreadPoolExecutor
from typing import Callable, List, Optional

import bilby
import numpy as np
from bilby.core.sampler.emcee import Emcee as _BilbyEmcee

from ..types import ModelParams, ParamDef, Scale
from ..VegasAfterglowC import Magnetar
from .config import JETS, LATEX_LABELS, MEDIA

logger = logging.getLogger(__name__)

# Patch bilby to accept 'moves' kwarg for emcee sampler
_BilbyEmcee.default_kwargs["moves"] = None


class ThreadPoolWithClose(ThreadPoolExecutor):
    def close(self):
        self.shutdown(wait=True)

    def join(self):
        pass


# --- Argument validation and failure reporting ---


def _check_choice(value, registry, kind: str) -> None:
    """Accept a registered name or a callable factory; reject anything else up front."""
    if callable(value):
        return
    if not isinstance(value, str):
        raise TypeError(
            f"{kind} must be a name {sorted(registry)} or a callable factory "
            f"(ModelParams -> {kind} object), got {type(value).__name__}."
        )
    if value not in registry:
        raise ValueError(
            f"Unknown {kind} type {value!r}; choose from {sorted(registry)} "
            f"or pass a callable factory."
        )


_reported_failures: set = set()


def _warn_once_per_fit(reason: str, where: str = "") -> None:
    """Log the first few distinct failures of a fit; the sampler itself sees -inf."""
    if reason not in _reported_failures and len(_reported_failures) < 5:
        _reported_failures.add(reason)
        logger.warning(
            "Likelihood evaluation failed (treated as -inf): %s%s", reason, where
        )


def _report_failed_evaluation(exc: Exception) -> None:
    _warn_once_per_fit(f"{type(exc).__name__}: {exc}")


def _report_non_finite_chi2(chi2: float, labels, theta) -> None:
    point = ", ".join(f"{name}={value:.6g}" for name, value in zip(labels, theta))
    _warn_once_per_fit(f"non-finite chi2 ({chi2})", f" at {point}")


# --- Default Jet/Medium Factories ---


def _default_jet_factory(fitter):
    """Build a jet factory from fitter's jet type string."""

    def factory(params: ModelParams):
        jet_type = fitter.jet
        if jet_type not in JETS:
            raise ValueError(f"Unknown jet type: {jet_type}")

        spec = JETS[jet_type]
        kwargs = {name: getattr(params, name) for name in spec.params}
        kwargs.update(spec.fixed_kwargs)

        kwargs["spreading"] = fitter.spreading
        kwargs["duration"] = params.tau if hasattr(params, "tau") else 1.0

        if spec.supports_magnetar:
            kwargs["magnetar"] = (
                Magnetar(L0=params.L0, t0=params.t0, q=params.q)
                if fitter.magnetar
                else None
            )

        return spec.constructor(**kwargs)

    return factory


def _default_medium_factory(fitter):
    """Build a medium factory from fitter's medium type string."""

    def factory(params: ModelParams):
        if fitter.medium not in MEDIA:
            raise ValueError(f"Unknown medium type: {fitter.medium}")

        spec = MEDIA[fitter.medium]
        kwargs = {name: getattr(params, name) for name in spec.params}
        return spec.constructor(**kwargs)

    return factory


# --- Helper Functions ---


def get_optimal_nwalkers(ndim: int, ncpu: Optional[int] = None) -> int:
    """Default emcee walker count: at least max(4 * ndim, min(8 * ncpu, 64)),
    rounded up to a multiple of 2 * ncpu so each half-ensemble move fills the
    likelihood thread pool with several evaluation waves (smoothing the batch
    barrier over walker-to-walker cost spread). The 64 cap keeps large-core
    machines at the pool-filling minimum; tune ``nwalkers`` explicitly there.
    """
    if ncpu is None:
        ncpu = os.cpu_count() or 1

    math_floor = max(4 * ndim, min(8 * ncpu, 64))
    align_unit = 2 * ncpu
    return math.ceil(math_floor / align_unit) * align_unit


def get_optimal_queue_size(ncpu, nlive) -> int:
    """Compute optimal queue_size for dynesty based on hardware and sampling parameters."""
    optimal = min(2 * ncpu, int(nlive * 0.15))
    return max(ncpu, (optimal // ncpu) * ncpu)


def _param_label(pd: ParamDef) -> str:
    """Sampler-space label for a parameter: ``log10_<name>`` for LOG scale, else ``<name>``."""
    return f"log10_{pd.name}" if pd.scale is Scale.log else pd.name


def _get_latex_label(param_def: ParamDef) -> str:
    """Generate LaTeX label for parameter (with log10 wrapper if needed)."""
    base_latex = LATEX_LABELS.get(param_def.name, param_def.name)
    if param_def.scale is Scale.log:
        return rf"$\log_{{10}}({base_latex.strip('$')})$"
    return rf"${base_latex.strip('$')}$"


def _build_transformer(param_defs: List[ParamDef]) -> Callable:
    """Build a parameter transformer from sampler array to parameter namespace.

    Standard ModelParams fields get their defaults; ParamDef values override them.
    Custom parameters (e.g., r_scale) are also supported.
    """
    defaults = vars(ModelParams())

    free_mappings = []  # (name, is_log)
    fixed_values = []  # (name, value)
    for pd in param_defs:
        if pd.scale is Scale.fixed:
            val = pd.initial if pd.initial is not None else pd.lower
            fixed_values.append((pd.name, val))
        else:
            free_mappings.append((pd.name, pd.scale is Scale.log))

    def transformer(theta):
        params = types.SimpleNamespace(**defaults)
        for name, val in fixed_values:
            setattr(params, name, val)
        for i, (name, is_log) in enumerate(free_mappings):
            setattr(params, name, 10 ** theta[i] if is_log else theta[i])
        return params

    return transformer


# --- Bilby Likelihood ---


class AfterglowLikelihood(bilby.Likelihood):
    """Bilby-compatible likelihood using Model directly."""

    __slots__ = (
        "parameters",
        "param_keys",
        "_fitter",
        "_theta",
        "_transformer",
        "_log_likelihood_fn",
    )

    def __init__(
        self,
        fitter,
        param_defs: List[ParamDef],
        log_likelihood_fn,
        transformer,
    ):
        param_keys = tuple(
            _param_label(pd) for pd in param_defs if pd.scale is not Scale.fixed
        )
        super().__init__(parameters={key: None for key in param_keys})
        self.param_keys = param_keys
        self._fitter = fitter
        self._theta = np.empty(len(param_keys), dtype=np.float64)
        self._log_likelihood_fn = log_likelihood_fn
        self._transformer = transformer

    def __getstate__(self):
        return {k: getattr(self, k) for k in self.__slots__}

    def __setstate__(self, state):
        for k, v in state.items():
            setattr(self, k, v)

    def log_likelihood(self, parameters=None) -> float:
        if parameters is not None:
            self.parameters.update(parameters)
        for i, key in enumerate(self.param_keys):
            self._theta[i] = self.parameters[key]

        try:
            params = self._transformer(self._theta)
            chi2 = self._fitter._evaluate(params)
            if not np.isfinite(chi2):
                _report_non_finite_chi2(chi2, self.param_keys, self._theta)
                return -np.inf
            return self._log_likelihood_fn(chi2)
        except Exception as exc:
            _report_failed_evaluation(exc)
            return -np.inf
