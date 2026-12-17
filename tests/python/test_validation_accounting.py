"""The validation suite must report a check it could not run as a failure, never omit it.

Covers the verdict logic of tests/validation (spectral regimes and benchmark
convergence scans), not the physics those suites measure.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from report import validation_section  # noqa: E402
from validation.benchmark.benchmark_suite import (  # noqa: E402
    ComponentTiming,
    ComprehensiveBenchmark,
    ConfigResult,
    DimensionConvergence,
)
from validation.regression import run_regression  # noqa: E402
from validation.run_validation import check_benchmark_results, check_regression_results  # noqa: E402

N_SEGMENTS = 19  # 5 regimes x 4 segments, minus the unresolved nu_c-nu_m gap of regime V


class _BrokenModel:
    def details(self, *_args):
        raise RuntimeError("injected failure")


def _spectrum_run(tmp_path):
    runner = run_regression.RegressionRunner(output_dir=tmp_path)
    runner.run_spectrum_shapes()
    tests = runner.results["tests"]
    return tests, [t["name"] for t in tests if not t["passed"]], check_regression_results(runner.save_results())


def test_healthy_spectrum_run_passes(tmp_path):
    """An undisturbed run records all 19 spectral segments and passes."""
    tests, failed, (ok, _) = _spectrum_run(tmp_path)
    assert (len(tests), failed, ok) == (N_SEGMENTS, [], True)


def test_crashed_regime_fails_the_verdict(tmp_path, monkeypatch):
    """A regime that raises keeps its four segments in the count, as failures carrying the error text."""
    real_create_model = run_regression.create_model

    def create_model(medium, **overrides):
        is_regime_one = overrides["n_ism"] == 0.1
        return _BrokenModel() if is_regime_one else real_create_model(medium, **overrides)

    monkeypatch.setattr(run_regression, "create_model", create_model)
    tests, failed, (ok, message) = _spectrum_run(tmp_path)

    assert len(tests) == N_SEGMENTS
    assert failed == ["Regime I: below_nu_a", "Regime I: nu_a_to_nu_m",
                      "Regime I: nu_m_to_nu_c", "Regime I: above_nu_c"]
    assert not ok
    assert "injected failure" in message


def test_unexpectedly_unresolved_segment_fails_the_verdict(tmp_path, monkeypatch):
    """A segment that loses its frequency range is a failure unless its regime declares it unresolved."""
    real_segment_range = run_regression._segment_range

    def segment_range(seg_name, *breaks):
        return (None, None) if seg_name == "above_nu_c" else real_segment_range(seg_name, *breaks)

    monkeypatch.setattr(run_regression, "_segment_range", segment_range)
    tests, failed, (ok, _) = _spectrum_run(tmp_path)

    assert len(tests) == N_SEGMENTS
    assert failed == ["Regime I: above_nu_c", "Regime II: above_nu_c"]
    assert not ok


def test_report_renders_a_segment_without_a_slope(tmp_path, monkeypatch):
    """A segment whose fit returned NaN is counted as a failure in the HTML report, which still renders."""
    real_fit = run_regression.fit_powerlaw
    fits = []

    def fit_first_as_nan(x, y):
        fits.append(x)
        return float("nan") if len(fits) == 1 else real_fit(x, y)

    runner = run_regression.RegressionRunner(output_dir=tmp_path)
    monkeypatch.setattr(run_regression, "fit_powerlaw", fit_first_as_nan)
    runner.run_spectrum_shapes()
    monkeypatch.undo()
    runner._collect_viz()

    html, n_pass, n_fail = validation_section(runner.save_results())
    assert (n_pass, n_fail) == (N_SEGMENTS - 1, 1)
    assert "below_nu_a: not measured" in html


def _convergence(dimension, values, error=1e-3):
    n = len(values)
    return DimensionConvergence(dimension=dimension, values=values, times_ms=[1.0] * n,
                                errors_by_band={"Radio": [1e-3] * n, "X-ray": [error] * n},
                                mean_errors_by_band={"Radio": [1e-3] * n, "X-ray": [error] * n})


def _config(jet, **convergence):
    return ConfigResult(jet_type=jet, medium="ISM", radiation="synchrotron", theta_obs=0.0, theta_obs_ratio=0.0,
                        spreading=False, timing=ComponentTiming(flux_single_ms=1.0, total_ms=1.0), **convergence)


def _scanned_config(jet, phi_error=1e-3):
    return _config(jet, phi_convergence=_convergence("phi", [0.1, 0.15], phi_error),
                   theta_convergence=_convergence("theta", [0.25, 0.5]),
                   t_convergence=_convergence("t", [5, 10]))


def _benchmark_verdict(tmp_path, configs, **save_kwargs):
    bench = ComprehensiveBenchmark()
    bench.results = configs
    path = tmp_path / "bench.json"
    bench.save_results(str(path), **save_kwargs)
    return check_benchmark_results(path)


def test_healthy_benchmark_passes(tmp_path):
    """Configurations whose scans all converged pass."""
    ok, _ = _benchmark_verdict(tmp_path, [_scanned_config("tophat"), _scanned_config("gaussian")])
    assert ok


def test_config_without_convergence_fails_the_verdict(tmp_path):
    """A configuration whose worker crashed or timed out has no scans and fails, even beside a healthy one."""
    ok, message = _benchmark_verdict(tmp_path, [_scanned_config("tophat"), _config("gaussian")])
    assert not ok
    assert "gaussian/ISM/synchrotron" in message


def test_unmeasured_band_fails_the_verdict(tmp_path):
    """A band with no finite error at the fiducial resolution fails and is named, instead of counting as zero error."""
    ok, message = _benchmark_verdict(tmp_path, [_scanned_config("tophat", phi_error=float("nan"))])
    assert not ok
    assert "X-ray" in message


def test_timing_only_benchmark_passes(tmp_path):
    """A --fast run has no scans by design and passes."""
    ok, _ = _benchmark_verdict(tmp_path, [_config("tophat")], timing_only=True)
    assert ok
