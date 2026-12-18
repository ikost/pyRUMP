"""Goodness of fit and uncertainties after a fit (:mod:`pyrump.fit.uncertainty`).

The uncertainties are checked the only way that means anything: against the
actual scatter of fitted values over many Poisson realisations of the same
measurement. A full RBS simulation is far too slow for hundreds of fits, so
these use a toy model of two spectra that depend on both parameters -- the
shape of PERT's RBS+PIXE fit, where a thickness fitted to RBS also moves the
PIXE spectrum and a composition fitted to PIXE also moves RBS.
"""

from __future__ import annotations

import warnings
from types import SimpleNamespace

import numpy as np
import pytest

from pyrump.fit.lm import fit
from pyrump.fit.parameters import FitInputs, Parameter
from pyrump.fit.uncertainty import (
    AT_BOUND,
    DEGENERATE,
    UNCONSTRAINED,
    Spectrum,
    Uncertainties,
    analyse,
    goodness_of_fit,
    propagate,
    runs_test,
)
from pyrump.fit.windows import Window, WindowSet

CHANNELS = np.arange(100, dtype=float)
TRUTH = {"t": 2000.0, "c": 1.0}


def _gauss(mu, sigma):
    g = np.exp(-0.5 * ((CHANNELS - mu) / sigma) ** 2)
    return g / g.sum()


def first(inp: FitInputs) -> np.ndarray:
    """The 'RBS' spectrum: a peak whose area is t and whose width grows with c."""
    s = inp.sample
    return s.t * _gauss(50.0, 5.0 + 2.0 * s.c) + 10.0


def second(inp: FitInputs) -> np.ndarray:
    """The 'PIXE' spectrum: a line whose area is c * t / 2."""
    s = inp.sample
    return 0.5 * s.c * s.t * _gauss(30.0, 4.0) + 5.0


def _attr(name, lower=-np.inf, upper=np.inf):
    return Parameter(
        name,
        lambda inp: getattr(inp.sample, name),
        lambda inp, v: setattr(inp.sample, name, v),
        lower=lower, upper=upper,
    )


def _inputs(**values) -> FitInputs:
    start = dict(TRUTH, **values)
    return FitInputs(sample=SimpleNamespace(**start), beam=None, geometry=None,
                     calibration=None, measurement=None)


def _quiet_fit(*args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return fit(*args, max_iterations=50, **kwargs)


# --------------------------------------------------------------- goodness


def test_runs_test_counts_runs_and_expectation():
    runs, expected, z = runs_test(np.array([1.0, 2.0, -1.0, -3.0, 0.0, 4.0]))
    assert runs == 3                        # + + | - - | +  (the zero is skipped)
    assert expected == pytest.approx(2 * 3 * 2 / 5 + 1)
    assert np.isfinite(z)


def test_runs_test_of_one_sign_has_no_expectation():
    runs, expected, z = runs_test(np.ones(10))
    assert runs == 1 and np.isnan(expected) and np.isnan(z)


def test_a_correct_model_fits_to_counting_statistics():
    rng = np.random.default_rng(1)
    theory = first(_inputs())
    data = rng.poisson(theory).astype(float)
    g = goodness_of_fit(data, theory)
    assert g.reduced == pytest.approx(1.0, abs=0.3)
    assert g.p_value > 0.01
    assert abs(g.runs_z) < 3
    assert g.scale == pytest.approx(np.sqrt(max(1.0, g.reduced)))


def test_runs_test_tells_a_misfit_from_extra_noise():
    """Two fits with the same chi-square/dof of ~3. In one the model is
    right and the data carry three times the Poisson variance; in the other
    the data are Poisson and the model's slope is off -- a stopping-power
    error, say. Chi-square cannot tell them apart; the runs test can."""
    rng = np.random.default_rng(2)
    x = np.linspace(-1.0, 1.0, 400)
    truth = np.full(400, 2000.0)

    noisy = truth + rng.normal(0.0, np.sqrt(3.0 * truth))
    extra_noise = goodness_of_fit(noisy, truth)

    data = rng.poisson(truth).astype(float)
    misfit = goodness_of_fit(data, truth * (1.0 + 0.055 * x))

    assert extra_noise.reduced == pytest.approx(misfit.reduced, rel=0.25)
    assert extra_noise.reduced > 2.5
    assert abs(extra_noise.runs_z) < 3
    assert misfit.runs_z < -6
    assert misfit.runs_p < 1e-6


def test_runs_test_ignores_an_almost_empty_tail():
    """A right model whose window runs into a tail predicting under one
    count a channel: the zeros measured there are all positive residuals,
    one long run, which must not read as a misfit."""
    rng = np.random.default_rng(4)
    theory = np.r_[np.full(200, 500.0), np.full(200, 0.3)]
    data = rng.poisson(theory).astype(float)
    g = goodness_of_fit(data, theory)
    assert abs(g.runs_z) < 3
    assert g.runs_expected < 110      # only the 200 channels with counts


def test_r_factor():
    data = np.array([100.0, 100.0, 100.0, 100.0])
    theory = np.array([110.0, 90.0, 100.0, 100.0])
    assert goodness_of_fit(data, theory).r_factor == pytest.approx(20 / 400)


def test_per_window_chi_square_adds_up():
    rng = np.random.default_rng(3)
    theory = first(_inputs())
    data = rng.poisson(theory).astype(float)
    windows = WindowSet(error=[Window(20, 44), Window(45, 80)])
    g = goodness_of_fit(data, theory, windows, n_parameters=2)
    assert [(w.low, w.high, w.n_channels) for w in g.windows] == [(20, 44, 25), (45, 80, 36)]
    assert sum(w.chi_square for w in g.windows) == pytest.approx(g.chi_square)
    assert g.dof == 61 - 2


def test_channels_without_predicted_counts_leave_the_dof():
    """RUMP counts them in its dof though they add nothing; this does not."""
    data = np.full(10, 5.0)
    theory = np.r_[np.full(6, 5.0), np.zeros(4)]
    g = goodness_of_fit(data, theory, n_parameters=1)
    assert g.n_used == 6 and g.n_invalid == 4 and g.dof == 5


def test_normalisation_window_scales_the_data_first():
    theory = first(_inputs())
    g = goodness_of_fit(theory * 1.3, theory, WindowSet(normalisation=Window(0, 99)))
    assert g.normalisation == pytest.approx(1 / 1.3)
    assert g.chi_square == pytest.approx(0.0, abs=1e-9)


# ----------------------------------------------------------- uncertainties


def _staged_fit(data1, data2, inputs, parameters):
    """PERT's RBS+PIXE scheme: each parameter fitted to its own spectrum,
    alternated until neither moves."""
    t, c = parameters
    for _ in range(30):
        before = (inputs.sample.t, inputs.sample.c)
        _quiet_fit(second, data2, inputs, [c])
        _quiet_fit(first, data1, inputs, [t])
        after = (inputs.sample.t, inputs.sample.c)
        if all(abs(a - b) <= 1e-7 * max(1.0, abs(a)) for a, b in zip(after, before)):
            break
    return inputs


def test_single_spectrum_uncertainties_match_the_scatter():
    """Both parameters fitted to the first spectrum: the predicted sigmas and
    correlation match the spread over 300 realisations."""
    rng = np.random.default_rng(10)
    truth = first(_inputs())
    t, c = _attr("t", lower=0.0), _attr("c", lower=0.0)
    found, predicted = [], []
    for _ in range(300):
        data = rng.poisson(truth).astype(float)
        inputs = _inputs(t=1800.0, c=1.2)
        result = _quiet_fit(first, data, inputs, [t, c])
        found.append([result.parameters["t"], result.parameters["c"]])
        predicted.append([result.uncertainties["t"], result.uncertainties["c"]])
    found, predicted = np.array(found), np.array(predicted)
    spread = found.std(axis=0, ddof=1)
    assert spread == pytest.approx(predicted.mean(axis=0), rel=0.12)
    # and the pulls are unit normal
    pulls = (found - [TRUTH["t"], TRUTH["c"]]) / predicted
    assert np.abs(pulls.mean(axis=0)).max() < 0.2
    assert pulls.std(axis=0) == pytest.approx([1.0, 1.0], rel=0.12)


def test_staged_fit_uncertainties_match_the_scatter():
    """t fitted to the first spectrum, c to the second, alternated: the
    sandwich covariance matches the spread -- including the correlation the
    coupling between the spectra puts in."""
    rng = np.random.default_rng(11)
    truth1, truth2 = first(_inputs()), second(_inputs())
    t, c = _attr("t", lower=0.0), _attr("c", lower=0.0)
    found = []
    for _ in range(200):
        data1 = rng.poisson(truth1).astype(float)
        data2 = rng.poisson(truth2).astype(float)
        inputs = _staged_fit(data1, data2, _inputs(t=1800.0, c=1.2), [t, c])
        found.append([inputs.sample.t, inputs.sample.c])
    found = np.array(found)

    # the prediction at the truth, from noiseless data
    result = analyse(
        [Spectrum(first, truth1, WindowSet(), [0]), Spectrum(second, truth2, WindowSet(), [1])],
        _inputs(), [t, c],
    )
    assert result.sigma == pytest.approx(found.std(axis=0, ddof=1), rel=0.12)
    rho = np.corrcoef(found.T)[0, 1]
    assert result.correlation[0, 1] == pytest.approx(rho, abs=0.1)
    assert abs(rho) > 0.3, "the test is only meaningful with real coupling"


def test_fit_reports_what_analyse_finds_at_its_solution():
    rng = np.random.default_rng(12)
    data = rng.poisson(first(_inputs())).astype(float)
    t, c = _attr("t", lower=0.0), _attr("c", lower=0.0)
    inputs = _inputs(t=1800.0, c=1.2)
    result = _quiet_fit(first, data, inputs, [t, c])
    after = analyse([Spectrum(first, data, WindowSet(), [0, 1])], inputs, [t, c])
    assert [result.uncertainties["t"], result.uncertainties["c"]] == pytest.approx(after.sigma)
    assert result.goodness.reduced == pytest.approx(after.goodness[0].reduced)
    assert result.correlation == pytest.approx(after.correlation)


def test_the_step_does_not_matter_for_a_smooth_model():
    """Central differences over a smooth model: 0.3 % and 0.01 % agree."""
    rng = np.random.default_rng(16)
    data = rng.poisson(first(_inputs())).astype(float)
    t, c = _attr("t", lower=0.0), _attr("c", lower=0.0)
    spectra = [Spectrum(first, data, WindowSet(), [0, 1])]
    coarse = analyse(spectra, _inputs(), [t, c])
    fine = analyse(spectra, _inputs(), [t, c], derivative_step=1e-4)
    assert coarse.sigma == pytest.approx(fine.sigma, rel=1e-3)


def test_a_poor_fit_inflates_the_uncertainties():
    """Data with twice the Poisson variance: chi-square/dof ~2, and the
    sigmas grow by its square root."""
    rng = np.random.default_rng(13)
    truth = first(_inputs())
    data = np.clip(truth + rng.normal(0, np.sqrt(2 * truth)), 0, None).round()
    t, c = _attr("t", lower=0.0), _attr("c", lower=0.0)
    spectra = [Spectrum(first, data, WindowSet(), [0, 1])]
    inflated = analyse(spectra, _inputs(), [t, c])
    plain = analyse(spectra, _inputs(), [t, c], inflate=False)
    g = inflated.goodness[0]
    assert g.reduced > 1.4
    assert inflated.sigma == pytest.approx(plain.sigma * g.scale, rel=1e-9)


def test_a_good_fit_never_deflates_them():
    truth = first(_inputs())
    t, c = _attr("t", lower=0.0), _attr("c", lower=0.0)
    spectra = [Spectrum(first, truth, WindowSet(), [0, 1])]    # chi-square 0
    inflated = analyse(spectra, _inputs(), [t, c])
    plain = analyse(spectra, _inputs(), [t, c], inflate=False)
    assert inflated.sigma == pytest.approx(plain.sigma, rel=1e-12)


def test_a_parameter_at_its_bound_has_no_uncertainty():
    data = first(_inputs())
    t, c = _attr("t", lower=0.0), _attr("c", lower=1.0)     # c sits on its bound
    result = analyse([Spectrum(first, data, WindowSet(), [0, 1])], _inputs(), [t, c])
    assert result.status == ["", AT_BOUND]
    assert np.isfinite(result.sigma[0]) and np.isnan(result.sigma[1])
    assert result.covariance[1, 1] == 0.0


def test_fit_reports_a_parameter_left_at_its_bound():
    rng = np.random.default_rng(14)
    data = rng.poisson(first(_inputs())).astype(float)
    t, c = _attr("t", lower=0.0), _attr("c", lower=1.5)     # truth 1.0 is out of range
    result = _quiet_fit(first, data, _inputs(c=1.6), [t, c])
    assert result.at_bound == ["c"]
    assert "c" not in result.uncertainties and result.uncertainties["t"] > 0


def test_a_parameter_the_spectrum_ignores_is_unconstrained():
    data = first(_inputs())
    t, c = _attr("t", lower=0.0), _attr("c", lower=0.0)
    # c fitted to the second spectrum, which is not in the analysis's data at
    # all -- model it as a spectrum that never changes
    flat = Spectrum(lambda inp: np.full(100, 50.0), np.full(100, 50.0), WindowSet(), [1])
    result = analyse([Spectrum(first, data, WindowSet(), [0]), flat], _inputs(), [t, c])
    assert result.status == ["", UNCONSTRAINED]


def test_degenerate_parameters_get_no_uncertainty():
    """t and an exact duplicate of it: only their sum is measured."""
    data = first(_inputs())
    t = _attr("t", lower=0.0)
    u = Parameter("u", lambda inp: getattr(inp.sample, "u", 0.0),
                  lambda inp, v: setattr(inp.sample, "u", v))

    def model(inp):
        return (inp.sample.t + getattr(inp.sample, "u", 0.0)) * _gauss(50.0, 7.0) + 10.0

    inputs = _inputs()
    inputs.sample.u = 0.0
    result = analyse([Spectrum(model, data, WindowSet(), [0, 1])], inputs, [t, u])
    assert result.status == [DEGENERATE, DEGENERATE]


def test_analyse_leaves_the_inputs_as_it_found_them():
    inputs = _inputs(t=1234.5, c=0.75)
    t, c = _attr("t"), _attr("c")
    analyse([Spectrum(first, first(_inputs()), WindowSet(), [0, 1])], inputs, [t, c])
    assert (inputs.sample.t, inputs.sample.c) == (1234.5, 0.75)


def test_every_parameter_must_belong_to_a_spectrum():
    with pytest.raises(ValueError, match="not fitted to any spectrum: c"):
        analyse([Spectrum(first, first(_inputs()), WindowSet(), [0])], _inputs(),
                [_attr("t"), _attr("c")])


def test_combined_goodness_counts_every_parameter_once():
    rng = np.random.default_rng(15)
    data1 = rng.poisson(first(_inputs())).astype(float)
    data2 = rng.poisson(second(_inputs())).astype(float)
    result = analyse(
        [Spectrum(first, data1, WindowSet(), [0]), Spectrum(second, data2, WindowSet(), [1])],
        _inputs(), [_attr("t"), _attr("c")],
    )
    total, dof, p = result.combined()
    assert total == pytest.approx(sum(g.chi_square for g in result.goodness))
    assert dof == 200 - 2
    assert 0.0 <= p <= 1.0


# ------------------------------------------------------------- propagation


def _result(covariance, status=None) -> Uncertainties:
    p = covariance.shape[0]
    return Uncertainties(
        names=[f"x{i}" for i in range(p)], values=np.zeros(p),
        sigma=np.sqrt(np.diag(covariance)), status=status or [""] * p,
        covariance=covariance, correlation=np.eye(p), goodness=[],
    )


def test_propagation_uses_the_correlations():
    covariance = np.array([[4.0, -3.0], [-3.0, 9.0]])
    inputs = _inputs(t=10.0, c=20.0)
    params = [_attr("t"), _attr("c")]
    value, sigma = propagate(_result(covariance), params, inputs,
                             lambda inp: inp.sample.t + inp.sample.c)
    assert value == 30.0
    assert sigma == pytest.approx(np.sqrt(4 + 9 - 6))


def test_propagation_of_an_atomic_fraction():
    """f = t / (t + c): the textbook result for a ratio."""
    covariance = np.diag([0.04, 0.09])
    inputs = _inputs(t=3.0, c=1.0)
    params = [_attr("t"), _attr("c")]
    value, sigma = propagate(_result(covariance), params, inputs,
                             lambda inp: inp.sample.t / (inp.sample.t + inp.sample.c))
    total = 4.0
    expected = np.sqrt((1.0 / total**2) ** 2 * 0.04 + (3.0 / total**2) ** 2 * 0.09)
    assert value == 0.75
    assert sigma == pytest.approx(expected, rel=1e-6)


def test_propagation_holds_a_parameter_without_uncertainty_fixed():
    covariance = np.array([[4.0, 0.0], [0.0, 0.0]])
    inputs = _inputs(t=10.0, c=20.0)
    params = [_attr("t"), _attr("c")]
    _, sigma = propagate(_result(covariance, ["", AT_BOUND]), params, inputs,
                         lambda inp: inp.sample.t + inp.sample.c)
    assert sigma == pytest.approx(2.0)
    assert (inputs.sample.t, inputs.sample.c) == (10.0, 20.0)
