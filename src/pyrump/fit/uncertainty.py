r"""Goodness of fit and parameter uncertainties, once a fit has converged.

The fit itself (:mod:`.lm`) only has to *find* the minimum. This module says
how good that minimum is and how well it pins each parameter, and it does
both for a fit spread over several spectra -- PERT's RBS and PIXE stages --
as well as for one.

Goodness of fit
---------------

Four numbers per spectrum, each answering a different question:

* **chi-square per degree of freedom**, the Baker-Cousins Poisson deviance of
  :mod:`.objective`. Near 1, the model explains the data to counting
  statistics. Unlike RUMP's ``chisqr$`` (which :func:`.objective.chi_square`
  keeps), the degrees of freedom leave out channels with no predicted counts:
  those contribute nothing to the sum, so counting them pulls the value down.
* **the p-value**, P(chi-square >= observed) for that many degrees of
  freedom. High-statistics RBS almost always gives ~0: with 10^5 counts in a
  peak, a 1 % stopping-power error is already many sigma.
* **the R-factor**, sum|n - t| / sum n. It does not grow with the counts, so
  it compares spectra taken with different doses, which chi-square does not.
* **the runs test** on the signs of the residuals (Wald-Wolfowitz), over
  the channels predicting at least :data:`RUNS_MIN_COUNTS` counts. It
  says *why* chi-square is high. A systematic misfit -- an edge in the wrong
  place, a missing layer, a stopping power off -- leaves long stretches of
  one sign: far fewer runs than chance gives, a large negative z. Noise
  larger than Poisson (data that are not raw counts, pile-up, a spectrum
  summed from several runs with drift) raises chi-square just as much but
  leaves the signs random, z near 0. It is no more sensitive than
  chi-square to a small misfit; its value is telling these two apart.

Uncertainties
-------------

Linearise each spectrum's residuals about the solution, :math:`r_s(\theta)
\approx r_s + J_s\,\delta\theta`, with the Jacobian taken by central
differences over *every* fitted parameter. For one spectrum fitted by
least squares the covariance is the familiar :math:`(J^TJ)^{-1}`.

PERT's RBS+PIXE fit is not one least-squares problem: each parameter is fitted
to its own spectrum, and the two fits are alternated until neither moves.
What converges is the solution of the stationarity conditions
:math:`g_s = J_{s,s}^T r_s = 0`, one per spectrum, where :math:`J_{s,s}` holds
the columns of the parameters fitted to spectrum *s*. Its covariance is the
M-estimator *sandwich*

.. math::
    C = A^{-1} B A^{-T}, \qquad
    A_{s\cdot} = J_{s,s}^T J_s, \qquad
    B = \operatorname{diag}_s\!\left(\phi_s\, J_{s,s}^T J_{s,s}\right)

-- :math:`A` is how each condition moves with every parameter (a thickness
fitted to RBS also shifts the PIXE spectrum), :math:`B` the covariance of the
conditions themselves, block diagonal because the spectra are independent
measurements. With one spectrum it reduces to :math:`\phi(J^TJ)^{-1}`. It also
covers SINGLE mode: one parameter at a time, cycled to convergence, reaches
the same stationary point as all at once, so its uncertainties are the joint
ones, correlations included -- not the conditional ones a single-parameter
Jacobian would give.

:math:`\phi_s = \max(1, \chi^2_s/\nu_s)` inflates a spectrum's errors when
the model does not fit it to counting statistics (the PDG's scale factor):
the misfit is then evidence of something the model leaves out, and the
counting errors alone would claim more precision than the fit has. It never
deflates them below counting statistics.

What the uncertainties leave out: everything that is held fixed. Stopping
powers (typically 3-5 %), the solid angle and the charge, the detector's
calibration if not fitted -- all enter as systematic errors, usually larger
than these for thicknesses.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

import numpy as np
from scipy.stats import chi2 as _chi2_distribution
from scipy.stats import norm as _normal

from .objective import chi_square
from .parameters import FitInputs, Parameter, pack, unpack
from .windows import Window, WindowSet

#: Relative numerical-derivative step for the uncertainties: 0.3 %, not the
#: 1 % the fit steps with (RUMP's, pert.c:98). 1 % finds the minimum well
#: enough, but it is too coarse for the curvature there: 1 % of a gain of
#: 1.6 keV/ch moves an edge at channel 1000 by 16 keV, about the detector
#: resolution, and on the MnPt example halves the offset's and the gain's
#: uncertainties and their correlation (-0.90 for -0.98). From 0.3 % down to
#: 0.1 % every uncertainty there agrees within 2 %; by 0.01 % the
#: simulation's own discretisation starts to show.
DEFAULT_DERIVATIVE_STEP = 0.003

#: A parameter this close to a bound (relative to max(1, |value|)) is held
#: there by the bound, not by the data: it gets no uncertainty.
BOUND_TOLERANCE = 1e-6

#: Above this condition number of the correlation-scaled normal matrix, the
#: parameters are degenerate -- some combination of them the data do not
#: constrain -- and no uncertainty is meaningful. Exact degeneracy does not
#: give infinity here: the central differences of two parameters that enter
#: identically still differ slightly, which caps the condition number near
#: 1e11-1e12. 1e10 is a correlation within ~1e-10 of +-1; anything less
#: degenerate gets its (large) uncertainty and shows up as a strong
#: correlation instead.
DEGENERATE_CONDITION = 1e10

#: |correlation| above which a pair of parameters is reported as trading off.
STRONG_CORRELATION = 0.9

#: The runs test looks only at channels predicting at least this many
#: counts. It needs the chance of a positive residual to be about the same
#: from channel to channel, and below a few counts it is not: a channel
#: predicting 0.5 counts mostly measures 0, a positive residual, so the
#: empty tail of a spectrum is one long run of them, which reads as a
#: misfit that isn't there.
RUNS_MIN_COUNTS = 10.0

#: Why a parameter has no uncertainty.
AT_BOUND = "at bound"
UNCONSTRAINED = "unconstrained"
DEGENERATE = "degenerate"


# --------------------------------------------------------------- goodness


@dataclass(slots=True)
class WindowChi:
    """Chi-square over one error window."""

    low: int
    high: int
    chi_square: float
    n_channels: int
    """Channels in the window with predicted counts."""

    @property
    def per_channel(self) -> float:
        return self.chi_square / self.n_channels if self.n_channels else float("nan")


@dataclass(slots=True)
class GoodnessOfFit:
    """How well one spectrum is fitted, over its error windows."""

    chi_square: float
    dof: int
    n_used: int
    """Windowed channels with predicted counts -- what chi-square sums over."""
    n_invalid: int
    """Windowed channels the model predicts no counts in."""
    n_parameters: int
    p_value: float
    r_factor: float
    """sum|n - t| / sum n over the windows, as a fraction."""
    runs: int
    """Runs of one sign in the residuals, over the channels predicting at
    least :data:`RUNS_MIN_COUNTS` counts."""
    runs_expected: float
    """Runs a fit with only random errors would give; NaN if all one sign."""
    runs_z: float
    """``(runs - expected) / sd``: large and negative for a systematic misfit."""
    windows: list[WindowChi] = field(default_factory=list)
    normalisation: float = 1.0
    """The data scale the normalisation window chose, if any."""

    @property
    def reduced(self) -> float:
        return self.chi_square / self.dof

    @property
    def scale(self) -> float:
        """The factor that inflates this spectrum's uncertainties:
        sqrt(max(1, chi-square / dof))."""
        return float(np.sqrt(max(1.0, self.reduced)))

    @property
    def runs_p(self) -> float:
        """One-sided P(this few runs or fewer) if the residuals were random."""
        if not np.isfinite(self.runs_z):
            return float("nan")
        return float(_normal.cdf(self.runs_z))


def p_value(chi_square_total: float, dof: int) -> float:
    """P(chi-square >= ``chi_square_total``) with ``dof`` degrees of freedom."""
    return float(_chi2_distribution.sf(chi_square_total, max(dof, 1)))


def runs_test(residuals: np.ndarray) -> tuple[int, float, float]:
    """Wald-Wolfowitz runs test on the signs of ``residuals``.

    Returns ``(runs, expected, z)``. Zero residuals are skipped. With every
    residual of one sign there is nothing to compare, and ``expected`` and
    ``z`` are NaN.
    """
    signs = np.sign(np.asarray(residuals, dtype=np.float64))
    signs = signs[signs != 0]
    if signs.size == 0:
        return 0, float("nan"), float("nan")
    runs = int(1 + np.count_nonzero(signs[1:] != signs[:-1]))
    n_plus = int(np.count_nonzero(signs > 0))
    n_minus = signs.size - n_plus
    if n_plus == 0 or n_minus == 0:
        return runs, float("nan"), float("nan")
    n = n_plus + n_minus
    expected = 2.0 * n_plus * n_minus / n + 1.0
    variance = (expected - 1.0) * (expected - 2.0) / (n - 1.0)
    z = (runs - expected) / np.sqrt(variance) if variance > 0 else float("nan")
    return runs, float(expected), float(z)


def _prepared(data, theory, windows: WindowSet):
    """Data and theory cut to a common length, with the normalisation scale
    applied to the data, and the window mask -- exactly what the fit sees."""
    data = np.asarray(data, dtype=np.float64)
    theory = np.asarray(theory, dtype=np.float64)
    n = min(data.size, theory.size)
    data, theory = data[:n], theory[:n]
    scale = windows.normalisation_factor(data, theory)
    return data * scale, theory, windows.mask(n), scale


def goodness_of_fit(
    data: np.ndarray, theory: np.ndarray, windows: WindowSet | None = None,
    n_parameters: int = 0,
) -> GoodnessOfFit:
    """Goodness of fit of ``theory`` to ``data`` over the error windows."""
    windows = windows or WindowSet()
    observed, expected, mask, scale = _prepared(data, theory, windows)
    summary = chi_square(observed, expected, valid=mask)
    valid = mask & (expected > 0.0)
    n_used = int(np.count_nonzero(valid))
    dof = max(n_used - n_parameters, 1)

    counts = float(np.sum(observed[valid]))
    r_factor = (
        float(np.sum(np.abs(observed[valid] - expected[valid]))) / counts
        if counts > 0 else float("nan")
    )
    runs, runs_expected, runs_z = runs_test(
        summary.residuals[valid & (expected >= RUNS_MIN_COUNTS)]
    )

    per_window = []
    spans = windows.error or [Window(0, observed.size - 1)]
    for window in spans:
        inside = window.mask(observed.size) & valid
        per_window.append(WindowChi(
            window.low, window.high,
            float(np.sum(summary.residuals[inside] ** 2)),
            int(np.count_nonzero(inside)),
        ))

    return GoodnessOfFit(
        chi_square=summary.total,
        dof=dof,
        n_used=n_used,
        n_invalid=summary.n_invalid,
        n_parameters=n_parameters,
        p_value=p_value(summary.total, dof),
        r_factor=r_factor,
        runs=runs,
        runs_expected=runs_expected,
        runs_z=runs_z,
        windows=per_window,
        normalisation=scale,
    )


# ----------------------------------------------------------- uncertainties


@dataclass(slots=True)
class Spectrum:
    """One measured spectrum in the error analysis, and the parameters
    fitted to it."""

    simulate: Callable[[FitInputs], np.ndarray]
    data: np.ndarray
    windows: WindowSet
    fitted: list[int]
    """Indices into the analysis's parameter list of the parameters fitted
    to this spectrum. Every parameter is fitted to exactly one spectrum."""
    label: str = ""


@dataclass(slots=True)
class Uncertainties:
    """The outcome of :func:`analyse`."""

    names: list[str]
    values: np.ndarray
    sigma: np.ndarray
    """One standard deviation, inflated by each spectrum's scale factor; NaN
    where ``status`` says why there is none."""
    status: list[str]
    """Empty for a parameter with an uncertainty, else :data:`AT_BOUND`,
    :data:`UNCONSTRAINED` or :data:`DEGENERATE`."""
    covariance: np.ndarray
    """Over all parameters, zero in the rows and columns of one without an
    uncertainty -- so propagating through it treats such a parameter as
    fixed."""
    correlation: np.ndarray
    """NaN in the rows and columns of a parameter without an uncertainty."""
    goodness: list[GoodnessOfFit]
    """One per spectrum, in the order given."""
    n_evaluations: int = 0

    @property
    def free(self) -> np.ndarray:
        return np.array([not s for s in self.status], dtype=bool)

    def strongly_correlated(
        self, threshold: float = STRONG_CORRELATION,
    ) -> list[tuple[int, int, float]]:
        """Pairs ``(i, j, rho)`` with ``|rho| > threshold``, strongest first."""
        pairs = []
        for i in range(len(self.names)):
            for j in range(i + 1, len(self.names)):
                rho = self.correlation[i, j]
                if np.isfinite(rho) and abs(rho) > threshold:
                    pairs.append((i, j, float(rho)))
        return sorted(pairs, key=lambda pair: -abs(pair[2]))

    def combined(self) -> tuple[float, int, float]:
        """``(chi_square, dof, p_value)`` over every spectrum together."""
        total = sum(g.chi_square for g in self.goodness)
        dof = max(sum(g.n_used for g in self.goodness) - len(self.names), 1)
        return total, dof, p_value(total, dof)


def _residuals(spectrum: Spectrum, theory: np.ndarray) -> np.ndarray:
    """The fit's own residual vector over the windows (see :func:`.lm.fit`),
    zero where the model predicts nothing."""
    observed, expected, mask, _ = _prepared(spectrum.data, theory, spectrum.windows)
    return chi_square(observed, expected, valid=mask).residuals[mask]


def is_at_bound(parameter: Parameter, value: float) -> bool:
    tolerance = BOUND_TOLERANCE * max(1.0, abs(value))
    return (value - parameter.lower <= tolerance) or (parameter.upper - value <= tolerance)


def _step(parameter: Parameter, value: float, relative: float) -> float:
    """The derivative step: the parameter's own absolute step, else
    ``relative`` of max(1, |value|) -- scipy's convention, as in the fit."""
    return parameter.step if parameter.step else relative * max(1.0, abs(value))


def sandwich(
    jacobians: list[np.ndarray], fitted: list[list[int]], scales: list[float],
) -> np.ndarray:
    """``A^-1 B A^-T`` (module docstring) over the parameters in ``fitted``.

    ``jacobians[s]`` is spectrum *s*'s residual Jacobian over all ``p``
    parameters; ``fitted[s]`` the parameters fitted to it; ``scales[s]`` its
    variance factor phi. Raises :class:`numpy.linalg.LinAlgError` if the
    normal matrix is singular or too ill conditioned to invert.
    """
    p = jacobians[0].shape[1]
    a = np.zeros((p, p))
    b = np.zeros((p, p))
    for jac, own, phi in zip(jacobians, fitted, scales):
        if not own:
            continue
        columns = jac[:, own]
        a[own, :] = columns.T @ jac
        b[np.ix_(own, own)] = phi * (columns.T @ columns)

    # Condition after scaling to unit diagonal: a raw thickness in 1e15
    # at/cm^2 next to a gain in keV/ch makes any matrix look ill conditioned.
    diagonal = np.abs(np.diag(a))
    if np.any(diagonal == 0):
        raise np.linalg.LinAlgError("a parameter has no effect on its spectrum")
    d = 1.0 / np.sqrt(diagonal)
    scaled = a * np.outer(d, d)
    if not np.all(np.isfinite(scaled)) or np.linalg.cond(scaled) > DEGENERATE_CONDITION:
        raise np.linalg.LinAlgError("the parameters are degenerate")
    left = np.linalg.solve(scaled, b * np.outer(d, d))            # A'^-1 B'
    covariance = np.linalg.solve(scaled, left.T).T                # A'^-1 B' A'^-T
    covariance = covariance * np.outer(d, d)
    return 0.5 * (covariance + covariance.T)


def analyse(
    spectra: list[Spectrum],
    inputs: FitInputs,
    parameters: list[Parameter],
    *,
    derivative_step: float = DEFAULT_DERIVATIVE_STEP,
    inflate: bool = True,
    progress: Callable[[int], None] | None = None,
) -> Uncertainties:
    """Goodness of fit and uncertainties at the values ``inputs`` holds.

    Costs one simulation of each spectrum, plus two per free parameter
    (one for a parameter whose central step would cross a bound). ``inputs``
    is left as it was given. ``progress``, if given, is called after each
    simulation with the count so far.
    """
    p = len(parameters)
    owner = [-1] * p
    for s, spectrum in enumerate(spectra):
        for i in spectrum.fitted:
            owner[i] = s
    if any(o < 0 for o in owner):
        missing = [parameters[i].name for i in range(p) if owner[i] < 0]
        raise ValueError(f"not fitted to any spectrum: {', '.join(missing)}")

    x0 = pack(parameters, inputs)
    evaluations = 0

    def simulate_all() -> list[np.ndarray]:
        nonlocal evaluations
        out = []
        for spectrum in spectra:
            out.append(np.asarray(spectrum.simulate(inputs), dtype=np.float64))
            evaluations += 1
            if progress is not None:
                progress(evaluations)
        return out

    base = simulate_all()
    goodness = [
        goodness_of_fit(spectrum.data, theory, spectrum.windows, len(spectrum.fitted))
        for spectrum, theory in zip(spectra, base)
    ]
    residuals0 = [_residuals(spectrum, theory) for spectrum, theory in zip(spectra, base)]

    status = ["" for _ in range(p)]
    for i, parameter in enumerate(parameters):
        if is_at_bound(parameter, x0[i]):
            status[i] = AT_BOUND

    jacobians = [np.zeros((r.size, p)) for r in residuals0]
    try:
        for i, parameter in enumerate(parameters):
            if status[i]:
                continue
            h = _step(parameter, x0[i], derivative_step)
            up, down = x0[i] + h, x0[i] - h
            if up > parameter.upper:
                up = x0[i]
            elif down < parameter.lower:
                down = x0[i]
            points = []
            for value in (up, down):
                if value == x0[i]:
                    points.append(residuals0)
                    continue
                x = x0.copy()
                x[i] = value
                unpack(parameters, inputs, x)
                points.append([
                    _residuals(spectrum, theory)
                    for spectrum, theory in zip(spectra, simulate_all())
                ])
            for s in range(len(spectra)):
                plus, minus = points[0][s], points[1][s]
                n = min(plus.size, minus.size, jacobians[s].shape[0])
                jacobians[s][:n, i] = (plus[:n] - minus[:n]) / (up - down)
    finally:
        unpack(parameters, inputs, x0)

    for i in range(p):
        if not status[i] and not np.any(jacobians[owner[i]][:, i]):
            status[i] = UNCONSTRAINED

    free = [i for i in range(p) if not status[i]]
    covariance = np.zeros((p, p))
    if free:
        index = {i: k for k, i in enumerate(free)}
        fitted = [[index[i] for i in spectrum.fitted if i in index] for spectrum in spectra]
        scales = [g.scale ** 2 if inflate else 1.0 for g in goodness]
        try:
            reduced = sandwich([j[:, free] for j in jacobians], fitted, scales)
            covariance[np.ix_(free, free)] = reduced
        except np.linalg.LinAlgError:
            for i in free:
                status[i] = DEGENERATE

    sigma = np.full(p, np.nan)
    correlation = np.full((p, p), np.nan)
    free = [i for i in range(p) if not status[i]]
    if free:
        diag = np.sqrt(np.abs(np.diag(covariance)[free]))
        sigma[free] = diag
        outer = np.outer(diag, diag)
        with np.errstate(divide="ignore", invalid="ignore"):
            block = np.where(outer > 0, covariance[np.ix_(free, free)] / outer, 0.0)
        correlation[np.ix_(free, free)] = block

    return Uncertainties(
        names=[parameter.name for parameter in parameters],
        values=x0,
        sigma=sigma,
        status=status,
        covariance=covariance,
        correlation=correlation,
        goodness=goodness,
        n_evaluations=evaluations,
    )


def propagate(
    result: Uncertainties,
    parameters: list[Parameter],
    inputs: FitInputs,
    quantity: Callable[[FitInputs], float],
) -> tuple[float, float]:
    """``(value, sigma)`` of a quantity derived from the fitted parameters.

    ``quantity(inputs)`` reads whatever it needs -- an element's atomic
    fraction, its areal density -- from the inputs. Its gradient is taken
    numerically through the parameters' own setters, so no simulation runs
    and any parameter kind works; then sigma^2 = grad^T C grad, with every
    correlation in C. Parameters without an uncertainty count as fixed.
    ``inputs`` is left as it was given.
    """
    x0 = pack(parameters, inputs)
    value = float(quantity(inputs))
    gradient = np.zeros(len(parameters))
    try:
        for i in np.flatnonzero(result.free):
            h = 1e-6 * max(1.0, abs(x0[i]))
            x = x0.copy()
            x[i] = x0[i] + h
            unpack(parameters, inputs, x)
            plus = float(quantity(inputs))
            x[i] = x0[i] - h
            unpack(parameters, inputs, x)
            minus = float(quantity(inputs))
            gradient[i] = (plus - minus) / (2.0 * h)
    finally:
        unpack(parameters, inputs, x0)
    variance = float(gradient @ result.covariance @ gradient)
    return value, float(np.sqrt(max(variance, 0.0)))
