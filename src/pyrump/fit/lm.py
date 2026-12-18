"""Levenberg-Marquardt fitting of a simulation to a measured spectrum.

Corresponds to PERT's default ``THOMPSON`` method, which is
``CurveFit`` in ``genplot/curfit.c`` — a Bevington CURFIT-lineage LM. pyRUMP
uses ``scipy.optimize.least_squares`` instead of transliterating it.

That substitution is safe in a way the objective's was not. The objective
*defines* what is being minimised, so it must match RUMP exactly and is tested
against the C channel by channel. The optimiser only *finds* the minimum: two
correct LM implementations reach the same place by different routes, so
comparing iterates would be meaningless. What is compared instead is the
chi-square surface — evaluate the objective at the C's converged parameters and
check the value agrees.

RUMP's numerics, for reference (pert.c:96-98): ``EpsCrit = 1e-3``,
``MaxIterations = 10``, numerical derivatives at a 1% parameter step. The
iteration cap is low because each evaluation is a full simulation.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Callable

import numpy as np
from scipy.optimize import least_squares

from .objective import chi_square
from .parameters import FitInputs, Parameter, bounds, pack, unpack
from .uncertainty import AT_BOUND, GoodnessOfFit, Spectrum, analyse, goodness_of_fit
from .windows import WindowSet

#: RUMP's defaults (pert.c:96-98).
DEFAULT_MAX_ITERATIONS = 10
DEFAULT_EPS = 1e-3
DEFAULT_DERIVATIVE_STEP = 0.01
#: scipy's step-size stop, effectively off: see :func:`fit`.
XTOL = 1e-12


@dataclass(slots=True)
class FitResult:
    """Outcome of a fit."""

    parameters: dict[str, float]
    values: np.ndarray
    reduced_chi_square: float
    chi_square: float
    dof: int
    n_evaluations: int
    success: bool
    message: str
    normalisation: float = 1.0
    """Data scale factor chosen by the normalisation window, if any."""

    covariance: np.ndarray | None = None
    """Parameter covariance, already inflated by ``uncertainty_scale``**2;
    zero in the rows and columns of a parameter without an uncertainty
    (at a bound, unconstrained or degenerate -- see :mod:`.uncertainty`)."""
    uncertainties: dict[str, float] = field(default_factory=dict)
    """One standard deviation per parameter, inflated by
    ``uncertainty_scale``, from :func:`.uncertainty.analyse` at the
    solution. A parameter held at a bound, or one the data do not
    constrain, has none."""
    correlation: np.ndarray | None = None

    goodness: GoodnessOfFit | None = None
    """p-value, R-factor, runs test and per-window chi-square at the
    solution (:mod:`.uncertainty`). Its chi-square per dof leaves out
    channels with no predicted counts, which ``reduced_chi_square`` -- RUMP's
    own ``chisqr$`` -- counts."""

    uncertainty_scale: float = 1.0
    """sqrt(max(1, chi-square/dof)): how much ``uncertainties`` were
    inflated for a fit worse than counting statistics allow."""

    at_bound: list[str] = field(default_factory=list)
    """Parameters the fit left at one of their bounds."""

    n_invalid: int = 0
    """Windowed channels where the model predicted zero counts.

    These contribute **nothing** to the objective — Poisson likelihood is
    undefined at zero expectation — so they also carry no gradient. A large
    count means the fit is blind over much of its window, which is what the
    manual warns about:

        Make sure that the theory spectra never goes to zero within the error
        window since a zero will wreak havoc with the Poisson statistics.

    The classic symptom is a parameter that will not move: if the only channels
    that discriminate between two models are ones where the *current* model
    predicts zero, the objective discards exactly the evidence needed.
    """


def fit(
    simulate_fn,
    data: np.ndarray,
    inputs: FitInputs,
    parameters: list[Parameter],
    *,
    windows: WindowSet | None = None,
    max_iterations: int = DEFAULT_MAX_ITERATIONS,
    derivative_step: float = DEFAULT_DERIVATIVE_STEP,
    eps: float = DEFAULT_EPS,
    progress: Callable[[int, float], None] | None = None,
    errors: bool = True,
) -> FitResult:
    """Fit ``parameters`` so the simulation matches ``data``.

    ``simulate_fn(inputs) -> np.ndarray`` runs the forward model and returns
    channel counts. ``inputs`` is mutated during the fit and left holding the
    best-fit values.

    ``progress``, if given, is called after every model evaluation as
    ``progress(evaluations, reduced_chi_square)`` -- each evaluation is a full
    simulation (see the module docstring), so a fit with more than a few
    varying parameters can run for several seconds with nothing else printed
    in between; this is PERT's ``VOLUME`` hook into that.

    ``errors`` runs :func:`.uncertainty.analyse` at the solution for the
    uncertainties -- 2 simulations per parameter more. PERT's GO turns it
    off and runs one analysis over all its fits at the end instead.

    Raises if a normalisation window is combined with a free ``correction``
    parameter, which is degenerate — RUMP rejects it too.
    """
    windows = windows or WindowSet()
    data = np.asarray(data, dtype=np.float64)

    varying_correction = any(p.name == "correction" for p in parameters)
    windows.validate_against(varying_correction)

    mask = windows.mask(data.size)
    if not np.any(mask):
        raise ValueError("the error windows select no channels")

    evaluations = 0
    last_normalisation = 1.0

    def residuals(values: np.ndarray) -> np.ndarray:
        nonlocal evaluations, last_normalisation
        evaluations += 1
        unpack(parameters, inputs, values)
        theory = np.asarray(simulate_fn(inputs), dtype=np.float64)

        n = min(theory.size, data.size)
        observed, expected = data[:n], theory[:n]
        window = mask[:n]

        # The normalisation window removes charge-integration error by scaling
        # the *data*, before the objective sees it.
        last_normalisation = windows.normalisation_factor(observed, expected)
        result = chi_square(
            observed * last_normalisation,
            expected,
            valid=window,
            n_parameters=len(parameters),
        )
        if progress is not None:
            progress(evaluations, result.reduced)
        return result.residuals[window]

    start = pack(parameters, inputs)
    lower, upper = bounds(parameters)
    # scipy needs the start strictly inside the bounds.
    start = np.clip(start, lower + 1e-12, upper - 1e-12)

    # Relative step, matching RUMP's 1% numerical derivative -- except for a
    # parameter that asks for an absolute one (Parameter.step). scipy's step
    # is diff_step * max(1, |x|), so dividing by that gives the absolute size.
    diff_step = np.array([
        p.step / max(1.0, abs(x)) if p.step else derivative_step
        for p, x in zip(parameters, start)
    ])

    outcome = least_squares(
        residuals,
        start,
        bounds=(lower, upper),
        diff_step=diff_step,
        # RUMP stops when chi-square stops improving (EpsCrit, relative), so
        # ftol carries eps. scipy's xtol compares a step with the norm of the
        # whole parameter vector, which a thickness in 1e15 at/cm^2 dominates:
        # a composition step of 0.2 next to a thickness of 1000 read as "no
        # change" and stopped the search two steps in. Kept out of the way.
        xtol=XTOL,
        ftol=eps,
        max_nfev=max_iterations * (len(parameters) + 1) * 4,
    )

    unpack(parameters, inputs, outcome.x)
    final = np.asarray(simulate_fn(inputs), dtype=np.float64)
    n = min(final.size, data.size)
    scale = windows.normalisation_factor(data[:n], final[:n])
    summary = chi_square(
        data[:n] * scale, final[:n], valid=mask[:n], n_parameters=len(parameters)
    )

    covariance: np.ndarray | None = None
    uncertainties: dict[str, float] = {}
    correlation = None
    at_bound: list[str] = []
    if errors:
        analysis = analyse(
            [Spectrum(simulate_fn, data, windows, list(range(len(parameters))))],
            inputs, parameters,
        )
        goodness = analysis.goodness[0]
        covariance, correlation = analysis.covariance, analysis.correlation
        uncertainties = {
            name: float(sigma)
            for name, sigma, status in zip(analysis.names, analysis.sigma, analysis.status)
            if not status
        }
        at_bound = [name for name, status in zip(analysis.names, analysis.status)
                    if status == AT_BOUND]
    else:
        goodness = goodness_of_fit(data[:n], final[:n], windows, len(parameters))

    if summary.n_invalid:
        warnings.warn(
            f"{summary.n_invalid} of {summary.n_used} windowed channels have "
            "non-positive predicted counts; Poisson statistics are undefined "
            "there, so they contribute neither to chi-square nor to the "
            "gradient. Narrow the error window to where the model has counts.",
            RuntimeWarning,
            stacklevel=2,
        )

    return FitResult(
        parameters={p.name: float(v) for p, v in zip(parameters, outcome.x)},
        values=outcome.x,
        reduced_chi_square=summary.reduced,
        chi_square=summary.total,
        dof=summary.dof,
        n_evaluations=evaluations,
        success=bool(outcome.success),
        message=str(outcome.message),
        normalisation=scale,
        covariance=covariance,
        uncertainties=uncertainties,
        correlation=correlation,
        n_invalid=summary.n_invalid,
        goodness=goodness,
        uncertainty_scale=goodness.scale,
        at_bound=at_bound,
    )
