"""Binding named fit parameters onto the simulation inputs.

Port of the ``VARY`` parameter table (``pert.h:1-7``, ``pert.c:156-168``).

A fit varies quantities scattered across several immutable dataclasses — beam
energy lives on :class:`Beam`, detector resolution on :class:`Measurement`,
thickness inside a :class:`UniformSample`. Rather than mutate those, each
parameter is a getter/setter pair over a *bundle* of inputs, so the optimiser
sees a flat vector and the simulation always receives well-formed objects.

Parameter names follow RUMP's, so a ``.pert`` file's ``VARY`` list maps across
directly.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Callable

import numpy as np


@dataclass(slots=True)
class FitInputs:
    """Everything a simulation call needs, as one mutable bundle."""

    sample: object
    beam: object
    geometry: object
    calibration: object
    measurement: object
    #: PIXE's instrumental constants H for K, L and M lines, when a fit
    #: includes the PIXE spectrum (:func:`pixe_h`).
    pixe_h: tuple[float, float, float] = (1.0, 1.0, 1.0)
    #: The PIXE spectrum's energy calibration, when a fit varies it
    #: (:func:`pixe_offset`, :func:`pixe_slope`).
    pixe_calibration: object | None = None


@dataclass(slots=True)
class Parameter:
    """One fittable quantity."""

    name: str
    get: Callable[[FitInputs], float]
    set: Callable[[FitInputs, float], None]
    lower: float = -np.inf
    upper: float = np.inf
    scale: float = 1.0
    """Typical magnitude, used to size the numerical-derivative step."""
    step: float | None = None
    """An absolute numerical-derivative step, in the parameter's own unit,
    for a quantity RUMP's 1 % relative step is far too coarse for: scipy's
    relative step is 1 % of max(1, |x|), which is 10 eV on a PIXE offset in
    keV, and 100 % on a PIXE gain of 0.01 keV/ch. ``None``: the 1 % step."""


def _beam(field: str) -> tuple[Callable, Callable]:
    return (
        lambda inp: getattr(inp.beam, field),
        lambda inp, v: setattr(inp.beam, field, v),
    )


def _measurement(field: str) -> tuple[Callable, Callable]:
    # Measurement is frozen, so setting replaces the whole object.
    return (
        lambda inp: getattr(inp.measurement, field),
        lambda inp, v: setattr(inp, "measurement", replace(inp.measurement, **{field: v})),
    )


def _calibration(field: str) -> tuple[Callable, Callable]:
    return (
        lambda inp: getattr(inp.calibration, field),
        lambda inp, v: setattr(inp, "calibration", replace(inp.calibration, **{field: v})),
    )


def _geometry(field: str) -> tuple[Callable, Callable]:
    return (
        lambda inp: getattr(inp.geometry, field),
        lambda inp, v: setattr(inp, "geometry", replace(inp.geometry, **{field: v})),
    )


def _sample(field: str) -> tuple[Callable, Callable]:
    return (
        lambda inp: getattr(inp.sample, field),
        lambda inp, v: setattr(inp.sample, field, v),
    )


def thickness(layer: int) -> Parameter:
    """Areal thickness of one layer, in 1e15 at/cm^2."""

    def get(inp: FitInputs) -> float:
        return float(inp.sample.thicknesses[layer])

    def set_(inp: FitInputs, value: float) -> None:
        thicknesses = list(inp.sample.thicknesses)
        thicknesses[layer] = value
        inp.sample.thicknesses = thicknesses

    return Parameter(f"thickness[{layer}]", get, set_, lower=0.0, scale=100.0)


def composition(layer: int, element: int) -> Parameter:
    """Stoichiometric coefficient of one element in one layer."""

    def get(inp: FitInputs) -> float:
        return float(inp.sample.compositions[layer][element])

    def set_(inp: FitInputs, value: float) -> None:
        rows = [list(r) for r in inp.sample.compositions]
        rows[layer][element] = value
        inp.sample.compositions = rows

    return Parameter(f"composition[{layer},{element}]", get, set_, lower=0.0, scale=1.0)


def species(layer: int, element: int) -> Parameter:
    """One element's coefficient in a layer's species: the composition the
    layer's depth-profile equation blends toward.

    Not :func:`composition`, which is the *matrix* the equation blends away
    from. Like the matrix, a species row is normalised before it is used
    (:func:`pyrump.profiles.equations.mix_composition`), so only the ratios
    between a layer's species elements count, and only in a layer with an
    equation.
    """

    def get(inp: FitInputs) -> float:
        rows = inp.sample.species
        return float(rows[layer][element]) if rows is not None else 0.0

    def set_(inp: FitInputs, value: float) -> None:
        current = inp.sample.species
        if current is None:
            width = len(inp.sample.compositions[0])
            current = [[0.0] * width for _ in inp.sample.compositions]
        rows = [list(r) for r in current]
        rows[layer][element] = value
        inp.sample.species = rows

    return Parameter(f"species[{layer},{element}]", get, set_, lower=0.0, scale=1.0)


def atoms(layer: int, element: int) -> Parameter:
    """One element's own areal density, 1e15 at/cm^2, other elements fixed.

    Like :func:`composition`, but also re-derives the layer's total
    thickness as the sum of its composition row on every ``set``. Plain
    ``composition()`` varies a *stoichiometric* coefficient against a fixed
    layer thickness, so the split (``fractions = row / row.sum()``,
    :func:`pyrump.sim.slabs.build_grid`) reallocates the other elements'
    areal density too. Keeping thickness == sum(row) makes the split an
    identity instead, so composition values already *are* each element's
    absolute areal density and varying one leaves the rest untouched. Only
    meaningful for a layer set up that way -- see ``SIM ATOMS``.
    """

    def get(inp: FitInputs) -> float:
        return float(inp.sample.compositions[layer][element])

    def set_(inp: FitInputs, value: float) -> None:
        rows = [list(r) for r in inp.sample.compositions]
        rows[layer][element] = value
        inp.sample.compositions = rows
        thicknesses = list(inp.sample.thicknesses)
        thicknesses[layer] = sum(rows[layer])
        inp.sample.thicknesses = thicknesses

    return Parameter(f"atoms[{layer},{element}]", get, set_, lower=0.0, scale=100.0)


def equation_parameter(layer: int, index: int) -> Parameter:
    """One parameter of a layer's depth-profile equation."""

    def get(inp: FitInputs) -> float:
        return float(inp.sample.profiles[layer].parameters[index])

    def set_(inp: FitInputs, value: float) -> None:
        profile = inp.sample.profiles[layer]
        params = list(profile.parameters)
        params[index] = value
        profiles = list(inp.sample.profiles)
        profiles[layer] = replace(profile, parameters=tuple(params))
        inp.sample.profiles = profiles

    return Parameter(f"equation[{layer},{index}]", get, set_)


def pixe_h(family: str) -> Parameter:
    """PIXE's instrumental constant H for the K, L or M lines -- the PIXE
    spectrum's absolute scale for that shell. Varied alongside a ratio of
    elements with lines in the same shell, it leaves the PIXE spectrum to
    decide the ratio and RBS the amount."""
    index = "KLM".index(family.upper())

    def get(inp: FitInputs) -> float:
        return inp.pixe_h[index]

    def set_(inp: FitInputs, value: float) -> None:
        h = list(inp.pixe_h)
        h[index] = value
        inp.pixe_h = tuple(h)

    return Parameter(f"pixe_h[{family.upper()}]", get, set_, lower=0.0, upper=np.inf)


#: Derivative steps for the PIXE calibration: 0.5 eV on the offset, and
#: 1e-6 keV/ch on the gain -- 1e-4 of a typical 10 eV/ch, 0.6 eV at Mn Ka.
#: Both are small next to a PIXE peak (sigma ~50 eV), and the peaks are
#: integrated over the channel edges, so the spectrum is smooth in either.
PIXE_OFFSET_STEP = 5e-4
PIXE_SLOPE_STEP = 1e-6


def pixe_offset() -> Parameter:
    """The PIXE spectrum's energy offset, keV: the shift of its whole energy
    scale, as a calibration that drifted between runs needs."""

    def get(inp: FitInputs) -> float:
        return float(inp.pixe_calibration.kev0)

    def set_(inp: FitInputs, value: float) -> None:
        inp.pixe_calibration = replace(inp.pixe_calibration, kev0=value)

    return Parameter("pixe_kev0", get, set_, scale=0.01, step=PIXE_OFFSET_STEP)


def pixe_slope() -> Parameter:
    """The PIXE spectrum's gain, keV per channel."""

    def get(inp: FitInputs) -> float:
        return float(inp.pixe_calibration.kevch)

    def set_(inp: FitInputs, value: float) -> None:
        inp.pixe_calibration = replace(inp.pixe_calibration, kevch=value)

    return Parameter("pixe_kevch", get, set_, lower=0.0, scale=0.01, step=PIXE_SLOPE_STEP)


#: Parameters that need no arguments, by RUMP's own names.
SIMPLE_PARAMETERS: dict[str, tuple[tuple[Callable, Callable], float, float, float]] = {
    "mev": (_beam("e0_MeV"), 0.0, np.inf, 1.0),
    "theta": (_geometry("theta"), -89.9, 89.9, 10.0),
    "phi": (_geometry("phi"), 0.0, 179.9, 10.0),
    "psi": (_geometry("psi"), -89.9, 89.9, 10.0),
    "fwhm": (_measurement("fwhm_keV"), 0.0, np.inf, 10.0),
    "tau": (_measurement("tau_us"), 0.0, np.inf, 1.0),
    "current": (_measurement("current_nA"), 0.0, np.inf, 10.0),
    "correction": (_measurement("correction"), 0.0, np.inf, 1.0),
    "kev/ch": (_calibration("kevch"), 0.0, np.inf, 1.0),
    "kev(0)": (_calibration("kev0"), -np.inf, np.inf, 10.0),
    "straggle": (_sample("straggle"), 0.0, np.inf, 1.0),
    "multiple_scatter": (_sample("multiple"), 0.0, np.inf, 1.0),
}


def parameter(name: str) -> Parameter:
    """Look up a no-argument parameter by RUMP's name."""
    key = name.lower()
    if key not in SIMPLE_PARAMETERS:
        raise KeyError(
            f"unknown fit parameter {name!r}; known: "
            + ", ".join(sorted(SIMPLE_PARAMETERS))
            + ", plus thickness(), composition() and equation_parameter()"
        )
    (get, set_), lower, upper, scale = SIMPLE_PARAMETERS[key]
    return Parameter(key, get, set_, lower=lower, upper=upper, scale=scale)


def pack(parameters: list[Parameter], inputs: FitInputs) -> np.ndarray:
    return np.array([p.get(inputs) for p in parameters], dtype=np.float64)


def unpack(parameters: list[Parameter], inputs: FitInputs, values: np.ndarray) -> None:
    for p, value in zip(parameters, values):
        p.set(inputs, float(value))


def bounds(parameters: list[Parameter]) -> tuple[np.ndarray, np.ndarray]:
    return (
        np.array([p.lower for p in parameters], dtype=np.float64),
        np.array([p.upper for p in parameters], dtype=np.float64),
    )
