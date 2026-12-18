"""PERT SPECIES: varying the composition a layer's depth profile blends toward.

Until 2.1.1 SPECIES varied the layer's *matrix* composition instead and wrote
the result into the species. The acceptance test is a round trip: a Si layer
blending toward an Au-Ag species, simulated with a known Au:Ag ratio, given
Poisson noise, and fitted from a wrong start.
"""

from __future__ import annotations

import contextlib
import io

import numpy as np
import pytest

pytest.importorskip("matplotlib")

from conftest import data_dir

from pyrump.fit.parameters import FitInputs, species
from pyrump.model.detector import Measurement
from pyrump.model.geometry import Geometry, GeometryKind
from pyrump.model.spectrum import Calibration, Spectrum
from pyrump.shell.dispatch import CommandError
from pyrump.shell.repl import execute_line
from pyrump.shell.session import Buffer, Session
from pyrump.sim.engine import Beam, UniformSample

DATA = data_dir()
needs_data = pytest.mark.skipif(DATA is None, reason="legacy data tables unavailable")

PROFILED = """Sim Reset
Layer 1
 Thick 3000 /cm2
 Composition Si 1 /
 Species Au {au} Ag 1 /
{equation}Next
 Thick 20000 /cm2
 Composition C 1 /
"""

CONSTANT = " Equation Constant 0.2\n"


def run(session: Session, *lines: str) -> str:
    stack, out = ["rump"], io.StringIO()
    with contextlib.redirect_stdout(out):
        for line in lines:
            execute_line(session, line, stack)
    return out.getvalue()


def profiled(tmp_path, *, truth=1.0, start=3.0, equation=CONSTANT, seed=5) -> Session:
    """Si blending toward ``Au <truth> Ag 1`` on carbon, measured, then
    loaded with the species at ``Au <start> Ag 1``."""
    session = Session.create(str(DATA))
    session.buffers.load(Buffer(
        spectrum=Spectrum(counts=np.zeros(512), calibration=Calibration(kevch=4.0, npt=512)),
        beam=Beam(e0_MeV=2.0),
        geometry=Geometry(theta=0.0, phi=10.0, kind=GeometryKind.CORNELL),
        measurement=Measurement(omega_msr=2.0, charge_uC=20.0, fwhm_keV=15.0),
        name="profile",
    ), 1)
    session.buffers.active = 1
    for name, au in (("truth", truth), ("start", start)):
        (tmp_path / f"{name}.lcm").write_text(PROFILED.format(au=au, equation=equation))
    run(session, f"sim get {tmp_path / 'truth.lcm'}")
    clean = session.simulation().spectrum.counts
    rng = np.random.default_rng(seed)
    session.buffers.active_buffer.spectrum.counts = rng.poisson(
        np.clip(clean, 0, None)).astype(float)
    run(session, f"sim get {tmp_path / 'start.lcm'}")
    return session


# -- the parameter --------------------------------------------------------------


def _inputs(species_rows=None) -> FitInputs:
    return FitInputs(
        sample=UniformSample([1000.0], [14, 79], [[1.0, 0.0]], species=species_rows),
        beam=None, geometry=None, calibration=None, measurement=None,
    )


def test_species_parameter_reads_and_writes_the_species_not_the_matrix():
    inputs = _inputs([[0.0, 2.0]])
    param = species(0, 1)
    assert param.get(inputs) == 2.0
    param.set(inputs, 0.5)
    assert inputs.sample.species == [[0.0, 0.5]]
    assert inputs.sample.compositions == [[1.0, 0.0]]


def test_species_parameter_creates_the_species_rows_if_there_are_none():
    inputs = _inputs()
    param = species(0, 1)
    assert param.get(inputs) == 0.0
    param.set(inputs, 1.5)
    assert inputs.sample.species == [[0.0, 1.5]]


# -- GO -------------------------------------------------------------------------


@needs_data
def test_go_recovers_a_species_ratio(tmp_path):
    session = profiled(tmp_path)
    output = run(session, "pert window 300 500", "pert species 1 Au", "pert go")
    layer = session.script.layers[0]
    line = next(l for l in output.splitlines() if l.startswith("  layer 1 species Au "))
    sigma = float(line.split("+/-")[1].split()[0])
    assert abs(layer.species["Au"] - 1.0) < 3 * sigma, (layer.species, sigma)
    assert sigma < 0.2
    assert "(was 3)" in line
    # the matrix is untouched: only the species moved
    assert layer.composition == {"Si": 1.0}
    assert layer.species["Ag"] == 1.0


@needs_data
def test_go_refuses_species_in_a_layer_without_an_equation(tmp_path):
    session = profiled(tmp_path, equation="")
    with pytest.raises(CommandError, match="has no EQUATION"):
        run(session, "pert window 300 500", "pert species 1 Au", "pert go")


@needs_data
def test_go_refuses_every_species_element_at_once(tmp_path):
    session = profiled(tmp_path)
    with pytest.raises(CommandError, match="only their ratios count"):
        run(session, "pert window 300 500", "pert species 1 Au", "pert species 1 Ag",
            "pert go")
