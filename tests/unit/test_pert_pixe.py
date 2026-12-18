"""PERT fitting compositions to the PIXE spectrum, the rest to the RBS one.

The acceptance tests are films whose elements RBS can hardly tell apart --
W-Ta (masses 184 and 181) and permalloy Ni-Fe -- simulated in RBS and PIXE
with a known ratio, given Poisson noise, and fitted from a wrong start, the
PIXE instrumental constant H included. With the composition fitted to PIXE
over its lines the ratio must come back, and more tightly than from RBS.
"""

from __future__ import annotations

import contextlib
import io
import re
from dataclasses import replace

import numpy as np
import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")

from pyrump.model.detector import Measurement  # noqa: E402
from pyrump.model.geometry import Geometry, GeometryKind  # noqa: E402
from pyrump.model.spectrum import Calibration, Spectrum  # noqa: E402
from pyrump.pixe.data import PixeData  # noqa: E402
from pyrump.pixe.detector import DEFAULT_CALIBRATION  # noqa: E402
from pyrump.script.lcm import to_sample  # noqa: E402
from pyrump.shell import pixe_plotting, pixe_sim  # noqa: E402
from pyrump.shell.dispatch import CommandError  # noqa: E402
from pyrump.shell.repl import execute_line  # noqa: E402
from pyrump.shell.session import Buffer, Session  # noqa: E402
from pyrump.sim.engine import Beam  # noqa: E402

from conftest import data_dir

DATA = data_dir()
needs_data = pytest.mark.skipif(DATA is None, reason="legacy data tables unavailable")

FILM = """Sim Reset
Layer 1
 Thick 1000 /cm2
 Composition {first} 1 {second} {amount} /
Next
 Thick 20000 /cm2
 Composition Si 1 /
"""


def run(session: Session, *lines: str) -> str:
    stack, out = ["rump"], io.StringIO()
    with contextlib.redirect_stdout(out):
        for line in lines:
            execute_line(session, line, stack)
    return out.getvalue()


def channel(energy_keV: float) -> int:
    """The PIXE channel number (as the .PIX file numbers them) of an energy."""
    c = DEFAULT_CALIBRATION
    return round((energy_keV - c.kev0) / c.kevch)


def film(tmp_path, first: str, second: str, *, truth=1.0, start=2.0, dose=1.0, seed=3,
         pixe_calibration=DEFAULT_CALIBRATION):
    """A ``first 1 second <truth>`` film on Si, measured in RBS and PIXE,
    loaded with the sample at ``second <start>``. ``dose`` scales both
    measured spectra, as a charge reading that is off would;
    ``pixe_calibration`` is the PIXE spectrum's true calibration."""
    session = Session.create(str(DATA))
    buffer = Buffer(
        spectrum=Spectrum(counts=np.zeros(512), calibration=Calibration(kevch=4.0, npt=512)),
        beam=Beam(e0_MeV=2.0), geometry=Geometry(theta=0.0, phi=10.0, kind=GeometryKind.CORNELL),
        measurement=Measurement(omega_msr=2.0, charge_uC=10.0, fwhm_keV=15.0), name="film",
    )
    buffer.pixe = PixeData(spectrum=Spectrum(
        counts=np.zeros(pixe_calibration.npt), calibration=pixe_calibration,
    ))
    session.buffers.load(buffer, 1)
    session.buffers.active = 1
    for name, amount in (("truth", truth), ("start", start)):
        (tmp_path / f"{name}.lcm").write_text(
            FILM.format(first=first, second=second, amount=amount)
        )
    run(session, f"sim get {tmp_path / 'truth.lcm'}")
    rbs = session.simulation().spectrum.counts
    sample = to_sample(session.script, session.table, session.densities)
    pixe = pixe_sim.simulate_with(
        session, sample, buffer.beam, buffer.geometry, buffer.measurement,
        (1.0, 1.0, 1.0), buffer.pixe,
    ).counts
    rng = np.random.default_rng(seed)
    buffer.spectrum.counts = rng.poisson(np.clip(rbs * dose, 0, None)).astype(float)
    buffer.pixe.spectrum.counts = rng.poisson(np.clip(pixe * dose, 0, None)).astype(float)
    run(session, f"sim get {tmp_path / 'start.lcm'}")
    return session


def fitted(output: str, name: str) -> tuple[float, float]:
    """``(value, uncertainty)`` of one parameter from GO's printout."""
    line = next(line for line in output.splitlines() if line.strip().startswith(name))
    parts = line.split()
    value = float(parts[len(name.split())])
    sigma = float(parts[parts.index("+/-") + 1])
    return value, sigma


# -- the acceptance tests -----------------------------------------------------

TA_WINDOW = f"pert pixwin {channel(7.9)} {channel(10.0)}"
FE_NI_WINDOW = f"pert pixwin {channel(6.2)} {channel(8.5)}"


@needs_data
def test_w_ta_ratio_from_pixe(tmp_path):
    """Ta fitted to the PIXE spectrum, the thickness to RBS: the ratio comes
    back, with H_L 25% off found too, and far more tightly than RBS gives it."""
    rbs_only = film(tmp_path, "W", "Ta")
    output = run(rbs_only, "pert window 380 500", "pert composition 1 Ta",
                 "pert thick 1", "pert go")
    _, sigma_rbs = fitted(output, "layer 1 composition Ta")

    both = film(tmp_path, "W", "Ta")
    both.pixe.h = (1.0, 1.25, 1.0)  # H_L off by 25%: the fit must find it
    output = run(
        both, "pert window 380 500", "pert composition 1 Ta pixe", "pert thick 1",
        TA_WINDOW, "pert pixh", "pert go",
    )
    ta, sigma = fitted(output, "layer 1 composition Ta")
    h, sigma_h = fitted(output, "PIXH L")
    assert abs(ta - 1.0) < 3 * sigma, (ta, sigma)
    assert abs(h - 1.0) < 3 * sigma_h, (h, sigma_h)
    assert sigma < sigma_rbs / 2, (sigma, sigma_rbs)
    assert re.search(rf"PIXE, channels {channel(7.9)}-{channel(10.0)}: +layer 1 composition Ta, "
                     "PIXH L", output)
    assert re.search(r"RBS, channels 380-500: +layer 1 thickness", output)
    assert "rounds PIXE -> RBS" in output
    assert "PIXE: reduced chi-square" in output and "RBS:  reduced chi-square" in output
    assert both.pixe.h[1] == pytest.approx(h, rel=1e-4)  # written back


@needs_data
def test_permalloy_fe_from_pixe_whatever_the_rbs_misfit(tmp_path):
    """The RBS data two channels off the simulation's calibration -- a
    misfit the counts can't average out. Fitted to RBS, the Fe content goes
    with it; fitted to PIXE, it comes back."""
    lines = ("pert window 300 420", "pert thick 1", FE_NI_WINDOW, "pert pixh")

    def shifted():
        session = film(tmp_path, "Ni", "Fe", truth=0.25, start=0.6)
        session.pixe.h = (1.3, 1.0, 1.0)
        rbs = session.buffers.active_buffer.spectrum
        rbs.counts = np.roll(rbs.counts, 2)
        return session

    from_rbs, _ = fitted(
        run(shifted(), "pert window 300 420", "pert composition 1 Fe", "pert thick 1",
            "pert go"),
        "layer 1 composition Fe",
    )
    fe, sigma = fitted(run(shifted(), "pert composition 1 Fe pixe", *lines, "pert go"),
                       "layer 1 composition Fe")
    assert abs(fe - 0.25) < 3 * sigma, (fe, sigma)
    assert abs(fe - 0.25) < abs(from_rbs - 0.25) / 3, (fe, from_rbs)


@needs_data
def test_a_normalisation_window_sets_the_pixe_dose_too(tmp_path):
    """Both spectra read 20% more ions than the charge says. The RBS
    normalisation window absorbs that; PIXE must get the same correction,
    or H would take the 20% instead."""
    session = film(tmp_path, "W", "Ta", dose=1.2)
    output = run(
        session, "pert window 380 500", "pert normalize 100 300",
        "pert composition 1 Ta pixe", "pert thick 1", TA_WINDOW, "pert pixh", "pert go",
    )
    h, sigma_h = fitted(output, "PIXH L")
    assert abs(h - 1.0) < 3 * sigma_h + 0.02, (h, sigma_h)


@needs_data
def test_h_stays_as_calibrated_without_pixh(tmp_path):
    session = film(tmp_path, "W", "Ta")
    session.pixe.h = (1.0, 1.1, 1.0)
    output = run(session, "pert window 380 500", "pert composition 1 Ta pixe",
                 "pert thick 1", TA_WINDOW, "pert go")
    assert session.pixe.h == (1.0, 1.1, 1.0)
    assert "PIXH" not in output


# -- the commands -------------------------------------------------------------


@needs_data
def test_pixe_windows_are_added_listed_and_cleared(tmp_path):
    session = film(tmp_path, "W", "Ta")
    run(session, "pert pixwin 786 900", "pert pixwin 920 994")
    assert [(w.low, w.high) for w in session.pert.pixe_windows] == [(786, 900), (920, 994)]
    assert "PIXE win    [1] 786-900  [2] 920-994" in run(session, "pert parms")
    run(session, "pert pixwin clear 1")
    assert [(w.low, w.high) for w in session.pert.pixe_windows] == [(920, 994)]
    run(session, "pert pixwin clear")
    assert session.pert.pixe_windows == []
    assert "(none -- RBS only)" in run(session, "pert pixwin")


@needs_data
def test_the_spectrum_choice_and_pixh_round_trip_through_a_pert_file(tmp_path):
    session = film(tmp_path, "W", "Ta")
    run(session, "pert window 380 500", "pert pixwin 786 994",
        "pert composition 1 Ta pixe 0.5 2", "pert composition 1 W rbs", "pert pixh 0.5 2",
        f"pert save {tmp_path / 'setup'}")
    text = (tmp_path / "setup.pert").read_text().splitlines()
    assert "composition 1 Ta pixe 0.5 2" in text and "composition 1 W" in text
    assert "pixh 0.5 2" in text and "pixwin 786 994" in text
    again = film(tmp_path, "W", "Ta")
    run(again, f"pert get {tmp_path / 'setup'}")
    assert [(w.low, w.high) for w in again.pert.pixe_windows] == [(786, 994)]
    assert [(v.name, v.spectrum, v.bounds) for v in again.pert.varying] == [
        ("layer 1 composition Ta", "pixe", (0.5, 2.0)),
        ("layer 1 composition W", "rbs", None),
        ("PIXH", "pixe", (0.5, 2.0)),
    ]


@needs_data
def test_parms_shows_the_spectrum_of_each_parameter_and_h(tmp_path):
    session = film(tmp_path, "W", "Ta")
    run(session, "pert window 380 500", TA_WINDOW, "pert composition 1 Ta pixe", "pert thick 1")
    output = run(session, "pert parms")
    assert "PIXE H      K 1   L 1   M 1   fixed (PIXE H to change)" in output
    assert re.search(r"\[1\] layer 1 composition Ta +PIXE", output)
    assert re.search(r"\[2\] layer 1 thickness +RBS", output)
    run(session, "pert pixh")
    assert "L fitted (Ta L lines in the PIXE windows)" in run(session, "pert parms")


@needs_data
def test_pixh_takes_no_shell(tmp_path):
    session = film(tmp_path, "W", "Ta")
    with pytest.raises(CommandError, match="takes no shell"):
        run(session, "pert pixh l")


@needs_data
def test_go_needs_a_pixe_spectrum_for_pixe_parameters(tmp_path):
    session = film(tmp_path, "W", "Ta")
    session.buffers.active_buffer.pixe = None
    with pytest.raises(CommandError, match="the active buffer has none"):
        run(session, "pert pixwin 786 994", "pert composition 1 Ta pixe", "pert go")


@needs_data
def test_go_needs_pixe_windows_for_pixe_parameters(tmp_path):
    session = film(tmp_path, "W", "Ta")
    with pytest.raises(CommandError, match="no PIXE windows"):
        run(session, "pert composition 1 Ta pixe", "pert go")


@needs_data
def test_go_rejects_a_pixe_window_outside_the_spectrum(tmp_path):
    session = film(tmp_path, "W", "Ta")
    with pytest.raises(CommandError, match="outside the PIXE spectrum"):
        run(session, "pert pixwin 5000 6000", "pert composition 1 Ta pixe", "pert go")


@needs_data
def test_go_refuses_an_element_without_lines_in_the_windows(tmp_path):
    """Windows over the W and Ta L lines: Si's K lines (1.74 keV) lie far
    outside, so the PIXE spectrum can't fit Si -- as with O in an oxide."""
    session = film(tmp_path, "W", "Ta")
    with pytest.raises(CommandError, match="Si has no simulated counts"):
        run(session, "pert pixwin 786 994", "pert composition 2 Si pixe", "pert go")


@needs_data
def test_go_refuses_every_element_of_a_comp_layer_from_pixe(tmp_path):
    session = film(tmp_path, "W", "Ta")
    with pytest.raises(CommandError, match="only their ratios count"):
        run(session, TA_WINDOW, "pert composition 1 W pixe", "pert composition 1 Ta pixe",
            "pert go")


@needs_data
def test_go_refuses_pixh_with_every_element_of_its_shell_from_pixe(tmp_path):
    """In MODE ATOMS, W and Ta amounts both from PIXE with H_L free: doubling
    H and halving both gives the same spectrum."""
    session = film(tmp_path, "W", "Ta")
    run(session, "mode atoms")
    with pytest.raises(CommandError, match="trade off"):
        run(session, TA_WINDOW, "pert atoms 1 W pixe", "pert atoms 1 Ta pixe", "pert pixh",
            "pert go")


@needs_data
def test_pixe_compare_scores_the_pert_windows(tmp_path):
    session = film(tmp_path, "W", "Ta")
    run(session, "pert pixwin 786 900")
    mask = pixe_plotting.pert_windows(session, DEFAULT_CALIBRATION, DEFAULT_CALIBRATION.npt)
    first = round(DEFAULT_CALIBRATION.first)
    assert mask.sum() == 115 and mask[786 - first] and not mask[785 - first]


@needs_data
def test_pixe_in_pert_opens_the_pixe_prompt(tmp_path):
    """PIXWIN and PIXH need four letters, so PIX and PIXE reach the RUMP
    level's PIXE, as at every other prompt; the PERT setup stays."""
    session = film(tmp_path, "W", "Ta")
    stack = ["rump"]
    with contextlib.redirect_stdout(io.StringIO()):
        for line in ("pert", "pixw 786 994", "pixh", "pixe"):
            execute_line(session, line, stack)
    assert stack == ["rump", "pixe"]
    assert [(w.low, w.high) for w in session.pert.pixe_windows] == [(786, 994)]


# -- PIXOFFSET and PIXSLOPE: the PIXE spectrum's own calibration ----------------

SI_K_WINDOW = f"pert pixwin {channel(1.6)} {channel(1.9)}"
EMPTY_WINDOW = f"pert pixwin {channel(3.0)} {channel(3.5)}"


def drifted(tmp_path, *, offset_eV=0.0, gain=1.0, truth=DEFAULT_CALIBRATION, start=0.25):
    """A Ni-Fe (Fe 0.25) film whose PIXE spectrum was measured with the
    ``truth`` calibration, loaded as if its header said otherwise: the offset
    ``offset_eV`` lower and the gain ``gain`` times higher -- a calibration
    that drifted between runs."""
    session = film(tmp_path, "Ni", "Fe", truth=0.25, start=start, pixe_calibration=truth)
    pixe = session.buffers.active_buffer.pixe
    pixe.spectrum.calibration = replace(
        truth, kev0=truth.kev0 - offset_eV / 1000, kevch=truth.kevch * gain,
    )
    return session


@needs_data
def test_pixoffset_recovers_a_drifted_pixe_offset(tmp_path):
    """The header offset 25 eV off -- two and a half channels: PIXOFFSET over
    the Fe and Ni K lines finds the true one, and writes it to this buffer's
    PIXE spectrum only, not to PIXE CALIB's default or the RBS calibration."""
    session = drifted(tmp_path, offset_eV=25.0)
    rbs_before = session.buffers.active_buffer.calibration
    default_before = session.pixe.calibration
    output = run(session, FE_NI_WINDOW, "pert pixoffset", "pert go")
    kev0, sigma = fitted(output, "pixoffset")
    assert abs(kev0 - DEFAULT_CALIBRATION.kev0) < max(3 * sigma, 5e-4), (kev0, sigma)
    buffer = session.buffers.active_buffer
    assert buffer.pixe.calibration.kev0 == pytest.approx(kev0, abs=1e-6)
    assert buffer.pixe.calibration.kevch == DEFAULT_CALIBRATION.kevch
    assert buffer.calibration == rbs_before
    assert session.pixe.calibration == default_before
    assert re.search(r"PIXE, channels \d+-\d+: +pixoffset", output)
    assert re.search(r"pixoffset +-?[\d.]+ keV +\+/- [\d.e-]+ keV", output)


@needs_data
def test_pixslope_and_pixoffset_recover_a_drifted_gain(tmp_path):
    """The header gain 0.46 % high and its offset 10 eV off -- the RC43 header
    error the PIXE manual describes. With windows on Si K and on the Fe/Ni K
    lines, 5 keV apart, both come back."""
    session = drifted(tmp_path, offset_eV=10.0, gain=1.0046)
    output = run(session, SI_K_WINDOW, FE_NI_WINDOW, "pert pixoffset", "pert pixslope",
                 "pert go")
    assert "warning" not in output
    kev0, sigma0 = fitted(output, "pixoffset")
    kevch, sigma1 = fitted(output, "pixslope")
    assert abs(kev0 - DEFAULT_CALIBRATION.kev0) < max(3 * sigma0, 1e-3), (kev0, sigma0)
    assert abs(kevch - DEFAULT_CALIBRATION.kevch) < max(3 * sigma1, 2e-6), (kevch, sigma1)


@needs_data
def test_pixoffset_with_a_composition_from_pixe_and_an_offset_near_zero(tmp_path):
    """The PIXE offset fitted beside Fe from PIXE and the thickness from RBS,
    the true offset 0 keV: both come back, and GO settles -- a relative
    criterion alone would never call a value near zero settled."""
    truth = replace(DEFAULT_CALIBRATION, kev0=0.0)
    session = drifted(tmp_path, offset_eV=-20.0, truth=truth, start=0.6)
    output = run(session, "pert window 300 420", "pert thick 1", FE_NI_WINDOW,
                 "pert composition 1 Fe pixe", "pert pixoffset", "pert go")
    fe, sigma = fitted(output, "layer 1 composition Fe")
    kev0, sigma0 = fitted(output, "pixoffset")
    assert abs(fe - 0.25) < 3 * sigma, (fe, sigma)
    assert abs(kev0) < max(3 * sigma0, 5e-4), (kev0, sigma0)
    assert "converged" in output and "did not settle" not in output


@needs_data
def test_pixslope_with_pixoffset_over_one_peak_warns(tmp_path):
    """Over Si K alone the offset and the gain trade off: GO says so."""
    session = drifted(tmp_path)
    output = run(session, SI_K_WINDOW, "pert pixoffset", "pert pixslope", "pert go")
    assert "PIXOFFSET and PIXSLOPE together need PIXE lines far apart" in output


@needs_data
def test_pixoffset_is_noted_without_pixwin_and_left_out_by_go(tmp_path):
    """Meant for ~/.pyrumprc, so selecting it before any PIXWIN only notes
    that it needs one, and an RBS fit without PIXE windows runs without it."""
    session = drifted(tmp_path, offset_eV=25.0)
    before = session.buffers.active_buffer.pixe.calibration
    output = run(session, "pert pixoffset")
    assert "note: PIXOFFSET is fitted over the PIXWIN channels" in output
    output = run(session, "pert window 300 420", "pert thick 1", "pert go")
    assert "warning: PIXOFFSET not varied: no PIXWIN channels are set" in output
    assert "layer 1 thickness" in output
    assert session.buffers.active_buffer.pixe.calibration == before


@needs_data
def test_pixoffset_is_left_out_without_a_pixe_spectrum(tmp_path):
    session = drifted(tmp_path)
    session.buffers.active_buffer.pixe = None
    output = run(session, FE_NI_WINDOW, "pert pixslope", "pert window 300 420",
                 "pert thick 1", "pert go")
    assert "warning: PIXSLOPE not varied: the active buffer has no PIXE spectrum" in output


@needs_data
def test_pixoffset_alone_without_pixwin_leaves_nothing_to_vary(tmp_path):
    session = drifted(tmp_path)
    with pytest.raises(CommandError, match="nothing else is selected"):
        run(session, "pert pixoffset", "pert go")


@needs_data
def test_pixoffset_over_windows_without_lines_is_refused(tmp_path):
    session = drifted(tmp_path)
    with pytest.raises(CommandError, match="no simulated line falls in the PIXE windows"):
        run(session, EMPTY_WINDOW, "pert pixoffset", "pert go")


@needs_data
def test_pixe_calibration_survives_get_and_clear(tmp_path):
    """A startup file's PIXOFFSET/PIXSLOPE outlive PERT GET of a setup that
    doesn't mention them, and CLEAR; CLEAR <n> removes one."""
    session = drifted(tmp_path)
    run(session, "pert pixoffset -0.1 0.1", "pert pixslope")
    (tmp_path / "usual.pert").write_text("window 300 420\nthickness 1\n")
    run(session, f"pert get {tmp_path / 'usual'}")
    assert [(v.name, v.bounds) for v in session.pert.varying] == [
        ("pixoffset", (-0.1, 0.1)), ("pixslope", None), ("layer 1 thickness", None),
    ]
    assert "kept pixoffset, pixslope" in run(session, "pert clear")
    assert [v.name for v in session.pert.varying] == ["pixoffset", "pixslope"]
    run(session, "pert clear 1")
    assert [v.name for v in session.pert.varying] == ["pixslope"]


@needs_data
def test_pixe_calibration_round_trips_through_a_pert_file(tmp_path):
    session = drifted(tmp_path)
    run(session, FE_NI_WINDOW, "pert pixoffset -0.1 0.1", "pert pixslope",
        f"pert save {tmp_path / 'setup'}")
    text = (tmp_path / "setup.pert").read_text().splitlines()
    assert "pixoffset -0.1 0.1" in text and "pixslope" in text
    output = run(session, "pert parms")
    assert re.search(r"\[1\] pixoffset +PIXE  bounds -0.1-0.1 keV", output)
    assert re.search(r"\[2\] pixslope +PIXE", output)


@needs_data
def test_kev0_is_the_rbs_offset_and_offset_its_synonym(tmp_path):
    """KEV(0) is listed, OFFSET is its synonym; both vary the RBS offset,
    not the PIXE one, and save as kev(0)."""
    session = drifted(tmp_path)
    listing = run(session, "pert help")
    assert "KEV(0) / OFFSET" in listing
    assert "PIXOffset" in listing and "PIXSlope" in listing
    run(session, "pert offset")
    assert [(v.name, v.spectrum) for v in session.pert.varying] == [("kev(0)", "rbs")]
