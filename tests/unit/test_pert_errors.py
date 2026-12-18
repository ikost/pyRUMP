"""GO's goodness of fit, uncertainties, layer breakdown and CORRELATIONS.

The statistics themselves are tested against Monte-Carlo scatter in
``test_fit_uncertainty.py``; this checks what GO makes of them. The sample is
``test_pert_pixe``'s W-Ta film on Si: a two-element layer, so the at.% and
per-element areal densities have something to say.
"""

from __future__ import annotations

import re

import numpy as np
import pytest

pytest.importorskip("matplotlib")

from test_pert_pixe import DATA, TA_WINDOW, film, run

from pyrump.shell.dispatch import CommandError

needs_data = pytest.mark.skipif(DATA is None, reason="legacy data tables unavailable")

RBS_FIT = ("pert window 380 500", "pert composition 1 Ta", "pert thick 1")


def fitted(output: str, name: str) -> tuple[float, float]:
    """``(value, uncertainty)`` from GO's final line for one parameter --
    not SINGLE's per-parameter progress lines, which start with the name too."""
    match = re.findall(rf"^  {re.escape(name)} +([\d.]+)\S* .*?\+/- ([\d.e+-]+)", output,
                       re.MULTILINE)[-1]
    return float(match[0]), float(match[1])


def _layer_rows(output: str) -> dict[str, tuple[float, float, float, float]]:
    """``{symbol: (at.%, sigma, areal, sigma)}`` from GO's layer breakdown."""
    rows = {}
    for match in re.finditer(
        r"^    (\w+) +([\d.]+) \+/- ([\d.]+) at\.% +([\d.]+) \+/- ([\d.]+) /CM2$",
        output, re.MULTILINE,
    ):
        rows[match[1]] = tuple(float(x) for x in match.groups()[1:])
    return rows


@needs_data
def test_go_reports_the_goodness_of_fit(tmp_path):
    output = run(film(tmp_path, "W", "Ta"), *RBS_FIT, "pert go")
    assert re.search(r"reduced chi-square [\d.]+ on 119 dof   \(was [\d.]+\)   p [\d.e+-]+",
                     output)
    assert re.search(r"R-factor [\d.]+ %   residual runs \d+, \d+ if random \(z [+-][\d.]+\)",
                     output)
    assert "uncertainties: 1 sigma, statistical only" in output


@needs_data
def test_go_breaks_a_layer_down_into_its_elements(tmp_path):
    """W1 Ta1 truth: about 50 at.% each, the same uncertainty on both (with
    two elements one is 100 minus the other), and areal densities that add up
    to the layer's thickness."""
    output = run(film(tmp_path, "W", "Ta"), *RBS_FIT, "pert go")
    rows = _layer_rows(output)
    assert set(rows) == {"W", "Ta"}
    (w, sw, w_areal, sw_areal), (ta, sta, ta_areal, _) = rows["W"], rows["Ta"]
    assert w + ta == pytest.approx(100.0, abs=0.02)
    assert sw == pytest.approx(sta)
    assert abs(ta - 50.0) < 3 * sta
    total = float(re.search(r"layer 1: ([\d.]+) \+/- [\d.]+ /CM2", output)[1])
    assert w_areal + ta_areal == pytest.approx(total, rel=1e-3)
    assert sw_areal > 0


@needs_data
def test_a_parameter_held_at_its_bound_has_no_uncertainty(tmp_path):
    """The thickness bound stops it below the true 1000 /cm2."""
    output = run(film(tmp_path, "W", "Ta"), "pert window 380 500", "pert thick 1 800 900",
                 "pert go")
    line = re.findall(r"layer 1 thickness .*", output)[-1]
    assert "(at bound)" in line and "+/-" not in line


@needs_data
def test_single_mode_reports_the_joint_uncertainties(tmp_path):
    """One parameter at a time reaches the same solution as all together,
    and so the same uncertainties -- not each one's own conditional sigma."""
    multi = run(film(tmp_path, "W", "Ta"), *RBS_FIT, "pert go")
    single = run(film(tmp_path, "W", "Ta"), *RBS_FIT, "pert single", "pert go", "pert go",
                 "pert go")
    last = single[single.rindex("Fitting"):]
    for name in ("layer 1 composition Ta", "layer 1 thickness"):
        value_m, sigma_m = fitted(multi, name)
        value_s, sigma_s = fitted(last, name)
        assert value_s == pytest.approx(value_m, rel=1e-2)
        assert sigma_s == pytest.approx(sigma_m, rel=0.05)


@needs_data
def test_several_windows_get_a_chi_square_each(tmp_path):
    output = run(film(tmp_path, "W", "Ta"), "pert window 380 440", "pert window 441 500",
                 "pert thick 1", "pert go")
    assert re.search(r"chi-square per channel: 380-440 [\d.]+, 441-500 [\d.]+", output)


@needs_data
def test_pixe_windows_are_shown_as_typed(tmp_path):
    """The fit holds PIXE windows from the spectrum's first channel; the
    report gives them back numbered as PIXWIN took them."""
    session = film(tmp_path, "W", "Ta")
    output = run(session, "pert pixwin 786 880", "pert pixwin 881 994", "pert pixoffset",
                 "pert go")
    assert re.search(r"chi-square per channel: 786-880 [\d.]+, 881-994 [\d.]+", output)


@needs_data
def test_one_window_gets_no_separate_line(tmp_path):
    output = run(film(tmp_path, "W", "Ta"), "pert window 380 500", "pert thick 1", "pert go")
    assert "chi-square per channel" not in output


@needs_data
def test_rbs_and_pixe_get_a_combined_line(tmp_path):
    session = film(tmp_path, "W", "Ta")
    session.pixe.h = (1.0, 1.25, 1.0)
    output = run(session, "pert window 380 500", "pert composition 1 Ta pixe", "pert thick 1",
                 TA_WINDOW, "pert pixh", "pert go")
    chi = {
        label: (float(value), int(dof))
        for label, value, dof in re.findall(
            r"(PIXE|RBS|both): +reduced chi-square ([\d.]+) on (\d+) dof", output)
    }
    assert set(chi) == {"PIXE", "RBS", "both"}
    # both: every channel, less every parameter -- which is the two
    # spectra's own dof added up, each already less its own parameters
    assert chi["both"][1] == chi["PIXE"][1] + chi["RBS"][1]
    totals = chi["PIXE"][0] * chi["PIXE"][1] + chi["RBS"][0] * chi["RBS"][1]
    assert chi["both"][0] * chi["both"][1] == pytest.approx(totals, rel=1e-3)


@needs_data
def test_go_names_strongly_correlated_parameters(tmp_path):
    """Over the film's front edge alone, the calibration offset and gain
    trade off almost one for one -- one edge pins only the energy at that
    channel. GO lists every pair past 0.9, and only those."""
    session = film(tmp_path, "W", "Ta")
    output = run(session, "pert window 440 480", "pert kev(0)", "pert slope", "pert thick 1",
                 "pert go")
    names, correlation, _ = session.pert.last_errors
    strong = [
        (names[i], names[j], correlation[i, j])
        for i in range(len(names)) for j in range(i + 1, len(names))
        if abs(correlation[i, j]) > 0.9
    ]
    assert strong, "the test needs at least one strongly correlated pair"
    block = output[output.index("strongly correlated (|r| > 0.9)"):]
    listed = re.findall(r"^    (.+?) ~ (.+?) +([+-][\d.]+)$", block, re.MULTILINE)
    assert [(a, b) for a, b, _ in listed] == [(a, b) for a, b, _ in strong]
    for (_, _, shown), (_, _, rho) in zip(listed, strong):
        assert float(shown) == pytest.approx(rho, abs=5e-4)


@needs_data
def test_correlations_needs_a_fit_first(tmp_path):
    with pytest.raises(CommandError, match="GO first"):
        run(film(tmp_path, "W", "Ta"), "pert correlations")


@needs_data
def test_correlations_prints_the_last_matrix(tmp_path):
    session = film(tmp_path, "W", "Ta")
    run(session, *RBS_FIT, "pert go")
    output = run(session, "pert correl")
    assert "correlations from the last GO" in output
    assert re.search(r"^   1  layer 1 composition Ta +\+1\.000$", output, re.MULTILINE)
    assert re.search(r"^   2  layer 1 thickness +[+-]0\.\d{3} \+1\.000$", output, re.MULTILINE)
    _, correlation, _ = session.pert.last_errors
    assert np.allclose(correlation, correlation.T)


@needs_data
def test_corr_still_selects_correction(tmp_path):
    session = film(tmp_path, "W", "Ta")
    run(session, "pert corr", "pert corre")
    assert [v.name for v in session.pert.varying] == ["correction"]
