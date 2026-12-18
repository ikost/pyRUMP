"""Command-line interface.

``pyrump [simulate | fit | convert | plot | shell]``

A thin wrapper over the library. Running ``pyrump`` with no subcommand enters
the interactive RUMP shell (:mod:`pyrump.shell`); the subcommands here exist for
one-off jobs and for scripting.
"""

from __future__ import annotations

import argparse
import platform
import sys
from pathlib import Path

import numpy as np

from .. import __version__
from ._common import data_dir as _data_dir
from ._common import load_tables as _load
from ._common import read_spectrum as _read_spectrum
from ._common import resolve_beam


def _build(args, table, registry, densities):
    """Assemble the simulation inputs from CLI arguments."""
    from pyrump.model.detector import Measurement
    from pyrump.model.geometry import Geometry, GeometryKind
    from pyrump.model.spectrum import Calibration
    from pyrump.script.lcm import read_lcm, to_sample
    from pyrump.sim.engine import Beam

    script = read_lcm(args.sample)
    for line in script.ignored:
        print(f"warning: unrecognized SIM sub-command, skipped: {line!r}", file=sys.stderr)
    sample = to_sample(script, table, densities)

    z, mass = resolve_beam(table, args.beam)
    beam = Beam(e0_MeV=args.energy, z=z, mass=mass)
    geometry = Geometry(
        theta=args.theta, phi=args.phi, psi=args.psi,
        kind=GeometryKind[args.geometry.upper()],
    )
    calibration = Calibration(
        kevch=args.kevch, kev0=args.kev0, first=0.0, npt=args.channels
    )
    measurement = Measurement(
        omega_msr=args.omega, charge_uC=args.charge, fwhm_keV=args.fwhm,
        current_nA=args.current, tau_us=args.tau,
    )
    return sample, beam, geometry, calibration, measurement


def _simulation_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("sample", type=Path, help="sample description (.lcm)")
    parser.add_argument("--beam", default="4He", help="beam species (default: 4He)")
    parser.add_argument("--energy", type=float, default=2.0, help="MeV")
    parser.add_argument("--theta", type=float, default=0.0, help="incidence angle, deg")
    parser.add_argument(
        "--phi", type=float, default=10.0,
        help="RUMP's phi: 180 minus the scattering angle (default 10 = 170 deg)",
    )
    parser.add_argument("--psi", type=float, default=0.0, help="exit angle, deg")
    parser.add_argument(
        "--geometry", default="cornell", choices=["cornell", "ibm", "general"]
    )
    parser.add_argument("--kevch", type=float, default=1.0, help="keV per channel")
    parser.add_argument("--kev0", type=float, default=0.0, help="keV at channel 0")
    parser.add_argument("--channels", type=int, default=2048)
    parser.add_argument("--fwhm", type=float, default=15.0, help="detector FWHM, keV")
    parser.add_argument("--omega", type=float, default=1.0, help="solid angle, msr")
    parser.add_argument("--charge", type=float, default=10.0, help="uC")
    parser.add_argument("--current", type=float, default=10.0, help="nA (pile-up)")
    parser.add_argument("--tau", type=float, default=0.0, help="shaping time, us")


def command_simulate(args) -> int:
    from pyrump.io.ascii import write_ascii
    from pyrump.io.rbs import RbsSpectrum, write_rbs
    from pyrump.sim.engine import simulate

    table, registry, densities = _load(_data_dir(args.data))
    sample, beam, geometry, calibration, measurement = _build(
        args, table, registry, densities
    )
    spectrum = simulate(
        sample, beam, geometry, registry, table, calibration, measurement
    )

    if args.output is None:
        for energy, counts in zip(spectrum.energies, spectrum.counts):
            print(f"{energy:.3f} {counts:.6f}")
    elif Path(args.output).suffix.lower() == ".rbs":
        write_rbs(
            args.output,
            RbsSpectrum(
                counts=spectrum.counts, calibration=calibration, geometry=geometry,
                measurement=measurement, e0_MeV=beam.e0_MeV, zbeam=beam.z,
                mbeam=beam.mass, identifier=f"pyRUMP simulation of {args.sample.name}",
            ),
        )
        print(f"wrote {args.output}", file=sys.stderr)
    else:
        write_ascii(args.output, spectrum.counts, two_column=args.two_column)
        print(f"wrote {args.output}", file=sys.stderr)

    print(
        f"total {spectrum.total():.1f} counts in "
        f"{np.count_nonzero(spectrum.counts)} channels",
        file=sys.stderr,
    )
    return 0


def command_convert(args) -> int:
    from pyrump.io.ascii import write_ascii
    from pyrump.io.rbs import RbsSpectrum, write_rbs

    source = _read_spectrum(args.input)
    counts = source.counts
    target = Path(args.output)

    if target.suffix.lower() == ".rbs":
        if not isinstance(source, RbsSpectrum):
            raise SystemExit(
                "writing .rbs needs the beam and geometry metadata that ASCII "
                "files do not carry; convert from a .rbs source instead"
            )
        write_rbs(target, source)
    else:
        write_ascii(
            target, counts,
            identifier=getattr(source, "identifier", ""),
            two_column=args.two_column,
        )
    print(f"{args.input} -> {target} ({counts.size} channels)", file=sys.stderr)
    return 0


def command_plot(args) -> int:
    import matplotlib

    if args.output:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from pyrump.model.spectrum import Calibration, Spectrum
    from pyrump.plot.spectra import plot_comparison, plot_spectrum

    first = _read_spectrum(args.input)
    calibration = getattr(first, "calibration", Calibration(npt=first.counts.size))
    data = Spectrum(counts=np.asarray(first.counts), calibration=calibration)

    if args.compare:
        other = _read_spectrum(args.compare)
        model = Spectrum(
            counts=np.asarray(other.counts),
            calibration=getattr(other, "calibration", calibration),
        )
        figure = plot_comparison(data, model)
    else:
        figure = plot_spectrum(data, label=args.input.name).figure

    if args.output:
        figure.savefig(args.output, dpi=150, bbox_inches="tight")
        print(f"wrote {args.output}", file=sys.stderr)
    else:
        plt.show()
    return 0


def command_fit(args) -> int:
    from pyrump.fit.lm import fit
    from pyrump.fit.parameters import FitInputs, parameter, thickness
    from pyrump.fit.windows import Window, WindowSet
    from pyrump.sim.engine import simulate

    table, registry, densities = _load(_data_dir(args.data))
    sample, beam, geometry, calibration, measurement = _build(
        args, table, registry, densities
    )
    observed = _read_spectrum(args.data_file).counts

    parameters = []
    for name in args.vary:
        if name.lower().startswith("thickness"):
            layer = int(name.split(":")[1]) if ":" in name else 0
            parameters.append(thickness(layer))
        else:
            parameters.append(parameter(name))
    if not parameters:
        raise SystemExit("nothing to fit: pass --vary at least once")

    windows = WindowSet(
        error=[Window(low, high) for low, high in (args.window or [])]
    )
    inputs = FitInputs(
        sample=sample, beam=beam, geometry=geometry,
        calibration=calibration, measurement=measurement,
    )

    def run(current: FitInputs) -> np.ndarray:
        return simulate(
            current.sample, current.beam, current.geometry, registry, table,
            current.calibration, current.measurement,
        ).counts

    result = fit(run, observed, inputs, parameters, windows=windows)

    g = result.goodness
    print(f"reduced chi-square {g.reduced:.4f} on {g.dof} dof   p {g.p_value:.3g}")
    runs = (f"residual runs {g.runs}, {g.runs_expected:.0f} if random (z {g.runs_z:+.1f})"
            if np.isfinite(g.runs_z) else "residual runs: every residual has the same sign")
    print(f"R-factor {100 * g.r_factor:.2f} %   {runs}")
    print(f"{result.n_evaluations} evaluations, {result.message}")
    if result.n_invalid:
        print(f"warning: {result.n_invalid} windowed channels had zero predicted counts")
    note = "uncertainties: 1 sigma, statistical only"
    if result.uncertainty_scale > 1.0:
        note += f"; x{result.uncertainty_scale:.2f} for chi-square/dof > 1"
    print(note)
    for name, value in result.parameters.items():
        sigma = result.uncertainties.get(name)
        if sigma is not None:
            tail = f"  +/- {sigma:.5g}"
        elif name in result.at_bound:
            tail = "  (at bound)"
        else:
            tail = "  (no uncertainty: not constrained by the data)"
        print(f"  {name:24s} {value:14.5g}{tail}")
    return 0


def _shell_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "macro", nargs="?", type=Path,
        help="command file to XEQ at startup, after the rc file",
    )
    parser.add_argument(
        "--norc", action="store_true", help="skip ~/.pyrumprc"
    )
    parser.add_argument(
        "--batch", action="store_true",
        help="run the macro and exit instead of dropping to the prompt",
    )
    parser.add_argument(
        "--faithful", choices=("on", "off"), default=None,
        help="override the FAITHFUL setting for this run, after ~/.pyrumprc but"
        " before any macro (which may still set it explicitly)",
    )


def _shell_defaults(args) -> None:
    """Fill in shell options for the bare ``pyrump`` invocation."""
    for name, value in (
        ("macro", None), ("norc", False), ("batch", False), ("faithful", None),
    ):
        if not hasattr(args, name):
            setattr(args, name, value)


def command_shell(args) -> int:
    from pyrump.shell.repl import run_shell

    return run_shell(
        data=args.data, macro=args.macro, norc=args.norc, batch=args.batch,
        faithful=args.faithful,
    )


#: What ``--version`` reports alongside pyRUMP itself: its runtime dependencies
#: (pyproject.toml), which are what a numerical or plotting difference between
#: two machines usually comes down to.
_LIBRARIES = ("numpy", "scipy", "matplotlib") + (
    ("pyreadline3",) if sys.platform == "win32" else ()
)


def version_report() -> str:
    """``pyrump --version``: pyRUMP, the Python running it, and its libraries.

    Library versions come from package metadata rather than importing them,
    so this stays instant (matplotlib alone takes a second to import).
    """
    from importlib.metadata import PackageNotFoundError, version

    rows = [
        ("python", f"{platform.python_version()}  ({sys.executable})"),
        ("platform", platform.platform()),
    ]
    for name in _LIBRARIES:
        try:
            rows.append((name, version(name)))
        except PackageNotFoundError:
            rows.append((name, "not installed"))
    width = max(len(name) for name, _ in rows)
    return "\n".join(
        [f"pyrump {__version__}", *(f"  {name:<{width}}  {value}" for name, value in rows)]
    )


class _VersionAction(argparse.Action):
    """Like argparse's own ``version`` action, but printed as-is: that one
    re-wraps its text into a paragraph, which would run the rows together."""

    def __init__(self, option_strings, dest=argparse.SUPPRESS, **kwargs):
        super().__init__(
            option_strings, dest, nargs=0, default=argparse.SUPPRESS,
            help="show the pyRUMP, Python and library versions, and exit", **kwargs,
        )

    def __call__(self, parser, namespace, values, option_string=None):
        print(version_report())
        parser.exit()


_SUBCOMMANDS = ("shell", "simulate", "fit", "convert", "plot")


def _implicit_shell(argv: list[str]) -> list[str]:
    """``pyrump MA8410_fit.xeq`` (or ``pyrump --batch x.xeq``) means
    ``pyrump shell ...``: the shell is the default, so its own arguments
    work without naming it. Only pyRUMP's top-level options may come first.

    A word is taken for a macro only if it names one that exists (a bare
    name tries the extensions XEQ does), so a mistyped subcommand is still
    reported as one."""
    from pyrump.shell.repl import MACRO_EXTENSIONS

    def is_macro(token: str) -> bool:
        path = Path(token).expanduser()
        return path.is_file() or (
            not path.suffix and any(path.with_suffix(e).is_file() for e in MACRO_EXTENSIONS)
        )

    argv = list(argv)
    index = 0
    while index < len(argv):
        token = argv[index]
        if token == "--data":
            index += 2
        elif token.startswith("--data="):
            index += 1
        elif token in ("-h", "--help", "-v", "--version") or token in _SUBCOMMANDS:
            break
        else:
            if token.startswith("-") or is_macro(token):
                argv.insert(index, "shell")
            break
    return argv


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="pyrump",
        description="Rutherford backscattering simulation and analysis.",
    )
    parser.add_argument("-v", "--version", action=_VersionAction)
    parser.add_argument("--data", help="directory holding atom4.dat and friends")
    sub = parser.add_subparsers(dest="command")

    shell_parser = sub.add_parser("shell", help="interactive RUMP shell (the default)")
    _shell_arguments(shell_parser)
    shell_parser.set_defaults(func=command_shell)

    simulate_parser = sub.add_parser("simulate", help="simulate a spectrum")
    _simulation_arguments(simulate_parser)
    simulate_parser.add_argument("-o", "--output", type=Path)
    simulate_parser.add_argument("--two-column", action="store_true")
    simulate_parser.set_defaults(func=command_simulate)

    fit_parser = sub.add_parser("fit", help="fit a sample to measured data")
    _simulation_arguments(fit_parser)
    fit_parser.add_argument("data_file", type=Path, help="measured spectrum")
    fit_parser.add_argument(
        "--vary", action="append", default=[],
        help="parameter to fit, e.g. thickness:0 or fwhm (repeatable)",
    )
    fit_parser.add_argument(
        "--window", action="append", nargs=2, type=int, metavar=("LOW", "HIGH"),
        help="error window in channels (repeatable, up to 10)",
    )
    fit_parser.set_defaults(func=command_fit)

    convert_parser = sub.add_parser("convert", help="convert between spectrum formats")
    convert_parser.add_argument("input", type=Path)
    convert_parser.add_argument("output", type=Path)
    convert_parser.add_argument("--two-column", action="store_true")
    convert_parser.set_defaults(func=command_convert)

    plot_parser = sub.add_parser("plot", help="plot a spectrum")
    plot_parser.add_argument("input", type=Path)
    plot_parser.add_argument("--compare", type=Path, help="overlay a second spectrum")
    plot_parser.add_argument("-o", "--output", type=Path, help="save instead of showing")
    plot_parser.set_defaults(func=command_plot)

    args = parser.parse_args(_implicit_shell(sys.argv[1:] if argv is None else argv))
    if args.command is None:
        # Bare "pyrump" is the interactive shell -- the way the original was used.
        _shell_defaults(args)
        return command_shell(args)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
