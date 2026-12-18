"""The top-level RUMP command table.

Command names, minimum abbreviations and grouping follow
``C-code/html/RUMP/cmds.htm`` and the ``cmlist`` table at rump.c:147. Handlers
are deliberately thin: parse arguments, call into ``pyrump.*``, mutate the
session.
"""

from __future__ import annotations

import functools
import sys
from pathlib import Path

import numpy as np

from ...model.geometry import GeometryKind
from ...model.spectrum import Calibration, Spectrum
from ...physics.xsec.rutherford import ScreeningModel
from ..dispatch import ArgReader, CommandError, CommandTable
from ..session import Buffer
from .. import plotting

#: RUMP's own maximum channel count (rumpdata.h: CMAX), used to bound SWALLOW.
_CMAX = 16384

#: Resolution for FIGSAVE/HCOPY (and PERT's snapshot PNG); matplotlib's
#: 100 dpi default is too coarse for slides and papers. Vector formats
#: (.pdf, .svg) ignore it.
FIGSAVE_DPI = 300


class Quit(Exception):
    """Raised by QUIT/BYE to unwind out of the REPL."""


class EnterMode(Exception):
    """Raised by SIM/PERT to push a sub-level onto the mode stack."""

    def __init__(self, name: str):
        super().__init__(name)
        self.name = name


class Return(Exception):
    """Raised by RETURN to pop a sub-level."""


# ---------------------------------------------------------------------------
# Buffer loading
# ---------------------------------------------------------------------------


def read_into_buffer(session, path: Path) -> int:
    """Read a spectrum file into buffer 1 and make it ACTIVE.

    If a buffer already holds this file, it is selected instead of re-read --
    the behaviour cmds.htm describes for PLOT. Otherwise the new spectrum
    becomes buffer 1 and every other data buffer shifts up one slot
    (``BufferSet.scroll_in``, matching RUMP's own ``RbsBufferScroll``): in
    RUMP, buffer 1 is always "whatever was read most recently," not a fixed
    slot you point at.
    """
    from ...cli._common import read_spectrum
    from ...io.rbs import RbsSpectrum

    # RUMP defaults the extension to .RBS.
    path = _input_path(path, ".rbs", session)

    existing = session.buffers.find_path(path)
    if existing is not None:
        session.buffers.active = existing
        session.touch()
        return existing

    if path.suffix.lower() == ".xnra":
        # Read here rather than through read_spectrum, to keep the document
        # for WRITENRA and to print the notices on the shell's own stdout.
        xnra = _read_xnra(path)
        if xnra.spectrum is None:
            raise CommandError(
                f"{path.name} holds only a SIMNRA simulation: "
                f"GETNRA {path.name} -simulation loads it"
            )
        _print_notices(xnra.notices)
        slot = session.buffers.scroll_in(_xnra_buffer(xnra, path))
        session.buffers.active = slot
        session.touch()
        return slot

    try:
        source = read_spectrum(path)
    except Exception as error:
        raise CommandError(f"could not read {path}: {error}") from None

    if isinstance(source, RbsSpectrum):
        buffer = Buffer.from_rbs(source, path)
    else:
        # ASCII carries no metadata of its own, so it picks up the session's
        # default experiment settings rather than the code's hardcoded ones.
        from dataclasses import replace

        buffer = Buffer.from_ascii(source, path)
        defaults = session.settings.experiment_defaults
        buffer.beam = replace(defaults.beam)  # Beam is mutable -- copy, don't alias
        buffer.geometry = defaults.geometry  # frozen -- sharing is safe
        buffer.measurement = defaults.measurement  # frozen -- sharing is safe
        buffer.set_calibration(
            kevch=defaults.calibration.kevch, kev0=defaults.calibration.kev0,
        )

    slot = session.buffers.scroll_in(buffer)
    session.buffers.active = slot
    session.touch()
    from .pixe import pair

    pair(session, buffer, path)
    return slot


def _input_path(path: Path, default_suffix: str, session=None) -> Path:
    """An existing input file, trying ``default_suffix`` when none is given.

    With the ``session``, a relative path inside a macro is looked for in the
    macro's own folder too (:meth:`~pyrump.shell.session.Session.locate`).

    Resolved once, here: buffers must hold absolute paths so that a CD between
    two GETs of the same file does not load it into a second buffer.
    """
    path = Path(path).expanduser()
    if session is not None:
        found = session.locate(path, (default_suffix,))
    elif path.exists():
        found = path
    elif not path.suffix and path.with_suffix(default_suffix).exists():
        found = path.with_suffix(default_suffix)
    else:
        found = None
    if found is None:
        raise CommandError(f"no such file: {path}")
    return found.resolve()


def _read_xnra(path: Path):
    from ...io.xnra import read_xnra

    try:
        return read_xnra(path)
    except (ValueError, OSError) as error:
        raise CommandError(f"could not read {path}: {error}") from None


def _xnra_buffer(xnra, path: Path) -> Buffer:
    """The measured spectrum of a read ``.xnra``, keeping its document."""
    buffer = Buffer.from_rbs(xnra.spectrum, path)
    buffer.source_xml = xnra.xml
    return buffer


def _print_notices(notices: list[str]) -> None:
    for notice in notices:
        print(f"  WARNING: {notice}")


def _interactive(session) -> bool:
    """Someone is at the keyboard to answer a question -- not inside a macro
    (XEQ), and not reading from a pipe."""
    return session.xeq_depth == 0 and sys.stdin.isatty()


def _buffer_argument(session, args: ArgReader, *, read: bool = True) -> tuple[int, object]:
    """Resolve a buffer token, optionally reading a file if it names one.

    With no argument at all, the ACTIVE buffer is used.
    """
    token = args.optional()
    if token is None:
        index = session.buffers.active
        buffer = session.buffers.get(index)
        if buffer is None and index == 0:
            buffer = session.simulation()
        if buffer is None:
            raise CommandError("no active buffer: read a spectrum first (GET <file>)")
        return index, buffer

    try:
        index = session.resolve(token)
    except KeyError:
        if not read:
            raise CommandError(f"no buffer named {token!r}") from None
        index = read_into_buffer(session, Path(token))
        return index, session.buffers[index]

    if index == 0:
        return 0, session.simulation()
    buffer = session.buffers.get(index)
    if buffer is None:
        raise CommandError(f"buffer {index} is empty")
    return index, buffer


# ---------------------------------------------------------------------------
# Session control
# ---------------------------------------------------------------------------


def cmd_help(session, args: ArgReader) -> None:
    """``? [name]`` -- list every command, one section per table, as
    rump.c:351-360 does.

    ``HELP <name>`` instead describes that one command, looking first at the
    RUMP level and then, like an unrecognised command would, falling through
    to the system tier (repl.py's ``execute_line``).
    """
    topic = args.optional()
    args.done()
    from .system import TABLE as SYSTEM_TABLE

    if topic is None:
        # XEQ actually lives in SYSTEM_TABLE (system.c in the original, not
        # rump.c), but it loads data as often as it runs a macro -- cross-
        # reference it into Core workflow, right under GET, rather than
        # leaving it stranded in General System Commands.
        xeq = SYSTEM_TABLE.match("XEQ")
        help_groups = [
            (heading, [names[0], xeq, *names[1:]] if heading == "Core workflow" else names)
            for heading, names in _HELP_GROUPS
        ] if xeq else _HELP_GROUPS
        leftover = TABLE.uncovered(help_groups)
        groups = [*help_groups, ("Other", leftover)] if leftover else help_groups
        print(TABLE.grouped_help_text(groups[:1]))
        print()
        print(SYSTEM_TABLE.help_text(exclude={"XEQ"} if xeq else ()))
        print(TABLE.grouped_help_text(groups[1:], show_title=False))
        return
    print(describe_topic(session, topic, (TABLE, SYSTEM_TABLE)))


def describe_topic(session, topic: str, tables) -> str:
    """``HELP <name>`` for any tier: the first of ``tables`` that knows it.

    ``tables`` runs from the current tier outwards, the way an unrecognised
    command escapes a mode (repl.py's ``execute_line``). On top of the table's
    own entry, a command gated by :func:`needs_mode` says whether it is usable
    right now and how to switch, and ``MODE`` itself gets :func:`mode_help`.
    """
    for table in tables:
        command = table.match(topic)
        if command is not None:
            break
    else:
        raise CommandError(f"no help for {topic!r} -- try HELP with no argument")
    lines = [table.describe(topic)]
    gate = getattr(command.handler, "requires_mode", None)
    if command.handler is cmd_mode:
        lines.append(mode_help(session))
    elif gate is not None:
        if session.thickness_mode == gate:
            lines.append(f"  needs MODE {gate.upper()} -- active now")
        else:
            lines.append(
                f"  needs MODE {gate.upper()} -- currently "
                f"{session.thickness_mode.upper()}, switch with MODE {gate.upper()}"
            )
    return "\n".join(lines)


def cmd_quit(session, args: ArgReader) -> None:
    # A macro (XEQ) has no one at the keyboard to answer, so only the
    # interactive prompt asks for confirmation -- and says so when the
    # session holds something no SNAPSHOT has saved.
    if _interactive(session):
        from ..snapshot import unsaved

        if not unsaved(session):
            question = "Really quit pyRUMP? [y/N] "
        elif session.saved_state is None:
            question = "This session has no SNAPSHOT -- quit anyway? [y/N] "
        else:
            question = "Changes since the last SNAPSHOT are not saved -- quit anyway? [y/N] "
        answer = input(question).strip().lower()
        if answer not in ("y", "yes"):
            return
    raise Quit()


def cmd_sim(session, args: ArgReader) -> None:
    """``SIM [command]`` -- enter the sample-description editor, or run one
    SIM command without leaving the RUMP level."""
    if args:
        # "SIM Reset", "SIM thick 500" -- one-shot form, handled by SIM's table.
        from .sim import execute_in_sim

        execute_in_sim(session, args)
        return
    raise EnterMode("sim")


def cmd_pert(session, args: ArgReader) -> None:
    """``PERT [command]`` -- enter the fitting sub-processor, or run one
    PERT command without leaving the RUMP level."""
    if args:
        # "PERT GO", "PERT GET usual.pert GO" -- one-shot form, handled by
        # PERT's own table (GET is what understands a trailing GO).
        from .pert import execute_in_pert

        execute_in_pert(session, args)
        return
    raise EnterMode("pert")


def cmd_pixe(session, args: ArgReader) -> None:
    """``PIXE [command]`` -- enter the PIXE sub-processor, turning PIXE on,
    or run one PIXE command without leaving the RUMP level."""
    from .pixe import enter

    enter(session, args)


def cmd_return(session, args: ArgReader) -> None:
    raise Return()


def cmd_data(session, args: ArgReader) -> None:
    """``DATA [dir]`` -- report, or switch, the directory the atomic tables
    came from."""
    token = args.optional()
    args.done()
    if token is None:
        print(session.data)
        return
    from ...cli._common import data_dir, load_tables

    directory = data_dir(token)
    session.table, session.registry, session.densities = load_tables(directory)
    session.data = directory
    session.touch()
    print(f"tables reloaded from {directory}")


# ---------------------------------------------------------------------------
# Buffer control
# ---------------------------------------------------------------------------


def cmd_buffers(session, args: ArgReader) -> None:
    args.done()
    print(session.buffers.listing())


def cmd_get(session, args: ArgReader) -> None:
    """``GET <file|n>`` -- read a file into a buffer, or point at buffer
    *n*."""
    token = args.token("a file or buffer number")
    args.done()
    try:
        index = session.resolve(token)
    except KeyError:
        index = read_into_buffer(session, Path(token))
    else:
        if index and session.buffers.get(index) is None:
            raise CommandError(f"buffer {index} is empty")
        session.buffers.active = index
        session.touch()
    print(f"active buffer is now {index}")


def cmd_pointat(session, args: ArgReader) -> None:
    """``POINTAT <n>`` -- point at buffer *n*, by number only."""
    index = args.integer("a buffer number")
    args.done()
    if index and session.buffers.get(index) is None:
        raise CommandError(f"buffer {index} is empty")
    session.buffers.active = index
    session.touch()
    print(f"active buffer is now {index}")


def cmd_release(session, args: ArgReader) -> None:
    """``RELEASE [n]`` -- drop one buffer (default: active)."""
    token = args.optional()
    args.done()
    index = session.buffers.active if token is None else session.resolve(token)
    try:
        session.buffers.release(index)
    except KeyError as error:
        raise CommandError(str(error)) from None
    print(f"released buffer {index}; active is now {session.buffers.active}")


def cmd_newall(session, args: ArgReader) -> None:
    args.done()
    session.buffers.clear()
    session.traces = []
    session.touch()
    print("all buffers cleared")


def cmd_copy(session, args: ArgReader) -> None:
    """``COPY <source> <target>`` -- copy one buffer to another."""
    source = session.resolve(args.token("a source buffer"))
    target = args.integer("a target buffer")
    args.done()
    buffer = session.simulation() if source == 0 else session.buffers.get(source)
    if buffer is None:
        raise CommandError(f"buffer {source} is empty")
    if target == 0:
        raise CommandError("buffer 0 is the simulation and cannot be written to")
    session.buffers.set(target, buffer.copy())
    print(f"copied buffer {source} to {target}")


def cmd_move(session, args: ArgReader) -> None:
    """``MOVE <a> <b>`` -- exchange two buffers."""
    first = session.resolve(args.token("a buffer"))
    second = session.resolve(args.token("a buffer"))
    args.done()
    if 0 in (first, second):
        raise CommandError("buffer 0 is the simulation and cannot be exchanged")
    a, b = session.buffers.get(first), session.buffers.get(second)
    session.buffers.set(first, b)
    session.buffers.set(second, a)
    print(f"exchanged buffers {first} and {second}")


def cmd_write(session, args: ArgReader) -> None:
    """``WRITE <file>`` -- write the active buffer to a binary .rbs file."""
    from ...io.rbs import write_rbs

    target = Path(args.token("an output file"))
    args.done()
    buffer = session.buffers.require_active()
    write_rbs(target, buffer.to_rbs())
    print(f"wrote {target}")


def _buffer_index(session, buffer) -> int:
    return next(i for i, b in enumerate(session.buffers.slots) if b is buffer)


def cmd_getnra(session, args: ArgReader) -> None:
    """``GETNRA <file> [-data] [-simulation]`` -- read a SIMNRA ``.xnra``
    file: the measured spectrum into buffer 1, and the sample into SIM.

    ``-data`` leaves SIM alone. ``-simulation`` also loads SIMNRA's own
    simulated spectrum into a buffer of its own, to OVERLAY against pyRUMP's
    buffer 0 -- and is the only way to open a file holding just a simulation.
    Replacing an existing SIM sample asks first, except inside a macro.
    """
    from ...io.xnra import describe_physics
    from ...script.lcm import SampleEditor, structure_label

    token = args.token("an .xnra file")
    data_only = with_simulation = False
    while args:
        option = args.token().lower()
        if len(option) >= 2 and "-data".startswith(option):
            data_only = True
        elif len(option) >= 2 and "-simulation".startswith(option):
            with_simulation = True
        else:
            raise CommandError(f"getnra: unrecognized option {option!r} (-data, -simulation)")

    path = _input_path(Path(token), ".xnra", session)
    xnra = _read_xnra(path)
    _print_notices(xnra.notices)
    if xnra.spectrum is None and not with_simulation:
        raise CommandError(
            f"{path.name} holds only a SIMNRA simulation: GETNRA {token} -simulation loads it"
        )

    # SIMNRA's curve goes in first, so the measured data lands on top (buffer 1).
    simulated = None
    if with_simulation:
        if xnra.simulation is None:
            print("  the file holds no calculated SIMNRA simulation")
        else:
            simulated = Buffer.from_rbs(xnra.simulation)
            simulated.name = xnra.simulation.identifier
            session.buffers.scroll_in(simulated)
    measured = None
    if xnra.spectrum is not None:
        existing = session.buffers.find_path(path)
        if existing is None:
            measured = _xnra_buffer(xnra, path)
            session.buffers.scroll_in(measured)
        else:
            measured = session.buffers[existing]
    if measured is None and simulated is None:
        raise CommandError(f"{path.name}: nothing to load")
    session.buffers.active = _buffer_index(session, measured or simulated)

    if simulated is not None:
        index = _buffer_index(session, simulated)
        print(f"  SIMNRA simulation -> buffer {index} (OVERLAY {index} to compare)")
    elif xnra.simulation is not None and not with_simulation:
        print(f"  the file also holds a SIMNRA simulation: GETNRA {token} -simulation loads it")

    g = xnra.geometry
    print(
        f"  geometry {g.kind.name}: theta {g.theta:g}, phi {g.phi:g}"
        f" (scattering angle {g.scattering_angle:g}), psi {g.psi:g} (exit angle)"
    )

    if data_only:
        print("  SIM sample left unchanged (-data)")
    elif xnra.script is None:
        print("  the file describes no sample: SIM sample unchanged")
    else:
        new = structure_label(xnra.script)
        replace_it = True
        if session.script.layers:
            old = structure_label(session.script)
            if _interactive(session):
                answer = input(f"Replace SIM sample {old} with {new}? [y/N] ").strip().lower()
                replace_it = answer in ("y", "yes")
            else:
                print(f"  replacing SIM sample {old}")
        if replace_it:
            session.script = xnra.script
            session.editor = SampleEditor(session.script)
            print(f"  SIM sample from {path.name}: {new}")
        else:
            print("  SIM sample kept")

    differences = describe_physics(xnra.physics, session.settings.screening)
    if differences:
        print("  SIMNRA's own physics, which pyRUMP does not share:")
        for line in differences:
            print(f"    {line}")
    session.touch()
    print(f"active buffer is now {session.buffers.active}")


def cmd_writenra(session, args: ArgReader) -> None:
    """``WRITENRA <file>`` -- write the active buffer, the SIM sample and the
    simulation (buffer 0) as a SIMNRA ``.xnra`` file.

    A buffer read from an ``.xnra`` is written over its own original
    document, so SIMNRA settings pyRUMP does not model are kept.
    """
    from ... import __version__
    from ...io.xnra import exit_angle, fluence, layers_from_script, write_xnra

    target = Path(args.token("an output file")).expanduser()
    args.done()
    if not target.suffix:
        target = target.with_suffix(".xnra")
    buffer = session.buffers.require_active()

    notices: list[str] = []
    layers = simulation = None
    if session.script.layers:
        try:
            layers, notices = layers_from_script(
                session.script, session.table, session.densities, buffer.geometry
            )
        except (ValueError, KeyError) as error:
            raise CommandError(f"writenra: the SIM sample cannot be written: {error}") from None
        if session.buffers.active != 0:
            try:
                simulation = session.simulation().spectrum.counts
            except (ValueError, KeyError) as error:
                notices.append(f"simulation not written: {error}")

    try:
        notices += write_xnra(
            target,
            buffer,
            layers=layers,
            simulation=simulation,
            screening=session.settings.screening,
            periodic_table=session.table,
            base=buffer.source_xml,
            description=session.script.description,
            version=__version__,
        )
    except ValueError as error:
        raise CommandError(f"writenra: {error}") from None

    _print_notices(notices)
    g, m = buffer.geometry, buffer.measurement
    print(
        f"  geometry {g.kind.name}: incidence {abs(g.theta):g}, scattering angle"
        f" {g.scattering_angle:g}, exit {exit_angle(g):.4g} (degrees)"
    )
    print(
        f"  fluence {fluence(m):.6g} particles x msr"
        f" (OMEGA {m.omega_msr:g} msr x CHARGE {m.charge_uC:g} uC; SIMNRA solid angle 1 msr)"
    )
    parts = ["spectrum"]
    if layers is not None:
        parts.append(f"{len(layers)} sample layers")
    if simulation is not None:
        parts.append("simulation")
    print(f"wrote {target}: {', '.join(parts)}")


#: bmanip.c:619-627's geometry-name strings, keyed by our own GeometryKind.
_WRASCII_GEOMETRY_NAMES = {
    GeometryKind.IBM: "IBM",
    GeometryKind.CORNELL: "Cornell",
    GeometryKind.GENERAL: "General",
}


def _wrascii_beam_code(session, beam) -> str:
    """``4He++`` -- nearest-integer mass, element symbol, one sign per unit of
    charge state (rdwr.c:540 ``RbsBeamCode``)."""
    symbol = session.table.by_z(beam.z).symbol
    sign = "+" if beam.charge_state >= 0 else "-"
    return f"{round(beam.mass)}{symbol}{sign * abs(beam.charge_state)}"


def _wrascii_header(session, buffer) -> str:
    """The keyword block RUMP's own ``WRASCII`` writes ahead of the counts
    (bmanip.c:619-641), reproduced field-for-field."""
    c, g, m, b = buffer.calibration, buffer.geometry, buffer.measurement, buffer.beam
    geometry_name = _WRASCII_GEOMETRY_NAMES.get(g.kind, "??")
    # RUMP stores the fully qualified path it read the file from here, not
    # just the basename `buffer.name` keeps for display elsewhere.
    filename = str(buffer.path) if buffer.path is not None else buffer.name
    return (
        f"Empty File '{filename}'\n"
        f"Spectrum    RBS\n"
        f"Ident      '{buffer.identifier}'\n"
        f"Date       '{buffer.date}'\n"
        f"Charge      {m.charge_uC:.6f}     MeV  {b.e0_MeV:.6f}\n"
        f"Conversion {c.kevch:.6f} {c.kev0:.6f}\n"
        f"Theta       {g.theta:.6f}     Phi  {g.phi:.6f}\n"
        f"Omega       {m.omega_msr:.6f}     Corr {m.correction:.6f}\n"
        f"Choff       {c.first:.6f}     FWHM {m.fwhm_keV:.6f}\n"
        f"Current {m.current_nA:.6f}\n"
        f"Geometry {geometry_name}        Beam {_wrascii_beam_code(session, b)}\n"
    )


def cmd_wrascii(session, args: ArgReader) -> None:
    """``WRASCII <file>`` -- write the active buffer as text, matching
    RUMP's own ``WRASCII`` (bmanip.c:595-650): a keyword header carrying
    every parameter, the literal line ``Swallow``, then one count per line --
    plain text, unlike the binary format `WRITE` uses.

    Defaults to a ``.dat`` extension when none is given. A ``.rbs``/``.RBS``
    extension here is a footgun rather than an error: `GET` only tells an
    RC43 macro apart from this by checking whether a file under that
    extension is plain text at all, not by its content, so it would refuse
    this output as a suspected macro (see file-formats.md).
    """
    from ...io.ascii import write_ascii

    target = Path(args.token("an output file"))
    args.done()
    if not target.suffix:
        target = target.with_suffix(".dat")
    elif target.suffix.lower() == ".rbs":
        print(
            f"  WARNING: {target} -- GET will refuse this as a suspected RC43 "
            "macro; use a different extension (e.g. .dat) to GET it back"
        )
    buffer = session.buffers.require_active()
    write_ascii(target, buffer.spectrum.counts, header=_wrascii_header(session, buffer))
    print(f"wrote {target}")


def cmd_recalculate(session, args: ArgReader) -> None:
    args.done()
    session.touch()
    print("simulation marked for recalculation")


# ---------------------------------------------------------------------------
# Spectrum parameters
# ---------------------------------------------------------------------------


def cmd_active(session, args: ArgReader) -> None:
    args.done()
    index = session.buffers.active
    buffer = session.buffers.get(index)
    if buffer is None:
        raise CommandError("no active buffer")
    print(f"Buffer {index}:")
    print(buffer.describe())


def _chain(session, args: ArgReader) -> None:
    """Dispatch any tokens left on the line as a further RUMP command.

    RUMP's buffer-parameter setters only ever consume as many tokens as they
    need and hand the rest onward -- cmds.htm's own SWALLOW example chains
    ``empty swallow``, and real WRASCII output chains ``Choff 0 FWHM 15`` --
    unlike most of the shell's other commands, which reject any leftover.
    """
    if not args:
        return
    name = args.token()
    command = TABLE.match(name)
    if command is None:
        raise CommandError(f"unrecognized command: {name}")
    command.handler(session, ArgReader(args.remaining, command=command.name.lower()))


def _reference(session):
    """The active buffer, or -- if none is loaded yet -- the session's
    default experiment settings.

    Lets MEV/THETA/etc. be set from ``~/.pyrumprc`` before any GET, for
    exploring a SIM sample on its own (session.simulation() falls back to
    the same defaults). Once a real buffer becomes active, these commands
    go back to targeting it, exactly as before -- the defaults are only a
    fallback, never a silent override of real data.
    """
    return session.buffers.active_buffer or session.settings.experiment_defaults


def _setter(apply, describe):
    """Build a handler that reports the value with no argument and sets it with one."""

    def handler(session, args: ArgReader) -> None:
        buffer = _reference(session)
        if not args:
            print(describe(buffer))
            return
        apply(session, buffer, args)
        session.touch()
        print(describe(buffer))
        _chain(session, args)

    return handler


def _numeric(field, target, label, unit="", *, usage=None):
    """A setter for one numeric field of a frozen parameter dataclass.

    ``target`` names the ``Buffer`` attribute holding it -- ``calibration``,
    ``geometry`` or ``measurement`` -- and the matching ``set_*`` method
    rebuilds it, since all three are frozen. ``usage``, if given (e.g.
    ``"THETA <deg>"``), becomes the returned handler's docstring, so
    ``HELP <name>`` shows it (see :func:`~pyrump.shell.dispatch._usage`) --
    each call site gets its own handler closure, so this is safe to set here
    despite several commands sharing this same factory.
    """

    def apply(session, buffer, args: ArgReader) -> None:
        getattr(buffer, f"set_{target}")(**{field: args.number(label)})

    def describe(buffer) -> str:
        return f"  {label} = {getattr(getattr(buffer, target), field):g}{unit}"

    handler = _setter(apply, describe)
    if usage is not None:
        handler.__doc__ = f"``{usage}``."
    return handler


def cmd_beam(session, args: ArgReader) -> None:
    """``BEAM 4He++`` -- species and charge state."""
    from ...cli._common import resolve_beam

    buffer = _reference(session)
    if not args:
        print(
            f"  beam Z={buffer.beam.z} mass={buffer.beam.mass:.4f}"
            f" charge state {buffer.measurement.charge_state}"
        )
        return
    token = args.token("a beam species, e.g. 4He++")
    charge = token.count("+") or None
    symbol = token.rstrip("+")
    try:
        z, mass = resolve_beam(session.table, symbol)
    except Exception as error:
        raise CommandError(f"unknown beam {symbol!r}: {error}") from None
    buffer.beam.z = z
    buffer.beam.mass = mass
    if charge is not None:
        buffer.beam.charge_state = charge
        buffer.set_measurement(charge_state=charge)
    session.touch()
    print(f"  beam Z={z} mass={mass:.4f} charge state {buffer.measurement.charge_state}")
    _chain(session, args)


def cmd_mev(session, args: ArgReader) -> None:
    """``MEV <energy>`` -- beam energy, MeV."""
    buffer = _reference(session)
    if not args:
        print(f"  MeV = {buffer.beam.e0_MeV:g}")
        return
    buffer.beam.e0_MeV = args.number("the beam energy in MeV")
    session.touch()
    print(f"  MeV = {buffer.beam.e0_MeV:g}")
    _chain(session, args)


def cmd_geometry(session, args: ArgReader) -> None:
    """``GEOMETRY cornell|ibm|general`` -- detector geometry convention."""
    buffer = _reference(session)
    if not args:
        print(f"  geometry = {buffer.geometry.kind.name.lower()}")
        return
    token = args.token("cornell, ibm or general")
    try:
        kind = GeometryKind[token.upper()]
    except KeyError:
        raise CommandError(
            f"unknown geometry {token!r}: expected cornell, ibm or general"
        ) from None
    buffer.set_geometry(kind=kind)
    session.touch()
    print(f"  geometry = {kind.name.lower()}")
    _chain(session, args)


def cmd_conversion(session, args: ArgReader) -> None:
    """``CONVERSION <keV/ch> [keV(0)]``."""
    buffer = _reference(session)
    if not args:
        c = buffer.calibration
        print(f"  {c.kevch:g} keV/channel, offset {c.kev0:g} keV")
        return
    kevch = args.number("keV per channel")
    kev0 = args.optional_number()
    changes = {"kevch": kevch}
    if kev0 is not None:
        changes["kev0"] = kev0
    buffer.set_calibration(**changes)
    session.touch()
    c = buffer.calibration
    print(f"  {c.kevch:g} keV/channel, offset {c.kev0:g} keV")
    _chain(session, args)


def cmd_identifier(session, args: ArgReader) -> None:
    """``IDENTIFIER <text>`` -- free-text spectrum description."""
    buffer = session.buffers.require_active()
    if not args:
        print(f"  {buffer.identifier}")
        return
    buffer.identifier = args.rest()
    print(f"  {buffer.identifier}")


def cmd_date(session, args: ArgReader) -> None:
    """``DATE <text>`` -- when the spectrum was measured (bmanip.c: B1_DATE)."""
    buffer = session.buffers.require_active()
    if not args:
        print(f"  {buffer.date}")
        return
    buffer.date = args.token("a date")
    session.touch()
    print(f"  {buffer.date}")
    _chain(session, args)


def cmd_filename(session, args: ArgReader) -> None:
    """``FILENAME <name>`` -- record a buffer's source name (bmanip.c: B1_FILE)."""
    buffer = session.buffers.require_active()
    if not args:
        print(f"  {buffer.name}")
        return
    buffer.name = args.token("a filename")
    print(f"  {buffer.name}")
    _chain(session, args)


def cmd_empty(session, args: ArgReader) -> None:
    """``EMPTY [n]`` -- reset buffer *n* to blank, or scroll a fresh blank
    buffer into buffer 1 (bmanip.c: B_EMPTY).

    With no argument this matches the original's own ``B_EMPTY``, which
    calls ``RbsBufferScroll`` exactly as reading a new file does: a blank
    buffer becomes buffer 1 and everything else shifts up one slot, rather
    than overwriting whatever happens to be active. That matters because
    ``EMPTY`` is how a WRASCII-style macro bootstraps a spectrum (cmds.htm's
    own SWALLOW example is literally ``empty swallow``) -- some real
    acquisition software even writes these as ``.RBS``-suffixed text files,
    replayed with ``XEQ``. Running two such macros back to back must land
    the second reading in buffer 1 with the first pushed down to buffer 2,
    not silently overwrite it. Giving an explicit buffer number is a
    pyRUMP-only convenience the original didn't have, and resets only that
    one buffer in place -- nothing else moves.
    """
    token = args.peek()
    index: int | None = None
    if token is not None:
        try:
            index = int(float(token))
        except ValueError:
            index = None
    blank = Buffer(spectrum=Spectrum.zeros(Calibration()))
    if index is not None:
        args.token()
        if index == 0:
            raise CommandError("buffer 0 is the simulation and cannot be emptied")
        session.buffers.set(index, blank)
    else:
        index = session.buffers.scroll_in(blank)
    session.buffers.active = index
    session.touch()
    print(f"buffer {index} emptied")
    _chain(session, args)


def cmd_swallow(session, args: ArgReader) -> None:
    """``SWALLOW [-twocolumn]`` -- read the macro's following lines as
    channel data.

    Consumes real-number tokens straight off the running ``XEQ`` file, one
    channel per token (or channel/value pairs with ``-twocolumn``), stopping
    at a blank line -- the same mechanism RUMP's own lexer uses to fill
    ``ibf->counts`` (bmanip.c: B1_SWALLOW, cmds.htm: "Swallow").
    """
    twocol = False
    token = args.optional()
    if token is not None:
        if token.lower() in ("-twocolumn", "-2column"):
            twocol = True
        elif token.lower() in ("-onecolumn", "-1column"):
            twocol = False
        else:
            raise CommandError(f"swallow: unrecognized option {token!r}")
    args.done()

    frame = session.xeq_frame()
    if frame is None:
        raise CommandError("swallow: only valid inside a command file (XEQ)")

    values: dict[int, float] = {}
    channel = 0
    while frame.index < len(frame.lines):
        line = frame.lines[frame.index].strip()
        frame.index += 1
        if not line:
            break
        parts = line.replace(",", " ").split()
        try:
            numbers = [float(part) for part in parts]
        except ValueError:
            frame.index -= 1  # not data after all -- leave it for the next command
            break
        if twocol:
            for column, value in zip(numbers[0::2], numbers[1::2]):
                values[max(0, int(column))] = value
        else:
            for value in numbers:
                values[channel] = value
                channel += 1
        if len(values) >= _CMAX:
            break

    npt = (max(values) + 1) if values else 0
    counts = np.zeros(npt)
    for channel, value in values.items():
        counts[channel] = value

    buffer = session.buffers.active_buffer
    if buffer is None:
        buffer = Buffer(spectrum=Spectrum.zeros(Calibration(npt=npt)))
        index = session.buffers.load(buffer)
        session.buffers.active = index
    else:
        index = session.buffers.active
    buffer.spectrum.counts = counts
    buffer.set_calibration(npt=npt)
    session.touch()
    print(f"{npt} points entered into buffer {index}")


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------


def cmd_plot(session, args: ArgReader) -> None:
    """``PLOT [buffer|file]`` -- erase and plot a buffer (default: active) or
    file."""
    index, buffer = _buffer_argument(session, args)
    args.done()
    if index != 0:
        session.buffers.active = index
    plotting.add_trace(session, index, buffer, clear=True)
    plotting.draw(session)


def cmd_overlay(session, args: ArgReader) -> None:
    """``OVERLAY [buffer|file]`` -- add another trace to the current plot."""
    index, buffer = _buffer_argument(session, args)
    args.done()
    plotting.add_trace(session, index, buffer, clear=False)
    plotting.draw(session)


def cmd_replot(session, args: ArgReader) -> None:
    """``REPLOT`` -- redraw the current plot, bringing any simulation on it
    up to date with the sample first (even with LIVE off)."""
    args.done()
    plotting.update_simulations(session)
    plotting.draw(session)


def cmd_compare(session, args: ArgReader) -> None:
    """Plot the active buffer against the simulation, with residuals.

    Original RUMP defines COMPARE as literally ``PLOT NOW ... OV THEORY``
    (cmds.htm), so it inherits REGION the same way PLOT/OVERLAY do -- and,
    like any PLOT, an OVERLAY or SPLOT afterwards adds to it rather than
    replacing it (plotting's ``COMPARE_DATA``).
    """
    args.done()
    plotting.require_matplotlib()
    active = session.buffers.active
    data = session.buffers.require_active()
    theory = session.simulation()
    plotting.add_trace(session, active, data, clear=True, key=plotting.COMPARE_DATA)
    plotting.add_trace(session, 0, theory, clear=False)
    plotting.draw(session)


def _fit_window_description(session, region: tuple[int, int]) -> str:
    """Which channels :func:`plotting.goodness_of_fit` scored -- the same
    PERT-windows-else-REGION choice it makes."""
    pert = session.pert
    if pert is not None and pert.windows.error:
        windows = ", ".join(f"{w.low}-{w.high}" for w in pert.windows.error)
        n = len(pert.varying)
        text = f"PERT error windows {windows} ({n} varying parameter{'' if n == 1 else 's'})"
        if pert.windows.normalisation is not None:
            w = pert.windows.normalisation
            text += f"; normalisation window {w.low}-{w.high}"
        return text
    low, high = region
    return f"REGION channels {low}-{high}"


def _export_target(args: ArgReader) -> Path:
    """The output file EXPORT and EXPORTCMP write: a bare name gets ``.txt``."""
    target = Path(args.token("an output file"))
    args.done()
    return target if target.suffix else target.with_suffix(".txt")


def _export_delimiter(target: Path) -> str:
    return "," if target.suffix.lower() == ".csv" else "\t"


def _export_buffer_lines(session, index: int, data, what: str) -> list[str]:
    """The header lines EXPORT and EXPORTCMP share: every parameter needed to
    read a buffer's columns."""
    import datetime

    from ... import __version__
    from ...model.detector import yield_normalisation

    c, g, m, b = data.calibration, data.geometry, data.measurement, data.beam
    source = str(data.path) if data.path is not None else data.name
    stem = plotting.buffer_stem(data) or f"buffer {index}"
    factor = yield_normalisation(m)
    lines = [
        f"pyRUMP {__version__} {what} export, {datetime.date.today().isoformat()}",
        f"Data           {stem}  ({source}, buffer {index})",
        f"Date           {data.date}" if data.date else None,
        f"Beam           {_wrascii_beam_code(session, b)}  {b.e0_MeV:.6f} MeV",
        f"Geometry       {_WRASCII_GEOMETRY_NAMES.get(g.kind, '??')}"
        f"  theta {g.theta:.6f}  phi {g.phi:.6f}  psi {g.psi:.6f} deg",
        f"Conversion     {c.kevch:.6f} keV/ch  offset {c.kev0:.6f} keV  choff {c.first:g}",
        f"Detector       FWHM {m.fwhm_keV:.6f} keV  omega {m.omega_msr:.6f} msr"
        f"  tau {m.tau_us:.6f} us",
        f"Dose           charge {m.charge_uC:.6f} uC  current {m.current_nA:.6f} nA"
        f"  corr {m.correction:.6f}",
        f"Normalisation  divide counts by {factor:.6g} for counts/msr/uC"
        if factor else "Normalisation  n/a",
    ]
    return [line for line in lines if line is not None]


def _export_sample_lines(session) -> list[str]:
    """The physics settings and the sample, as entered and in 1e15 at/cm^2 --
    what the simulation in an export was computed from."""
    from ...script.lcm import areal_structure_label, structure_label

    normalize = session.plot.composition_fraction
    areal = areal_structure_label(
        session.script, session.table, session.densities, normalize=normalize
    )
    return [
        f"Physics        FAITHFUL {'on' if session.settings.faithful else 'off'}"
        f"  SCREENING {session.settings.screening.name}",
        f"Sample         {structure_label(session.script, normalize=normalize)}",
        f"Areal density  {areal}  (1e15 at/cm2)",
    ]


def _exportcmp_comments(session, index: int, data, gof: str, region) -> list[str]:
    """EXPORTCMP's header: every parameter needed to read the columns, plus
    the sample and the goodness of fit."""
    return [
        *_export_buffer_lines(session, index, data, "COMPARE"),
        *_export_sample_lines(session),
        f"GOF            {gof} over {_fit_window_description(session, region)}",
        "energy_keV is the lower edge of each channel; residual is the Poisson",
        "residual in sigma (nan where the simulation is zero)",
    ]


def cmd_exportcmp(session, args: ArgReader) -> None:
    """``EXPORTCMP <file>`` (synonym ``EC``) -- write what COMPARE shows as
    plain columns for other programs: channel, energy, the active buffer's
    counts, the simulation, their difference and the Poisson residual, under
    a ``#``-commented header of parameters, physics, sample and goodness of
    fit.

    A pyRUMP-only addition, write-only -- nothing reads it back. Always raw
    counts, and a count-based chi-square, whatever NORMALIZE says; the header
    gives the factor to convert. ``.csv`` is comma-separated, anything else
    tab-separated, and a bare filename gets ``.txt``. Buffer 0 is refreshed
    first if the sample changed, and no plot needs to be on screen. With
    PIXE's PAIR ON and a PIXE spectrum in the buffer, the PIXE comparison is
    written too, as ``<file>_pixe``.
    """
    from ...fit.objective import poisson_residuals
    from ...io.ascii import write_columns

    target = _export_target(args)
    index = session.buffers.active
    if index == 0:
        raise CommandError(
            "EXPORTCMP compares a data buffer with the simulation: POINTAT a data buffer first"
        )
    data = session.buffers.require_active()
    theory = session.simulation()

    n_channels = min(data.n_channels, theory.n_channels)
    try:
        region = session.plot.region(n_channels)
    except ValueError as error:
        raise CommandError(str(error)) from None
    gof = plotting.goodness_of_fit(session, data, theory, n_channels, region, raw=True)

    counts = np.asarray(data.spectrum.counts, dtype=np.float64)[:n_channels]
    simulation = np.asarray(theory.spectrum.counts, dtype=np.float64)[:n_channels]
    residual, _ = poisson_residuals(counts, simulation)
    residual[simulation <= 0] = np.nan

    write_columns(
        target,
        {
            "channel": np.arange(n_channels),
            "energy_keV": data.spectrum.energies[:n_channels],
            "counts": counts,
            "simulation": simulation,
            "diff": counts - simulation,
            "residual": residual,
        },
        comments=_exportcmp_comments(session, index, data, gof, region),
        delimiter=_export_delimiter(target),
        formats={"channel": "d", "energy_keV": ".4f"},
    )
    print(f"wrote {target}: {n_channels} channels, {gof}")
    from .pixe import paired_export

    paired_export(session, target, compare=True)


def cmd_export(session, args: ArgReader) -> None:
    """``EXPORT <file>`` -- write the active buffer as plain columns for
    other programs: channel, energy, counts and the Poisson error
    sqrt(counts), under the same ``#``-commented parameter header as
    EXPORTCMP.

    A pyRUMP-only addition, write-only -- WRASCII is the text form `GET`
    reads back. Always raw counts; the header gives the NORMALIZE factor.
    Buffer 0 exports the simulation, recomputed first if the sample changed,
    and its header adds the physics settings and the sample. ``.csv`` is
    comma-separated, anything else tab-separated, and a bare filename gets
    ``.txt``. With PIXE's PAIR ON and a PIXE spectrum in the buffer, the
    PIXE spectrum is written too, as ``<file>_pixe``.
    """
    from ...io.ascii import write_columns

    target = _export_target(args)
    index = session.buffers.active
    data = session.simulation() if index == 0 else session.buffers.require_active()

    counts = np.asarray(data.spectrum.counts, dtype=np.float64)
    comments = _export_buffer_lines(session, index, data, "buffer")
    if index == 0:
        comments += _export_sample_lines(session)
    comments.append("energy_keV is the lower edge of each channel; error is sqrt(counts)")
    write_columns(
        target,
        {
            "channel": np.arange(counts.size),
            "energy_keV": data.spectrum.energies[: counts.size],
            "counts": counts,
            "error": np.sqrt(np.clip(counts, 0.0, None)),
        },
        comments=comments,
        delimiter=_export_delimiter(target),
        formats={"channel": "d", "energy_keV": ".4f"},
    )
    print(f"wrote {target}: {counts.size} channels from buffer {index}")
    from .pixe import paired_export

    paired_export(session, target, compare=False)


def cmd_figsave(session, args: ArgReader) -> None:
    """``FIGSAVE <file>`` (synonym ``HCOPY``) -- save the current plot to an
    image file.

    A pyRUMP-only addition: original RUMP drove a real plotter/GENPLOT
    hardcopy device for this, but matplotlib is already a pyRUMP-only
    substitution for that whole display layer (see the module docstring),
    so there is no legacy command to match. The image format is whatever
    matplotlib infers from the extension (``.png`` default, also ``.pdf``,
    ``.svg``, ...); raster formats are written at ``FIGSAVE_DPI``.

    The RBS window is saved as ``<name>_rbs.<ext>``; with PIXE's ``PAIR ON``
    and the PIXE window open, the PIXE window too, next to it as
    ``<name>_pixe.<ext>`` -- the two spectra of one run belong together.
    The PIXE prompt's own FIGSAVE saves the PIXE window alone.
    """
    path = Path(args.token("an output image file"))
    args.done()
    for written in save_figures(session, path):
        print(f"wrote {written}")


def figure_paths(target: Path) -> tuple[Path, Path]:
    """FIGSAVE's files for ``target``: ``fit`` -> ``fit_rbs.png`` and
    ``fit_pixe.png``. A name already ending in ``_rbs`` keeps it once."""
    if not target.suffix:
        target = target.with_suffix(".png")
    stem = target.stem
    if stem.lower().endswith("_rbs"):
        stem = stem[: -len("_rbs")]
    return (
        target.with_name(f"{stem}_rbs{target.suffix}"),
        target.with_name(f"{stem}_pixe{target.suffix}"),
    )


def save_figures(session, target: Path) -> list[Path]:
    """What FIGSAVE writes -- the RBS window, and the PIXE window with
    ``PAIR ON`` when it is open -- returning the files written. SNAPSHOT
    saves its plots through this too."""
    from .. import pixe_plotting

    if session.figure is None:
        raise CommandError("nothing plotted yet -- PLOT or COMPARE first")
    rbs, pixe = figure_paths(Path(target))
    session.figure.savefig(rbs, dpi=FIGSAVE_DPI)
    written = [rbs]
    if session.pixe.pair and pixe_plotting.is_open(session):
        session.pixe.figure.savefig(pixe, dpi=FIGSAVE_DPI)
        written.append(pixe)
    return written


def cmd_display(session, args: ArgReader) -> None:
    """``DISPLAY [<depth> [<unit>]]`` -- plot the composition of the SIM
    sample against depth: all of it, or down to ``<depth>``.

    The depth takes SIM THICKNESS's units, ``A`` unless given (``nm``,
    ``um``, ``/CM2``); a length is converted layer by layer with each
    layer's own density (:func:`~pyrump.script.lcm.depth_to_areal`). The
    axis stays in 1e15 at/cm^2. RUMP's own DISPLAY (``SimDrawSample``) was
    an empty stub.
    """
    from ...plot.spectra import plot_depth_profile
    from ...script.lcm import depth_to_areal, to_sample
    from ...sim.engine import build_sample_grid

    depth = unit = None
    if args:
        depth = args.number("a depth")
        unit = args.optional() or "A"
        if depth <= 0:
            raise CommandError("display: the depth must be positive")
    args.done()
    if not session.script.layers:
        raise CommandError("no sample described: use SIM to build one")
    cut = None
    if depth is not None:
        try:
            cut = depth_to_areal(session.script, session.table, depth, unit, session.densities)
        except ValueError as error:
            raise CommandError(f"display: {error}") from None

    plotting.require_matplotlib()
    sample = to_sample(session.script, session.table, session.densities)
    reference = _reference(session)
    grid = build_sample_grid(sample, reference.geometry, session.table)

    figure, ax = plotting.figure_for(session)
    ax.clear()
    plot_depth_profile(grid, list(session.script.elements), ax=ax)
    total = float(grid.depth[-1])
    if cut is not None and cut < total:
        ax.set_xlim(0, cut)
        print(f"  depth 0-{depth:g} {unit} = 0-{cut:.4g} /CM2 of the sample's {total:.6g}")
    ax.set_title(session.script.description or "Sample depth profile")
    session.traces = []
    plotting.show(figure)


def cmd_region(session, args: ArgReader) -> None:
    """``REGION lo hi`` -- set the channel range shown."""
    if not args:
        print(session.plot.describe())
        return
    low = args.integer("the first channel")
    high = args.integer("the last channel")
    args.done()
    if high <= low:
        raise CommandError(f"empty region: {low} to {high}")
    session.plot.low, session.plot.high = low, high
    if session.traces:
        plotting.draw(session)


def cmd_expand(session, args: ArgReader) -> None:
    """``EXPAND lo hi`` -- narrow the region to a subset of the current one
    and replot.

    Limits given high-to-low are swapped, as RP_EXPAND's ``OrderPair`` does
    (aplot.c:334). Everything is checked before the region is stored, so a
    rejected EXPAND leaves the plot as it was.
    """
    low = args.integer("the first channel")
    high = args.integer("the last channel")
    args.done()
    if not session.traces:
        raise CommandError("EXPAND: nothing plotted yet -- PLOT first, or use REGION")
    low, high = min(low, high), max(low, high)
    if high == low:
        raise CommandError(f"empty region: {low} to {high}")
    current_low = session.plot.low or 0
    current_high = session.plot.high
    if low < current_low or (current_high is not None and high > current_high):
        raise CommandError(
            f"EXPAND takes a subset of the current region "
            f"({current_low} to {current_high if current_high is not None else 'end'})"
        )
    session.plot.low, session.plot.high = low, high
    plotting.draw(session)


def cmd_counts(session, args: ArgReader) -> None:
    """``COUNTS lo [hi]`` -- set the yield range shown."""
    if not args:
        print(session.plot.describe())
        return
    low = args.number("the lowest yield")
    high = args.optional_number()
    args.done()
    if high is None:
        low, high = 0.0, low
    session.plot.ylow, session.plot.yhigh = low, high
    if session.traces:
        plotting.draw(session)


def cmd_blowup(session, args: ArgReader) -> None:
    """``BLOWUP <max>`` -- expand the vertical scale, shorthand for
    ``COUNTS 0 <max>``."""
    ceiling = args.number("the maximum yield")
    args.done()
    session.plot.ylow, session.plot.yhigh = 0.0, ceiling
    plotting.draw(session)


def _scale(name):
    def handler(session, args: ArgReader) -> None:
        args.done()
        session.plot.yscale = name
        if session.traces:
            plotting.draw(session)
        else:
            print(f"yield axis is {name}")

    return handler


def _flag(attribute, value, message):
    def handler(session, args: ArgReader) -> None:
        args.done()
        setattr(session.plot, attribute, value)
        if session.traces:
            plotting.draw(session)
        else:
            print(message)

    return handler


def cmd_labels(session, args: ArgReader) -> None:
    """``LABELS [off]`` -- axis labels on or off."""
    token = args.optional()
    args.done()
    session.plot.labels = token is None or token.lower() not in ("off", "no", "none")
    if session.traces:
        plotting.draw(session)
    print(f"labels {'on' if session.plot.labels else 'off'}")


def cmd_markers(session, args: ArgReader) -> None:
    """``MARKERS [ON|OFF]`` -- mark the surface edge of every element in the
    SIM sample on the RBS plot, where ELEMENT would put it, the way the PIXE
    window's MARKERS labels the sample's X-ray lines. They follow the sample
    and stay through every redraw until MARKERS OFF. Off by default."""
    token = args.optional()
    args.done()
    if token is not None:
        if token.lower() not in ("on", "off"):
            raise CommandError("MARKERS: expected ON or OFF")
        session.plot.markers = token.lower() == "on"
    if session.traces:
        plotting.draw(session)
    print(f"markers {'on' if session.plot.markers else 'off'}")


def cmd_structlabel(session, args: ArgReader) -> None:
    """``STRUCTLABEL [off]`` -- show the SIM sample's layer structure instead
    of the literal "SIM" in the simulation's legend entry -- everywhere
    PLOT/OVERLAY/SPLOT/COMPARE draw it, via plotting.buffer_label's single
    hook on buffer 0."""
    token = args.optional()
    args.done()
    session.plot.structure_labels = token is None or token.lower() not in ("off", "no", "none")
    if session.traces:
        plotting.draw(session)
    print(f"structure labels {'on' if session.plot.structure_labels else 'off'}")


def cmd_compfrac(session, args: ArgReader) -> None:
    """``COMPFRAC [off]`` -- show each layer's composition as atomic fraction
    (summing to 1) instead of raw stoichiometry -- "Mn 0.75 Pt 0.25"
    instead of "Mn 3 Pt 1". Affects STRUCTLABEL's layer structure and the
    SIM/PERT SHOW table alike -- except SHOW in MODE ATOMS, which keeps each
    element's 1e15 at/cm^2 (the fractions are in its brackets). Cosmetic only: it reformats the display,
    nothing the SIM sample or PERT fit parameters actually store
    (script/lcm.py's normalized_composition)."""
    token = args.optional()
    args.done()
    session.plot.composition_fraction = token is None or token.lower() not in ("off", "no", "none")
    if session.traces:
        plotting.draw(session)
    print(f"composition fraction {'on' if session.plot.composition_fraction else 'off'}")


def cmd_faithful(session, args: ArgReader) -> None:
    """``FAITHFUL [on|off]`` -- bug-for-bug vs corrected physics."""
    token = args.optional()
    args.done()
    session.settings.faithful = token is None or token.lower() not in ("off", "no", "none")
    session.touch()  # buffer 0's energy-loss expansion depends on this
    print(f"faithful mode is {'on' if session.settings.faithful else 'off'}")


def cmd_screening(session, args: ArgReader) -> None:
    """``SCREENING [none|lecuyer|andersen]`` -- select the Rutherford
    screening correction. LECUYER is RUMP's own and the default. ANDERSEN is a pyRUMP
    addition (Andersen et al., Phys. Rev. A 21 (1980) 1891) -- more accurate
    at forward angles, but with no RUMP oracle to validate it against, and
    per its own literature, may be inaccurate below a few hundred keV or at
    small scattering angles."""
    token = args.optional()
    args.done()
    if token is not None:
        try:
            session.settings.screening = ScreeningModel[token.upper()]
        except KeyError:
            names = ", ".join(m.name for m in ScreeningModel)
            raise CommandError(
                f"unknown screening model {token!r}; choose from {names}"
            ) from None
        session.touch()  # buffer 0's cross-section depends on this
    print(f"screening is {session.settings.screening.name}")


def cmd_parms(session, args: ArgReader) -> None:
    args.done()
    print(session.plot.describe())
    print(f"  Live       {'on' if session.live else 'off'}")
    # LexSystem's U_PARM case prints the working directory too (system.c:312).
    print(f"  Directory  {Path.cwd()}")
    if session.log_file is not None:
        print(f"  Script     {getattr(session.log_file, 'name', '(open)')}")


def cmd_axis(session, args: ArgReader) -> None:
    """Draw the axes with no data."""
    args.done()
    figure, ax = plotting.figure_for(session)
    ax.clear()
    session.traces = []
    ax.set_xlabel("Energy (keV)" if session.plot.energy_axis else "Channel")
    ax.set_ylabel("Counts")
    plotting.show(figure)


def cmd_energy(session, args: ArgReader) -> None:
    """``ENERGY [off]`` -- switch the x axis between channel (RUMP's
    default) and energy."""
    token = args.optional()
    args.done()
    session.plot.energy_axis = token is None or token.lower() not in ("off", "no")
    if session.traces:
        plotting.draw(session)
    print(f"x axis is {'energy' if session.plot.energy_axis else 'channel'}")


def _integral_report(session, result) -> None:
    label = "Interpolated" if session.integration_interp else "Discrete"
    print(f"  {label} integration on buffer {session.buffers.active}")
    print(
        f"  Region: {result.lo_channel:6.1f} to {result.hi_channel:6.1f}"
        f"  Gross: {result.gross:11.2f}  Net: {result.net:11.2f}  (#/uC/msr)"
    )


def cmd_integral(session, args: ArgReader) -> None:
    """``INTEGRAL lo hi`` -- gross/net counts over a channel range.

    ``RbsThickn``'s ``TH_INT`` (anlytc.c:349-351): reports gross and
    background-corrected net counts in normalized-yield units, honoring
    INTSET's rounding mode. Region bounds are plain 0-based channel indices,
    not RUMP's own ``first``-relative channel numbers.
    """
    from ...analysis.integration import integrate_region

    low = args.number("the first channel")
    high = args.number("the last channel")
    args.done()
    buffer = session.buffers.require_active()
    try:
        result = integrate_region(buffer, low, high, interp=session.integration_interp)
    except ValueError as error:
        raise CommandError(f"integral: {error}") from None
    _integral_report(session, result)


def cmd_thickness_analysis(session, args: ArgReader) -> None:
    """``THICKNESS lo hi element`` -- INTEGRAL plus a thickness conversion.

    ``RbsThickn``'s ``TH_THK`` (anlytc.c:353-356): surface-approximation
    thickness in atoms/cm^2 and Angstroms, plus (if ``INTSET`` is in
    ESTIMATED or QUERY mode) a second, energy-loss-ratio "compensated" pass.
    """
    from ...analysis.integration import integrate_region

    low = args.number("the first channel")
    high = args.number("the last channel")
    token = args.token("an element")
    alpha = args.number("a value for alpha") if session.integration_qmode == 2 else None
    args.done()

    buffer = session.buffers.require_active()
    try:
        result = integrate_region(
            buffer, low, high, interp=session.integration_interp,
            registry=session.registry, table=session.table, target_token=token,
            qmode=session.integration_qmode, alpha_override=alpha,
        )
    except (KeyError, ValueError) as error:
        raise CommandError(f"thickness: {error}") from None

    _integral_report(session, result)
    t = result.thickness
    print(f"  {token} surface approximation, density {t.density_g_cc:5.2f} g/cc")
    print(f"   (Gross) {t.gross_atoms_cm2:11.4e} Atoms/cm**2 ({t.gross_angstrom:7.1f} Angstroms)")
    print(f"   ( Net ) {t.net_atoms_cm2:11.4e} Atoms/cm**2 ({t.net_angstrom:7.1f} Angstroms)")
    if t.compensated is not None:
        c = t.compensated
        print("  Compensated calculation (Chu et al. page 65)")
        print(
            f"   (Gross) {c.gross_atoms_cm2:11.4e} Atoms/cm**2 ({c.gross_angstrom:7.1f} Angstroms)"
        )
        print(
            f"   ( Net ) {c.net_atoms_cm2:11.4e} Atoms/cm**2 ({c.net_angstrom:7.1f} Angstroms)"
        )


def cmd_intset(session, args: ArgReader) -> None:
    """``INTSET [Round|Interp|Surface|Estimated|Query|?]``.

    The two mode flags ``RbsThickn`` shares across INTEGRAL/THICKNESS
    (anlytc.c:1513-1541) -- rounding (discrete vs interpolated) and how
    THICKNESS's compensated pass picks its alpha.
    """
    token = args.optional()
    args.done()
    choice = (token or "?").strip().lower()
    if choice.startswith("i"):
        session.integration_interp = True
    elif choice.startswith("r"):
        session.integration_interp = False
    elif choice.startswith("s"):
        session.integration_qmode = 0
    elif choice.startswith("e"):
        session.integration_qmode = 1
    elif choice.startswith("q"):
        session.integration_qmode = 2
    elif choice == "?":
        interp, qmode = session.integration_interp, session.integration_qmode
        print(
            "  current mode - single letter command - explanation of mode\n"
            f"  {'*' if not interp else ' '} R - integrals are rounded to nearest channel\n"
            f"  {'*' if interp else ' '} I - integrals are interpolated between channels\n"
            f"  {'*' if qmode == 0 else ' '} S - thickness calculation based on surface "
            "approximation only\n"
            f"  {'*' if qmode == 1 else ' '} E - compensated thickness calculation with an "
            "estimated alpha\n"
            f"  {'*' if qmode == 2 else ' '} Q - compensated thickness calculation with query "
            "for alpha"
        )
    else:
        raise CommandError(f"intset: unrecognized mode {token!r}; use INTSET ? for help")


def mode_help(session) -> str:
    """The current thickness MODE and an example of each, for ``HELP MODE``."""
    return "\n".join([
        f"  now:   {session.thickness_mode.upper()}",
        "  COMP example:   THICK 500 A",
        "                  COMP Mn 1 Pt 1 /",
        "  ATOMS example:  ATOMS Mn 150 Pt 150 /   (1e15 at/cm^2 per element)",
    ])


def needs_mode(mode: str):
    """Gate a SIM/PERT handler on ``session.thickness_mode`` (see ``MODE``).

    The wrapped handler carries ``requires_mode`` so :func:`describe_topic`
    can say, for ``HELP <name>``, whether it is usable right now.
    """

    def wrap(handler):
        @functools.wraps(handler)
        def gated(session, args: ArgReader) -> None:
            if session.thickness_mode != mode:
                raise CommandError(
                    f"{args.command.upper()} needs MODE {mode.upper()} "
                    f"(currently {session.thickness_mode}) -- switch with "
                    f"MODE {mode.upper()}"
                )
            handler(session, args)

        gated.requires_mode = mode
        return gated

    return wrap


def cmd_mode(session, args: ArgReader) -> None:
    """``MODE [Comp|Atoms]`` -- how SIM/PERT describe a layer's thickness.

    A pyRUMP-only addition, not part of legacy RUMP. ``Comp`` is RUMP's own
    convention: a physical thickness (normally Angstroms) split across
    elements by stoichiometric ratio -- SIM/PERT's THICKNESS and COMPOSITION.
    ``Atoms`` instead holds each element's own areal density directly in
    COMPOSITION, with THICKNESS just their sum in ``/CM2`` -- SIM/PERT's
    ATOMS (see ``SIM ATOMS``). Only one set of commands is usable at a time,
    gated by this setting, so a fit can never mix the two conventions on the
    same layer.

    Switching actually recalculates every layer between the two conventions
    (:func:`pyrump.script.lcm.recalculate_thickness_mode`), through each
    layer's own atomic density -- not a relabelling -- so the simulated
    spectrum is unchanged either way. PERT selections made for the old mode
    (THICKNESS/COMPOSITION, or ATOMS) no longer fit the converted layers,
    so they are dropped, and MODE says which. With no argument, prints the
    current mode.
    """
    token = args.optional()
    args.done()
    if token is None:
        print(f"  mode: {session.thickness_mode}")
        return
    choice = token.strip().lower()
    if choice not in ("comp", "atoms"):
        raise CommandError(f"mode: unrecognized mode {token!r}; use COMP or ATOMS")
    if choice == session.thickness_mode:
        print(f"  mode: {choice} (unchanged)")
        return

    from ...script.lcm import recalculate_thickness_mode
    from .pert import drop_other_mode

    changed = recalculate_thickness_mode(
        session.script, session.table, session.densities, to_atoms=(choice == "atoms")
    )
    session.thickness_mode = choice
    session.touch()
    if changed:
        target = "atoms/cm^2" if choice == "atoms" else "Angstroms"
        print(f"  recalculated {changed} layer(s) to {target} (density-based)")
    print(f"  mode: {choice}")
    dropped = drop_other_mode(session, choice)
    if dropped:
        print(dropped)


def cmd_element(session, args: ArgReader) -> None:
    """``ELEMENT el [el ...]`` -- expected energy/channel of each surface edge.

    ``RbsQueryElement``/``RbsKappa`` per element (anlytc.c:208-254), each edge
    then ticked onto the plot if one is showing (see
    :func:`~pyrump.shell.plotting.mark_element`). RUMP's optional
    cursor-driven marker height is dropped; the ticks hang from the top
    edge, styled like MARKERS' and the PIXE window's line markers.

    With PIXE on, each element's main X-ray lines follow, with their energy
    and PIXE channel, and are marked on the PIXE plot too (see
    :func:`~pyrump.shell.pixe_plotting.mark_elements`).
    """
    from ...analysis.elements import matrix_result

    tokens: list[str] = []
    while args:
        tokens.append(args.token())
    if not tokens:
        raise CommandError("element: expected one or more element names")

    buffer = session.buffers.require_active()
    marks: list[tuple[float, float, str]] = []
    xray_elements: list[tuple[int, str]] = []
    for token in tokens:
        try:
            result = matrix_result(buffer, session.table, session.registry, token)
        except (KeyError, ValueError) as error:
            raise CommandError(f"element: {error}") from None
        if session.pixe.enabled and (result.z, result.symbol) not in xray_elements:
            xray_elements.append((result.z, result.symbol))
        if result.k == 0.0:
            print(f"  {result.symbol:2s}  Z={result.z:2d}  Mass={result.mass:7.3f}"
                  "  scattering event cannot occur")
            _print_xray_lines(session, buffer, result.z)
            continue
        print(
            f"  {result.symbol:2s}  Z={result.z:2d}  Mass={result.mass:7.3f}"
            f"  K(ion)={result.k:6.4f}  Energy={result.energy_keV:8.1f} keV"
            f"  Channel={result.channel:8.3f}"
        )
        _print_xray_lines(session, buffer, result.z)
        marks.append((result.energy_keV, result.channel,
                      plotting.edge_label(result.symbol, result.mass_number)))
    if marks:
        plotting.mark_element(session, marks)
    if xray_elements:
        from .. import pixe_plotting

        pixe_plotting.mark_elements(session, xray_elements)


def _print_xray_lines(session, buffer, z: int) -> None:
    """With PIXE on, the element's main X-ray lines under ELEMENT's RBS
    line: energy, and channel on the PIXE plot's channel axis (the active
    buffer's PIXE calibration, or PIXE CALIB's)."""
    if not session.pixe.enabled:
        return
    from ...pixe.atomic import atomic_data

    pixe = getattr(buffer, "pixe", None)
    calibration = pixe.calibration if pixe is not None else session.pixe.calibration
    low, high = calibration.edge_energy([0, calibration.npt])
    lines = [
        f"{group.label} {group.energy_keV:.3f} keV ch "
        f"{(group.energy_keV - calibration.kev0) / calibration.kevch:.1f}"
        for group in atomic_data().line_groups(z)
        if low <= group.energy_keV < high
    ]
    if not lines:
        print("      X-rays  (none within the PIXE spectrum)")
        return
    for start in range(0, len(lines), 3):
        label = "X-rays" if start == 0 else ""
        print(f"      {label:6s}  " + "   ".join(lines[start:start + 3]))


def cmd_matrix(session, args: ArgReader) -> None:
    """``MATRIX el`` -- expected energy, channel and matrix height.

    ``RbsSigma``/``RbsEpsilon`` combined into a predicted step height
    (anlytc.c:258-275), crosshaired onto the plot if one is showing (see
    :func:`~pyrump.shell.plotting.mark_matrix`).
    """
    from ...analysis.elements import matrix_result

    token = args.token("an element")
    args.done()
    buffer = session.buffers.require_active()
    try:
        result = matrix_result(buffer, session.table, session.registry, token)
    except (KeyError, ValueError) as error:
        raise CommandError(f"matrix: {error}") from None
    if result.height is None:
        raise CommandError(f"matrix: scattering event cannot occur for {result.symbol}")
    print(
        f"  {result.symbol} expected at {result.energy_keV:8.1f} keV"
        f" ({result.channel:6.1f}) and height {result.height:8.3f}"
    )
    plotting.mark_matrix(
        session, buffer, result.energy_keV, result.channel, result.height, result.symbol
    )


def cmd_whatisit(session, args: ArgReader) -> None:
    """``WHATISIT <channel>`` -- identify elements near a channel.

    ``RbsLocate`` (anlytc.c:1398): the best-matching element by predicted
    surface-edge energy, plus its 2 neighbors on each side by Z, marked on
    the plot the same way if one is showing (see :func:`~pyrump.shell.plotting.mark_whatisit`).
    """
    from ...analysis.elements import locate_candidates

    channel = args.number("a channel number")
    args.done()
    buffer = session.buffers.require_active()
    target_keV = float(buffer.calibration.edge_energy(channel))
    try:
        candidates = locate_candidates(buffer, session.table, target_keV)
    except ValueError as error:
        raise CommandError(f"whatisit: {error}") from None
    print(f"  near channel {channel:g} ({target_keV:.1f} keV):")
    for candidate in candidates:
        print(
            f"    {candidate.symbol:2s} (Z={candidate.z:2d})"
            f"  {candidate.energy_keV:8.1f} keV  channel {candidate.channel:7.2f}"
        )
    if not plotting.mark_whatisit(session, candidates, target_keV):
        print("  Plot device not enabled. (LOCATE)")


def cmd_info(session, args: ArgReader) -> None:
    """``INFO el`` -- density, K, cross section, stopping factors, isotopes.

    ``AN_INFO`` (anlytc.c:290-345), the fullest of the per-element reports.
    """
    from ...analysis.elements import matrix_result, resolve_element

    token = args.token("an element")
    args.done()
    buffer = session.buffers.require_active()
    try:
        element, mass, _ = resolve_element(session.table, token)
        result = matrix_result(buffer, session.table, session.registry, token)
    except (KeyError, ValueError) as error:
        raise CommandError(f"info: {error}") from None

    density_g_cc = element.atomic_density / 6.022e23 * mass
    print("-----------------------------------------------------")
    print(
        f"{element.symbol:2s}  Z: {element.z:2d}  Mass: {mass:6.2f}"
        f"  Density: {element.atomic_density:11.4e} at/cc ({density_g_cc:5.2f} g/cc)"
    )
    print(
        f"Parameters: Energy {buffer.beam.e0_MeV * 1000.0:8.1f} keV"
        f"  Theta{buffer.geometry.theta:6.2f}     Phi{buffer.geometry.phi:7.2f}"
    )
    c = buffer.calibration
    print(f"            keV/channel{c.kevch:6.3f}     keV(0){c.kev0:8.3f}")
    if result.k == 0.0:
        print("Scattering event cannot occur")
        return
    print(
        f"Surface Scattering:          {result.k:6.4f} at {result.energy_keV:8.1f} keV"
        f" (Channel: {result.channel:5.1f})"
    )
    if result.height is not None:
        print(f"Matrix scattering height:    {result.height:6.2f} Counts/uC/keV/msr")
        print(f"Scattering cross section:    {result.cross_section_barns:7.3f} (1E-24 cm2/ster)")
        # eps in "1e-15 eV-cm2" display units, then to eV/A -- anlytc.c:341-344.
        eps_display = result.epsilon_eVcm2 * 1e15
        eps_eVA = eps_display * element.atomic_density * 1e-23
        print(
            f"Stopping Factors:            [e] = {eps_display:5.1f} (1E-15 eV-cm2)"
            f"   [S] = {eps_eVA:5.1f} eV/A"
        )
    print()
    for isotope in element.isotopes:
        if isotope.mass <= 0:
            break
        print(f"  Mass: {isotope.mass:6.2f}  Abundance: {isotope.fraction:7.5f}")


def cmd_width_thick(session, args: ArgReader) -> None:
    """``WIDTH_THICK ch1 ch2 element`` -- thickness from a peak's half-height width.

    The energy-loss-ratio method (Chu et al. p.65), from two half-height
    channel positions instead of a whole region (anlytc.c:513-552).
    """
    from ...analysis.elements import cosines, cross_section_barns, kappa, resolve_element, stopper

    ch1 = args.number("the first half-height channel")
    ch2 = args.number("the second half-height channel")
    token = args.token("an element")
    args.done()

    buffer = session.buffers.require_active()
    e1_MeV = float(buffer.calibration.edge_energy(ch1)) / 1000.0
    e2_MeV = float(buffer.calibration.edge_energy(ch2)) / 1000.0
    width_MeV = abs(e2_MeV - e1_MeV)

    try:
        element, mass, _ = resolve_element(session.table, token)
    except (KeyError, ValueError) as error:
        raise CommandError(f"width_thick: {error}") from None

    z1, m1, e0 = buffer.beam.z, buffer.beam.mass, buffer.beam.e0_MeV
    angle = buffer.geometry.scattering_angle
    k = kappa(m1, mass, angle)
    if k == 0.0:
        raise CommandError(f"width_thick: scattering event cannot occur for {element.symbol}")
    cosin, cosout = cosines(buffer.geometry)
    registry = session.registry
    alpha = (
        stopper(registry, z1, m1, element.z, k * e0)
        / stopper(registry, z1, m1, element.z, e0)
        * cosin / cosout
    )

    e_in_mean = e0 - 0.5 * width_MeV / (k + alpha)
    e_out_mean = k * e0 - 0.5 * width_MeV * alpha / (k + alpha)
    mean_stopping = (
        k * stopper(registry, z1, m1, element.z, e_in_mean) / cosin
        + stopper(registry, z1, m1, element.z, e_out_mean) / cosout
    )
    mean_stopping *= 1e15  # "1e-15 eV-cm2" display units, anlytc.c:539

    density = element.atomic_density if element.atomic_density > 0 else 1.0e22
    stopping_eVA = mean_stopping * density * 1e-23

    width_eV = width_MeV * 1.0e6
    areal_density = width_eV / mean_stopping * 1e15
    thickness_A = width_eV / stopping_eVA

    sigma = cross_section_barns(z1, m1, element.z, mass, angle, e0 * 1000.0)
    # anlytc.c prints mean_stopping under this header -- a mislabel in the
    # original (it is epsilon, not a cross section); reproduced as-is.
    print(f"  Scattering cross section: {mean_stopping:7.3f}  (sigma = {sigma:.3f} barns/sr)")
    print(f"  Width: {width_eV:9.1f} eV")
    print(f"  Areal density: {areal_density:11.4e} Atoms/cm**2")
    print(f"  Thickness: {thickness_A:9.1f} Angstroms")


def cmd_calibrate(session, args: ArgReader) -> None:
    """``CALIBRATE ch1 el1 ch2 el2 [energy_eV marker_channel]``.

    Two-point energy calibration (anlytc.c:564-612): two (channel, element)
    pairs fix the K-vs-channel line; an optional third, precisely-known
    marker energy also fixes the absolute beam energy.
    """
    from ...analysis.elements import kappa, resolve_element

    ch1 = args.number("the first peak's channel")
    el1 = args.token("the first element")
    ch2 = args.number("the second peak's channel")
    el2 = args.token("the second element")
    marker_energy = args.optional_number()
    marker_channel = args.number("the marker's channel") if marker_energy is not None else None
    args.done()

    if abs(ch2 - ch1) < 2:
        raise CommandError("calibrate: needs two DIFFERENT channel positions")

    buffer = session.buffers.require_active()
    try:
        _, mass1, _ = resolve_element(session.table, el1)
        _, mass2, _ = resolve_element(session.table, el2)
    except (KeyError, ValueError) as error:
        raise CommandError(f"calibrate: {error}") from None

    angle = buffer.geometry.scattering_angle
    kh1 = kappa(buffer.beam.mass, mass1, angle)
    kh2 = kappa(buffer.beam.mass, mass2, angle)
    if abs(kh1 - kh2) < 0.001:
        raise CommandError("calibrate: needs two DIFFERENT elements")

    slope = (kh1 - kh2) / (ch1 - ch2)
    e0 = buffer.beam.e0_MeV
    if marker_energy is not None:
        e0 = 0.001 * marker_energy / (kh2 + slope * (marker_channel - ch2))

    kevch = 1000.0 * slope * e0
    kev0 = 1000.0 * kh1 * e0 - ch1 * kevch

    buffer.beam.e0_MeV = e0
    buffer.set_calibration(kevch=kevch, kev0=kev0)
    session.touch()
    print(f"  Energy={e0:.4f} MeV    Conversion:{kevch:.4f} keV/ch   {kev0:.4f} keV(0)")


def cmd_background(session, args: ArgReader) -> None:
    """``BACKGROUND lo1 hi1 lo2 hi2 order [-inplace] [-noplot]``.

    ``RbsBackground`` (anlytc.c:1011): weighted polynomial fit of the two
    flanking regions, subtracted across the whole span including the peak.
    Defaults to a new, cropped buffer (RUMP's ``.cut`` convention);
    ``-inplace`` subtracts on the active buffer instead.
    """
    from ...analysis.background import fit_background

    i0 = args.integer("the start of the lower flanking region")
    i1 = args.integer("the end of the lower flanking region")
    i2 = args.integer("the start of the upper flanking region")
    i3 = args.integer("the end of the upper flanking region")
    order = args.integer("the polynomial order")
    inplace = False
    noplot = False
    while args:
        flag = args.token().lower()
        if flag == "-inplace":
            inplace = True
        elif flag == "-noplot":
            noplot = True
        else:
            raise CommandError(f"background: unrecognized option {flag!r}")

    buffer = session.buffers.require_active()
    try:
        fit = fit_background(buffer.spectrum.counts, i0, i1, i2, i3, order)
    except ValueError as error:
        raise CommandError(f"background: {error}") from None

    if inplace:
        buffer.spectrum.counts[i0 : i3 + 1] = fit.stripped
        session.touch()
        index = session.buffers.active
        print(f"  background subtracted in place on buffer {index}")
    else:
        new_calibration = Calibration(
            kevch=buffer.calibration.kevch,
            kev0=buffer.calibration.kev0,
            first=buffer.calibration.first + i0,
            npt=fit.stripped.size,
        )
        new_buffer = Buffer(
            spectrum=Spectrum(counts=fit.stripped.copy(), calibration=new_calibration),
            beam=buffer.beam, geometry=buffer.geometry, measurement=buffer.measurement,
            name=(Path(buffer.name).stem + ".cut") if buffer.name else "background.cut",
            identifier=buffer.identifier,
        )
        index = session.buffers.first_free()
        session.buffers.set(index, new_buffer)
        session.buffers.active = index
        session.touch()
        print(f"  background subtracted; result in buffer {index} ({fit.stripped.size} channels)")

    if not noplot:
        plotting.require_matplotlib()
        figure, ax = plotting.figure_for(session)
        ax.clear()
        ax.plot(fit.channels, buffer.spectrum.counts[i0 : i3 + 1], color="0.5", lw=1.0,
                label="data")
        ax.plot(fit.channels, fit.fit, lw=1.5, label="fit")
        ax.plot(fit.channels, fit.stripped, lw=1.0, label="background-subtracted")
        ax.set_xlabel("Channel")
        ax.set_ylabel("Counts")
        ax.legend(frameon=False, fontsize="small")
        session.traces = []
        plotting.show(figure)


def cmd_smooth(session, args: ArgReader) -> None:
    """``SMOOTH [-sv|-conv|-fft] [-range lo hi] [n]``.

    ``RbsSmooth_SV``/``_Conv``/``_FFT`` (anlytc.c:454-509). Defaults to
    ``-sv`` over the whole buffer; ``n`` sets ``-conv``'s iteration count
    (default 2), or ``-fft``'s smoothing width (required).
    """
    from ...analysis import smoothing

    mode = "sv"
    low: int | None = None
    high: int | None = None
    n_iterations = 2
    width: float | None = None

    while args:
        token = args.token()
        lowered = token.lower()
        if lowered == "-sv":
            mode = "sv"
        elif lowered in ("-conv", "-convolution", "-convolute"):
            mode = "conv"
        elif lowered == "-fft":
            mode = "fft"
        elif lowered == "-range":
            low = args.integer("the first channel")
            high = args.integer("the last channel")
        else:
            try:
                value = float(token)
            except ValueError:
                raise CommandError(f"smooth: unrecognized option {token!r}") from None
            if mode == "fft":
                width = value
            else:
                n_iterations = int(value)

    buffer = session.buffers.require_active()
    counts = buffer.spectrum.counts
    if low is None or high is None:
        low, high = 0, counts.size - 1

    try:
        if mode == "sv":
            new_counts = smoothing.smooth_sv(counts, low, high)
        elif mode == "conv":
            new_counts, rms_history = smoothing.smooth_conv(
                counts, low, high, buffer.measurement.fwhm_keV, buffer.calibration.kevch,
                n_iterations,
            )
        else:
            if width is None:
                raise CommandError("smooth -fft: needs a smoothing width")
            new_counts = smoothing.smooth_fft(counts, low, high, width)
    except ValueError as error:
        raise CommandError(f"smooth: {error}") from None

    buffer.spectrum.counts = new_counts
    session.touch()
    if mode == "conv":
        print("  RMS: " + " ".join(f"{value:.4f}" for value in rms_history))
    print(f"  buffer {session.buffers.active} smoothed ({mode}), channels {low}-{high}")


def cmd_fft(session, args: ArgReader) -> None:
    """``FFT lo hi width`` -- same as ``SMOOTH -fft -range lo hi width``
    (anlytc.c:454-456: the command is literally an alias in the original).
    """
    from ...analysis import smoothing

    low = args.integer("the first channel")
    high = args.integer("the last channel")
    width = args.number("the smoothing width")
    args.done()
    buffer = session.buffers.require_active()
    try:
        new_counts = smoothing.smooth_fft(buffer.spectrum.counts, low, high, width)
    except ValueError as error:
        raise CommandError(f"fft: {error}") from None
    buffer.spectrum.counts = new_counts
    session.touch()
    print(f"  buffer {session.buffers.active} smoothed (fft), channels {low}-{high}")


def cmd_profile(session, args: ArgReader) -> None:
    """``PROFILE`` -- not implemented, never was.

    ``RbsNewprf`` (null.c): dead code even in the original C, which prints
    this exact message and does nothing. Reproduced verbatim, the same
    precedent as THICKFILM's author confession in profiles/equations.py.
    """
    args.done()
    print("OOPS: Didn't think anyone used this routine anymore - sorry not implemented")


def cmd_cursor(session, args: ArgReader) -> None:
    """``CURSOR <channel>`` -- read the data at the nearest sampled channel.

    RUMP's own ``AN_CURSOR`` (anlytc.c:185-204) read whatever point a
    physical graphics crosshair sat on -- snapped to the data it was
    hovering, never an arbitrary screen position. pyRUMP has no such device
    and no reason to fake one with mouse clicks: matplotlib's own toolbar
    already gives a live x/y readout for free while hovering a plot, and a
    click-driven version would fight pyRUMP's own choice
    (:func:`~pyrump.shell.plotting.show`) to leave the terminal, not the plot
    window, focused after every draw. So CURSOR takes the channel directly
    and snaps it to the nearest real sample in the active buffer instead --
    the same "read what's actually there" RUMP's cursor served.

    Always reads the *active* buffer, not necessarily whichever trace you're
    looking at on a plot with several OVERLAY/SPLOT curves on it -- printing
    which one that is up front (index and name) so that's never a guess.
    """
    channel = args.number("a channel number")
    args.done()
    from ...model.detector import yield_normalisation

    index_no = session.buffers.active
    buffer = session.buffers.require_active()
    counts = buffer.spectrum.counts
    if not 0 <= channel <= counts.size - 1:
        raise CommandError(
            f"cursor: channel {channel:g} is outside the buffer (0-{counts.size - 1})"
        )
    index = int(round(channel))
    energy_keV = float(buffer.calibration.edge_energy(index))
    y = float(counts[index])
    if session.plot.normalized:
        factor = yield_normalisation(buffer.measurement)
        if factor:
            y /= factor
        kind, unit = "Yield", " /uC/keV/msr"
    else:
        kind, unit = "Counts", ""
    name = buffer.name or buffer.identifier
    print(f" buffer {index_no} ({name}):" if name else f" buffer {index_no}:")
    print(
        f" Channel: {index:6d}    Energy: {energy_keV:8.1f} keV"
        f"    {kind}: {y:10.4f}{unit}"
    )


# ---------------------------------------------------------------------------
# The table. Order matters: LexCmdl returns the first match (lexp2.c:639).
# ---------------------------------------------------------------------------

TABLE = CommandTable("Main Level Commands")

_ENTRIES: list[tuple[str, int, object, str]] = [
    # Session
    ("?", -1, cmd_help, "synonym for HELP"),
    ("HELP", 4, cmd_help, "list the commands"),
    ("QUIT", 1, cmd_quit, "leave pyRUMP"),
    ("BYE", -2, cmd_quit, "leave pyRUMP"),
    ("DATA", 4, cmd_data, "show or change the atomic data directory"),
    ("FAITHFUL", 4, cmd_faithful,
     "toggle faithful (bug-for-bug) vs corrected physics (FAITHFUL OFF to correct)"),
    ("SCREENING", 4, cmd_screening,
     "select the Rutherford screening correction: NONE, LECUYER (default) or ANDERSEN"),
    # Sub-processors
    ("SIM", 3, cmd_sim, "enter the sample-description editor"),
    ("PERT", 3, cmd_pert, "enter the fitting sub-processor"),
    ("PIXE", 3, cmd_pixe, "enter the PIXE sub-processor (turns PIXE on)"),
    ("RETURN", 3, cmd_return, "return from a sub-level"),
    # Plotting
    ("PLOT", 2, cmd_plot, "erase and plot a buffer or file"),
    ("OVERLAY", 2, cmd_overlay, "overlay a buffer or file on the current plot"),
    ("REPLOT", 3, cmd_replot, "redraw the current plot"),
    ("COMPARE", 0, cmd_compare, "plot the active buffer against the simulation"),
    ("CMP", -3, cmd_compare, "synonym for COMPARE"),
    ("EXPORTCMP", 7, cmd_exportcmp,
     "write the active buffer, simulation, difference and GOF as columns"),
    ("EC", -2, cmd_exportcmp, "synonym for EXPORTCMP"),
    ("EXPORT", 4, cmd_export, "write the active buffer as columns: channel, energy, counts, error"),
    ("FIGSAVE", 4, cmd_figsave, "save the current plot to an image file, e.g. FIGSAVE out.png"),
    ("HCOPY", -5, cmd_figsave, "synonym for FIGSAVE"),
    ("AXIS", 2, cmd_axis, "draw axes only"),
    ("BLOWUP", 2, cmd_blowup, "expand the vertical scale"),
    ("EXPAND", 2, cmd_expand, "narrow the region and replot"),
    # Plot scaling
    ("PARAMETERS", 4, cmd_parms, "display the plot parameters"),
    ("PARMS", -3, cmd_parms, "display the plot parameters"),
    ("REGION", 3, cmd_region, "set the channel range"),
    ("COUNTS", 2, cmd_counts, "set the yield range"),
    ("LINEAR", 2, _scale("linear"), "linear yield axis"),
    ("SQRT", 2, _scale("sqrt"), "square-root yield axis"),
    ("LOG", 2, _scale("log"), "logarithmic yield axis"),
    ("NORMALIZE", 2, _flag("normalized", True, "yield is normalized"),
     "plot yield in normalized units"),
    ("RAW", 2, _flag("normalized", False, "yield is raw"), "plot raw yield"),
    ("LABELS", 2, cmd_labels, "label the axes (LABELS OFF to suppress)"),
    ("MARKERS", 3, cmd_markers, "mark the SIM sample's surface edges: ON or OFF"),
    ("STRUCTLABEL", 4, cmd_structlabel,
     "show the sample's layer structure as the simulation's legend text (STRUCTLABEL OFF for \"SIM\")"),
    ("COMPFRAC", 4, cmd_compfrac,
     "show composition (STRUCTLABEL and SHOW) as atomic fraction, not raw stoichiometry"),
    ("ENERGY", 4, cmd_energy, "x axis in energy rather than channel"),
    # Buffers
    ("BUFFERS", 3, cmd_buffers, "display the buffer status"),
    ("GET", 3, cmd_get, "point at a buffer, or read a file into one"),
    ("READ", -2, cmd_get, "synonym for GET"),
    ("POINTAT", 2, cmd_pointat, "point at a buffer by number"),
    ("RELEASE", 7, cmd_release, "release the active buffer"),
    ("EMPTY", 3, cmd_empty, "reset a buffer to blank, or open a new one"),
    ("NEWALL", 3, cmd_newall, "clear every buffer"),
    ("COPY", 4, cmd_copy, "copy one buffer to another"),
    ("MOVE", 4, cmd_move, "exchange two buffers"),
    ("WRITE", 5, cmd_write, "write the active buffer to a .rbs file"),
    ("GETNRA", 4, cmd_getnra, "read a SIMNRA .xnra file: spectrum, and sample into SIM"),
    ("GN", -2, cmd_getnra, "synonym for GETNRA"),
    ("WRITENRA", 6, cmd_writenra, "write the active buffer, sample and simulation as SIMNRA .xnra"),
    ("WN", -2, cmd_writenra, "synonym for WRITENRA"),
    ("WRASCII", 3, cmd_wrascii, "write the active buffer as text"),
    ("RECALCULATE", 6, cmd_recalculate, "force the simulation to recompute"),
    # Parameters
    ("ACTIVE", 2, cmd_active, "list the active buffer's parameters"),
    ("BEAM", 4, cmd_beam, "incident beam species, e.g. 4He++"),
    ("MEV", 3, cmd_mev, "beam energy"),
    ("THETA", 3, _numeric("theta", "geometry", "theta", " deg", usage="THETA <deg>"),
     "sample tilt"),
    ("PHI", 3, _numeric("phi", "geometry", "phi", " deg", usage="PHI <deg>"),
     "supplement of the scattering angle"),
    ("PSI", 3, _numeric("psi", "geometry", "psi", " deg", usage="PSI <deg>"), "exit angle"),
    ("GEOMETRY", 4, cmd_geometry, "cornell, ibm or general"),
    ("CONVERSION", 4, cmd_conversion, "keV per channel and offset"),
    ("SLOPE", 3, _numeric("kevch", "calibration", "slope", " keV/channel",
     usage="SLOPE <keV/ch>"),
     "keV/channel alone, independent of CONVERSION's offset"),
    ("OFFSET", 3, _numeric("kev0", "calibration", "offset", " keV", usage="OFFSET <keV(0)>"),
     "keV(0) alone, independent of CONVERSION's keV/ch"),
    ("CORRECTION", 3, _numeric("correction", "measurement", "corr", usage="CORRECTION <factor>"),
     "normalization fudge factor"),
    ("CHARGE", 2, _numeric("charge_uC", "measurement", "charge", " uC", usage="CHARGE <uC>"),
     "beam dose"),
    ("CURRENT", 4, _numeric("current_nA", "measurement", "current", " nA",
     usage="CURRENT <nA>"),
     "average beam current, for pileup"),
    ("CHOFF", 3, _numeric("first", "calibration", "first", usage="CHOFF <n>"),
     "channel number of the first data point"),
    ("FWHM", 4, _numeric("fwhm_keV", "measurement", "FWHM", " keV", usage="FWHM <keV>"),
     "detector resolution"),
    ("OMEGA", 5, _numeric("omega_msr", "measurement", "omega", " msr", usage="OMEGA <msr>"),
     "detector solid angle"),
    ("TAU", 3, _numeric("tau_us", "measurement", "tau", " us", usage="TAU <us>"),
     "MCA shaping time"),
    ("IDENTIFIER", 3, cmd_identifier, "description of the spectrum"),
    ("DATE", 4, cmd_date, "when the spectrum was measured"),
    ("FILENAME", 4, cmd_filename, "record the buffer's source filename"),
    ("SWALLOW", 7, cmd_swallow, "read the following macro lines as channel data"),
    # Analysis (anlytc.c's own cmlist order; abbreviation lengths from there
    # too, except DISPLAY -- kept at its already-shipped minlen 3 ("DIS"),
    # not the C's 4, to avoid changing already-tested behavior)
    ("CURSOR", 3, cmd_cursor, "read channel/energy/yield at the nearest data point"),
    ("ELEMENT", 2, cmd_element, "expected energy/channel of an element's surface peak"),
    ("MATRIX", 3, cmd_matrix, "expected energy, channel and matrix height"),
    ("WHATISIT", 4, cmd_whatisit, "identify elements near a channel"),
    ("INFO", 3, cmd_info, "detailed report on an element"),
    ("INTEGRAL", 3, cmd_integral, "sum counts over a channel range"),
    ("THICKNESS", 4, cmd_thickness_analysis, "integral plus thickness conversion"),
    ("BACKGROUND", 4, cmd_background, "fit and subtract a polynomial background"),
    ("SMOOTH", 3, cmd_smooth, "smooth the active buffer (-sv, -conv, -fft)"),
    ("WIDTH_THICK", 3, cmd_width_thick, "thickness from a peak's half-height width"),
    ("PROFILE", 3, cmd_profile, "not implemented -- never was, in the original"),
    ("INTSET", 6, cmd_intset, "change INTEGRAL/THICKNESS rounding and alpha mode"),
    ("MODE", 4, cmd_mode,
     "how SIM/PERT enter a layer: COMP or ATOMS"),
    ("CALIBRATE", 3, cmd_calibrate, "energy-calibrate from two known peaks"),
    ("DISPLAY", 3, cmd_display,
     "plot the sample composition against depth [<depth> [A|nm|um|/CM2]]"),
    ("FFT", 3, cmd_fft, "FFT smooth (same as SMOOTH -FFT -RANGE)"),
]

for _name, _minlen, _handler, _help in _ENTRIES:
    TABLE.add(_name, _minlen, _handler, _help)
TABLE.note_synonym("HELP", "?")
TABLE.note_synonym("COMPARE", "CMP")
TABLE.note_synonym("EXPORTCMP", "EC")
TABLE.note_synonym("FIGSAVE", "HCOPY")
TABLE.note_synonym("GET", "READ")
TABLE.note_synonym("GETNRA", "GN")
TABLE.note_synonym("WRITENRA", "WN")

# ---------------------------------------------------------------------------
# Sections for the ``?``/``HELP`` listing, most important first. Display only
# -- matching still runs over _ENTRIES in the order above, so this has no
# effect on abbreviation resolution (see dispatch.py's CommandTable docstring).
# ---------------------------------------------------------------------------

_HELP_GROUPS: list[tuple[str, list[str]]] = [
    ("Getting started", ["HELP", "QUIT"]),
    ("Core workflow",
     ["GET", "SIM", "PERT", "PIXE", "COMPARE", "EXPORTCMP", "EXPORT", "PLOT", "RECALCULATE", "RETURN"]),
    ("Plotting & display",
     ["OVERLAY", "REPLOT", "FIGSAVE", "REGION", "COUNTS", "LINEAR", "SQRT",
      "LOG", "NORMALIZE", "RAW", "LABELS", "STRUCTLABEL", "COMPFRAC",
      "ENERGY", "AXIS", "BLOWUP", "EXPAND", "PARAMETERS", "DISPLAY"]),
    ("Buffers",
     ["BUFFERS", "POINTAT", "RELEASE", "EMPTY", "NEWALL", "COPY",
      "MOVE", "WRITE", "WRASCII", "GETNRA", "WRITENRA"]),
    ("Sample & instrument parameters",
     ["ACTIVE", "BEAM", "MEV", "THETA", "PHI", "PSI", "GEOMETRY",
      "CONVERSION", "SLOPE", "OFFSET", "CORRECTION", "CHARGE", "CURRENT", "CHOFF",
      "FWHM", "OMEGA", "TAU", "IDENTIFIER", "DATE", "FILENAME", "SWALLOW"]),
    ("Analysis tools",
     ["CURSOR", "ELEMENT", "MATRIX", "WHATISIT", "INFO", "INTEGRAL",
      "THICKNESS", "BACKGROUND", "SMOOTH", "FFT", "WIDTH_THICK",
      "CALIBRATE", "INTSET"]),
    ("Settings", ["DATA", "FAITHFUL", "SCREENING", "MODE", "PROFILE"]),
]
