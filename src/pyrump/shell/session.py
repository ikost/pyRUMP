"""Buffers, plot state, and the session that owns them.

RUMP keeps spectra in numbered *buffers* (concepts.htm): ``-1`` scratch, ``0``
the simulation, ``1..10`` experimental data, with exactly one designated ACTIVE
and operated on implicitly by most commands. pyRUMP's library has no such
concept -- a :class:`~pyrump.model.spectrum.Spectrum` is only counts plus a
calibration -- so the buffer is the one genuinely new abstraction the shell adds.

A :class:`Buffer` is the spectrum together with the experimental parameters
needed to analyse it, which is very nearly
:class:`~pyrump.fit.parameters.FitInputs` and exactly what
:class:`~pyrump.io.rbs.RbsSpectrum` already carries.

Two deliberate divergences from the original:

* **No fixed ring.** RUMP recycled ten slots destructively ("the original buffer
  10 is lost in the process"). That was a memory constraint, not a feature.
  Buffers here are a list that grows, still addressed by number.
* **Slot 0 is still the simulation**, and keeps RUMP's best idea: there is no
  "simulate" command. Buffer 0 is recomputed lazily whenever the sample
  description or the active buffer's parameters change.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

from ..model.detector import Measurement
from ..model.geometry import Geometry
from ..model.spectrum import Calibration, Spectrum
from ..physics.xsec.rutherford import ScreeningModel
from ..pixe.data import PixeData
from ..pixe.detector import DEFAULT_CALIBRATION, DEFAULT_GEOMETRY, PixeDetector
from ..script.lcm import Script
from ..sim.engine import Beam

#: Names RUMP accepts in place of a buffer number (cmds.htm, PLOT).
SPECIAL_NAMES = {
    "sim": 0,
    "alt": 0,
    "theory": 0,
    "main": 1,
}


@dataclass(slots=True)
class Buffer:
    """One spectrum with the parameters needed to interpret it."""

    spectrum: Spectrum
    beam: Beam = field(default_factory=Beam)
    geometry: Geometry = field(default_factory=lambda: Geometry(theta=0.0, phi=10.0))
    measurement: Measurement = field(default_factory=Measurement)

    name: str = ""
    path: Path | None = None
    identifier: str = ""
    date: str = ""
    livetime: str = ""
    comments: list[str] = field(default_factory=list)
    #: The SIMNRA document this buffer was read from (GETNRA/GET of an
    #: ``.xnra``), so WRITENRA can keep the SIMNRA settings pyRUMP does not
    #: model. ``None`` for every other source.
    source_xml: bytes | None = None
    #: The PIXE spectrum measured in the same run, if any (``PIXE GET``, or
    #: ``PAIR ON``). It shares this buffer's beam, geometry and charge.
    pixe: PixeData | None = None
    #: The command file that built this buffer, for a spectrum that came as
    #: an acquisition macro (an ``EMPTY``/``SWALLOW`` ``.RBS``) run by ``XEQ``
    #: rather than a file read by ``GET`` -- which records :attr:`path`
    #: instead. One or the other is how SNAPSHOT reloads the data.
    macro: Path | None = None
    #: :func:`counts_digest` of the counts as read, so SNAPSHOT can tell when
    #: BACKGROUND, SMOOTH and the like have changed them since. ``None`` for
    #: a buffer not read from a file.
    loaded_digest: str | None = None

    @property
    def calibration(self) -> Calibration:
        return self.spectrum.calibration

    def mark_loaded(self) -> None:
        """Remember the counts as read from :attr:`path` or :attr:`macro`."""
        self.loaded_digest = counts_digest(self.spectrum.counts)

    def counts_changed(self) -> bool:
        """Whether the counts differ from what was read (or none were read)."""
        return self.loaded_digest != counts_digest(self.spectrum.counts)

    @property
    def n_channels(self) -> int:
        return int(self.spectrum.counts.size)

    @classmethod
    def from_rbs(cls, source, path: Path | None = None) -> "Buffer":
        """Build a buffer from :func:`pyrump.io.rbs.read_rbs`."""
        buffer = cls(
            spectrum=source.to_spectrum(),
            beam=Beam(
                e0_MeV=source.e0_MeV,
                z=source.zbeam or 2,
                mass=source.mbeam or 4.0026,
                charge_state=source.measurement.charge_state or 1,
            ),
            geometry=source.geometry,
            measurement=source.measurement,
            name=path.name if path else source.identifier,
            path=path,
            identifier=source.identifier,
            date=source.date,
            livetime=source.livetime,
            comments=list(source.comments),
        )
        if path is not None:
            buffer.mark_loaded()
        return buffer

    @classmethod
    def from_ascii(cls, source, path: Path | None = None) -> "Buffer":
        """Build a buffer from :func:`pyrump.io.ascii.read_ascii`.

        ASCII files carry no metadata, so everything but the counts takes its
        default and the user is expected to set it with the metadata commands.
        """
        counts = np.asarray(source.counts, dtype=float)
        calibration = getattr(source, "calibration", None) or Calibration(
            npt=counts.size
        )
        buffer = cls(
            spectrum=Spectrum(counts=counts, calibration=calibration),
            name=path.name if path else "",
            path=path,
            identifier=getattr(source, "identifier", ""),
        )
        if path is not None:
            buffer.mark_loaded()
        return buffer

    def to_rbs(self):
        """Convert back for :func:`pyrump.io.rbs.write_rbs`."""
        from ..io.rbs import RbsSpectrum

        return RbsSpectrum(
            counts=self.spectrum.counts,
            calibration=self.calibration,
            geometry=self.geometry,
            measurement=self.measurement,
            e0_MeV=self.beam.e0_MeV,
            zbeam=self.beam.z,
            mbeam=self.beam.mass,
            identifier=self.identifier,
            date=self.date,
            livetime=self.livetime,
            comments=list(self.comments),
        )

    def copy(self) -> "Buffer":
        """A deep-enough copy: the frozen parameter objects can be shared."""
        return replace(
            self,
            spectrum=Spectrum(
                counts=self.spectrum.counts.copy(), calibration=self.calibration
            ),
            comments=list(self.comments),
            pixe=self.pixe.copy() if self.pixe is not None else None,
        )

    # -- metadata setters -------------------------------------------------
    # Calibration, Geometry and Measurement are frozen, so every setter
    # rebuilds rather than mutates -- the same discipline fit/parameters.py uses.

    def set_calibration(self, **changes) -> None:
        self.spectrum.calibration = replace(self.calibration, **changes)

    def set_geometry(self, **changes) -> None:
        self.geometry = replace(self.geometry, **changes)

    def set_measurement(self, **changes) -> None:
        self.measurement = replace(self.measurement, **changes)

    def display_path(self) -> str:
        """Path for listings: relative to the working directory when under it.

        Buffers store absolute paths so that lookups survive a ``CD``; this
        keeps the printed form short anyway. A spectrum an acquisition macro
        built (XEQ) shows that file, marked as such.
        """
        path = self.path or self.macro
        if path is None:
            return "(none)"
        try:
            text = str(path.relative_to(Path.cwd()))
        except ValueError:
            text = str(path)
        return text if self.path is not None else f"{text} (XEQ)"

    def describe(self) -> str:
        """The ``ACTIVE`` listing: everything RUMP shows for one buffer."""
        c, g, m, b = self.calibration, self.geometry, self.measurement, self.beam
        lines = [
            f"  File       {self.display_path()}",
            f"  Identifier {self.identifier}",
            f"  Date       {self.date}    Livetime {self.livetime}",
            f"  Beam       Z={b.z} mass={b.mass:.4f}  {b.e0_MeV:.4f} MeV"
            f"  charge state {m.charge_state}",
            f"  Geometry   {g.kind.name.lower()}  theta {g.theta:g}  phi {g.phi:g}"
            f"  psi {g.psi:g}   (scattering angle {g.scattering_angle:g})",
            f"  Conversion {c.kevch:g} keV/ch   offset {c.kev0:g} keV"
            f"   first channel {c.first:g}   {self.n_channels} channels",
            f"  Detector   FWHM {m.fwhm_keV:g} keV   omega {m.omega_msr:g} msr"
            f"   tau {m.tau_us:g} us",
            f"  Dose       {m.charge_uC:g} uC   corr {m.correction:g}"
            f"   current {m.current_nA:g} nA",
            f"  Total      {self.spectrum.total():.1f} counts",
        ]
        if self.pixe is not None:
            lines.append(self.pixe.describe())
        return "\n".join(lines)


def counts_digest(counts) -> str:
    """A fingerprint of a spectrum's counts, exact to the last bit."""
    data = np.ascontiguousarray(counts, dtype=np.float64)
    return hashlib.sha1(data.tobytes()).hexdigest()


@dataclass(slots=True)
class BufferSet:
    """The numbered buffers, and which one is ACTIVE.

    Index 0 is always the simulation. Data buffers start at 1, and reading a
    new file always lands in buffer 1, pushing every other data buffer up
    one slot (:meth:`scroll_in`) -- RUMP's own behaviour, where buffer 1 is
    "whatever was read most recently." Unlike the original's fixed-size
    ring, which drops whatever falls off the far end, there is no upper
    limit here and nothing is silently destroyed.
    """

    slots: list[Buffer | None] = field(default_factory=lambda: [None])
    active: int = 0

    def __len__(self) -> int:
        return len(self.slots)

    def __getitem__(self, index: int) -> Buffer:
        buffer = self.get(index)
        if buffer is None:
            raise KeyError(f"buffer {index} is empty")
        return buffer

    def get(self, index: int) -> Buffer | None:
        if 0 <= index < len(self.slots):
            return self.slots[index]
        return None

    def set(self, index: int, buffer: Buffer | None) -> None:
        while len(self.slots) <= index:
            self.slots.append(None)
        self.slots[index] = buffer

    @property
    def active_buffer(self) -> Buffer | None:
        return self.get(self.active)

    def require_active(self) -> Buffer:
        buffer = self.active_buffer
        if buffer is None:
            raise KeyError("no active buffer: read a spectrum first (GET <file>)")
        return buffer

    def first_free(self) -> int:
        """Lowest empty data slot, appending one if all are full."""
        for index in range(1, len(self.slots)):
            if self.slots[index] is None:
                return index
        self.slots.append(None)
        return len(self.slots) - 1

    def find_path(self, path: Path) -> int | None:
        """The buffer already holding ``path``, if any.

        RUMP checks the full pathname before reading a file again (cmds.htm,
        PLOT), so re-plotting a file just re-selects its buffer.

        Both sides are absolute: buffers store a resolved path at load time, so
        that a ``CD`` between two ``GET``s of the same file cannot make it look
        like two different files and load it twice.
        """
        resolved = path.resolve()
        for index, buffer in enumerate(self.slots):
            if buffer is not None and buffer.path is not None:
                if buffer.path == resolved:
                    return index
        return None

    def load(self, buffer: Buffer, index: int | None = None) -> int:
        """Place a buffer, defaulting to the lowest free data slot."""
        if index is None:
            index = self.first_free()
        self.set(index, buffer)
        return index

    def scroll_in(self, buffer: Buffer) -> int:
        """Install ``buffer`` as the new buffer 1, pushing every other data
        buffer up one slot -- RUMP's ``RbsBufferScroll`` (rdwr.c), run
        whenever GET (or PLOT/OVERLAY/etc. given a filename) reads a file
        that isn't already open in some buffer. Unlike the original's
        fixed-size ring, which destroys whatever falls off the far end,
        nothing here is destroyed: the list just grows by one slot.
        """
        self.slots.insert(1, buffer)
        return 1

    def release(self, index: int) -> None:
        if index == 0:
            raise KeyError("buffer 0 is the simulation and cannot be released")
        self.set(index, None)
        if self.active == index:
            self.active = next(
                (i for i, b in enumerate(self.slots) if i and b is not None), 0
            )

    def clear(self) -> None:
        self.slots = [None]
        self.active = 0

    def listing(self) -> str:
        """The ``BUFFERS`` table."""
        lines = ["  #  ACT  channels  total counts  file"]
        for index, buffer in enumerate(self.slots):
            if buffer is None and index:
                continue
            mark = "*" if index == self.active else " "
            if buffer is None:
                lines.append(f"{index:3d}   {mark}   (empty simulation)")
                continue
            label = (
                buffer.display_path() if buffer.path or buffer.macro
                else (buffer.identifier or "-")
            )
            if buffer.pixe is not None:
                label += "  + PIXE"
            lines.append(
                f"{index:3d}   {mark}  {buffer.n_channels:8d}"
                f"  {buffer.spectrum.total():12.1f}  {label}"
            )
        return "\n".join(lines)


@dataclass(slots=True)
class XeqFrame:
    """One nested ``XEQ`` file's raw lines, and how far dispatch has gotten.

    :func:`~pyrump.shell.repl.execute_file` advances ``index`` one line at a
    time. ``SWALLOW`` (rump.py) is the one command that needs more than its own
    line -- it reaches into the innermost frame and consumes the following raw
    data lines itself, exactly as RUMP's own macro lexer reads channel data
    straight off the active input stream (bmanip.c: B1_SWALLOW).
    """

    lines: list[str]
    index: int = 0
    #: The folder the file is in: a relative path inside it is looked up
    #: there first (:meth:`Session.locate`).
    directory: Path | None = None


@dataclass(slots=True)
class PlotState:
    """Everything the plotting commands manipulate.

    Mirrors RUMP's persistent plot parameters (cmds.htm, "Plot Scaling and Axes
    Layout"): the channel region, the yield range, the yield scaling, and
    whether yield is normalised or raw.
    """

    low: int | None = None
    high: int | None = None
    ylow: float | None = None
    yhigh: float | None = None
    yscale: str = "linear"          # linear | sqrt | log
    normalized: bool = False
    energy_axis: bool = False       # RUMP plots against channel by default
    labels: bool = True
    structure_labels: bool = False
    composition_fraction: bool = False
    forcex: bool = False
    #: MARKERS: mark the surface edge of every element in the SIM sample.
    markers: bool = False

    def region(self, n_channels: int) -> tuple[int, int]:
        """The channel range to draw, defaulting to the whole spectrum."""
        low = 0 if self.low is None else max(0, self.low)
        high = n_channels - 1 if self.high is None else min(n_channels - 1, self.high)
        if high <= low:
            raise ValueError(f"empty plot region: {low} to {high}")
        return low, high

    def describe(self) -> str:
        """The ``PARMS`` listing."""
        span = (
            f"{self.low if self.low is not None else 'auto'}"
            f" to {self.high if self.high is not None else 'auto'}"
        )
        counts = (
            f"{self.ylow if self.ylow is not None else 'auto'}"
            f" to {self.yhigh if self.yhigh is not None else 'auto'}"
        )
        return "\n".join(
            [
                f"  Region     {span} (channels)",
                f"  Counts     {counts}",
                f"  Yield axis {self.yscale}"
                f", {'normalized' if self.normalized else 'raw'}",
                f"  X axis     {'energy' if self.energy_axis else 'channel'}"
                f"{', forced' if self.forcex else ''}",
                f"  Labels     {'on' if self.labels else 'off'}",
                f"  Struct     {'on' if self.structure_labels else 'off'}",
                f"  CompFrac   {'on' if self.composition_fraction else 'off'}",
                f"  Markers    {'on' if self.markers else 'off'}",
            ]
        )


@dataclass(slots=True)
class Settings:
    """Toggles for RUMP's own vs. corrected behaviour.

    One place for every "reproduce the bug vs. fix it" decision to live
    (README.md, "Faithful first, corrected by choice"), alongside a command
    that flips it and a ``~/.pyrumprc`` line that persists it.
    """

    faithful: bool = True

    #: Rutherford screening correction. LECUYER matches RUMP's own and only
    #: behaviour; ANDERSEN is a pyRUMP-only addition with no C oracle.
    screening: ScreeningModel = ScreeningModel.LECUYER

    #: Beam/geometry/measurement/calibration to fall back on when no real
    #: buffer is active yet -- lets MEV/THETA/etc. be set from ``~/.pyrumprc``
    #: before any GET, for exploring SIM alone, and lets a metadata-less
    #: ASCII load pick up something better than the code's own hardcoded
    #: defaults. Reuses :class:`Buffer`'s shape; its ``spectrum`` is never
    #: read -- only the parameter fields are.
    experiment_defaults: Buffer = field(
        default_factory=lambda: Buffer(
            spectrum=Spectrum(counts=np.zeros(1), calibration=Calibration())
        )
    )


@dataclass(slots=True)
class PixeState:
    """The PIXE sub-processor's settings (:mod:`pyrump.shell.commands.pixe`).

    The measured PIXE spectra themselves live on the buffers
    (:attr:`Buffer.pixe`); this is what applies to all of them.
    """

    #: Turned on by entering the PIXE prompt, off by its DISABLE.
    enabled: bool = False
    #: Whether reading ``x.RBS`` also loads ``x.PIX`` from the same folder.
    pair: bool = False
    detector: PixeDetector = field(default_factory=PixeDetector)
    #: Where the PIXE detector stands, in RUMP's terms: GEOMETRY, THETA, PHI
    #: and PSI at the PIXE prompt, set apart from the RBS buffer's.
    geometry: Geometry = DEFAULT_GEOMETRY
    #: ``THETA RBS``: the sample tilt is the RBS buffer's THETA (and follows
    #: PERT THETA), not :attr:`geometry`'s own. PAIR ON forces it
    #: (:attr:`follows_rbs`).
    theta_rbs: bool = False
    #: For a spectrum whose header has no usable calibration.
    calibration: Calibration = DEFAULT_CALIBRATION
    #: The PIXE window's channel range (channel numbers as the spectrum
    #: file numbers them; ``None``: the whole spectrum), and its yield axis --
    #: of :class:`PlotState`, only the yield fields (``ylow``, ``yhigh``,
    #: ``yscale``, ``labels``) are used.
    low: int | None = None
    high: int | None = None
    plot: PlotState = field(default_factory=lambda: PlotState(yscale="log"))
    #: What the PIXE window shows (:mod:`pyrump.shell.pixe_plotting`), and
    #: whether as a comparison with residuals.
    view: list = field(default_factory=list)
    compare: bool = False
    #: The last PIXE simulation, until the sample, the active buffer or a
    #: PIXE setting changes.
    cache: object | None = None
    #: Line markers for the SIM sample's elements: "on" (main lines), "all"
    #: or "off".
    markers: str = "on"
    #: The instrumental constant H for K, L and M lines.
    h: tuple[float, float, float] = (1.0, 1.0, 1.0)
    #: Whether the simulation includes Si escape peaks.
    escape: bool = True
    #: The last simulation error reported, so a redraw doesn't repeat it.
    last_error: str | None = None
    #: The PIXE window, separate from the RBS one (:attr:`Session.figure`).
    figure: object | None = None

    @property
    def follows_rbs(self) -> bool:
        """Whether the tilt is the RBS buffer's: under ``THETA RBS``, and
        always with PAIR ON -- the two spectra of one run, one sample."""
        return self.theta_rbs or self.pair

    def geometry_for(self, rbs: Geometry) -> Geometry:
        """The PIXE detector's geometry next to the RBS geometry ``rbs``:
        its own, the tilt taken from ``rbs`` when it :attr:`follows_rbs`."""
        return replace(self.geometry, theta=rbs.theta) if self.follows_rbs else self.geometry


@dataclass(slots=True)
class Session:
    """Everything the interactive shell owns.

    The atomic/stopping tables are built once here and reused for every
    simulation, as README.md requires.
    """

    table: object
    registry: object
    densities: object
    data: Path

    buffers: BufferSet = field(default_factory=BufferSet)
    plot: PlotState = field(default_factory=PlotState)
    settings: Settings = field(default_factory=Settings)

    #: The SIM sample description.
    script: Script = field(default_factory=Script)
    #: The SIM layer editor over :attr:`script`, holding the layer pointer.
    editor: object | None = None
    #: Set when the sample or the active buffer's parameters change; buffer 0
    #: is recomputed on next use. RUMP has no explicit "simulate" command.
    dirty: bool = True
    #: Set alongside :attr:`dirty`, but cleared only once the simulation
    #: curves on the plot have been brought up to date
    #: (:func:`~pyrump.shell.plotting.follow_simulation`).
    sim_changed: bool = False
    #: LIVE: redraw those curves after every command that changes the sample
    #: or a simulation setting. A pyRUMP addition, on by default.
    live: bool = True
    #: The last error from that redraw, so a broken sample is reported once,
    #: not after every command.
    sim_error: str | None = None

    #: PERT state, populated by :mod:`pyrump.shell.commands.pert`.
    pert: object | None = None

    pixe: PixeState = field(default_factory=PixeState)

    #: "comp" (classic thickness+stoichiometric ratio) or "atoms" (each
    #: element's own areal density) -- MODE (:mod:`pyrump.shell.commands.rump`),
    #: a pyRUMP-only addition not part of legacy RUMP. Gates SIM/PERT's
    #: THICKNESS/COMPOSITION vs. ATOMS commands.
    thickness_mode: str = "comp"

    figure: object | None = None
    traces: list = field(default_factory=list)
    log_file: object | None = None
    echo: bool = False
    #: XEQ nesting depth, guarded against a macro that calls itself.
    xeq_depth: int = 0
    #: One :class:`XeqFrame` per nested XEQ, innermost last.
    xeq_stack: list[XeqFrame] = field(default_factory=list)
    #: PUSHDIR/POPDIR stack of directories to come back to.
    directory_stack: list[Path] = field(default_factory=list)

    #: INTSET's two mode flags, shared by INTEGRAL/THICKNESS (RbsThickn's
    #: persistent `interp`/`qmode` statics, anlytc.c:1506).
    integration_interp: bool = False
    integration_qmode: int = 0

    #: The state the last SNAPSHOT saved (or its restore macro reloaded), as
    #: :func:`pyrump.shell.snapshot.fingerprint` -- QUIT warns when the
    #: session has moved on from it.
    saved_state: str | None = None
    #: The last GO's result: the state it left, and its report lines. A
    #: SNAPSHOT of that same state records the fit, uncertainties included.
    last_fit: tuple[str, list[str]] | None = None

    def xeq_frame(self) -> XeqFrame | None:
        """The innermost running macro's line frame, or ``None`` outside XEQ."""
        return self.xeq_stack[-1] if self.xeq_stack else None

    def locate(self, path: Path, suffixes: tuple[str, ...] = ()) -> Path | None:
        """An existing file for ``path``, or ``None``.

        A bare name (no extension) also tries each of ``suffixes``. Inside a
        macro, a relative path is looked for in that macro's own folder
        first, then in the working directory -- so a SNAPSHOT's restore
        macro finds the files saved next to it wherever pyRUMP is started.
        At the prompt, only the working directory.
        """
        path = Path(path).expanduser()
        bases = [path]
        frame = self.xeq_frame()
        if frame is not None and frame.directory is not None and not path.is_absolute():
            bases.insert(0, frame.directory / path)
        for base in bases:
            if base.exists():
                return base
            if not base.suffix:
                for suffix in suffixes:
                    if base.with_suffix(suffix).exists():
                        return base.with_suffix(suffix)
        return None

    @classmethod
    def create(cls, data: str | None = None) -> "Session":
        from ..cli._common import data_dir, load_tables

        directory = data_dir(data)
        table, registry, densities = load_tables(directory)
        return cls(table=table, registry=registry, densities=densities, data=directory)

    # -- buffer resolution -------------------------------------------------

    def resolve(self, token: str) -> int:
        """Turn a buffer token into an index.

        Accepts a number, one of RUMP's special names (``SIM``/``ALT``/
        ``THEORY``/``MAIN``/``NOW``/``LAST``), or a filename already held in a
        buffer. Does **not** read files -- callers that should do so check for
        :class:`KeyError` and read.
        """
        text = token.strip()
        if not text:
            raise KeyError("expected a buffer")
        try:
            return int(text)
        except ValueError:
            pass
        lowered = text.lower()
        if lowered in ("now", "last"):
            return self.buffers.active
        if lowered in SPECIAL_NAMES:
            return SPECIAL_NAMES[lowered]
        found = self.buffers.find_path(Path(text))
        if found is not None:
            return found
        raise KeyError(f"no buffer named {token!r}")

    def touch(self) -> None:
        """Mark the simulation stale -- the RBS one and the PIXE one."""
        self.dirty = True
        self.sim_changed = True
        self.pixe.cache = None

    # -- the implicit simulation ------------------------------------------

    def simulation(self) -> Buffer:
        """Buffer 0, recomputed if the sample or active parameters changed.

        This is RUMP's design: ``PLOT 0``/``COMPARE`` update the theory spectrum
        when necessary rather than making the user ask (sim.htm, "computational
        routines within RUMP update the theoretical spectrum as required").

        With no buffer active yet, falls back to ``settings.experiment_defaults``
        instead of erroring -- a pyRUMP addition that lets a sample description
        be explored on its own, before any ``GET``.
        """
        from ..script.lcm import to_sample
        from ..sim.engine import simulate

        existing = self.buffers.get(0)
        if existing is not None and not self.dirty:
            return existing

        if not self.script.layers:
            raise KeyError("no sample described: use SIM to build one")
        reference = self.buffers.active_buffer or self.settings.experiment_defaults

        sample = to_sample(self.script, self.table, self.densities)
        spectrum = simulate(
            sample,
            reference.beam,
            reference.geometry,
            self.registry,
            self.table,
            reference.calibration,
            reference.measurement,
            screening=self.settings.screening,
            faithful=self.settings.faithful,
        )
        buffer = Buffer(
            spectrum=spectrum,
            beam=reference.beam,
            geometry=reference.geometry,
            measurement=reference.measurement,
            name="SIM",
            identifier=self.script.description or "pyRUMP simulation",
        )
        self.buffers.set(0, buffer)
        self.dirty = False
        return buffer

    def selective_simulation(
        self, *, element_z: int | None = None, layer: int | None = None, label: str = "SIM"
    ) -> Buffer:
        """A partial simulation restricted to one element or one sample layer.

        ``SimMakeit``'s ``specific_elem``/``specific_layer`` (creatr.c:1000-1052)
        -- SPLOT's own mechanism. ``layer`` is a 0-based index into
        ``script.layers`` (layer 1, as ``SIM SHOW`` lists it, is 0 here), not
        RUMP's own internal sublayer numbering -- which RUMP's own docs admit
        "does not correspond to the numbering of the user layers" (sim.htm,
        "Splot"); pyRUMP addresses the layer the user actually typed instead.

        Never touches buffer 0 -- unlike the full simulation, this is not
        cached, since SPLOT overlays it directly rather than through the
        persistent simulation buffer RUMP kept it in (its own "temp buffer",
        which pyRUMP does not model).
        """
        from ..script.lcm import to_sample
        from ..sim.engine import simulate

        if not self.script.layers:
            raise KeyError("no sample described: use SIM to build one")
        reference = self.buffers.active_buffer or self.settings.experiment_defaults

        sample = to_sample(self.script, self.table, self.densities)
        spectrum = simulate(
            sample,
            reference.beam,
            reference.geometry,
            self.registry,
            self.table,
            reference.calibration,
            reference.measurement,
            screening=self.settings.screening,
            faithful=self.settings.faithful,
            element_filter=element_z,
            layer_filter=layer,
        )
        return Buffer(
            spectrum=spectrum,
            beam=reference.beam,
            geometry=reference.geometry,
            measurement=reference.measurement,
            name=label,
        )

    def write_log(self, line: str) -> None:
        if self.log_file is not None:
            self.log_file.write(line.rstrip() + "\n")
            self.log_file.flush()
