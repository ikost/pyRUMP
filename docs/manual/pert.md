## PERT — fitting

`PERT` fits the [`SIM`](sim.md) sample to the active data buffer by least
squares. You choose which parameters may vary and which channels count, then
run `GO`. Fitted values are written back into the sample, so `SIM SHOW` and
`SIM SAVE` show them.

`PERT` opens its own `PERT Command:` prompt. A command PERT does not
recognise is passed to the RUMP level, which also takes you back there. From
the RUMP level, `PERT <command>` runs a single PERT command without entering
the prompt:

```
Your wish? pert get MnPt.pert go      /* load a saved setup and fit */
```

```
Your wish? pert
PERT Command: window 800 1200         /* fit these channels only        */
PERT Command: thickness 2             /* vary layer 2's thickness       */
PERT Command: composition 2 Mn        /* and its Mn content             */
PERT Command: go
```

Two differences from the original: the data may be in any buffer, not just
buffer 1, and `MULTI` is the default.

### Getting around

#### `HELP` / `?`

```
usage: HELP [<name>]
```

Lists the PERT commands. `HELP <name>` describes one command, with its
usage; a name PERT does not know is looked up at the RUMP level.

```
PERT Command: help thickness
```

#### `RETURN` / `QUIT` / `Q`

Goes back to the RUMP level. Inside PERT, `QUIT` does not exit pyRUMP.

#### `PARMS`

Shows the current setup: fit mode, windows, and what is varying.

```
PERT Command: parms
  mode        multiple variable
  autocmp     off
  autosnap    off
  error win   [1] 800-1200
  norm win    (none)
  varying:
    [1] kev(0)
    [2] layer 2 thickness
    [3] layer 2 composition Mn
    [4] fwhm  bounds 18-25
```

#### `SHOW`

Lists the sample, the same as [`SIM SHOW`](sim.md#show). Useful to check
layer numbers before selecting parameters.

```
PERT Command: show
```

### Running a fit

#### `GO`

Runs the fit and prints the result (see [Reading the fit report](#reading-the-fit-report)).
Needs a sample, a data buffer, and at least one varying parameter. Refuses to
run if a varying parameter does not match the current
[`MODE`](config.md#mode-new) (switching `MODE` normally drops those).

```
PERT Command: go
```

#### `SINGLE` / `MULTI`

`MULTI` (the default) fits all varying parameters together. `SINGLE` fits
them one at a time, in the order they were selected.

```
PERT Command: single
  single-variable mode
```

Either way, the uncertainties `GO` reports are the joint ones, with every
correlation: once the fit has converged, they are worked out over all the
varying parameters together, so a `SINGLE` fit reports the same as a `MULTI` one
that reached the same values.

#### `VOLUME`

```
usage: VOLUME [off]
```

Prints a line for every simulation `GO` runs, so a long fit visibly makes
progress. Off by default.

```
PERT Command: volume
  messages on
```

#### `AUTOCMP` `[new]`

```
usage: AUTOCMP [off]
```

Runs `COMPARE` at the end of every `GO`. Off by default; `GET` and `CLEAR`
keep the setting.

```
PERT Command: autocmp
  autocmp on
```

#### `AUTOSNAP` `[new]`

```
usage: AUTOSNAP [off]
```

After every `GO`, takes a [`SNAPSHOT`](shell.md#snapshot-snap-new) of the
fit, writing the same files `SNAP` does, named after the sample: the first word of the data buffer's
`IDENTIFIER`, or its file name. If another dataset already has that name,
the data file's own name is used instead, with a warning (see
[`SNAPSHOT`](shell.md#snapshot-snap-new)). Off by default; `GET` and `CLEAR`
keep the setting.

* `<sample>.report` — the fit result, appended, so refits keep a history
* `<sample>.pert` — the PERT setup, as `SAVE` writes it
* `<sample>.lcm` — the fitted sample, as `SIM SAVE` writes it
* `<sample>_rbs.png` — the `COMPARE` plot, as `FIGSAVE` writes it (with
  `<sample>_pixe.png` when it saves the PIXE window too)
* `<sample>_fit.xeq` — the restore macro: `pyrump <sample>_fit.xeq` is this
  session again, with the fitted spectrum parameters too (`CORRECTION`,
  calibration …)

Tuning by hand after the fit isn't covered: type `SNAP` again to save it. Its
report block is marked *set by hand*.

```
PERT Command: autosnap
  autosnap on
```

`REPORT`, its old name, still works, so older macros and `~/.pyrumprc`
files keep working, but it is no longer listed by `HELP`.

#### `HIGHLIGHT` `[new]`

```
usage: HIGHLIGHT [off]
```

Shades the fit's windows on the plots, so it's plain which channels `GO`
fits. In the RBS window, the [`WINDOW`](#window) channels are light blue and
the [`NORMALIZE`](#normalize) window light orange. In the PIXE window, the
[`PIXWIN`](#pixwin-new) channels are light blue. It works in `PLOT` and
`COMPARE` alike, in both panels of a comparison, and on the channel or the
energy axis. Adding or clearing a window redraws the plot at once. On by
default; `HIGHLIGHT OFF` gives clean plots for figures. `GET` and `CLEAR`
keep the setting, and `SAVE` doesn't write it. A snapshot keeps it off if
you turned it off.

```
PERT Command: highlight off
  highlight off
```

#### `COMPARE` / `CMP`

Plots the active buffer against the simulation, with residuals, the same as
[`COMPARE`](shell.md#compare-cmp) at the RUMP level.

```
PERT Command: cmp
```

[`EXPORTCMP` / `EC`](shell.md#exportcmp-ec-new) writes the same comparison
to a column file from here too, without leaving PERT, and
[`EXPORT`](shell.md#export-new) writes the active buffer on its own.

#### `CORRELATIONS` `[new]`

Prints the correlation matrix of the last `GO`: +1 or −1 for two parameters
the data can only pin together, 0 for independent ones. `GO` itself lists only
the pairs past ±0.9. It takes six letters at least (`CORREL`), so that `COR`
and `CORR` still select [`CORRECTION`](#correction).

```
PERT Command: correlations
  correlations from the last GO
                                  1      2      3      4      5      6      7      8      9
   1  fwhm                   +1.000
   2  correction             -0.118 +1.000
   3  kev(0)                 -0.104 -0.149 +1.000
   4  layer 1 thickness      +0.036 +0.215 -0.187 +1.000
   5  layer 2 thickness      -0.500 +0.141 -0.071 -0.089 +1.000
   6  layer 3 thickness      +0.036 +0.202 -0.006 +0.039 -0.086 +1.000
   7  layer 2 composition Mn -0.196 -0.328 +0.023 -0.123 +0.539 -0.120 +1.000
   8  kev/ch                 +0.168 +0.090 -0.979 +0.064 -0.046 -0.002 -0.057 +1.000
   9  layer 4 thickness      +0.157 -0.188 -0.444 +0.001 -0.156 -0.176 -0.001 +0.468 +1.000
```

That is the [MnPt example](../getting-started/mnpt-rbs-pixe-check.md) after
its fourth `GO`. The calibration offset and gain (3 and 8) trade off almost
completely, because the window starts at channel 400: the offset is the
energy at channel 0, extrapolated from there. The Mn content follows the
MnPt thickness (5 and 7), since a thicker layer with more Mn gives a similar
Pt peak. A parameter without an uncertainty (see the report) shows `-`.

### Saving and clearing

#### `GET`

```
usage: GET <file> [GO]
```

Replays a saved `.pert` setup, replacing the current one. A trailing `GO`
runs the fit right after. `.pert` is added when the name has no extension.

```
PERT Command: get MnPt go
```

#### `SAVE`

```
usage: SAVE <file>
```

Writes the current setup (windows, fit mode, varying parameters and their
bounds) to a `.pert` file, as the PERT commands that recreate it.

```
PERT Command: save usual
wrote usual.pert
```

#### `CLEAR` `[new]`

```
usage: CLEAR [<n>]
```

Forgets the whole setup, or only varying parameter *n*, numbered as `PARMS`
lists them.

```
PERT Command: clear 3                 /* stop varying parameter [3] */
```

### Windows

#### `WINDOW`

```
usage: WINDOW <first> <last>
usage: WINDOW CLEAR [<n>]
```

Adds an error window: only these channels count in the fit. Up to 10
windows; with none, the whole spectrum counts. The plots shade them in
light blue ([`HIGHLIGHT`](#highlight-new)). `WINDOW CLEAR` removes all
windows, `WINDOW CLEAR <n>` only window *n*. With no argument, shows the
setup like `PARMS`.

```
PERT Command: window 800 1200
  error windows [1] 800-1200
```

#### `NORMALIZE`

```
usage: NORMALIZE <first> <last>
usage: NORMALIZE CLEAR
```

Scales the data to the simulation over these channels, to absorb a charge or
dose error. After `GO`, the scale is stored in the buffer's
[`CORRECTION`](buffers.md#correction). Cannot be combined with varying
`CORRECTION`. The plots shade it in light orange
([`HIGHLIGHT`](#highlight-new)).

```
PERT Command: normalize 300 400
  normalisation window 300-400
```

The scale stands for the dose, so with [`PIXWIN`](#pixwin-new) windows it is
applied to the PIXE spectrum too.

#### `PIXWIN` `[new]`

```
usage: PIXWIN <first> <last>
usage: PIXWIN CLEAR [<n>]
```

Sets the PIXE channels that the parameters fitted to the PIXE spectrum are
fitted over. Channels are numbered as the `.PIX` file numbers them, as
PIXE `REGION` takes them. This is for alloys whose elements overlap in RBS
but not in their X-ray lines: Ta–W, Fe–Ni, Ni–Co.

**You choose, element by element, which spectrum fits it.** `COMPOSITION`,
`ATOMS` and `SPECIES` take `PIXE` after the element
([`COMPOSITION 2 Fe PIXE`](#composition)). Without it, or with `RBS`, the
element is fitted to the RBS spectrum, as in RUMP. Everything else —
thicknesses, the RBS calibration, beam — is always fitted to RBS. The PIXE
spectrum's own calibration can be fitted to it too, with
[`PIXOFFSET`](#pixoffset-new) and [`PIXSLOPE`](#pixslope-new). GO then
alternates:

1. the `PIXE` parameters, H with [`PIXH`](#pixh-new) and the PIXE
   calibration, fitted to the PIXE spectrum over the `PIXWIN` channels,
   everything else held;
2. the rest fitted to the RBS spectrum over the [`WINDOW`](#window)
   channels, the PIXE parameters held;

and repeats both until no value moves by more than 0.1 % (at most 10
rounds), since the two depend on each other a little: the PIXE yields on
the thicknesses, the RBS spectrum on the composition. Each parameter is
fitted to one spectrum only, so the two never pull against each other.
GO reports each spectrum's chi-square, and how many rounds it took.

* **Put the windows on clear peaks.** The PIXE continuum isn't simulated, so
  a window over background would be fitted to nothing. One window may span a
  whole group of lines. Overlaps such as Fe Kβ on Ni Kα, or Ta Lβ near W Lα,
  are fine, because the simulation has every line.
* **Leave an element unvaried as the reference.** In MODE COMP only the
  ratios count: fit `Ta` to PIXE against a fixed `W`, and the thickness to
  RBS. GO refuses every element of a layer fitted to PIXE in MODE COMP.
* **A normalisation window** ([`NORMALIZE`](#normalize)) sets the dose for
  the PIXE data too.

GO refuses `PIXE` parameters without `PIXWIN` windows or without a PIXE
spectrum in the buffer (`PIXE GET`, or `PAIR ON`), and an element with no
simulated counts in the windows — O in an oxide, say — since the PIXE
spectrum can say nothing about it.

Up to 10 windows. `PIXWIN CLEAR` removes all of them, `PIXWIN CLEAR <n>`
only window *n*, and `PIXWIN` alone lists them. They're saved with `SAVE`,
so snapshots keep them too. The PIXE window shades them
([`HIGHLIGHT`](#highlight-new)), and its `COMPARE` scores the chi-square
over them. `PARMS` shows the spectrum each parameter is fitted to, and H:

```
PERT Command: window 380 500
PERT Command: pixwin 786 994        /* Ta L and W L lines, 7.9-10 keV */
PERT Command: composition 1 Ta pixe
PERT Command: thickness 1
PERT Command: pixh
PERT Command: parms
  mode        multiple variable
  autocmp     off
  autosnap    off
  highlight   on
  error win   [1] 380-500
  norm win    (none)
  PIXE win    [1] 786-994
  PIXE H      K 1   L 1.25   M 1   L fitted (Ta L lines in the PIXE windows)
  varying:
    [1] layer 1 composition Ta       PIXE
    [2] layer 1 thickness            RBS
    [3] PIXH                         PIXE
PERT Command: go
  Fitting film: Si [20000/cm2] - WTa2 [1000/cm2]
  PIXE, channels 786-994: layer 1 composition Ta, PIXH L
  RBS, channels 380-500:  layer 1 thickness

  fit took 1.06 s, 2 rounds PIXE -> RBS

  PIXE: reduced chi-square 1.1153 on 207 dof   (was 10.7757)   p 0.122
        R-factor 8.40 %   residual runs 76, 72 if random (z +0.6)
  RBS:  reduced chi-square 1.5234 on 120 dof   (was 1.5276)   p 1.9e-04
        R-factor 0.70 %   residual runs 53, 52 if random (z +0.2)
  both: reduced chi-square 1.2651 on 327 dof   p 8.0e-04
  40 evaluations, converged

  uncertainties: 1 sigma, statistical only; x1.06 PIXE, x1.23 RBS for chi-square/dof > 1
  layer 1 composition Ta            1.01684  +/- 0.02165   (was 2)
  layer 1 thickness               1000 /cm2  +/- 0.2291 /cm2   (was 1000 /cm2)
  PIXH L                           0.990994  +/- 0.009176   (was 1.25)

  layer 1: 999.86 +/- 0.23 /CM2
    W   49.58 +/- 0.53 at.%   495.8 +/- 5.3 /CM2
    Ta  50.42 +/- 0.53 at.%   504.1 +/- 5.3 /CM2

  film: Si [20000/cm2] - WTa1.02 [1000/cm2]
```

That is a simulated W–Ta film (truth: Ta 1, H 1) started at Ta 2 with H_L
25% off. From RBS alone the same fit gives Ta to ±0.070; the PIXE lines
narrow it to ±0.022. Each spectrum gets its own goodness of fit, and `both`
gives the two together. The uncertainties of a parameter fitted to one
spectrum include what it shares with the parameters fitted to the other:
the thickness from RBS moves the PIXE lines too. The whole analysis of a measured Fe–Ni film, from
loading the data to saving the session, is the
[FeNi worked example](../getting-started/feni-rbs-pixe.md).

`PIXWIN`, `PIXH`, `PIXOFFSET` and `PIXSLOPE` need four letters at least
(`PIXW`, `PIXH`, `PIXO`, `PIXS`), so that `PIXE` (or `PIX`) still
opens the PIXE prompt from PERT, as it does at every other prompt.

### Parameters

Each command below adds one parameter to vary; selecting the same one again
replaces it. Layer numbers are the ones `SHOW` lists.

Every parameter takes an optional `<min> <max>` bound at the end: give both
or neither. The fit stays inside the bound. `PARMS` shows it, and
`SAVE`/`GET` keep it. A `THICKNESS` bound is in the layer's own unit (the one
`SHOW` lists, usually Å); an `ATOMS` bound is in 10¹⁵ at/cm².

#### `THICKNESS`

```
usage: THICKNESS <layer> [<min> <max>]
```

Varies a layer's thickness. Needs [MODE COMP](config.md#mode-new). The
bound is in the layer's own unit, e.g. Å for a layer `SHOW` lists in `A`.

```
PERT Command: thickness 2 300 360
```

#### `COMPOSITION`

```
usage: COMPOSITION <layer> <element> [PIXE|RBS] [<min> <max>]
```

Varies one element's stoichiometry in a layer. The element must already be
in that layer. Needs [MODE COMP](config.md#mode-new). `PIXE` fits it to the
PIXE spectrum over the [`PIXWIN`](#pixwin-new) channels instead of the RBS
one.

```
PERT Command: composition 2 Mn 2 4
```

!!! warning "Always keep one element fixed"
    Only the ratios within a layer matter, so varying every element of a
    layer together has no effect on the spectrum and the fit fails. In an
    *N*-element layer, vary at most *N*−1 of them.

#### `ATOMS` `[new]`

```
usage: ATOMS <layer> <element> [PIXE|RBS] [<min> <max>]
```

Varies one element's own areal density in a layer, keeping the other
elements' amounts fixed, in 10¹⁵ at/cm². Needs [MODE ATOMS](config.md#mode-new).
`PIXE` fits it to the PIXE spectrum over the [`PIXWIN`](#pixwin-new)
channels. With H calibrated and held (no [`PIXH`](#pixh-new)), every
element of a layer can be fitted to PIXE this way, each amount absolute.

```
PERT Command: atoms 2 Mn
```

#### `SPECIES`

```
usage: SPECIES <layer> <element> [PIXE|RBS] [<min> <max>]
```

Varies one element of a layer's [`SPECIES`](sim.md#species): the composition
the layer's [`EQUATION`](sim.md#equation) blends toward, not the
`COMPOSITION` it blends away from. The element must already be declared
there. `PIXE` fits it to the PIXE spectrum.

The species is normalised before it is used, like a `COMPOSITION` in
`MODE COMP`, so only the ratios between its elements count. `GO` therefore
refuses a selection no fit could move:

* a layer with no `EQUATION`, whose species is never used;
* every species element of a layer at once, including the only one. To fit
  how much of a one-element species there is, vary the `EQUATION`'s
  parameters instead.

```
PERT Command: species 2 Au
```

Before 2.1.1, `SPECIES` varied the element in the layer's `COMPOSITION` and
wrote the result into its species.

#### `EQUATION`

```
usage: EQUATION <layer> <n> [<min> <max>]
```

Varies parameter *n* of a layer's [`EQUATION`](sim.md#equation).

```
PERT Command: equation 2 2            /* the second equation parameter */
```

#### `STRAGGLE`

```
usage: STRAGGLE [<min> <max>]
```

Varies the sample's [straggling factor](sim.md#straggle).

```
PERT Command: straggle 0.5 2
```

#### `FUZZ`

Not implemented; it prints an error.

#### `MEV`

```
usage: MEV [<min> <max>]
```

Varies the beam energy, in MeV.

```
PERT Command: mev
```

#### `FWHM`

```
usage: FWHM [<min> <max>]
```

Varies the detector resolution, in keV.

```
PERT Command: fwhm 18 25
```

#### `THETA`

```
usage: THETA [<min> <max>]
```

Varies the sample tilt, in degrees. With `GEOMETRY IBM` or `CORNELL` the exit
angle follows it; with `GENERAL` it stays at `PSI` (see [Experimental
geometry](geometry.md)).

```
PERT Command: theta -12 -6
```

#### `CORRECTION`

```
usage: CORRECTION [<min> <max>]
```

Varies the buffer's normalisation factor ([`CORRECTION`](buffers.md#correction)).
Cannot be combined with a `NORMALIZE` window.

```
PERT Command: correction
```

#### `SLOPE` / `KEV/CH`

```
usage: SLOPE [<min> <max>]
```

Varies the energy calibration's slope, in keV per channel.

```
PERT Command: slope
```

#### `KEV(0)` / `OFFSET`

```
usage: KEV(0) [<min> <max>]
```

Varies the RBS energy calibration's offset, in keV, e.g. to follow a
sample-charging shift. `OFFSET` is a synonym; both save as `kev(0)`. The
PIXE spectrum's offset is [`PIXOFFSET`](#pixoffset-new).

```
PERT Command: kev(0)
```

#### `PIXH` `[new]`

```
usage: PIXH [<min> <max>]
```

Varies the PIXE instrumental constant H together with the parameters
fitted to the PIXE spectrum. GO varies H of each shell (K, L or M) whose
lines of those elements fall in the [`PIXWIN`](#pixwin-new) channels: Fe
and Ni K lines in the windows, H_K. The PIXE spectrum then gives only the
ratios of the elements, which is all it needs to. The fitted H is written
back to the PIXE setup (PIXE `H`).

Without `PIXH`, H stays at the PIXE prompt's values, as calibrated on a
standard: the PIXE spectrum then gives absolute amounts. `PARMS` says
which H is fitted, and why:

```
PERT Command: pixh
  varying PIXH
PERT Command: parms
  ...
  PIXE H      K 1   L 1.25   M 1   L fitted (Ta L lines in the PIXE windows)
```

H scales the counts of every element in its shell, so some element with
lines there must not be fitted to PIXE: its amount, from RBS, sets the
scale. GO refuses `PIXH` when every element with lines of a fitted shell
in the windows is fitted to PIXE (`ATOMS 1 W PIXE` and `ATOMS 1 Ta PIXE`
together, say).

#### `PIXOFFSET` `[new]`

```
usage: PIXOFFSET [<min> <max>]
```

Varies the PIXE spectrum's energy offset, in keV, fitted to the PIXE
spectrum over the [`PIXWIN`](#pixwin-new) channels: it moves the simulated
peaks until they sit on the measured ones. The X-ray detector's
calibration drifts a little from run to run, and a peak a few eV off
leaves a large residual on either side of it that no composition or H
can fit away.

GO starts from the spectrum's own calibration (its header, or PIXE
`CALIB`) and writes the fitted value back to **that spectrum only**, not
to PIXE `CALIB`'s default: each measurement keeps its own, and the next
file starts again from its own header. A
[`SNAPSHOT`](shell.md#snapshot-snap-new) saves it. Nothing else needs to be fitted to PIXE: `PIXOFFSET` alone, with
every amount from RBS, just lines the PIXE calibration up.

```
PERT Command: pixwin 618 846         /* Fe and Ni K lines, 6.2-8.5 keV */
PERT Command: pixoffset
PERT Command: go
  Fitting film: Si [20000/cm2] - NiFe0.25 [1000/cm2]
  PIXE, channels 618-846: pixoffset

  fit took 0.13 s

  PIXE: reduced chi-square 0.8583 on 228 dof   (was 11.2338)   p 0.941
        R-factor 7.38 %   residual runs 48, 50 if random (z -0.5)
  8 evaluations, converged

  uncertainties: 1 sigma, statistical only
  pixoffset                  -0.0381253 keV  +/- 0.0005252 keV   (was -0.0636456 keV)
```

That's a simulated Ni–Fe film whose header offset was 25 eV off (truth:
−0.0386 keV).

**Meant for `~/.pyrumprc`.** A drifting calibration is the rule, not the
exception, so put `PIXOFFSET` (and `PIXSLOPE`) in your startup file:

```
pert pixoffset -0.1 0.1
```

Unlike the other selections it is *standing*: it survives `PERT GET` of a
`.pert` file that doesn't mention it, and `CLEAR` (which says what it
kept). `CLEAR <n>` removes it. Since no `PIXWIN` is set at startup,
selecting it only notes that it needs one. GO then:

* with `PIXWIN` windows and a PIXE spectrum in the buffer, fits it;
* without either, **warns and leaves it out** — an RBS-only fit runs as
  before — and says so in the `.report` too:

```
  warning: PIXOFFSET not varied: no PIXWIN channels are set -- PIXWIN <lo> <hi> on clear PIXE peaks
```

GO refuses it when no simulated line falls in the `PIXWIN` windows: there
is nothing to line up. The fit finds shifts up to about one peak width
(≈ 50 eV); for a larger one, set a closer start with PIXE `CALIB` first.

#### `PIXSLOPE` `[new]`

```
usage: PIXSLOPE [<min> <max>]
```

Varies the PIXE spectrum's gain, in keV per channel — otherwise as
[`PIXOFFSET`](#pixoffset-new): fitted over the `PIXWIN` channels, written
back to the spectrum only, standing, left out with a warning when there is
nothing to fit it to.

With `PIXOFFSET`, it needs lines **far apart**: over one peak the offset
and the gain trade off. Put one window low and one high, e.g. on Si K
(1.74 keV) and on the film's K or L lines. GO warns when the lines in the
windows span less than 1 keV:

```
PERT Command: pixwin 162 192         /* Si K, 1.6-1.9 keV */
PERT Command: pixwin 618 846         /* Fe and Ni K, 6.2-8.5 keV */
PERT Command: pixoffset
PERT Command: pixslope
PERT Command: go
  ...
  PIXE: reduced chi-square 0.8852 on 258 dof   (was 8.5888)   p 0.908
        R-factor 3.33 %   residual runs 63, 64 if random (z -0.3)
        chi-square per channel: 162-192 1.063, 618-846 0.853
  ...
  pixoffset                  -0.0388966 keV  +/- 0.0003075 keV   (was -0.0486456 keV)
  pixslope                   0.0100981 keV/ch  +/- 1.029e-06 keV/ch   (was 0.0101434 keV/ch)
```

There the header gain was 0.46 % high and its offset 10 eV off — the RC43
header error described under [PIXE: calibration](pixe.md#detector-setup).

### Reading the fit report

```
Your wish? pert get MnPt.pert go
  ...
  Fitting MA8408: Si [5um] - SiO2 [300SIO2] - Ru [40A] - Mn3Pt [300A] - Ru [40A]

  fit took 1.56 s

  reduced chi-square 4.2900 on 792 dof   (was 141.5915)   p < 1e-300
  R-factor 4.20 %   residual runs 152, 206 if random (z -5.3)
  66 evaluations, converged

  uncertainties: 1 sigma, statistical only; x2.07 for chi-square/dof > 1
  fwhm                              19.2299  +/- 0.1558   (was 15)
  correction                       0.855636  +/- 0.003475   (was 1)
  kev(0)                            47.3853  +/- 0.6828   (was 48)
  layer 1 thickness                    40 A  +/- 0.6479 A   (was 40 A)   [29 /CM2]
  layer 2 thickness                   314 A  +/- 1.387 A   (was 300 A)   [242 /CM2]
  layer 3 thickness                    41 A  +/- 0.6569 A   (was 40 A)   [30 /CM2]
  layer 2 composition Mn            2.74154  +/- 0.03019   (was 3)
  kev/ch                            1.59761  +/- 0.0006729   (was 1.59)
  layer 4 thickness                325 SIO2  +/- 15.65 SIO2   (was 300 SIO2)   [215 /CM2]

  layer 2: 241.6 +/- 1.1 /CM2
    Mn  73.27 +/- 0.22 at.%    177.1 +/- 1.1 /CM2
    Pt  26.73 +/- 0.22 at.%   64.59 +/- 0.44 /CM2

  layer 4: 215 +/- 10 /CM2
    Si  33.33 at.%    71.6 +/- 3.4 /CM2
    O   66.67 at.%   143.1 +/- 6.9 /CM2

  strongly correlated (|r| > 0.9), CORRELATIONS for all:
    kev(0) ~ kev/ch  -0.982

  MA8408: Si [5um] - SiO2 [325SIO2] - Ru [41A] - Mn2.74Pt [314A] - Ru [40A]
```

* **`Fitting MA8408: …`** — the sample name and the layer structure before the
  fit, substrate first. The last line shows the structure after it.
* **`reduced chi-square … on … dof`** — chi-square per degree of freedom,
  over the error windows; `(was …)` is the value before the fit. Near 1, the
  model explains the data as well as counting statistics allow. Much more
  than 1 means a systematic mismatch: a missing layer, a wrong calibration or
  geometry, or non-Rutherford scattering in the window. Much less than 1
  usually means the window is too narrow, or reaches into channels with only
  a few counts: below about 5 counts a channel, even a perfect model gives
  less than 1. Keep the window on channels with counts. The degrees of
  freedom count only window channels where the model predicts counts.
  Channels predicted empty add nothing to chi-square, so counting them, as
  RUMP does, would make the fit look better than it is. A
  `warning: … no predicted counts` line names them.
* **`p …`** — the probability of a chi-square this large or larger if the
  model were exactly right and only counting statistics remained. For
  high-statistics RBS it is nearly always tiny: with 10⁵ counts in a peak, a
  1 % stopping-power error is already many standard deviations. Read it next to
  the runs test, not on its own.
* **`R-factor`** — Σ|measured − simulated| / Σ measured over the windows.
  Chi-square grows with the counts for the same relative misfit, so it can't
  compare a long measurement with a short one; the R-factor can.
* **`residual runs … if random (z …)`** — how often the residual's sign
  changes from channel to channel, over the channels predicting at least 10
  counts. (Below that, a channel mostly measures 0, and an empty tail would
  read as one long run.) A model that is right leaves random signs, about as
  many runs as printed after it, z near 0. A systematic misfit (an edge in
  the wrong place, a missing layer, a stopping power off) leaves long
  stretches of one sign: far fewer runs, z well below −3, as here. That is
  what chi-square can't tell you: noise larger than Poisson raises
  chi-square just as much but leaves z near 0.
* **`chi-square per channel: …`** — only with more than one error window:
  which one is fitted worst.
* **`both: …`** — only when parameters are fitted to the PIXE spectrum too:
  the RBS and the PIXE chi-square together, over every parameter.
* **`… evaluations, converged`** — how many simulations the fit ran. `did not
  converge` means it stopped at its limit first: check the starting values
  or narrow the window before trusting the numbers.
* **`uncertainties: …`** — what the `+/-` mean: one standard deviation, from
  counting statistics. When chi-square/dof is above 1, the model does not
  fit the data as closely as counting statistics would allow, and the
  uncertainties are multiplied by √(chi-square/dof) (the factor printed,
  per spectrum). They are never made smaller for chi-square/dof below 1.
  Nothing held fixed counts: stopping powers (3–5 % typically), the solid
  angle, the charge, the geometry. For thicknesses, those systematic errors
  are usually larger than the statistical ones shown.
* **One line per parameter** — the fitted value, its uncertainty, and the
  starting value. As in [`SIM SHOW`](sim.md#show), the other
  [`MODE`](config.md#mode-new)'s view follows in brackets. A `THICKNESS` is in
  the layer's own unit, with its 10¹⁵ at/cm² (`/CM2`) in brackets. An `ATOMS`
  amount is in `/CM2`, with the layer's resulting thickness in Å in
  brackets. Instead of an uncertainty, `(at bound)` means the fit stopped on
  one of the parameter's `<min> <max>` bounds (or on 0 for a thickness or an
  amount): the bound holds it there, not the data. `(unconstrained)` means
  the data in the windows don't depend on it at all. `(degenerate)` means
  some combination of the parameters is not pinned by the data, so no
  uncertainty is meaningful.
* **`layer …:`** — for each layer whose thickness or composition was varied,
  its total in 10¹⁵ at/cm², then each element's share in at.% and its own
  areal density. A `COMPOSITION` coefficient is only relative to the others,
  and the areal density depends on the thickness as well, so these come from
  the full covariance, correlations included. A share with no `+/-` is
  fixed: only the thickness was varied. A single-element layer whose
  thickness alone was varied is left out, because its thickness line says it
  all.
* **`strongly correlated`** — pairs of parameters with |correlation| above
  0.9: the data pin only a combination of the two. Here the offset and the
  gain trade off, because the window starts far from channel 0.
  [`CORRELATIONS`](#correlations-new) prints the whole matrix.
* **`data scaled by …`** — only with a `NORMALIZE` window: the scale applied,
  and the `CORRECTION` it was stored as.

The `.report` an [`AUTOSNAP`](#autosnap-new) or `SNAP` writes keeps all of
these lines.
