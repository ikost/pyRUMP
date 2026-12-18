"""Labelled markers hanging from a plot's top edge, shared by both windows.

The PIXE window marks the sample's X-ray lines with them, and the RBS window
the elements' surface edges (MARKERS, ELEMENT): a thin crimson tick at the
true position, a leader to a vertical label, labels spread apart where marks
crowd and merged where they can't be told apart -- the usual X-ray spectrum
layout. The y axis is raised so the data stay clear of the labels.

Positions are in the axes' own x units (keV or channels); nothing here
knows which.
"""

from __future__ import annotations

import numpy as np

COLOR = "crimson"
#: Layout of the markers, in axes fractions from the top edge: the tick at
#: the true position, then a leader to where its label sits.
_TICK_END, _LABEL_TOP = 0.03, 0.07
#: The data are kept below this fraction of the axes height, so the labels
#: hanging from the top edge stay clear of the peaks.
_DATA_CEILING = 0.70
_LABEL_FONT_PT = 7.0
#: Marks this close (in label widths) are one label: they can't be told
#: apart on screen anyway ("Mn Lα/Lβ1", "Mn / Fe").
MERGE_WIDTHS = 0.4


def label_width(ax) -> float:
    """How much of the x axis one vertical label takes up."""
    low, high = ax.get_xlim()
    width_pt = ax.get_window_extent().width * 72.0 / ax.figure.dpi
    return (high - low) * 1.3 * _LABEL_FONT_PT / max(width_pt, 1.0)


def merged(marks, gap: float) -> list[tuple[float, str]]:
    """Cluster ``(x, symbol, detail)`` marks, sorted by x, closer than
    ``gap`` into one ``(mean x, label)``, naming each element once. The
    details (X-ray line names) follow the symbol; an empty detail adds
    nothing, so ``(x, "Mn", "")`` is labelled just "Mn"."""
    clusters: list[list[tuple[float, str, str]]] = []
    for mark in marks:
        if clusters and mark[0] - clusters[-1][-1][0] < gap:
            clusters[-1].append(mark)
        else:
            clusters.append([mark])
    result = []
    for cluster in clusters:
        by_element: dict[str, list[str]] = {}
        for _, symbol, detail in cluster:
            details = by_element.setdefault(symbol, [])
            if detail and detail not in details:
                details.append(detail)
        label = " / ".join(
            f"{symbol} {'/'.join(details)}" if details else symbol
            for symbol, details in by_element.items()
        )
        result.append((sum(m[0] for m in cluster) / len(cluster), label))
    return result


def visible_peak(ax) -> float | None:
    """The highest finite y of the lines drawn so far, inside the x range."""
    low, high = sorted(ax.get_xlim())
    peaks = []
    for line in ax.get_lines():
        x = np.asarray(line.get_xdata(), dtype=float)
        y = np.asarray(line.get_ydata(), dtype=float)
        if x.shape != y.shape or not x.size:
            continue
        inside = (x >= low) & (x <= high) & np.isfinite(y)
        if inside.any():
            peaks.append(float(y[inside].max()))
    return max(peaks) if peaks else None


def make_headroom(ax, peak: float, yscale: str) -> None:
    """Raise the top of the y axis so data up to ``peak`` stay below the labels."""
    if not np.isfinite(peak):
        return
    bottom, _ = ax.get_ylim()
    if peak <= bottom:
        return
    if yscale == "log":
        top = bottom * (peak / bottom) ** (1.0 / _DATA_CEILING)
    elif yscale == "sqrt":
        root = np.sqrt(max(bottom, 0.0))
        top = (root + (np.sqrt(peak) - root) / _DATA_CEILING) ** 2
    else:
        top = bottom + (peak - bottom) / _DATA_CEILING
    ax.set_ylim(top=top)


def draw(ax, marks: list[tuple[float, str]]) -> None:
    """Ticks hanging from the top edge at each ``(x, label)``, each led to a
    vertical label. Labels are spread apart to one label width where marks
    crowd, while the ticks stay at the true positions."""
    low, high = ax.get_xlim()
    positions = spread([x for x, _ in marks], label_width(ax), low, high)
    trans = ax.get_xaxis_transform()
    for (x, label), at in zip(marks, positions):
        ax.plot([x, x, at], [1.0, 1.0 - _TICK_END, 1.0 - _LABEL_TOP],
                transform=trans, color=COLOR, lw=0.8)
        ax.annotate(label, (at, 1.0 - _LABEL_TOP), xycoords=trans, xytext=(0, -1),
                    textcoords="offset points", rotation=90, ha="center", va="top",
                    fontsize=_LABEL_FONT_PT, color=COLOR)


def spread(wanted: list[float], gap: float, low: float, high: float) -> list[float]:
    """Positions as close to ``wanted`` (sorted) as possible, at least
    ``gap`` apart: each crowded run is laid out evenly around its own mean,
    and runs that then touch are merged, until none overlap."""
    groups = [[x] for x in wanted]  # each group: the wanted positions it holds
    centres = list(wanted)
    changed = True
    while changed:
        changed = False
        for i in range(len(groups) - 1):
            half_i = (len(groups[i]) - 1) * gap / 2
            half_j = (len(groups[i + 1]) - 1) * gap / 2
            if centres[i + 1] - half_j - (centres[i] + half_i) < gap:
                groups[i] += groups.pop(i + 1)
                centres.pop(i + 1)
                centres[i] = sum(groups[i]) / len(groups[i])
                changed = True
                break
    positions = []
    for group, centre in zip(groups, centres):
        half = (len(group) - 1) * gap / 2
        centre = min(max(centre, low + half), high - half)  # stay inside the axes
        positions += [centre - half + k * gap for k in range(len(group))]
    return positions
