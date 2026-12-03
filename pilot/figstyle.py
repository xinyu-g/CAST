"""Shared panel-title style for the report figures (2026-11-30).

Importing this module patches Axes.set_title: a title that starts with a panel letter, written as "(a) ..." or
r"$\\bf{(a)}$ ...", is split into the bold letter, placed LETTER_DX points to the left of the panel's left edge on
the title baseline, and the rest of the title centred over the panel. Other titles are unchanged.

It also patches FigureCanvasBase.print_figure (used by savefig and by notebook inline display): before a figure is
drawn, the panel letters of panels in the same column are moved to a common x, the leftmost of them. Panels are in
the same column when their horizontal extents overlap by more than half of the narrower one.
"""
import re
import matplotlib as mpl
from matplotlib.axes import Axes
from matplotlib.backend_bases import FigureCanvasBase

LETTER_DX = -16  # points left of the axes' left edge
_orig = Axes.set_title
_PAT = re.compile(r"^\s*(?:\$\\bf\{\((\w)\)\}\$|\((\w)\))\s*(.*)$", re.S)


def _set_title(self, label, *args, **kw):
    m = _PAT.match(label) if isinstance(label, str) and kw.get("loc", "center") == "left" else None
    if not m:
        return _orig(self, label, *args, **kw)
    letter, rest = m.group(1) or m.group(2), m.group(3)
    kw.pop("loc", None)
    kw.pop("fontweight", None)
    pad = kw.get("pad", mpl.rcParams["axes.titlepad"])
    if rest:
        _orig(self, rest, *args, loc="center", **kw)
    size = kw.get("fontsize", mpl.rcParams["axes.titlesize"])
    color = kw.get("color", mpl.rcParams["axes.titlecolor"] if mpl.rcParams["axes.titlecolor"] != "auto" else "black")
    ann = self.annotate(f"({letter})", xy=(0, 1), xycoords="axes fraction", xytext=(LETTER_DX, pad),
                         textcoords="offset points", ha="right" if LETTER_DX < -30 else "left", va="baseline",
                         fontsize=size, fontweight="bold", color=color, annotation_clip=False)
    self._panel_letter = ann
    return ann


Axes.set_title = _set_title


def _all_axes(fig):
    out = list(fig.axes)
    for sf in getattr(fig, "subfigs", []):
        out += _all_axes(sf)
    return list(dict.fromkeys(out))


def align_letters(fig):
    """Move the panel letters of panels in the same column to the leftmost letter x of that column."""
    items = [(ax, ax._panel_letter) for ax in _all_axes(fig) if getattr(ax, "_panel_letter", None) is not None]
    if len(items) < 2:
        return
    fig.draw_without_rendering()
    r = fig._get_renderer()
    ext = [(ax.get_window_extent(r), ann) for ax, ann in items]
    cols = []
    for bb, ann in ext:
        for col in cols:
            cb = col[0][0]
            ov = min(bb.x1, cb.x1) - max(bb.x0, cb.x0)
            if ov > 0.5 * min(bb.width, cb.width):
                col.append((bb, ann))
                break
        else:
            cols.append([(bb, ann)])
    for col in cols:
        xs = [ann.get_window_extent(r).x0 for _, ann in col]
        target = min(xs)
        for (_, ann), x in zip(col, xs):
            dx, dy = ann.xyann
            ann.xyann = (dx + (target - x) * 72 / fig.dpi, dy)


_orig_print = FigureCanvasBase.print_figure


def _print_figure(self, *args, **kw):
    try:
        align_letters(self.figure)
    except Exception:  # alignment is cosmetic; never block saving
        pass
    return _orig_print(self, *args, **kw)


FigureCanvasBase.print_figure = _print_figure
