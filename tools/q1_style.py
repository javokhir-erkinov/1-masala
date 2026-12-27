"""Common style for the figures of the article.

Usage (at the top of a figure script):
    import q1_style as U
    U.apply_style()                   # font, axes, frame, colour cycle
    fig, ax = plt.subplots(figsize=(U.W1, 2.4))
    ...
    U.end_labels(ax)                  # label at the line end instead of a legend
    U.panel_letter(ax, "a)")          # bold panel letter at the top left
    U.save_figure(fig, "fig.png")     # 600 dpi PNG + vector PDF

Colours, font and sizes are set in one place at the top of this file.
"""
import os

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# ---- size: journal requirement (1 column ~85 mm, 2 columns; text width 160 mm on an A4 page)
MM = 1 / 25.4
W1 = 85 * MM          # one column
W2 = 160 * MM         # two columns (up to 175 mm if the journal allows)
DPI = 600             # line plot; a vector PDF is saved as well

# ---- colours (palette checked for colour-vision deficiency)
BLUE, DARK_ORANGE, GREEN = "#2a78d6", "#eb6834", "#1baf7a"
CATEGORICAL = [BLUE, DARK_ORANGE, GREEN]                          # up to 3 categorical groups, fixed order
SEQUENTIAL = ["#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#0d366b"]   # sequential: light = small
DIV = ["#1c5cab", "#86b6ef", "#f0efec", "#ec9a9a", "#d03b3b"]     # diverging: zero is grey
TEXT_COLOUR, TEXT2_COLOUR, AXIS_COLOUR, GREY_COLOUR, GRID_COLOUR, BACKGROUND = "#0b0b0b", "#52514e", "#3a3a38", "#898781", "#e1e0d9", "#f0f4fa"
LINESTYLES = ["-", "--", ":"]          # colour never carries meaning alone: line style differs as well
MARKER = ["o", "s", "^"]

# colour maps for fields (instead of rainbow/jet)
CMAP_SEQ = LinearSegmentedColormap.from_list("q1_sequential", [BACKGROUND] + SEQUENTIAL)
CMAP_DIV = LinearSegmentedColormap.from_list("q1_div", DIV)
for _c in (CMAP_SEQ, CMAP_DIV):
    try:
        mpl.colormaps.register(_c)
    except ValueError:
        pass


def sequential_colours(n):
    """n sequential colours (light to dark); for n <= 5 taken from the palette itself."""
    if n <= 1:
        return [BLUE]
    if n == 2:
        return [SEQUENTIAL[1], SEQUENTIAL[4]]
    if n == 3:
        return [SEQUENTIAL[0], SEQUENTIAL[2], SEQUENTIAL[4]]
    if n == 4:
        return [SEQUENTIAL[0], SEQUENTIAL[2], SEQUENTIAL[3], SEQUENTIAL[4]]
    if n == 5:
        return list(SEQUENTIAL)
    return [CMAP_SEQ(v) for v in np.linspace(0.25, 1, n)]


def apply_style():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "sans", "mathtext.it": "sans:italic", "mathtext.bf": "sans:bold",
        "mathtext.sf": "sans", "mathtext.cal": "sans", "mathtext.default": "it",
        "font.size": 8,
        "axes.labelsize": 9, "axes.titlesize": 9, "axes.titleweight": "normal",
        "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
        "text.color": TEXT_COLOUR, "axes.labelcolor": TEXT_COLOUR,
        "axes.edgecolor": AXIS_COLOUR, "axes.linewidth": 0.8,
        "xtick.color": AXIS_COLOUR, "ytick.color": AXIS_COLOUR, "xtick.labelcolor": TEXT_COLOUR, "ytick.labelcolor": TEXT_COLOUR,
        "xtick.major.width": 0.8, "ytick.major.width": 0.8, "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
        "xtick.direction": "out", "ytick.direction": "out",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": False, "grid.color": GRID_COLOUR, "grid.linewidth": 0.5, "grid.alpha": 1.0,
        "axes.prop_cycle": mpl.cycler(color=CATEGORICAL),
        "lines.linewidth": 1.3, "lines.markersize": 3.5,
        "legend.frameon": False, "legend.handlelength": 2.2,
        "image.cmap": "q1_sequential",
        "figure.dpi": 150, "savefig.dpi": DPI,
        "figure.constrained_layout.use": True,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })


def panel_letter(ax, s, x=-0.02, y=1.02, ha="right"):
    """Panel letter: top left, bold, 10 pt."""
    ax.text(x, y, s, transform=ax.transAxes, ha=ha, va="bottom", fontsize=10, fontweight="bold", color=TEXT_COLOUR)


def end_labels(ax, line_objs=None, label_texts=None, spacing_pt=9.5, dx=3, fontsize=8):
    """Instead of a legend, the name of every line at its end (right side), in black text rather than the
    line colour, with a small coloured marker. Labels are shifted vertically so that they do not overlap."""
    if line_objs is None:
        line_objs = [l for l in ax.get_lines() if not l.get_label().startswith("_")]
    if label_texts is None:
        label_texts = [l.get_label() for l in line_objs]
    fig = ax.figure
    fig.canvas.draw()
    T = ax.transData
    P = []
    for l, m in zip(line_objs, label_texts):
        x, y = np.asarray(l.get_xdata(), float), np.asarray(l.get_ydata(), float)
        ok = np.isfinite(x) & np.isfinite(y)
        x0, x1 = ax.get_xlim(); y0, y1 = sorted(ax.get_ylim())
        ok &= (x >= min(x0, x1)) & (x <= max(x0, x1)) & (y >= y0) & (y <= y1)
        if not ok.any():
            continue
        k = np.where(ok)[0][-1]
        px, py = T.transform((x[k], y[k]))
        P.append([py, px, x[k], y[k], m, l.get_color()])
    if not P:
        return
    P.sort(key=lambda p: p[0])
    d = spacing_pt * fig.dpi / 72
    yy = [p[0] for p in P]
    for i in range(1, len(yy)):
        yy[i] = max(yy[i], yy[i - 1] + d)
    # if it goes above the top, move it back down
    top = ax.get_window_extent().y1 + d
    if yy[-1] > top:
        yy[-1] = top
        for i in range(len(yy) - 2, -1, -1):
            yy[i] = min(yy[i], yy[i + 1] - d)
    for p, y in zip(P, yy):
        ax.annotate(p[4], xy=(p[2], p[3]), xycoords="data",
                    xytext=(dx, (y - p[0]) * 72 / fig.dpi), textcoords="offset points",
                    ha="left", va="center", fontsize=fontsize, color=TEXT_COLOUR, annotation_clip=False)


def empty_area(ax):
    """Area without computed values (empty) with light grey hatching, distinct from the lightest colour."""
    import matplotlib.patches as mp
    ax.add_patch(mp.Rectangle((0, 0), 1, 1, transform=ax.transAxes, facecolor="white", edgecolor=GRID_COLOUR,
                              hatch="////", lw=0, zorder=-10))


def contour_labels(ax, cl, fmt, fontsize=7.5):
    """Contour labels on a white background (readable over dark and light colours)."""
    tx = ax.clabel(cl, fmt=fmt, fontsize=fontsize, inline=True, inline_spacing=3)
    for t in list(tx):
        x, y = ax.transAxes.inverted().transform(ax.transData.transform(t.get_position()))
        if not (0.05 < x < 0.95 and 0.05 < y < 0.95):   # a label clipped at the edge is removed
            t.remove(); tx.remove(t); continue
        t.set_color(TEXT_COLOUR)
        t.set_bbox(dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85))
    return tx


def decimal_comma(*axs, x=True, y=True):
    """Decimal comma on the axes (also on log axes)."""
    import matplotlib.ticker as mt
    f = mt.FuncFormatter(lambda v, _: f"{v:g}".replace(".", ","))
    for a in axs:
        if x:
            a.xaxis.set_major_formatter(f)
        if y:
            a.yaxis.set_major_formatter(f)


def save_figure(fig, fig_path, pdf=True):
    """600 dpi PNG and vector PDF; no software name is written to the metadata."""
    stem, ext = os.path.splitext(fig_path)
    fig.savefig(fig_path, dpi=DPI, bbox_inches="tight", pad_inches=0.03, metadata={"Software": None})
    if pdf:
        fig.savefig(stem + ".pdf", bbox_inches="tight", pad_inches=0.03,
                    metadata={"Creator": None, "Producer": None, "CreationDate": None})
    plt.close(fig)
