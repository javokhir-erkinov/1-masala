"""Figure style for the revision checks: Okabe-Ito colours, one colour + one line style
+ one marker per series (no shades of a single colour), 600 dpi PNG + vector PDF.
Follows tools/q1_style.py for fonts, sizes and spines."""
import matplotlib as mpl
import matplotlib.pyplot as plt

MM = 1 / 25.4
W1, W2 = 85 * MM, 160 * MM
OKABE_ITO = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#F0E442", "#000000"]
LINES = ["-", "--", "-.", ":", (0, (5, 1)), (0, (3, 1, 1, 1, 1, 1)), (0, (1, 1)), (0, (8, 2, 2, 2))]
MARKERS = ["o", "s", "^", "D", "v", "P", "X", "*"]


def series(i):
    """Style of series i: colour, line style and marker are all distinct."""
    return dict(color=OKABE_ITO[i % 8], ls=LINES[i % 8], marker=MARKERS[i % 8])


def apply():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic",
        "mathtext.bf": "sans:bold", "mathtext.default": "it",
        "font.size": 8, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 7.5,
        "xtick.labelsize": 8, "ytick.labelsize": 8,
        "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8,
        "lines.linewidth": 1.3, "lines.markersize": 3.5, "legend.frameon": False,
        "figure.constrained_layout.use": True, "savefig.dpi": 600,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def panel(ax, s):
    ax.text(-0.02, 1.02, s, transform=ax.transAxes, ha="right", va="bottom", fontsize=10, fontweight="bold")


def save(fig, path):
    path = str(path)
    stem = path.rsplit(".", 1)[0]
    fig.savefig(stem + ".png", dpi=600, bbox_inches="tight", pad_inches=0.03, metadata={"Software": None})
    fig.savefig(stem + ".pdf", bbox_inches="tight", pad_inches=0.03,
                metadata={"Creator": None, "Producer": None, "CreationDate": None})
    plt.close(fig)
