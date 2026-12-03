"""Runs a figure script and writes the data of every saved figure to CSV.
imshow and contourf fields are written as x/y/z at the cell centres.
Run: python vositalar/rasm_csv.py <figure script.py> [script arguments]
Output: natijalar_csv/<figure name>.csv (UTF-8, comma-separated).
Columns: panel (a, b, ...), element (chiziq = line, nuqtalar = points, maydon = field, ustun = bar),
nom (legend label), x, y, z (value for a field), x_nom, y_nom (axis labels)."""
import csv, os, runpy, sys
import weakref
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib.figure import Figure
from matplotlib.axes import Axes
from matplotlib.collections import PathCollection, QuadMesh, PolyCollection
from matplotlib.patches import Rectangle

PAPKA = "natijalar_csv"
_asl = Figure.savefig
_asl_contourf = Axes.contourf
_maydonlar = weakref.WeakKeyDictionary()


def _koordinatalar(x, y, z):
    z = np.asarray(z, dtype=float)
    if z.ndim != 2:
        return None
    if x is None or y is None:
        x, y = np.meshgrid(np.arange(z.shape[1]), np.arange(z.shape[0]))
    else:
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        if x.ndim == 1 and y.ndim == 1:
            x, y = np.meshgrid(x, y)
        if x.shape != z.shape or y.shape != z.shape:
            return None
    return x, y, z


def _contourf(self, *args, **kwargs):
    cs = _asl_contourf(self, *args, **kwargs)
    if len(args) >= 3:
        xyz = _koordinatalar(args[0], args[1], args[2])
    elif len(args) == 1:
        xyz = _koordinatalar(None, None, args[0])
    else:
        xyz = None
    if xyz is not None:
        _maydonlar.setdefault(self, []).append(xyz)
    return cs


Axes.contourf = _contourf


def _qatorlar(fig):
    q = []
    axes = [a for a in fig.axes if a.get_label() != "<colorbar>"]
    for i, ax in enumerate(axes):
        p = chr(ord("a") + i) if len(axes) > 1 else ""
        xn, yn = ax.get_xlabel(), ax.get_ylabel()
        for x, y, z in _maydonlar.get(ax, []):
            for a, b, v in zip(x.ravel(), y.ravel(), z.ravel()):
                q.append([p, "maydon", "", a, b, v, xn, yn])
        for ln in ax.get_lines():
            x, y = np.asarray(ln.get_xdata(), float), np.asarray(ln.get_ydata(), float)
            nom = ln.get_label()
            nom = "" if nom.startswith("_") else nom
            for a, b in zip(x, y):
                q.append([p, "chiziq", nom, a, b, "", xn, yn])
        for c in ax.collections:
            nom = c.get_label(); nom = "" if nom.startswith("_") else nom
            if isinstance(c, QuadMesh):
                z = np.asarray(c.get_array(), float).ravel()
                cr = c.get_coordinates()
                xc = 0.25 * (cr[:-1, :-1, 0] + cr[1:, :-1, 0] + cr[:-1, 1:, 0] + cr[1:, 1:, 0]).ravel()
                yc = 0.25 * (cr[:-1, :-1, 1] + cr[1:, :-1, 1] + cr[:-1, 1:, 1] + cr[1:, 1:, 1]).ravel()
                for a, b, v in zip(xc, yc, z):
                    q.append([p, "maydon", nom, a, b, v, xn, yn])
            elif isinstance(c, PathCollection):
                off = c.get_offsets(); arr = c.get_array()
                for k, (a, b) in enumerate(np.asarray(off, float)):
                    v = "" if arr is None or len(arr) <= k else float(np.asarray(arr).ravel()[k])
                    q.append([p, "nuqtalar", nom, a, b, v, xn, yn])
        for im in ax.images:
            z = np.asarray(im.get_array(), float)
            x0, x1, y0, y1 = im.get_extent()
            ny, nx = z.shape[:2]
            xs = x0 + (np.arange(nx) + 0.5) * (x1 - x0) / nx
            ys = y0 + (np.arange(ny) + 0.5) * (y1 - y0) / ny
            if im.origin == "upper":
                ys = ys[::-1]
            for j in range(ny):
                for k in range(nx):
                    q.append([p, "maydon", "", xs[k], ys[j], z[j, k], xn, yn])
        for r in ax.patches:
            if isinstance(r, Rectangle) and r.get_width() != 0 and ax.containers:
                nom = r.get_label(); nom = "" if nom.startswith("_") else nom
                q.append([p, "ustun", nom, r.get_x() + r.get_width() / 2, r.get_height(), "", xn, yn])
    return q


def export_maydon_csv(yol, x, y, z, nomlar):
    """Write existing 2D field arrays to the standard plot-data CSV schema."""
    x, y, z = np.asarray(x, dtype=float), np.asarray(y, dtype=float), np.asarray(z, dtype=float)
    if z.ndim == 2:
        z = z[np.newaxis, ...]
    if z.ndim != 3 or z.shape[1:] != (len(y), len(x)) or len(nomlar) != z.shape[0]:
        raise ValueError("Field arrays must have shape (panels, len(y), len(x)) and a name per panel.")
    os.makedirs(os.path.dirname(yol) or ".", exist_ok=True)
    with open(yol, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["panel", "element", "nom", "x", "y", "z", "x_nom", "y_nom"])
        for k, (field, name) in enumerate(zip(z, nomlar)):
            panel = chr(ord("a") + k) if z.shape[0] > 1 else ""
            for j, yy in enumerate(y):
                for i, xx in enumerate(x):
                    w.writerow([panel, "maydon", name, xx, yy, field[j, i], "", ""])
    return yol


def _savefig(self, fname, *a, **k):
    natija = _asl(self, fname, *a, **k)
    if isinstance(fname, (str, os.PathLike)):
        os.makedirs(PAPKA, exist_ok=True)
        yol = os.path.join(PAPKA, os.path.splitext(os.path.basename(str(fname)))[0] + ".csv")
        with open(yol, "w", newline="", encoding="utf-8-sig") as f:
            w = csv.writer(f)
            w.writerow(["panel", "element", "nom", "x", "y", "z", "x_nom", "y_nom"])
            w.writerows(_qatorlar(self))
        print("CSV:", yol, flush=True)
    return natija


Figure.savefig = _savefig
if __name__ == "__main__":
    skript = sys.argv[1]
    sys.argv = sys.argv[1:]
    sys.path.insert(0, os.path.dirname(os.path.abspath(skript)))
    runpy.run_path(skript, run_name="__main__")
