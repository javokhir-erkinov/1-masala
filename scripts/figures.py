"""Figures 1-10 of the article (English), drawn from the stored results into results/figures.

The figure functions of experiments/final/figures_final.py, experiments/closing/figures_closing.py,
experiments/check/figures_check.py and experiments/check/figures_check_colours.py are imported and called. The
following is changed in memory only; no number is computed, every figure is drawn from the stored JSON, CSV, NPZ
and PKL files that these functions read (listed in <name>_en_sources.json).

fig05 (b), (c)  y label '|error|, % of U' (logarithmic axis).
fig06 (a)       y axis from 0.1; legends of (a) and (b) above the panels.
fig06 (b)-(d)   every field is a marker, no line joins the fields; markers of one field that would overlap are
                shifted sideways (marker transform, in points; the data x stay the field numbers); (b) 'rule with
                the largest t_c' gets the marker 'v'.

The axes of every figure are placed in the fixed box AXES_BOX (figure fractions, exact floats). The boxes were
measured with the constrained layout of the figures of the article, which were drawn with longer labels in a second
language as well (the inner box of the two); with them the figures are the same, byte for byte, as in the article.

Usage: python scripts/figures.py [--only fig05_verification,fig06_ten_fields] [--out DIR]
Written: <out>/<name>_en.png (600 dpi), <name>_en.pdf, <name>_en_sources.json, <name>_data.csv and
<out>/figures.json (PNG SHA-256 and wall time).
"""
import hashlib
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments" / "check"))
import figures_check_colours as K23  # noqa: E402
FK, FC, FF = K23.FK, K23.FC, K23.FF
import matplotlib  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.markers import MarkerStyle  # noqa: E402
from matplotlib.transforms import Affine2D  # noqa: E402

OUT = ROOT / "results" / "figures"
if "--out" in sys.argv:
    OUT = Path(sys.argv[sys.argv.index("--out") + 1]).resolve()
OUT.mkdir(parents=True, exist_ok=True)
FC.FIG = OUT                                            # all writers of the chain write here only
K23.OUT = OUT
FK.OUT = OUT
NAMES = [n for n in FC.FIGS if n != "figD1_beta"]
Y_LABEL_05_EN = "|error|, % of $U$"
FIG06_A_YMIN = 0.1
RULE_MARKER_06B = "v"
FIG06_HEIGHT_IN = 6.4
FIG06_B_YLIM = (8, 400)
SHIFT = 1.25                                            # sideways shift of overlapping markers, in marker sizes
AXES_BOX = {                                            # [left, bottom, width, height] of every axes
    "fig01_system": [
        [0.0066151125, 0.01389, 0.6785275651515149, 0.9190203766203704],
        [0.698372902651515, 0.01389, 0.295011984848485, 0.9190203766203704],
    ],
    "fig02_bounds": [
        [0.0964852513888889, 0.2496291928579981, 0.38261213611111106, 0.6793724414810823],
        [0.5964852513888889, 0.2496291928579981, 0.38261213611111106, 0.6793724414810823],
    ],
    "fig03_time_steps": [
        [0.06891135307345922, 0.14438722461685824, 0.4244735344265408, 0.7894891163793101],
        [0.5689113530734592, 0.14438722461685824, 0.4244735344265408, 0.7894891163793101],
    ],
    "fig04_rules": [
        [0.08696025138888891, 0.15327506585249043, 0.3975166116213198, 0.7807790319683907],
        [0.5958682758786801, 0.15327506585249043, 0.3975166116213198, 0.7807790319683907],
    ],
    "fig05_verification": [
        [0.07426025138888892, 0.592969430459105, 0.41912463611111095, 0.3672463425636574],
        [0.574260251388889, 0.592969430459105, 0.41912463611111095, 0.3672463425636574],
        [0.07426025138888892, 0.09296943045910494, 0.9191246361111111, 0.3672463425636574],
    ],
    "fig06_ten_fields": [
        [0.10666783398980037, 0.501375155906683, 0.38671705351019947, 0.33832398153032284],
        [0.5952265426893447, 0.501375155906683, 0.38671705351019947, 0.33832398153032284],
        [0.10666783398980037, 0.06542546115451389, 0.38671705351019947, 0.33832398153032284],
        [0.5952265426893447, 0.06542546115451389, 0.38671705351019947, 0.33832398153032284],
    ],
    "fig07_example": [
        [0.07849358472222225, 0.29839057585273693, 0.24750000333930117, 0.6457992475505516],
        [0.4132380291666667, 0.29839057585273693, 0.24750000333930117, 0.6457992475505516],
        [0.7458658069444446, 0.29839057585273693, 0.24750000333930117, 0.6457992475505516],
    ],
    "fig08_no_storage": [
        [0.18579730423280424, 0.18121706063034188, 0.8016024814814813, 0.802756016292735],
    ],
    "fig09_water_sources": [
        [0.0837852513888889, 0.6878590272547186, 0.4095996361111107, 0.2876227748063568],
        [0.5837852513888891, 0.6878590272547186, 0.4095996361111107, 0.2876227748063568],
        [0.0837852513888889, 0.14499909188034188, 0.4095996361111107, 0.2876227748063568],
        [0.5837852513888891, 0.14499909188034188, 0.4095996361111107, 0.2876227748063568],
    ],
    "fig10_threshold": [
        [0.06896858472222224, 0.5623268711419752, 0.41965380277777775, 0.32474555941358024],
        [0.5737310847222222, 0.5623268711419752, 0.41965380277777775, 0.32474555941358024],
        [0.06896858472222224, 0.09304954475308642, 0.41965380277777775, 0.32474555941358024],
        [0.5737310847222222, 0.09304954475308642, 0.41965380277777775, 0.32474555941358024],
    ],
}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


# ------------------------------------------------------------------ fig05
_fig05_base = FC.FIGS["fig05_verification"]


def fig05_verification(lang):
    fig, note, extra = _fig05_base(lang)
    for ax in fig.axes[1:3]:
        assert ax.get_yscale() == "log"
        ax.set_ylabel(Y_LABEL_05_EN)
    return fig, note, extra


# ------------------------------------------------------------------ fig06
_fig06_base = FC.FIGS["fig06_ten_fields"]


def _markers_only(ax):
    ax.q1_series = [(l_, c, "none", m) for (l_, c, ls, m) in ax.q1_series]
    for ln in ax.get_lines():
        if (ln.get_gid() or "").startswith("series"):
            ln.set_linestyle("none")
            ln.set_markevery(None)


def _shift_overlaps(fig, ax):
    """Split every series of the panel into pieces of equal sideways shift: markers of one field closer than one
    marker size (in points, after a constrained layout) are spread around the field symmetrically."""
    fig.set_layout_engine("constrained")
    fig.canvas.draw()
    lines = [ln for ln in ax.get_lines() if (ln.get_gid() or "").startswith("series")]
    pts = []                                            # (x, y_display_pt, series index, point index, ms)
    to_pt = 72.0 / fig.dpi
    for si, ln in enumerate(lines):
        xy = ax.transData.transform(np.column_stack([ln.get_xdata(), ln.get_ydata()]))
        for pi, (x, (_, yd)) in enumerate(zip(np.asarray(ln.get_xdata(), float), xy)):
            pts.append((x, yd * to_pt, si, pi, ln.get_markersize()))
    shift = {}
    for x in sorted({p[0] for p in pts}):
        col = sorted((p for p in pts if p[0] == x), key=lambda p: (p[1], p[2]))
        groups, cur = [], [col[0]]
        for p in col[1:]:
            if p[1] - cur[-1][1] < max(p[4], cur[-1][4]):
                cur.append(p)
            else:
                groups.append(cur)
                cur = [p]
        groups.append(cur)
        for g in groups:
            g = sorted(g, key=lambda p: p[2])
            for j, p in enumerate(g):
                shift[(p[2], p[3])] = (j - (len(g) - 1) / 2) * SHIFT
    n_shifted = sum(1 for v in shift.values() if v != 0)
    for si, ln in enumerate(lines):
        x, y = np.asarray(ln.get_xdata(), float), np.asarray(ln.get_ydata(), float)
        offs = np.array([shift[(si, pi)] for pi in range(len(x))])
        kw = dict(color=ln.get_color(), ls="none", ms=ln.get_markersize(), mfc=ln.get_markerfacecolor(),
                  mec=ln.get_markeredgecolor(), mew=ln.get_markeredgewidth(), gid=ln.get_gid(),
                  label=ln.get_label(), zorder=ln.get_zorder())
        mk = ln.get_marker()
        ln.remove()
        for o in sorted(set(offs.tolist())):
            k = offs == o
            ax.plot(x[k], y[k], marker=MarkerStyle(mk, transform=Affine2D().translate(o, 0)) if o else mk, **kw)
    fig.set_layout_engine("none")
    return n_shifted


def count_markers(ax):
    return int(sum(len(ln.get_xdata()) for ln in ax.get_lines() if (ln.get_gid() or "").startswith("series")))


def fig06_ten_fields(lang):
    fig, note, extra = _fig06_base(lang)
    a, b, c, d = fig.axes[:4]
    below = []                                          # drawn values under the lower limit of (a)
    for ln in a.get_lines():
        if (ln.get_gid() or "") in ("field",) or (ln.get_gid() or "").startswith("series"):
            for x, y in zip(np.asarray(ln.get_xdata(), float), np.asarray(ln.get_ydata(), float)):
                if y < FIG06_A_YMIN:
                    below.append({"series": ln.get_label(), "x": float(x), "y": float(y)})
    a.set_ylim(FIG06_A_YMIN, a.get_ylim()[1])
    fig.set_size_inches(FF.W160, FIG06_HEIGHT_IN)
    grey = [h for h in a.get_legend().legend_handles if h.get_label() not in [s[0] for s in a.q1_series]]
    b.q1_series = [(l_, col, ls, RULE_MARKER_06B if k == 3 else m) for k, (l_, col, ls, m) in enumerate(b.q1_series)]
    for ln in b.get_lines():
        if ln.get_label() == b.q1_series[3][0]:
            ln.set_marker(RULE_MARKER_06B)
    b.set_ylim(*FIG06_B_YLIM)
    for ax, extra_h in ((a, grey), (b, [])):            # legends of (a) and (b) above their panels
        lg = ax.get_legend()
        if lg is not None:
            lg.remove()
        if ax is b:
            _markers_only(b)
        ax.legend(handles=FF.handles(ax) + extra_h, loc="lower left", bbox_to_anchor=(0.0, 1.07), ncol=1,
                  fontsize=FF.FS, handlelength=K23.HANDLELENGTH, frameon=False, borderaxespad=0.0)
    shifted = {}
    for key, ax in (("b", b), ("c", c), ("d", d)):
        _markers_only(ax)
        shifted[key] = _shift_overlaps(fig, ax)
    for ax in (c, d):
        K23.relegend_long(ax, "upper left")
    counts = {"b": count_markers(b), "c": count_markers(c), "d": count_markers(d)}
    expected = {"b": 20 * 4, "c": 10 * 3, "d": 10 * 3}
    assert counts == expected, (counts, expected)
    note = dict(note or {})
    note.update({"a_values_below_ymin": below, "a_ymin": FIG06_A_YMIN, "markers_counted": counts,
                 "markers_expected": expected, "markers_shifted": shifted, "shift_marker_sizes": SHIFT})
    return fig, note, extra


FC.FIGS["fig05_verification"] = fig05_verification
FC.FIGS["fig06_ten_fields"] = fig06_ten_fields
FC.CHANGES["fig05_verification"] = list(FC.CHANGES.get("fig05_verification", [])) + [
    f"(b), (c) y label '{Y_LABEL_05_EN}', logarithmic axis"]
FC.CHANGES["fig06_ten_fields"] = list(FC.CHANGES.get("fig06_ten_fields", [])) + [
    f"(a) y from {FIG06_A_YMIN:g}; legends of (a), (b) above the panels, height {FIG06_HEIGHT_IN:g} in, "
    f"(b) y {FIG06_B_YLIM[0]}-{FIG06_B_YLIM[1]}; (b)-(d) every field a marker, no line, "
    f"overlapping markers shifted sideways by {SHIFT:g} marker sizes, markers counted; (b) rule marker "
    f"'{RULE_MARKER_06B}'"]

_save_chain = K23.save


def save(fig, name, lang, note, extra, used):
    check = _save_chain(fig, name, lang, note, extra, used)
    mp = OUT / f"{name}_{lang}_sources.json"
    man = json.loads(mp.read_text(encoding="utf-8"))
    man["script_chain"] = [{"file": FC.X.rel(p), "sha256": sha(p)} for p in (__file__, K23.__file__)] + \
        man.get("script_chain", [])
    mp.write_text(json.dumps(FC.X.jsonable(man), indent=1, ensure_ascii=False), encoding="utf-8")
    return check


FC.save = save


def draw_en(name):
    """The English figure in its fixed axes box."""
    box = [list(b) for b in AXES_BOX[name]]
    fig, note, extra, used = FC.build(name, "en")
    FC.place(fig, box)
    return FC.save(fig, name, "en", note, extra, used)


def main():
    names = NAMES
    if "--only" in sys.argv:
        names = sys.argv[sys.argv.index("--only") + 1].split(",")
        assert all(n in NAMES for n in names), names
    t0 = time.time()
    res = {}
    for n in names:
        t1 = time.time()
        draw_en(n)
        res[n] = {"png_sha256": sha(OUT / f"{n}_en.png"), "seconds": round(time.time() - t1, 1)}
        print(n, res[n]["seconds"], "s", flush=True)
    plt.close("all")
    out = {"script": "scripts/figures.py", "figures": res, "wall_time_s": round(time.time() - t0, 1),
           "versions": {"python": sys.version.split()[0], "matplotlib": matplotlib.__version__,
                        "numpy": np.__version__}}
    (OUT / "figures.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"{len(res)} figures -> {OUT}, {out['wall_time_s']} s")


if __name__ == "__main__":
    main()
