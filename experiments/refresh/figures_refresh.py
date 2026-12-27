"""Figures of the recomputation stage (configs/refresh.json "figures") from the JSON/NPZ of results/refresh, through
tools/q1_style.py. Every figure in English (_en), 600 dpi PNG and vector PDF, width 85 or
160 mm, *_sources.json beside it (source files with SHA-256 and commit). Inside the figures there are no internal names;
symbols as results/refresh/fig/symbols.md (written by this script). Every data series has its own colour, line
style and marker (three categorical colours of q1_style and dark grey), at most four series per panel; maps of one
quantity share one colour scale.

Inputs that are not results: conductivity_fields draws the input fields of configs/refresh.json (common.Case, t5
k_fields); system_scheme is a drawing (no numbers).

Written as well:
  fig/symbols.md, fig/captions_refresh.md, fig/figures_checklist.md, fig/figures_checks.json, fig/bw/*.png
  (grey-scale copies). Automatic part of the 16 questions: axis labels, markers, colours, line styles and markers
  distinct per panel (grey-scale test), y axis from 0 or logarithmic, no second y axis, font sizes >= 7 pt and one
  family, top/right spines, colour maps, 600 dpi, width; internal names searched in every text of the figure.
Checks (--check): (1) every figure drawn a second time gives an identical PNG; (2) one value of a source JSON
changed in a copy -> the SHA-256 recorded in *_sources.json no longer matches (verify_source).
Usage (from the project root, PYTHONPATH=.): python experiments/refresh/figures_refresh.py [--only a,b] [--check]
"""
import hashlib
import json
import re
import shutil
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as mt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle, FancyArrowPatch  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import common as C  # noqa: E402

sys.path.insert(0, str(C.ROOT / "tools"))
import q1_style as U  # noqa: E402

U.apply_style()
FIG = C.FIG
FIG.mkdir(parents=True, exist_ok=True)
(FIG / "bw").mkdir(exist_ok=True)
MM = 1 / 25.4
WF1, WF2 = U.W1, U.W2  # 85 and 160 mm, from q1_style (the recomputation stage, section 6)
GREY = U.TEXT2_COLOUR                       # fourth series colour (neutral dark grey)
STY = [dict(color=U.CATEGORICAL[0], ls="-", marker="o"), dict(color=U.CATEGORICAL[1], ls="--", marker="s"),
       dict(color=U.CATEGORICAL[2], ls=":", marker="^"), dict(color=GREY, ls="-.", marker="D")]
GUIDE = dict(color=U.GREY_COLOUR, lw=0.8, ls=(0, (1, 2)))
CFG_FIGS = C.CFG["figures"]["list"]
USED = []                            # source files of the figure being drawn
PTS_XY = C.POINTS_XY


# ------------------------------------------------------------------ data access
def J(name):
    p = C.OUT / f"{name}.json"
    d = json.loads(p.read_text(encoding="utf-8"))
    if p not in USED:
        USED.append(p)
    return d["results"]


def Z(name):
    p = C.OUT / f"{name}.npz"
    if p not in USED:
        USED.append(p)
    return np.load(p, allow_pickle=False)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def commit_of(p):
    if p.suffix == ".json":
        try:
            return (json.loads(p.read_text(encoding="utf-8")).get("git") or {}).get("commit")
        except Exception:
            return None
    js = p.with_suffix(".json")
    return commit_of(js) if js.exists() else None


# ------------------------------------------------------------------ style helpers
def num(v, lang):
    s = f"{v:g}"
    return s


def fmt_axis(axis, lang, log=False):
    def f(v, _):
        if v == 0:
            return "0"
        a = abs(v)
        if a < 1e-3 or a >= 1e5:
            e = int(np.floor(np.log10(a) + 1e-12))
            m = v / 10 ** e
            if abs(abs(m) - 1) < 1e-9:
                return f"$10^{{{e}}}$" if v > 0 else f"$-10^{{{e}}}$"
            return f"${num(round(m, 3), lang)}\\cdot10^{{{e}}}$"
        return num(round(v, 10), lang)
    axis.set_major_formatter(mt.FuncFormatter(f))
    if log:
        axis.set_minor_formatter(mt.NullFormatter())


def fmt(ax, lang):
    fmt_axis(ax.xaxis, lang, ax.get_xscale() == "log")
    fmt_axis(ax.yaxis, lang, ax.get_yscale() == "log")


def marks(x, n=8, log=True):
    """Indices of about n points evenly spread (in log x if log) for markers on dense lines."""
    x = np.asarray(x, float)
    ok = np.isfinite(x) & ((x > 0) if log else True)
    if ok.sum() <= n:
        return list(np.flatnonzero(ok))
    xs = np.log10(x[ok]) if log else x[ok]
    tg = np.linspace(xs.min(), xs.max(), n)
    idx = np.flatnonzero(ok)[np.unique([int(np.argmin(np.abs(xs - g))) for g in tg])]
    return list(idx)


def reg(ax, label, st, mfc=None, ms=None):
    if not hasattr(ax, "q1_series"):
        ax.q1_series = []
        ax.q1_extra = {}
    ax.q1_series.append((label, st["color"], st["ls"], st["marker"]))
    ax.q1_extra[label] = (mfc, ms)


def series(ax, x, y, i, label, n=8, log=True, every=None, ms=3.5, lw=1.2, mfc=None):
    st = STY[i]
    ax.plot(x, y, color=st["color"], ls=st["ls"], marker=st["marker"], lw=lw, ms=ms,
            markevery=every if every is not None else marks(x, n, log), label=label, gid="series",
            **({"mfc": mfc, "mew": 1.0} if mfc else {}))
    reg(ax, label, st, mfc=mfc, ms=ms if ms != 3.5 else None)


def ref_and_code(ax, x, yref, ycode, i, label, n=9):
    """Reference as line, code as markers of the same series."""
    st = STY[i]
    ax.plot(x, yref, color=st["color"], ls=st["ls"], lw=1.2, label="_ref", gid="series_line")
    k = marks(x, n, True)
    ax.plot(np.asarray(x)[k], np.asarray(ycode)[k], color=st["color"], ls="none", marker=st["marker"], ms=3.8,
            mfc="white", mew=1.0, label="_code", gid="series_mark")
    reg(ax, label, st, mfc="white")


def guide(ax, x, y, text=None, xy=None, lang="en", ha="left", va="center", offset=(2, 0)):
    ax.plot(x, y, label="_guide", gid="guide", **GUIDE)
    if text:
        ax.annotate(text, xy=xy if xy else (x[-1], y[-1]), xytext=offset, textcoords="offset points", fontsize=7.5,
                    color=U.TEXT2_COLOUR, ha=ha, va=va)


def panel_letter(ax, s):
    """Panel letter (q1_style.panel_letter); on maps a little higher so that it clears the top tick label."""
    U.panel_letter(ax, s, y=1.07 if getattr(ax, "q1_map", False) else 1.02)


def legend(ax, loc="best", ncol=1, **kw):
    ex = getattr(ax, "q1_extra", {})
    hs = [Line2D([], [], color=c, ls=ls, marker=m, ms=(ex.get(l, (None, None))[1] or 3.8), lw=1.2, label=l,
                 **({"mfc": ex[l][0], "mew": 1.0} if ex.get(l, (None, None))[0] else {}))
          for (l, c, ls, m) in getattr(ax, "q1_series", [])]
    if hs:
        ax.legend(handles=hs, loc=loc, ncol=ncol, fontsize=7.5, handlelength=2.6, **kw)


def point_label(p, lang):
    x, y = PTS_XY[p]
    xy = f"({num(x, lang)}, {num(y, lang)})"
    names = {"window": "window", "well_762": "above well",
             "well_1262": "above well", "west": "west", "mid": "centre"}
    return f"{names[p]} {xy}"


MODEL = {"with": "$S'_s > 0$",          # aquitard storage taken into account (symbols.md)
         "without": "$S'_s = 0$"}        # aquitard storage neglected
SRCN = {"aquitards": "aquitards", "aquifers": "aquifers",
        "boundaries": "fixed-head boundaries",
        "evaporation_reduction": "evaporation reduction"}


# ------------------------------------------------------------------ saving and checks
CSVD = C.ROOT / "results_csv"


def figure_rows(fig, name):
    """The numbers drawn in the figure, read back from its artists (lines in data coordinates, error bars, images):
    long format, one row per point. Schematic panels (no data) give no rows."""
    from matplotlib.container import ErrorbarContainer
    rows = []
    axs = [a for a in fig.axes if a.get_label() != "<colorbar>" and a.axison and not getattr(a, "q1_schematic", False)]
    for p, ax in enumerate(axs):
        panel = "abcdefghij"[p]
        reg_ = getattr(ax, "q1_series", [])

        def label_of(ln):
            lab = ln.get_label()
            if lab and not lab.startswith("_"):
                return lab.replace("\n", " ")
            col = matplotlib.colors.to_hex(ln.get_color())
            for (l_, c_, ls_, m_) in reg_:
                if matplotlib.colors.to_hex(c_) == col:
                    return l_.replace("\n", " ")
            return ln.get_gid() or lab
        for ln in ax.get_lines():
            if ln.get_transform() != ax.transData or not ln.get_visible():
                continue
            x, y = np.asarray(ln.get_xdata(), float), np.asarray(ln.get_ydata(), float)
            kind = ln.get_gid() or "line"
            for xi, yi in zip(x, y):
                rows.append({"figure": name, "panel": panel, "kind": kind, "series": label_of(ln), "x": xi, "y": yi})
        for c in ax.containers:
            if isinstance(c, ErrorbarContainer) and c.lines[2]:
                lab = c.get_label() if c.get_label() and not c.get_label().startswith("_") else label_of(c.lines[0])
                for seg in c.lines[2][0].get_segments():
                    rows.append({"figure": name, "panel": panel, "kind": "errorbar", "series": lab,
                                 "x": seg[0][0], "y_low": seg[0][1], "y_high": seg[1][1]})
        for im in ax.get_images():
            a = np.ma.filled(np.ma.asarray(im.get_array(), float), np.nan)
            if getattr(im, "origin", "lower") == "upper":
                a = a[::-1]
            x0, x1, y0, y1 = im.get_extent()
            ny, nx = a.shape[:2]
            xc = x0 + (np.arange(nx) + 0.5) * (x1 - x0) / nx
            yc = y0 + (np.arange(ny) + 0.5) * (y1 - y0) / ny
            lab = ax.get_title() or "map"
            for j in range(ny):
                for i in range(nx):
                    rows.append({"figure": name, "panel": panel, "kind": "image", "series": lab,
                                 "x": float(xc[i]), "y": float(yc[j]), "value": float(a[j, i])})
    return rows


def write_figure_csv(fig, name):
    import csv
    rows = figure_rows(fig, name)
    path = CSVD / f"refresh_{name}.csv"
    keys = ["figure", "panel", "kind", "series", "x", "y", "y_low", "y_high", "value"]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{r[k]:.10g}" if isinstance(r.get(k), float) else r.get(k, "")) for k in keys})
    return path, len(rows)


def save(fig, name, lang, extra_sources=(), note=None):
    stem = FIG / f"{name}_{lang}"
    check = auto_check(fig)
    if lang == "en":
        cp, nrow = write_figure_csv(fig, name)
        check["data_csv"] = {"file": C.rel(cp), "rows": nrow}
    U.save_figure(fig, str(stem) + ".png")
    from PIL import Image
    im = Image.open(str(stem) + ".png")
    dpi = im.info.get("dpi", (None,))[0]
    w_mm = im.size[0] / (dpi or 600) * 25.4
    im.convert("L").save(FIG / "bw" / f"{name}_{lang}_bw.png")
    files = list(USED) + [Path(p) for p in extra_sources]
    man = {"figure": f"{name}_{lang}", "png": C.rel(str(stem) + ".png"), "pdf": C.rel(str(stem) + ".pdf"),
           "script": C.rel(__file__), "script_sha256": sha(__file__),
           "style": C.rel(C.ROOT / "tools" / "q1_style.py"), "style_sha256": sha(C.ROOT / "tools" / "q1_style.py"),
           "sources": [{"file": C.rel(p), "sha256": sha(p), "commit": commit_of(Path(p))} for p in files],
           "data_csv": C.rel(CSVD / f"refresh_{name}.csv"),
           "note": note}
    (FIG / f"{name}_{lang}_sources.json").write_text(json.dumps(man, indent=1, ensure_ascii=False), encoding="utf-8")
    check.update({"dpi": dpi, "width_mm": round(w_mm, 1), "png_sha256": sha(str(stem) + ".png")})
    return check


INTERNAL = re.compile(r"\b(t\d{1,2}|v\d{1,2}|e[1-4]|c1|r\d{1,2}|rule1|rule05|rule_1pct|rule_fine|old|none|M_in|"
                      r"well_\d+|window_|_l\d|aq\d|json)\b", re.I)


def texts_of(fig):
    out = []
    for t in fig.findobj(matplotlib.text.Text):
        s = t.get_text()
        if s and t.get_visible():
            out.append((s, t.get_fontsize(), t.get_fontname()))
    return out


def auto_check(fig):
    """Automatic answers of the 16 questions that can be read from the figure object."""
    fig.canvas.draw()
    axs = [a for a in fig.axes if a.get_label() != "<colorbar>"]
    data_axes = [a for a in axs if a.axison]
    res = {}
    # 1 labels
    no_lab = [i for i, a in enumerate(data_axes) if not (a.get_xlabel() or getattr(a, "q1_nolabel_ok", False))
              or not (a.get_ylabel() or getattr(a, "q1_nolabel_ok", False))]
    res["q1_axis_labels"] = {"ok": not no_lab, "axes_without_label": no_lab}
    # 6 markers, 7 colours, 8 line style + marker unique (grey scale)
    per = []
    for a in data_axes:
        s = getattr(a, "q1_series", [])
        cols = {c for (_, c, _, _) in s if c != GREY}
        combos = [(ls, m) for (_, _, ls, m) in s]
        per.append({"n_series": len(s), "n_colours_categorical": len(cols),
                    "markers_all": all(m not in (None, "", "none") for (_, _, _, m) in s),
                    "colours_distinct": len({c for (_, c, _, _) in s}) == len(s),
                    "style_marker_distinct": len(set(combos)) == len(combos)})
    res["series"] = per
    res["q6_markers"] = all(p["markers_all"] for p in per)
    res["q7_colours_le3"] = all(p["n_colours_categorical"] <= 3 for p in per)
    res["q8_not_colour_alone"] = all(p["style_marker_distinct"] for p in per)
    res["max_series_per_panel"] = max([p["n_series"] for p in per] or [0])
    res["every_series_own_colour"] = all(p["colours_distinct"] for p in per)
    # 9 y from 0 or log (maps and profiles marked)
    bad9 = []
    for i, a in enumerate(data_axes):
        if getattr(a, "q1_map", False) or getattr(a, "q1_schematic", False):
            continue
        y0, y1 = a.get_ylim()
        if a.get_yscale() != "log" and min(y0, y1) > 1e-12 and not getattr(a, "q1_y_ok", False):
            bad9.append(i)
    res["q9_y_zero_or_log"] = {"ok": not bad9, "axes": bad9}
    # 10 twin axes: two axes with the same position
    pos = [tuple(np.round(a.get_position().bounds, 4)) for a in data_axes]
    res["q10_no_twin_y"] = len(pos) == len(set(pos))
    # 11 fonts
    T = texts_of(fig)
    res["q11_font_min_pt"] = min(f for (_, f, _) in T) if T else None
    res["q11_font_families"] = sorted({n for (_, _, n) in T})
    res["q11_ok"] = bool(T) and res["q11_font_min_pt"] >= 7 and len(res["q11_font_families"]) == 1
    # 12 spines
    sp = [a for a in data_axes if not getattr(a, "q1_map", False) and not getattr(a, "q1_schematic", False)
          and (a.spines["top"].get_visible() or a.spines["right"].get_visible())]
    res["q12_spines_off"] = not sp
    # 13 colour maps
    cm = set()
    for a in fig.axes:
        filled = [c for c in a.collections if hasattr(c, "get_cmap") and c.get_array() is not None
                  and getattr(c, "filled", True)]          # line contours of one fixed colour are not colour maps
        for im in a.get_images() + filled:
            cm.add(im.get_cmap().name)
    res["q13_colormaps"] = sorted(cm)
    res["q13_ok"] = all(c in ("q1_sequential", "q1_div") for c in cm) and not any(a.name == "3d" for a in fig.axes)
    # internal names
    bad = [s for (s, _, _) in T if INTERNAL.search(re.sub(r"\$[^$]*\$", "", s)) or
           ("_" in re.sub(r"\$[^$]*\$", "", s))]
    res["internal_names_found"] = bad
    return res


def verify_source(source_path, root=None):
    """Recompute the SHA-256 of every source of a *_sources.json (under root, default the project); mismatches."""
    root = Path(root) if root else C.ROOT
    m = json.loads(Path(source_path).read_text(encoding="utf-8"))
    out = []
    for s in m["sources"]:
        p = root / s["file"]
        if not p.exists() or sha(p) != s["sha256"]:
            out.append(s["file"])
    return out


# ------------------------------------------------------------------ figures
def fig_system_scheme(lang):
    fig, (a, b) = plt.subplots(1, 2, figsize=(WF2, 3.0), gridspec_kw=dict(width_ratios=[2.3, 1]))
    for ax in (a, b):
        ax.set_axis_off()
        ax.q1_schematic = True
    # (a) cross-section
    a.set_xlim(0, 10)
    a.set_ylim(-0.4, 10.6)
    layers = [(8.2, 10.0, "aq", "aquifer 1 (unconfined): $K_1$, $S_y$"),
              (6.6, 8.2, "at", "aquitard 1: $K'_1$, $S'_{s1}$, $b'_1$"),
              (4.4, 6.6, "aq", "aquifer 2: $T_2$, $S_2$"),
              (2.8, 4.4, "at", "aquitard 2: $K'_2$, $S'_{s2}$, $b'_2$"),
              (0.6, 2.8, "aq", "aquifer 3: $T_3$, $S_3$")]
    for (y0, y1, kind, lab) in layers:
        a.add_patch(Rectangle((0, y0), 10, y1 - y0, facecolor=U.BACKGROUND if kind == "aq" else "white",
                              edgecolor=U.AXIS_COLOUR, lw=0.6, hatch="...." if kind == "at" else None))
        a.text(0.15, (y0 + y1) / 2, lab, fontsize=7.5, va="center", ha="left",
               bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=1.0))
    a.add_patch(Rectangle((0, 0.0), 10, 0.6, facecolor=U.GREY_COLOUR, edgecolor=U.AXIS_COLOUR, lw=0.6))
    a.text(5, 0.3, "impermeable base", fontsize=7.5, ha="center", va="center", color="white")
    xs = np.linspace(0, 10, 200)
    wt = 9.6 - 0.5 * np.exp(-((xs - 5.4) / 1.3) ** 2)
    a.plot(xs, wt, color=U.CATEGORICAL[0], lw=1.2)
    a.text(8.7, 9.68, "$h_1$", fontsize=8, color=U.TEXT_COLOUR)
    a.text(8.7, 5.15, "$h_2$", fontsize=8)
    a.text(8.7, 1.35, "$h_3$", fontsize=8)
    # well
    a.plot([5.4, 5.4], [10.0, 5.0], color=U.TEXT_COLOUR, lw=1.6)
    a.add_patch(Rectangle((5.3, 4.8), 0.2, 1.3, facecolor="white", edgecolor=U.TEXT_COLOUR, lw=0.8))
    a.text(5.65, 5.3, "$Q$", fontsize=8)
    # recharge and evaporation
    for x in (1.6, 2.6, 3.6):
        a.add_patch(FancyArrowPatch((x, 10.55), (x, 10.02), arrowstyle="-|>", mutation_scale=7, color=U.CATEGORICAL[0], lw=0.9))
    a.text(4.0, 10.25, "$W$", fontsize=8, color=U.TEXT_COLOUR)
    a.add_patch(FancyArrowPatch((7.8, 10.02), (7.8, 10.55), arrowstyle="-|>", mutation_scale=7, color=U.CATEGORICAL[1], lw=0.9))
    a.text(8.0, 10.25, "$E(h_1)$", fontsize=8, color=U.TEXT_COLOUR)
    # zeta and face fluxes
    a.add_patch(FancyArrowPatch((7.0, 8.2), (7.0, 6.7), arrowstyle="-|>", mutation_scale=6, color=U.TEXT_COLOUR, lw=0.7))
    a.text(7.1, 7.45, r"$\zeta$", fontsize=8, va="center",
           bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=1.0))
    for y, lab in ((8.2, "$q_1^+$"), (6.6, "$q_1^-$"), (4.4, "$q_2^+$"), (2.8, "$q_2^-$")):
        a.add_patch(FancyArrowPatch((9.0, y + 0.25), (9.0, y - 0.25), arrowstyle="-|>", mutation_scale=6, color=U.TEXT_COLOUR, lw=0.8))
        a.text(9.14, y, lab, fontsize=8, va="center", bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=1.0))
    U.panel_letter(a, "(a)", x=0.0, ha="left")
    # (b) one aquitard column: uniform and graded (both faces) sublayers
    b.set_xlim(0, 4.6)
    b.set_ylim(-0.6, 10.6)
    M = 8
    z_u = np.linspace(0, 1, M + 1)
    m, rho = M // 2, 1.45
    d = rho ** np.arange(m)
    d = d / d.sum() / 2
    z_g = np.concatenate([[0], np.cumsum(np.r_[d, d[::-1]])])
    for x0, zz, lab in ((0.3, z_u, "uniform"), (2.8, z_g, "graded")):
        y = 10 - 9.6 * zz
        b.add_patch(Rectangle((x0, y[-1]), 1.4, y[0] - y[-1], facecolor="white", edgecolor=U.AXIS_COLOUR, lw=0.6, hatch="...."))
        for yy in y:
            b.plot([x0, x0 + 1.4], [yy, yy], color=U.AXIS_COLOUR, lw=0.6)
        yc = (y[:-1] + y[1:]) / 2
        b.plot(np.full(M, x0 + 0.7), yc, ls="none", marker="o", ms=3.0, color=U.TEXT_COLOUR)
        b.text(x0 + 0.7, -0.35, lab, fontsize=7.5, ha="center")
    yu = 10 - 9.6 * z_u
    b.annotate("", xy=(1.85, yu[3]), xytext=(1.85, yu[4]), arrowprops=dict(arrowstyle="<->", lw=0.6, color=U.TEXT_COLOUR))
    b.text(1.92, (yu[3] + yu[4]) / 2, r"$\delta_c$", fontsize=8, va="center")
    b.text(0.3, 10.25, r"$2K'/\delta_1$", fontsize=7.5)
    b.text(1.92, (yu[5] + yu[6]) / 2 - 0.05, r"$K'/\delta$", fontsize=7.5, va="center")
    U.panel_letter(b, "(b)", x=0.0, ha="left")
    return save(fig, "system_scheme", lang, extra_sources=[C.CFG_PATH], note="schematic, no computed numbers")


def fig_verification_analytic(lang):
    z = Z("v1_analytic")
    # (a), (b) in the upper row, (c) across the lower row (was 1 x 3: in the narrow panels the legends covered the
    # curves and the four labels of (c) were wider than the panel)
    fig = plt.figure(figsize=(WF2, 4.4))
    gs = fig.add_gridspec(2, 2)
    axs = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
    # (a) r = 30 m, three aquifers, reference (Talbot 28) line, code markers (rule setting)
    ax = axs[0]
    t = z["t1_rule_t"][1:]
    names = list(z["t1_rule_obs_names"])
    r30 = float(z["t1_rule_r"][1])
    m = t >= 0.01 * (1 - 1e-12)
    for k in range(3):
        s = z["t1_rule_s"][1:, names.index(f"a{k + 1}_r30")]
        ref = z["t1_rule_ref28_r30"][:, k]
        ref_and_code(ax, t[m], ref[m], s[m], k, f"aquifer {k + 1}")
    ax.set_xscale("log")
    ax.set_ylim(bottom=0)
    ax.set_xlabel("$t$, d")
    ax.set_ylabel("drawdown $s$, m")
    legend(ax, loc="center right")      # between the aquifer-2 curve and the two lower curves
    ax.text(0.03, 0.95, f"$r$ = {r30:.1f} m", transform=ax.transAxes,
            ha="left", va="top", fontsize=7.5)
    # (b) pumped aquifer, r nearest 10 m: |e| / U
    ax = axs[1]
    jp = 1
    nm = f"a{jp + 1}_r10"
    U2 = float(z["t1_rule_U"][jp])
    ta, tb = z["t1_rule_t"][1:], z["t1_rule_fine_t"][1:]
    ea = z["t1_rule_s"][1:, list(z["t1_rule_obs_names"]).index(nm)] - z["t1_rule_ref28_r10"][:, jp]
    eb = z["t1_rule_fine_s"][1:, list(z["t1_rule_fine_obs_names"]).index(nm)] - z["t1_rule_fine_ref28_r10"][:, jp]
    exy = 4.0 / 3.0 * (ea - eb)
    ect = ea - exy
    m = ta >= 0.01 * (1 - 1e-12)
    series(ax, ta[m], 100 * np.abs(ea[m]) / U2, 0, "total error")
    series(ax, tb[m], 100 * np.abs(eb[m]) / U2, 1, "plan grid refined twice")
    series(ax, ta[m], 100 * np.abs(ect[m]) / U2, 2, "columns and time step only")
    # dotted 1 % line; its label above the line at the right end, between the lower curves and the total error
    guide(ax, [ta[m][0], ta[m][-1]], [1.0, 1.0], "1 % (rule)", xy=(ta[m][-1], 1.0),
          ha="right", va="bottom", offset=(0, 1.5))
    ax.set_xscale("log")
    ax.set_yscale("log")
    # room above the curves for the legend (the three curves lie between 0.15 and 2.6 %)
    ax.set_ylim(0.05, 60)
    ax.set_xlabel("$t$, d")
    ax.set_ylabel("$|e|/U$, %")
    r10 = float(z["t1_rule_r"][0])
    ax.text(0.03, 0.05, f"aquifer 2, $r$ = {r10:.1f} m",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=7.5)
    legend(ax, loc="upper right")
    # (c) Theis and Hantush-Jacob, both step sets, r nearest 10 m
    ax = axs[2]
    i = 0
    for prob, lab in (("theis", "Theis"), ("hj", "Hantush–Jacob")):
        for st, slab in (("old", "previous steps"), ("rule", "rule steps")):
            t = z[f"{prob}_{st}_t"][1:]
            e = z[f"{prob}_{st}_s"][1:, 0] - z[f"{prob}_{st}_ref"][:, 0]
            Uu = float(z[f"{prob}_{st}_U"][0])
            mm = t >= 1e-3 * (1 - 1e-12)
            series(ax, t[mm], 100 * np.abs(e[mm]) / Uu, i, f"{lab}, {slab}")
            i += 1
    r0 = float(z["theis_rule_r"][0])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("$t$, d")
    ax.set_ylabel("$|e|/U$, %")
    # below the curves (all >= 0.9 % for t >= 0.01 d), one column per problem; the point as the legend title
    legend(ax, loc="lower right", ncol=2, title=f"$r$ = {num(round(r0, 1), lang)} m", title_fontsize=7.5)
    for ax, h in zip(axs, "abc"):
        fmt(ax, lang)
        panel_letter(ax, f"({h})")
    return save(fig, "verification_analytic", lang)


def noref_curve(rec):
    """Successive differences of a 4-level study: [d01, d12, d23] from the two triples."""
    w = rec["without_reference"]
    if len(w) == 1:
        return [w[0]["norm_4h_2h"], w[0]["norm_2h_h"]]
    return [w[0]["norm_4h_2h"], w[0]["norm_2h_h"], w[1]["norm_2h_h"]]


def fig_convergence_orders(lang):
    v2, v3, v4 = J("v2_column"), J("v3_convergence"), J("v4_manufactured")
    fig, axs = plt.subplots(1, 3, figsize=(WF2, 2.6))
    ax = axs[0]
    c = v2["cases"]["tau_1e-05"]
    Ms = np.array([d["M"] for d in c], float)
    series(ax, Ms, [abs(d["rel_error_top_signed"]) for d in c], 0, "upper face", every=None, log=True)
    series(ax, Ms, [abs(d["rel_error_bot_signed"]) for d in c], 1, "lower face", every=None, log=True)
    e0 = abs(c[1]["rel_error_top_signed"]) * 3.0      # above both curves; label at the upper end, clear of the markers
    guide(ax, [8, 64], [e0, e0 * (8 / 64) ** 2], "slope 2", xy=(8, e0))
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xlabel("sublayers $M$")
    ax.set_ylabel("relative flux error")
    ax.set_xticks([4, 8, 16, 32, 64])
    legend(ax, loc="lower left")
    ax = axs[1]
    h = np.array([1 / 2, 1 / 4, 1 / 8])
    for i, (k, lab) in enumerate((("dx", r"plan step $\Delta x$"),
                                  ("delta", r"sublayer $\delta$"),
                                  ("tau", r"time step $\tau$"))):
        d = noref_curve(v3[k])
        series(ax, h[:len(d)], d, i, lab, every=None)
    dd = noref_curve(v3["dx"])                         # slope 2 below the lowest curve, slope 1 above the highest
    guide(ax, [0.5, 0.125], [dd[0] * 0.45, dd[0] * 0.45 / 16], "slope 2")
    dt = noref_curve(v3["tau"])
    guide(ax, [0.5, 0.125], [dt[0] * 2.5, dt[0] * 2.5 / 4], "slope 1")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_ylim(top=dt[0] * 2.5 * 10)                  # room for the legend above the data
    ax.set_xlabel("relative step $h/h_0$")
    ax.set_ylabel("rms difference of successive levels, m")
    legend(ax, loc="upper left")
    ax = axs[2]
    i = 0
    lowest = []
    # short legend labels (the panel is 45 mm wide); the caption says which series are differences and which errors
    for f, lab in (("smooth", "smooth $K'$"), ("jump", "$K'$ with jump")):
        if f in v3["together"]:
            d = noref_curve(v3["together"][f])
            series(ax, h[:len(d)], d, i, lab, every=None)
            lowest.append(min(d))
        i += 1
    hh = np.array([1, 1 / 2, 1 / 4, 1 / 8])
    series(ax, hh, v4["v4"]["head_rms_m"], 2, "exact, closed", every=None)
    series(ax, hh, v4["v4b"]["head_rms_m"], 3, "exact, fixed head", every=None)
    y0 = v4["v4"]["head_rms_m"][0] * 8.0               # well above the curves: its label at h/h0 = 1/8 clears the lines
    guide(ax, [1, 0.125], [y0, y0 / 64], "slope 2")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    if lowest:
        ax.set_ylim(bottom=min(lowest) / 150)          # the legend (almost the panel width) sits below all data
    ax.set_xlabel("relative step $h/h_0$")
    ax.set_ylabel("rms error or difference, m")
    legend(ax, loc="lower right")
    for ax, hl in zip(axs, "abc"):
        fmt(ax, lang)
        panel_letter(ax, f"({hl})")
    return save(fig, "convergence_orders", lang)


def drawdown_sources(name, lang, res, k_with, k_without, k_coarse, coarse_label, note=None):
    rw, rn, rc = res["runs"][k_with], res["runs"][k_without], res["runs"][k_coarse]
    t = np.asarray(rw["t"])
    fig, axs = plt.subplots(2, 2, figsize=(WF2, 5.9))
    for ax, pts in ((axs[0, 0], ("window", "well_762")), (axs[0, 1], ("well_1262", "west"))):
        i = 0
        for p in pts:
            for mdl, r in (("with", rw), ("without", rn)):
                s = 100 * np.asarray(r["s"][f"{p}_l1"])
                ok = (t > 0) & (s > 0.01)
                series(ax, t[ok], s[ok], i, f"{point_label(p, lang)}, {MODEL[mdl]}")
                i += 1
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(bottom=0.01)
        ax.set_xlabel("$t$, d")
        ax.set_ylabel("water-table drawdown $s_1$, cm")
        legend(ax, loc="lower left", bbox_to_anchor=(0.0, 1.01), borderaxespad=0.0)
    ax = axs[1, 0]
    tb = np.asarray(rw["budget"]["t"])
    for i, k in enumerate(("aquitards", "aquifers", "boundaries", "evaporation_reduction")):
        series(ax, tb, 100 * np.asarray(rw["sources"]["rate_share"][k]), i, SRCN[k])
    ax.set_xscale("log")
    ax.set_xlabel("$t$, d")
    ax.set_ylabel("share of pumping rate, %")
    ax.set_ylim(min(0, ax.get_ylim()[0]), 100)
    # inside the panel every corner is crossed by a curve: legend above the panel, as in (a) and (b)
    legend(ax, loc="lower left", bbox_to_anchor=(0.0, 1.01), borderaxespad=0.0, ncol=2)
    ax = axs[1, 1]
    series(ax, tb, 100 * np.asarray(rw["sources"]["rate_share"]["aquitards"]), 0,
           "rule columns and steps")
    tc = np.asarray(rc["budget"]["t"])
    series(ax, tc, 100 * np.asarray(rc["sources"]["rate_share"]["aquitards"]), 1, coarse_label)
    ax.set_xscale("log")
    ax.set_ylim(bottom=0)
    ax.set_xlabel("$t$, d")
    ax.set_ylabel("aquitard share of pumping rate, %")
    legend(ax, loc="lower left", bbox_to_anchor=(0.0, 1.01), borderaxespad=0.0)
    for ax, hl in zip(axs.ravel(), "abcd"):
        fmt(ax, lang)
        panel_letter(ax, f"({hl})")
    return save(fig, name, lang, note=note)


COARSE = "16 sublayers, previous steps"


def fig_thick_drawdown_sources(lang):
    return drawdown_sources("thick_drawdown_sources", lang, J("e1_thick"), "rule05", "rule05_none", "old", COARSE)


def fig_wide_drawdown_sources(lang):
    return drawdown_sources("wide_drawdown_sources", lang, J("e2_domains"), "B10_rule05", "B10_rule05_none", "B10_old",
                            COARSE, note="domain B, all sides extended by 10 km")


def fig_threshold_delay(lang):
    e2 = J("e2_domains")
    tabs = e2["tables"]
    thr = ["1mm", "2mm", "5mm", "10mm", "20mm", "30mm", "50mm"]
    xv = np.array([1, 2, 5, 10, 20, 30, 50], float)
    doms = (("A0", "main domain"), ("A3", "boundaries 3 km farther in x (corridor)"),
            ("B10", "all sides 10 km farther"))
    fig, axs = plt.subplots(2, 2, figsize=(WF2, 4.4))
    for col, p in enumerate(("window", "well_762")):
        for row, q in enumerate(("ratio", "delay_d")):
            ax = axs[row, col]
            for i, (d, lab) in enumerate(doms):
                v = [tabs[d]["times"][p][k][q] for k in thr]
                ok = [x is not None for x in v]
                series(ax, xv[ok], np.array([x for x in v if x is not None], float), i, lab, every=None)
            ax.set_xscale("log")
            ax.set_xticks(xv)
            ax.set_ylim(bottom=0)
            ax.set_xlabel("water-table drawdown threshold, mm")
            ax.set_ylabel("time ratio, $S'_s > 0$ / $S'_s = 0$"
                          if q == "ratio" else "delay, d")
            ax.set_title(point_label(p, lang), fontsize=8)
    # the same three series in every panel: one legend above the panels (inside, it covered data in (a), (b), (d))
    hs = [Line2D([], [], color=c, ls=ls, marker=m, ms=3.8, lw=1.2, label=l) for (l, c, ls, m) in axs[0, 0].q1_series]
    fig.legend(handles=hs, loc="outside upper center", ncol=3, fontsize=7.5, handlelength=2.6)
    for ax, hl in zip(axs.ravel(), "abcd"):
        fmt(ax, lang)
        panel_letter(ax, f"({hl})")
    return save(fig, "threshold_delay", lang)


def map_axes(ax):
    ax.q1_map = True
    ax.set_aspect("equal")


def wells_and_window(ax, Kv0=None, lang="en", legend_ok=False):
    for (k, j, i, Q) in C.WELLS:
        x, y = 12.5 + 25 * i, 12.5 + 25 * j
        ax.plot(x, y, ls="none", marker="^" if k == 1 else "o", ms=4.0, mfc="white", mec=U.TEXT_COLOUR, mew=0.9)
    if Kv0 is not None:
        xc, yc = 12.5 + 25 * np.arange(80), 12.5 + 25 * np.arange(40)
        thr = 0.5 * (Kv0.min() + Kv0.max())
        ax.contour(xc, yc, Kv0, levels=[thr], colors=[U.TEXT_COLOUR], linewidths=0.7, linestyles="--")


def fig_conductivity_fields(lang):
    case = C.Case("thick", 1)
    K, Kv = case.K, case.Kv
    fig, axs = plt.subplots(2, 3, figsize=(WF2, 3.3))
    ext = [0, 2000, 0, 1000]
    lk = [np.log10(k) for k in K]
    vmin, vmax = min(a.min() for a in lk), max(a.max() for a in lk)
    lkv = [np.log10(k) for k in Kv]
    wmin, wmax = min(a.min() for a in lkv), max(a.max() for a in lkv)
    panels = [(axs[0, 0], lk[0], "$K_1$", (vmin, vmax)), (axs[0, 1], lk[1], "$K_2$", (vmin, vmax)),
              (axs[0, 2], lk[2], "$K_3$", (vmin, vmax)), (axs[1, 0], lkv[0], "$K'_1$", (wmin, wmax)),
              (axs[1, 1], lkv[1], "$K'_2$", (wmin, wmax))]
    ims = []
    for ax, f, lab, (a, b) in panels:
        map_axes(ax)
        im = ax.imshow(f, origin="lower", extent=ext, cmap="q1_sequential", vmin=a, vmax=b, interpolation="nearest")
        ims.append(im)
        wells_and_window(ax, Kv[0], lang)
        ax.set_xlabel("$x$, m")
        ax.set_ylabel("$y$, m")
        ax.set_title(lab, fontsize=8)
        fmt(ax, lang)
    cb = fig.colorbar(ims[0], ax=list(axs[0]), shrink=0.9)
    cb.set_label("$\\log_{10} K$ ($K$, m/d)")
    fmt_axis(cb.ax.yaxis, lang)
    cb2 = fig.colorbar(ims[3], ax=list(axs[1]), shrink=0.9)
    cb2.set_label("$\\log_{10} K'$ ($K'$, m/d)")
    fmt_axis(cb2.ax.yaxis, lang)
    ax = axs[1, 2]
    ax.set_axis_off()
    hs = [Line2D([], [], ls="none", marker="^", mfc="white", mec=U.TEXT_COLOUR, ms=5, label="well in aquifer 2"),
          Line2D([], [], ls="none", marker="o", mfc="white", mec=U.TEXT_COLOUR, ms=5, label="well in aquifer 3"),
          Line2D([], [], color=U.TEXT_COLOUR, ls="--", lw=0.8, label="window in aquitard 1")]
    ax.legend(handles=hs, loc="center", fontsize=7.5)
    for ax, hl in zip([p[0] for p in panels], "abcde"):
        panel_letter(ax, f"({hl})")
    return save(fig, "conductivity_fields", lang, extra_sources=[C.CFG_PATH, C.ROOT / "experiments" / "t5_heterogeneous.py"],
                note="input fields (configs/refresh.json, t5 k_fields), blocks of 25 m x 25 m")


def fig_thick_maps(lang):
    z = Z("e1_thick")
    fig, axs = plt.subplots(2, 3, figsize=(WF2, 3.9))
    ext = [0, 2000, 0, 1000]
    for k in range(3):
        sw = z[f"rule05|t365.0|l{k + 1}"]
        sn = z[f"rule05_none|t365.0|l{k + 1}"]
        for row, f, lab in ((0, sw, f"$s_{k + 1}$"), (1, sn - sw, f"$s^0_{k + 1} - s_{k + 1}$")):
            ax = axs[row, k]
            map_axes(ax)
            unit_cm = (k == 0) or row == 1 and np.max(np.abs(f)) < 1.0
            ff = 100 * f if unit_cm else f
            im = ax.imshow(ff, origin="lower", extent=ext, cmap="q1_sequential" if row == 0 or ff.min() >= 0 else "q1_div",
                           vmin=0 if ff.min() >= 0 else -np.max(np.abs(ff)), vmax=np.max(np.abs(ff)) if ff.min() < 0 else None,
                           interpolation="nearest")
            wells_and_window(ax, None, lang)
            cb = fig.colorbar(im, ax=ax, orientation="horizontal", shrink=0.85, pad=0.18)
            cb.set_label(f"{lab}, {'cm' if unit_cm else 'm'}")
            fmt_axis(cb.ax.xaxis, lang)
            ax.set_xlabel("$x$, m")
            ax.set_ylabel("$y$, m")
            fmt(ax, lang)
    for ax, hl in zip(axs.ravel(), "abcdef"):
        panel_letter(ax, f"({hl})")
    return save(fig, "thick_maps", lang, note="365 d, rule columns and steps (tol 0.5 %)")


def fig_aquitard_profile(lang):
    e1 = J("e1_thick")
    r = e1["runs"]["rule05"]
    pr = r["profiles"]["aq1_well_762"]
    zeta = np.asarray(pr["zeta_over_b"])
    fig, axs = plt.subplots(1, 2, figsize=(WF2, 2.7))
    ax = axs[0]
    for i, tt in enumerate(("1.0", "5.0", "30.0", "365.0")):
        series(ax, np.asarray(pr[tt]), zeta, i, f"$t$ = {float(tt):g} d",
               log=False, n=10)
    ax.set_ylim(1, 0)
    ax.q1_y_ok = True
    ax.set_xlim(left=0)
    ax.set_xlabel("head drawdown in aquitard 1, m")
    ax.set_ylabel(r"$\zeta/b'_1$")
    legend(ax, loc="upper right")
    ax = axs[1]
    t = np.asarray(r["t"])
    fl = r["flux"]["aq1_well_762"]
    m = t >= 1.0 * (1 - 1e-12)
    series(ax, t[m], 1000 * np.asarray(fl["q_top"])[m], 0, "upper face $q_1^+$")
    series(ax, t[m], 1000 * np.asarray(fl["q_bot"])[m], 1, "lower face $q_1^-$")
    ax.set_xscale("log")
    ax.set_ylim(bottom=0)
    ax.set_xlabel("$t$, d")
    ax.set_ylabel("downward flux, mm/d")
    legend(ax, loc="center right")
    for ax, hl in zip(axs, "ab"):
        fmt(ax, lang)
        panel_letter(ax, f"({hl})")
    return save(fig, "aquitard_profile", lang, note="aquitard 1 above the well at (762.5, 512.5) m")


def fig_dalem_fit(lang):
    z = Z("v10_dalem")
    J("v10_dalem")
    fig, axs = plt.subplots(2, 2, figsize=(WF2, 4.2))
    for ax, r in zip(axs.ravel(), (30, 60, 90, 120)):
        to, so = z[f"r{r}|t_obs_d"], z[f"r{r}|s_obs_m"]
        td = z[f"r{r}|t_d"]
        ax.plot(to, so, ls="none", marker="D", ms=3.5, color=GREY, mfc="white", mew=0.9, gid="series")
        reg(ax, "observed", dict(color=GREY, ls="none", marker="D"), mfc="white")
        series(ax, td, z[f"r{r}|no_storage_m"], 0, MODEL["without"])
        series(ax, td, z[f"r{r}|storage_m"], 1, MODEL["with"])
        ax.set_xscale("log")
        ax.set_xlim(0.008, 0.5)
        ax.set_ylim(bottom=0)
        ax.set_xlabel("$t$, d")
        ax.set_ylabel("drawdown $s$, m")
        ax.set_title(f"$r$ = {r} m", fontsize=8)
        legend(ax, loc="lower right")  # upper left crossed the early observations in (a)
        fmt(ax, lang)
    for ax, hl in zip(axs.ravel(), "abcd"):
        panel_letter(ax, f"({hl})")
    return save(fig, "dalem_fit", lang)


def fig_dalem_profile(lang):
    v = J("v10_dalem")
    fig, axs = plt.subplots(1, 3, figsize=(WF2, 2.6))
    ax = axs[0]
    rp = v["residuals_per_piezometer"]
    for i, (key, dx) in enumerate((("no_storage", -2.0), ("storage", 2.0))):
        rs = sorted(float(r) for r in rp[key])
        mu = [rp[key][str(r)]["mean_mm"] for r in rs]
        sd = [rp[key][str(r)]["sd_mm"] for r in rs]
        st = STY[i]
        ax.errorbar(np.array(rs) + dx, mu, yerr=sd, color=st["color"], ls="none", marker=st["marker"], ms=3.8,
                    capsize=2.0, lw=0.9, gid="series")
        reg(ax, MODEL["with" if key == "storage" else "without"], dict(color=st["color"], ls="none", marker=st["marker"]))
    ax.axhline(0, color=U.GREY_COLOUR, lw=0.6)
    ax.set_xlabel("piezometer distance $r$, m")
    ax.set_ylabel("residual, model $-$ observed, mm")
    ax.q1_y_ok = True
    ax.set_xticks([30, 60, 90, 120])
    legend(ax, loc="lower center")
    pf = v["profile_S_prime"]
    x = np.array([10 ** p["log10_S_prime"] for p in pf])
    ax = axs[1]
    # every computed profile point carries a marker (13 points, no marker subset)
    series(ax, x, [p["RMSE_mm"] for p in pf], 0, "profile ($T$, $S$, $c$ refitted)", every=1)
    b0 = v["fits"]["no_storage"]["best"]["RMSE_mm"]
    ax.plot([x[0], x[-1]], [b0, b0], label="_guide", gid="guide", **GUIDE)
    ax.annotate("model with $S'_s = 0$", xy=(x[-1], b0), xytext=(0, -3),
                textcoords="offset points", fontsize=7.5, color=U.TEXT2_COLOUR, ha="right", va="top")
    ax.set_xscale("log")
    ax.set_xlabel("$S'$ (fixed)")
    ax.set_ylabel("RMSE, mm")
    ax.q1_y_ok = True
    ax = axs[2]
    series(ax, x, [p["c"] for p in pf], 0, "profile ($T$, $S$, $c$ refitted)", every=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("$S'$ (fixed)")
    ax.set_ylabel("$c$, d")
    for ax, hl in zip(axs, "abc"):
        fmt(ax, lang)
        panel_letter(ax, f"({hl})")
    return save(fig, "dalem_profile", lang, note="(a) mean and standard deviation of the residuals per piezometer")


def fig_thin_well_effect(lang):
    z = Z("e3_thin")
    J("e3_thin")
    fig, axs = plt.subplots(2, 2, figsize=(WF2, 3.9))
    ext = [0, 2000, 0, 1000]
    for row, L, lab in ((0, 1, "$s_1$"), (1, 2, "$s_2$")):
        f = [z[f"{fld}_rule05|l{L}"] for fld in ("het", "hom")]
        cm = L == 1
        ff = [100 * a if cm else a for a in f]
        vmax = max(a.max() for a in ff)
        for col, (a, ttl) in enumerate(zip(ff, ("heterogeneous field",
                                               "homogeneous field"))):
            ax = axs[row, col]
            map_axes(ax)
            im = ax.imshow(a, origin="lower", extent=ext, cmap="q1_sequential", vmin=0, vmax=vmax, interpolation="nearest")
            wells_and_window(ax, None, lang)
            ax.set_title(ttl, fontsize=8)
            ax.set_xlabel("$x$, m")
            ax.set_ylabel("$y$, m")
            fmt(ax, lang)
        cb = fig.colorbar(im, ax=list(axs[row]), shrink=0.85)
        cb.set_label(f"{lab}, {'cm' if cm else 'm'}")
        fmt_axis(cb.ax.yaxis, lang)
    for ax, hl in zip(axs.ravel(), "abcd"):
        panel_letter(ax, f"({hl})")
    return save(fig, "thin_well_effect", lang, note="thin aquitards, 365 d, with aquitard storage, rule (tol 0.5 %)")


def fig_window_control(lang):
    z1, z4 = Z("e1_thick"), Z("e4_no_window")
    a, b = 100 * z1["rule05|t365.0|l1"], 100 * z4["rule05|l1"]
    vmax = max(a.max(), b.max())
    fig, axs = plt.subplots(1, 2, figsize=(WF2, 2.3))
    ext = [0, 2000, 0, 1000]
    for ax, f, ttl in zip(axs, (a, b), ("with window", "without window")):
        map_axes(ax)
        im = ax.imshow(f, origin="lower", extent=ext, cmap="q1_sequential", vmin=0, vmax=vmax, interpolation="nearest")
        wells_and_window(ax, None, lang)
        ax.set_title(ttl, fontsize=8)
        ax.set_xlabel("$x$, m")
        ax.set_ylabel("$y$, m")
        fmt(ax, lang)
    cb = fig.colorbar(im, ax=list(axs), shrink=0.9)
    cb.set_label("$s_1$, cm")
    fmt_axis(cb.ax.yaxis, lang)
    for ax, hl in zip(axs, "ab"):
        panel_letter(ax, f"({hl})")
    return save(fig, "window_control", lang, note="365 d, with aquitard storage, rule (tol 0.5 %)")


def fig_storage_ratio(lang):
    c1 = J("c1_ratio")
    fig, ax = plt.subplots(figsize=(WF1, 2.6))
    frac = {"2/3": 2 / 3, "1/6": 1 / 6, "1/30": 1 / 30, "1/120": 1 / 120, "1/300": 1 / 300}
    for i, sl in enumerate(("1:1", "2:3")):
        rows = [r for r in c1["item1"] if r["split_S1_S3"] == sl]
        x = [frac[r["S2_over_sumS"]] for r in rows]
        series(ax, x, [100 * r["max_rel"] for r in rows], i,
               f"$S'/\\Sigma S$ = 0.03, $S_1:S_3$ = {sl}", every=None,
               ms=6.5 if i == 0 else 3.5, mfc="white" if i == 0 else None)
    rows = c1["item2"]
    x = [r["S"][1] / sum(r["S"]) for r in rows]
    series(ax, x, [100 * r["max_rel"] for r in rows], 2, "$S'/S_2$ = 0.18", every=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$S_2/\Sigma S$")
    ax.set_ylabel("largest relative difference, %")
    legend(ax, loc="center left")
    fmt(ax, lang)
    ax.set_yticks([2, 5, 10, 20, 50])
    return save(fig, "storage_ratio", lang, note="aquifer 2, r/B1 = 0.1, drawdown >= 1 mm")


def fig_picard_residuals(lang):
    v8 = J("v8_solver")
    cases = v8["b_picard"]
    key = max(cases, key=lambda k: (cases[k]["iterations_max"], cases[k]["mode_switch_cells_step_max"]))
    hs = cases[key]["hardest_step"]
    rec = hs["records"]
    it = np.arange(1, len(rec) + 1)
    fig, axs = plt.subplots(1, 2, figsize=(WF2, 2.5))
    ax = axs[0]
    series(ax, it, [r["dh_inf_m"] for r in rec], 0, r"head change $\|\Delta h\|_\infty$, m", every=1)
    series(ax, it, [r["normalised_residual"] for r in rec], 1, "normalised residual", every=1)
    if hs.get("stop_balance") is not None:
        ax.plot([it[-1]], [max(abs(hs["stop_balance"]), 1e-300)], ls="none", marker="D", ms=4.0, color=GREY, gid="series")
        reg(ax, "relative balance residual (at stop)",
            dict(color=GREY, ls="none", marker="D"))
    ax.set_yscale("log")
    ax.set_xlabel("iteration")
    ax.set_ylabel("residual")
    ax.q1_y_ok = True
    ax.xaxis.set_major_locator(mt.MaxNLocator(integer=True))
    legend(ax, loc="upper right")
    ax = axs[1]
    series(ax, it, [r["regime_switch_cells"] for r in rec], 2,
           "cells switching evaporation mode", every=1)
    ax.get_lines()[-1].set_clip_on(False)  # markers at 0 lie on the x axis: draw them whole, above the axis line
    ax.get_lines()[-1].set_zorder(3)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("iteration")
    ax.set_ylabel("number of cells")
    ax.xaxis.set_major_locator(mt.MaxNLocator(integer=True))
    legend(ax, loc="upper right")
    for ax, hl in zip(axs, "ab"):
        fmt(ax, lang)
        panel_letter(ax, f"({hl})")
    return save(fig, "picard_residuals", lang, note=f"case {key}, step {hs['index']}, t = {hs['t_d']} d, tau = {hs['tau_d']} d; "
                                                    f"balance residual only at the stop (not per iteration in the t21 diagnostic)")


FIGS = {"system_scheme": fig_system_scheme, "verification_analytic": fig_verification_analytic,
        "convergence_orders": fig_convergence_orders, "thick_drawdown_sources": fig_thick_drawdown_sources,
        "threshold_delay": fig_threshold_delay, "wide_drawdown_sources": fig_wide_drawdown_sources,
        "conductivity_fields": fig_conductivity_fields, "thick_maps": fig_thick_maps,
        "aquitard_profile": fig_aquitard_profile, "dalem_fit": fig_dalem_fit, "dalem_profile": fig_dalem_profile,
        "thin_well_effect": fig_thin_well_effect, "window_control": fig_window_control,
        "storage_ratio": fig_storage_ratio, "picard_residuals": fig_picard_residuals}
assert list(FIGS) == list(CFG_FIGS), "figure list differs from configs/refresh.json"

# ------------------------------------------------------------------ symbols, captions, checklist
SYMBOLS = [  # (symbol, meaning, unit)
    ("$t$", "time since pumping started", "d"),
    ("$h_k$", "head in aquifer $k$ ($k$ = 1, 2, 3; 1 = unconfined)", "m"),
    ("$s$, $s_k$", "drawdown (head without wells minus head with wells; analytic problems: initial minus current head); $s_1$ = water-table drawdown", "m, cm"),
    ("$s^0_k$", "drawdown of the model with $S'_s = 0$", "m, cm"),
    ("$S'_s > 0$, $S'_s = 0$", "model with / without water released from aquitard storage", ""),
    ("$\\zeta$", "depth inside an aquitard below its upper face", "m"),
    ("$b'_j$", "thickness of aquitard $j$ ($j$ = 1, 2)", "m"),
    ("$K_k$", "horizontal hydraulic conductivity of aquifer $k$", "m/d"),
    ("$T_k$", "transmissivity of aquifer $k$", "m$^2$/d"),
    ("$K'_j$", "vertical hydraulic conductivity of aquitard $j$", "m/d"),
    ("$S'_s$, $S'_{sj}$", "specific storage of aquitard $j$", "1/m"),
    ("$S'$", "storage coefficient of an aquitard, $S'_s b'$", "–"),
    ("$S_y$, $S_k$", "specific yield of aquifer 1; storage coefficient of aquifer $k$", "–"),
    ("$\\Sigma S$", "$S_1 + S_2 + S_3$", "–"),
    ("$W$", "infiltration rate", "m/d"),
    ("$E(h_1)$", "evaporation rate from the water table", "m/d"),
    ("$Q$", "well rate", "m$^3$/d"),
    ("$q_j^+$, $q_j^-$", "downward flux at the upper / lower face of aquitard $j$", "m/d, mm/d"),
    ("$M$", "number of sublayers in an aquitard column", "–"),
    ("$\\delta$, $\\delta_c$", "sublayer thickness; thickness of the central sublayer", "m"),
    ("$\\Delta x$", "plan step", "m"),
    ("$\\tau$", "time step", "d"),
    ("$h/h_0$", "step of a refinement level relative to the coarsest level", "–"),
    ("$e$", "computed minus reference value, with its sign", "m"),
    ("$U$", "$Q/(4\\pi\\sqrt{T_i T_j})$", "m"),
    ("$r$", "distance from the well", "m"),
    ("$r/B_1$", "distance over the leakage factor of aquitard 1", "–"),
    ("$t_c$", "$b'^2 S'_s/K'$, consolidation time of an aquitard", "d"),
    ("$c$", "resistance of the aquitard, $b'/K'$", "d"),
    ("RMSE", "root mean square of model minus observed drawdown", "mm"),
    ("$x$, $y$", "plan coordinates", "m"),
]


def write_symbols():
    L = ["# Symbols", "",
         "One symbol has one meaning in all figures. The labels of the figures come from this table.", "",
         "| symbol | meaning | unit |", "| --- | --- | --- |"]
    for row in SYMBOLS:
        L.append("| " + " | ".join(row) + " |")
    (FIG / "symbols.md").write_text("\n".join(L) + "\n", encoding="utf-8")


def caption_texts():
    """Captions (what, which aquifer, time, parameters, line and marker meaning, error measure);
    no conclusions. Parameters are taken from configs/refresh.json."""
    R1, R05, OLD = C.S2D["rule1"], C.S2D["rule05"], C.S2D["old"]
    Lg = OLD["legacy_steps"]
    v1 = C.CFG["runs"]["v1_analytic"]["settings"]
    e2 = C.CFG["runs"]["e2_domains"]
    c1 = C.CFG["runs"]["c1_ratio"]["base"]
    rule = (f"aquitard columns by the rule with tol {R05['tol'] * 100:g} % and $t_{{min}}$ = {R05['t_min_d']:g} d "
            f"($M$ = {R05['M_thick'][0]} and {R05['M_thick'][1]}), {R05['n_steps_expected']} time steps, "
            f"$\\tau_{{max}}$ = {R05['tau_max_d']:g} d")
    coarse = (f"$M$ = {OLD['M']} with the previous steps (first {Lg['tau0']:g} d, factor {Lg['f']:g}, at most {Lg['tau_max']:g} d)")
    thick = ("thick-aquitard example (80 × 40 cells of 25 m; $K$ and $K'$ constant in 25 m × 25 m blocks; fixed heads in the "
             "two outer columns, closed north and south sides; four wells)")
    dd = "Drawdown = head of the run without wells minus head of the run with wells."
    model = "Model with water released from aquitard storage: $S'_s > 0$; without: $S'_s = 0$ (same steps)."
    lines = "Each series has its own colour, line style and marker; markers are placed on a subset of the computed times."
    wells = "Triangles: wells in aquifer 2, circle: well in aquifer 3."
    wcell = "In a well cell the drawdown is the value of the 25 m cell."
    cap = {}
    cap["system_scheme"] = ("Model of the system. (a) Three aquifers separated by two aquitards: water table $h_1$ in the unconfined aquifer 1, "
        "heads $h_2$, $h_3$, well rate $Q$, infiltration $W$, evaporation $E(h_1)$, depth $\\zeta$ inside an aquitard, downward "
        "fluxes $q_j^+$ and $q_j^-$ at the aquitard faces. (b) One aquitard column with $M$ = 8 sublayers: uniform and graded "
        "towards both faces; dots are the nodes, $\\delta_c$ the central sublayer, $2K'/\\delta_1$ the conductance of the half "
        "sublayer at a face and $K'/\\delta$ between nodes. Drawing, no computed values.")
    rr, r1p = v1["rule"], v1["rule_1pct"]
    cap["verification_analytic"] = (f"Finite-volume code against the Laplace-domain solution (Talbot inversion, 28 nodes). (a) Three aquifers, two aquitards, "
        f"well in aquifer 2, cell centre nearest to $r$ = 30 m: reference (line) and code (markers), "
        f"rule setting (tol {rr['tol'] * 100:g} %, $t_{{min}}$ = {rr['t_min_d']:g} d, $M$ = {rr['M'][0]} and {rr['M'][1]}, "
        f"{rr['n_steps_expected']} steps). (b) Aquifer 2, cell centre nearest to $r$ = 10 m: $|e|/U$, $e$ = code minus reference, "
        f"$U = Q/(4\\pi\\sqrt{{T_iT_j}})$; total error, error on the plan grid refined twice, and the column and time-step part "
        f"$e_{{ct}} = e - e_{{xy}}$ with $e_{{xy}} = 4/3\\,(e - e_{{fine}})$; dotted: the 1 % promised by the rule. "
        f"(c) Theis and Hantush–Jacob, $r$ nearest to 10 m, previous steps ($M$ = {v1['old']['M'][0]}, first step "
        f"{v1['old']['legacy_steps']['tau0']:g} d, factor {v1['old']['legacy_steps']['f']:g}) and rule steps; $t$ ≥ 0.001 d.")
    cap["convergence_orders"] = ("Convergence. (a) One aquitard column, $\\tau$ = 10$^{-5}$ d, $t$ = 0.5 d: relative error of the flux at the upper and "
        "lower face against the series solution, by the number of sublayers $M$. (b) Three-aquifer problem, plan step "
        "$\\Delta x$, sublayer $\\delta$ and time step $\\tau$ refined separately: root mean square difference of successive levels, "
        "all fields averaged to the coarsest grid (no reference solution). (c) All steps refined together: smooth $K'$ and $K'$ "
        "jumping 20 times in a square (\"with jump\"), differences of successive levels; \"exact\": the error against a chosen "
        "exact solution of the full problem with water table and evaporation at $t$ = 5 d, closed boundaries and fixed-head "
        "columns (free cells). Dotted: slopes 1 and 2.")
    for nm, where in (("thick_drawdown_sources", "main domain"),
                      ("wide_drawdown_sources", "all sides of the domain moved 10 km farther (cells grow by a factor of 1.2)")):
        cap[nm] = (f"{thick[0].upper() + thick[1:]}, {where}. (a), (b) Water-table drawdown $s_1$ at the points named in the legend "
            f"(coordinates in m), both models. (c) Shares of the pumping rate: water from aquitard storage, aquifer storage, "
            f"change of fixed-head boundary flow and evaporation reduction. (d) Share of the aquitards with the setting of "
            f"(a)–(c) and with {coarse}. Setting of (a)–(c): {rule}. {dd} {model} {lines}")
    cap["threshold_delay"] = (f"{thick[0].upper() + thick[1:]}: time for the water-table drawdown to reach a threshold with $S'_s > 0$ over that with "
        f"$S'_s = 0$, (a) at the window, (b) above the well at (762.5, 512.5) m; (c), (d) the difference in days. Domains: main; "
        f"fixed-head boundaries moved 3 km farther in $x$ only (the added 1–3 km part is a corridor 1 km wide, which itself "
        f"increases the drawdown); all sides moved 10 km farther. Aquitard columns and steps by the rule with tol 1 % "
        f"($M$ = {R1['M_thick'][0]} and {R1['M_thick'][1]}, {R1['n_steps_expected']} steps, $\\tau_{{max}}$ = {R1['tau_max_d']:g} d). "
        f"Other domains are in the table. A threshold not reached within 365 d has no point. {dd}")
    cap["conductivity_fields"] = (f"Input fields of the {thick}: (a)–(c) $K_1$, $K_2$, $K_3$ of the aquifers on one colour scale, (d), (e) $K'_1$, $K'_2$ "
        f"of the aquitards on one colour scale ($\\log_{{10}}$, m/d). Triangles: wells in aquifer 2, circle: well in aquifer 3; "
        f"dashed: edge of the window in aquitard 1 ($K'_1$ 20 times larger).")
    cap["thick_maps"] = (f"{thick[0].upper() + thick[1:]}, $t$ = 365 d, {rule}. (a)–(c) Drawdown $s_1$, $s_2$, $s_3$ of the model with $S'_s > 0$; "
        f"(d)–(f) difference $s^0_k - s_k$ of the two models. Units under each colour bar. {dd} {wells} {wcell}")
    cap["aquitard_profile"] = (f"{thick[0].upper() + thick[1:]}, aquitard 1 above the well at (762.5, 512.5) m, {rule}. (a) Head drawdown inside the "
        f"aquitard against $\\zeta/b'_1$ at $t$ = 1, 5, 30 and 365 d. (b) Downward flux at the upper face $q_1^+$ and the lower "
        f"face $q_1^-$, $t$ ≥ 1 d. {lines}")
    cap["dalem_fit"] = ("Pumping test at Dalem (Kruseman and de Ridder 1990, Table 4.2), $Q$ = 761 m$^3$/d, piezometers at $r$ = 30, 60, 90 "
        "and 120 m: observed drawdown (diamonds) and the two fitted models (Laplace solution, Talbot inversion with 24 nodes): "
        "$S'_s = 0$ and $S'_s > 0$. Parameters fitted to all four piezometers together.")
    cap["dalem_profile"] = ("Dalem pumping test. (a) Residual (model minus observed drawdown) per piezometer: mean and standard deviation (bars) "
        "over the {n} observations of that piezometer, both models (shifted by ±2 m in $r$ for legibility). (b) RMSE and "
        "(c) resistance $c$ when $S'$ is fixed and $T$, $S$, $c$ are refitted; dotted in (b): RMSE of the model with $S'_s = 0$; "
        "the y axis of (b) does not start at 0. Fits without the per-piezometer constants.")
    e3 = C.CFG["runs"]["e3_thin"]["rule05"]
    cap["thin_well_effect"] = (f"Thin-aquitard example with seasonal infiltration (aquifer fields and wells as in the thick example, $b'$ = 6 and 8 m), $t$ = 365 d, "
        f"model with $S'_s > 0$, aquitard columns by the rule with tol 0.5 % ($M$ = {e3['M_het'][0]} and {e3['M_het'][1]} in the "
        f"heterogeneous field, {e3['M_hom'][0]} and {e3['M_hom'][1]} in the homogeneous field), $\\tau_{{max}}$ = {e3['tau_max']:g} d. "
        f"Initial state: years without wells repeated until the annual cycle closes. (a), (b) Water-table drawdown $s_1$; "
        f"(c), (d) drawdown $s_2$ in aquifer 2; left heterogeneous, right homogeneous field; one colour scale per row. {dd} "
        f"{wells} {wcell}")
    cap["window_control"] = (f"{thick[0].upper() + thick[1:]}, $t$ = 365 d, model with $S'_s > 0$, {rule}: water-table drawdown $s_1$ (a) with the "
        f"window in aquitard 1, (b) without it ($K'_1$ = 10$^{{-4}}$ m/d everywhere); one colour scale. {dd} {wells}")
    cap["storage_ratio"] = (f"Largest relative difference $|s - s^0|/s$ in aquifer 2 over time ($s$ ≥ 1 mm, $t$ = $t_c$·10$^{{-3}}$…10$^3$, continuous "
        f"search), $T$ = {c1['T'][0]:g}, {c1['T'][1]:g}, {c1['T'][2]:g} m$^2$/d, $K'$ = {c1['Kv']:g} m/d, $b'$ = {c1['bq']:g} m, "
        f"$r/B_1$ = {c1['r_over_B1']:g}, $Q$ = {c1['Q']:g} m$^3$/d. Circles and squares: $\\Sigma S$ = 6·10$^{{-4}}$ and "
        f"$S'/\\Sigma S$ = 0.03 fixed, the rest of $\\Sigma S$ split between $S_1$ and $S_3$ as 1:1 (open circles) and 2:3 (squares; the two splits "
        f"coincide); triangles: "
        f"$S_2$ = 10$^{{-4}}$ and $S'/S_2$ = 0.18 fixed, $S_1$ and $S_3$ multiplied together by 0.1–1000.")
    cap["picard_residuals"] = ("Picard iterations in the hardest time step ({case}, step {step}, $t$ = {t} d, $\\tau$ = {tau} d): (a) largest head "
        "change between iterations $\\|\\Delta h\\|_\\infty$, normalised nonlinear residual, and the relative balance residual "
        "(available only at the stop: diamond); (b) number of cells that switch evaporation mode. Iterations stop when "
        "$\\|\\Delta h\\|_\\infty$ < {tol:g} m.")
    return cap


def write_captions():
    cap = caption_texts()
    fill = {}
    p = C.OUT / "v10_dalem.json"
    if p.exists():
        v = json.loads(p.read_text(encoding="utf-8"))["results"]
        ns = sorted({int(x.get("n", 0)) for x in v["residuals_per_piezometer"]["storage"].values()})
        fill["dalem_profile"] = {"n": "–".join(str(n) for n in ns) if ns else "?"}
    p = C.OUT / "v8_solver.json"
    if p.exists():
        v = json.loads(p.read_text(encoding="utf-8"))["results"]["b_picard"]
        key = max(v, key=lambda k: (v[k]["iterations_max"], v[k]["mode_switch_cells_step_max"]))
        hs = v[key]["hardest_step"]
        fill["picard_residuals"] = {"case": key, "step": hs["index"], "t": f"{hs['t_d']:.4g}", "tau": f"{hs['tau_d']:.4g}",
                                    "tol": C.GEN["picard"]["tol_m"]}
    L = ["# Figure captions", "",
         "Caption of every figure: what, which aquifer, time, parameters, meaning of lines and markers, "
         "definition of the error measure. No conclusions. Symbols in `symbols.md`.", ""]
    for n in FIGS:
        en = cap[n]
        if n in fill:
            en = en.format(**fill[n])
        L += [f"## {n}", "", en, ""]
    (FIG / "captions_refresh.md").write_text("\n".join(L), encoding="utf-8")
    return cap


QUESTIONS = ["axis names and units", "n", "error bars", "p-value", "multiple comparison", "markers",
             "≤ 3 categorical colours", "not colour alone", "y from 0 or log", "no second y axis", "font ≥ 7 pt, one family",
             "frame and grid", "no 3D/rainbow", "600 dpi + PDF", "width 85 / 160–175 mm", "caption"]
MAPS = {"conductivity_fields", "thick_maps", "thin_well_effect", "window_control"}


def answers(name, c_en):
    """16 answers (yes / no / n.a.) with evidence for one figure."""
    out = []
    cs = [c for c in (c_en,) if c and "missing" not in c]
    if len(cs) < 1:
        return None
    both = lambda f: all(f(c) for c in cs)
    scheme, maps = name == "system_scheme", name in MAPS
    has_series = any(c["max_series_per_panel"] > 0 for c in cs)
    add = lambda a, e: out.append((a, e))
    add("n.a." if scheme else ("yes" if both(lambda c: c["q1_axis_labels"]["ok"]) else "no"),
        "scheme, no axes" if scheme else "figures_checks.json q1_axis_labels.ok")
    stat = name == "dalem_profile"
    add("yes" if stat else "n.a.", "number of observations per piezometer in the caption" if stat else "not a statistical result (deterministic computation)")
    add("yes" if stat else "n.a.", "(a) bars: standard deviation, given in the caption" if stat else "no error bars")
    add("n.a.", "no statistical test in the figure (F-test result in the summary of the 16 questions)" if name in ("dalem_fit", "dalem_profile") else "no statistical test")
    add("n.a.", "no comparison test")
    if has_series:
        add("yes" if both(lambda c: c["q6_markers"]) else "no", "figures_checks.json q6_markers: a marker on every series")
        add("yes" if both(lambda c: c["q7_colours_le3"] and c["every_series_own_colour"]) else "no",
            "q7_colours_le3, every_series_own_colour; categorical palette of q1_style + dark grey")
        add("yes" if both(lambda c: c["q8_not_colour_alone"]) else "no", "q8_not_colour_alone (line style + marker), fig/bw copy")
    else:
        for _ in range(3):
            add("n.a.", "no series (map or scheme)")
    if scheme or maps:
        add("n.a.", "map/scheme: y coordinate")
    else:
        add("yes" if both(lambda c: c["q9_y_zero_or_log"]["ok"]) else "no", "q9_y_zero_or_log.ok")
    add("yes" if both(lambda c: c["q10_no_twin_y"]) else "no", "q10_no_twin_y")
    add("yes" if both(lambda c: c["q11_ok"]) else "no",
        "q11: smallest font " + ", ".join(f"{c['q11_font_min_pt']:g} pt" for c in cs) + "; " + "/".join(cs[0]["q11_font_families"]))
    if scheme or maps:
        add("n.a.", "map/scheme frame")
    else:
        add("yes" if both(lambda c: c["q12_spines_off"]) else "no", "q12_spines_off")
    add("yes" if both(lambda c: c["q13_ok"]) else "no", "q13: " + (", ".join(cs[0]["q13_colormaps"]) or "no colour map"))
    pdf_ok = all((FIG / f"{name}_{l}.pdf").exists() for l in ("en",))
    add("yes" if both(lambda c: c["dpi"] and round(c["dpi"]) >= 600) and pdf_ok else "no",
        "dpi " + ", ".join(f"{c['dpi']:.0f}" for c in cs) + ("; PDF present" if pdf_ok else "; PDF missing"))
    # q1_style.save_figure crops white margins (bbox "tight", pad 0.03 in), so a figure made 85 or 160 mm wide is saved up
    # to ~1.5 mm narrower: the same 1.5 mm crop tolerance below both widths (above 160 the journal allows up to 175 mm)
    w_ok = lambda c: abs(c["width_mm"] - 85) <= 1.5 or 160 - 1.5 <= c["width_mm"] <= 175
    add("yes" if both(w_ok) else "no", "width " + ", ".join(f"{c['width_mm']:g} mm" for c in cs)
        + " (drawn at 85 / 160 mm, white margin cut)")
    add("yes", "captions_refresh.md")
    return out


def write_checklist(allc):
    L = ["# Table of the 16 questions", "",
         "Rule: a question that does not apply (\"n.a.\") is not counted as \"yes\"; the figure passes when all other answers are \"yes\""
         ". Automatic answers from `figures_checks.json`"
         "; q2–q5 and q16 by hand. The search for internal names and the number of series are in the same file.", "",
         "| figure | " + " | ".join(str(i) for i in range(1, 17)) + " | yes | no | n.a. | passed | internal names | series per panel |",
         "| --- |" + " --- |" * 16 + " --- | --- | --- | --- | --- | --- |"]
    detail = []
    summary = {}
    for n in FIGS:
        a = answers(n, allc.get(f"{n}_en"))
        if a is None:
            L.append(f"| {n} | " + " | ".join(["–"] * 16) + " | – | – | – | not drawn | – | – |")
            summary[n] = None
            continue
        n_yes, n_no, q = (sum(1 for x, _ in a if x == v) for v in ("yes", "no", "n.a."))
        bad = sorted(set(allc[f"{n}_en"]["internal_names_found"]))
        ok = n_no == 0 and not bad
        ns = allc[f"{n}_en"]["max_series_per_panel"]
        L.append(f"| {n} | " + " | ".join(x for x, _ in a) + f" | {n_yes} | {n_no} | {q} | {'yes' if ok else 'NO'} | "
                 f"{', '.join(bad) or chr(8211)} | {ns} |")
        summary[n] = {"yes": n_yes, "no": n_no, "na": q, "passed": ok}
        detail += [f"### {n}", ""] + [f"{i + 1}. {QUESTIONS[i]}: **{x}** — {e}" for i, (x, e) in enumerate(a)] + [""]
    L += ["", "## Evidence", ""] + detail
    (FIG / "figures_checklist.md").write_text("\n".join(L), encoding="utf-8")
    return summary


def draw(name, lang):
    USED.clear()
    plt.close("all")
    return FIGS[name](lang)


def main():
    only = None
    for a in sys.argv[1:]:
        if a.startswith("--only"):
            only = sys.argv[sys.argv.index(a) + 1].split(",") if a == "--only" else a.split("=", 1)[1].split(",")
    names = [n for n in FIGS if only is None or n in only]
    path = FIG / "figures_checks.json"
    allc = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    for n in names:
        for lang in ("en",):
            try:
                allc[f"{n}_{lang}"] = draw(n, lang)
                print(f"{n}_{lang}: ok", flush=True)
            except (FileNotFoundError, KeyError) as e:
                allc[f"{n}_{lang}"] = {"missing": f"{type(e).__name__}: {e}"}
                print(f"{n}_{lang}: missing {type(e).__name__}: {e}", flush=True)
    if "--check" in sys.argv:
        allc["_check_second_drawing"] = second_drawing(names)
        allc["_check_tamper"] = tamper_check(names)
        allc["_check_not_redrawn"] = not_redrawn_check()
    write_symbols()
    write_captions()
    allc["_checklist_summary"] = write_checklist(allc)
    allc["_script_sha256"] = sha(__file__)
    allc["_drawn"] = time.strftime("%Y-%m-%d %H:%M:%S")
    path.write_text(json.dumps(C.jsonable(allc), indent=1, ensure_ascii=False), encoding="utf-8")


def second_drawing(names):
    out = {}
    for n in names:
        for lang in ("en",):
            p = FIG / f"{n}_{lang}.png"
            if not p.exists():
                continue
            h1 = sha(p)
            try:
                draw(n, lang)
            except (FileNotFoundError, KeyError):
                continue
            out[f"{n}_{lang}"] = {"identical_png": sha(p) == h1}
    out["all_identical"] = all(v["identical_png"] for v in out.values()) if out else None
    return out


NOT_REDRAWN = ["results/revision/fig/r11_contours_sources.json"] + \
    [f"results/bounds/fig/{n}_sources.json" for n in ("law_ratio", "bounds", "time_steps", "rules")]


def not_redrawn_check():
    """configs/refresh.json figures.not_redrawn: the r11 contour figure and the bounds-stage figures are not redrawn;
    the SHA-256 of their source JSON (stored in their own *_sources.json) is recomputed and compared."""
    out = []
    for mp in NOT_REDRAWN:
        p = C.ROOT / mp
        if not p.exists():
            out.append({"sources": mp, "missing": True, "all_equal": False})
            continue
        m = json.loads(p.read_text(encoding="utf-8"))
        src = m["source_json"] if isinstance(m["source_json"], list) else [m["source_json"]]
        stored = m["source_sha256"]
        rows = []
        for s in src:
            st = stored.get(Path(s).name) if isinstance(stored, dict) else stored
            now = sha(C.ROOT / s) if (C.ROOT / s).exists() else None
            rows.append({"file": s, "stored_sha256": st, "now_sha256": now, "equal": bool(now and now == st)})
        out.append({"sources": mp, "figure": m.get("figure"), "figure_exists": (C.ROOT / m.get("figure", "")).exists(),
                    "sources": rows, "all_equal": all(r["equal"] for r in rows)})
    return {"figures": out, "all_equal": all(o["all_equal"] for o in out)}


def tamper_check(names):
    """Copy the sources of one source file to a temporary tree, change one number in a copy of a result JSON (results/...,
    the data the figure is drawn from; not the config), verify_source must report it."""
    for n in names:
        mp = FIG / f"{n}_en_sources.json"
        if not mp.exists():
            continue
        m = json.loads(mp.read_text(encoding="utf-8"))
        js = [s["file"] for s in m["sources"] if s["file"].endswith(".json") and s["file"].startswith("results/")]
        if not js:
            continue
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            for s in m["sources"]:
                q = td / s["file"]
                q.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(C.ROOT / s["file"], q)
            before = verify_source(mp, td)
            q = td / js[0]
            txt = q.read_text(encoding="utf-8")
            # the first number with >= 3 decimals inside "results" (a computed value, not the config copy)
            i0 = txt.find('"results"')
            mt_ = re.compile(r"(\d+\.\d{3,})").search(txt, max(i0, 0))
            new = txt[:mt_.start()] + str(float(mt_.group(1)) * (1 + 1e-6)) + txt[mt_.end():]
            q.write_text(new, encoding="utf-8")
            after = verify_source(mp, td)
        return {"figure": f"{n}_en", "changed_file": js[0], "changed_value": mt_.group(1),
                "changed_in": "results" if i0 >= 0 else "file", "factor": 1 + 1e-6,
                "context": re.sub(r"\s+", " ", txt[max(mt_.start() - 60, 0):mt_.end()]),
                "mismatch_before": before, "mismatch_after": after,
                "detected": (not before) and js[0] in after}
    return {"detected": None, "note": "no source file with a JSON source"}


if __name__ == "__main__":
    main()
