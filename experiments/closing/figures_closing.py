"""Final figures of the article, the closing stage (configs/closing.json "C_figures"): fig01 ... fig10 and figD1, English
(_en), 600 dpi PNG and PDF, *_sources.json, numbers drawn in fig/<name>_data.csv.

experiments/final/figures_final.py is imported and called; its figures are taken before saving (its save() is
replaced in memory by a function that returns the figure) and corrected here: labels of the closing stage, section 5,
fig07, fig09 and figD1 drawn again from the same data (code copied from figures_final.py and corrected). Data are
not changed. Width exactly 160 mm (fig08, figD1 84 mm): no bbox_inches="tight"; the axes positions are taken from
the constrained layout (equal widths in a row and equal heights in a column); scripts/figures.py places the figures
of the article in fixed boxes (AXES_BOX). Mathtext shrink factor 0.8:
the smallest text, sub- and superscripts included, is 7.5 pt x 0.8 = 6 pt; measured from the PDF (Tf operators).
Written: fig/<name>_<lang>.png/.pdf/_sources.json, fig/<name>_data.csv, fig/captions_closing.md,
fig/figures_checklist_closing.md, fig/figures_checks_closing.json (automatic answers, words, layout checks, PDF
fonts and sizes, drawn twice: PNG SHA-256 equal).
Usage: python experiments/closing/figures_closing.py [--only fig01_system,fig07_example] [--out DIR]
"""
import csv
import hashlib
import json
import os
import re
import sys
import time
import zlib
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if not (ROOT / "configs" / "closing.json").exists():          # test copy outside the repository
    ROOT = Path(os.environ["CLOSING_ROOT"])
sys.path.insert(0, str(ROOT / "experiments" / "final"))
import figures_final as FF  # noqa: E402  (the extrapolation stage)
import matplotlib  # noqa: E402
import matplotlib._mathtext as MT  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as mt  # noqa: E402
from matplotlib.legend_handler import HandlerTuple  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from PIL import Image  # noqa: E402

X, FR = FF.X, FF.FR
CCFG_PATH = ROOT / "configs" / "closing.json"
CCFG = json.loads(CCFG_PATH.read_text(encoding="utf-8"))
CF = CCFG["C_figures"]
FIG = ROOT / CF["dir"]
if "--out" in sys.argv:
    FIG = Path(sys.argv[sys.argv.index("--out") + 1])
FIG.mkdir(parents=True, exist_ok=True)
MT.SHRINK_FACTOR = float(CF["mathtext_scale"])         # sub- and superscripts: 0.8 of the text size
W160, W84, MM = FF.W160, FF.W84, FF.MM
FS, FS_NOTE = FF.FS, FF.FS_NOTE
num = FF.num
DAY = FF.DAY
UIJ = r"$U_{ij}$"
PCT_U = f"% of {UIJ}"
QUESTIONS = list(FR.QUESTIONS)
QUESTIONS[10] = "font: text ≥ 7 pt, with indices ≥ 6 pt, one family"
QUESTIONS[14] = "width exactly 160 / 84 mm"
BANNED = ["graded"]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


# ------------------------------------------------------------------ figures of figures_final taken before saving
def _capture(fig, name, lang, note=None, extra=()):
    return fig, note, list(extra)


FF.save = _capture                                      # in memory only


def relabel(ax, new):
    """Rename the registered series of an axes (legend, data CSV and checks read the same names)."""
    old = [s[0] for s in ax.q1_series]
    assert len(old) == len(new) == len(set(old)), (old, new)
    mp = dict(zip(old, new))
    ax.q1_series = [(mp[lab], c, ls, m) for (lab, c, ls, m) in ax.q1_series]
    ax.q1_extra = {mp.get(k, k): v for k, v in ax.q1_extra.items()}
    for ln in ax.get_lines():
        if ln.get_label() in mp:
            ln.set_label(mp[ln.get_label()])


def relegend(ax, loc, ncol=1, extra=(), **kw):
    lg = ax.get_legend()
    if lg is not None:
        lg.remove()
    ax.legend(handles=FF.handles(ax) + list(extra), loc=loc, ncol=ncol, fontsize=FS, handlelength=2.6,
              frameon=False, **kw)


def legend_below(ax, ncol=1, dy_pt=30.0):
    """Legend under the axes, below the tick labels and the x label (dy_pt points under the lower spine)."""
    tf = ax.transAxes + matplotlib.transforms.ScaledTranslation(0, -dy_pt / 72, ax.figure.dpi_scale_trans)
    ax.legend(handles=FF.handles(ax), loc="upper center", bbox_to_anchor=(0.5, 0.0), bbox_transform=tf, ncol=ncol,
              fontsize=FS, handlelength=2.6, frameon=False, borderaxespad=0.0)


def fig01_system(lang):
    return FF.fig01_system(lang)


def fig02_bounds(lang):
    fig, note, extra = FF.fig02_bounds(lang)
    fig.axes[1].set_title("aquifers without a well", loc="left", fontsize=FS)
    return fig, note, extra


def fig03_time_steps(lang):
    return FF.fig03_time_steps(lang)


def fig04_rules(lang):
    fig, note, extra = FF.fig04_rules(lang)
    ax = fig.axes[1]
    relabel(ax, ["smallest sufficient number found",
                 "rule, $C$ = 0.0613",
                 f"rule, proved $C$ = {FF.C_PROVED:g}",
                 "refined column"])
    relegend(ax, "upper right")
    return fig, "(b) rule with C = 0.0613 and with the proved C = 0.352; no formula numbers on the figure", extra


def fig05_verification(lang):
    fig, note, extra = FF.fig05_verification(lang)
    a, b, c = fig.axes[:3]
    relabel(b, ["total error",
                "total error, cells of half the size",
                "sublayers and time steps alone"])
    relegend(b, "upper right")
    for ax in (b, c):
        ax.set_ylabel(f"error, {PCT_U}")
    return fig, note, extra


def fig06_ten_fields(lang):
    fig, note, extra = FF.fig06_ten_fields(lang)
    fig.set_size_inches(W160, 5.6)
    a, b, c, d = fig.axes[:4]
    a.set_xlabel("number of equal sublayers, $M$")
    a.set_ylabel(f"largest error of the sublayers, {PCT_U}")
    relabel(a, ["trial set, median",
                "blind set, median",
                "local numbers, 1 %",
                "refined column, 1 %"])
    grey = Line2D([], [], color="#bdbdbd", lw=0.8, label="single fields")
    relegend(a, "lower left", extra=[grey])
    b.set_xlabel("field")
    relabel(b, ["sufficient equal sublayers",
                "local numbers, mean",
                "refined column",
                "rule with the largest $t_c$"])
    relegend(b, "upper left")
    b.set_ylim(8, 2e4)                                  # room under the legend for 'trial' and 'blind'
    for ln in b.get_lines():                           # the line between the trial and the blind set
        if ln.get_gid() is None and list(np.asarray(ln.get_xdata(), float)) == [10.5, 10.5]:
            ln.set_ydata([0.0, 0.5])
    tf = matplotlib.transforms.blended_transform_factory(b.transData, b.transAxes)
    b.text(10.3, 0.51, "trial", transform=tf, ha="right", va="bottom", fontsize=FS_NOTE)
    b.text(10.7, 0.51, "blind", transform=tf, ha="left", va="bottom", fontsize=FS_NOTE)
    for ax in (c, d):
        ax.set_xlabel("field, blind set")
        ax.set_ylabel(f"error in aquifer 2, {PCT_U}")
        relabel(ax, ["sublayers", "time steps",
                     "total"])
        relegend(ax, "upper left")
    return fig, note, extra


# ------------------------------------------------------------------ fig07 (copied from figures_final, corrected)
LAB7 = {"E": "reference", "none": "no storage",
        "M1": "one sublayer", "M3": "3 sublayers",
        "M10": "10 sublayers", "rule_1_1": "rules, 1 % + 1 %",
        "s_star": "two runs, extrapolated"}
ST7 = {"E": ("#000000", "-", "D", 3.2), "none": ("#666666", "--", "v", 3.8), "M1": ("#009E73", ":", "^", 3.8),
       "M3": ("#0072B2", "-", "o", 3.5), "M10": ("#D55E00", "--", "s", 3.3), "rule_1_1": ("#000000", "-.", "P", 4.0),
       "s_star": ("#CC79A7", "none", "*", 5.5)}
ORDER7 = ["E", "none", "M1", "M3", "M10", "rule_1_1", "s_star"]


def s7(ax, x, y, key, lang):
    c, ls, m, ms = ST7[key]
    lab = LAB7[key]
    if ls == "none":
        ax.plot(x, y, ls="none", marker=m, color=c, ms=ms, label=lab, gid="series")
    else:
        ax.plot(x, y, color=c, ls=ls, marker=m, lw=1.2, ms=ms, markevery=FR.marks(x, 8, True), label=lab,
                gid="series")
    FR.reg(ax, lab, dict(color=c, ls=ls, marker=m), ms=ms)


def fig07_example(lang):
    Cv = FF.J(FF.EXAMPLE / "c2_example.json")["curves"]
    Es = FF.E_curve("p1_l3")
    Esh = FF.E_curve("share")
    fig, axs = plt.subplots(1, 3, figsize=(W160, 3.4), layout="constrained")
    hs = [Line2D([], [], color=ST7[k][0], ls=ST7[k][1], marker=ST7[k][2], ms=ST7[k][3], lw=1.2,
                 label=LAB7[k]) for k in ORDER7]
    fig.legend(handles=hs, loc="outside lower center", ncol=3, fontsize=FS, handlelength=2.6, frameon=False)
    ax = axs[0]
    s7(ax, Es["t"], 100 * Es["E"], "E", lang)
    for v in ("none", "M1", "M3"):
        t, s = np.asarray(Cv[v]["t"][1:]), 100 * np.asarray(Cv[v]["s_p1_l3"][1:])
        s7(ax, t, s, v, lang)
    ax.set_xscale("log")
    ax.set_ylim(bottom=0)
    ax.set_ylabel("aquifer-3 drawdown at point 1, cm")

    def panel_b(ax, exact_only):
        if exact_only:
            tE, yE = Es["t_exact"], Es["E_exact"]
        else:
            tE, yE = Es["t"], Es["E"]
        for v in ("M3", "M10", "rule_1_1"):
            t, s = np.asarray(Cv[v]["t"][1:]), np.asarray(Cv[v]["s_p1_l3"][1:])
            if exact_only:
                keep = np.isin(np.round(t, 9), np.round(tE, 9))
                t, s = t[keep], s[keep]
                Et = np.array([yE[int(np.argmin(np.abs(tE - x)))] for x in t])
            else:
                Et = FF.lnt_interp(t, tE, yE)
            s7(ax, t, 100 * (s - Et), v, lang)
        ts, ss = FF.s_star_at_marks("p1_l3")
        Em = np.array([Es["E_exact"][int(np.argmin(np.abs(Es["t_exact"] - x)))] for x in ts])
        s7(ax, ts, 100 * (ss - Em), "s_star", lang)
        ax.axhline(0, color=FF.HELP, lw=0.6)
        ax.set_xscale("log")
        ax.set_ylabel("difference from the reference, cm")
        return ts, 100 * (ss - Em)

    ax = axs[1]
    ts, ds = panel_b(ax, False)
    fig.canvas.draw()
    h_mm = ax.get_window_extent().height / fig.dpi * 25.4
    lo, hi = ax.get_ylim()
    visible_cm = (hi - lo) * 0.42 / h_mm                # one line width (1.2 pt = 0.42 mm) in data units
    interp_cm = 100 * Es["interp_error"]
    exact_only = interp_cm > visible_cm
    if exact_only:
        ax.clear()
        ax.q1_series, ax.q1_extra = [], {}
        ts, ds = panel_b(ax, True)
    ax = axs[2]
    s7(ax, Esh["t"], 100 * Esh["E"], "E", lang)
    for v in ("M1", "M3", "M10"):
        t, a_ = np.asarray(Cv[v]["t"][1:]), 100 * np.asarray(Cv[v]["aquitard_share"][1:])
        s7(ax, t, a_, v, lang)
    ax.set_xscale("log")
    ax.set_ylim(0, 100)
    ax.set_ylabel("aquitard water, % of the withdrawn water")
    for a_ in axs:
        a_.set_xlabel(DAY)
        a_.xaxis.set_major_locator(mt.FixedLocator([0.01, 0.1, 1.0, 10.0, 100.0, 1000.0]))
    FF.finish(axs, lang)
    note = {"reference": "2 s400 - s200 (C2, field 4, reference column); exact at the common times "
                         f"({Es['n_common']}: every 0.05 d up to 10 d and the output times), between them s200 "
                         "interpolated in ln t",
            "interpolation_error_cm": interp_cm, "smallest_visible_difference_cm": visible_cm,
            "panel_b_exact_times_only": bool(exact_only),
            "s_star_at_output_times_cm_minus_reference": dict(zip([f"{x:g}" for x in ts], [float(v) for v in ds])),
            "share_reference_interpolation_error_pct": 100 * Esh["interp_error"],
            "legend": "one legend under the three panels, 7 entries in 3 columns (3 rows): one row of 7 entries "
                      "does not fit into 160 mm at 8 pt (Uzbek labels are the longest)"}
    return fig, note, []


def fig08_no_storage(lang):
    return FF.fig08_no_storage(lang)


# ------------------------------------------------------------------ figD1 (copied from figures_final, corrected)
def figD1_beta(lang):
    a2 = FF.J(FF.CRIT / "a2_criterion.json")
    fig, ax = plt.subplots(figsize=(W84, 3.7), layout="constrained")
    p2 = sorted(a2["part2"], key=lambda q: q["rb"])
    cont = a2["part1"]["contours"]
    opened, levels = [], []
    for i, tk in enumerate(("0.01", "0.02", "0.05", "0.1")):
        rb = np.array([q["rb"] for q in p2 if q["beta_star"][tk]["beta"] is not None])
        be = np.array([q["beta_star"][tk]["beta"] for q in p2 if q["beta_star"][tk]["beta"] is not None])
        FF.series(ax, rb, be, i, "approximation, tol = " + num(100 * float(tk), lang)
                  + " %", n=7, ms=2.8, lw=1.1)
        cc = sorted((c for c in cont if abs(c["level"] - float(tk)) < 1e-12 and c["found"]), key=lambda c: c["rb"])
        if cc:
            st = FF.STY[i]
            ax.plot([c["rb"] for c in cc], [c["beta"] for c in cc], color=st["color"], ls="none",
                    marker=st["marker"], ms=4.0, mfc="white", mew=0.9, label="_contour", gid="contour")
            opened.append(Line2D([], [], color=st["color"], ls="none", marker=st["marker"], ms=4.0, mfc="white",
                                 mew=0.9))
            levels.append(num(100 * float(tk), lang))
    ax.axhline(0.01, **FF.GUIDE)
    ax.text(0.0032, 0.0105, r"$\beta_H$ = " + num(0.01, lang), fontsize=FS_NOTE, ha="left", va="bottom")
    FF.logaxes(ax, lang)
    ax.set_ylim(3e-4, 0.15)
    ax.set_xlabel(r"$r/B$")
    ax.set_ylabel(r"$\beta_H$")
    joined = (", ".join(levels[:-1]) + " and " + levels[-1]) if len(levels) > 1 else levels[0]
    hs = FF.handles(ax)
    fig.legend(handles=hs + [tuple(opened)],
               labels=[h.get_label() for h in hs] + [f"exact solution, {joined} %"],
               handler_map={tuple: HandlerTuple(ndivide=None, pad=0.6)}, loc="outside lower center", fontsize=FS,
               handlelength=2.6, frameon=False)
    s3 = a2["part3"]["summary"]
    note = {"factor_largest": a2["part3"]["factor_largest"], "factor_min": min(v["min"] for v in s3.values()),
            "systems": max(v["n"] for v in s3.values()), "exact_solution_levels_pct": levels,
            "moved_to_caption": "true largest error at beta* (text of (b))"}
    return fig, note, []


# ------------------------------------------------------------------ fig09 (copied from figures_final, corrected)
SRCN = {"aquitards": "storage of the aquitards",
        "aquifers": "storage of the aquifers",
        "boundaries": "boundaries with prescribed head",
        "evaporation_reduction": "less evaporation"}


def fig09_water_sources(lang):
    res = FF.J(FF.REFRESH / "e2_domains.json")
    rw, rn, rc = res["runs"]["B10_rule05"], res["runs"]["B10_rule05_none"], res["runs"]["B10_old"]
    ss = float(X.RF.RC.SS_THICK[0])
    t = np.asarray(rw["t"])
    with_lab = r"$S'_s = 4\cdot10^{-4}$ 1/m"
    no_lab = "no storage"
    fig, axs = plt.subplots(2, 2, figsize=(W160, 7.8), layout="constrained")
    for ax, pts in ((axs[0, 0], ("window", "well_1262")), (axs[0, 1], ("well_762", "west"))):
        i = 0
        for p in pts:
            for r, ml in ((rw, with_lab), (rn, no_lab)):
                s = 100 * np.asarray(r["s"][f"{p}_l1"])
                ok = (t > 0) & (s > 0.01)
                FF.series(ax, t[ok], s[ok], i, f"{FF.pt_label(p, lang)},\n{ml}")
                i += 1
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(bottom=0.01)
        ax.set_xlabel(DAY)
        ax.set_ylabel("decline of the water table, cm")
    ax = axs[1, 0]
    tb = np.asarray(rw["budget"]["t"])
    for i, k in enumerate(("aquitards", "aquifers", "boundaries", "evaporation_reduction")):
        FF.series(ax, tb, 100 * np.asarray(rw["sources"]["rate_share"][k]), i, SRCN[k])
    ax.set_xscale("log")
    ax.set_ylim(min(0, ax.get_ylim()[0]), 100)
    ax = axs[1, 1]
    tcs = np.asarray(rc["t"])
    first = float(tcs[1] - tcs[0])
    fac = float((tcs[2] - tcs[1]) / (tcs[1] - tcs[0]))
    FF.series(ax, tb, 100 * np.asarray(rw["sources"]["rate_share"]["aquitards"]), 0,
              f"rules, tol = 0.5 %:\n$M$ = {rw['spec']['M'][0]}; {rw['spec']['M'][1]}, {rw['n_steps']} steps")
    tc = np.asarray(rc["budget"]["t"])
    FF.series(ax, tc, 100 * np.asarray(rc["sources"]["rate_share"]["aquitards"]), 1,
              f"16 sublayers,\nfirst step {first:g} d, $f$ = {fac:.2f}")
    ax.set_ylim(bottom=0)
    ax.set_title(SRCN["aquitards"], fontsize=FS)
    for ax in axs[1]:
        ax.set_xscale("log")
        ax.set_xlabel(DAY)
        ax.set_ylabel("share of the discharge, %")
    for r in range(2):
        for c in range(2):
            legend_below(axs[r, c], ncol=1)
    FF.finish(axs.ravel(), lang)
    note = {"Ss_prime_1_per_m": ss, "coarse_first_step_d": first, "coarse_factor": fac,
            "domain": "B, all sides 10 km farther (wide domain)", "legends": "under the panels"}
    return fig, note, []


def fig10_threshold(lang):
    fig, note, extra = FF.fig10_threshold(lang)
    axs = fig.axes[:4]
    for k, ax in enumerate(axs):
        ax.set_xlabel("decline of the water table, mm")
        ax.set_ylabel("ratio of the times" if k < 2 else
                      "difference of the times, d")
    return fig, note, extra


FIGS = {"fig01_system": fig01_system, "fig02_bounds": fig02_bounds, "fig03_time_steps": fig03_time_steps,
        "fig04_rules": fig04_rules, "fig05_verification": fig05_verification, "fig06_ten_fields": fig06_ten_fields,
        "fig07_example": fig07_example, "fig08_no_storage": fig08_no_storage,
        "fig09_water_sources": fig09_water_sources, "fig10_threshold": fig10_threshold, "figD1_beta": figD1_beta}
assert list(FIGS) == CF["names"]

CHANGES = {
    "fig01_system": ["exact width, common layout of both languages, mathtext 0.8"],
    "fig02_bounds": ["(b) title 'aquifers without a well'"],
    "fig03_time_steps": ["exact width, common layout of both languages, mathtext 0.8"],
    "fig04_rules": ["(b) legend: smallest sufficient number found; rule, C = 0.0613; rule, proved C = 0.352; "
                    "refined column (no formula numbers)"],
    "fig05_verification": ["(b) legend: total error; total error, cells of half the size; sublayers and time steps "
                           "alone", "(b), (c) y: error, % of U_ij"],
    "fig06_ten_fields": ["(a) axes and legend, grey single fields in the legend", "(b) x 'field', legend, "
                         "'trial' and 'blind' at the line between 10 and 11", "(c), (d) y and legend"],
    "fig07_example": ["(a) 'reference'", "(b) y 'difference from the reference, cm'",
                      "(c) y 'aquitard water, % of the withdrawn water'", "one legend under the three panels",
                      "x ticks 0.1, 1, 10, 100", "series styles fixed per series in all three panels"],
    "fig08_no_storage": ["exact width 84 mm, mathtext 0.8"],
    "fig09_water_sources": ["(a), (b) y 'decline of the water table, cm'", "(c), (d) y 'share of the discharge, %'",
                            "(c) legend names of the sources", "(d) title 'storage of the aquitards'",
                            "legends under the panels"],
    "fig10_threshold": ["x 'decline of the water table, mm'", "(a), (b) y 'ratio of the times'",
                        "(c), (d) y 'difference of the times, d'"],
    "figD1_beta": ["legend: approximation, tol = ...; exact solution (open markers)"],
}

CAPTIONS = {
    "fig01_system": FF.CAPTIONS["fig01_system"],
    "fig02_bounds": ("Largest |s_M − s| t/(ε U_ij) in bins of ε/t: (a) pumped aquifer, (b) aquifers without a well; "
                     "dashed: proved constant 0.352, dotted: 1/(6e) = 0.0613."),
    "fig03_time_steps": FF.CAPTIONS["fig03_time_steps"],
    "fig04_rules": ("(a) Largest |L_ε| t/(ε U_ij) against t/t_c; (b) number of sublayers for tol = 1 %: smallest "
                    "sufficient number found, rule (29) with C = 0.0613 and with the proved C = 0.352, refined "
                    "column (35)."),
    "fig05_verification": ("Verification against analytical solutions. (a) Drawdown at r = 30 m (lines: reference, "
                           "markers: code); (b) error in aquifer 2 at r = 10 m: total, with plan cells of half the "
                           "size, and of the sublayers and time steps alone; (c) Theis and Hantush–Jacob with two step "
                           "sets (the 494-step set: 101 equal steps, then f = 1.02). Errors in % of U_ij."),
    "fig06_ten_fields": ("Ten trial and ten blind random fields. (a) Largest error of the sublayers against M (grey: "
                         "single fields; coloured: medians), local numbers and refined column (tol 1 %); (b) sublayers "
                         "needed per field; (c), (d) blind set: error of the sublayers, of the time steps and total "
                         "error in aquifer 2 with sign. Errors in % of U_ij."),
    "fig07_example": ("Unconfined example, field 4. (a) Aquifer-3 drawdown at point 1; (b) difference from the "
                      "reference 2s400 − s200; 3 and 10 sublayers with the reference steps (error of the sublayers "
                      "only); two runs extrapolated: refined 1 % sublayers, at the common output times; (c) aquitard "
                      "water in the withdrawn water."),
    "fig08_no_storage": FF.CAPTIONS["fig08_no_storage"],
    "figD1_beta": ("Approximate curve β_H(r/B) for tol = 1, 2, 5, 10 % (open markers: exact solution, contours of "
                   "the true largest error for 1 and 5 %); in 960 systems the true largest error at β_H is 1 to "
                   "1.57 tol."),
    "fig09_water_sources": ("Wide domain (10 km), S′_s = 4·10⁻⁴ 1/m. (a), (b) decline of the water table with aquitard "
                            "storage and with no storage; (c) sources of the discharge; (d) share of the aquitard "
                            "storage with the rule sublayers and steps and with 16 sublayers and coarse steps."),
    "fig10_threshold": ("Ratio (a), (b) and difference (c), (d) of the times to reach a decline of the water table "
                        "with and without aquitard storage, at two points, for three domains (tol 0.5 %, "
                        "S′_s = 4·10⁻⁴ 1/m)."),
}


# ------------------------------------------------------------------ layout
def build(name, lang):
    FF.USED.clear()
    plt.close("all")
    fig, note, extra = FIGS[name](lang)
    if fig.get_layout_engine() is None or type(fig.get_layout_engine()).__name__ != "ConstrainedLayoutEngine":
        fig.set_layout_engine("constrained")
    fig.canvas.draw()
    return fig, note, extra, list(FF.USED)


def common_box(name):
    """Axes positions of the constrained layout; equal widths in a row and equal heights in a column."""
    fig = build(name, "en")[0]
    en = [list(a.get_position().bounds) for a in fig.axes]
    plt.close(fig)
    box = [list(b) for b in en]
    for k, (l1, b1, w1, h1) in enumerate(en):          # equal widths in a row, equal heights in a column
        row = [j for j, (l2, b2, w2, h2) in enumerate(en) if abs(b2 - b1) < 1e-6 and abs(h2 - h1) < 1e-6
               and abs(w2 - w1) < 1e-6]
        col = [j for j, (l2, b2, w2, h2) in enumerate(en) if abs(l2 - l1) < 1e-6 and abs(w2 - w1) < 1e-6
               and abs(h2 - h1) < 1e-6]
        box[k][2] = min(box[j][2] for j in row)
        box[k][3] = min(box[j][3] for j in col)
    assert all(bx[2] > 0 and bx[3] > 0 for bx in box), (name, box)
    return box


def place(fig, box):
    fig.set_layout_engine("none")
    for a, bx in zip(fig.axes, box):
        a.set_position(bx)
    fig.canvas.draw()


# ------------------------------------------------------------------ checks
def drawn_texts(fig):
    """(text object, owner) of every text that is drawn: titles, axis labels, tick labels in view, texts,
    annotations, legend texts."""
    out = []
    for a in fig.axes:
        if a.axison:
            for t in (a.title, a._left_title, a._right_title, a.xaxis.label, a.yaxis.label):
                out.append((t, a))
            for axis in (a.xaxis, a.yaxis):
                for tk in axis._update_ticks():
                    if tk.label1.get_visible():
                        out.append((tk.label1, a))
        for t in a.texts:
            out.append((t, a))
        lg = a.get_legend()
        if lg is not None:
            out += [(t, lg) for t in lg.get_texts()]
            if lg.get_title().get_text():
                out.append((lg.get_title(), lg))
    for t in fig.texts:
        out.append((t, fig))
    for lg in fig.legends:
        out += [(t, lg) for t in lg.get_texts()]
    return [(t, o) for (t, o) in out if t.get_visible() and t.get_text().strip()]


def layout_check(fig):
    r = fig.canvas.get_renderer()
    W, H = fig.bbox.width, fig.bbox.height
    items = [(t, o, t.get_window_extent(r)) for (t, o) in drawn_texts(fig)]
    tol = 0.5
    clipped = [t.get_text() for (t, o, b) in items
               if b.x0 < -tol or b.y0 < -tol or b.x1 > W + tol or b.y1 > H + tol]
    overlaps = []
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            b1, b2 = items[i][2], items[j][2]
            if (min(b1.x1, b2.x1) - max(b1.x0, b2.x0) > tol) and (min(b1.y1, b2.y1) - max(b1.y0, b2.y0) > tol):
                overlaps.append([items[i][0].get_text(), items[j][0].get_text()])
    legends = [(lg, a) for a in fig.axes for lg in [a.get_legend()] if lg is not None] + [(lg, None) for lg in fig.legends]
    leg_text, leg_series, leg_help, leg_clip = [], 0, 0, []
    for lg, a in legends:
        bb = lg.get_window_extent(r)
        if bb.x0 < -tol or bb.y0 < -tol or bb.x1 > W + tol or bb.y1 > H + tol:
            leg_clip.append(a.get_label() if a is not None else "figure")
        own = {id(t) for t in lg.get_texts()} | {id(lg.get_title())}
        for (t, o, b) in items:
            if id(t) in own:
                continue
            if (min(bb.x1, b.x1) - max(bb.x0, b.x0) > tol) and (min(bb.y1, b.y1) - max(bb.y0, b.y0) > tol):
                leg_text.append([t.get_text(), [x.get_text() for x in lg.get_texts()][:1]])
        for ax in fig.axes:
            if not ax.axison:
                continue
            for ln in ax.get_lines():
                if not ln.get_visible() or ln.get_transform() != ax.transData:
                    continue
                xy = np.column_stack([np.asarray(ln.get_xdata(), float), np.asarray(ln.get_ydata(), float)])
                ok = np.all(np.isfinite(xy), axis=1)
                if ax.get_xscale() == "log":
                    ok &= xy[:, 0] > 0
                if ax.get_yscale() == "log":
                    ok &= xy[:, 1] > 0
                d = ax.transData.transform(xy[ok]) if ok.any() else np.zeros((0, 2))
                axb = ax.get_window_extent(r)
                if ln.get_linestyle() not in ("None", "none", "", " ") and len(d) > 1:
                    seg = []
                    for p, q in zip(d[:-1], d[1:]):
                        n = int(min(200, max(2, np.hypot(*(q - p)) / 2)))
                        seg.append(p + np.outer(np.linspace(0, 1, n), q - p))
                    d = np.vstack(seg)
                inside_ax = (d[:, 0] >= axb.x0) & (d[:, 0] <= axb.x1) & (d[:, 1] >= axb.y0) & (d[:, 1] <= axb.y1)
                d = d[inside_ax]
                hit = int(np.sum((d[:, 0] > bb.x0 + 1) & (d[:, 0] < bb.x1 - 1) & (d[:, 1] > bb.y0 + 1)
                                 & (d[:, 1] < bb.y1 - 1)))
                if hit:
                    if (ln.get_gid() or "").startswith("series") or ln.get_gid() == "contour":
                        leg_series += hit
                    else:
                        leg_help += hit
    axes_mm = [[round(v * s, 2) for v, s in zip(a.get_position().bounds, (W / fig.dpi / MM, H / fig.dpi / MM) * 2)]
               for a in fig.axes]
    return {"clipped_texts": clipped, "text_overlaps": overlaps, "legend_over_texts": leg_text,
            "legend_clipped": leg_clip, "legend_over_series_points": leg_series,
            "legend_over_helper_line_points": leg_help, "axes_mm_left_bottom_width_height": axes_mm,
            "ok": not clipped and not overlaps and not leg_text and not leg_clip and leg_series == 0}


def strip_math(s):
    return re.sub(r"\$[^$]*\$", " ", s)


def word_check(texts):
    """Words of the closing stage, section 5 that must not be on the figures."""
    found = []
    for s in texts:
        low = s.lower()
        plain = strip_math(s)
        for w in BANNED:
            if w in low:
                found.append(["banned", w, s])
        if "seed" in low:
            found.append(["seed", "seed", s])
        if re.search(r"U\^\{?m\}?|U\^m|U\^\{\\mathrm\{m\}\}", s):
            found.append(["U^m", "U^m", s])
        if re.search(r"(^|[^A-Za-z\\{_])E($|[^A-Za-z(_{])", s.replace("$", " ")):
            found.append(["E", "E", s])
        if re.search(r"\(\d{1,2}\)", plain):
            found.append(["formula number", re.search(r"\(\d{1,2}\)", plain).group(0), s])
        for m in re.finditer(r"column", low):
            if not low[max(0, m.start() - 8):m.start()] == "refined ":
                found.append(["column", "column", s])
        if re.search(r"\bcells?\b", low) and "cells of half the size" not in low:
            found.append(["cells", "cell", s])
    return found


def pdf_info(path):
    b = Path(path).read_bytes()
    mb = [float(v) for v in re.search(rb"/MediaBox\s*\[([^\]]+)\]", b).group(1).split()]
    sizes = {}
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", b, re.S):
        try:
            d = zlib.decompress(m.group(1))
        except zlib.error:
            d = m.group(1)
        for f, s in re.findall(rb"/([A-Za-z0-9_+\-]+) ([\d.]+) Tf", d):
            k = round(float(s), 3)
            sizes[k] = sizes.get(k, 0) + 1
    return {"width_mm": round((mb[2] - mb[0]) / 72 * 25.4, 3), "height_mm": round((mb[3] - mb[1]) / 72 * 25.4, 3),
            "font_sizes_pt": {f"{k:g}": v for k, v in sorted(sizes.items())},
            "font_min_pt": min(sizes) if sizes else None}


def save(fig, name, lang, note, extra, used):
    stem = FIG / f"{name}_{lang}"
    check = FR.auto_check(fig)
    texts = sorted({s for (s, _, _) in FR.texts_of(fig)})
    check["texts"] = texts
    check["words_found"] = word_check(texts)
    check["layout"] = layout_check(fig)
    if lang == "en":
        rows = FR.figure_rows(fig, name)
        cp = FIG / f"{name}_data.csv"
        keys = ["figure", "panel", "kind", "series", "x", "y", "y_low", "y_high", "value"]
        with open(cp, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            for rr in rows:
                w.writerow({k: (f"{rr[k]:.10g}" if isinstance(rr.get(k), float) else rr.get(k, "")) for k in keys})
        check["data_csv"] = {"file": X.rel(cp) if str(cp).startswith(str(ROOT)) else cp.name, "rows": len(rows)}
    fig.savefig(str(stem) + ".png", dpi=600, metadata={"Software": None})
    fig.savefig(str(stem) + ".pdf", metadata={"Creator": None, "Producer": None, "CreationDate": None})
    plt.close(fig)
    im = Image.open(str(stem) + ".png")
    dpi = im.info.get("dpi", (None,))[0]
    check.update({"dpi": dpi, "png_px": list(im.size), "width_mm": round(im.size[0] / (dpi or 600) * 25.4, 2),
                  "height_mm": round(im.size[1] / (dpi or 600) * 25.4, 2), "png_sha256": sha(str(stem) + ".png"),
                  "pdf": pdf_info(str(stem) + ".pdf"), "note": note})
    rel = (lambda p: X.rel(p) if str(p).startswith(str(ROOT)) else Path(p).name)
    files = list(used) + [Path(p) for p in extra]
    man = {"figure": f"{name}_{lang}", "png": rel(str(stem) + ".png"), "pdf": rel(str(stem) + ".pdf"),
           "script": rel(__file__), "script_sha256": sha(__file__), "config": X.rel(CCFG_PATH),
           "config_sha256": sha(CCFG_PATH), "base_figure": f"results/final/fig/{name}_{lang}.png",
           "changes": CHANGES[name],
           "helpers": [X.rel(FF.__file__), X.rel(FR.__file__)],
           "sources": [{"file": X.rel(p), "sha256": sha(p), "commit": FR.commit_of(Path(p))} for p in files],
           "data_csv": rel(FIG / f"{name}_data.csv"), "note": note,
           "layout": check["layout"]["axes_mm_left_bottom_width_height"]}
    (FIG / f"{name}_{lang}_sources.json").write_text(json.dumps(X.jsonable(man), indent=1, ensure_ascii=False),
                                                     encoding="utf-8")
    return check


def draw(name):
    box = common_box(name)
    fig, note, extra, used = build(name, "en")
    place(fig, box)
    return {"en": save(fig, name, "en", note, extra, used)}


# ------------------------------------------------------------------ 16 questions
def answers(name, c_en):
    out = []
    cs = [c_en]
    both = lambda f: all(f(c) for c in cs)  # noqa: E731
    scheme = name == "fig01_system"
    has_series = any(c["max_series_per_panel"] > 0 for c in cs)
    add = lambda a, e: out.append((a, e))  # noqa: E731
    add("n.a." if scheme else ("yes" if both(lambda c: c["q1_axis_labels"]["ok"]) else "no"),
        "scheme, no axes" if scheme else "q1_axis_labels.ok")
    add("n.a.", "not a statistical result (deterministic computation)")
    add("n.a.", "no error bars")
    add("n.a.", "no statistical test")
    add("n.a.", "no comparison test")
    if has_series:
        add("yes" if both(lambda c: c["q6_markers"]) else "no", "q6_markers: a marker on every series")
        add("yes" if both(lambda c: c["q7_colours_le3"] and c["every_series_own_colour"]) else "no",
            "q7_colours_le3, every_series_own_colour")
        add("yes" if both(lambda c: c["q8_not_colour_alone"]) else "no", "q8_not_colour_alone (line style + marker)")
    else:
        for _ in range(3):
            add("n.a.", "no series (scheme)")
    if scheme:
        add("n.a.", "scheme: y coordinate")
    else:
        add("yes" if both(lambda c: c["q9_y_zero_or_log"]["ok"]) else "no", "q9_y_zero_or_log.ok")
    add("yes" if both(lambda c: c["q10_no_twin_y"]) else "no", "q10_no_twin_y")
    fmin = [c["pdf"]["font_min_pt"] for c in cs]
    add("yes" if both(lambda c: c["q11_font_min_pt"] >= 7 and len(c["q11_font_families"]) == 1
                     and c["pdf"]["font_min_pt"] >= CF["min_font_pt"] - 1e-9) else "no",
        "text " + ", ".join(f"{c['q11_font_min_pt']:g}" for c in cs) + " pt; smallest in the PDF (with indices) "
        + ", ".join(f"{v:g}" for v in fmin) + " pt; " + "/".join(cs[0]["q11_font_families"]))
    if scheme:
        add("n.a.", "scheme frame")
    else:
        add("yes" if both(lambda c: c["q12_spines_off"]) else "no", "q12_spines_off")
    add("yes" if both(lambda c: c["q13_ok"]) else "no", "q13: " + (", ".join(cs[0]["q13_colormaps"]) or "no colour map"))
    pdf_ok = (FIG / f"{name}_en.pdf").exists()
    add("yes" if both(lambda c: c["dpi"] and round(c["dpi"]) >= 600) and pdf_ok else "no",
        "dpi " + ", ".join(f"{c['dpi']:.0f}" for c in cs) + ("; PDF present" if pdf_ok else "; PDF missing"))
    target = CF["width_mm"].get(name, CF["width_mm"]["default"])
    add("yes" if both(lambda c: abs(c["pdf"]["width_mm"] - target) < 0.01) else "no",
        "PDF " + " / ".join(f"{c['pdf']['width_mm']:g} × {c['pdf']['height_mm']:g} mm" for c in cs)
        + f" (target {target} mm, no tight box); PNG " + ", ".join(f"{c['png_px'][0]}×{c['png_px'][1]} px" for c in cs))
    add("yes" if name in CAPTIONS else "no", "captions_closing.md")
    return out


def write_checklist(allc, names):
    L = ["# Table of the 16 questions (figures of the article)", "",
         "Rule: \"n.a.\" (does not apply) is not counted as \"yes\"; with no \"no\" and no forbidden word or internal name "
         "found, the figure passes. A figure is drawn again when \"yes\" + \"n.a.\" is below 14 or there is one \"no\". "
         "Question 11: text ≥ 7 pt, smallest text in the PDF (with indices) ≥ 6 pt. Question 15: PDF width "
         "exactly 160 / 84 mm. Layout: clipped text, overlapping text, series points "
         "under a legend (`figures_checks_closing.json`, `layout`).", "",
         "| figure | " + " | ".join(str(i) for i in range(1, 17)) + " | yes | no | n.a. | yes+n.a. | passed | words | internal names | "
         "layout | size, mm | smallest font, pt |",
         "| --- |" + " --- |" * 16 + " --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    detail, summary = [], {}
    for n in names:
        ce = allc[f"{n}_en"]
        a = answers(n, ce)
        yes, n_no, na = (sum(1 for x, _ in a if x == v) for v in ("yes", "no", "n.a."))
        bad = sorted(set(ce["internal_names_found"]))
        words = sorted({f"{w[0]}: {w[2]}" for w in ce["words_found"]})
        lay = ce["layout"]["ok"]
        ok = n_no == 0 and not bad and not words and lay and yes + na >= 14
        size = f"{ce['pdf']['width_mm']:g} × {ce['pdf']['height_mm']:g}"
        fmin = ce["pdf"]["font_min_pt"]
        L.append(f"| {n} | " + " | ".join(x for x, _ in a) + f" | {yes} | {n_no} | {na} | {yes + na} | "
                 f"{'yes' if ok else 'NO'} | {'; '.join(words) or chr(8211)} | {', '.join(bad) or chr(8211)} | "
                 f"{'yes' if lay else 'NO'} | {size} | {fmin:g} |")
        summary[n] = {"yes": yes, "no": n_no, "na": na, "yes_plus_na": yes + na, "layout_ok": lay, "words": words,
                      "internal_names": bad, "passed": ok, "size_mm": [ce["pdf"]["width_mm"], ce["pdf"]["height_mm"]],
                      "font_min_pt": fmin}
        detail += [f"### {n}", ""] + [f"{i + 1}. {QUESTIONS[i]}: **{x}** — {e}" for i, (x, e) in enumerate(a)]
        for lang, c in (("en", ce),):
            lo = c["layout"]
            detail.append(f"- layout ({lang}): clipped {len(lo['clipped_texts'])}, overlapping {len(lo['text_overlaps'])}, "
                          f"legend over text {len(lo['legend_over_texts'])}, series points under the legend "
                          f"{lo['legend_over_series_points']}, helper line points "
                          f"{lo['legend_over_helper_line_points']}")
        detail.append("")
    L += ["", "## Evidence", ""] + detail
    (FIG / "figures_checklist_closing.md").write_text("\n".join(L), encoding="utf-8")
    cap = ["# Figure captions (figures of the article)", ""]
    for n in names:
        cap += [f"## {n}", "", CAPTIONS[n], ""]
    (FIG / "captions_closing.md").write_text("\n".join(cap), encoding="utf-8")
    return summary


def main():
    only = None
    if "--only" in sys.argv:
        only = sys.argv[sys.argv.index("--only") + 1].split(",")
    names = [n for n in FIGS if only is None or n in only]
    path = FIG / "figures_checks_closing.json"
    allc = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    t0 = time.time()
    for n in names:
        r = draw(n)
        allc[f"{n}_en"] = r["en"]
        print(f"{n}: ok, layout {r['en']['layout']['ok']}, words {len(r['en']['words_found'])}, "
              f"font min {r['en']['pdf']['font_min_pt']}", flush=True)
    second = {}
    for n in names:
        h = sha(FIG / f"{n}_en.png")
        draw(n)
        second[f"{n}_en"] = sha(FIG / f"{n}_en.png") == h
    allc.setdefault("_check_second_drawing", {}).update(second)
    allc["_second_drawing_all_identical"] = all(allc["_check_second_drawing"].values())
    allc["_checklist_summary"] = write_checklist(allc, [n for n in FIGS if f"{n}_en" in allc])
    allc["_script_sha256"] = sha(__file__)
    allc["_config_sha256"] = sha(CCFG_PATH)
    allc["_mathtext_shrink_factor"] = MT.SHRINK_FACTOR
    allc["_bbox_inches_tight"] = False
    allc["_drawn"] = time.strftime("%Y-%m-%d %H:%M:%S")
    allc["_seconds"] = round(time.time() - t0, 1)
    path.write_text(json.dumps(X.jsonable(allc), indent=1, ensure_ascii=False), encoding="utf-8")
    print("second drawing identical:", allc["_second_drawing_all_identical"])
    print("checklist:", json.dumps({k: (v["passed"], v["yes_plus_na"], v["layout_ok"]) for k, v in
                                    allc["_checklist_summary"].items()}))


if __name__ == "__main__":
    main()
