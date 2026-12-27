"""Final figures of the article (the extrapolation stage, configs/final.json "figures"): fig01 ... fig10 and figD1, English (_en),
600 dpi PNG and PDF, *_sources.json, numbers drawn in fig/<name>_data.csv.

The drawing code of the earlier figures is copied here and corrected (list in configs/final.json figures.list);
data from the old JSON/NPZ/arrays, read only; the old figures stay where they are. Helpers of
experiments/refresh/figures_refresh.py are called (auto_check, figure_rows, texts_of, reg, marks, num, QUESTIONS);
its series styles are replaced in memory by the four styles of the config (#0072B2 solid o, #D55E00 dashed s,
#009E73 dotted ^, #000000 dash-dot D). Arial; axis labels 9 pt, other text 8 pt, notes 7.5 pt; width 160 mm
(fig08, figD1 84 mm). Written: fig/<name>_<lang>.png/.pdf/_sources.json, fig/<name>_data.csv, fig/captions_final.md,
fig/figures_checklist_final.md, fig/figures_checks_final.json (automatic answers, forbidden words, drawn twice:
PNG SHA-256 equal).
Usage: python experiments/final/figures_final.py [--only fig01_system,fig07_example]
"""
import csv
import hashlib
import json
import pickle
import re
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "example"))
import common as X  # noqa: E402  (the example stage)

_mine = sys.modules.get("common")
sys.modules["common"] = X.RF
sys.path.insert(1, str(ROOT / "experiments" / "refresh"))
import figures_refresh as FR  # noqa: E402  (the recomputation stage, helpers)
sys.modules["common"] = _mine
import matplotlib  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as mt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle, FancyArrowPatch  # noqa: E402
from PIL import Image  # noqa: E402

U = FR.U
FCFG_PATH = ROOT / "configs" / "final.json"
FCFG = json.loads(FCFG_PATH.read_text(encoding="utf-8"))
FC = FCFG["figures"]
CM = FC["common"]
FIG = ROOT / FC["dir"]
FIG.mkdir(parents=True, exist_ok=True)
MM = 1 / 25.4
W160, W84 = CM["width_mm"] * MM, CM["width_mm_narrow"] * MM
FS_AX, FS, FS_NOTE = CM["axis_label_pt"], CM["text_pt"], CM["caption_note_pt"]
STY = [dict(color=c, ls=ls, marker=m) for c, ls, m in CM["series"]]
BLACK = "#000000"
HELP = "#8c8c8c"                                   # helper lines: grey
FR.STY[:] = STY                                    # in memory only: series()/legend() of the recomputation stage use these
FR.GREY = BLACK                                    # the fourth (neutral) colour in the automatic colour count
GUIDE = dict(color=HELP, lw=0.8, ls=(0, (1, 2)))
FR.GUIDE.clear()
FR.GUIDE.update(GUIDE)
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": [CM["font"]], "font.size": FS,
                     "axes.labelsize": FS_AX, "axes.titlesize": FS, "xtick.labelsize": FS, "ytick.labelsize": FS,
                     "legend.fontsize": FS, "text.color": BLACK, "axes.labelcolor": BLACK,
                     "xtick.labelcolor": BLACK, "ytick.labelcolor": BLACK})
num, reg, marks = FR.num, FR.reg, FR.marks
USED = []
FORBIDDEN = [w.lower() for w in CM["forbidden"] if "(" not in w] + ["cell", "s_y", "$s_y$"]
REFRESH = ROOT / "results" / "refresh"
EXAMPLE = ROOT / "results" / "example"
CRIT = ROOT / "results" / "criteria"
BOUNDS = ROOT / "results" / "bounds"
CACHE_DIR_C = ROOT / "results" / "numbers" / "cache" / "c"
DAY = "$t$, d"


# ------------------------------------------------------------------ data and style helpers
def use(p):
    p = Path(p)
    if p not in USED:
        USED.append(p)
    return p


def J(path):
    return json.loads(use(path).read_text(encoding="utf-8"))["results"]


def PK(name):
    return pickle.loads(use(CACHE_DIR_C / f"{name}.pkl").read_bytes())


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def fmt_axis(axis, lang, log=False):
    """Powers of ten in \\mathregular (one font for all tick labels, as n5 of the reference stage)."""
    def f(v, _):
        if v == 0:
            return "0"
        a = abs(v)
        if a < 1e-3 or a >= 1e5:
            e = int(np.floor(np.log10(a) + 1e-12))
            m = v / 10 ** e
            if abs(abs(m) - 1) < 1e-9:
                return f"$\\mathregular{{10^{{{e}}}}}$" if v > 0 else f"$\\mathregular{{-10^{{{e}}}}}$"
            return f"$\\mathregular{{{num(round(m, 3), lang)}\\cdot10^{{{e}}}}}$"
        return num(round(v, 10), lang)
    axis.set_major_formatter(mt.FuncFormatter(f))
    if log:
        axis.set_minor_formatter(mt.NullFormatter())


def fmt(ax, lang):
    fmt_axis(ax.xaxis, lang, ax.get_xscale() == "log")
    fmt_axis(ax.yaxis, lang, ax.get_yscale() == "log")


def logaxes(ax, lang, x=True, y=True):
    if x:
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(mt.LogLocator(base=10, numticks=7))
    if y:
        ax.set_yscale("log")
        ax.yaxis.set_major_locator(mt.LogLocator(base=10, numticks=7))
    fmt(ax, lang)


def series(ax, x, y, i, label, n=8, log=True, every=None, ms=3.5, lw=1.2, mfc=None):
    FR.series(ax, x, y, i, label, n=n, log=log, every=every, ms=ms, lw=lw, mfc=mfc)


def scatter(ax, x, y, i, label, ms=3.8, mfc=None):
    st = STY[i]
    ax.plot(x, y, ls="none", marker=st["marker"], color=st["color"], ms=ms, label=label, gid="series",
            **({"mfc": mfc, "mew": 0.8} if mfc else {}))
    reg(ax, label, dict(st, ls="none"), mfc=mfc)


def handles(ax):
    ex = getattr(ax, "q1_extra", {})
    return [Line2D([], [], color=c, ls=ls, marker=m, ms=(ex.get(l, (None, None))[1] or 3.8), lw=1.2, label=l,
                   **({"mfc": ex[l][0], "mew": 1.0} if ex.get(l, (None, None))[0] else {}))
            for (l, c, ls, m) in getattr(ax, "q1_series", [])]


def legend(ax, loc="best", ncol=1, **kw):
    hs = handles(ax)
    if hs:
        ax.legend(handles=hs, loc=loc, ncol=ncol, fontsize=FS, handlelength=2.6, frameon=False, **kw)


def guide(ax, x, y, text=None, xy=None, ha="left", va="center", offset=(2, 0)):
    ax.plot(x, y, label="_guide", gid="guide", **GUIDE)
    if text:
        ax.annotate(text, xy=xy if xy else (x[-1], y[-1]), xytext=offset, textcoords="offset points",
                    fontsize=FS_NOTE, color=BLACK, ha=ha, va=va)


def hline(ax, y, ls="--"):
    ax.axhline(y, color=HELP, lw=0.8, ls=ls)


def panel_letter(ax, s, x=-0.02, y=1.02, ha="right"):
    ax.text(x, y, s, transform=ax.transAxes, ha=ha, va="bottom", fontsize=FS, fontweight="bold", color=BLACK)


def finish(axs, lang, letters=True):
    for ax, h in zip(axs, "abcdefgh"):
        if not getattr(ax, "q1_schematic", False):
            fmt(ax, lang)
        if letters:
            panel_letter(ax, f"({h})")


def pt_label(p, lang):
    x, y = FR.PTS_XY[p]
    xy = f"({num(x, lang)}, {num(y, lang)})"
    return {"window": "in the window", "west": "west",
            "well_762": f"well {xy}",
            "well_1262": f"well {xy}", "mid": "between the wells"}[p]


# ------------------------------------------------------------------ saving and checks
def write_csv(fig, name):
    rows = FR.figure_rows(fig, name)
    path = FIG / f"{name}_data.csv"
    keys = ["figure", "panel", "kind", "series", "x", "y", "y_low", "y_high", "value"]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{r[k]:.10g}" if isinstance(r.get(k), float) else r.get(k, "")) for k in keys})
    return path, len(rows)


def forbidden_found(fig):
    out = []
    for (s, _, _) in FR.texts_of(fig):
        low = s.lower()
        for w in FORBIDDEN:
            if w in low:
                out.append((w, s))
    return out


def save(fig, name, lang, note=None, extra=()):
    stem = FIG / f"{name}_{lang}"
    check = FR.auto_check(fig)
    check["forbidden_words_found"] = forbidden_found(fig)
    check["texts"] = sorted({s for (s, _, _) in FR.texts_of(fig)})
    if lang == "en":
        cp, n = write_csv(fig, name)
        check["data_csv"] = {"file": cp.relative_to(ROOT).as_posix(), "rows": n}
    U.save_figure(fig, str(stem) + ".png")
    im = Image.open(str(stem) + ".png")
    dpi = im.info.get("dpi", (None,))[0]
    w_mm = im.size[0] / (dpi or 600) * 25.4
    files = list(USED) + [Path(p) for p in extra]
    base = FC["list"][name]
    man = {"figure": f"{name}_{lang}", "png": X.rel(str(stem) + ".png"), "pdf": X.rel(str(stem) + ".pdf"),
           "script": X.rel(__file__), "script_sha256": sha(__file__), "config": X.rel(FCFG_PATH),
           "config_sha256": sha(FCFG_PATH), "base_figure": base["base"], "changes": base["changes"],
           "helpers": [X.rel(FR.__file__), "tools/q1_style.py (save_figure)"],
           "sources": [{"file": X.rel(p), "sha256": sha(p), "commit": FR.commit_of(Path(p))} for p in files],
           "data_csv": f"{FC['dir']}/{name}_data.csv", "note": note}
    (FIG / f"{name}_{lang}_sources.json").write_text(json.dumps(X.jsonable(man), indent=1, ensure_ascii=False),
                                                     encoding="utf-8")
    check.update({"dpi": dpi, "width_mm": round(w_mm, 1), "png_sha256": sha(str(stem) + ".png"), "note": note})
    return check


# ------------------------------------------------------------------ fig01_system
def fig01_system(lang):
    fig, (a, b) = plt.subplots(1, 2, figsize=(W160, 3.0), gridspec_kw=dict(width_ratios=[2.3, 1]))
    for ax in (a, b):
        ax.set_axis_off()
        ax.q1_schematic = True
    a.set_xlim(0, 10)
    a.set_ylim(-0.4, 10.6)
    layers = [(8.2, 10.0, "aq", r"aquifer 1 (unconfined): $K_1$, $\mu$"),
              (6.6, 8.2, "at", "aquitard 1: $K'_1$, $S'_{s1}$, $b'_1$"),
              (4.4, 6.6, "aq", "aquifer 2: $T_2$, $S_2$"),
              (2.8, 4.4, "at", "aquitard 2: $K'_2$, $S'_{s2}$, $b'_2$"),
              (0.6, 2.8, "aq", "aquifer 3: $T_3$, $S_3$")]
    for (y0, y1, kind, lab) in layers:
        a.add_patch(Rectangle((0, y0), 10, y1 - y0, facecolor=U.BACKGROUND if kind == "aq" else "white",
                              edgecolor=U.AXIS_COLOUR, lw=0.6, hatch="...." if kind == "at" else None))
        a.text(0.15, (y0 + y1) / 2, lab, fontsize=FS, va="center", ha="left",
               bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=1.0))
    a.add_patch(Rectangle((0, 0.0), 10, 0.6, facecolor=HELP, edgecolor=U.AXIS_COLOUR, lw=0.6))
    a.text(5, 0.3, "impermeable base", fontsize=FS, ha="center", va="center",
           color="white")
    xs = np.linspace(0, 10, 200)
    wt = 9.6 - 0.5 * np.exp(-((xs - 5.4) / 1.3) ** 2)
    a.plot(xs, wt, color=STY[0]["color"], lw=1.2)
    a.text(8.7, 9.68, "$h_1$", fontsize=FS)
    a.text(8.7, 5.15, "$h_2$", fontsize=FS)
    a.text(8.7, 1.35, "$h_3$", fontsize=FS)
    a.plot([5.4, 5.4], [10.0, 5.0], color=BLACK, lw=1.6)
    a.add_patch(Rectangle((5.3, 4.8), 0.2, 1.3, facecolor="white", edgecolor=BLACK, lw=0.8))
    a.text(5.65, 5.3, "$Q$", fontsize=FS)
    for x in (1.6, 2.6, 3.6):
        a.add_patch(FancyArrowPatch((x, 10.55), (x, 10.02), arrowstyle="-|>", mutation_scale=7, color=STY[0]["color"],
                                    lw=0.9))
    a.text(4.0, 10.25, "$W$", fontsize=FS)
    a.add_patch(FancyArrowPatch((7.8, 10.02), (7.8, 10.55), arrowstyle="-|>", mutation_scale=7, color=STY[1]["color"],
                                lw=0.9))
    a.text(8.0, 10.25, "$E(h_1)$", fontsize=FS)
    a.add_patch(FancyArrowPatch((7.0, 8.2), (7.0, 6.7), arrowstyle="-|>", mutation_scale=6, color=BLACK, lw=0.7))
    a.text(7.1, 7.45, r"$\zeta$", fontsize=FS, va="center", bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none"))
    for y, lab in ((8.2, "$q_1^+$"), (6.6, "$q_1^-$"), (4.4, "$q_2^+$"), (2.8, "$q_2^-$")):
        a.add_patch(FancyArrowPatch((9.0, y + 0.25), (9.0, y - 0.25), arrowstyle="-|>", mutation_scale=6, color=BLACK,
                                    lw=0.8))
        a.text(9.14, y, lab, fontsize=FS, va="center", bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none"))
    panel_letter(a, "(a)", x=0.0, ha="left")
    b.set_xlim(0, 4.6)
    b.set_ylim(-0.6, 10.6)
    M = 8
    z_u = np.linspace(0, 1, M + 1)
    m, rho = M // 2, 1.45
    d = rho ** np.arange(m)
    d = d / d.sum() / 2
    z_g = np.concatenate([[0], np.cumsum(np.r_[d, d[::-1]])])
    for x0, zz, lab in ((0.3, z_u, "equal"), (2.8, z_g, "refined")):
        y = 10 - 9.6 * zz
        b.add_patch(Rectangle((x0, y[-1]), 1.4, y[0] - y[-1], facecolor="white", edgecolor=U.AXIS_COLOUR, lw=0.6, hatch="...."))
        for yy in y:
            b.plot([x0, x0 + 1.4], [yy, yy], color=U.AXIS_COLOUR, lw=0.6)
        yc = (y[:-1] + y[1:]) / 2
        b.plot(np.full(M, x0 + 0.7), yc, ls="none", marker="o", ms=3.0, color=BLACK)
        b.text(x0 + 0.7, -0.35, lab, fontsize=FS, ha="center")
    yu = 10 - 9.6 * z_u
    b.annotate("", xy=(1.85, yu[3]), xytext=(1.85, yu[4]), arrowprops=dict(arrowstyle="<->", lw=0.6, color=BLACK))
    b.text(1.92, (yu[3] + yu[4]) / 2, r"$\delta_m$", fontsize=FS, va="center")
    b.text(0.3, 10.25, r"$2K'_1/\delta_1$", fontsize=FS)
    b.text(1.92, (yu[5] + yu[6]) / 2 - 0.05, r"$\gamma_{m+1/2}$", fontsize=FS, va="center")
    panel_letter(b, "(b)", x=0.0, ha="left")
    return save(fig, "fig01_system", lang, note="schematic, no computed numbers", extra=[X.RF.CFG_PATH])


# ------------------------------------------------------------------ fig02_bounds
C_PROVED = 0.352
B7 = float(json.loads((ROOT / "configs" / "bounds.json").read_text(encoding="utf-8"))["bounds"]["B7"]["lower_bound"])


def fig02_bounds(lang):
    d = J(BOUNDS / "b3.json")
    d2 = J(BOUNDS / "b3_confirm40.json")
    use(ROOT / "configs" / "bounds.json")
    fig, axs = plt.subplots(1, 2, figsize=(W160, 2.9), layout="constrained")
    for j, g in enumerate(("pumped", "other")):
        ax = axs[j]
        for i, (task, lab) in enumerate((("task1", "equal sublayers, $M$ = 1–32"),
                                         ("task3", "unequal sublayers in layered aquitards"))):
            ys, x = [], None
            for case, bb in d["bins"].items():
                src = d2["bins_task1"][case] if task == "task1" else bb[task]
                if g in src:
                    x = np.array(src[g]["log10_eps_over_t_left"], float)
                    ys.append(np.array(src[g]["max_value"], float))
            y = np.nanmax(np.vstack(ys), axis=0)
            xc = 10 ** (x + 0.05)
            m = np.isfinite(y) & (y > 0) & (xc >= 1e-5)
            series(ax, xc[m], y[m], i, lab, every=3, ms=2.4, lw=0.9)
        hline(ax, C_PROVED, "--")
        hline(ax, B7, ":")
        ax.text(8e4, C_PROVED * 1.25, f"proved, {C_PROVED:g}",
                fontsize=FS_NOTE, ha="right")
        ax.text(8e4, B7 * 1.25, r"$1/(6e)$ = " + num(0.0613, lang), fontsize=FS_NOTE, ha="right")
        logaxes(ax, lang)
        ax.set_xlim(1e-5, 1e5)
        ax.set_ylim(1e-6, 1.5)
        ax.set_xlabel(r"$\varepsilon/t$")
        ax.set_ylabel(r"largest $|s_M - s|\,t/(\varepsilon U_{ij})$")
        ax.set_title("pumped aquifer" if g == "pumped" else
                     "aquifers without the well", loc="left", fontsize=FS)
        panel_letter(ax, "(" + "ab"[j] + ")")
    fig.legend(handles=handles(axs[0]), loc="outside lower center", ncol=2, fontsize=FS, frameon=False, handlelength=2.6)
    return save(fig, "fig02_bounds", lang)


# ------------------------------------------------------------------ fig03_time_steps
def fig03_time_steps(lang):
    from scipy.special import digamma
    d = J(BOUNDS / "b4.json")
    tab = d["part1"]["table"]
    fig, axs = plt.subplots(1, 2, figsize=(W160, 2.9), layout="constrained")
    ax = axs[0]
    for i, f in enumerate([1, 1.04, 1.2, 1.5]):
        ns = [1, 2, 5, 10, 20, 50, 100]
        c = [100 * tab[f"f{f:g}_n{n}"]["c_tau"] for n in ns]
        series(ax, ns, c, i, rf"$f$ = {num(f, lang)}", every=None)
        if f > 1:
            ci = 100 * tab[f"f{f:g}_ninf"]["c_tau"]
            ax.plot([60, 160], [ci, ci], color=STY[i]["color"], lw=0.8, ls=":", label="_inf")
    logaxes(ax, lang)
    ax.set_xlabel(r"number of steps $n$ (dotted: $n\to\infty$)")
    ax.set_ylabel(r"$c_\tau$, %")
    legend(ax, loc="lower left")
    ax = axs[1]
    seq = d["part1"]["sequences"]
    names = {"lognormal": "lognormal", "geometric": "geometric",
             "one_large_step": "one large step"}
    for i, typ in enumerate(("lognormal", "geometric", "one_large_step")):
        s = [q for q in seq if q["type"] == typ]
        scatter(ax, [q["n_e"] for q in s], [100 * q["c_tau"] for q in s], i, names[typ] + f" ({len(s)})",
                ms=2.6, mfc="none")
    ne = np.logspace(0, np.log10(70), 100)
    series(ax, ne, 100 * (np.log(ne) - digamma(ne)), 3, r"$\ln n_e - \psi(n_e)$", n=7, ms=3.0, lw=1.0)
    logaxes(ax, lang)
    ax.set_xlabel(r"$n_e$")
    ax.set_ylabel(r"$c_\tau$, %")
    legend(ax, loc="lower left")
    for a_, h in zip(axs, "ab"):
        panel_letter(a_, f"({h})")
    return save(fig, "fig03_time_steps", lang)


# ------------------------------------------------------------------ fig04_rules
def fig04_rules(lang):
    d = J(BOUNDS / "b5.json")
    fig, axs = plt.subplots(1, 2, figsize=(W160, 2.9), layout="constrained")
    ax = axs[0]
    for i, g in enumerate(("pumped", "other")):
        p = d["part1"][g]
        th, c = np.array(p["theta"], float), np.array(p["c"], float)
        m = th <= 100.0
        lab = "pumped aquifer" if g == "pumped" else "adjacent aquifer"
        series(ax, th[m], c[m], i, lab, every=None, ms=3.0)
    hline(ax, B7, "--")
    ax.text(1.5e-4, 0.0635, r"$1/(6e)$", fontsize=FS_NOTE)
    logaxes(ax, lang, y=False)
    ax.set_xlim(None, 130)
    ax.set_ylim(0, 0.07)
    ax.set_xlabel(r"$t/t_c$")
    ax.set_ylabel(r"largest $|\mathcal{L}_\varepsilon|\,t/(\varepsilon U_{ij})$")
    legend(ax, loc="center left")
    ax = axs[1]
    tol = 0.01
    p2, p3 = d["part2"], d["part3"]
    th2 = sorted({v["t_min_over_tc"] for v in p2.values()})
    th3 = sorted({v["t_min_over_tc"] for v in p3.values()})
    m_proved = [int(np.ceil(np.sqrt(C_PROVED / (tol * t)))) for t in th2]
    ser = [("required number of equal sublayers", th2,
            [p2[f"theta{t:g}_tol{tol:g}"]["M_required"] for t in th2]),
           ("rule (29), $C$ = 0.0613", th2,
            [p2[f"theta{t:g}_tol{tol:g}"]["M_rule_0_0613"] for t in th2]),
           (f"rule (29), proved $C$ = {C_PROVED:g}", th2,
            m_proved),
           ("refined column (35)", th3, [p3[f"theta{t:g}_tol{tol:g}"]["M"] for t in th3])]
    for i, (lab, x, y) in enumerate(ser):
        series(ax, x, y, i, lab, every=None, ms=3.2)
    logaxes(ax, lang)
    ax.set_xlabel(r"$t_{min}/t_c$")
    ax.set_ylim(3, 2e4)                      # room above the curves for the legend
    ax.set_ylabel("number of sublayers $M$ (tol = 1 %)")
    legend(ax, loc="upper right")
    for a_, h in zip(axs, "ab"):
        panel_letter(a_, f"({h})")
    return save(fig, "fig04_rules", lang, note=f"(b) rule (29) with the proved C = {C_PROVED} as printed in the text")


# ------------------------------------------------------------------ fig05_verification
def fig05_verification(lang):
    z = np.load(use(REFRESH / "v1_analytic.npz"))
    vs = X.RF.CFG["runs"]["v1_analytic"]["settings"]
    use(X.RF.CFG_PATH)
    fig = plt.figure(figsize=(W160, 4.5))
    gs = fig.add_gridspec(2, 2)
    axs = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
    ax = axs[0]
    t = z["t1_rule_t"][1:]
    names = list(z["t1_rule_obs_names"])
    r30 = float(z["t1_rule_r"][1])
    m = t >= 0.01 * (1 - 1e-12)
    for k in range(3):
        s = z["t1_rule_s"][1:, names.index(f"a{k + 1}_r30")]
        ref = z["t1_rule_ref28_r30"][:, k]
        FR.ref_and_code(ax, t[m], ref[m], s[m], k, f"aquifer {k + 1}")
    ax.set_xscale("log")
    ax.set_ylim(bottom=0)
    ax.set_xlabel(DAY)
    ax.set_ylabel("drawdown $s$, m")
    legend(ax, loc="center right")
    ax.text(0.03, 0.95, f"$r$ = {num(round(r30, 1), lang)} m", transform=ax.transAxes, ha="left", va="top", fontsize=FS_NOTE)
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
    series(ax, tb[m], 100 * np.abs(eb[m]) / U2, 1, "grid in plan refined twice")
    series(ax, ta[m], 100 * np.abs(ect[m]) / U2, 2, "columns and time step only")
    guide(ax, [ta[m][0], ta[m][-1]], [1.0, 1.0], "1 % (rule)", xy=(ta[m][-1], 1.0),
          ha="right", va="bottom", offset=(0, 1.5))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(0.05, 60)
    ax.set_xlabel(DAY)
    ax.set_ylabel("$|e|/U$, %")
    r10 = float(z["t1_rule_r"][0])
    ax.text(0.03, 0.05, f"aquifer 2, $r$ = {num(round(r10, 1), lang)} m",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=FS_NOTE)
    legend(ax, loc="upper right")
    ax = axs[2]
    i = 0
    steps_info = {}
    for prob, lab in (("theis", "Theis"), ("hj", "Hantush–Jacob")):
        for st in ("old", "rule"):
            t = z[f"{prob}_{st}_t"][1:]
            n = len(t)
            f = vs["old"]["legacy_steps"]["f"] if st == "old" else vs["rule"]["steps"]["f"]
            steps_info[f"{prob}_{st}"] = {"n_steps": n, "f": f, "first_step_d": float(z[f"{prob}_{st}_t"][1])}
            slab = f"{n} steps, $f$ = {f:g}"
            e = z[f"{prob}_{st}_s"][1:, 0] - z[f"{prob}_{st}_ref"][:, 0]
            Uu = float(z[f"{prob}_{st}_U"][0])
            mm = t >= 1e-3 * (1 - 1e-12)
            series(ax, t[mm], 100 * np.abs(e[mm]) / Uu, i, f"{lab}, {slab}")
            i += 1
    r0 = float(z["theis_rule_r"][0])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(DAY)
    ax.set_ylabel("$|e|/U$, %")
    legend(ax, loc="lower right", ncol=2, title=f"$r$ = {num(round(r0, 1), lang)} m", title_fontsize=FS)
    finish(axs, lang)
    return save(fig, "fig05_verification", lang, note={"steps": steps_info})


# ------------------------------------------------------------------ fig06_ten_fields
def fig06_ten_fields(lang):
    T, B = J(EXAMPLE / "c1_ten_fields_trial.json"), J(EXAMPLE / "c1_ten_fields_blind.json")
    fig, axs = plt.subplots(2, 2, figsize=(W160, 5.0))
    ax = axs[0, 0]
    for i, (S, lab) in enumerate(((T, "trial set (seeds 1–10)"),
                                  (B, "blind set (seeds 11–20)"))):
        Ms = S["fields"][next(iter(S["fields"]))]["required_uniform_M"]["M"]
        E = np.array([o["required_uniform_M"]["largest_pct_Um"] for o in S["fields"].values()])
        for e in E:
            ax.plot(Ms, e, color="#bdbdbd", lw=0.5, label="_field", gid="field")
        series(ax, Ms, np.median(E, axis=0), i, lab + ", median", lw=1.8)
    for i, (nm, lab) in ((2, ("local", "local rule, 1 %")),
                         (3, ("graded", "refined column, 1 %"))):
        xs, ys = [], []
        for S in (T, B):
            for o in S["fields"].values():
                xs.append(o["local"]["aquitard2"]["mean_inner"] if nm == "local" else max(o["graded_cells"]))
                ys.append(o["column_errors"][nm]["largest_pct_Um"])
        scatter(ax, xs, ys, i, lab)
    guide(ax, [1, 40], [1, 1], "1 %", xy=(40, 1))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("equal sublayers in the aquitard column, $M$")
    ax.set_ylabel(r"largest column error, % $U^m$")
    ax.set_xlim(0.7, 60)
    ax.set_ylim(1e-4, 300)                  # legend below the data points
    legend(ax, loc="lower left")
    ax = axs[0, 1]
    seeds, req, loc, gr, rl = [], [], [], [], []
    for S in (T, B):
        for s, o in S["fields"].items():
            seeds.append(int(s))
            req.append(o["required_uniform_M"]["M_for_1pct"])
            loc.append(o["local"]["aquitard2"]["mean_inner"])
            gr.append(max(o["graded_cells"]))
            rl.append(max(o["rule_tcmax_M"]))
    ord_ = np.argsort(seeds)
    sd = np.array(seeds)[ord_]
    for i, (v, lab) in enumerate(((req, "equal sublayers for 1 %"),
                                  (loc, "local rule, mean"),
                                  (gr, "refined column"),
                                  (rl, "rule (29) at the largest $t_c$"))):
        series(ax, sd, np.array(v, float)[ord_], i, lab, every=None, log=False)
    ax.set_yscale("log")
    ax.set_ylim(8, 2500)
    ax.set_xticks([1, 5, 10, 15, 20])
    ax.axvline(10.5, ymax=0.58, **GUIDE)
    ax.set_xlabel("field (seed)")
    ax.set_ylabel("number of sublayers")
    legend(ax, loc="upper left")
    for ax, key, title in ((axs[1, 0], "51_104", "steps (51; 1.04)"),
                           (axs[1, 1], "101_102", "steps (101; 1.02)")):
        sd = sorted(int(s) for s in B["fields"])
        col = [B["fields"][str(s)]["column_errors"]["graded"]["worst"][1]["signed_pct_Um"] for s in sd]
        tim = [B["fields"][str(s)]["time"][key]["time_error"]["worst"][1]["signed_pct_Um"] for s in sd]
        tot = [B["fields"][str(s)]["time"][key]["total_error"]["worst"][1]["signed_pct_Um"] for s in sd]
        for i, (v, lab) in enumerate(((col, "column error"), (tim, "time error"),
                                      (tot, "total error"))):
            series(ax, sd, v, i, lab, every=None, log=False)
        ax.axhline(0, color=HELP, lw=0.6)
        for yv in (1, -1):
            ax.axhline(yv, **GUIDE)
        ax.set_xticks(sd)
        ax.set_xlabel("field (seed), blind set")
        ax.set_ylabel(r"error in aquifer 2, % $U^m$")
        ax.set_title(title, fontsize=FS)
        lo, hi = ax.get_ylim()
        ax.set_ylim(lo, 2.7)
        legend(ax, loc="upper left")
    finish(axs.ravel(), lang)
    return save(fig, "fig06_ten_fields", lang)


# ------------------------------------------------------------------ fig07_example
LAB7 = {"E": "reference $E$", "none": "no storage",
        "M1": "$M$ = 1", "M3": "$M$ = 3", "M10": "$M$ = 10",
        "rule_1_1": "rules, 1 % + 1 %",
        "s_star": "two runs, extrapolated"}
MARKS7 = [10.0, 20.0, 30.0, 60.0, 100.0, 200.0, 365.0]


def lnt_interp(t_new, t, y):
    t, y = np.asarray(t, float), np.asarray(y, float)
    k = t > 0
    return np.interp(np.log(np.asarray(t_new, float)), np.log(t[k]), y[k])


def E_curve(key):
    """E = 2 s400 - s200: exact at the common times, between them s200 interpolated in ln t; interpolation error of
    the same interpolation from s400 with every second point dropped."""
    a, b = PK("C2_s400"), PK("C2_s200")
    ta, tb = np.asarray(a["t"]), np.asarray(b["t"])
    if key == "share":
        ya = np.where(a["q_cum"] > 0, a["aq_cum"] / np.where(a["q_cum"] > 0, a["q_cum"], 1.0), 0.0)
        yb = np.where(b["q_cum"] > 0, b["aq_cum"] / np.where(b["q_cum"] > 0, b["q_cum"], 1.0), 0.0)
    else:
        ya, yb = np.asarray(a["s_obs"][key]), np.asarray(b["s_obs"][key])
    common = np.isin(np.round(ta, 9), np.round(tb, 9)) & (ta > 0)
    jb = {round(float(v), 9): j for j, v in enumerate(tb)}
    E_exact = np.array([2 * ya[k] - yb[jb[round(float(ta[k]), 9)]] for k in np.flatnonzero(common)])
    m = ta > 0
    E_all = 2 * ya[m] - lnt_interp(ta[m], tb, yb)
    keep = np.arange(1, len(ta), 2)                  # t > 0, every second point kept
    odd = np.arange(2, len(ta) - 1, 2)               # the dropped points between two kept ones
    rec = lnt_interp(ta[odd], ta[keep], ya[keep])
    err = float(np.max(np.abs(rec - ya[odd])))
    return {"t": ta[m], "E": E_all, "t_exact": ta[common], "E_exact": E_exact, "interp_error": err,
            "n_common": int(common.sum())}


def s_star_at_marks(key):
    c, f = PK("C2_rule_1_1"), PK("C2_rule_1_05")
    out_t, out_s = [], []
    for k, mk in enumerate(MARKS7):
        ic = int(np.argmin(np.abs(np.asarray(c["t"]) - mk)))
        jf = int(np.argmin(np.abs(np.asarray(f["t"]) - mk)))
        assert abs(c["t"][ic] - mk) < 1e-9 and abs(f["t"][jf] - mk) < 1e-9
        r = f["n_e"][k]["n_e"] / c["n_e"][k]["n_e"]
        sc, sf = c["s_obs"][key][ic], f["s_obs"][key][jf]
        out_t.append(mk)
        out_s.append(sf - (sc - sf) / (r - 1.0))
    return np.array(out_t), np.array(out_s)


def fig07_example(lang):
    Cv = J(EXAMPLE / "c2_example.json")["curves"]
    Es = E_curve("p1_l3")
    Esh = E_curve("share")
    fig, axs = plt.subplots(1, 3, figsize=(W160, 2.7))
    ax = axs[0]
    series(ax, Es["t"], 100 * Es["E"], 0, LAB7["E"])
    for i, v in ((1, "none"), (2, "M1"), (3, "M3")):
        t, s = np.asarray(Cv[v]["t"][1:]), 100 * np.asarray(Cv[v]["s_p1_l3"][1:])
        series(ax, t, s, i, LAB7[v])
    ax.set_xscale("log")
    ax.set_ylim(0, 1.7 * ax.get_ylim()[1])
    ax.set_ylabel("aquifer-3 drawdown at point 1, cm")
    legend(ax, loc="upper left")

    def panel_b(ax, exact_only):
        if exact_only:
            tE, yE = Es["t_exact"], Es["E_exact"]
        else:
            tE, yE = Es["t"], Es["E"]
        for i, v in ((0, "M3"), (1, "M10"), (2, "rule_1_1")):
            t, s = np.asarray(Cv[v]["t"][1:]), np.asarray(Cv[v]["s_p1_l3"][1:])
            if exact_only:
                keep = np.isin(np.round(t, 9), np.round(tE, 9))
                t, s = t[keep], s[keep]
                Et = np.array([yE[int(np.argmin(np.abs(tE - x)))] for x in t])
            else:
                Et = lnt_interp(t, tE, yE)
            series(ax, t, 100 * (s - Et), i, LAB7[v])
        ts, ss = s_star_at_marks("p1_l3")
        Em = np.array([Es["E_exact"][int(np.argmin(np.abs(Es["t_exact"] - x)))] for x in ts])
        scatter(ax, ts, 100 * (ss - Em), 3, LAB7["s_star"])
        ax.axhline(0, color=HELP, lw=0.6)
        ax.set_xscale("log")
        ax.set_ylabel("difference from $E$, cm")
        lo, hi = ax.get_ylim()
        ax.set_ylim(lo, lo + 1.6 * (hi - lo))
        legend(ax, loc="upper left")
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
    series(ax, Esh["t"], 100 * Esh["E"], 0, LAB7["E"])
    for i, v in ((1, "M1"), (2, "M3"), (3, "M10")):
        t, a_ = np.asarray(Cv[v]["t"][1:]), 100 * np.asarray(Cv[v]["aquitard_share"][1:])
        series(ax, t, a_, i, LAB7[v])
    ax.set_xscale("log")
    ax.set_ylim(0, 100)
    ax.set_ylabel("aquitard water, % of pumped")
    legend(ax, loc="upper left")
    for a_ in axs:
        a_.set_xlabel(DAY)
    finish(axs, lang)
    note = {"E": "2 s400 - s200 (C2, seed 4, reference column); exact at the common times "
                 f"({Es['n_common']}: every 0.05 d up to 10 d and the output times), between them s200 interpolated in ln t",
            "interpolation_error_cm": interp_cm, "smallest_visible_difference_cm": visible_cm,
            "panel_b_exact_times_only": bool(exact_only),
            "s_star_at_output_times_cm_minus_E": dict(zip([f"{x:g}" for x in ts], [float(v) for v in ds])),
            "share_E_interpolation_error_pct": 100 * Esh["interp_error"]}
    return save(fig, "fig07_example", lang, note=note)


# ------------------------------------------------------------------ fig08_no_storage, figD1_beta
def fig08_no_storage(lang):
    a1 = J(CRIT / "a1_no_storage.json")
    fig, ax = plt.subplots(figsize=(W84, 2.6), layout="constrained")
    tab = sorted(a1["table"], key=lambda t: t["x"])
    x = np.array([t["x"] for t in tab])
    d2 = np.array([t["largest_D2"] for t in tab])
    ln = np.array([t["ln1px"] for t in tab])
    series(ax, x, ln, 1, r"$\ln(1 + \sum S'/S_2)$", every=None, ms=3.0, lw=1.1)
    series(ax, x, d2, 0, "largest found", every=None, ms=3.4, lw=0.8, mfc="white")
    logaxes(ax, lang)
    ax.set_xlabel(r"$\sum S'/S_2$")
    ax.set_ylabel(r"largest $(s^0 - s)/U_{22}$")
    legend(ax, loc="lower right")
    return save(fig, "fig08_no_storage", lang)


def figD1_beta(lang):
    a2 = J(CRIT / "a2_criterion.json")
    fig, ax = plt.subplots(figsize=(W84, 2.8), layout="constrained")
    p2 = sorted(a2["part2"], key=lambda q: q["rb"])
    cont = a2["part1"]["contours"]
    for i, tk in enumerate(("0.01", "0.02", "0.05", "0.1")):
        rb = np.array([q["rb"] for q in p2 if q["beta_star"][tk]["beta"] is not None])
        be = np.array([q["beta_star"][tk]["beta"] for q in p2 if q["beta_star"][tk]["beta"] is not None])
        series(ax, rb, be, i, "tol = " + num(100 * float(tk), lang) + " %", n=7, ms=2.8, lw=1.1)
        cc = sorted((c for c in cont if abs(c["level"] - float(tk)) < 1e-12 and c["found"]), key=lambda c: c["rb"])
        if cc:
            ax.plot([c["rb"] for c in cc], [c["beta"] for c in cc], color=STY[i]["color"], ls="none",
                    marker=STY[i]["marker"], ms=4.0, mfc="white", mew=0.9, label="_contour")
    ax.axhline(0.01, **GUIDE)
    ax.text(0.0032, 0.0105, r"$\beta_H$ = " + num(0.01, lang), fontsize=FS_NOTE, ha="left", va="bottom")
    logaxes(ax, lang)
    ax.set_ylim(3e-4, 0.15)
    ax.set_xlabel(r"$r/B$")
    ax.set_ylabel(r"$\beta_H$")
    legend(ax, loc="upper left")
    s3 = a2["part3"]["summary"]
    note = {"factor_largest": a2["part3"]["factor_largest"], "factor_min": min(v["min"] for v in s3.values()),
            "systems": max(v["n"] for v in s3.values()), "moved_to_caption": "true largest error at beta* (text of (b))"}
    return save(fig, "figD1_beta", lang, note=note)


# ------------------------------------------------------------------ fig09_water_sources
SRCN = {"aquitards": "aquitards", "aquifers": "aquifers",
        "boundaries": "fixed-head boundaries",
        "evaporation_reduction": "evaporation reduction"}


def fig09_water_sources(lang):
    res = J(REFRESH / "e2_domains.json")
    rw, rn, rc = res["runs"]["B10_rule05"], res["runs"]["B10_rule05_none"], res["runs"]["B10_old"]
    ss = float(X.RF.RC.SS_THICK[0])
    t = np.asarray(rw["t"])
    with_lab = r"$S'_s = 4\cdot10^{-4}$ 1/m"
    no_lab = "no storage"
    fig, axs = plt.subplots(2, 2, figsize=(W160, 7.8), layout=None)
    fig.subplots_adjust(left=0.09, right=0.98, bottom=0.06, top=0.73, hspace=0.95, wspace=0.32)
    for ax, pts in ((axs[0, 0], ("window", "well_1262")), (axs[0, 1], ("well_762", "west"))):
        i = 0
        for p in pts:
            for r, ml in ((rw, with_lab), (rn, no_lab)):
                s = 100 * np.asarray(r["s"][f"{p}_l1"])
                ok = (t > 0) & (s > 0.01)
                series(ax, t[ok], s[ok], i, f"{pt_label(p, lang)},\n{ml}")
                i += 1
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(bottom=0.01)
        ax.set_xlabel(DAY)
        ax.set_ylabel("water-table drawdown $s_1$, cm")
        legend(ax, loc="lower left", bbox_to_anchor=(0.0, 1.01), borderaxespad=0.0)
    ax = axs[1, 0]
    tb = np.asarray(rw["budget"]["t"])
    for i, k in enumerate(("aquitards", "aquifers", "boundaries", "evaporation_reduction")):
        series(ax, tb, 100 * np.asarray(rw["sources"]["rate_share"][k]), i, SRCN[k])
    ax.set_xscale("log")
    ax.set_xlabel(DAY)
    ax.set_ylabel("share of pumping rate, %")
    ax.set_ylim(min(0, ax.get_ylim()[0]), 100)
    legend(ax, loc="lower left", bbox_to_anchor=(0.0, 1.01), borderaxespad=0.0, ncol=2)
    ax = axs[1, 1]
    tcs = np.asarray(rc["t"])
    first = float(tcs[1] - tcs[0])
    fac = float((tcs[2] - tcs[1]) / (tcs[1] - tcs[0]))
    series(ax, tb, 100 * np.asarray(rw["sources"]["rate_share"]["aquitards"]), 0,
           f"rules, tol = 0.5 %:\n$M$ = {rw['spec']['M'][0]}; {rw['spec']['M'][1]}, {rw['n_steps']} steps")
    tc = np.asarray(rc["budget"]["t"])
    series(ax, tc, 100 * np.asarray(rc["sources"]["rate_share"]["aquitards"]), 1,
           f"16 sublayers,\nfirst step {first:g} d, $f$ = {fac:.2f}")
    ax.set_xscale("log")
    ax.set_ylim(bottom=0)
    ax.set_xlabel(DAY)
    ax.set_ylabel("aquitard share of pumping rate, %")
    legend(ax, loc="lower left", bbox_to_anchor=(0.0, 1.01), borderaxespad=0.0)
    finish(axs.ravel(), lang)
    note = {"Ss_prime_1_per_m": ss, "coarse_first_step_d": first, "coarse_factor": fac,
            "domain": "B, all sides 10 km farther (wide domain)"}
    return save(fig, "fig09_water_sources", lang, note=note)


# ------------------------------------------------------------------ fig10_threshold
def fig10_threshold(lang):
    D = J(EXAMPLE / "d3_wide_storage.json")
    thr = ["1mm", "2mm", "5mm", "10mm", "20mm", "30mm", "50mm"]
    xv = np.array([1, 2, 5, 10, 20, 30, 50], float)
    doms = (("B10", "wide domain (10 km)"), ("A0", "base domain"),
            ("A3", "boundaries 3 km farther"))
    fig, axs = plt.subplots(2, 2, figsize=(W160, 4.5))
    for col, p in enumerate(("window", "well_762")):
        for row, q in enumerate(("ratio", "delay_d")):
            ax = axs[row, col]
            for i, (d, lab) in enumerate(doms):
                T = D[f"{d}_rule05_for_threshold_delay"][p]
                v = []
                for k in thr:
                    w = T[k]
                    v.append(w["ratio"] if q == "ratio" else (w["with"] - w["without"] if (w["with"] and w["without"])
                                                              else None))
                ok = [x is not None for x in v]
                series(ax, xv[ok], np.array([x for x in v if x is not None], float), i, lab, every=None)
            ax.set_xscale("log")
            ax.set_xticks(xv)
            ax.set_ylim(bottom=0)
            ax.set_xlabel("water-table drawdown threshold, mm")
            ax.set_ylabel("time ratio,\n$S'_s > 0$ / $S'_s = 0$"
                          if q == "ratio" else "delay, d")
            ax.set_title(pt_label(p, lang), fontsize=FS)
    fig.legend(handles=handles(axs[0, 0]), loc="outside upper center", ncol=3, fontsize=FS, handlelength=2.6,
               frameon=False)
    finish(axs.ravel(), lang)
    return save(fig, "fig10_threshold", lang)


FIGS = {"fig01_system": fig01_system, "fig02_bounds": fig02_bounds, "fig03_time_steps": fig03_time_steps,
        "fig04_rules": fig04_rules, "fig05_verification": fig05_verification, "fig06_ten_fields": fig06_ten_fields,
        "fig07_example": fig07_example, "fig08_no_storage": fig08_no_storage,
        "fig09_water_sources": fig09_water_sources, "fig10_threshold": fig10_threshold, "figD1_beta": figD1_beta}

CAPTIONS = {
    "fig01_system": ("Three-aquifer system. (a) Cross-section: unconfined aquifer 1 with specific yield μ, two aquitards "
                     "and the well; (b) one aquitard column with equal and refined sublayers."),
    "fig02_bounds": ("Largest |s_M − s| t/(ε U_ij) in bins of ε/t: (a) pumped aquifer, (b) aquifers without the well; "
                     "dashed: proved constant 0.352, dotted: 1/(6e) = 0.0613."),
    "fig03_time_steps": ("Time-step constant c_τ: (a) against the number of steps for growth factors f (dotted: n → ∞); "
                         "(b) against n_e for random step sequences, with ln n_e − ψ(n_e)."),
    "fig04_rules": ("(a) Largest |L_ε| t/(ε U_ij) against t/t_c; (b) number of sublayers for tol = 1 %: required, rule "
                    "(29) with C = 0.0613 and with the proved C = 0.352, refined column (35)."),
    "fig05_verification": ("Verification against analytical solutions. (a) Drawdown at r = 30 m (lines: reference, "
                           "markers: code); (b) error in aquifer 2 at r = 10 m; (c) Theis and Hantush–Jacob with two "
                           "step sets (the 494-step set: 101 equal steps, then f = 1.02)."),
    "fig06_ten_fields": ("Ten trial and ten blind random fields. (a) Largest column error against M (grey: fields; "
                         "coloured: medians), local rule and refined column (tol 1 %); (b) sublayers needed per field; "
                         "(c), (d) blind set: column, time and total error in aquifer 2 with sign."),
    "fig07_example": ("Unconfined example, seed 4. (a) Aquifer-3 drawdown at point 1; (b) difference from the reference "
                      "E = 2s400 − s200; M = 3 and 10 with the reference steps (column error only); two runs "
                      "extrapolated: refined 1 % column, at the common output times; (c) aquitard water in the pumped "
                      "volume."),
    "fig08_no_storage": "Largest (s⁰ − s)/U_22 found against ΣS′/S_2, with ln(1 + ΣS′/S_2).",
    "figD1_beta": ("Approximate curve β_H(r/B) for tol = 1, 2, 5, 10 % (open markers: contours of the true largest "
                   "error); in 960 systems the true largest error at β_H is 1 to 1.57 tol."),
    "fig09_water_sources": ("Wide domain (10 km), S′_s = 4·10⁻⁴ 1/m. (a), (b) water-table drawdown with aquitard storage "
                            "and with no storage; (c) sources of the pumped water; (d) aquitard share with the rule "
                            "columns and steps and with 16 sublayers and coarse steps."),
    "fig10_threshold": ("Ratio of the times to reach a water-table drawdown threshold with and without aquitard storage, "
                        "and the delay, at two points, for three domains (tol 0.5 %, S′_s = 4·10⁻⁴ 1/m)."),
}


def answers(name, c_en):
    """16 answers (yes / no / n.a.) with evidence; copy of figures_refresh.answers with the widths 160 and 84 mm."""
    out = []
    cs = [c for c in (c_en,) if c and "missing" not in c]
    if len(cs) < 1:
        return None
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
            "q7_colours_le3, every_series_own_colour; three categorical colours + black")
        add("yes" if both(lambda c: c["q8_not_colour_alone"]) else "no", "q8_not_colour_alone (line style + marker)")
    else:
        for _ in range(3):
            add("n.a.", "no series (scheme)")
    if scheme:
        add("n.a.", "scheme: y coordinate")
    else:
        add("yes" if both(lambda c: c["q9_y_zero_or_log"]["ok"]) else "no", "q9_y_zero_or_log.ok")
    add("yes" if both(lambda c: c["q10_no_twin_y"]) else "no", "q10_no_twin_y")
    add("yes" if both(lambda c: c["q11_ok"]) else "no",
        "q11: smallest font " + ", ".join(f"{c['q11_font_min_pt']:g} pt" for c in cs) + "; "
        + "/".join(cs[0]["q11_font_families"]))
    if scheme:
        add("n.a.", "scheme frame")
    else:
        add("yes" if both(lambda c: c["q12_spines_off"]) else "no", "q12_spines_off")
    add("yes" if both(lambda c: c["q13_ok"]) else "no", "q13: " + (", ".join(cs[0]["q13_colormaps"]) or "no colour map"))
    pdf_ok = (FIG / f"{name}_en.pdf").exists()
    add("yes" if both(lambda c: c["dpi"] and round(c["dpi"]) >= 600) and pdf_ok else "no",
        "dpi " + ", ".join(f"{c['dpi']:.0f}" for c in cs) + ("; PDF present" if pdf_ok else "; PDF missing"))
    target = CM["width_mm_narrow"] if name.split("_")[0] in [n.split("_")[0] for n in CM["narrow"]] else CM["width_mm"]
    add("yes" if both(lambda c: target - 1.5 <= c["width_mm"] <= target + 0.5) else "no",
        "width " + ", ".join(f"{c['width_mm']:g} mm" for c in cs) + f" (drawn at {target} mm, white margin cut)")
    add("yes" if name in CAPTIONS else "no", "captions_final.md")
    return out


def write_checklist(allc, names):
    L = ["# Table of the 16 questions (final figures)", "",
         "Rule: a question that does not apply (\"n.a.\") is not counted as \"yes\"; with no \"no\" and no forbidden word or internal name "
         "found, the figure passes. The requirement of at least 14 \"yes\": \"yes\" + \"n.a.\" (questions 2–5 on statistics do not apply) "
         "count; automatic answers from `figures_checks_final.json`.", "",
         "| figure | " + " | ".join(str(i) for i in range(1, 17)) + " | yes | no | n.a. | passed | forbidden words | internal names | "
         "series per panel |",
         "| --- |" + " --- |" * 16 + " --- | --- | --- | --- | --- | --- | --- |"]
    detail, summary = [], {}
    for n in names:
        a = answers(n, allc.get(f"{n}_en"))
        if a is None:
            L.append(f"| {n} | " + " | ".join(["–"] * 16) + " | – | – | – | not drawn | – | – | – |")
            summary[n] = None
            continue
        yes, n_no, na = (sum(1 for x, _ in a if x == v) for v in ("yes", "no", "n.a."))
        bad = sorted(set(allc[f"{n}_en"]["internal_names_found"]))
        forb = sorted({w for (w, _) in allc[f"{n}_en"]["forbidden_words_found"]})
        ok = n_no == 0 and not bad and not forb
        ns = allc[f"{n}_en"]["max_series_per_panel"]
        L.append(f"| {n} | " + " | ".join(x for x, _ in a) + f" | {yes} | {n_no} | {na} | {'yes' if ok else 'NO'} | "
                 f"{', '.join(forb) or chr(8211)} | {', '.join(bad) or chr(8211)} | {ns} |")
        summary[n] = {"yes": yes, "no": n_no, "na": na, "passed": ok}
        detail += [f"### {n}", ""] + [f"{i + 1}. {FR.QUESTIONS[i]}: **{x}** — {e}" for i, (x, e) in enumerate(a)] + [""]
    L += ["", "## Evidence", ""] + detail
    (FIG / "figures_checklist_final.md").write_text("\n".join(L), encoding="utf-8")
    cap = ["# Figure captions (final figures)", ""]
    for n in names:
        cap += [f"## {n}", "", CAPTIONS[n], ""]
    (FIG / "captions_final.md").write_text("\n".join(cap), encoding="utf-8")
    return summary


def draw(n, lang):
    USED.clear()
    plt.close("all")
    return FIGS[n](lang)


def main():
    only = None
    if "--only" in sys.argv:
        only = sys.argv[sys.argv.index("--only") + 1].split(",")
    names = [n for n in FIGS if only is None or n in only]
    path = FIG / "figures_checks_final.json"
    allc = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    t0 = time.time()
    for n in names:
        allc[f"{n}_en"] = draw(n, "en")
        print(f"{n}_en: ok", flush=True)
    second = {}
    for n in names:
        h = sha(FIG / f"{n}_en.png")
        draw(n, "en")
        second[f"{n}_en"] = sha(FIG / f"{n}_en.png") == h
    allc.setdefault("_check_second_drawing", {}).update(second)
    allc["_second_drawing_all_identical"] = all(v for k, v in allc["_check_second_drawing"].items())
    allc["_checklist_summary"] = write_checklist(allc, [n for n in FIGS if f"{n}_en" in allc])
    allc["_script_sha256"] = sha(__file__)
    allc["_config_sha256"] = sha(FCFG_PATH)
    allc["_drawn"] = time.strftime("%Y-%m-%d %H:%M:%S")
    allc["_seconds"] = round(time.time() - t0, 1)
    path.write_text(json.dumps(X.jsonable(allc), indent=1, ensure_ascii=False), encoding="utf-8")
    print("second drawing identical:", allc["_second_drawing_all_identical"])
    print("checklist:", allc["_checklist_summary"])


if __name__ == "__main__":
    main()
