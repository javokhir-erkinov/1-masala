"""Colour check corrected and figures 5 and 6 drawn again (configs/check_final.json "figures").

A thin copy of experiments/check/figures_check.py: that module (and through it figures_closing.py) is imported and its
functions are called; only the following is changed, in memory:

colour check
  * an open or white marker (markerfacecolor 'none' or white) takes the colour of markeredgecolor (the old check read
    'none' as #000000);
  * a companion line (gid 'series_mark' or 'contour', label starting with '_') belongs to the series line drawn just
    before it: in fig05 (a) the reference line '_ref' and the code markers '_code' of one aquifer are one series, in
    figD1 the approximation line and the open markers of the exact solution of the same tol are one series; the series
    are then compared with each other;
  * in a legend, a marker-only entry with an open marker of the same colour and the same marker as a line entry is the
    companion of that line (figD1: 'exact solution'), not a second series;
  * new rule: a series with the same name (the label up to its first comma) in two panels of one figure has the same
    colour and the same marker;
  * self-test: a temporary figure with two series of the same colour on purpose, three cases (filled marker, open
    marker, line), plus a control with distinct colours and one case of the same-name rule.
  A real repeated colour is listed; the figure is not changed.

fig05, fig06 (drawn again into results/figures)
  * legends: handlelength 3.0; a dash-dot line keeps its dash-dot pattern in the legend: the pattern is shifted so that
    a dot is seen on both sides of the marker;
  * fig06 (b): 'local numbers' and 'refined column' get the colour and the marker of the same series in (a); the rule
    at the largest t_c gets a colour used in neither (a) nor (b); (c), (d) keep the same y range of the check stage;
  * data, size and axes unchanged (checked against the drawing without these changes).

Run: python experiments/check/figures_check_colours.py
"""
import json
import sys
import time
from contextlib import contextmanager
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "check"))
import figures_check as FK  # noqa: E402  (the check stage)
FC = FK.FC
FF = FC.FF
import matplotlib.colors as mcolors  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

KCFG = json.loads((ROOT / "configs" / "check_final.json").read_text(encoding="utf-8"))["figures"]
OUT = ROOT / "results" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FC.FIG = OUT
REDRAW = list(KCFG["redrawn"])
HANDLELENGTH = 3.0
RULE_COLOUR = "#CC79A7"                 # Okabe-Ito, used in neither panel (a) nor panel (b) of fig06
DASHDOT = [6.4, 1.6, 1.0, 1.6]          # matplotlib '-.' pattern, in units of the line width
WHITE = {"#FFFFFF"}


# ------------------------------------------------------------------ colours of drawn lines and legend handles
def _hex(c):
    try:
        return mcolors.to_hex(c, keep_alpha=False).upper()
    except (ValueError, TypeError):
        return None


def _is_open(mfc):
    if mfc is None:
        return False
    if isinstance(mfc, str) and mfc.lower() == "none":
        return True
    rgba = mcolors.to_rgba(mfc)
    return rgba[3] == 0 or _hex(mfc) in WHITE


def _has_line(ln):
    return ln.get_linestyle() not in ("None", "none", "", " ")


def line_style(ln):
    """(colour, marker, open) of a Line2D: line colour if a line is drawn, else the marker colour; an open or white
    marker takes markeredgecolor."""
    mk = ln.get_marker()
    mk = None if mk in (None, "", "None", "none", " ") else str(mk)
    opn = mk is not None and _is_open(ln.get_markerfacecolor())
    if _has_line(ln):
        col = _hex(ln.get_color())
    elif mk is None:
        col = _hex(ln.get_color())
    elif opn:
        col = _hex(ln.get_markeredgecolor())
    else:
        col = _hex(ln.get_markerfacecolor())
    return col, mk, opn


def _handle_style(h):
    if isinstance(h, Line2D):
        col, mk, opn = line_style(h)
        return col, mk, opn, _has_line(h)
    if isinstance(h, Patch):
        return _hex(h.get_facecolor()), None, False, False
    if hasattr(h, "get_facecolor"):
        fc = h.get_facecolor()
        if len(fc):
            return _hex(fc[0]), None, False, False
    if hasattr(h, "get_color"):
        return _hex(h.get_color()), None, False, False
    return None, None, False, False


def panel_series(ax):
    """Series of one panel: a series line, with its companions (gid 'series_mark' or 'contour', label '_...') that
    follow it. A base line labelled '_ref' takes the name of the registered series of the same rank."""
    reg = [s[0] for s in getattr(ax, "q1_series", [])]
    out, nbase = [], 0
    for ln in ax.get_lines():
        gid, lab = ln.get_gid() or "", ln.get_label()
        if not ln.get_visible():
            continue
        companion = gid in ("series_mark", "contour") and lab.startswith("_")
        if companion:
            if out:
                out[-1]["parts"].append(line_style(ln))
            continue
        if not gid.startswith("series"):
            continue
        if lab.startswith("_"):
            name = reg[nbase] if nbase < len(reg) else lab
        else:
            name = lab
        nbase += 1
        if out and out[-1]["name"] == name:          # one series drawn in pieces
            out[-1]["parts"].append(line_style(ln))
            continue
        out.append({"name": name, "parts": [line_style(ln)]})
    for s in out:
        cols = {p[0] for p in s["parts"]}
        s["colour"] = s["parts"][0][0]
        s["marker"] = next((p[1] for p in s["parts"] if p[1]), None)
        s["parts_same_colour"] = len(cols) == 1
    return out


def base_name(label):
    return label.split(",")[0].strip().lower()


def colour_check(fig, exception=False):
    """Same-colour pairs of series within a panel and within a legend, colour mismatch inside a series (line and its
    companion), and the same-name rule between panels."""
    panels, legends, names = [], [], {}
    for i, ax in enumerate(fig.axes):
        if not ax.axison:
            continue
        ser = panel_series(ax)
        pairs = [[a["name"], b["name"], a["colour"]] for a, b in combinations(ser, 2) if a["colour"] == b["colour"]]
        inside = [s["name"] for s in ser if not s["parts_same_colour"]]
        panels.append({"panel": i, "entries": [[s["name"], s["colour"], s["marker"], len(s["parts"])] for s in ser],
                       "same_colour_pairs": pairs, "series_with_two_colours": inside})
        for s in ser:
            names.setdefault(base_name(s["name"]), []).append((i, s["name"], s["colour"], s["marker"]))
    lgs = [(f"axes {i}", ax.get_legend()) for i, ax in enumerate(fig.axes) if ax.get_legend() is not None]
    lgs += [(f"figure {k}", lg) for k, lg in enumerate(fig.legends)]
    for where, lg in lgs:
        hs = getattr(lg, "legend_handles", None) or getattr(lg, "legendHandles", [])
        labs = [t.get_text() for t in lg.get_texts()]
        ent = []
        for lab, h in zip(labs, hs):
            col, mk, opn, has_line = _handle_style(h)
            if col is not None and col != "#BDBDBD":    # light grey lines of single fields are not a series colour
                ent.append({"name": lab, "colour": col, "marker": mk, "open": opn, "line": has_line})
        comp = []
        for e in ent:                                   # open-marker companion of a line entry
            if not e["line"] and e["open"] and any(o is not e and o["line"] and o["colour"] == e["colour"]
                                                   and o["marker"] == e["marker"] for o in ent):
                comp.append(e["name"])
        main = [e for e in ent if e["name"] not in comp]
        pairs = [[a["name"], b["name"], a["colour"]] for a, b in combinations(main, 2) if a["colour"] == b["colour"]]
        legends.append({"legend": where, "entries": [[e["name"], e["colour"], e["marker"]] for e in ent],
                        "companions": comp, "same_colour_pairs": pairs})
    same_name = []
    for nm, occ in names.items():
        pans = {o[0] for o in occ}
        if len(pans) > 1 and len({(o[2], o[3]) for o in occ}) > 1:
            same_name.append({"name": nm, "occurrences": [list(o) for o in occ]})
    ok = (all(not p["same_colour_pairs"] and not p["series_with_two_colours"] for p in panels)
          and all(not g["same_colour_pairs"] for g in legends))
    return {"panels": panels, "legends": legends, "same_colour_ok": ok, "same_name_mismatch": same_name,
            "same_name_ok": not same_name, "ok": ok and not same_name, "exception": exception}


# ------------------------------------------------------------------ self-test
def self_test():
    """Two series of the same colour on purpose: filled marker, open marker, line; a control with distinct colours;
    one same-name case. Every planted case must be found in the panel and in the legend; the control must pass."""
    res = {}
    cases = {
        "filled_marker": [dict(ls="none", marker="o", color="#0072B2"), dict(ls="none", marker="s", color="#0072B2")],
        "open_marker": [dict(ls="none", marker="o", color="#0072B2", mfc="none"),
                        dict(ls="none", marker="s", color="#0072B2", mfc="white")],
        "line": [dict(ls="-", marker="o", color="#009E73"), dict(ls="--", marker="s", color="#009E73")],
        "control_distinct": [dict(ls="none", marker="o", color="#0072B2", mfc="none"),
                             dict(ls="none", marker="s", color="#D55E00", mfc="none"),
                             dict(ls="none", marker="^", color="#000000"), dict(ls="-", marker="D", color="#009E73")],
    }
    for name, sts in cases.items():
        fig, ax = plt.subplots(figsize=(3, 2))
        for k, st in enumerate(sts):
            ax.plot([1, 2, 3], [k, k + 1, k + 2], label=f"series {k + 1}", gid="series", **st)
        ax.legend()
        fig.canvas.draw()
        cc = colour_check(fig)
        found_panel = bool(cc["panels"][0]["same_colour_pairs"])
        found_legend = bool(cc["legends"][0]["same_colour_pairs"])
        planted = not name.startswith("control")
        res[name] = {"planted": planted, "found_in_panel": found_panel, "found_in_legend": found_legend,
                     "passed": (found_panel and found_legend) if planted else not (found_panel or found_legend),
                     "old_check_found": bool(FK.colour_check(fig)["panels"][0]["same_colour_pairs"]
                                             or FK.colour_check(fig)["legends"][0]["same_colour_pairs"])}
        plt.close(fig)
    fig, (a, b) = plt.subplots(1, 2, figsize=(4, 2))
    a.plot([1, 2], [1, 2], color="#0072B2", marker="o", label="local numbers, 1 %", gid="series")
    b.plot([1, 2], [1, 2], color="#009E73", marker="^", label="local numbers, mean", gid="series")
    fig.canvas.draw()
    cc = colour_check(fig)
    res["same_name"] = {"planted": True, "found": bool(cc["same_name_mismatch"]), "passed": bool(cc["same_name_mismatch"])}
    plt.close(fig)
    res["passed"] = all(v["passed"] for v in res.values() if isinstance(v, dict))
    return res


# ------------------------------------------------------------------ longer legend lines, dash-dot visible
def _dashdot_offset(lw):
    """Offset (in units of the line width) that puts the dot of '-.' at a quarter of the legend line: a dot is then
    seen on both sides of the centre marker."""
    length_pt = HANDLELENGTH * FF.FS
    period = sum(DASHDOT)
    dot_centre = DASHDOT[0] + DASHDOT[1] + DASHDOT[2] / 2
    return (dot_centre - length_pt / 4 / lw) % period


_handles0, _legend0, _relegend0 = FF.handles, FF.legend, FC.relegend


def handles_long(ax):
    hs = _handles0(ax)
    for h in hs:
        if h.get_linestyle() == "-.":
            h.set_linestyle((_dashdot_offset(h.get_linewidth()), DASHDOT))
    return hs


def legend_long(ax, loc="best", ncol=1, **kw):
    hs = FF.handles(ax)
    if hs:
        ax.legend(handles=hs, loc=loc, ncol=ncol, fontsize=FF.FS, handlelength=HANDLELENGTH, frameon=False, **kw)


def relegend_long(ax, loc, ncol=1, extra=(), **kw):
    lg = ax.get_legend()
    if lg is not None:
        lg.remove()
    ax.legend(handles=FF.handles(ax) + list(extra), loc=loc, ncol=ncol, fontsize=FC.FS, handlelength=HANDLELENGTH,
              frameon=False, **kw)


@contextmanager
def long_legends():
    FF.handles, FF.legend, FC.relegend = handles_long, legend_long, relegend_long
    try:
        yield
    finally:
        FF.handles, FF.legend, FC.relegend = _handles0, _legend0, _relegend0


# ------------------------------------------------------------------ fig05, fig06
_fig05_22 = FC.FIGS["fig05_verification"]
_fig06_22 = FC.FIGS["fig06_ten_fields"]           # the check stage, copy: (c), (d) with the same y range


def fig05_verification(lang):
    with long_legends():
        return _fig05_22(lang)


def _restyle(ax, label, colour=None, marker=None):
    for ln in ax.get_lines():
        if ln.get_label() == label:
            if colour is not None:
                ln.set_color(colour)
            if marker is not None:
                ln.set_marker(marker)
    ax.q1_series = [(lab, colour if (lab == label and colour) else c, ls,
                     marker if (lab == label and marker) else m) for (lab, c, ls, m) in ax.q1_series]


def fig06_ten_fields(lang):
    with long_legends():
        fig, note, extra = _fig06_22(lang)
        a, b = fig.axes[:2]
        sa, sb = a.q1_series, b.q1_series
        assert base_name(sa[2][0]) == base_name(sb[1][0]) and base_name(sa[3][0]) == base_name(sb[2][0]), (sa, sb)
        for ia, ib in ((2, 1), (3, 2)):            # local numbers, refined column: colour and marker of (a)
            _restyle(b, sb[ib][0], colour=sa[ia][1], marker=sa[ia][3])
        used = {s[1].upper() for s in a.q1_series} | {s[1].upper() for s in b.q1_series[:3]}
        assert RULE_COLOUR.upper() not in used and RULE_COLOUR in FK.OKABE_ITO, used
        _restyle(b, b.q1_series[3][0], colour=RULE_COLOUR)
        FC.relegend(b, "upper left")
    return fig, note, extra


FC.FIGS["fig05_verification"] = fig05_verification
FC.FIGS["fig06_ten_fields"] = fig06_ten_fields
for _n in REDRAW:
    FC.CHANGES[_n] = list(FC.CHANGES.get(_n, [])) + [
        f"the final-check stage: legend lines {HANDLELENGTH:g} font sizes long; a dash-dot line keeps its dash-dot pattern in "
        "the legend (pattern shifted so that a dot shows on both sides of the marker)"]
FC.CHANGES["fig06_ten_fields"] = FC.CHANGES["fig06_ten_fields"] + [
    "the final-check stage: (b) 'local numbers' and 'refined column' in the colour and marker of the same series in (a); "
    f"(b) 'rule with the largest t_c' in {RULE_COLOUR} (used in neither (a) nor (b))"]

_save0 = FK._save                                   # figures_closing.save (16 questions, files, sources)


def save(fig, name, lang, note, extra, used):
    cc = colour_check(fig)
    check = _save0(fig, name, lang, note, extra, used)
    check["colour_pairs"] = cc
    check["every_series_own_colour_old"] = check["every_series_own_colour"]
    check["every_series_own_colour"] = bool(check["every_series_own_colour"] and cc["same_colour_ok"])
    mp = OUT / f"{name}_{lang}_sources.json"
    man = json.loads(mp.read_text(encoding="utf-8"))
    man["script_chain"] = [{"file": FC.X.rel(p), "sha256": FC.sha(p)} for p in (__file__, FK.__file__, FC.__file__)]
    man["config_check_final"] = "configs/check_final.json"
    man["config_check_final_sha256"] = FC.sha(ROOT / "configs" / "check_final.json")
    mp.write_text(json.dumps(FC.X.jsonable(man), indent=1, ensure_ascii=False), encoding="utf-8")
    return check


FC.save = save


# ------------------------------------------------------------------ data, size and axes against the check stage
def geometry(fig):
    out = []
    for ax in fig.axes:
        if not ax.axison:
            continue
        out.append({"xlim": [float(v) for v in ax.get_xlim()], "ylim": [float(v) for v in ax.get_ylim()],
                    "xscale": ax.get_xscale(), "yscale": ax.get_yscale(), "xlabel": ax.get_xlabel(),
                    "ylabel": ax.get_ylabel(),
                    "data": [[ln.get_label(), np.asarray(ln.get_xdata(), float).tolist(),
                              np.asarray(ln.get_ydata(), float).tolist()] for ln in ax.get_lines()]})
    return {"size_in": [float(v) for v in fig.get_size_inches()], "axes": out}


def unchanged_against_22(name):
    """Build the figure with the check-stage functions and with the new ones; compare size, limits, scales, labels and
    every drawn x/y array."""
    new_f, old_f = FC.FIGS[name], {"fig05_verification": _fig05_22, "fig06_ten_fields": _fig06_22}[name]
    res = {}
    for lang in ("en",):
        FC.FIGS[name] = old_f
        g_old = geometry(FC.build(name, lang)[0])
        plt.close("all")
        FC.FIGS[name] = new_f
        g_new = geometry(FC.build(name, lang)[0])
        plt.close("all")
        res[lang] = g_old == g_new
    FC.FIGS[name] = new_f
    return res


def check_all():
    out = {}
    for name in FC.FIGS:
        for lang in ("en",):
            fig = FC.build(name, lang)[0]
            out[f"{name}_{lang}"] = colour_check(fig, exception=False)
            plt.close(fig)
    return out


def main():
    t0 = time.time()
    st = self_test()
    print("self-test:", st["passed"], {k: v["passed"] for k, v in st.items() if isinstance(v, dict)})
    allc = {}
    for n in REDRAW:
        r = FC.draw(n)
        for lang in ("en",):
            allc[f"{n}_{lang}"] = r[lang]
    first = {f"{n}_{lang}": FC.sha(OUT / f"{n}_{lang}.png") for n in REDRAW for lang in ("en",)}
    first_pdf = {f"{n}_{lang}": FC.sha(OUT / f"{n}_{lang}.pdf") for n in REDRAW for lang in ("en",)}
    for n in REDRAW:
        FC.draw(n)
    second = {k: FC.sha(OUT / f"{k}.png") == v for k, v in first.items()}
    second_pdf = {k: FC.sha(OUT / f"{k}.pdf") == v for k, v in first_pdf.items()}
    allc["_check_second_drawing"] = second
    allc["_second_drawing_all_identical"] = all(second.values())
    summary = FC.write_checklist(allc, REDRAW)
    for a, b in (("figures_checklist_closing.md", "figures_checklist_colours.md"),
                 ("captions_closing.md", "captions_colours.md")):
        p = OUT / a
        txt = p.read_text(encoding="utf-8").replace("figures of the article", "figures 5 and 6")
        (OUT / b).write_text(txt, encoding="utf-8")
        p.unlink()
    same = {n: unchanged_against_22(n) for n in REDRAW}
    csv_same = {}
    for n in REDRAW:
        old = ROOT / "results" / ("check" if n == "fig06_ten_fields" else "closing") / "fig" / f"{n}_data.csv"
        csv_same[n] = {"against": FC.X.rel(old), "identical": old.read_bytes() == (OUT / f"{n}_data.csv").read_bytes()}
    colours = check_all()
    bad = sorted(k for k, v in colours.items() if not v["same_colour_ok"])
    bad_name = sorted(k for k, v in colours.items() if not v["same_name_ok"])
    old22 = json.loads((ROOT / "results" / "check" / "fig" / "figures_check.json").read_text(encoding="utf-8"))
    res = {"script": "experiments/check/figures_check_colours.py", "config": KCFG, "redrawn": REDRAW,
           "handlelength": HANDLELENGTH, "dashdot_offset_units": _dashdot_offset(1.2), "rule_colour_fig06": RULE_COLOUR,
           "self_test": st, "checks": allc, "checklist_summary": summary,
           "second_drawing_pdf_identical": second_pdf,
           "data_size_axes_unchanged_against_22": same, "data_csv_identical": csv_same,
           "colour_check_all": colours, "colour_check_failed": bad, "same_name_failed": bad_name,
           "colour_check_failed_22": old22["colour_check_failed"],
           "fig07_q7_22": "no (four colours; kept, the final-check stage, section 4.1)",
           "L62": {"figures_with_same_colour_series": len({k.rsplit('_', 1)[0] for k in bad}),
                   "figures_with_same_name_mismatch": len({k.rsplit('_', 1)[0] for k in bad_name}),
                   "self_test_cases_found": sum(1 for k in ("filled_marker", "open_marker", "line")
                                                if st[k]["passed"]),
                   "second_drawing_identical": allc["_second_drawing_all_identical"],
                   "passed": (not bad and st["passed"] and allc["_second_drawing_all_identical"])},
           "seconds": round(time.time() - t0, 1)}
    (OUT / "figures_check_colours.json").write_text(json.dumps(FC.X.jsonable(res), indent=1, ensure_ascii=False),
                                              encoding="utf-8")
    print("second drawing identical:", res["L62"]["second_drawing_identical"], second_pdf)
    print("unchanged against 22:", same, {k: v["identical"] for k, v in csv_same.items()})
    print("colour check failed:", bad, "same name failed:", bad_name)
    print("checklist:", {k: (v["passed"], v["yes_plus_na"]) for k, v in summary.items()})
    print("L62:", res["L62"])


if __name__ == "__main__":
    main()
