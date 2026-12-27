"""Figures 6 and 7 corrected, the check stage, section 4 (configs/check.json "figures").

A thin copy of experiments/closing/figures_closing.py: that module is imported and its functions are called; only
two things are changed in memory:
  fig07: 'rules, 1 % + 1 %' had the colour of the reference (#000000) and gets an Okabe-Ito colour not used in
         fig07 (#E69F00); line style and marker are kept;
  fig06: panels (c) and (d) get the same y range.
The colour check is corrected: within every panel and within every legend no two entries may have the same colour
(pairwise, from the drawn lines and the legend handles). It is run on all eleven figures; figD1
keeps its exception (configs/check.json). Only fig06 and fig07 are drawn again (PNG 600 dpi, PDF,
*_sources.json, 16-question table), twice, into results/check/fig.

Run: python experiments/check/figures_check.py
"""
import json
import sys
import time
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments" / "closing"))
import figures_closing as FC  # noqa: E402  (the closing stage)
import matplotlib.colors as mcolors  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

KCFG = json.loads((ROOT / "configs" / "check.json").read_text(encoding="utf-8"))
OUT = ROOT / "results" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FC.FIG = OUT
REDRAW = ["fig06_ten_fields", "fig07_example"]
EXCEPTION = "figD1_beta"
OKABE_ITO = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#000000"]
RULE_1_1_COLOUR = "#E69F00"

# ------------------------------------------------------------------ fig07: colour of 'rules, 1 % + 1 %'
_c, _ls, _m, _ms = FC.ST7["rule_1_1"]
FC.ST7["rule_1_1"] = (RULE_1_1_COLOUR, _ls, _m, _ms)
_used7 = {v[0].upper() for k, v in FC.ST7.items() if k != "rule_1_1"}
assert RULE_1_1_COLOUR.upper() not in _used7 and RULE_1_1_COLOUR in OKABE_ITO


# ------------------------------------------------------------------ fig06: the same y range in (c) and (d)
_fig06 = FC.FIGS["fig06_ten_fields"]


def fig06_ten_fields(lang):
    fig, note, extra = _fig06(lang)
    c, d = fig.axes[2:4]
    lo = min(c.get_ylim()[0], d.get_ylim()[0])
    hi = max(c.get_ylim()[1], d.get_ylim()[1])
    for ax in (c, d):
        ax.set_ylim(lo, hi)
    return fig, note, extra


FC.FIGS["fig06_ten_fields"] = fig06_ten_fields
FC.CHANGES["fig06_ten_fields"] = list(FC.CHANGES.get("fig06_ten_fields", [])) + [
    "the check stage: panels (c) and (d) with the same y range"]
FC.CHANGES["fig07_example"] = list(FC.CHANGES.get("fig07_example", [])) + [
    f"the check stage: 'rules, 1 % + 1 %' in {RULE_1_1_COLOUR} (was #000000, the colour of the reference); line style "
    "and marker unchanged"]


# ------------------------------------------------------------------ colour check, pairwise
def _hex(c):
    try:
        return mcolors.to_hex(c, keep_alpha=False).upper()
    except (ValueError, TypeError):
        return None


def _handle_colour(h):
    if isinstance(h, Line2D):
        if h.get_linestyle() in ("None", "none", "", " "):
            return _hex(h.get_markerfacecolor()) or _hex(h.get_color())
        return _hex(h.get_color())
    if isinstance(h, Patch):
        return _hex(h.get_facecolor())
    if hasattr(h, "get_facecolor"):
        fc = h.get_facecolor()
        if len(fc):
            return _hex(fc[0])
    if hasattr(h, "get_color"):
        return _hex(h.get_color())
    return None


def colour_check(fig):
    """Pairs of entries with the same colour within a panel (series lines) and within a legend (handles)."""
    panels, legends = [], []
    for i, ax in enumerate(fig.axes):
        if not ax.axison:
            continue
        ent = [(ln.get_label(), _hex(ln.get_color())) for ln in ax.get_lines()
               if (ln.get_gid() or "").startswith("series") and ln.get_visible()]
        seen = {}
        for lab, col in ent:                       # one entry per label (a series may be drawn in pieces)
            seen.setdefault(lab, col)
        pairs = [[a, b, ca] for (a, ca), (b, cb) in combinations(seen.items(), 2) if ca == cb]
        panels.append({"panel": i, "entries": [[k, v] for k, v in seen.items()], "same_colour_pairs": pairs})
    lgs = [(f"axes {i}", ax.get_legend()) for i, ax in enumerate(fig.axes) if ax.get_legend() is not None]
    lgs += [(f"figure {k}", lg) for k, lg in enumerate(fig.legends)]
    for where, lg in lgs:
        hs = getattr(lg, "legend_handles", None) or getattr(lg, "legendHandles", [])
        labs = [t.get_text() for t in lg.get_texts()]
        ent = []
        for lab, h in zip(labs, hs):
            col = _handle_colour(h)
            if col is not None and col != "#BDBDBD":    # light grey lines of single fields are not a series colour
                ent.append((lab, col))
        pairs = [[a, b, ca] for (a, ca), (b, cb) in combinations(ent, 2) if ca == cb]
        legends.append({"legend": where, "entries": [list(e) for e in ent], "same_colour_pairs": pairs})
    ok = all(not p["same_colour_pairs"] for p in panels) and all(not g["same_colour_pairs"] for g in legends)
    return {"panels": panels, "legends": legends, "ok": ok}


_save = FC.save


def save(fig, name, lang, note, extra, used):
    cc = colour_check(fig)
    check = _save(fig, name, lang, note, extra, used)
    check["colour_pairs"] = cc
    check["every_series_own_colour_old"] = check["every_series_own_colour"]
    check["every_series_own_colour"] = bool(check["every_series_own_colour"] and (cc["ok"] or name == EXCEPTION))
    return check


FC.save = save


def check_all():
    """The corrected colour check on all eleven figures (figures built, not saved)."""
    out = {}
    for name in FC.FIGS:
        for lang in ("en",):
            fig = FC.build(name, lang)[0]
            cc = colour_check(fig)
            cc["exception"] = name == EXCEPTION
            out[f"{name}_{lang}"] = cc
            FC.plt.close(fig)
    return out


def main():
    t0 = time.time()
    allc = {}
    for n in REDRAW:
        r = FC.draw(n)
        for lang in ("en",):
            allc[f"{n}_{lang}"] = r[lang]
    first = {f"{n}_{lang}": FC.sha(OUT / f"{n}_{lang}.png") for n in REDRAW for lang in ("en",)}
    for n in REDRAW:
        FC.draw(n)
    second = {k: FC.sha(OUT / f"{k}.png") == v for k, v in first.items()}
    allc["_check_second_drawing"] = second
    allc["_second_drawing_all_identical"] = all(second.values())
    summary = FC.write_checklist(allc, REDRAW)
    for a, b in (("figures_checklist_closing.md", "figures_checklist_check.md"),
                 ("captions_closing.md", "captions_check.md")):
        p = OUT / a
        txt = p.read_text(encoding="utf-8").replace("figures of the article", "figures 6 and 7")
        (OUT / b).write_text(txt, encoding="utf-8")
        p.unlink()
    colours = check_all()
    bad = sorted(k for k, v in colours.items() if not v["ok"] and not v["exception"])
    exc = sorted(k for k, v in colours.items() if not v["ok"] and v["exception"])
    res = {"script": "experiments/check/figures_check.py", "redrawn": REDRAW, "rule_1_1_colour": RULE_1_1_COLOUR,
           "okabe_ito": OKABE_ITO, "fig07_colours_other_series": sorted(_used7),
           "checks": allc, "checklist_summary": summary, "colour_check_all": colours,
           "colour_check_failed": bad, "colour_check_failed_exception": exc,
           "L55": {"same_colour_pairs_outside_exception": len(bad), "second_drawing_identical":
                   allc["_second_drawing_all_identical"],
                   "passed": not bad and allc["_second_drawing_all_identical"]},
           "seconds": round(time.time() - t0, 1)}
    (OUT / "figures_check.json").write_text(json.dumps(FC.X.jsonable(res), indent=1, ensure_ascii=False),
                                            encoding="utf-8")
    print("second drawing identical:", res["L55"]["second_drawing_identical"])
    print("colour check failed:", bad, "exception:", exc)
    print("checklist:", {k: (v["passed"], v["yes_plus_na"]) for k, v in summary.items()})


if __name__ == "__main__":
    main()
