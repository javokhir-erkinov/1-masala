"""n3: search settings read from code and configs (configs/numbers.json n3_settings); no computation except (d).

(a) the bounds stage, case c: ranges of the second aquitard and of aquifer 3 (configs/bounds.json b3.ranges through
    experiments/bounds/core.CASE_PARAMS and RANGE_KEY), the aquifer of the well in cases b and c (core.build_case,
    core.sample); for case c the drawn wells of seed 15014 are counted (core.sample, the call of b3_suprema.run_case).
(b) the 660 systems of b5 part 5 (results/bounds/b5.json): counted by source.
(c) the criteria stage, A4 item 5 with condition: the counters not_admitted / no_valid_times of results/criteria/
    a4_bounded.json and the branch of a4_bounded.eval_cond that sets them; item 6, B9: the resolution rule and the
    unresolved counts of results/criteria/a4_b9_confirm40.json.
(d) 99 % quantile of the 960 ratios of A2.3 (results/criteria/a2_criterion.json part3.systems, raw values stored),
    tol = 1 and 5 %, with numpy.quantile (linear, as q95 in a2_criterion.py).
(e) MODFLOW 6 mf6io.pdf found on this computer: path, SHA-256, page of the CSUB option ndelaycells; the page text
    is in results/numbers/cache/mf6io_pdf_p083.txt (extracted with PyMuPDF, image beside it).
Usage: python experiments/numbers/n3_settings.py [--repro]
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ncommon as N  # noqa: E402
import numpy as np  # noqa: E402

ROOT = N.ROOT
sys.path.insert(0, str(ROOT / "experiments" / "bounds"))
import core as BC  # noqa: E402  (the bounds stage)

X = N.X
NAME = "n3_settings"
MF6IO = N.CACHE_DIR / "mf6io.pdf"                     # local copy (not in git) of docs/mf6io.pdf of mf6.8.2_win64.zip
MF6IO_SOURCE = "MODFLOW 6.8.2 distribution mf6.8.2_win64.zip, docs/mf6io.pdf"
MF6IO_TXT = N.CACHE_DIR / "mf6io_pdf_p083.txt"


def load(rel):
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


def item_a():
    b3 = BC.CFG["b3"]
    lo, hi = BC.case_box("c")
    names = BC.CASE_PARAMS["c"]
    ranges = {n: [float(10 ** a), float(10 ** b)] for n, a, b in zip(names, lo, hi)}
    _, well = BC.sample("c", b3["n_points_per_case"], np.random.default_rng(b3["seeds"]["c"]))
    counts = {str(k + 1): int(np.sum(well == k)) for k in range(3)}
    return {"case_c_ranges_all": ranges,
            "aquitard_2": {"r_over_B2_sq": ranges["r_over_B2_sq"], "Sp2_over_S2": ranges["Sp2_over_S2"],
                           "t_c2_over_t_c1": "random (S'_2/g_2 against S'_1/g_1, both sampled)"},
            "aquifer_3": {"S3_over_S2": ranges["S3_over_S2"], "T3_over_T2": ranges["T3_over_T2"]},
            "range_keys_shared": {n: BC.RANGE_KEY[n] for n in names},
            "case_b_well": "aquifer 2 of 2 (core.build_case: j = 1, aquifer 1 above the aquitard)",
            "case_c_well": "drawn uniformly from aquifers 1, 2, 3 (core.sample: rng.integers(0, 3))",
            "case_c_well_counts_seed_15014": counts, "case_c_n_points": b3["n_points_per_case"],
            "outer_faces": "closed in b and c (configs/bounds.json b3.cases)",
            "case_descriptions": b3["cases"],
            "table_C1": "the article text with the table of the parameter ranges was not found on this computer (searched *.tex, *.md, *.txt "
                        "in the article folders of this computer and two earlier "
                        "drafts); the comparison is left to the author"}


def item_b():
    p5 = load("results/bounds/b5.json")["results"]["part5"]
    rows = p5["rows"]
    by = {}
    for r in rows:
        by[r["src"]] = by.get(r["src"], 0) + 1
    pilot = sum(v for k, v in by.items() if k.startswith("pilot"))
    n_tmin = len(BC.CFG["b5"]["part5"]["pilot_t_min_over_tc"])
    return {"n_rows": len(rows), "by_source": by, "pilot_rows": pilot, "pilot_t_min_values": n_tmin,
            "pilot_systems": pilot // n_tmin, "random": by.get("random", 0),
            "pilot_cells_config": BC.CFG["b5"]["part5"]["pilot_cells"],
            "is_40_x_4_plus_500": bool(pilot == 40 * n_tmin and by.get("random") == 500 and len(rows) == 660)}


def item_c():
    i5 = load("results/criteria/a4_bounded.json")["results"]["item5"]
    cond = {k.split("|")[0]: {"evaluations": v["evaluations"], "not_admitted": v["not_admitted"],
                              "no_valid_times": v["no_valid_times"]}
            for k, v in i5.items() if k.endswith("|conditional")}
    unc = {k.split("|")[0]: {"not_admitted": v["not_admitted"], "no_valid_times": v["no_valid_times"]}
           for k, v in i5.items() if k.endswith("|unconditional")}
    b9 = load("results/criteria/a4_b9_confirm40.json")["results"]
    return {"item5_conditional": cond, "item5_unconditional": unc,
            "item5_not_admitted_rule": "a4_bounded.eval_cond: t_min = bounded.t_at_boundary_effect(sys, dom, x0, "
                                       "0.005, 1e-4 t_s, 100 t_s/sigma0) returns None, i.e. the boundary effect at "
                                       "the well never reaches 0.5 % U inside [1e-4 t_s, 100 t_s/sigma0]; the system "
                                       "is not admitted (value -inf, counted in not_admitted)",
            "item5_no_valid_times_rule": "admitted, but eps/t < 1e-5 (bounded.EPS_T_MIN) at all of the 9 times "
                                         "t_min ... 10 t_min",
            "item6_B9_rule": b9["resolution_rule"] + " (24 and 28 Talbot nodes, double); unresolved points above "
                                                     "the largest resolved value recomputed in 40 digits",
            "item6_B9_unresolved": {k: {"n_points": v["n_points"], "n_unresolved": v["n_unresolved"],
                                        "n_points_40": v["n_points_40"]} for k, v in b9["summary"].items()}}


def item_d():
    p3 = load("results/criteria/a2_criterion.json")["results"]["part3"]
    out = {}
    for tk in ("0.01", "0.05"):
        rr = np.array([x["tol"][tk]["ratio"] for x in p3["systems"] if x["tol"][tk].get("ratio") is not None])
        out[tk] = {"n": int(len(rr)), "q99": float(np.quantile(rr, 0.99)), "q95": float(np.quantile(rr, 0.95)),
                   "q95_stored": p3["summary"][tk]["q95"], "max": float(rr.max()),
                   "n_above_q99": int(np.sum(rr > np.quantile(rr, 0.99)))}
    return {"source": "raw ratios stored in the JSON (not recomputed)", "tol": out}


def item_e():
    if not MF6IO.exists():
        return {"found": False, "note": "mf6io.pdf not found"}
    txt = MF6IO_TXT.read_text(encoding="utf-8") if MF6IO_TXT.exists() else ""
    i = txt.find("ndelaycells")
    return {"found": True, "path": X.rel(MF6IO), "source": MF6IO_SOURCE, "sha256": X.sha256(MF6IO), "mf6_version": "6.8.2",
            "pdf_page": 83, "printed_page": 65, "section": "Groundwater Flow (GWF) Model Input, CSUB, options block",
            "quote": " ".join(txt[i:i + 120].split()) if i >= 0 else None, "default_cells": 19,
            "page_text_file": X.rel(MF6IO_TXT), "page_image_file": X.rel(N.CACHE_DIR / "mf6io_pdf_p083.png"),
            "other_page_with_ndelaycells": "PDF page 82 (the option list of the block)"}


def main(repro=False):
    run = N.Run(__file__, NAME, extra=[Path(BC.__file__), ROOT / "configs" / "bounds.json"], repro=repro)
    res = {"a": item_a(), "b": item_b(), "c": item_c(), "d": item_d(), "e": item_e()}
    run.log(f"a: case c wells {res['a']['case_c_well_counts_seed_15014']}; b: 40 x 4 + 500 = 660 "
            f"{res['b']['is_40_x_4_plus_500']}; d: q99 {res['d']['tol']['0.01']['q99']:.5f} (1 %), "
            f"{res['d']['tol']['0.05']['q99']:.5f} (5 %); e: {res['e'].get('default_cells')}")
    run.save(res, workers_used=1)


if __name__ == "__main__":
    main(repro="--repro" in sys.argv)
