"""Tests of the recomputation stage (experiments/refresh, configs/refresh.json).

(a) fields, wells and boundaries of the config equal the arrays and constants of t5, t6, t12 and t15;
(b) with the old setting (M = 16; first step 0.02, f = 1.12, tau_max = 2) the stored numbers of t6 and t12 are
    reproduced to 1e-9 (relative); the old-setting runs are those of results/refresh/e1_thick.json ("old",
    "old_none"); skipped if that file is missing;
(c) steps() ends exactly at the output times, n_e is written at every output time and equals n0 at t_min;
(d) the two coarse stages of the v4 manufactured solution give an order >= 1.8;
(e) refined(1) is the base example; refined(2) keeps the block values, the total well rates and the x of the two
    fixed-head columns.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments" / "refresh"))
import common as C  # noqa: E402

TOL = 1e-9


def src(name):
    return (ROOT / "experiments" / name).read_text(encoding="utf-8")


def flist(s):
    return [float(x) for x in s.strip("[]").split(",")]


def rel(a, b):
    return abs(a - b) / abs(b)


def base_dict_text(s):
    k = s.index("base = dict(")
    return s[k:s.index(")", s.index("hD=", k)) + 1]


# ------------------------------------------------------------------ (a)
@pytest.mark.parametrize("script", ["t6_thick_aquitard.py", "t12_water_table_delay.py", "t15_boundary_sensitivity.py"])
def test_a_thick_constants_equal_old_scripts(script):
    s = src(script)
    m = re.search(r"Kv0 = (\[[^\]]*\]); bq = (\[[^\]]*\]); Ss = (\[[^\]]*\])", s)
    assert m, "constants line not found"
    case = C.Case("thick", 1)
    assert flist(m.group(1)) == [float(x) for x in C.RC.KV0_THICK]
    assert flist(m.group(2)) == [float(x) for x in case.bq]
    assert flist(m.group(3)) == [float(x) for x in case.Ss_on]
    # the K' scaling of the t5 fields used by base_fields("thick")
    assert re.search(r"\[(\w+)\[0\] / 1e-3 \* Kv0\[0\], \1\[1\] / 5e-4 \* Kv0\[1\]\]", s)
    assert "k_fields(True)" in s
    b = case.base([16, 16])
    d = base_dict_text(s)
    for key in ("b", "S"):
        mm = re.search(rf"\b{key}=(\[[^\]]*\])", d)
        assert mm and flist(mm.group(1)) == [float(x) for x in b[key]], key
    for key in ("z_bottom", "z_surface", "E0", "Delta", "nE", "W"):
        mm = re.search(rf"\b{key}=([-\d.e]+)", d)
        assert mm and float(mm.group(1)) == float(b[key]), key
    assert "unconfined=True" in d and b["unconfined"] is True
    g = re.search(r"np\.full\(g\.nc, ([\d.]+)\), np\.full\(g\.nc, ([\d.]+)\), np\.full\(g\.nc, ([\d.]+)\)", s)
    assert g and [float(x) for x in g.groups()] == [float(x) for x in C.EX["heterogeneous"]["initial_guess_m"]]


def test_a_thick_fields_wells_boundaries_equal_t5_and_t15():
    ns = C.RC.t5_namespace()
    ny, nx = ns["ny"], ns["nx"]
    K, Kv = ns["k_fields"](True)
    Kv0 = C.RC.KV0_THICK
    Kv = [Kv[0] / 1e-3 * Kv0[0], Kv[1] / 5e-4 * Kv0[1]]          # as t6 / t12 / t15
    case = C.Case("thick", 1)
    assert (case.ny, case.nx) == (ny, nx) == (40, 80)
    for k in range(3):
        assert np.array_equal(np.broadcast_to(K[k], (ny, nx)), case.K[k])
        np.testing.assert_array_equal(np.broadcast_to(ns["hd"][k], (ny, nx)), case.hd[k])
    for k in range(2):
        assert np.array_equal(np.broadcast_to(Kv[k], (ny, nx)), case.Kv[k])
    assert [tuple(map(float, w)) for w in ns["well_positions"]] == [tuple(map(float, w)) for w in C.WELLS]
    wl = case.wells()
    assert [(q.aquifer_index, q.j, q.i, q.Q) for q in wl] == [tuple(w) for w in ns["well_positions"]]
    m = re.search(r"hL, hR = (\[[^\]]*\]), (\[[^\]]*\])", src("t15_boundary_sensitivity.py"))
    assert flist(m.group(1)) == list(map(float, C.HL)) and flist(m.group(2)) == list(map(float, C.HR))
    assert np.array_equal(case.g.xc, ns["g"].xc) and np.array_equal(case.g.yc, ns["g"].yc)


def test_a_thin_fields_equal_t5():
    ns = C.RC.t5_namespace()
    ny, nx = ns["ny"], ns["nx"]
    for het in (True, False):
        K, Kv = ns["k_fields"](het)
        case = C.Case("thin", 1, het=het)
        for k in range(3):
            assert np.array_equal(np.broadcast_to(K[k], (ny, nx)), case.K[k])
        for k in range(2):
            assert np.array_equal(np.broadcast_to(Kv[k], (ny, nx)), case.Kv[k])


# ------------------------------------------------------------------ (b)
def e1():
    p = C.OUT / "e1_thick.json"
    if not p.exists():
        pytest.skip("results/refresh/e1_thick.json not computed")
    return json.loads(p.read_text(encoding="utf-8"))["results"]


def old_json(name):
    return json.loads((ROOT / "results" / "json" / name).read_text(encoding="utf-8"))


def test_b_old_setting_reproduces_t6():
    r = e1()
    t6 = old_json("t6_thick_aquitard.json")
    old, none = r["runs"]["old"], r["runs"]["old_none"]
    assert old["n_steps"] == C.S2D["old"]["n_steps_expected"] and old["spec"]["M"] == [16, 16]
    # t6 points (k, j, i): (1, 20, 30) = well_762, (1, 20, 40) = mid, (0, 20, 40) = mid in aquifer 1
    for key, p, L in (("aquifer 2 (20,30)", "well_762", 2), ("aquifer 2 (20,40)", "mid", 2),
                      ("aquifer 1 (20,40)", "mid", 1)):
        assert C.POINTS[p][0] == 20
        assert rel(old["s"][f"{p}_l{L}"][-1], t6[key]["s_365_with_storage"]) < TOL, key
        assert rel(none["s"][f"{p}_l{L}"][-1], t6[key]["s_365_no_storage"]) < TOL, key
    for key, p in (("aquifer 2 (20,30)", "well_762"), ("aquifer 2 (20,40)", "mid")):
        assert rel(r["pairs"]["old"]["aquifer2"][p]["all_t"]["max_rel"], t6[key]["max_rel_diff"]) < TOL, key
    z = np.load(C.OUT / "e1_thick.npz")
    for k in range(3):
        assert rel(float(z[f"old|t365.0|l{k + 1}"].max()), t6["with_storage"]["drawdown_max_m"][k]) < TOL
        assert rel(float(z[f"old_none|t365.0|l{k + 1}"].max()), t6["no_storage"]["drawdown_max_m"][k]) < TOL
    a = old["sources"]["annual"]
    assert rel(a["aquitard_storage_m3"] / a["Q_total_m3"], t6["with_storage"]["aquitard_share"]) < TOL


def test_b_old_setting_reproduces_t12():
    r = e1()
    t12 = old_json("t12_water_table_delay.json")
    old, none, pr = r["runs"]["old"], r["runs"]["old_none"], r["pairs"]["old"]
    for po, p in (("window", "window"), ("well_762", "well_762"), ("well_1262", "well_1262"), ("edge", "west")):
        o = t12["points"][po]
        assert rel(old["s"][f"{p}_l1"][-1], o["s_365_with_storage_m"]) < TOL, po
        assert rel(none["s"][f"{p}_l1"][-1], o["s_365_no_storage_m"]) < TOL, po
        for q, thr in (("t_1cm", "10mm"), ("t_1mm", "1mm")):
            for mdl, sfx in (("with", "with_storage"), ("without", "no_storage")):
                assert rel(pr["times"][p][thr][mdl], o[f"{q}_{sfx}"]) < TOL, (po, q, mdl)
    assert rel(pr["water_table_365_difference_max_cm"] / 100, t12["diff_365_max_m"]) < TOL
    assert [float(x) for x in pr["water_table_365_difference_xy_m"]] == [float(x) for x in t12["diff_365_max_location"]]


# ------------------------------------------------------------------ (c)
@pytest.mark.parametrize("name,tol_key", [("rule1", "tol_0.01"), ("rule05", "tol_0.005")])
def test_c_steps_hit_output_times(name, tol_key):
    s, r = C.S2D[name], C.GEN["rule_steps"][tol_key]
    taus = C.setting_steps(name)
    t = np.cumsum(taus)
    assert len(taus) == s["n_steps_expected"]
    assert abs(t[-1] - 365.0) < 1e-9 * 365.0
    for m in C.MARKS_2D:
        assert np.min(np.abs(t - m)) < 1e-9 * max(1.0, m), m
    assert taus.max() <= s["tau_max_d"] * (1 + 1e-12)
    assert np.allclose(taus[:r["n0"]], s["t_min_d"] / r["n0"], rtol=0, atol=1e-15)
    tab = C.n_e_table(taus, C.MARKS_2D)
    assert len(tab) == len(C.MARKS_2D)
    assert all(row["exact_mark"] and row["n_e"] > 0 and np.isfinite(row["c_tau"]) for row in tab)
    assert abs(tab[0]["t_step_d"] - s["t_min_d"]) < 1e-12
    assert abs(tab[0]["n_e"] - r["n0"]) < 1e-9 * r["n0"]        # n0 equal steps: n_e(t_min) = n0


def test_c_steps_rules_after_a_mark():
    """The two shortening rules and the continuation from the unshortened h, re-derived on a small case."""
    t_min, n0, f = 1.0, 4, 1.5
    taus = C.steps(t_min, 10.0, n0, f, marks=[2.0, 5.0])
    t = np.cumsum(taus)
    for m in (1.0, 2.0, 5.0, 10.0):
        assert np.min(np.abs(t - m)) < 1e-12
    h, tt, marks, mi, ref = t_min / n0 * f, t_min, [2.0, 5.0, 10.0], 0, [t_min / n0] * n0
    while tt < 10.0 - 1e-12:
        while marks[mi] <= tt + 1e-9:
            mi += 1
        R = marks[mi] - tt
        if h >= R:
            tau, short = R, True
        elif h * (1 + f) > R:
            tau, short = R / 2, True
        else:
            tau, short = h, False
        ref.append(tau)
        tt = marks[mi] if abs(tt + tau - marks[mi]) < 1e-9 else tt + tau
        h = h if short else h * f
    np.testing.assert_allclose(taus, ref, rtol=0, atol=1e-14)


def test_c_old_setting_steps_and_n_e_at_1d():
    taus = C.setting_steps("old")
    assert len(taus) == C.S2D["old"]["n_steps_expected"]
    assert round(C.n_e_table(taus, [1.0])[0]["n_e"]) == C.S2D["old"]["n_e_1d_expected"]


# ------------------------------------------------------------------ (d)
def test_d_v4_two_coarse_stages_order():
    import v4_manufactured as V4
    r0, _ = V4.job(("v4", 0, None))
    r1, _ = V4.job(("v4", 1, None))
    assert r1["n"] == 2 * r0["n"]
    p = float(np.log2(r0["head_rms_m"] / r1["head_rms_m"]))
    assert p >= 1.8, p


# ------------------------------------------------------------------ (e)
def test_e_refined_1_is_base_and_refined_2_keeps_problem():
    c1, c2 = C.Case("thick", 1), C.Case("thick", 2)
    ns, K, Kv = C.base_fields("thick")
    for k in range(3):
        assert np.array_equal(c1.K[k], K[k])
    for k in range(2):
        assert np.array_equal(c1.Kv[k], Kv[k])
    assert (c1.ny, c1.nx) == (40, 80) and np.all(c1.g.dx == 25.0) and np.all(c1.g.dy == 25.0)
    # block values: every sub-cell of an original cell carries its value
    for k in range(3):
        assert np.array_equal(c2.to_base_grid(c2.K[k].ravel()), c1.K[k])
        for (j, i) in [(0, 0), (20, 30), (26, 56), (39, 79), (12, 40), (0, 79), (39, 0)]:
            assert all(c2.K[k][a, b] == c1.K[k][j, i] for (a, b) in c2.cells(j, i))
    for k in range(2):
        assert np.array_equal(c2.to_base_grid(c2.Kv[k].ravel()), c1.Kv[k])
    # total rate of every original well is kept, split over its 2 x 2 sub-cells
    w2 = c2.wells()
    assert len(w2) == 4 * len(c1.wells())
    for (k, j, i, Q) in C.WELLS:
        cc = set(c2.cells(j, i))
        assert len(cc) == 4
        tot = sum(q.Q for q in w2 if q.aquifer_index == k and (q.j, q.i) in cc)
        assert abs(tot - Q) < 1e-9 * abs(Q)
    assert abs(sum(q.Q for q in w2) - sum(q.Q for q in c1.wells())) < 1e-9
    # fixed-head columns are not split in x: their x stays 12.5 m and 1987.5 m, their heads are those of refined(1)
    assert c2.g.xc[0] == c1.g.xc[0] == 12.5
    assert abs(c2.g.xc[-1] - 1987.5) < 1e-9 and abs(c1.g.xc[-1] - 1987.5) < 1e-9
    assert c2.g.dx[0] == c2.g.dx[-1] == 25.0
    assert (c2.ny, c2.nx) == (80, 2 * 78 + 2)
    for k in range(3):
        assert np.all(c2.hd[k][:, 0] == C.HL[k]) and np.all(c2.hd[k][:, -1] == C.HR[k])
        assert np.all(np.isnan(c2.hd[k][:, 1:-1]))
    assert abs(float(np.sum(c2.g.dx)) - 2000.0) < 1e-9 and abs(float(np.sum(c2.g.dy)) - 1000.0) < 1e-9
