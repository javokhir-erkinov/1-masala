"""Tests of the 40-digit confirmation of the bounds stage (experiments/bounds), added after the b5 index error.

(a) 20 random points over all cases and aquifer groups, `rounding: false`: the 40-digit value computed from the
    point's own full record agrees with the double value within 1e-6 (relative):
    - 8 points of the B6 check (b5 part 7, graded columns): a' pumped 3, b pumped 3, b other 2;
    - 12 points of the uniform-column check (b3, |e| t/eps): a, a', b pumped, b other, c pumped, c other, 2 each.
(b) the check detects a wrong column: the 40-digit value with the column of another row differs from the double
    value of the point by more than 1e-3 (relative); a record whose cell fractions do not match its own rho and
    delta1 is refused; the uniform check with another row's M differs by more than 1e-3.
Points with t/t_c <= 10 and t/eps <= 1e3 (the double Talbot inversion is accurate to far better than 1e-6 there),
and n = 28 and n = 24 double values agreeing to 1e-9 (relative), so that the comparison tests the confirmation
code and not the double inversion.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments" / "bounds"))
import core as C  # noqa: E402
import b3_suprema as B3S  # noqa: E402
import b5_rules as B5R  # noqa: E402

TOL_AGREE = 1e-6
TOL_DETECT = 1e-3
SEED = 20261224
P7_WANT = {("a_prime", "pumped"): 3, ("b", "pumped"): 3, ("b", "other"): 2}
B3_WANT = {("a", 0): 2, ("a_prime", 0): 2, ("b", 0): 2, ("b", 1): 2, ("c", 0): 2, ("c", 1): 2}


@pytest.fixture(scope="module")
def p7_rows():
    """Rows of the B6 check from a test chunk (own seed), selected as in the module docstring."""
    p7c = C.CFG["b5"]["part7"]
    rng = np.random.default_rng(SEED)
    n = 60
    rhos = rng.uniform(*p7c["rho_range_uniform"], n)
    dlo, dhi = p7c["delta1_over_b_before_scaling_loguniform"]
    d1s = 10 ** rng.uniform(np.log10(dlo), np.log10(dhi), n)
    cases = np.where(np.arange(n) < n // 2, "a_prime", "b")
    L, _ = C.sample("b", n, rng, t_lo=p7c["t_over_tc"][0], t_hi=min(10.0, p7c["t_over_tc"][1]))
    rows = B5R.p7_chunk((0, rhos, d1s, cases, L))
    out, cnt = [], {k: 0 for k in P7_WANT}
    for r in rows:
        k = (r["case"], r["group"])
        if k in cnt and cnt[k] < P7_WANT[k] and not r["rounding"] and abs(r["e"]) >= 1e-6 \
                and abs(r["e"] - r["e24"]) <= 1e-9 * abs(r["e"]):
            out.append(r)
            cnt[k] += 1
    assert cnt == P7_WANT, cnt
    return out


@pytest.fixture(scope="module")
def b3_rows():
    """(case, L, well, M, g, double value) of the uniform-column check, selected as in the module docstring."""
    rng = np.random.default_rng(SEED + 1)
    out = []
    for case in ("a", "a_prime", "b", "c"):
        L, well = C.sample(case, 400, rng, t_hi=10.0)
        Mv = rng.choice(np.array(B3S.MS, float), 400)
        v28, _, j = B3S.values_uniform(case, L, well, Mv, C.N_MAIN)
        v24, _, _ = B3S.values_uniform(case, L, well, Mv, C.N_CHECK)
        p28, o28, _ = B3S.group_values(v28[0], j)
        p24, o24, _ = B3S.group_values(v24[0], j)
        sy = C.build_case(case, 10 ** L, well)
        toe = sy.t / sy.eps(Mv)
        for g in (0, 1):
            want = B3_WANT.get((case, g), 0)
            a, b = (p28, p24) if g == 0 else (o28, o24)
            got = 0
            for i in range(400):
                if got == want:
                    break
                ok = (np.isfinite(a[i]) and toe[i] <= 1e3 and toe[i] >= 1.0 / 3 and abs(a[i]) >= 1e-3
                      and abs(a[i] - b[i]) <= 1e-9 * abs(a[i]))
                if ok:
                    out.append((case, L[i], None if well is None else int(well[i]), float(Mv[i]), g, abs(float(a[i]))))
                    got += 1
            assert got == want, (case, g, got)
    return out


def test_p7_agree(p7_rows):
    for r in p7_rows:
        v40 = B5R._p7_mp(r)
        assert abs(v40 - r["ratio"]) <= TOL_AGREE * abs(r["ratio"]), (r["case"], r["group"], r["i"], v40, r["ratio"])


def test_b3_agree(b3_rows):
    for case, L, w, M, g, v in b3_rows:
        v40 = B3S.mp_job((case, L, w, M, "E", g, None))
        assert abs(v40 - v) <= TOL_AGREE * v, (case, g, M, v40, v)


def test_p7_detects_other_column(p7_rows):
    r1 = p7_rows[0]
    r2 = max(p7_rows, key=lambda r: abs(r["M"] - r1["M"]))     # the row with the most different column
    wrong = dict(r1, rho=r2["rho"], d1_before=r2["d1_before"], M=r2["M"], d=r2["d"])
    v40 = B5R._p7_mp(wrong)
    assert abs(v40 - r1["ratio"]) > TOL_DETECT * abs(r1["ratio"]), (v40, r1["ratio"])


def test_p7_refuses_inconsistent_record(p7_rows):
    r1 = p7_rows[0]
    r2 = max(p7_rows, key=lambda r: abs(r["M"] - r1["M"]))
    bad = dict(r1, d=r2["d"], M=r2["M"])                          # cell fractions of another row, own rho, delta1
    with pytest.raises(ValueError):
        B5R._p7_mp(bad)


def test_b3_detects_other_M(b3_rows):
    case, L, w, M, g, v = b3_rows[0]
    M2 = 32.0 if M <= 4 else 1.0
    v40 = B3S.mp_job((case, L, w, M2, "E", g, None))
    assert abs(v40 - v) > TOL_DETECT * v, (M, M2, v40, v)
