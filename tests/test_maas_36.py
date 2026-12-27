"""Laplace reference (multiaquifer.analytical.multi_aquifer) against all 36 values of the Maas / Olsthoorn table.

Source: Olsthoorn T.N. (2003), Matlab function hantushn (column of C. Maas), Stromingen 9(3), p. 50;
times t = [1;2;5]*logspace(-5,0,6) (p. 49), r = 10, kD = 100, 100, Sf = 1e-4, 1e-4, three aquitards
with c = 100 and St = 0.0016, zero drawdown above and below, Q = [0, 4*pi*100]. The table gives the
drawdowns of both aquifers for Stehfest N = 8, 10 and 12 to four decimals.

Each column is compared with multi_aquifer using the same number of Stehfest terms: every value, rounded
to four decimals, must equal the printed value. The tabulated values are not exact: compared with
mpmath Talbot (dps = 30) the N = 10 column differs in the fourth decimal at 16 of 36 values and the
N = 12 column at 4 (results/revision/r10_housekeeping.json).
"""
import numpy as np
import pytest

from multiaquifer import analytical

T = sorted([a * 10.0 ** e for e in range(-5, 1) for a in (1, 2, 5)])
TABLE = {
    8: ([0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0027, 0.0361, 0.1824, 0.3403, 0.4674, 0.5315, 0.5365, 0.5363, 0.5363],
        [0.0164, 0.0962, 0.3591, 0.6584, 1.0043, 1.4871, 1.8540, 2.2167, 2.6890, 3.0417, 3.3921, 3.8383,
         4.0990, 4.2486, 4.3131, 4.3180, 4.3178, 4.3178]),
    10: ([0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0030, 0.0358, 0.1822, 0.3404, 0.4679, 0.5315, 0.5362, 0.5362, 0.5363],
         [0.0165, 0.0957, 0.3590, 0.6585, 1.0044, 1.4872, 1.8541, 2.2168, 2.6891, 3.0419, 3.3921, 3.8382,
          4.0997, 4.2488, 4.3130, 4.3178, 4.3178, 4.3178]),
    12: ([0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0030, 0.0357, 0.1822, 0.3404, 0.4681, 0.5314, 0.5362, 0.5363, 0.5363],
         [0.0165, 0.0956, 0.3591, 0.6586, 1.0045, 1.4872, 1.8541, 2.2168, 2.6891, 3.0419, 3.3921, 3.8383,
          4.0998, 4.2487, 4.3129, 4.3177, 4.3178, 4.3178]),
}
OUTER = (0.01, 1.0, 0.0016)


def _compute(N):
    return analytical.multi_aquifer(10.0, T, [100.0, 100.0], [1e-4, 1e-4], [0.01], [1.0], [0.0016],
                             [0.0, 4 * np.pi * 100], Ns=N, upper_aquitard=OUTER, lower_aquitard=OUTER)


@pytest.mark.parametrize("N", [10, 12, 8])
def test_maas_all_36_values_four_decimals(N):
    s = _compute(N)
    tab = np.column_stack(TABLE[N])
    assert s.shape == tab.shape == (18, 2)
    rounded = np.round(s, 4) + 0.0  # + 0.0 turns -0.0 into 0.0
    bad = [(T[i], k + 1, tab[i, k], s[i, k]) for i in range(18) for k in range(2)
           if abs(rounded[i, k] - tab[i, k]) > 1e-9]
    assert not bad, bad


def test_maas_columns_differ_between_N():
    """The table itself shows Stehfest error in the fourth decimal: N = 10 and N = 12 columns differ."""
    a, b = np.column_stack(TABLE[10]), np.column_stack(TABLE[12])
    assert 0 < np.max(np.abs(a - b)) <= 3e-4
