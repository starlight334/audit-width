"""Corrected last-degree value and the exact saturation threshold.

The previous attempt guessed E_{m,m-1} = 1/(m+1) from a one-sided balance.
The LP says otherwise: the width at the last degree is 2^{-m}.  That is not an
accident -- the annihilator of degree-(m-1) polynomials on m+1 points is
one dimensional, and the m-th finite difference weights
mu_k = (-1)^k C(m,k) normalised by mu_0 = 1 have total variation 2^m, so
E = 1/||mu||_1 = 2^{-m}.  This script checks the primal value against that
closed form and locates the jump of r* at eps = 2^{1-m}.
"""

from __future__ import annotations

import json
import math
import os
import sys

import numpy as np
from scipy.optimize import linprog

try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out", "v104b_last_degree.json")


def basis(m, r):
    x = 2.0 * np.arange(m + 1) / m - 1.0
    cols = [np.ones_like(x)]
    if r >= 1:
        cols.append(x)
    for j in range(2, r + 1):
        cols.append(2.0 * x * cols[-1] - cols[-2])
    return np.column_stack(cols[: r + 1])


def width(m, r):
    b = basis(m, r)
    f = np.zeros(m + 1)
    f[0] = 1.0
    n = b.shape[1]
    a_ub = np.vstack([np.hstack([b, -np.ones((m + 1, 1))]),
                      np.hstack([-b, -np.ones((m + 1, 1))])])
    b_ub = np.concatenate([f, -f])
    c = np.zeros(n + 1)
    c[-1] = 1.0
    res = linprog(c, A_ub=a_ub, b_ub=b_ub,
                  bounds=[(None, None)] * n + [(0, None)], method="highs")
    if not res.success:
        raise RuntimeError("LP failed m=%d r=%d: %s" % (m, r, res.message))
    return float(res.x[-1])


def dual_norm(m):
    """TV of the alternating finite-difference weights, normalised to mu_0 = 1."""
    weights = np.array([(-1.0) ** k * math.comb(m, k) for k in range(m + 1)])
    return float(np.abs(weights).sum()), float(weights[0])


def last_degree(ms):
    out = {}
    for m in ms:
        got = width(m, m - 1)
        want = 2.0 ** (-m)
        tv, mu0 = dual_norm(m)
        out["m_%d" % m] = {
            "width_at_m_minus_1": "%.12e" % got,
            "two_to_the_minus_m": "%.12e" % want,
            "product": "%.12f" % (got * (2.0 ** m)),
            "dual_total_variation": "%.6f" % tv,
            "dual_mass_at_zero": "%.6f" % mu0,
        }
    return out


def order(m, eps):
    for r in range(0, m + 1):
        if 2.0 * width(m, r) <= eps:
            return r
    return m


def threshold(ms):
    out = {}
    for m in ms:
        thr = 2.0 ** (1 - m)
        below = order(m, thr * (1.0 - 1e-6))
        above = order(m, thr * (1.0 + 1e-6))
        out["m_%d" % m] = {
            "threshold": "%.12e" % thr,
            "order_below_threshold": below,
            "order_above_threshold": above,
            "saturates_at_m": int(below == m),
            "drops_to_m_minus_1": int(above == m - 1),
        }
    return out


def leftover(cases):
    out = {}
    for t, n, m in cases:
        used = t * n
        out["t_%d_n_%d_m_%d" % (t, n, m)] = {
            "used_points": used,
            "leftover_points": m - used,
            "coverage": "%.6f" % (used / float(m)),
        }
    return out


def main():
    result = {
        "last_degree": last_degree([2, 3, 4, 6, 8, 12, 16, 20, 24, 28]),
        "threshold": threshold([8, 16, 24]),
        "leftover": leftover([(2, 16, 33), (3, 16, 50), (4, 9, 40)]),
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as handle:
        json.dump(result, handle, ensure_ascii=False, indent=2)
    print("wrote", os.path.basename(OUT))
    for key, cell in result["last_degree"].items():
        print("D", key, cell["width_at_m_minus_1"], cell["two_to_the_minus_m"],
              cell["product"], cell["dual_total_variation"])
    for key, cell in result["threshold"].items():
        print("T", key, cell["threshold"], cell["order_below_threshold"],
              cell["order_above_threshold"], cell["saturates_at_m"],
              cell["drops_to_m_minus_1"])
    for key, cell in result["leftover"].items():
        print("L", key, cell["leftover_points"], cell["coverage"])


if __name__ == "__main__":
    main()
