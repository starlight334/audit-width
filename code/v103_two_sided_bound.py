"""Checks for the two-sided order bound.

The proof has three ingredients and each one is checkable on its own:

  I  the projection identity  ||e0 - Pi_r e0||_2^2 = prod_{j<=r} (m-j)/(m+j+1)
  U  the upper bound  E_{m,r} <= exp(-(r+1)^2/(4m+2))
  S  the small-block bound  E_{n,d} >= 1/4 whenever d^2 <= n/16
  P  the product bound  E_{m, t(d+1)-1} >= 4^{-t} for m >= t*n

A fifth block reports the band that the exact order r*(m,eps) occupies relative
to sqrt(m log(2/eps)); the theorem only claims that the band is bounded away
from 0 and infinity, not that it is narrow.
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
OUT = os.path.join(HERE, "out", "v103_two_sided_bound.json")


def basis(m, r):
    x = 2.0 * np.arange(m + 1) / m - 1.0
    cols = [np.ones_like(x)]
    if r >= 1:
        cols.append(x)
    for j in range(2, r + 1):
        cols.append(2.0 * x * cols[-1] - cols[-2])
    return np.column_stack(cols[: r + 1])


def width(m, r):
    """E_{m,r}: best uniform approximation of the spike by degree <= r."""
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


def projection_residual(m, r):
    b = basis(m, r)
    f = np.zeros(m + 1)
    f[0] = 1.0
    coef, *_ = np.linalg.lstsq(b, f, rcond=None)
    residual = f - b @ coef
    return float(np.sum(residual ** 2))


def product_formula(m, r):
    value = 1.0
    for j in range(r + 1):
        value *= (m - j) / (m + j + 1.0)
    return value


def block_identity(pairs):
    out = {}
    for m, r in pairs:
        got = projection_residual(m, r)
        want = product_formula(m, r)
        out["m_%d_r_%d" % (m, r)] = {
            "residual_squared": "%.12f" % got,
            "product_formula": "%.12f" % want,
            "relative_difference": "%.3e" % (abs(got - want) / max(want, 1e-300)),
        }
    return out


def block_upper(pairs):
    out = {}
    for m, r in pairs:
        value = width(m, r)
        bound = math.exp(-((r + 1) ** 2) / (4.0 * m + 2.0))
        out["m_%d_r_%d" % (m, r)] = {
            "width": "%.6f" % value,
            "upper_bound": "%.6f" % bound,
            "honoured": int(value <= bound),
            "ratio": "%.6f" % (value / bound),
        }
    return out


def block_small(ns):
    out = {}
    for n in ns:
        d = max(1, int(math.floor(math.sqrt(n) / 4.0)))
        while d * d > n / 16.0 and d > 1:
            d -= 1
        value = width(n, d)
        out["n_%d_d_%d" % (n, d)] = {
            "d_squared_over_n": "%.6f" % (d * d / float(n)),
            "width": "%.6f" % value,
            "above_quarter": int(value >= 0.25),
        }
    return out


def block_product(cases):
    out = {}
    for t, n, d in cases:
        m = t * n
        r = t * (d + 1) - 1
        value = width(m, r)
        bound = 4.0 ** (-t)
        out["t_%d_n_%d_d_%d" % (t, n, d)] = {
            "m": m,
            "r": r,
            "width": "%.6f" % value,
            "product_bound": "%.6f" % bound,
            "honoured": int(value >= bound),
        }
    return out


def first_order(m, eps, cap=400):
    for r in range(0, min(m, cap) + 1):
        if 2.0 * width(m, r) <= eps:
            return r
    return None


def block_band():
    out = {}
    for m in (64, 128, 256):
        row = {}
        for eps in (0.2, 0.1, 0.05, 0.02, 0.01):
            r = first_order(m, eps)
            if not r:
                continue
            row["eps_%.3f" % eps] = "%.6f" % (r / math.sqrt(m * math.log(2.0 / eps)))
        out["m_%d" % m] = row
    return out


def main():
    pairs = [(16, 3), (32, 4), (64, 4), (64, 8), (128, 6), (128, 20), (256, 10)]
    result = {
        "I_projection_identity": block_identity(pairs),
        "U_upper_bound": block_upper(pairs),
        "S_small_block": block_small([16, 32, 64, 128, 256, 512, 1024]),
        "P_product_bound": block_product([(2, 16, 1), (3, 16, 1), (2, 64, 2), (3, 64, 1)]),
        "B_band": block_band(),
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as handle:
        json.dump(result, handle, ensure_ascii=False, indent=2)
    print("wrote", os.path.basename(OUT))
    for key, cell in result["I_projection_identity"].items():
        print("I", key, cell["relative_difference"])
    for key, cell in result["U_upper_bound"].items():
        print("U", key, cell["width"], cell["upper_bound"], cell["honoured"], cell["ratio"])
    for key, cell in result["S_small_block"].items():
        print("S", key, cell["width"], cell["above_quarter"])
    for key, cell in result["P_product_bound"].items():
        print("P", key, cell["width"], cell["product_bound"], cell["honoured"])
    for key, row in result["B_band"].items():
        print("B", key, row)


if __name__ == "__main__":
    main()
