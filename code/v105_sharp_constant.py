"""Sharp-constant experiment for the identification width E_{m,r}.

Three objects are compared on the same (m, r) grid:

  rho_r = prod_{j=1..r} (m-j)/(m+j+1)        (squared L2 residual of the
                                              degree-r projection of e_0)
  E     = min_{deg q <= r} max_k |1{k=0} - q(k)|   (LP, Chebyshev basis)

The sandwich rho^{1/2}/sqrt(m+1) <= E <= rho^{1/2} is checked, the measured
constant theta = E / rho^{1/2} is tracked in sqrt(m) units, and the order
r*(m, eps) = min{r : 2E <= eps} is compared with its upper prediction
sqrt(1 + 2 m ln(2/eps)) - 1.

A fourth block computes the L1/L2 ratio of the (r+1)-th discrete orthogonal
polynomial (Gram polynomials on {0,...,m}) by the three-term recurrence; that
ratio is the only loss in the lower half of the sandwich.

All reported numbers are strings with six decimals.
"""

import json
import math
import os

import numpy as np
from scipy.optimize import linprog


def basis(m, r):
    x = 2.0 * np.arange(m + 1) / m - 1.0
    cols = [np.ones(m + 1)]
    if r >= 1:
        cols.append(x)
    for _ in range(2, r + 1):
        cols.append(2.0 * x * cols[-1] - cols[-2])
    return np.column_stack(cols[: r + 1])


def width(m, r):
    """min_q max_k |1{k=0} - q(k)| over deg(q) <= r."""
    a = basis(m, r)
    b = np.zeros(m + 1)
    b[0] = 1.0
    n = a.shape[1]
    a_ub = np.vstack([np.column_stack([a, -np.ones(m + 1)]),
                      np.column_stack([-a, -np.ones(m + 1)])])
    b_ub = np.concatenate([b, -b])
    c = np.zeros(n + 1)
    c[-1] = 1.0
    bounds = [(None, None)] * n + [(0.0, None)]
    res = linprog(c, A_ub=a_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if res.status != 0:
        raise RuntimeError("LP failed for m=%d r=%d: %s" % (m, r, res.message))
    return float(res.x[-1])


def rho(m, r):
    out = 1.0
    for j in range(1, r + 1):
        out *= (m - j) / (m + j + 1.0)
    return out


def gram_ratio(m, r):
    """L1/L2 ratio of p_{r+1} for uniform weights on {0,...,m}, divided by sqrt(m)."""
    N = m + 1.0
    x = np.arange(m + 1, dtype=float)
    p_prev = np.ones(m + 1)
    if r + 1 == 0:
        p = p_prev
    else:
        p = x - (N - 1.0) / 2.0
        for j in range(1, r + 1):
            beta = j * j * (N * N - j * j) / (4.0 * (4.0 * j * j - 1.0))
            p_next = (x - (N - 1.0) / 2.0) * p - beta * p_prev
            p_prev, p = p, p_next
    l1 = float(np.abs(p).sum())
    l2 = float(np.sqrt((p * p).sum()))
    return l1 / l2 / math.sqrt(m)


def first_r(m, eps, cap):
    for r in range(0, cap + 1):
        if 2.0 * width(m, r) <= eps:
            return r
    return None


def main():
    out = {"generated_by": "v105_sharp_constant.py"}
    out["sandwich"] = {}
    for m in (16, 32, 64, 128, 256, 512):
        rows = []
        for rho_mult in (0.5, 1.0, 1.5, 2.0):
            r = max(1, int(round(rho_mult * math.sqrt(m))))
            if r >= m:
                continue
            e = width(m, r)
            root = math.sqrt(rho(m, r))
            rows.append({
                "r": r,
                "E": "%.6f" % e,
                "rho_root": "%.6f" % root,
                "theta": "%.6f" % (e / root),
                "theta_times_sqrt_m": "%.6f" % (e / root * math.sqrt(m)),
                "lower_ok": int(e * math.sqrt(m + 1) >= root),
                "upper_ok": int(e <= root),
            })
        out["sandwich"]["m%d" % m] = rows

    out["prediction"] = {}
    for m in (64, 256):
        for eps in (0.05, 0.01):
            r_meas = first_r(m, eps, min(m, 200))
            pred = math.sqrt(1.0 + 2.0 * m * math.log(2.0 / eps)) - 1.0
            out["prediction"]["m%d_eps%.2f" % (m, eps)] = {
                "r_measured": r_meas,
                "r_predicted_upper": "%.3f" % pred,
                "ratio_to_sqrt_2m_ln": "%.6f" % (r_meas / math.sqrt(2.0 * m * math.log(2.0 / eps)))
                if r_meas is not None else None,
                "ratio_predicted": "%.6f" % (pred / math.sqrt(2.0 * m * math.log(2.0 / eps))),
            }

    out["gram_l1_over_l2"] = {}
    for m in (64, 256, 1024):
        vals = []
        for rho_mult in (0.5, 1.0, 1.5, 2.0):
            r = max(1, int(round(rho_mult * math.sqrt(m))))
            vals.append({"r": r, "ratio_over_sqrt_m": "%.6f" % gram_ratio(m, r)})
        out["gram_l1_over_l2"]["m%d" % m] = vals

    out["limit_constant"] = {
        "note": "theta_times_sqrt_m along r ~ rho*sqrt(m); see sandwich rows",
        "gram_expected": "%.6f" % (2.0 * math.sqrt(2.0) / math.pi),
    }

    os.makedirs("out", exist_ok=True)
    with open(os.path.join("out", "v105_sharp_constant.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print("sandwich theta*sqrt(m):")
    for key, rows in out["sandwich"].items():
        print("  %s: %s" % (key, ", ".join("%d:%.4f" % (row["r"], float(row["theta_times_sqrt_m"]))
                                           for row in rows)))
    print("prediction ratios:")
    for key, row in out["prediction"].items():
        print("  %s: r=%s ratio=%s predicted=%s" % (key, row["r_measured"], row["ratio_to_sqrt_2m_ln"],
                                                    row["ratio_predicted"]))
    print("gram L1/L2 / sqrt(m):")
    for key, rows in out["gram_l1_over_l2"].items():
        print("  %s: %s" % (key, ", ".join("%d:%.4f" % (row["r"], float(row["ratio_over_sqrt_m"]))
                                           for row in rows)))
    print("wrote out/v105_sharp_constant.json")


if __name__ == "__main__":
    main()
