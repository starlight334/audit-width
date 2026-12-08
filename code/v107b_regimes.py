"""Regime check for the prefactor theta_{m,r} = E_{m,r} / sqrt(rho_{m,r}).

rho now includes the j = 0 factor (m/(m+1)); the earlier scripts started at j = 1
and were therefore uniformly off by sqrt((m+1)/m).

Four blocks:
  A  fixed r:      E -> 1/2, theta -> 1/2
  B  r = a*sqrt(m): theta bounded below, rho^{1/2} -> exp(-a^2/2)
  C  r = alpha*m:  (1/m) log rho -> -H(alpha), (1/m) log E -> -H(alpha)/2
  D  r = m - 1:    E = 2^-m, theta ~ (pi m)^{-1/4}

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
        raise RuntimeError("LP failed m=%d r=%d: %s" % (m, r, res.message))
    return float(res.x[-1])


def rho_root(m, r):
    acc = 0.0
    for j in range(0, r + 1):
        acc += math.log((m - j) / (m + j + 1.0))
    return math.exp(0.5 * acc)


def entropy(alpha):
    return (1.0 - alpha) * math.log(1.0 - alpha) + (1.0 + alpha) * math.log(1.0 + alpha)


def main():
    out = {}

    rows = []
    for r in (1, 2, 3, 4):
        for m in (50, 200, 800, 3200):
            e = width(m, r)
            rows.append({"r": r, "m": m,
                         "E": "%.6f" % e,
                         "theta": "%.6f" % (e / rho_root(m, r))})
    out["fixed_order"] = rows

    rows = []
    for a in (0.5, 1.0, 2.0):
        for m in (64, 256, 1024, 4096):
            r = max(1, int(round(a * math.sqrt(m))))
            e = width(m, r)
            root = rho_root(m, r)
            rows.append({"a": a, "m": m, "r": r,
                         "theta": "%.6f" % (e / root),
                         "rho_root": "%.6f" % root,
                         "exp_minus_a2_half": "%.6f" % math.exp(-0.5 * a * a)})
    out["sqrt_regime"] = rows

    rows = []
    for alpha in (0.1, 0.2, 0.3):
        for m in (64, 128, 256):
            r = int(round(alpha * m))
            e = width(m, r)
            root = rho_root(m, r)
            rows.append({
                "alpha": alpha,
                "m": m,
                "r": r,
                "log_rho_over_m": "%.6f" % (math.log(root * root) / m),
                "minus_H": "%.6f" % (-entropy(alpha)),
                "log_E_over_m": "%.6f" % (math.log(e) / m if e > 0 else float("nan")),
                "minus_H_half": "%.6f" % (-0.5 * entropy(alpha)),
            })
    out["linear_regime"] = rows

    rows = []
    for m in (4, 6, 8, 10, 12, 16, 20, 24):
        r = m - 1
        e = width(m, r)
        exact = 2.0 ** (-m)
        root = rho_root(m, r)
        pred = math.sqrt(math.comb(2 * m, m)) / 2.0 ** m
        rows.append({
            "m": m,
            "E": "%.6e" % e,
            "E_exact_2_minus_m": "%.6e" % exact,
            "theta": "%.6f" % (e / root),
            "theta_predicted": "%.6f" % pred,
            "theta_times_pi_m_quarter": "%.6f" % (e / root * (math.pi * m) ** 0.25),
        })
    out["terminal_order"] = rows

    os.makedirs("out", exist_ok=True)
    with open(os.path.join("out", "v107_regimes.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print("A fixed order (theta):")
    for row in out["fixed_order"]:
        print("  r=%d m=%-5d E=%s theta=%s" % (row["r"], row["m"], row["E"], row["theta"]))
    print("B sqrt regime:")
    for row in out["sqrt_regime"]:
        print("  a=%.1f m=%-5d r=%-3d theta=%s rho=%s exp=%s"
              % (row["a"], row["m"], row["r"], row["theta"], row["rho_root"], row["exp_minus_a2_half"]))
    print("C linear regime:")
    for row in out["linear_regime"]:
        print("  alpha=%.1f m=%-4d r=%-3d logrho/m=%s -H=%s logE/m=%s -H/2=%s"
              % (row["alpha"], row["m"], row["r"], row["log_rho_over_m"], row["minus_H"],
                 row["log_E_over_m"], row["minus_H_half"]))
    print("D terminal order:")
    for row in out["terminal_order"]:
        print("  m=%-3d E=%s exact=%s theta=%s pred=%s theta*(pi m)^.25=%s"
              % (row["m"], row["E"], row["E_exact_2_minus_m"], row["theta"],
                 row["theta_predicted"], row["theta_times_pi_m_quarter"]))
    print("wrote out/v107_regimes.json")


if __name__ == "__main__":
    main()
