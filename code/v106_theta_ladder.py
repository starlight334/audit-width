"""Where the sharp constant actually lives: the prefactor theta = E / rho^{1/2}.

The sandwich rho^{1/2}/sqrt(m+1) <= E <= rho^{1/2} pins the exponential rate
(1/2 in front of r^2/m) but leaves a prefactor theta in [1/sqrt(m+1), 1].  This
script measures theta along r = mult * sqrt(m) for large m and tests whether it
decays like 1/sqrt(log m) (fit A) or like a power m^{-alpha} (fit B), and how
far the measured order r*(m, eps) sits from sqrt(2 m ln(2/eps)).

Numbers are strings with six decimals.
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
    for j in range(1, r + 1):
        acc += math.log((m - j) / (m + j + 1.0))
    return math.exp(0.5 * acc)


def first_r(m, eps, cap):
    for r in range(0, cap + 1):
        if 2.0 * width(m, r) <= eps:
            return r
    return None


def main():
    out = {}
    rows = []
    for m in (256, 512, 1024, 2048, 4096):
        for mult in (1.0, 2.0):
            r = int(round(mult * math.sqrt(m)))
            e = width(m, r)
            root = rho_root(m, r)
            theta = e / root
            rows.append({
                "m": m,
                "mult": mult,
                "r": r,
                "theta": "%.6f" % theta,
                "theta_sqrt_log_m": "%.6f" % (theta * math.sqrt(math.log(m))),
                "theta_times_m_pow_m025": "%.6f" % (theta * m ** 0.25),
            })
    out["theta_ladder"] = rows

    # fit A: theta = c / sqrt(log m);  fit B: theta = c * m^{-alpha}
    for mult in (1.0, 2.0):
        sel = [row for row in rows if row["mult"] == mult]
        cA = [float(row["theta"]) * math.sqrt(math.log(row["m"])) for row in sel]
        xs = [math.log(row["m"]) for row in sel]
        ys = [math.log(float(row["theta"])) for row in sel]
        n = len(xs)
        mx = sum(xs) / n
        my = sum(ys) / n
        sxx = sum((x - mx) ** 2 for x in xs)
        sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
        alpha = -sxy / sxx
        out["fit_mult_%.1f" % mult] = {
            "cA_min": "%.6f" % min(cA),
            "cA_max": "%.6f" % max(cA),
            "power_alpha": "%.6f" % alpha,
        }

    pred = {}
    for m in (256, 1024, 4096):
        r_meas = first_r(m, 0.01, min(m, 260))
        target = math.sqrt(2.0 * m * math.log(2.0 / 0.01))
        pred["m%d" % m] = {
            "r_measured": r_meas,
            "ratio_to_sqrt_2m_ln": "%.6f" % (r_meas / target) if r_meas is not None else None,
            "theta_at_r_star": "%.6f" % (width(m, r_meas) / rho_root(m, r_meas)) if r_meas else None,
        }
    out["r_star_drift"] = pred

    os.makedirs("out", exist_ok=True)
    with open(os.path.join("out", "v106_theta_ladder.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print("theta ladder (theta, theta*sqrt(log m), theta*m^0.25):")
    for row in rows:
        print("  m=%-5d mult=%.1f r=%-3d %s %s %s"
              % (row["m"], row["mult"], row["r"], row["theta"],
                 row["theta_sqrt_log_m"], row["theta_times_m_pow_m025"]))
    for key in ("fit_mult_1.0", "fit_mult_2.0"):
        print("%s: cA=[%s, %s] alpha=%s" % (key, out[key]["cA_min"], out[key]["cA_max"],
                                            out[key]["power_alpha"]))
    print("r* drift at eps=0.01:")
    for key, row in pred.items():
        print("  %s: r*=%s ratio=%s theta=%s" % (key, row["r_measured"],
                                                 row["ratio_to_sqrt_2m_ln"], row["theta_at_r_star"]))
    print("wrote out/v106_theta_ladder.json")


if __name__ == "__main__":
    main()
