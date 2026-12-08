"""Medical audit budget: what a hospital must spend to certify an ensemble audit.

Scenario. A clinical service runs an ensemble of m diagnostic models and monitors it
through registry-level co-failure statistics (which subsets of models miss the same
case). The all-fail event (every model misses) is the safety endpoint. This script
turns Theorems 1, 2 and 6 into a cost table a service can read:

  r*  optimal order (how many models must be audited jointly)
  n   labelled cases per order
  N   total labels
  W   residual width 2*E_{m,r} (the part of the all-fail risk an audit at r* cannot see)
  N_full  labels needed to audit every order

All numbers are emitted as "%.6f" / "%.2f" strings so that a claim can bind them.
"""

import json
import math
import os


def rho(m, r):
    """rho_r = prod_{j=0..r} (m-j)/(m+j+1); E_{m,r} <= rho_r^{1/2}."""
    p = 1.0
    for j in range(r + 1):
        p *= (m - j) / (m + j + 1.0)
    return p


def info_term(m, r):
    """Upper bound on E_{m,r}; exact when r == m (no residual)."""
    if r >= m:
        return 0.0
    return math.sqrt(rho(m, r))


def labels(r, m, eps, delta):
    """Labels needed for order r at tolerance eps (Bretagnolle-Huber-Carol + union bound)."""
    e = info_term(m, r)
    t = (eps - e) / 2.0
    if t <= 0:
        return None
    return r * ((r + 1) * math.log(2.0) + math.log(2.0 / delta)) / (2.0 * t * t)


def best(m, eps, delta):
    best_row = None
    for r in range(1, m + 1):
        n_tot = labels(r, m, eps, delta)
        if n_tot is None:
            continue
        if best_row is None or n_tot < best_row[1]:
            n_cases = ((r + 1) * math.log(2.0) + math.log(2.0 / delta)) / (
                2.0 * ((eps - info_term(m, r)) / 2.0) ** 2
            )
            best_row = (r, n_tot, n_cases)
    return best_row


def main():
    delta = 0.05
    out = {"delta": "%.2f" % delta, "scenarios": [], "notes": []}

    for m in (5, 10, 20, 50):
        for eps in (0.10, 0.05, 0.02, 0.01):
            row = best(m, eps, delta)
            if row is None:
                out["scenarios"].append(
                    {"m": m, "eps": "%.2f" % eps, "feasible": "no"}
                )
                continue
            r_star, n_tot, n_cases = row
            e_star = info_term(m, r_star)
            n_full = labels(m, m, eps, delta)
            row_out = {
                "m": m,
                "eps": "%.2f" % eps,
                "feasible": "yes",
                "r_star": r_star,
                "n_cases": "%.6f" % n_cases,
                "N_labels": "%.6f" % n_tot,
                "E_at_r_star": "%.6f" % e_star,
                "W_at_r_star": "%.6f" % (2.0 * e_star),
                "N_full": "%.6f" % n_full if n_full is not None else "none",
                "saving_factor": "%.6f" % (n_full / n_tot) if n_full else "none",
            }
            r2 = min(r_star + 2, m)
            row_out["W_at_r_plus_2"] = "%.6f" % (2.0 * info_term(m, r2))
            out["scenarios"].append(row_out)

    # Two readings a clinician cares about.
    ten = [s for s in out["scenarios"] if s.get("m") == 10 and s.get("eps") == "0.05"]
    if ten:
        s = ten[0]
        out["notes"].append(
            "ten_model_ensemble_at_eps_0.05: order %d, %s labelled cases, "
            "%s labels total, residual width %s (saving %sx over full audit)"
            % (s["r_star"], s["n_cases"], s["N_labels"], s["W_at_r_star"], s["saving_factor"])
        )
    fifty = [s for s in out["scenarios"] if s.get("m") == 50 and s.get("eps") == "0.05"]
    if fifty:
        s = fifty[0]
        out["notes"].append(
            "fifty_model_ensemble_at_eps_0.05: order %d, %s labelled cases, "
            "%s labels total, residual width %s (saving %sx over full audit)"
            % (s["r_star"], s["n_cases"], s["N_labels"], s["W_at_r_star"], s["saving_factor"])
        )

    path = os.path.join("out", "v113_medical_audit_table.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    print("wrote", path, "scenarios:", len(out["scenarios"]))
    for note in out["notes"]:
        print(note)
    print("r_star_5_10_20_50_eps0.05:",
          [s["r_star"] for s in out["scenarios"] if s.get("eps") == "0.05"])


if __name__ == "__main__":
    main()
