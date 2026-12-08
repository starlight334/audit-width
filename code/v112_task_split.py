"""Endpoint-versus-window law, split by task (tabular vs image).

v99c pooled all 32 trajectories of CI动力学实验/results/轨迹.csv. That file holds
two tasks: breast_cancer (tabular features) and digits (8x8 images). The paper
currently supports the law on one modality only, so this script recomputes the
same deletion experiment separately per task, giving a modality split on data
that already exists (no download, no new training).

Reading: a snapshot is "low" if acc_A is below a per-trajectory quantile
(25%, 50%, 75% bands, each band scored on its own).
Pair statistics over snapshots ordered by s:
  K = number of changes between consecutive snapshots inside the pair
  D = end readings differ        V = any change inside the span
  identity: V - D = P(K > 0 and K even), checked as a residual
  hidden  = P(D == 0 and V)      (change invisible to endpoint-only designs)

Output: out/v112_task_split.json
"""
import csv, json, os, sys
from collections import defaultdict

import numpy as np

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SRC = os.path.join(ROOT, "CI动力学实验", "results", "轨迹.csv")
BANDS = (0.25, 0.50, 0.75)


def load():
    with open(SRC, "r", encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.DictReader(fh))
    traj = defaultdict(list)
    for r in rows:
        key = (r["task"], r["condition"], int(r["seed"]))
        traj[key].append((int(r["s"]), float(r["acc_A"])))
    for k in traj:
        traj[k].sort()
    return traj


def readings(series, q):
    acc = np.array([a for _, a in series], float)
    thr = float(np.quantile(acc, q))
    return (acc < thr).astype(int)


def pair_stats(x):
    """x: binary readings along a trajectory, ordered."""
    m = len(x)
    out = {"pairs": 0, "V": 0, "D": 0, "hidden": 0, "even": 0, "odd": 0}
    for i in range(m - 1):
        for j in range(i + 1, m):
            seg = x[i:j + 1]
            k = int(np.sum(seg[1:] != seg[:-1]))
            v = k > 0
            d = seg[0] != seg[-1]
            out["pairs"] += 1
            out["V"] += int(v)
            out["D"] += int(d)
            out["hidden"] += int(v and not d)
            if k > 0:
                out["even"] += int(k % 2 == 0)
                out["odd"] += int(k % 2 == 1)
    return out


def rate(a, b):
    return "%.6f" % (a / b) if b else "0.000000"


def main():
    traj = load()
    tasks = sorted({k[0] for k in traj})
    res = {"source": os.path.relpath(SRC, ROOT).replace("\\", "/"),
           "tasks": {}, "pooled": {}, "summary": {}}

    for q in BANDS:
        band = "q%.2f" % q
        pool = {"pairs": 0, "V": 0, "D": 0, "hidden": 0, "even": 0, "odd": 0}
        for task in tasks:
            agg = {"pairs": 0, "V": 0, "D": 0, "hidden": 0, "even": 0, "odd": 0}
            n_traj = 0
            for key, series in traj.items():
                if key[0] != task:
                    continue
                n_traj += 1
                st = pair_stats(readings(series, q))
                for kk in agg:
                    agg[kk] += st[kk]
            for kk in pool:
                pool[kk] += agg[kk]
            v_rate = agg["V"] / agg["pairs"]
            d_rate = agg["D"] / agg["pairs"]
            even_rate = agg["even"] / agg["pairs"]
            res["tasks"].setdefault(task, {})[band] = {
                "trajectories": str(n_traj),
                "pairs": str(agg["pairs"]),
                "V_window_rate": rate(agg["V"], agg["pairs"]),
                "D_endpoint_rate": rate(agg["D"], agg["pairs"]),
                "hidden_given_consistent": rate(agg["hidden"], agg["pairs"] - agg["D"]),
                "P_k_positive_even": rate(agg["even"], agg["pairs"]),
                "identity_residual": "%.6e" % abs((v_rate - d_rate) - even_rate),
                "even_over_odd": "%.6f" % (agg["even"] / agg["odd"]) if agg["odd"] else "inf",
            }
        res["pooled"][band] = {
            "pairs": str(pool["pairs"]),
            "V_window_rate": rate(pool["V"], pool["pairs"]),
            "D_endpoint_rate": rate(pool["D"], pool["pairs"]),
            "hidden_given_consistent": rate(pool["hidden"], pool["pairs"] - pool["D"]),
        }

    # cross-task comparison of the headline gap
    cmp_rows = {}
    for band in ("q0.25", "q0.50", "q0.75"):
        vals = [float(res["tasks"][t][band]["hidden_given_consistent"]) for t in tasks]
        cmp_rows[band] = {"min": "%.6f" % min(vals), "max": "%.6f" % max(vals),
                          "spread": "%.6f" % (max(vals) - min(vals))}
    res["summary"] = {
        "tasks": ",".join(tasks),
        "trajectories_total": str(len(traj)),
        "pairs_per_band_task": "66 x trajectories",
        "hidden_gap_by_band": cmp_rows,
    }

    os.makedirs("out", exist_ok=True)
    with open(os.path.join("out", "v112_task_split.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=2, sort_keys=True)

    print("task            band    pairs  V        D        hidden|consistent")
    for task in tasks:
        for band in ("q0.25", "q0.50", "q0.75"):
            r = res["tasks"][task][band]
            print("  %-13s %-6s %5s  %s  %s  %s"
                  % (task, band, r["pairs"], r["V_window_rate"], r["D_endpoint_rate"],
                     r["hidden_given_consistent"]))
    print("pooled:")
    for band in ("q0.25", "q0.50", "q0.75"):
        r = res["pooled"][band]
        print("  %-6s V %s  D %s  hidden %s"
              % (band, r["V_window_rate"], r["D_endpoint_rate"], r["hidden_given_consistent"]))
    print("hidden spread across tasks:", json.dumps(res["summary"]["hidden_gap_by_band"], sort_keys=True))
    print("wrote out/v112_task_split.json")


if __name__ == "__main__":
    main()
