"""Label budget for joint-order auditing.

Combines the two error terms that actually bind in practice:

  information  E_{m,r} <= rho_{m,r}^{1/2},      rho = prod_{j=0}^{r} (m-j)/(m+j+1)
  statistics   sup_cell |p_hat - p| <= t with probability 1-delta,
               t = sqrt( ((r+1) ln 2 + ln(2/delta)) / (2n) )
               (Bretagnolle-Huber-Carol, 2^r cells)

A certified width eps needs  E_{m,r} + 2t <= eps, i.e. t = (eps - E)/2.
Samples per round n is then forced, and the label cost of one round is n*r
(r models are labelled jointly on each case).

Everything is emitted as strings with six decimals (or scientific for tiny
cell counts of labels).
"""
import json, math, os

DELTA = 0.05

def rho(m, r):
    p = 1.0
    for j in range(r + 1):
        p *= (m - j) / (m + j + 1)
    return p

def info_term(m, r):
    """Upper bound on the identification width; exact zero when r == m."""
    if r >= m:
        return 0.0
    return math.sqrt(rho(m, r))

def samples_for(m, r, eps, delta=DELTA):
    """n needed so that info + 2t <= eps, or None if infeasible."""
    e = info_term(m, r)
    room = eps - e
    if room <= 0.0:
        return None
    t = room / 2.0
    n = ((r + 1) * math.log(2.0) + math.log(2.0 / delta)) / (2.0 * t * t)
    return int(math.ceil(n))

def best_design(m, eps, delta=DELTA, cap=120):
    best = None
    rmax = min(m, cap)
    for r in range(0, rmax + 1):
        n = samples_for(m, r, eps, delta)
        if n is None:
            continue
        labels = n * max(r, 1)
        if best is None or labels < best["labels"]:
            best = {"r": r, "n": n, "labels": labels,
                    "info": info_term(m, r), "t": (eps - info_term(m, r)) / 2.0,
                    "at_cap": 1 if r == rmax and rmax == cap else 0}
    return best

def main():
    out = {"delta": "%.2f" % DELTA, "rows": [], "full_audit": [], "notes": {
        "info_term": "sqrt(prod_{j=0}^{r}(m-j)/(m+j+1))",
        "stat_term": "t=sqrt(((r+1)ln2+ln(2/delta))/(2n)), width<=info+2t",
        "label_cost": "n*r (r models jointly labelled per case)",
    }}

    for m in (10, 24, 50, 100, 200):
        for eps in (0.50, 0.30, 0.20, 0.10):
            b = best_design(m, eps)
            if b is None:
                out["rows"].append({"m": m, "eps": "%.2f" % eps, "feasible": 0})
                continue
            out["rows"].append({
                "m": m, "eps": "%.2f" % eps, "feasible": 1,
                "r_star": b["r"],
                "n": b["n"],
                "labels": "%.6e" % b["labels"],
                "info_at_r": "%.6f" % b["info"],
                "t_at_r": "%.6f" % b["t"],
                "labels_per_case": b["r"],
                "at_cap": b["at_cap"],
            })

    for m in (10, 24, 50, 100, 200):
        for eps in (0.50, 0.30, 0.20, 0.10):
            n = samples_for(m, m, eps)
            if n is None:
                continue
            out["full_audit"].append({
                "m": m, "eps": "%.2f" % eps, "r": m, "n": n,
                "labels": "%.6e" % (n * m),
            })

    os.makedirs("out", exist_ok=True)
    with open(os.path.join("out", "v110b_label_budget.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, sort_keys=True)

    print("optimal joint-order design (delta=%.2f, cap=120)" % DELTA)
    print("  m     eps   r*   n        labels      info     t     cap")
    for row in out["rows"]:
        if row["feasible"]:
            print("  %-4d  %s  %-3d  %-8d %-11s %s  %s  %d"
                  % (row["m"], row["eps"], row["r_star"], row["n"],
                     row["labels"], row["info_at_r"], row["t_at_r"], row["at_cap"]))
        else:
            print("  %-4d  %s  infeasible" % (row["m"], row["eps"]))
    print("full audit (r=m) for comparison")
    for row in out["full_audit"]:
        print("  m=%-4d eps=%s n=%-10d labels=%s"
              % (row["m"], row["eps"], row["n"], row["labels"]))
    print("wrote out/v110b_label_budget.json")

if __name__ == "__main__":
    main()
