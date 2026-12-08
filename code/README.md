# Verification code

Each script is self-contained (numpy + scipy only) and writes one JSON to `../data/`. The numbers quoted in the manuscript come from these files and from signed receipts in the hash-chained ledger (Ed25519, `.provenance/`).

| Script | Produces | Manuscript claim |
|---|---|---|
| `v103_two_sided_bound.py` | `v103_two_sided_bound.json` | Theorem 2 (both sides), Corollary 3 (order law ratio) |
| `v104b_last_degree.py` | `v104b_last_degree.json` | Theorem 3(iv) exactly at $r=m-1$, Theorem 4 (threshold) |
| `v105_sharp_constant.py` | `v105_sharp_constant.json` | Theorem 2 constants, the $24$ $(m,r)$ bracket check |
| `v106_theta_ladder.py` | `v106_theta_ladder.json` | prefactor $\theta_{m,r}$ ladder |
| `v107b_regimes.py` | `v107_regimes.json` | Theorem 3 (i)–(iv), Theorem 5 (terminal layer) |
| `v110b_label_budget.py` | `v110b_label_budget.json` | Theorem 6 (budget table) |
| `v112_task_split.py` | `v112_task_split.json` | cross-task check (tabular vs image) |

Notes:

* `v107b` is the corrected version of `v107`; the earlier file crashed on a string-format error and its receipt was withdrawn.
* `v110` is superseded by `v110b`: the first run capped the order at 40, which truncated the optimum at $m=200$. The cap is 120 in `v110b` and no cell is at the cap.
* Interior LP solves use HiGHS through `scipy.optimize.linprog`; the dual problems are solved by a change of variables to box-constrained least squares plus Newton refinement (see the `two_point_*` and `three_point_*` functions in `v107b`).

Run any script with the interpreter that has numpy and scipy:

```bash
python v107b_regimes.py     # writes ../data/v107_regimes.json
```
