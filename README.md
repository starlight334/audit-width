# audit-width

Code, proofs and derived data for

> **How many orders, how many labels? The identification width of ensemble audits**
> Xiaoan Liu, Yuemin Xu (corresponding)

Archived preprint: [10.5281/zenodo.24978768](https://doi.org/10.5281/zenodo.24978768) (concept DOI, always resolves to the latest version)

A partial audit of a model ensemble, as run by a clinical service, sees only low-order joint error statistics. This repository gives the exact resolution of such an audit, its sharp asymptotics in three regimes, and the label cost of reaching a target tolerance — including the cost table a department would read: for 10 to 50 diagnostic models, 8.4×10⁴ to 4.1×10⁵ chart reviews and a 1.1 to 4.2 fold saving over auditing every order.

## Versions

| Version | Date | Change |
|---|---|---|
| 0.2.1 | 2026-12-09 | wording of several sentences revised; results and numbers unchanged |
| 0.2.0 | 2026-12-08 | first public release |

## What is here

| Path | Contents |
|---|---|
| `paper/manuscript.md` | manuscript source (Markdown with TeX math) |
| `paper/manuscript.docx` | build for circulation |
| `paper/manuscript.pdf` | 8-page preprint build |
| `code/` | verification scripts (see `code/README.md`) |
| `data/` | derived outputs quoted in the manuscript; each file names the receipt that produced it |

## The four statements

1. **Width identity.** For $m$ members and order $r$,
   $W_{m,r}=2\inf_{\deg q\le r}\max_{0\le k\le m}|\mathbf 1\{k=0\}-q(k)|$,
   and this equals the largest disagreement about the all-fail probability between two ensembles with the same first $r$ joint moments.
2. **Two-sided bound.** $\rho_r^{1/2}/\sqrt{m+1}\le E_{m,r}\le\rho_r^{1/2}$ with $\rho_r=\prod_{j=0}^{r}(m-j)/(m+j+1)$; hence the order law $r^{*}=\sqrt{2m\ln(2/\varepsilon)}(1+o(1))$.
3. **Regimes.** Fixed order is asymptotically worthless, $r=a\sqrt m$ is the useful regime, $r=\alpha m$ decays at rate $H(\alpha)/2$, and $r=m-1$ is exactly $2^{-m}$; consequently no uniform positive lower bound on the prefactor exists.
4. **Label cost.** $N=O(m/\varepsilon^2)$ against $O(m^2/\varepsilon^2)$ for full auditing — a factor 16.6 at $m=200$, $\varepsilon=0.10$.

## Reproducing

```bash
python code/v103_two_sided_bound.py     # Theorem 2 and Corollary 3
python code/v105_sharp_constant.py      # Theorem 2 constants
python code/v107b_regimes.py            # Theorem 3
python code/v110b_label_budget.py       # Theorem 6
python code/v113_medical_audit_table.py # Table 1 (clinical cost)
```

Every number quoted in the manuscript is produced by one of these scripts and bound to a signed receipt; Appendix A of the paper maps results to scripts.

## Citation

```bibtex
@misc{liu2026auditwidth,
  title     = {How many orders, how many labels? The identification width of ensemble audits},
  author    = {Liu, Xiaoan and Xu, Yuemin},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24978768},
  url       = {https://doi.org/10.5281/zenodo.24978768},
  note      = {Preprint}
}
```
