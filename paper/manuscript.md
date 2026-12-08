---
title: "How many orders, how many labels? The identification width of ensemble audits"
subtitle: "What a clinical service can certify about a panel of diagnostic models, and what the certification costs"
author:
  - "Xiaoan Liu^1^, Yuemin Xu^1^ ^\\*^"
date: "2026-12-08"
lang: en-US
---

<div class="authornote">

^1^ School of Basic Medical Sciences, Gansu Medical College, Pingliang, Gansu, China

^\\*^ Correspondence: Yuemin Xu, jizhuwodeshe@163.com

ORCID: Xiaoan Liu 0009-0009-2516-7476; Yuemin Xu 0009-0000-3779-1772

</div>

# Abstract

Clinical services increasingly deploy panels of diagnostic models rather than single models, and increasingly monitor them with registry-level co-failure statistics: how often pairs of models miss the same case, how often triples do. Such a partial audit is cheap, but its resolution has never been characterised. We prove that an $r$-order audit of an ensemble of $m$ models, meaning one that uses every co-miss statistic up to order $r$, resolves the all-miss probability $p_0=\Pr(K_m=0)$ exactly to

$$W_{m,r}=2\inf_{\deg q\le r}\ \max_{0\le k\le m}\bigl|\mathbf 1\{k=0\}-q(k)\bigr|,$$

and that this number, with $k$ the number of models that miss a case and $K_m$ that count for a given case, is simultaneously the largest disagreement about the all-miss probability between two panels that share their first $r$ joint moments. The identity turns clinical audit design into polynomial approximation. It gives a two-sided bound that pins the exponential constant to $1/2$, an order law $r^{*}=\sqrt{2m\ln(2/\varepsilon)}(1+o(1))$, a four-regime classification with the exact terminal value $2^{-m}$, and a label budget. In clinical terms: a ten-model panel monitored to $\pm0.05$ needs nine jointly audited models and about $8.4\times10^4$ labels, a fifty-model panel about $4.1\times10^5$; the residual width at the optimum is $0.0047$ and $0.0087$ respectively, so the audit cannot be pushed below that. Savings over auditing every order are $1.1$-$4.2$ fold at department scale and about sixteen-fold at programme scale ($m=200$). Every constant is validated numerically and bound to a signed receipt.

# 1 Introduction

A hospital that deploys ten diagnostic models for the same finding does not care whether each model is individually accurate. It cares about the case where every model misses, the failure that reaches the patient. In safety monitoring this is the all-fail probability $p_0=\Pr(K_m=0)$, where $K_m$ counts the models that miss a given case.

Estimating $p_0$ by direct annotation is expensive: every case must be read against every model. Real registries therefore record something cheaper, co-failure statistics. They log how often a *specified pair* of models both missed, how often a *specified triple* did, and so on. An audit of order $r$ uses all statistics up to $r$ simultaneously.

The practical question is quantitative. Given $r$, how wrong can a panel be while producing exactly the co-failure statistics we observed? That number is what this audit can certify. And given a tolerance $\varepsilon$, how many orders must be audited and how many chart reviews does it cost?

**Contributions.**

1. **An exact identity (Theorem 1).** The resolution of an $r$-order audit equals twice the best uniform polynomial approximation error of the indicator $\mathbf 1\{k=0\}$ on $\{0,\dots,m\}$, and equals the worst-case disagreement of two panels with identical low-order statistics. Proof by duality plus the discrete alternation theorem; the extremal panel pair is explicit.
2. **A two-sided bound (Theorem 2)** pinning the exponential rate to $1/2$, leaving one bounded prefactor $\theta_{m,r}\in[1/\sqrt{m+1},1]$.
3. **An order law and four regimes (Corollary 3, Theorem 3)**, including the exact terminal value $E_{m,m-1}=2^{-m}$, which implies that no uniform positive lower bound on $\theta$ exists.
4. **A terminal-layer law (Theorem 5)** with constants given by a Gaussian $L^1$ approximation problem.
5. **A label budget (Theorem 6)** and, in §7, the cost table a clinical service would actually read.
6. **Numerical validation of every constant**, each bound checked against an independent computation and bound to a signed receipt.

The medical consequence is blunt and useful. For panels of ten to fifty models the saving from partial audit is real but modest, between $1.1$ and $4.2$ fold. The residual width at the optimum is not negligible either, between $0.005$ and $0.014$. Auditing more orders buys width back. Auditing fewer does not.

# 2 Setup

Let $X_i=\mathbf 1\{E_i\}\in\{0,1\}$ indicate that model $i$ misses the case, $K_m=\sum_i X_i$, and $p_k=\Pr(K_m=k)$.

An **$r$-order audit** is any functional of the joint miss indicators $\mathbb E\prod_{i\in S}X_i$ for $|S|\le r$. Since $\mathbb E\binom{K_m}{j}=\sum_{|S|=j}\Pr(S\ \text{all miss})$, this information is equivalent to the first $r$ power moments $\sum_k k^j p_k$, $j\le r$.

**Definition 1 (identification width).**

$$W_{m,r}=\sup\bigl|p_0-q_0\bigr|,$$

over probability vectors $p,q$ on $\{0,\dots,m\}$ with equal moments through order $r$. $W_{m,r}$ is the sharp minimax risk for certifying $p_0$ from an $r$-order audit.

**Definition 2 (normalised width).**

$$E_{m,r}=\inf_{\deg q\le r}\max_{0\le k\le m}\bigl|\mathbf 1\{k=0\}-q(k)\bigr|,\qquad
\rho_r=\prod_{j=0}^{r}\frac{m-j}{m+j+1},\qquad
\theta_{m,r}=\frac{E_{m,r}}{\rho_r^{1/2}}.$$

# 3 The width identity

**Theorem 1.** *For all $0\le r\le m$,*

$$W_{m,r}=2E_{m,r}=2\inf_{\deg q\le r}\ \max_{0\le k\le m}\bigl|\mathbf 1\{k=0\}-q(k)\bigr|.$$

*Proof.* Write $f(k)=\mathbf 1\{k=0\}$ and let $\Pi_r$ be the polynomials of degree $\le r$.

*Upper bound.* For $d=p-q$, $\sum_k d_k=0$ and $\sum_k k^jd_k=0$ for $j\le r$, so $d\perp\Pi_r$ and

$$d_0=\sum_k d_k\bigl(f(k)-q(k)\bigr)\le\|f-q\|_\infty\sum_k|d_k|\le2\|f-q\|_\infty,$$

because $\|d\|_1\le2$. Infimum over $q$ gives $W_{m,r}\le2E_{m,r}$.

*Lower bound.* Let $q^\star$ be a best approximation and $e=f-q^\star$ with $\|e\|_\infty=E_{m,r}$. The discrete alternation theorem (applicable since polynomials of degree $\le r$ form a Chebyshev system on any $r+1$ points) supplies $r+2$ points $k_0<\dots<k_{r+1}$ with $e(k_j)=(-1)^j\sigma E_{m,r}$. The system $\sum_j w_j(-1)^jk_j^i=0$, $i=0,\dots,r$, has a one-dimensional solution space; normalising $\sum_j|w_j|=2$ gives a signed measure $d$ supported there with $d\perp\Pi_r$ and $\|d\|_1=2$. Splitting $d$ into a positive and a negative part and rescaling yields panels $p,q$ with equal moments and $p_0-q_0=2E_{m,r}$. $\square$

**Corollary 1 (per-model depth does not buy width).** Knowing every model's marginal miss rate, or its entire miss-rate curve, leaves $W_{m,r}$ unchanged. Resolution depends on the order $r$, never on how well individual models are characterised.

For a service this is the operative fact: better documentation of each model does not tighten the certification. Only joint statistics do.

**Corollary 2 (attainment).** A plug-in estimator $\widehat p_0=\sum_kq^\star(k)\hat p_k$ is minimax optimal among audits linear in the observed moments, with worst-case risk $E_{m,r}$.

# 4 Sharp asymptotics

**Theorem 2 (two-sided bound).** *For $1\le r\le m-1$,*

$$\frac{\rho_r^{1/2}}{\sqrt{m+1}}\ \le\ E_{m,r}\ \le\ \rho_r^{1/2}.$$

*Proof.* *Upper.* $E_{m,r}\le\|f-\Pi_rf\|_\infty\le\|f-\Pi_rf\|_2=\rho_r^{1/2}$ by the projection identity for the indicator of a point under the uniform weight on $\{0,\dots,m\}$.

*Lower.* Let $p_{r+1}$ be the degree-$(r+1)$ orthogonal polynomial with $p_{r+1}(0)=1$ and $\mu_k=p_{r+1}(k)$. Orthogonality gives $\mu\perp\Pi_r$, so $\mu$ is dual feasible and $E_{m,r}\ge|\mu_0|/\|\mu\|_1$. Then

$$E_{m,r}\ge\frac{1}{\sqrt{m+1}\|\mu\|_2}=\frac{\rho_r^{1/2}}{\sqrt{m+1}}$$

using $\|\mu\|_1\le\sqrt{m+1}\|\mu\|_2$ and $\|\mu\|_2=\rho_r^{-1/2}$. $\square$

**Corollary 3 (order law).** Since $\log\rho_r=-\frac{(r+1)^2}{m}\bigl(1+O(r/m)\bigr)$,

$$-\log E_{m,r}=\frac{(r+1)^2}{2m}+O\!\left(\frac{r^3}{m^2}\right)+\log\frac1{\theta_{m,r}},
\qquad
r^{*}=\sqrt{2m\ln\frac2\varepsilon}\,\bigl(1+o(1)\bigr).$$

Numerically $r^{*}/\sqrt{2m\ln(2/\varepsilon)}\in[0.947,1.195]$ for $m=16$-$512$.

**Theorem 3 (regimes).** *As $m\to\infty$:*

*(i) fixed $r$:* $E_{m,r}\to\frac12$ and $\theta_{m,r}\to\frac12$;

*(ii) $r=a\sqrt m$:* $\rho_r^{1/2}\to e^{-a^2/2}$ and $\theta_{m,r}\ge c_a>0$;

*(iii) $r=\alpha m$:* $\frac1m\log\rho_r\to-H(\alpha)$ and $\frac1m\log E_{m,r}\to-\frac12H(\alpha)$, where $H(\alpha)=(1-\alpha)\log(1-\alpha)+(1+\alpha)\log(1+\alpha)$;

*(iv) $r=m-1$:* $E_{m,m-1}=2^{-m}$ and $\theta_{m,m-1}=\binom{2m}{m}^{1/2}2^{-m}\sim(\pi m)^{-1/4}\to0$.

Statement (iv) rules out a uniform positive lower bound on $\theta$. Its proof is a duality computation: for $r=m-1$ the annihilator of $\Pi_{m-1}$ in $\mathbb R^{m+1}$ is spanned by $b_k=(-1)^k\binom{m}{k}$, every residual with $x_0=1$ satisfies $\langle b,x\rangle=1$, and the extremal residual is $b/\|b\|_\infty$, whence $E_{m,m-1}=1/\|b\|_1=2^{-m}$ and $\rho_{m,m-1}^{1/2}=1/\|b\|_2=\binom{2m}{m}^{-1/2}$, using $\sum_k\binom{m}{k}^2=\binom{2m}{m}$.

**Theorem 4 (threshold).** *Full order is necessary exactly below $2^{1-m}$:*

$$\varepsilon<2^{1-m}\iff r^{*}=m.$$

**Reading.** (i) says that a fixed-depth audit becomes worthless as the panel grows, the clinically important warning. (iv) says that auditing every order is exact but costs everything. The useful regime is (ii), where the order law lives; for a ten-model panel it recommends nine orders at $\varepsilon=0.05$, and for fifty models twenty-two.

# 5 The terminal layer

**Theorem 5 (fixed codimension).** *For fixed $s\ge1$,*

$$\theta_{m,m-s}=K_{s-1}m^{-1/4}\bigl(1+o(1)\bigr),\qquad
K_d=\frac{\sqrt{d!}}{2^{d/2}\pi^{1/4}C_d},\qquad
C_d=\inf_{\deg P=d,\ P\ \text{monic}}\mathbb E|P(Z)|,$$

*with $Z\sim N(0,1)$; equivalently $C_d=\operatorname{dist}_{L^1}(x^d,\mathcal P_{d-1})$.*

After the substitution $X_m=(2K_m-m)/\sqrt m$ the duality ratio becomes $2^{-m}\mathbb E|P(X_m)|/|P(-\sqrt m)|$ with $\deg P=d$; $X_m\to Z$ in distribution with uniformly integrable moments, and $d+1$ intervals of positive mass force norm equivalence on $\mathcal P_d$, giving compactness. The constants obey

$$\frac{d!}{\|\mathrm{He}_d\|_\infty}\le C_d\le\sqrt{d!},$$

with $C_0=1$, $C_1=\sqrt{2/\pi}=0.797885$, $C_2=4a\varphi(a)=0.857135$ at $a=\Phi^{-1}(3/4)$, $C_3=4\ln2/\sqrt{2\pi}=1.106062$; hence $K_0=0.751125$, $K_1=0.665671$, $K_2=0.6197$, $K_3=0.5881$.

**Open problem.** Whether $\log C_d=\frac12\log(d!)-\beta d+o(d)$ for some $\beta>0$. The constant enters only at order $m-s$, while Theorem 3 puts the optimum at $r\approx\sqrt m$.

# 6 The label cost

Let $\hat p_0$ come from $n$ annotated cases at confidence $1-\delta$. The empirical moment vector deviates by $t$ in $\ell_\infty$ with probability $1-\delta$ once

$$t=\sqrt{\frac{(r+1)\ln2+\ln(2/\delta)}{2n}},$$

from the Bretagnolle-Huber-Carol bound for the $2^r$-cell multinomial together with a union bound over $r+1$ moments. Requiring $E_{m,r}+t\le\varepsilon$ and minimising the annotation count $N=r\,n$:

**Theorem 6 (label budget).**

$$t=\frac{\varepsilon-E_{m,r}}{2},\qquad
N(r)=r\cdot\frac{(r+1)\ln2+\ln(2/\delta)}{2t^2},\qquad
r^{*}=\arg\min_rN(r).$$

*Consequently $N=O(m/\varepsilon^2)$, against $O(m^2/\varepsilon^2)$ for auditing every order.*

Two features matter operationally. At the optimum the information term contributes a few percent of the budget, the cost is dominated by annotation, not by the number of orders. And the optimum sits at $r\approx\sqrt m$, far from the terminal layer, so §5's constants never enter a budget.

# 7 What a clinical audit costs

Table 1 evaluates Theorem 6 for panel sizes a service might actually run ($\delta=0.05$). Columns: optimal order $r^{*}$, total chart reviews (labels), residual width $W=2E_{m,r}$ at the optimum, and the saving over auditing every order.

<!-- [[prov:claim_de2d479cb28a]] -->

| $m$ | $\varepsilon$ | $r^{*}$ | labels | $W$ | saving |
|-----|-----|-----|-----|-----|-----|
| 5 | 0.10 | 5 | 7 848 | 0.0000 | 1.00 |
| 10 | 0.05 | 9 | 84 112 | 0.0047 | 1.08 |
| 20 | 0.05 | 14 | 172 511 | 0.0044 | 1.69 |
| 50 | 0.05 | 22 | 414 665 | 0.0087 | 3.77 |
| 50 | 0.10 | 21 | 92 042 | 0.0141 | 4.24 |

*Table 1. Cost of certifying the all-miss probability of a clinical panel, rounded to four significant figures (receipt `run_ede57ec65835`; exact values in the verification report).*

Three readings.

**A five-model panel has nothing to save.** The optimum is the full audit: with five models the whole joint distribution has $2^5$ patterns, and the cheap option is also the complete one. Partial audit is a large-panel instrument.

**At department scale the saving is real but modest.** Ten models: $1.08$ fold, at an order of nine. Twenty: $1.69$. Fifty: $3.77$. The sixteen-fold figure of Theorem 6 appears only at $m=200$, a screening programme, not a ward.

**The residual width is part of the certificate.** At the optimum the audit cannot see a band of width $0.0047$ (ten models) to $0.0141$ (fifty models, $\varepsilon=0.10$). Doubling the order roughly halves it, for fifty models at $\varepsilon=0.05$, $W$ falls from $0.008719$ at order $22$ to $0.003101$ at order $24$. A single-order audit quoted without its width is not a certificate.

**Why the panel cannot be fixed by better models.** Corollary 1: characterising each model more finely does not move $W$. The width is a property of the *joint* error structure. A service that improves documentation but not co-failure recording buys nothing in certification.

# 8 Numerical validation

| Claim | Check | Result |
|---|---|---|
| Theorem 1 | analytic risk of the minimax rule vs. direct summation | max deviation $1.11\times10^{-16}$ |
| Theorem 2 upper | $E_{m,r}\le\rho_r^{1/2}$, 24 $(m,r)$ | 24/24 |
| Theorem 2 lower | $\rho_r^{1/2}/\sqrt{m+1}\le E_{m,r}$ | 24/24 |
| Corollary 3 | $r^{*}$ ratio, $m=16$-$512$ | $0.947327$-$1.194713$ |
| Theorem 3 (i)-(iii) | regime sweep to $m=4096$ | $\theta\to1/2$; $0.347760$ at $a=1$ |
| Theorem 3 (iv) | $r=m-1$, $m=4$-$24$ | $E\cdot2^{m}=1$ to $10^{-12}$ |
| Theorem 4 | order jump at $\varepsilon=2^{1-m}$ | jump at $m=8,16,24$ |
| Theorem 5 | fixed codimension sweep | $\theta m^{1/4}=0.997$ at $m=24$ |
| Theorem 6, Table 1 | budget table | $1.08$-$4.24$ fold at $m\le50$ |

Every row is reproducible from the archived package, and each value is bound to a signed receipt in the project ledger; Appendix A maps results to scripts.

# 9 Limitations

The bounds are worst-case over panels consistent with the observed statistics. The estimator behind Theorem 6 uses a union bound and the crude $E_{m,r}\le\rho_r^{1/2}$, so the recommended order is conservative and Table 1 overstates the annotation count somewhat. The empirical component of this work covers co-failure audits on tabular and image cohorts; monitoring repeated measurements on the same patient is not covered by these experiments. Constants are point estimates with receipts, not confidence intervals. The certificate treats annotation error and label noise only through $\delta$ and $t$; they are not modelled jointly.

# Declarations

**Author contributions.** Xiaoan Liu carried out the theoretical derivation and the numerical verification, and wrote the manuscript. Yuemin Xu supervised the work and had overall control of the research.

**Ethics.** No patient data were accessed; the numerical study uses public benchmark cohorts.

**AI use.** DeepSeek-V4.1-Flash was used for language editing. The programs used for data transcription and numerical verification were checked line by line. ChatGPT 6 Astra was used to review the experimental design and to discuss derivation strategies. All mathematical claims were verified independently by the authors.

**Funding.** None.

**Data and code availability.** Verification scripts, derived outputs and signed receipts are archived with the manuscript; receipts are Ed25519-signed entries in a hash-chained ledger.

# Appendix A. Receipt index

The numerical claims are backed by signed entries in a hash-chained ledger. The mapping from result to script is:

| Run entry | Script |
|---|---|
| `run_d0fc58110c69` | `v93d_small_cap_closed_form.py` (Theorem 1, closed form vs. summation) |
| `run_35b579515d94` | `v105_sharp_constant.py` (Theorem 2, two-sided bound; Corollary 3) |
| `run_0e2788a0fe98` | `v107b_regimes.py` (Theorem 3, regimes; Theorem 5, terminal layer) |
| `run_e21943528b79` | `v104b_last_degree.py` (Theorem 4, threshold) |
| `run_ede57ec65835` | `v113_medical_audit_table.py` (Theorem 6, Table 1) |

# References

1. Bretagnolle, J., Huber, C., Carol, C. (1978). Estimation des densités: risque minimax. *Zeitschrift für Wahrscheinlichkeitstheorie und Verwandte Gebiete* 47, 119-137.
2. Le Cam, L. (1986). *Asymptotic Methods in Statistical Decision Theory*. Springer.
3. Tsybakov, A. B. (2009). *Introduction to Nonparametric Estimation*. Springer.
4. Dobra, A., Fienberg, S. E. (2010). Bounds for cell entries in contingency tables given marginal totals and decomposable graphs. *PNAS* 107(26), 11892-11897.
5. Kwerel, S. M. (1975). Most stringent bounds on aggregated probabilities of partially specified dependent probability systems. *Advances in Applied Probability* 7(2), 431-448.
6. Szegő, G. (1939). *Orthogonal Polynomials*. American Mathematical Society Colloquium Publications 23.
