# Ramanujan conjecture for level-one Maass forms: results and verification scripts

An independent research project on the Ramanujan conjecture at a fixed prime for weight-zero Hecke–Maass cusp forms on $\mathrm{SL}_2(\mathbb{Z})$, built and maintained by [@s-enlos](https://github.com/s-enlos). It has run 50 research rounds since late December 2026.

**Bottom line: the Kim–Sarnak bound $\theta_p \le \tfrac{7}{64}$ has not been improved.** This repo sets out what was known before, what the project has proved so far, and the scripts behind the main numerical checks.

## Setting

Let $\pi$ be a weight-zero Hecke–Maass cusp form for $\mathrm{SL}_2(\mathbb{Z})$ with Satake parameters $\alpha_p^{\pm 1}$ at a prime $p$, and write

$$\lvert \alpha_p \rvert = p^{\theta_p}.$$

The Ramanujan conjecture says $\theta_p = 0$. The best known bound is $\theta_p \le \tfrac{7}{64}$ (Kim–Sarnak, 2003).

## At a glance

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/history-dark.svg">
  <img alt="Step chart of the best proved bound for theta_p over time: 1/4 Selberg 1965, 5/28 Bump-Duke-Hoffstein-Iwaniec 1992, 1/9 Kim-Shahidi 2002, 7/64 Kim-Sarnak 2003, flat since; this project's conditional 13/123 marked in 2026." src="assets/history-light.svg" width="760">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/bounds-dark.svg">
  <img alt="Bar chart of upper bounds for theta_p: 7/64 proved by Kim and Sarnak; 27/248 and 13/123 conditional; 0 is the goal." src="assets/bounds-light.svg" width="760">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/density-dark.svg">
  <img alt="Line chart: the exponent for the number of primes with theta_p at least sigma. The known bound 1 - 8 sigma stays near 0.13; this project's bound falls to about 0.008 at sigma = 7/64." src="assets/density-light.svg" width="760">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/gap-dark.svg">
  <img alt="Number line of thresholds sigma: the transfer theorem needs 3/56 (about 0.054); the density bound starts at 13/120 (about 0.108); 7/64 marked; the gap between 0.054 and 0.108 is still to close." src="assets/gap-light.svg" width="760">
</picture>

### How the pieces fit

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/routes-dark.svg">
  <img alt="Diagram of two routes to beating 7/64. Route 1: density bound (proved, conditional on one input), then a saving below sigma_0 = 3/56 (needed), then the transfer theorem (conditional). Route 2: reduction (proved), explicit core (proved), saving on the core (open)." src="assets/routes-light.svg" width="760">
</picture>

## Before and after

| Question | Known before | This project | Status |
|---|---|---|---|
| Pointwise bound | $\theta_p \le \tfrac{7}{64}$ (Kim–Sarnak, 2003) | Not improved | Open |
| How many primes have $\theta_p \ge \sigma$, for $\tfrac{13}{120} < \sigma \le \tfrac{7}{64}$ | $\ll x^{u+\varepsilon}$ in $(x,2x]$, with $u = 1 - 8\sigma$ (Rankin–Selberg) | $\ll x^{15u - \frac{28}{15} + \varepsilon}$, better on the whole range | Proved, conditional on one literature input |
| The same count at $\sigma = \tfrac{7}{64}$ | $\ll x^{1/8+\varepsilon}$ | $\ll x^{\varepsilon}$ | Proved, same condition |
| From a density bound to a pointwise bound | — | A power saving at some $\sigma_0 < \tfrac{3}{56}$ gives $\theta_p \le \tfrac{7}{64} - c$ at every odd $p$ | Conditional |
| Dual side of the Kim–Sarnak argument | Bounded trivially | Everything saves a power of $Q$ except an explicit core, and the core shrinks to $d < Q^{\xi}$ for every $\xi > 0$ | Proved |
| Hyper-Kloosterman sums | Deligne: $\lvert \mathrm{Kl}_n \rvert \le n \cdot q^{(n-1)/2}$ | An exact second-moment identity, a two-sided bilinear estimate, a large sieve in the cofactor, a high-moment bound at one modulus via Katz | Proved |
| Signed prime sums left in the core | — | Cancellation in every direction except the principal component at the integer target | One review pass |
| Each fixed pair $(\pi, p)$ | $\theta_p \le \tfrac{7}{64}$ | $\theta_p < \tfrac{7}{64}$ strictly, not uniform | One review pass |
| $p = 2$ | $2 < \lvert \lambda(2) \rvert \le 2.00575$ not ruled out | All 2202 forms in LMFDB's rigorous table ($t \le 184.92$) satisfy $\lvert \lambda(2) \rvert < 2$ | Numerical only |

## Conditional improvements of 7/64

| Hypothesis | Consequence | Status |
|---|---|---|
| $\sum_{p \le x} p^{9\theta_p} \ll x^{1+\varepsilon}$, and the twisted $E_8$ $L$-functions are entire | $\theta_p \le \tfrac{13}{123}$ | Conditional on both |
| Sums of products of two hyper-Kloosterman sums over prime moduli save $Q^{\delta}$, $0 < \delta \le \tfrac12$ | $\theta_p \le \dfrac{14 - \delta}{8(16 - \delta)}$, which is $\tfrac{27}{248}$ at $\delta = \tfrac12$ | Conditional |
| A power saving on the core of the reduction | Any $\theta_p < \tfrac{7}{64}$ uniformly | Open: this is the main target |

## Main statements

**Density bound.** For $\tfrac{13}{120} < \sigma \le \tfrac{7}{64}$ and $u = 1 - 8\sigma$,

$$\Big\lvert \lbrace\, p \in (x, 2x] : \theta_p \ge \sigma \,\rbrace \Big\rvert \ll_{\pi,\sigma,\varepsilon} x^{15u - \frac{28}{15} + \varepsilon}.$$

**Transfer.** If, for some $\sigma_0 < \tfrac{3}{56}$, the primes with $\theta_p \ge \sigma_0$ are fewer than Rankin–Selberg allows by a fixed power, then for some $c > 0$

$$\theta_p \le \tfrac{7}{64} - c \quad \text{for every odd } p.$$

**Reduction.** On the dual side of the Kim–Sarnak argument for one target, every contribution beats the trivial bound by a power of the modulus $Q$, except the terms with $d < Q^{\xi}$ and $m'$ equal to one or two large primes times a cofactor of size $Q^{o(1)}$. A power saving on this core would improve $\tfrac{7}{64}$.

## Status labels

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/status-dark.svg">
  <img alt="Bar chart of results by status: 4 proved, 3 conditional, 2 checked in one review pass, 1 numerical only, 2 open." src="assets/status-light.svg" width="760">
</picture>

- **Proved:** the complete proof is written out and has been checked line by line in at least two independent review passes.
- **Conditional:** proved from an explicitly stated hypothesis that is open or unverified.
- **One review pass:** a complete proof checked once.
- **Numerical only:** computation, never used as a step of a proof.

None of this has been refereed or checked by an outside specialist yet.

## What is still open

- Any uniform exponent below $\tfrac{7}{64}$.
- Temperedness at $p = 2$.
- A power saving on the core of the reduction. Every route tried so far stops at an open problem: horizontal correlations of hyper-Kloosterman sums, or poles of $L(s, \mathrm{Sym}^8 \pi \otimes \chi)$ in the critical strip.

## How AI models helped

AI models were a big helping hand on this project:

- working through long calculations with Kloosterman and hyper-Kloosterman sums, and checking each step
- catching mistakes early: the project keeps a correction ledger with more than 100 fixes
- writing and running the Python scripts in `scripts/`
- reading papers and checking each borrowed result against the original source
- keeping the manuscript, the dependency graph and the status of every statement organised

### Why this matters beyond the math

The way of working here can be reused well outside number theory: every claim carries a status label, every number has a script, and every correction is logged. Developers and researchers working on hard technical problems can use the same pattern with AI models to move faster without losing track of what has actually been checked.

## Scripts

| Folder | Contents |
|---|---|
| `scripts/core/density` | Checks for the density bound and the transfer: Gauss-sum identities, small-modulus cases, exponent windows. |
| `scripts/core/cross-modulus` | Kloosterman cross-modulus experiments: moments in short intervals, small arguments, lattice terms, Gram matrices. Saved outputs are included. |
| `scripts/core/referee` | Independent checks of the exponents and lemmas. |

Each script runs on its own with Python 3 (some need numpy), for example `python3 scripts/core/density/gauss.py`.

## Contact

Open an issue on this repository.
