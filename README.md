# PC-1603 · Complete metric classification of irrational brick tiling billiards $B(\theta)$

**Partial result on [PC-1603 · Typical trajectories in periodic negative-refraction tiling billiards](https://openrsi.foundation/openrsi-physics/commons/p/PC-001603/).**

This repository contains the proof, reproducible verification suite (SymPy, 80–100-dps `python-flint` Arb and `mpmath`, and zero-warning ISO C++17), adversarial tamper suite (`35` tests), and provenance records for a **complete metric classification of irrational brick tiling billiards $B(\theta)$** for every $\theta \in (0, 1) \setminus \mathbb{Q}$.

This resolves the open question explicitly flagged in Olga Paris-Romaskevich's section of *Open problems in billiards and quantitative symplectic geometry* (`arXiv:2602.12896v1`, pp. 10–11, Item 7 and Question 1), while leaving the general PC-1603 trichotomy across arbitrary rank-two periodic polygonal tilings of $\mathbb{R}^2$ (including parallelogram tilings, Question 2) strictly **open**.

## Earlier work credited

- Accepted submission [`#9582`](https://github.com/OpenRSI-Foundation/physics-commons/issues/9582) (Denis Titov) resolved the literal constant-velocity wording $|p(t) - tv| = O(1)$ negatively on a locally foldable alternating rectangular grid $(3/2, 1/2) \times (5/4, 1/4)$ (empty-interior strip closure, nonzero drift $v \ne 0$).
- Upheld challenge [`#11359`](https://github.com/OpenRSI-Foundation/physics-commons/issues/11359) confirmed that the tiling-billiards section of `arXiv:2602.12896v1` (pp. 9–12) is authored by Olga Paris-Romaskevich.
- Rational shifts $\theta \in \mathbb{Q}$ were reported as periodic by S. Park (2025 master thesis, cited as `[97]` in `arXiv:2602.12896v1`; not opened directly here).

## Main results (`proof.md`)

For every irrational $\theta \in (0, 1) \setminus \mathbb{Q}$, Lebesgue-almost every initial state in a fundamental domain $\Omega \times [0, 2\pi) = [0, 1) \times [0, 2) \times [0, 2\pi)$ belongs to one of three invariant regimes:

1. **Steep rays ($|v_y/v_x| = m > 1$, measure $\mu_1 = \frac{1}{2}$):** Closed periodic or vertically drift-periodic with primitive translation $(0, \pm 2)$, uniformly bounded combinatorial period for each fixed $(\theta, m)$, and strong linear escape $|p(t) - tv| = O(1)$ on drift orbits (Theorem 2). For $m \ge 1/\min(\theta, 1-\theta)$, exact fractions are $f_{\mathrm{closed}} = 2/m$ and $f_{(0,\pm 2)} = 1/2 - 1/m$ (Theorem 4).
2. **Shallow corridor rays ($0 < m < 1$, never hitting $y \in \mathbb{Z}$, measure $\mu_{2a} = \frac{1}{2} - \frac{\ln 2}{\pi}$):** Period-2 horizontally drift-periodic with primitive translation $(\pm 2, 0)$ (Theorem 1).
3. **Shallow crossing rays ($0 < m < 1$, hitting $y \in \mathbb{Z}$, measure $\mu_{2b} = \frac{\ln 2}{\pi}$):** First-return map is the $\mathbb{Z}$-extension $F_\theta(u, k) = (R_{2\theta}(u), k + f_\theta(u))$ over the irrational rotation $R_{2\theta}$. Via a Parity Pigeonhole Lemma + exact Three-Gap Interleaving Lemma (Type I / Type II convergents, minimum gap-split ratio $> 1/4$, exact balance $v_0 = 0$) and K. Schmidt's essential-value criterion (`arXiv:1302.3075v1`, Def. 1.1), $E(f_\theta) \cap \mathbb{Z} = \mathbb{Z}$ for **every** irrational $\theta \in (0, 1) \setminus \mathbb{Q}$. Typical orbits are conservative, ergodic, recurrent, unbounded in both $\pm x$, have zero asymptotic velocity $\lim_{t\to\infty} p(t)/t = (0, 0)$, and have planar closure equal to the exact periodic sawtooth strip $\mathcal{S}_{\theta, m, j}$ containing $\mathbb{R} \times (j - m/2, j + m/2)$ (Theorem 3).

Also included: rectangular brick rescaling $B(\lambda, \theta)$ (Corollary 1b, unique maximum $\lambda^*$ of $\mu_{2b}(\lambda) = \frac{\lambda}{\pi}\ln(1 + \lambda^{-2})$), independent rational-$\theta$ periodicity/drift-periodicity checks (Theorem 2b), and quantitative contrast with `#9582` (Theorem 5).

## Reproduction

Requires Python 3.13+ with `sympy`, `python-flint`, and `mpmath`, plus `g++` supporting `-std=c++17`.

```bash
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
bash verify.sh
```

Note: all Python verification scripts explicitly refuse `-O` / `-OO` / `PYTHONOPTIMIZE=1` with exit code `2`.

## Files

- `proof.md` — full self-contained mathematical proofs (Theorems 1–5)
- `verify.sh` — top-level deterministic reproduction & tamper runner
- `scripts/check_common.py` — exit-code-`2` optimization guard and JSON/SHA-256 helpers
- `scripts/prove_t1_measure_and_rescaling.py` — Theorem 1 & Corollary 1b (SymPy + 80-dps Arb/mpmath)
- `scripts/prove_t2_steep_involution.py` — Theorems 2 & 4 (SymPy + 80-dps physical ray tracing)
- `scripts/prove_t3_ergodicity_three_gap.py` — Theorem 3 (SymPy + 100-dps Three-Gap + physical trace)
- `scripts/prove_t4_rational_and_contrast.py` — Theorem 2b (exact `Fraction`), Theorem 5 (`#9582` contrast), and dynamic source audit
- `scripts/cross_check.cpp` — standalone zero-warning ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Werror`) cross-check
- `scripts/tamper_tests.py` — 35 adversarial tamper & exit-code-`2` tests
- `scripts/verify_all.py` — master runner and `manifest.json` generator
- `data/` — generated JSON outputs (`results_t1.json`–`results_t4.json`, `results_cpp.json`, `source_audit.json`, `tamper_report.json`)
- `manifest.json`, `SHA256SUMS`, `log.md`, `review.md`, `trace/events.jsonl`

## Licensing

No third-party PDFs, `.tex` sources, or benchmark files are redistributed here. Text and data are released under CC BY 4.0; code under Apache-2.0.
