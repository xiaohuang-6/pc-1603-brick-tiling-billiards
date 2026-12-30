# Research and Verification Log — PC-1603 (Irrational Brick Tiling Billiards)

All timestamps in UTC (`2026-12-29` to `2026-12-30`).

## 1. Prior-work and live problem audit
- Read live problem card `PC-1603` (`PC-001603`) and queried `OpenRSI-Foundation/physics-commons` (`--state all`) for `PC-1603`, `PC-001603`, `tiling billiards`, and `negative refraction`.
- Found accepted submission `#9582` by Denis Titov (`c2e8f9578d57a68c53f44f0bb2e19cf295d09773`): proved unbounded `|p(t) - tv|` with empty-interior strip closure and nonzero drift velocity on a locally foldable alternating rectangular grid `(3/2, 1/2) x (5/4, 1/4)`. Explicitly left open the geometric strip version and the broader Question 1 classification.
- Found upheld challenge `#11359` on `PC-8391`: clarified that the tiling-billiards section of `arXiv:2602.12896v1` (pp. 9–12) is authored by Olga Paris-Romaskevich (not Albach et al.).
- Downloaded 9 primary PDFs to a private cache outside this repository, extracted text, rendered key pages to PNGs, and visually inspected `arXiv:2602.12896v1` (cover, pp. 9–12), `arXiv:1804.00181v4` (p. 1, Def. 5 p. 10, Def. 6 p. 11), `arXiv:2603.25654v1` (p. 1, Theorem A p. 3), `arXiv:2402.15765v1` (p. 1), `arXiv:1302.3075v1` (Def. 1.1 p. 4, pp. 10–11), and `arXiv:2102.10201v1` (p. 1).
- Verified Crossref DOIs for Davis & Hooper (2018), Baird-Smith et al. (2024), Hubert & Paris-Romaskevich (2022), Jay (2025), Oren (1983), Atkinson (1976), Schmidt (1977), Kesten (1966), and Pask (1990). Did not open S. Park (2025 master thesis); cited strictly as `[97]` in `arXiv:2602.12896v1`.

## 2. Derivation and caught bugs
1. **Regime 2b envelope (sawtooth, not flat rectangle):** Initial rough sketch wrote `R x [j - m, j + m]`; checking individual tent peaks `(k+1, j + m(1-u))` showed the exact closure is the periodic sawtooth strip `S_{theta, m, j}` with upper envelope `j + m(1 - dist(x, Z))` and lower envelope `j - m(1 - dist(x, Z + theta))`, whose interior contains `R x (j - m/2, j + m/2)`. Verified to `< 0` violation (`env = -7.16e-5`) across 100-dps physical traces.
2. **Three-Gap `p_{k-1}` parity bug caught by adversarial test:** Initial draft required only `p_k` odd and `q_{k-1}` odd. Testing `alpha = pi - 3`, `q = 106`, `q_prev = 7` produced `min_pair_ratio = 0.00170` because `p_1 = 1` was odd, introducing a `+1/2` shift in `-(q_{k-1}/2)*alpha`! Diagnosed immediately and replaced with the exact `GL_2(F_2)` Parity Pigeonhole Lemma: **Type I** `(p_{k-1}, q_{k-1}) = (0, 1) mod 2` or **Type II** `(p_{k-1}, q_{k-1}) = (1, 0), (p_k, q_k) = (1, 1) mod 2` with `a_{k+1} >= 2`. Re-verified across 37 irrationals (including Type-II-only `[0; 1, 1, 2, 2, 2, ...]`), yielding `43/43` Type I (`min = 0.25791 > 0.25`) and `18/18` Type II (`min = 0.27323 > 0.25`), zero failures.
3. **`prove_t1` precision and `arb.str` formatting bug caught before Slurm execution:** Replaced `float(sp.N(...))` with full 85-digit `sp.N(..., 85)` passed to `flint.arb(str(...))`, and added `radius=False` when passing `arb.mid()` to `mpmath.mpf(...)`.
4. **Rational steep-orbit glide-reflection fixed point caught in Slurm run 1 (`64172436`):** `prove_t4_rational_and_contrast.py` raised `AssertionError: unexpected dj=1 for 1/5, a=4/5`. Inspecting `u0 = 1/10` revealed a genuine glide-symmetric fixed point `T_W(p) = p` in `R` (`V+ H+ H- H+ H-` returning to `u = 1/10` with `dj = +1`, primitive lattice translation `G^2 = (0, +2)`!), while `u0 = 1/5` hit a vertex at step 4 (`u = 0`). Fixed `exact_rational_brick_1` to classify glide-fixed returns (`dj = ±1`, primitive translation `(0, ±2)`) separately and skip vertex-hitting rays.
5. **Initial exploratory `brick_exact_R` filter bug (`s0 = -1`):** Early ad hoc check required `(j & 1) == 0` when entering row `-3` going down (`y = -2` has `j = -3`, odd). Fixed to check `int(round(y)) % 2 == 0` in both `prove_t2_steep_involution.py` and `scripts/cross_check.cpp`.
6. **Hardcoded convergent indices removed from `cross_check.cpp`:** Replaced manually typed `(p, q, q_prev)` triples (one Fibonacci triple had `(p_prev, q_prev) = (1, 1)`) with dynamic continued-fraction convergent generation inside C++17.
7. **Schmidt (1977) citation verified verbatim:** Corrected title to *Lectures on cocycles of ergodic transformation groups* (1977, Def. 1.1 as recalled in `arXiv:1302.3075v1`, p. 4) and used exact notation `E(f_theta) ∩ Z`.

## 3. Compute verification (Slurm `64173688`, packed in `dbgPackC = 64173711`, `RC=0`)
- Run 1 -> 35-test tamper suite -> Run 2 all passed with zero stderr warnings (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`).
- `T1`: `mu_2b = [0.220635600152651593 +/- 3.97e-19]`, `lambda* = [0.504976212227838774 +/- 3.56e-19]`, `mu_2b_max = [0.256157443464180359 +/- 4.56e-19]`, `sum_err_ub = 4.07e-81`, `mp_quad_err = 2.64e-82`, `mpmath_root_diff = 1.29e-79`.
- `T2/T4`: `14/14` 80-dps physical traces (`max|dx| = 6.49e-80`, `dy in {-2, 0, 2}`), Theorem 4 area-formula error `0.00093`.
- `T3`: `I = 43 (min = 0.25791)`, `II = 18 (min = 0.27323)`, `bal_err = 5.39e-99`, `phys_x = 1.83e-99`, `env = -7.16e-5`.
- `T4/T5`: rational 2b `82C, 50D` (all periods divide `2q`), rational 1 `52C, 117V, 6G, 5H, 9X`, dynamic PDF cache audit `9/9`.
- `C++17`: `gl64_err = 1.36e-20`, `mc_err = 0.00073` (`500,000` samples), `steep = 600/600` (`255C, 177+2, 168-2`, `max|dx| = 1.68e-18`), `6 x 2,000,000` skew runs all hit `50/50` bins at `k = 0` and escape both sides, `9/9` large-`q` Three-Gap convergents up to `q = 1597` (`min_ratio = 0.29289` on Type II, `0.30902` on Type I).
- `manifest.json`: `32/32` checks passed (`sha256 = 21674371e1cc4f4c4ea0b6351668b12d312e00a188a35c273d07035e92feb200`).
- `tamper_report.json`: `35/35` rejected (`8` exit-code-`2` `-O`/`PYTHONOPTIMIZE` tests + `27` data/schema/hygiene corruptions).
- Double-run determinism: all 7 outputs (`manifest.json` + 6 `data/*.json`) byte-identical; `PYC_COUNT = 0`.
