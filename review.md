# Internal Review — PC-1603 (Irrational Brick Tiling Billiards)

## Scope and honest status
- **Claimed:** Partial result on `PC-1603` (`PC-001603`) — complete metric classification of irrational brick tiling billiards $B(\theta)$ for every $\theta \in (0, 1) \setminus \mathbb{Q}$ (Theorems 1–5 and Corollary 1b), resolving the open problem in Item 7 of Olga Paris-Romaskevich's section of `arXiv:2602.12896v1` (pp. 10–11).
- **Not claimed:** Full solution of the general `PC-1603` trichotomy across arbitrary locally finite rank-two periodic polygonal tilings of $\mathbb{R}^2$, Question 1's finite-list conjecture, or parallelogram tiling billiards (Question 2 of `arXiv:2602.12896v1`). All three remain strictly open.
- **Earlier work credited:** Accepted submission `#9582` (Denis Titov) and upheld challenge `#11359` (author attribution of `arXiv:2602.12896v1` pp. 9–12 to Olga Paris-Romaskevich). S. Park (2025 thesis) is cited only via `[97]` of `arXiv:2602.12896v1` (not opened directly).

## Proof audit checklist
1. **Theorem 1 (Decomposition & $\mathbb{Z}$-extension):**
   - Four exact symmetries ($T_{(1,0)}, \widehat{G}, S_y, S_x$) cover all velocity quadrants and both row parities.
   - Exact area condition `mx < y < 1 - m + mx` inside `(0, 1)^2` has constant length `1 - m` for `0 < m < 1`, giving exact integrals $\mu_1 = \frac{1}{2}$, $\mu_{2a} = \frac{1}{2} - \frac{\ln 2}{\pi}$, $\mu_{2b} = \frac{\ln 2}{\pi}$.
   - Return map $x_2 = k + u + 2\theta - 2\cdot\mathbf{1}_{(1-\theta, 1)}(u)$, coboundary identity, return-time integral $\int_0^1 \tau = 2\sqrt{1+m^2}$, and periodic sawtooth envelope $\mathcal{S}_{\theta, m, j}$ verified both symbolically (SymPy) and physically at 100 dps (`max_x_err = 1.83e-99`, `max_env_viol = -7.16e-5`).
   - Rectangular rescaling $\mu_{2b}(\lambda) = \frac{\lambda}{\pi}\ln(1 + \lambda^{-2})$ attains a unique strict maximum at $\lambda^* = 0.50497621222783877364\ldots$ ($\mu_{2b}(\lambda^*) = 0.25615744346418035854\ldots$), certified by Arb interval sign-change and strict concavity (`d2 < -0.596`).
2. **Theorem 2 (Steep rays $m > 1$):**
   - Lifted global involution $\tilde{V}$ swaps $W \leftrightarrow U$ and conjugates $H_{\mathrm{lift}}^{-1}$ to $H_{\mathrm{lift}}$ identically on $D$ (no mod-1 collapse).
   - Minimal induction step proves $T_W^2 = \mathrm{id}$ in $\mathbb{R} \times \{+, -\}$ (exact $\Delta x = 0$, $\Delta j \in \{-2, 0, +2\}$; even at isolated glide-symmetric fixed points $T_W(p) = p$ with $\Delta j = \pm 1$, the primitive lattice translation is $\widehat{G}^{\pm 2} = (0, \pm 2)$).
   - Minimality of $R_{\pm 2\theta}$ plus compactness of $\mathbb{T}^1$ gives a uniform combinatorial period bound $2(K(\theta, m) + 1)$ for each fixed $(\theta, m)$.
3. **Theorem 3 (Regime 2b ergodicity, zero drift, sawtooth closure):**
   - Zero Diophantine assumption on $\theta \in (0, 1) \setminus \mathbb{Q}$.
   - `GL_2(F_2)` Parity Pigeonhole Lemma guarantees infinitely many Type I or Type II convergents.
   - Exact gap sum $q_k\delta_{k-1} + q_{k-1}\delta_k = |q_k p_{k-1} - q_{k-1} p_k| = 1$ proves the Three-Gap partition directly.
   - Exact bijection $j \mapsto j'$ places every $d_{j'}$ inside a distinct gap with minimum fraction strictly $> 1/4$ (Type I: $\delta_k < \delta_{k-1}$; Type II: $a_{k+1} \ge 2 \implies \delta_k < \frac{1}{2}\delta_{k-1}$) and exact length balance $A - B = 0 \implies v_0 = 0$.
   - Lebesgue density yields $\mu(B \cap R_\alpha^{-q_k} B \cap \{S_{q_k} = +1\}) > \frac{17}{80}\mu(J) > 0$, hence $+1 \in E(f_\theta) \cap \mathbb{Z} = \mathbb{Z}$, hence ergodicity and conservativity via K. Schmidt (1977, Def. 1.1 as recalled in `arXiv:1302.3075v1`, p. 4).
   - Note on finite-size fiber histograms: for badly approximable irrationals (e.g. $\sqrt{2}-1$), the Birkhoff discrepancy grows slowly ($O(\log N)$), so finite-$N$ conditional distributions of $u_n$ at $k_n = 0$ show strong finite-size structure around $u_0$, while every bin (`50/50`) is populated across all 6 C++17 runs of $N = 2\times 10^6$. Ergodicity is proved **purely analytically** by Theorem 3, not inferred from numerics.
4. **Theorem 4 (Exact Regime 1 fractions for $a \le \min(\theta, 1-\theta)$):**
   - All four interval inclusions verified analytically and at 80 dps; both section measure and area-angle measure equal $f_{\mathrm{closed}} = 2/m$ and $f_{(0,\pm 2)} = 1/2 - 1/m$.
5. **Reproducibility note on `data/source_audit.json`:**
   - Generated with `PC1603_PDF_CACHE` pointing to a private local cache of the 9 primary arXiv PDFs (`9/9` verified, zero PDFs redistributed). On a fresh clone without `PC1603_PDF_CACHE`, `verify_all.py` still passes all mathematical/cross-language checks (while recording `cache_env_provided: false`, `verified_pdf_count: 0` honestly in `source_audit.json`); with the matching PDF cache, all 7 JSON outputs are byte-identical.

## Known minor limitations
- Exact closed-form Regime 1 measure formulas for the intermediate regime $\min(\theta, 1 - \theta) < a < 1$ are not derived here (only proved for $0 < a \le \min(\theta, 1-\theta)$).
- Exact rate of growth (e.g. $O(\log N)$ vs sublinear laws) of $x_N$ in Regime 2b is left open.
- Independent expert review of Theorem 3's Three-Gap indexing and Theorem 2's glide-reflection lifting is requested.
