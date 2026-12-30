# Complete Metric Classification of Irrational Brick Tiling Billiards $B(\theta)$

**Scope (partial result on PC-1603).** This note resolves the open problem on irrational brick tiling billiards posed in Olga Paris-Romaskevich's section of *Open problems in billiards and quantitative symplectic geometry* (`arXiv:2602.12896v1`, pp. 10–11, Item 7 and Question 1). It does **not** claim a full solution of the general PC-1603 trichotomy across arbitrary periodic polygonal tilings of $\mathbb{R}^2$, nor of parallelogram tiling billiards (Question 2), which remain strictly open.

Earlier accepted submission [`#9582`](https://github.com/OpenRSI-Foundation/physics-commons/issues/9582) (Denis Titov) showed that a fixed locally foldable alternating rectangular grid $(3/2, 1/2) \times (5/4, 1/4)$ admits a positive-measure set of strip-confined rays with empty-interior closure and unbounded temporal deviation $|p(t) - tv|$ for every $v \in \mathbb{R}^2$. Here we study the simplest **non-locally-foldable** family explicitly highlighted in `arXiv:2602.12896v1` after Question 1: the brick tiling billiard $B(\theta)$ for every irrational shift $\theta \in (0, 1) \setminus \mathbb{Q}$.

---

## 0. Setup and Exact Symmetries

For $\theta \in (0, 1)$, let $B(\theta)$ be the periodic tiling of $\mathbb{R}^2$ by unit squares whose horizontal edges lie on $y \in \mathbb{Z}$, whose vertical edges in even rows $y \in (2r, 2r+1)$ lie on $x \in \mathbb{Z}$, and whose vertical edges in odd rows $y \in (2r+1, 2r+2)$ lie on $x \in \mathbb{Z} + \theta$. (Every vertex is a degree-3 T-junction with angles $\pi/2, \pi/2, \pi$; the tiling is neither 2-colorable nor locally foldable.)

A unit-speed ray moves along straight lines inside tiles and obeys Snell refraction with index $-1$ at transverse edge crossings:
- Crossing a **horizontal** edge preserves $v_y$ and maps $v_x \mapsto -v_x$.
- Crossing a **vertical** edge preserves $v_x$ and maps $v_y \mapsto -v_y$.

Thus $|v_x|$ and $|v_y|$ are exact invariants along every orbit. Excluding the measure-zero set of horizontal, vertical, and diagonal directions ($|v_y/v_x| \in \{0, 1, \infty\}$) and the countable union of vertex-hitting lines, every nonsingular ray has a constant slope parameter $m := |v_y/v_x| \in (0, 1) \cup (1, \infty)$, and $a := 1/m$.

The following Euclidean isometries act on the brick family and preserve Snell's law:
1. Horizontal translation $T_{(1,0)}(x, y) = (x + 1, y)$, preserving $B(\theta)$.
2. Glide reflection $\widehat{G}(x, y) = (\theta - x, y + 1)$, preserving $B(\theta)$ since $\theta - \mathbb{Z} = \mathbb{Z} + \theta$ and $\theta - (\mathbb{Z} + \theta) = \mathbb{Z}$, with $\widehat{G}^2(x, y) = (x, y + 2)$.
3. Vertical reflection $S_y(x, y) = (x, 1 - y)$, preserving $B(\theta)$ since it fixes row $0$ and exchanges row $1$ with row $-1$.
4. Horizontal reflection $S_x(x, y) = (-x, y)$, mapping $B(\theta)$ onto $B(1 - \theta)$ since $-\mathbb{Z} = \mathbb{Z}$ and $-(\mathbb{Z} + \theta) = \mathbb{Z} + (1 - \theta)$.

A fundamental domain for the translation lattice $\mathbb{Z}(1, 0) \oplus \mathbb{Z}(0, 2)$ is $\Omega = [0, 1) \times [0, 2)$, carrying normalized product measure $d\mu = \frac{1}{4\pi}\,dx\,dy\,d\varphi$ on $\Omega \times [0, 2\pi)$.

---

## 1. Theorem 1 — Exact Phase-Space Decomposition and $\mathbb{Z}$-Extension Reduction

**Theorem 1.** *For every $\theta \in (0, 1)$, up to a $\mu$-null set of singular and axis/diagonal rays, $\Omega \times [0, 2\pi)$ partitions into three measurable invariant regimes:*
1. **Regime 1 (steep rays, $m = |\tan\varphi| > 1$):** $\mu_1 = \frac{1}{2}$. *Every nonsingular ray intersects $y \in \mathbb{Z}$ within at most two refractions.*
2. **Regime 2a (shallow corridor rays, $0 < m < 1$, never hitting $y \in \mathbb{Z}$):** $\mu_{2a} = \frac{1}{2} - \frac{\ln 2}{\pi}$. *Every such ray stays strictly inside a single row $y \in (j, j+1)$ and is horizontally drift-periodic of period $2$ with primitive translation vector $(\pm 2, 0)$ (hence satisfies $|p(t) - tv| = O(1)$ for a nonzero $v \in \mathbb{R}^2$).*
3. **Regime 2b (shallow crossing rays, $0 < m < 1$, hitting $y \in \mathbb{Z}$):** $\mu_{2b} = \frac{\ln 2}{\pi}$. *Up to the symmetries $T_{(1,0)}, \widehat{G}, S_y, S_x$ (the last replacing $\theta$ by $1 - \theta$), every such ray hits $y = j \in 2\mathbb{Z}$ entering row $j$ with velocity $(+1, +m)/\sqrt{1+m^2}$, and the first-return map to $y = j$ in direction $(+1, +m)$ is given exactly by the $\mathbb{Z}$-extension*
   $$F_\theta(u, k) = \big(R_{2\theta}(u),\, k + f_\theta(u)\big), \qquad R_{2\theta}(u) = \{u + 2\theta\},$$
   *on $\mathbb{T}^1 \times \mathbb{Z}$ (with $x_0 = k + u$, $k \in \mathbb{Z}$, $u \in (0, 1)$), where*
   $$f_\theta(u) = \begin{cases} \mathbf{1}_{(1-2\theta, 1-\theta)}(u) - \mathbf{1}_{(1-\theta, 1)}(u), & 0 < \theta < \frac{1}{2}, \\ \mathbf{1}_{(0, 1-\theta)}(u) - \mathbf{1}_{(1-\theta, 2-2\theta)}(u), & \frac{1}{2} < \theta < 1. \end{cases}$$
   *Moreover, for every $\theta \in (0, 1)$, $\int_0^1 f_\theta(u)\,du = 0$, the exact arc-length return time is*
   $$\tau(u) = 2\sqrt{1 + m^2}\,\big((1 - u) + \{1 - u - \theta\}\big), \qquad \int_0^1 \tau(u)\,du = 2\sqrt{1 + m^2},$$
   *and the entire trajectory lies inside the closed periodic sawtooth strip*
   $$\mathcal{S}_{\theta, m, j} := \Big\{(x, y) \in \mathbb{R}^2 : j - m\big(1 - \mathrm{dist}(x, \mathbb{Z} + \theta)\big) \le y \le j + m\big(1 - \mathrm{dist}(x, \mathbb{Z})\big)\Big\}$$
   *(with $\mathbb{Z}$ and $\mathbb{Z} + \theta$ swapped if $j$ is odd; or $\theta$ replaced by $1-\theta$ after $S_x$).*

**Proof.**
*(Measure split.)* By symmetry across the four velocity quadrants and across even/odd rows, fix $(x, y) \in (0, 1)^2$ and velocity direction $(+1, +m)$ with $m = \tan\varphi$, $\varphi \in (0, \pi/2)$.
- The steep range $\varphi \in (\pi/4, \pi/2)$ has angular fraction $\frac{\pi/4}{\pi/2} = \frac{1}{2}$, so $\mu_1 = \frac{1}{2}$. For $m > 1$, traveling vertically by at most $1$ changes $x$ by at most $a = 1/m < 1$, so the ray crosses at most one vertical edge before reaching $y \in \mathbb{Z}$.
- For $\varphi \in (0, \pi/4)$, $0 < m < 1$. The ray first reaches $x = 1$ at $y_1 = y + m(1 - x)$. If $y_1 \ge 1$, it hits $y = 1$ first (Regime 2b). If $y_1 < 1$, it crosses $x = 1$ with velocity $(+1, -m)$ and reaches $x = 2$ at $y_2 = y_1 - m$. If $y_2 \le 0$, it hits $y = 0$ first (Regime 2b). If $m < y_1 < 1$, it crosses $x = 2$ with velocity $(+1, +m)$ and thereafter alternates $y_{2r+1} = y_1 \in (m, 1)$ and $y_{2r+2} = y_1 - m \in (0, 1 - m)$ at $x = 2r + 1, 2r + 2$ forever, staying strictly inside row $0$ with exact period-2 translation $(2, 0)$. For each $x \in (0, 1)$, the condition $m < y + m(1 - x) < 1$ reads $mx < y < 1 - m + mx$, an interval inside $(0, 1)$ of constant length $1 - m$. Hence the conditional area of Regime 2a is $1 - m$ and that of Regime 2b is $m$. Integrating over $\varphi \in (0, \pi/4)$ yields
  $$\mu_{2b} = \frac{2}{\pi}\int_0^{\pi/4}\tan\varphi\,d\varphi = \frac{\ln 2}{\pi}, \qquad \mu_{2a} = \frac{2}{\pi}\int_0^{\pi/4}(1 - \tan\varphi)\,d\varphi = \frac{1}{2} - \frac{\ln 2}{\pi}.$$

*(Exact return map and sawtooth envelope.)* Start at $(x_0, 0)$ with $x_0 = k + u$, $k \in \mathbb{Z}$, $u \in (0, 1)$, entering row $0$ with velocity $(+1, +m)$, $0 < m < 1$. Since $m(1 - u) < m < 1$, the ray hits vertical edge $x = k + 1$ at height $m(1 - u)$, reverses $v_y \mapsto -m$, and hits $y = 0$ at $x_1 = k + 2 - u \in (k + 1, k + 2)$, crossing into row $-1$ with velocity $(-1, -m)$. In row $-1$, vertical edges lie at $\mathbb{Z} + \theta$; the distance left to the nearest edge is $\xi_1(u) = \{x_1 - \theta\} = \{1 - u - \theta\} \in (0, 1)$. Since $m\xi_1 < m < 1$, the ray reflects vertically off that edge and returns to $y = 0$ with velocity $(+1, +m)$ at
$$x_2 = x_1 - 2\xi_1(u) = \begin{cases} k + u + 2\theta, & u \in (0, 1 - \theta), \\ k + u + 2\theta - 2, & u \in (1 - \theta, 1). \end{cases}$$
Thus $\{x_2\} = \{u + 2\theta\} = R_{2\theta}(u)$, and $\Delta k = \lfloor x_2 \rfloor - k$ equals $f_\theta(u)$ above (verified separately for $0 < \theta < \frac{1}{2}$ and $\frac{1}{2} < \theta < 1$, since $2\theta \in (0, 1)$ vs $(1, 2)$). Clearly $\int_0^1 f_\theta = 0$ in both cases. The horizontal length traveled is $2(1 - u) + 2\xi_1(u)$, giving $\tau(u) = 2\sqrt{1+m^2}((1 - u) + \xi_1(u))$ with $\int_0^1 \tau(u)\,du = 2\sqrt{1+m^2}$. In row $0$, the upward and downward segments from $(k+u, 0)$ through $(k+1, m(1-u))$ to $(k+2-u, 0)$ lie under the tent $y \le m(1 - |x - (k+1)|)$, whose supremum over $k \in \mathbb{Z}$ is $m(1 - \mathrm{dist}(x, \mathbb{Z}))$. Identically, the excursion in row $-1$ lies above $-m(1 - \mathrm{dist}(x, \mathbb{Z} + \theta))$. $\square$

**Corollary 1b (Rectangular brick tilings $B(\lambda, \theta)$).** *For bricks of size $\lambda \times 1$ ($\lambda > 0$) shifted by $\theta\lambda$, rescaling $x \mapsto x/\lambda$ conjugates the dynamics to $B(\theta)$ with slope parameter $\tilde{m} = \lambda m$. The Regime 1/2 threshold becomes $m = 1/\lambda$, and*
$$\mu_1(\lambda) = \frac{2}{\pi}\arctan(\lambda), \qquad \mu_{2b}(\lambda) = \frac{2}{\pi}\int_0^{\arctan(1/\lambda)}\lambda\tan\varphi\,d\varphi = \frac{\lambda}{\pi}\ln(1 + \lambda^{-2}), \qquad \mu_{2a}(\lambda) = 1 - \mu_1(\lambda) - \mu_{2b}(\lambda).$$
*The crossing-strip fraction $\mu_{2b}(\lambda)$ attains a unique strict maximum on $(0, \infty)$ at the unique root $\lambda^*$ of $\ln(1 + \lambda^{-2}) = \frac{2}{1 + \lambda^2}$.* (Certified to 80 dps by `python-flint` Arb and independently by ISO C++17 Gauss–Legendre quadrature in `scripts/prove_t1_measure_and_rescaling.py` and `scripts/cross_check.cpp`.)

---

## 2. Theorem 2 — Global Integrability of Steep Rays ($m > 1$)

**Theorem 2.** *For every irrational $\theta \in (0, 1) \setminus \mathbb{Q}$ and every slope $m > 1$, every nonsingular ray in $B(\theta)$ is either **closed periodic** or **vertically drift-periodic** with primitive translation vector $(0, \pm 2)$ (and hence satisfies strong linear escape $|p(t) - tv| = O(1)$ with $v \ne 0$). Moreover, for each fixed $(\theta, m)$ the combinatorial period is uniformly bounded by $2(K(\theta, m) + 1)$ for a finite constant $K(\theta, m)$.*

**Proof.** Put $a := 1/m \in (0, 1)$. Every ray crossing $y \in \mathbb{Z}$ is represented modulo $\langle \widehat{G} \rangle$ by a lifted state $(x, s) \in \mathbb{R} \times \{+, -\}$ together with an integer level $j \in \mathbb{Z}$, denoting physical position $\widehat{G}^j(x, 0)$ entering row $0$ (if $s = +$, velocity $(+1, +m)$) or row $-1$ (if $s = -$, velocity $(-1, -m)$) in the $\widehat{G}^j$-frame.

Partition $\mathbb{R} \times \{+, -\}$ (ignoring the null set of endpoints) into the **vertical-crossing windows**
$$W_+ = \bigcup_{k \in \mathbb{Z}} (k, k + 1 - a) \times \{+\}, \qquad W_- = \bigcup_{\ell \in \mathbb{Z}} (\ell + \theta + a, \ell + \theta + 1) \times \{-\},$$
and the **horizontal-bounce domains**
$$D_+ = \bigcup_{n \in \mathbb{Z}} (n - a, n) \times \{+\}, \qquad D_- = \bigcup_{r \in \mathbb{Z}} (r + \theta, r + \theta + a) \times \{-\}.$$
Let $W = W_+ \cup W_-$ and $D = D_+ \cup D_-$. Tracing one return to $y \in \mathbb{Z}$ gives:
- On $D$: $H_{\mathrm{lift}}(x, +) = (2n - x, -)$ for $x \in (n - a, n)$, and $H_{\mathrm{lift}}(x, -) = (2(r + \theta) - x, +)$ for $x \in (r + \theta, r + \theta + a)$, with $\Delta j = 0$. Note $H_{\mathrm{lift}} : D \to H_{\mathrm{lift}}(D)$ is a bijection onto
  $$H_{\mathrm{lift}}(D) = \bigcup_{n \in \mathbb{Z}} (n, n + a) \times \{-\} \;\cup\; \bigcup_{r \in \mathbb{Z}} (r + \theta - a, r + \theta) \times \{+\}.$$
- On $W$: $V_{\mathrm{lift}}(x, +) = (\theta - a - x, +)$ (from crossing $y = 1$ at $x + a$ and applying $\widehat{G}^{-1}$, so $\Delta j = +1$), and $V_{\mathrm{lift}}(x, -) = (\theta + a - x, -)$ (from crossing $y = -1$ at $x - a$ and applying $\widehat{G}$, so $\Delta j = -1$).

Define the global involution $\tilde{V} : \mathbb{R} \times \{+, -\} \to \mathbb{R} \times \{+, -\}$ by $\tilde{V}(x, +) = (\theta - a - x, +)$ and $\tilde{V}(x, -) = (\theta + a - x, -)$. Then:
1. **Involution:** $\tilde{V}^2 = \mathrm{id}$.
2. **Exact complement swap:** $\tilde{V}(W_+) = \bigcup_k (-k - 1 + \theta, -k - 1 + \theta + 1 - a) \times \{+\} = (\mathbb{R} \times \{+\}) \setminus H_{\mathrm{lift}}(D_-)$, and $\tilde{V}(W_-) = \bigcup_\ell (-\ell - 1 + a, -\ell) \times \{-\} = (\mathbb{R} \times \{-\}) \setminus H_{\mathrm{lift}}(D_+)$. Thus $\tilde{V}(W) = U := (\mathbb{R} \times \{+, -\}) \setminus H_{\mathrm{lift}}(D)$ and $\tilde{V}(D) = H_{\mathrm{lift}}(D)$.
3. **Exact lifted conjugation:** On $D_+$, for $x \in (n - a, n)$, $\tilde{V}(x, +) = (\theta - a - x, +) \in (-n + \theta - a, -n + \theta) \times \{+\} \subset H_{\mathrm{lift}}(D_-)$, so
   $$\tilde{V}\big(H_{\mathrm{lift}}^{-1}(\tilde{V}(x, +))\big) = \tilde{V}\big(2(-n + \theta) - (\theta - a - x),\, -\big) = \big(2n - x,\, -\big) = H_{\mathrm{lift}}(x, +).$$
   On $D_-$, for $x \in (r + \theta, r + \theta + a)$, $\tilde{V}(x, -) = (\theta + a - x, -) \in (-r, -r + a) \times \{-\} \subset H_{\mathrm{lift}}(D_+)$, so
   $$\tilde{V}\big(H_{\mathrm{lift}}^{-1}(\tilde{V}(x, -))\big) = \tilde{V}\big(2(-r) - (\theta + a - x),\, +\big) = \big(2(r + \theta) - x,\, +\big) = H_{\mathrm{lift}}(x, -).$$
   Hence $\tilde{V} \circ H_{\mathrm{lift}}^{-1} \circ \tilde{V} = H_{\mathrm{lift}}$ identically on $D$ (and $\tilde{V} \circ H_{\mathrm{lift}} \circ \tilde{V} = H_{\mathrm{lift}}^{-1}$ identically on $H_{\mathrm{lift}}(D)$).

Now reduce $x \bmod 1$ on $\mathbb{T}^1 \times \{+, -\}$. On the quotient, $H^2(u, +) = (R_{2\theta}(u), +)$ and $H^2(u, -) = (R_{-2\theta}(u), -)$. Because $\theta \notin \mathbb{Q}$, $R_{\pm 2\theta}$ is minimal, and $W_\pm \bmod 1$ are nonempty open intervals of length $1 - a > 0$. By compactness of $\mathbb{T}^1$, there exists a finite $K(\theta, m) < \infty$ such that every nonsingular $q \in U$ hits $W$ under $H^k$ for some $0 \le k \le K(\theta, m)$.

Let $p = (x, s) \in W$ be any nonsingular point, set $q := V_{\mathrm{lift}}(p) = \tilde{V}(p) \in U$, and let $k := \min\{t \ge 0 : H_{\mathrm{lift}}^t(q) \in W\}$. Set $p' = (x', s') := H_{\mathrm{lift}}^k(q) \in W$ (reached with level change $\Delta j = s$). Next, apply $V_{\mathrm{lift}}$ to $p'$:
$$q' := V_{\mathrm{lift}}(p') = \tilde{V}(H_{\mathrm{lift}}^k(q)) = H_{\mathrm{lift}}^{-k}(\tilde{V}(q)) = H_{\mathrm{lift}}^{-k}(p).$$
For every $0 \le r < k$, putting $t := k - r \in \{1, \dots, k\}$, we have $H_{\mathrm{lift}}^{t-1}(q) \notin W$ (by minimality of $k$), hence $H_{\mathrm{lift}}^{t-1}(q) \in D$, hence $H_{\mathrm{lift}}^t(q) \in H_{\mathrm{lift}}(D) = \tilde{V}(D)$. Applying $\tilde{V}$ gives
$$H_{\mathrm{lift}}^r(q') = H_{\mathrm{lift}}^{-t}(p) = \tilde{V}\big(H_{\mathrm{lift}}^t(\tilde{V}(p))\big) = \tilde{V}\big(H_{\mathrm{lift}}^t(q)\big) \in D,$$
so $H_{\mathrm{lift}}^r(q') \notin W$ for all $0 \le r < k$. At $r = k$, $H_{\mathrm{lift}}^k(q') = p \in W$!

Thus the second return to $W$ lands back at the **exact same lifted point** $p = (x, s)$ (so **exact $\Delta x = 0$ in $\mathbb{R}$**, not merely mod $1$!) after total level change $\Delta j = s + s' \in \{-2, 0, +2\}$ and $2(k + 1) \le 2(K(\theta, m) + 1)$ steps:
- If $s' = -s$, $\Delta j = 0$ and the planar orbit is **closed periodic**.
- If $s' = s$, $\Delta j = 2s = \pm 2$; since $\widehat{G}^{\pm 2}(x, 0) = (x, \pm 2)$, the planar orbit is **vertically drift-periodic** with primitive translation $(0, \pm 2)$, and periodic time-parametrization yields $|p(t) - tv| = O(1)$ with $v = (0, \pm 2/T_{\mathrm{per}}) \ne 0$. $\square$

**Remark (Theorem 2b — rational shifts $\theta = p/q \in \mathbb{Q}$).** The exact same lifted conjugation holds for $\theta \in \mathbb{Q}$: every steep orbit that hits $W$ is closed or $(0, \pm 2)$-drift-periodic, while any steep orbit remaining in $D$ forever has finite $R_{\pm 2p/q}$-orbit and is horizontally drift-periodic (or closed). Likewise in Regime 2b, $R_{2p/q}$ has period dividing $q$, so every nonsingular orbit is closed or horizontally drift-periodic with return period dividing $2q$. This independently reproduces S. Park [97]'s periodicity statement cited in `arXiv:2602.12896v1` and highlights the sharp transition from $\theta \in \mathbb{Q}$ to $\theta \notin \mathbb{Q}$.

---

## 3. Theorem 3 — Full Ergodicity, Zero-Drift Unbounded Oscillation, and Exact Sawtooth-Strip Closure in Regime 2b

**Theorem 3.** *For **every** irrational $\theta \in (0, 1) \setminus \mathbb{Q}$ (with zero Diophantine restriction), the $\mathbb{Z}$-extension $F_\theta(u, k) = (R_{2\theta}(u),\, k + f_\theta(u))$ on $(\mathbb{T}^1 \times \mathbb{Z},\, \mathrm{Leb} \times \mathrm{Count})$ has essential-value group $E(f_\theta) = \mathbb{Z}$, and is therefore **conservative and ergodic**. Consequently, for Lebesgue-almost every initial state in Regime 2b (exact phase-space measure $\mu_{2b} = \frac{\ln 2}{\pi}$):*
1. *The trajectory is **recurrent** (visits every brick intersected by its strip infinitely often) and **unbounded in both $+x$ and $-x$** ($\limsup x(t) = +\infty$, $\liminf x(t) = -\infty$).*
2. *It has **zero asymptotic velocity** $\lim_{t \to \infty} p(t)/t = (0, 0)$ (so $|p(t) - tv|$ is unbounded for every $v \in \mathbb{R}^2$, while its Euclidean distance to a fixed horizontal line $y = j$ is bounded by $m < 1$).*
3. *Its planar closure equals the entire closed periodic sawtooth strip $\mathcal{S}_{\theta, m, j}$ (up to the symmetry $S_x$ replacing $\theta$ by $1 - \theta$), whose interior contains the unbounded open strip $\mathbb{R} \times (j - m/2, j + m/2)$.*

**Proof.** By the horizontal reflection $S_x(x, y) = (-x, y)$ (which exchanges $\theta \leftrightarrow 1 - \theta$), assume without loss of generality that $\theta \in (0, \frac{1}{2}) \setminus \mathbb{Q}$, and set $\alpha := 2\theta \in (0, 1) \setminus \mathbb{Q}$.

**Step 1 (Telescoping identity).** Define $\psi(u) := u$ on $[0, 1)$ and $I := (1 - \alpha, 1 - \alpha/2)$. Checking the three intervals $(0, 1 - \alpha)$, $(1 - \alpha, 1 - \alpha/2)$, and $(1 - \alpha/2, 1)$ gives the exact identity (off the three endpoints)
$$f_\theta(u) = 2\big(\mathbf{1}_I(u) - \theta\big) + \big(\psi(R_\alpha u) - \psi(u)\big).$$
Summing over $j = 0, \dots, q - 1$ telescopes to
$$S_q(u) := \sum_{j=0}^{q-1} f_\theta(R_\alpha^j u) = 2 K_q(u) - \lfloor u + q\alpha \rfloor, \qquad K_q(u) := \sum_{j=0}^{q-1} \mathbf{1}_I(R_\alpha^j u).$$
(As an immediate corollary, $S_n$ is already not a coboundary: if $f_\theta = h - h \circ R_\alpha$ with $h$ measurable, then $\phi(u) := e^{\pi i(h(u) + u)}$ has $|\phi| \equiv 1$ and satisfies $\phi(R_\alpha u) = e^{2\pi i \theta}\phi(u)$, forcing $(2k - 1)\theta \in \mathbb{Z}$ for some $k \in \mathbb{Z}$ by Parseval, impossible for $\theta \notin \mathbb{Q}$.)

**Step 2 (Jump structure of $S_q$).** On $\mathbb{T}^1$, $f_\theta$ has jump $+1$ at $0$, jump $+1$ at $-\alpha$, and jump $-2$ at $-\alpha/2$. Summing $f_\theta(\cdot + j\alpha)$ over $0 \le j \le q - 1$ yields jumps:
- $+1$ at $c_0 := 0$ and $+1$ at $c_q := \{-q\alpha\}$,
- $+2$ at $c_j := \{-j\alpha\}$ for $j = 1, \dots, q - 1$,
- $-2$ at $d_j := \{-(j + \frac{1}{2})\alpha\}$ for $j = 0, \dots, q - 1$.

(All $2q + 1$ points are distinct because $\alpha \notin \mathbb{Q}$, and the total jump sum is $1 + 2(q-1) + 1 - 2q = 0$.)

**Step 3 (Parity Pigeonhole Lemma).** Let $p_k/q_k = [0; a_1, \dots, a_k]$ be the continued-fraction convergents of $\alpha$, with $\delta_k := |q_k \alpha - p_k| = (-1)^k(q_k\alpha - p_k) > 0$. Recall $\delta_k < \delta_{k-1} < 1/q_k$ and $\delta_{k-1} = a_{k+1}\delta_k + \delta_{k+1}$. Call an index $k \ge 2$ (with $q_k \ge 3$):
- **Type I** if $(p_{k-1}, q_{k-1}) \equiv (0, 1) \pmod 2$ (which forces $p_k \equiv 1 \pmod 2$ since $\gcd(p_k, p_{k-1}) = 1$), or
- **Type II** if $(p_{k-1}, q_{k-1}) \equiv (1, 0) \pmod 2$, $(p_k, q_k) \equiv (1, 1) \pmod 2$, and $a_{k+1} \ge 2$.

We claim **every irrational $\alpha \in (0, 1)$ has infinitely many Type I or Type II indices**. Indeed, if only finitely many Type I indices occurred, then for all $k \ge K$, $(p_{k-1}, q_{k-1}) \not\equiv (0, 1) \pmod 2$. Since consecutive columns $(p_{k-1}, q_{k-1})$ and $(p_k, q_k)$ are distinct elements of $\mathbb{F}_2^2 \setminus \{(0, 0)\}$ (as $p_k q_{k-1} - p_{k-1} q_k = (-1)^{k-1}$), they must alternate between $(1, 0)$ and $(1, 1)$ for all $k \ge K$. Hence $p_k \equiv 1 \pmod 2$ for all $k \ge K$, so $p_{k+1} = a_{k+1} p_k + p_{k-1}$ forces $a_{k+1} \equiv 0 \pmod 2$, i.e., $a_{k+1} \ge 2$, for all $k \ge K$. Every second index $k \ge K$ then has $(p_{k-1}, q_{k-1}) \equiv (1, 0)$, $(p_k, q_k) \equiv (1, 1)$, and $a_{k+1} \ge 2$, giving infinitely many Type II indices.

**Step 4 (Exact Three-Gap Interleaving Lemma).** Fix any Type I or Type II convergent index $k$ with $q = q_k \ge 3$, and set $\sigma := (-1)^k \in \{+1, -1\}$, so $c_j - c_i = -(j - i)\alpha$, $-q_{k-1}\alpha \equiv \sigma\delta_{k-1} \pmod 1$, and $-q_k\alpha \equiv -\sigma\delta_k \pmod 1$. By the Three-Gap Theorem at convergent denominator $q_k$, walking in direction $\sigma$ from each $c_j$ ($0 \le j \le q_k - 1$) hits the next point of $\{c_0, \dots, c_{q_k}\}$ at:
- $c_{j + q_{k-1}}$ (distance $\delta_{k-1}$, short gap) for $0 \le j < q_k - q_{k-1}$,
- $c_{q_k}$ (distance $\delta_{k-1}$, special gap) for $j = q_k - q_{k-1}$,
- $c_{j + q_{k-1} - q_k}$ (distance $\delta_{k-1} + \delta_k$, long gap) for $q_k - q_{k-1} < j \le q_k - 1$,
and the single remaining gap from $c_{q_k}$ to $c_0$ (in direction $\sigma$) has length $\delta_k$ (these $q_k + 1$ strictly positive gaps partition $\mathbb{T}^1$ since their lengths sum to $(q_k - q_{k-1} + 1)\delta_{k-1} + (q_{k-1} - 1)(\delta_{k-1} + \delta_k) + \delta_k = q_k\delta_{k-1} + q_{k-1}\delta_k = |q_k p_{k-1} - q_{k-1} p_k| = 1$, so no extra $c$-point lies inside any gap).

We show there is a bijection $j \mapsto j'$ of $\{0, \dots, q_k - 1\}$ placing each $d_{j'}$ **strictly inside** the gap starting at $c_j$ with minimum subinterval fraction strictly $> \frac{1}{4}$:
- **Type I** ($p_{k-1}$ even, $q_{k-1} = 2m_k + 1$ odd, $0 \le m_k < q_{k-1} < q_k$): define $j' = j + m_k$ for $0 \le j < q_k - m_k$, and $j' = j + m_k - q_k$ for $q_k - m_k \le j \le q_k - 1$. Since $p_{k-1}$ is even, $-\frac{q_{k-1}}{2}\alpha = -\frac{p_{k-1}}{2} + \frac{\sigma\delta_{k-1}}{2} \equiv \sigma\frac{\delta_{k-1}}{2} \pmod 1$. Thus:
  - for $0 \le j < q_k - m_k$: $d_{j'} - c_j \equiv \sigma\frac{\delta_{k-1}}{2}$, splitting short/special gaps evenly $(\frac{\delta_{k-1}}{2}, \frac{\delta_{k-1}}{2})$ and splitting the $m_k$ long gaps ($q_k - q_{k-1} < j < q_k - m_k$) as $(\frac{\delta_{k-1}}{2}, \frac{\delta_{k-1}}{2} + \delta_k)$;
  - for $q_k - m_k \le j \le q_k - 1$ (all long gaps, as $m_k < q_{k-1}$): $d_{j'} - c_j \equiv \sigma(\frac{\delta_{k-1}}{2} + \delta_k)$, splitting them as $(\frac{\delta_{k-1}}{2} + \delta_k, \frac{\delta_{k-1}}{2})$.
  Since $\delta_k < \delta_{k-1}$, every subinterval has fraction $\ge \frac{\delta_{k-1}}{2(\delta_{k-1} + \delta_k)} > \frac{1}{4}$ of its gap. The excess of first-slot minus second-slot length is $m_k(-\delta_k) + m_k(+\delta_k) = 0$.
- **Type II** ($p_{k-1}$ odd, $q_{k-1}$ even, $p_k$ odd, $q_k$ odd, $a_{k+1} \ge 2$): write $q_k - q_{k-1} = 2n_k + 1$ ($n_k \ge 0$) and note $p_k - p_{k-1}$ is even, so $\frac{q_k - q_{k-1}}{2}\alpha = \frac{p_k - p_{k-1}}{2} + \sigma\frac{\delta_{k-1} + \delta_k}{2} \equiv \sigma\frac{\delta_{k-1} + \delta_k}{2} \pmod 1$. Define $j' = j - n_k - 1$ for $n_k + 1 \le j \le q_k - 1$, and $j' = j - n_k - 1 + q_k$ for $0 \le j \le n_k$. Since $a_{k+1} \ge 2$, $\delta_{k-1} = a_{k+1}\delta_k + \delta_{k+1} > 2\delta_k$, so $\delta_k < \frac{1}{2}\delta_{k-1}$. Thus:
  - for $0 \le j \le n_k$ (all short gaps, since $n_k < q_k - q_{k-1}$): $d_{j'} - c_j \equiv \sigma\frac{\delta_{k-1} - \delta_k}{2}$, giving $(n_k + 1)$ splits $(\frac{\delta_{k-1}-\delta_k}{2}, \frac{\delta_{k-1}+\delta_k}{2})$;
  - for $n_k + 1 \le j \le q_k - q_{k-1}$ (consisting of $n_k$ short gaps plus $1$ special gap, totaling $n_k + 1$ gaps of length $\delta_{k-1}$): $d_{j'} - c_j \equiv \sigma\frac{\delta_{k-1}+\delta_k}{2}$, giving $(n_k + 1)$ splits $(\frac{\delta_{k-1}+\delta_k}{2}, \frac{\delta_{k-1}-\delta_k}{2})$;
  - for $q_k - q_{k-1} < j \le q_k - 1$ (long gaps): $d_{j'} - c_j \equiv \sigma\frac{\delta_{k-1}+\delta_k}{2}$, exact midpoints.
  Since $\delta_k < \frac{1}{2}\delta_{k-1}$, every subinterval has fraction $\ge \frac{\delta_{k-1} - \delta_k}{2\delta_{k-1}} > \frac{1}{4}$ of its gap. The excess of first-slot minus second-slot length is $(n_k + 1)(-\delta_k) + (n_k + 1)(+\delta_k) = 0$.

In both types, walking in direction $\sigma$ from the gap $(c_{q_k}, c_0)$ (where $S_{q_k} \equiv v_0 \in \mathbb{Z}$), the jumps strictly alternate $+1$ at $c_0$, then $-2, +2, \dots, -2$ across every $(d_{j'}, c_{\mathrm{next}})$, and finally $+1$ at $c_{q_k}$ returning to $v_0$. Therefore $S_{q_k}$ takes the two values $v_0 + \sigma$ (on every first slot, total length $A$) and $v_0 - \sigma$ (on every second slot, total length $B$), with $A + B = 1 - \delta_k$ and $A - B = 0$. Since $0 = \int_0^1 S_{q_k}(u)\,du = v_0 \delta_k + (v_0 + \sigma)A + (v_0 - \sigma)B = v_0 + \sigma(A - B) = v_0$, we obtain **$v_0 = 0$** identically. Hence $S_{q_k}$ takes values in $\{-1, 0, +1\}$, vanishes only on $(c_{q_k}, c_0)$ of length $\delta_k$, and on every other gap each of $\{S_{q_k} = +1\}$ and $\{S_{q_k} = -1\}$ occupies strictly more than $\frac{1}{4}$ of the gap length.

**Step 5 (Schmidt essential values and planar consequences).** Let $B \subset \mathbb{T}^1$ be any measurable set with $\mu(B) > 0$. By Lebesgue's density theorem, choose an open interval $J \subset \mathbb{T}^1$ with $\mu(B \cap J) > \frac{99}{100}\mu(J)$. Pick a Type I or Type II convergent index $k$ large enough that $\delta_{k-1} + \delta_k < \frac{1}{100}\mu(J)$ (and hence $\delta_k < \frac{1}{100}\mu(J)$). The union of all gaps (other than $(c_{q_k}, c_0)$) wholly contained in $J$ has measure $> \frac{97}{100}\mu(J)$, so $\mu(J \cap \{S_{q_k} = +1\}) > \frac{1}{4}\cdot\frac{97}{100}\mu(J) = \frac{97}{400}\mu(J)$. Meanwhile,
$$\mu\big(J \setminus (B \cap R_\alpha^{-q_k} B)\big) \le \mu(J \setminus B) + \mu(J \setminus R_\alpha^{-q_k} J) + \mu(R_\alpha^{-q_k}(J \setminus B)) < \frac{3}{100}\mu(J).$$
Thus $\mu(B \cap R_\alpha^{-q_k} B \cap \{S_{q_k} = +1\}) > (\frac{97}{400} - \frac{3}{100})\mu(J) = \frac{17}{80}\mu(J) > 0$. Therefore $+1 \in E(f_\theta) \cap \mathbb{Z}$ (in the sense of K. Schmidt, *Lectures on cocycles of ergodic transformation groups*, 1977, Definition 1.1 as recalled in `arXiv:1302.3075v1`, p. 4). Since $E(f_\theta) \cap \mathbb{Z}$ is a closed subgroup of $\mathbb{Z}$, $E(f_\theta) \cap \mathbb{Z} = \mathbb{Z}$, so $F_\theta$ is ergodic (and hence conservative, as $\mathbb{T}^1$ is non-atomic while $\mathbb{Z}$ is infinite) on $(\mathbb{T}^1 \times \mathbb{Z}, \mathrm{Leb} \times \mathrm{Count})$.

Because the flow map from Regime 2b in $\Omega \times \{\varphi\}$ onto the section $y = j$ is piecewise a translation (finite-to-one with constant Jacobian $|\sin\varphi| > 0$), Fubini's theorem implies that Lebesgue-almost every initial state in Regime 2b lands on a point $(u_0, k_0)$ whose forward $F_\theta$-orbit is dense in $\mathbb{T}^1 \times \mathbb{Z}$ and visits every $\{k\} \times \mathbb{T}^1$ infinitely often. Hence:
1. The ray is recurrent and unbounded in both $+x$ and $-x$.
2. Because $f_\theta$ and $\tau$ are bounded and Riemann-integrable (with finitely many discontinuities), unique ergodicity of $R_{2\theta}$ yields $T_N / N \to 2\sqrt{1 + m^2}$ and $x_N / N \to 0$ as $N \to \infty$. Since $|x(t) - x_N| \le 2$ and $|y(t) - j| \le m$ for $t \in [T_N, T_{N+1}]$, we obtain $\lim_{t \to \infty} p(t)/t = (0, 0)$. Thus $|p(t) - tv|$ is unbounded for every $v \in \mathbb{R}^2$ (for $v \ne 0$ because $p(t)/t \to 0$, and for $v = 0$ because $\limsup |x(t)| = +\infty$).
3. For every $k \in \mathbb{Z}$ and every $u \in (0, 1)$, the tent segment from $(k + u, j)$ through $(k + 1, j + m(1 - u))$ to $(k + 2 - u, j)$ is approximated arbitrarily closely by the ray. As $u$ ranges densely over $(0, 1)$, these segments are dense in the closed tent $\{(x, y) : j \le y \le j + m(1 - |x - (k + 1)|)\}$; taking the union over all $k \in \mathbb{Z}$ yields the exact upper half of $\mathcal{S}_{\theta, m, j}$, and row $j - 1$ identically fills the lower half. Thus $\overline{\mathcal{O}} = \mathcal{S}_{\theta, m, j}$, whose interior contains $\mathbb{R} \times (j - m/2, j + m/2)$. $\square$

---

## 4. Theorem 4 — Exact Orbit Measure Split in Regime 1 for $m \ge 1/\min(\theta, 1 - \theta)$

**Theorem 4.** *Let $\theta \in (0, 1) \setminus \mathbb{Q}$, $\eta := \min(\theta, 1 - \theta)$, and $m > 1$ with $a := 1/m \le \eta$. Then at fixed slope $m$, the exact area-angle (and also $y = 0$ section) fractions of Regime 1 orbits are independent of $\theta$:*
$$f_{\mathrm{closed}}(m) = 2a = \frac{2}{m}, \qquad f_{(0, +2)}(m) = f_{(0, -2)}(m) = \frac{1}{2} - a = \frac{1}{2} - \frac{1}{m}.$$

**Proof.** When $0 < a \le \min(\theta, 1 - \theta)$:
- $H(D_+) = (0, a) \times \{-\} \subset (0, \theta) \times \{-\} \subset W_-$ (since $\theta + a \le 1$ and $a \le \theta$), and symmetrically $H(D_-) = (\theta - a, \theta) \times \{+\} \subset (0, 1 - a) \times \{+\} = W_+$.
- $V(W_+) = (\theta, \theta + 1 - a) \times \{+\} \supset (1 - a, 1) \times \{+\} = D_+$ (since $\theta \le 1 - a$ and $\theta + 1 - a \ge 1$), and symmetrically $V(W_-) = (a, 1) \times \{-\} \supset (\theta, \theta + a) \times \{-\} = D_-$.

Hence $W_+$ (length $1 - a$) splits into an interval $I_0$ of length $1 - 2a$ with $V(I_0) \subset W_+$ ($k = 0$, $(0, +2)$-drift) and an interval $I_1$ of length $a$ with $V(I_1) = D_+$ ($k = 1$, bouncing once via $H$ to $W_-$, closed orbit). Each $u \in W_\pm$ has return arc length $\sqrt{1 + a^2}$, and each $u \in D_+$ has return arc length $2(1 - u)\sqrt{1 + m^2} = \frac{2(1 - u)}{a}\sqrt{1 + a^2}$, whose integral over $(1 - a, 1)$ is $a\sqrt{1 + a^2}$. Total area-time measure across both sheets is $2((1 - a) + a)\sqrt{1 + a^2} = 2\sqrt{1 + a^2}$, yielding $f_{\mathrm{closed}} = \frac{2(a + a)\sqrt{1+a^2}}{2\sqrt{1+a^2}} = 2a$ and $f_{(0, \pm 2)} = \frac{(1 - 2a)\sqrt{1+a^2}}{2\sqrt{1+a^2}} = \frac{1}{2} - a$. $\square$

---

## 5. Theorem 5 — Synthesis for PC-1603, Contrast with `#9582`, and Open Scope

Combining Theorems 1–3 gives a **complete metric classification** of $B(\theta)$ for every irrational $\theta \in (0, 1) \setminus \mathbb{Q}$:
- **Measure $1 - \frac{\ln 2}{\pi} \approx 0.7793644$** (Regimes 1 and 2a): closed periodic or drift-periodic (translation $(0, \pm 2)$ or $(\pm 2, 0)$), with strong constant-velocity escape $|p(t) - tv| = O(1)$ on drift orbits.
- **Measure $\frac{\ln 2}{\pi} \approx 0.2206356$** (Regime 2b): conservative, ergodic on $\mathbb{T}^1 \times \mathbb{Z}$, recurrent, unbounded in both $\pm x$, zero asymptotic velocity $\lim_{t\to\infty} p(t)/t = (0, 0)$ (unbounded $|p(t) - tv|$ for every $v \in \mathbb{R}^2$), and dense in the unbounded periodic open sawtooth strip $\operatorname{int}(\mathcal{S}_{\theta, m, j})$.

Thus every irrational brick tiling $B(\theta)$ **satisfies the geometric PC-1603 trichotomy** for almost every initial state, while exhibiting a **coexistence** of positive-measure integrable and positive-measure strip-ergodic/recurrent dynamics (contrasting with the pure dichotomy examples 1, 2, 3, and 5 reviewed in `arXiv:2602.12896v1`). By contrast, `#9582`'s locally foldable alternating rectangular grid $(3/2, 1/2) \times (5/4, 1/4)$ produces strip-confined rays with **empty-interior closure**, **nonzero** asymptotic speed $|v(m)| = \frac{8m}{12m - 1} \in (\frac{3}{4}, \frac{4}{5})$ for irrational $m \in (\frac{1}{2}, \frac{3}{4})$, and unbounded $|p(t) - tv|$ (at representative slope $m = 3/5 \in (\frac{1}{2}, \frac{3}{4})$: $\delta = \frac{1}{20}$, $\tau = \frac{31\sqrt{34}}{60}$, $v_x = \frac{120}{31\sqrt{34}}$, $|v| = \frac{24}{31}$).

**Strictly open.** General PC-1603 (all locally finite rank-two periodic polygonal tilings of $\mathbb{R}^2$), Question 1's finite-list conjecture, and parallelogram tiling billiards (Question 2 of `arXiv:2602.12896v1`) remain strictly open.
