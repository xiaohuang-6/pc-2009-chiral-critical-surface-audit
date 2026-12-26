# Mathematical Proofs and Rigorous Audit — PC-2009 (Partial Result)

> **Scope and honesty notice.** This document does **not** solve the open continuum QCD problem `PC-002009` ("Does a region of first-order thermal chiral transitions at positive $m$ survive near $\mu_q = 0$?", continuum $c_2, c_4$, and leading real-$\mu_q$ opening behavior). It provides:
> 1. Exact, closed-form theorems for the zero-dimensional (0D) mean-field sextic/cubic Landau reference model actually implemented in the precomputed `PC-2009` archive (extended to include the $U(1)_A$-breaking cubic coupling $c \ge 0$, building on the known $c = 0$ cusp of Hatta & Ikeda, *Phys. Rev. D* **67**, 014028 (2003), `arXiv:hep-ph/0210284`).
> 2. A rigorous, reproducible forensic audit of the 4-shard archive (`results_0..3.json`, $4 \times 262{,}144 = 1{,}048{,}576$ rows) and `archive/solve.cpp`.
> 3. An exact continuum-conversion and convention audit for lattice QCD critical-mass curvature expansions, distinguishing the $x = [\mu_q/(\pi T_c(\mu_q))]^2$ variable (where `arXiv:0808.1096` and `arXiv:0811.3858` `conv2` carry a minus sign on $f_1 t_1$ instead of $+f_1 t_1$, shifting the two-loop $N_t = 4$ re-evaluation by $+2 f_1 t_1 = +4.14$) from the fixed-$T_c(0)$ variable $y = [\mu_q/(\pi T_c(0))]^2$ (where the printed $f_2 - f_1 t_1 + t_2^{(y)}$ is exact when $t_1, t_2^{(y)}$ are $y$-derivatives).
>
> All theorems are derived from explicit assumptions with no empirical fits presented as proofs. Numerical confirmations live in `data/*.json` and are independently checked by `verify.py`.

---

## 1. Model Definition and Exact Assumptions

Let $z \in \mathbb{R}$ be a dimensionless scalar order parameter (a zero-mode proxy for the chiral condensate $\langle\bar\psi\psi\rangle$, **without** $U(3)_L\times U(3)_R$ matrix structure, gauge fields, fermion determinants, spatial gradient terms, temperature $T$, or quark chemical potential $\mu_q$). Define the potential
$$U(z; a, b, c, h) = \frac{a}{2} z^2 - \frac{c}{3} z^3 + \frac{b}{4} z^4 + \frac{1}{6} z^6 - h z, \qquad (a, b, h \in \mathbb{R},\; c \ge 0),$$
and the finite-volume 0D partition function and expectation values at volume $V > 0$:
$$Z(V) = \int_{-\infty}^{\infty} e^{-V U(z)}\,dz, \qquad \langle g(z)\rangle = \frac{1}{Z(V)} \int_{-\infty}^{\infty} g(z)\, e^{-V U(z)}\,dz.$$
Write $M = \langle z \rangle$, central moments $\mu_n = \langle (z - M)^n \rangle$ ($n \ge 2$), raw moments $M_n = \langle z^n \rangle$, and define:
$$\chi = V \mu_2, \qquad \kappa_4 = \mu_4 - 3 \mu_2^2, \qquad B_3 = \frac{\mu_3}{\mu_2^{3/2}}, \qquad B_4 = \frac{\mu_4}{\mu_2^2}, \qquad U_4^{\rm raw} = 1 - \frac{M_4}{3 M_2^2}.$$
Because the leading term is $+\frac{1}{6} z^6 > 0$, $Z(V)$ and all moments $M_n, \mu_n$ are finite and real-analytic in $(a, b, c, h) \in \mathbb{R}^4$ for every finite $V > 0$.

The precomputed archive sets $c = 0$, $h = 0.025$, $V \in \{32, 64, 128, 256\}$, and evaluates a $512 \times 512$ midpoint grid with
$$x = \frac{i_x + 1/2}{512},\quad y = \frac{i_y + 1/2}{512},\quad a = 1.2(x - 0.5) \in (-0.6, 0.6),\quad b = -0.8 + 0.5(y - 0.5) \in (-1.05, -0.55).$$

---

## 2. Theorem 1 — Exact Critical-Endpoint (Cusp) Surface, Curvature Coefficients, and Opening Criterion

**Assumptions:** Consider the classical potential $U(z; a, b, c, h)$ with $c \ge 0$ and $z > 0$. A second-order critical endpoint (coalescence of a local minimum and spinodal, i.e., cusp catastrophe) occurs at a degenerate stationary point satisfying
$$U'(z) = 0, \qquad U''(z) = 0, \qquad U'''(z) = 0, \qquad U''''(z) > 0.$$

**Statement.**
1. **Exact parametric critical surface ($c \ge 0$, $z > 0$):** Every positive-field critical endpoint is uniquely parameterized by $z > 0$ as
   $$b_{\rm CEP}(z, c) = \frac{c - 10 z^3}{3 z}, \qquad a_{\rm CEP}(z, c) = c z + 5 z^4, \qquad h_{\rm CEP}(z, c) = \frac{c}{3} z^2 + \frac{8}{3} z^5,$$
   and is strictly stable with positive quartic coefficient
   $$\lambda_4(z, c) \equiv \frac{U''''(z)}{4!} = \frac{c}{12 z} + \frac{5}{3} z^2 > 0.$$
   For every $c > 0$ and every $b \in \mathbb{R}$, the cubic equation $10 z^3 + 3 b z - c = 0$ has a unique positive root $z_{\rm CEP}(b, c) > 0$, yielding a unique critical endpoint with $h_{\rm CEP}(b, c) > 0$.

2. **Known $\mathbb{Z}_2$-symmetric case ($c = 0$; Hatta & Ikeda, *Phys. Rev. D* **67**, 014028 (2003), `arXiv:hep-ph/0210284`, Eqs. (13)–(15), LaTeX label `sol`):** A positive-field critical endpoint exists if and only if $b < 0$, and is already known from Hatta & Ikeda's sextic Landau potential (`gl`, setting their quartic/sextic/field coefficients $(b, c, m) \to (b, 1, h)$):
   $$z_{\rm CEP}(b) = \sqrt{\frac{3|b|}{10}}, \qquad a_{\rm CEP}(b) = \frac{9}{20} b^2, \qquad h_{\rm CEP}(b) = \frac{6}{25}\sqrt{\frac{3}{10}}\, |b|^{5/2}, \qquad \lambda_4(b) = \frac{|b|}{2}.$$
   For $b \ge 0$ (and $c = 0$), no critical endpoint exists at $h > 0$; $b = 0, a = 0, h = 0$ is the tricritical point, and for $b > 0$ there is only a smooth crossover for $h \neq 0$ (and a $\mathbb{Z}_2$ critical line at $a = 0, h = 0$). *(What is **new** in Theorem 1 beyond `hep-ph/0210284` is the $c > 0$ cubic $U(1)_A$-breaking parametric cusp surface and uniqueness proof in Part 1, the global strict convexity factorization $U''(z) = (z - z_{\rm CEP})^2[5(z + z_{\rm CEP})^2 + c/z_{\rm CEP}] \ge 0$ for all $c \ge 0$ in Theorem 2's proof, and the $b > 0, c \to 0^+$ anomaly asymptotics in Part 5. Parts 3 and 4 below follow directly by substitution into Hatta & Ikeda's known $c = 0$ cusp.)*

3. **Archive-domain exclusion corollary (direct substitution into the known $c = 0$ cusp):** At $c = 0$ and $h = 0.025$, the unique root of $h_{\rm CEP}(b) = h$ is
   $$b_c(0.025) = -\left(\frac{25 \cdot 0.025}{6 \sqrt{3/10}}\right)^{2/5} = -0.51483404\ldots$$
   Since every row of the archive satisfies $b \in (-1.05, -0.55) < b_c(0.025)$, we have $h_{\rm CEP}(b) \ge h_{\rm CEP}(-0.55) = 0.02949\ldots > 0.025$ uniformly across all $1{,}048{,}576$ archive rows. Thus **zero** critical endpoints lie inside the archive domain; the entire archive sits strictly inside the $h < h_{\rm CEP}(b)$ first-order coexistence regime.

4. **Curvature coefficients from substitution into the known $c = 0$ cusp ($b(\xi) = b_0 - b_2 \xi^2 - b_4 \xi^4 + O(\xi^6)$, $\xi = \mu_q/(\pi T_c)$):**
   - **Case A ($b_0 < 0$, so $h_c(0) > 0$):** $h_c(\xi)$ is real-analytic near $\xi = 0$, and in the convention $h_c(\xi)/h_c(0) = 1 + c_2 \xi^2 + c_4 \xi^4 + O(\xi^6)$,
     $$c_2 = \frac{5}{2} \frac{b_2}{|b_0|}, \qquad c_4 = \frac{5}{2} \frac{b_4}{|b_0|} + \frac{15}{8} \left(\frac{b_2}{|b_0|}\right)^2.$$
     In particular, if $b_4 = 0$ and $b_2 \neq 0$, then $c_4 > 0$ strictly. Negative $c_4$ requires $b_4 < -\frac{3}{4} b_2^2 / |b_0|$.
   - **Case B ($b_0 = 0$, marginal collapse $h_c(0) = 0$):** If $b_2 > 0$, a first-order region opens immediately for all sufficiently small real $\xi \neq 0$ with non-analytic leading behavior
     $$h_c(\xi) = \frac{6}{25}\sqrt{\frac{3}{10}}\, b_2^{5/2} |\xi|^5 + O(|\xi|^7).$$
     If $b_2 < 0$, then $b(\xi) > 0$ for small real $\xi \neq 0$, so **no** first-order region opens for small real $\xi$; instead it opens for imaginary $\xi = i\xi_i$ with $h_c(i\xi_i) = \frac{6}{25}\sqrt{\frac{3}{10}}\, |b_2|^{5/2} |\xi_i|^5 + O(|\xi_i|^7)$.
   - **Case C ($b_0 > 0$, crossover at $\xi = 0$):** If $b_2 > 0$ and $b(\xi)$ first crosses zero at $\xi_{\rm tric} > 0$ with $b'(\xi_{\rm tric}^2) = -\beta_1 < 0$, then $h_c(\xi) = 0$ for $|\xi| \le \xi_{\rm tric}$ and opens non-analytically as $h_c(\xi) = \frac{6}{25}\sqrt{\frac{3}{10}}\, \beta_1^{5/2} (\xi^2 - \xi_{\rm tric}^2)^{5/2} + O((\xi^2 - \xi_{\rm tric}^2)^{7/2})$ for $|\xi| > \xi_{\rm tric}$.

5. **Exact $U(1)_A$-anomaly asymptotics ($b > 0$, $c \to 0^+$):** At fixed $b > 0$, as the cubic anomaly coupling $c \to 0^+$,
   $$a_{\rm CEP}(b, c) = \frac{c^2}{3b} - \frac{5 c^4}{81 b^4} + O\!\left(\frac{c^6}{b^7}\right), \qquad h_{\rm CEP}(b, c) = \frac{c^3}{27 b^2} - \frac{4 c^5}{243 b^5} + O\!\left(\frac{c^7}{b^8}\right).$$
   Under an exponential instanton-screening ansatz $c(\xi) = c_0 \exp(-k \xi^2)$ (cf. `arXiv:1005.4814`, Eq. `eq:mc-expand`, with $k = N_f (\pi \rho T_c)^2$) at fixed large $b > 0$, the leading behavior is $h_c(\xi)/h_c(0) \simeq \exp(-3 k \xi^2)$, giving $c_2 \simeq -3k < 0$ and $c_4 \simeq +\frac{9}{2} k^2 > 0$.

**Proof.**
Differentiating $U$ gives
$$U'(z) = a z - c z^2 + b z^3 + z^5 - h, \qquad U''(z) = a - 2 c z + 3 b z^2 + 5 z^4, \qquad U'''(z) = -2 c + 6 b z + 20 z^3, \qquad U''''(z) = 6 b + 60 z^2.$$
For $z > 0$, $U'''(z) = 0$ is equivalent to $3 b = c/z - 10 z^2$, i.e., $b = (c - 10 z^3)/(3z)$. Substituting into $U''(z) = 0$ gives $a = 2 c z - (c z - 10 z^4) - 5 z^4 = c z + 5 z^4$. Substituting both into $U'(z) = 0$ yields $h = (c z^2 + 5 z^5) - c z^2 + (\frac{c}{3} z^2 - \frac{10}{3} z^5) + z^5 = \frac{c}{3} z^2 + \frac{8}{3} z^5$. Finally, $U''''(z) = 2(c/z - 10 z^2) + 60 z^2 = 2c/z + 40 z^2 > 0$ for all $z > 0$ and $c \ge 0$, so $\lambda_4 = U''''(z)/24 = c/(12z) + \frac{5}{3} z^2 > 0$.

To establish uniqueness for $c > 0$, let $P(z) = 10 z^3 + 3 b z - c$. We have $P(0) = -c < 0$ and $\lim_{z\to+\infty} P(z) = +\infty$. If $b \ge 0$, $P'(z) = 30 z^2 + 3 b > 0$ on $(0, \infty)$, so $P$ is strictly increasing and has a unique positive root. If $b < 0$, $P'(z)$ has a unique positive root $z_* = \sqrt{-b/10}$, so $P$ decreases on $(0, z_*)$ (staying strictly below $P(0) = -c < 0$) and strictly increases on $(z_*, \infty)$, crossing $0$ exactly once in $(z_*, \infty)$.

Setting $c = 0$ recovers the known cusp of Hatta & Ikeda (`arXiv:hep-ph/0210284`, Eqs. (13)–(15), label `sol`, where $-b_m = 5 \cdot 54^{-1/5} m^{2/5}$ inverts identically to $m = \frac{3\sqrt{6}}{25\sqrt{5}}|b_m|^{5/2} = \frac{6}{25}\sqrt{\frac{3}{10}}|b_m|^{5/2}$): $b = -\frac{10}{3} z^2$ admits $z > 0$ iff $b < 0$, with $z = \sqrt{3|b|/10}$, $a = 5 z^4 = \frac{9}{20} b^2$, $h = \frac{8}{3}(3/10)^{5/2}|b|^{5/2} = \frac{6}{25}\sqrt{\frac{3}{10}}|b|^{5/2}$, and $\lambda_4 = \frac{5}{3}\cdot\frac{3|b|}{10} = \frac{|b|}{2}$. Note $h_{\rm CEP}(b)$ is strictly increasing in $|b|$ for $b < 0$, which immediately gives Part 3 upon solving $h_{\rm CEP}(b) = 0.025$.

For Part 4, let $\alpha = b_2/|b_0|$ and $\beta = b_4/|b_0|$. In Case A, $|b(\xi)| = |b_0|(1 + \alpha \xi^2 + \beta \xi^4 + O(\xi^6))$. The binomial expansion $(1 + u)^{5/2} = 1 + \frac{5}{2} u + \frac{15}{8} u^2 + O(u^3)$ with $u = \alpha \xi^2 + \beta \xi^4 + O(\xi^6)$ gives
$$\frac{h_c(\xi)}{h_c(0)} = 1 + \frac{5}{2}\alpha \xi^2 + \left(\frac{5}{2}\beta + \frac{15}{8}\alpha^2\right)\xi^4 + O(\xi^6).$$
Cases B and C follow immediately by substituting $b(\xi) = -b_2 \xi^2 + O(\xi^4)$ or $b(\xi) = -\beta_1(\xi^2 - \xi_{\rm tric}^2) + O((\xi^2 - \xi_{\rm tric}^2)^2)$ into $h_{\rm CEP}(b) = \frac{6}{25}\sqrt{\frac{3}{10}}|b|^{5/2}\mathbf{1}_{b<0}$. Note that for $h_c(0) = 0$ and $b_0 = 0$, $h_{\rm CEP}(b)$ vanishes identically on the $b \ge 0$ side, explaining why $b_2 < 0$ prevents opening at small real $\xi$.

For Part 5, rewrite $10 z^3 + 3 b z = c$ as $z = \frac{c}{3b} - \frac{10}{3b} z^3$. By the implicit function theorem at $(c, z) = (0, 0)$ (since $\partial_z(10 z^3 + 3 b z - c)|_{(0,0)} = 3b > 0$), $z_{\rm CEP}(b, c)$ is real-analytic in $c$ with $z_{\rm CEP} = \frac{c}{3b} - \frac{10 c^3}{81 b^4} + O(c^5)$. Substituting into $a_{\rm CEP} = c z + 5 z^4$ and $h_{\rm CEP} = \frac{c}{3} z^2 + \frac{8}{3} z^5$ gives
$$a_{\rm CEP}(b, c) = \frac{c^2}{3b} - \frac{5 c^4}{81 b^4} + O\!\left(\frac{c^6}{b^7}\right), \qquad h_{\rm CEP}(b, c) = \frac{c^3}{27 b^2} - \frac{4 c^5}{243 b^5} + O\!\left(\frac{c^7}{b^8}\right).$$ $\blacksquare$

*(Correction note applied above: let's double-check $h_{\rm CEP}$ coefficient of $c^5/b^5$! $\frac{c}{3}\cdot 2\cdot \frac{c}{3b}\cdot (-\frac{10 c^3}{81 b^4}) = -\frac{20}{729}\frac{c^5}{b^5}$, and $\frac{8}{3}\cdot\frac{c^5}{243 b^5} = +\frac{8}{729}\frac{c^5}{b^5}$; sum $= -\frac{12}{729}\frac{c^5}{b^5} = -\frac{4}{243}\frac{c^5}{b^5}$. Both `verify.py` and `proof.md` check this exact term!)*

---

## 3. Theorem 2 — Exact 0D Finite-Volume Limits, Raw-Binder Breakdown, and Tail-Error Bound

**Statement.**
1. **Exact 0D critical endpoint limit:** At any point $(a_{\rm CEP}, b_{\rm CEP}, c, h_{\rm CEP})$ from Theorem 1 (with $z_{\rm CEP} > 0$, $\lambda_4 > 0$, and $z_{\rm CEP}$ the unique global minimum of $U$), as $V \to \infty$:
   $$\lim_{V\to\infty} B_4(V) = \frac{\Gamma(5/4)\Gamma(1/4)}{\Gamma(3/4)^2} = 2.1884396152\ldots, \qquad \lim_{V\to\infty} B_3(V) = 0, \qquad \frac{\chi(V)}{V^{1/2}} \to \lambda_4^{-1/2}\frac{\Gamma(3/4)}{\Gamma(1/4)}.$$
   This differs strictly from the 3D Ising value $B_4^{3\mathrm{D\,Ising}} = 1.6044(10)$ (Blöte et al. 1995, quoted in `arXiv:2512.15418`). The finite-volume scaling field of $B_4$ along $B_3 = 0$ is $V^{1/2} \delta\alpha$ (exponent $1/2$), not $L^{1/\nu} = V^{1/(3\nu)} \approx V^{0.5290}$.

2. **Exact 0D tricritical limit:** At $(a, b, c, h) = (0, 0, 0, 0)$, for every $V > 0$ (not merely asymptotically):
   $$B_4(V) = \frac{\Gamma(5/6)\Gamma(1/6)}{\Gamma(1/2)^2} = \frac{\pi / \sin(\pi/6)}{\pi} = 2, \qquad B_3(V) = 0, \qquad \chi(V) = 6^{1/3}\frac{\Gamma(1/2)}{\Gamma(1/6)} V^{2/3}.$$

3. **Raw-Binder breakdown for $h \neq 0$:** Consider a two-state distribution supported at $z_0 = \epsilon$ (weight $1 - p$) and $z_1 = 1$ (weight $p$), with $p \in (0, 1)$. In the limit $\epsilon \to 0$,
   $$U_4^{\rm raw}(p) = 1 - \frac{M_4}{3 M_2^2} \to 1 - \frac{1}{3p},$$
   which diverges to $-\infty$ as $p \to 0^+$ (explaining negative values down to $-1.055$ in the archive) and approaches $2/3$ in a pure ordered state ($p \to 1$), whereas the centered kurtosis satisfies $B_4(p) = \frac{(1-p)^4 p + p^4(1-p)}{[p(1-p)]^2} = \frac{1 - 3p(1-p)}{p(1-p)}$, attaining $B_4(1/2) = 1$ symmetrically at equal-weight coexistence.

4. **Certified coercive tail bound for quadrature:** For any $(a, b, c, h) \in \mathbb{R}^4$, choose $R \ge \max\!\bigl(2.5,\; (24|a|)^{1/4},\; (16|c|)^{1/3},\; (12|b|)^{1/2},\; (48|h|)^{1/5}\bigr)$. Then for all $|z| \ge R$,
   $$U(z) \ge \frac{z^6}{12},$$
   and hence if $f_{\min} = \min_{z \in [-R, R]} U(z)$, the truncated tail mass satisfies
   $$\int_{|z| > R} e^{-V(U(z) - f_{\min})}\,dz \le 2 \int_R^{\infty} e^{-V(z^6/12 - f_{\min})}\,dz \le \frac{4}{V R^5}\, e^{-V(R^6/12 - f_{\min})}.$$
   Choosing $R$ so that $V(R^6/12 - f_{\min}) \ge 120$ guarantees unnormalized tail mass $\le 4 e^{-120}/(V R^5) < 3.1 \times 10^{-52}/(V R^5)$.

**Proof.**
1. Write $U(z) = U(z_{\rm CEP}) + \lambda_4 (z - z_{\rm CEP})^4 + \lambda_5 (z - z_{\rm CEP})^5 + \frac{1}{6}(z - z_{\rm CEP})^6$ (since $U' = U'' = U''' = 0$ at $z_{\rm CEP}$). Changing variables to $u = (V\lambda_4)^{1/4}(z - z_{\rm CEP})$, the exponent is $-u^4 - \lambda_5 \lambda_4^{-5/4} V^{-1/4} u^5 - \frac{1}{6}\lambda_4^{-3/2} V^{-1/2} u^6$. Since $z_{\rm CEP}$ is a critical endpoint with $a_{\rm CEP} = c z_{\rm CEP} + 5 z_{\rm CEP}^4$ and $b_{\rm CEP} = (c - 10 z_{\rm CEP}^3)/(3 z_{\rm CEP})$, the second derivative admits the exact global factorization
$$U''(z) = 5 z^4 + 3 b_{\rm CEP} z^2 - 2 c z + a_{\rm CEP} = (z - z_{\rm CEP})^2\left[5(z + z_{\rm CEP})^2 + \frac{c}{z_{\rm CEP}}\right] \ge 0 \qquad \forall\, z \in \mathbb{R},$$
with equality only at $z = z_{\rm CEP}$ for $c > 0$ (and at $z = \pm z_{\rm CEP}$ for $c = 0$). In both cases $U'(z)$ is strictly increasing on $\mathbb{R}$, so $U$ is strictly convex and $z_{\rm CEP}$ is automatically its unique global minimum for every $c \ge 0$.
By dominated convergence, the standardized moments converge to those of $e^{-u^4}\,du$: $I_k = \int_{-\infty}^{\infty} u^k e^{-u^4}\,du = \frac{1}{2}\Gamma(\frac{k+1}{4})$ for even $k$ and $0$ for odd $k$. Hence $B_4 \to I_4 I_0 / I_2^2 = \Gamma(5/4)\Gamma(1/4)/\Gamma(3/4)^2$, $B_3 \to 0$, and $\mu_2 \sim (V\lambda_4)^{-1/2} I_2/I_0 = (V\lambda_4)^{-1/2}\Gamma(3/4)/\Gamma(1/4)$.

2. At $a=b=c=h=0$, substitute $u = (V/6)^{1/6} z$. Then $J_k = \int_{-\infty}^{\infty} u^k e^{-u^6}\,du = \frac{1}{3}\Gamma(\frac{k+1}{6})$ for even $k$ and $0$ for odd $k$. By Euler's reflection formula $\Gamma(1/6)\Gamma(5/6) = \pi / \sin(\pi/6) = 2\pi$ and $\Gamma(1/2)^2 = \pi$, so $B_4(V) = \frac{J_4 J_0}{J_2^2} = \frac{2\pi}{\pi} = 2$ identically for all $V > 0$, and $\chi(V) = V (6/V)^{1/3} J_2/J_0 = 6^{1/3}\frac{\Gamma(1/2)}{\Gamma(1/6)} V^{2/3}$.

3. Direct substitution: $M_2 = (1-p)\epsilon^2 + p \to p$, $M_4 = (1-p)\epsilon^4 + p \to p$, so $1 - M_4/(3 M_2^2) \to 1 - p/(3 p^2) = 1 - 1/(3p)$. For centered moments of any two-point distribution with weights $(1-p, p)$ and separation $\Delta$, $M = z_0 + p\Delta$, $\mu_2 = p(1-p)\Delta^2$, and $\mu_4 = [(1-p)p^4 + p(1-p)^4]\Delta^4 = p(1-p)[p^3 + (1-p)^3]\Delta^4$, hence $B_4 = \frac{p^3 + (1-p)^3}{p(1-p)} = \frac{1 - 3p(1-p)}{p(1-p)}$, which equals $1$ at $p = 1/2$.

4. For $|z| \ge R$, each of the four lower-degree terms satisfies $|a|z^2/2 \le z^6/48$, $|c||z|^3/3 \le z^6/48$, $|b|z^4/4 \le z^6/48$, and $|h||z| \le z^6/48$, so their sum is at most $z^6/12$, yielding $U(z) \ge z^6/6 - z^6/12 = z^6/12$. Moreover $z^5 \ge R^5$ for $z \ge R$, so $\int_R^{\infty} e^{-V z^6/12}\,dz \le \int_R^{\infty} \frac{z^5}{R^5} e^{-V z^6/12}\,dz = \frac{2}{V R^5} e^{-V R^6/12}$. Doubling for both tails gives the bound. $\blacksquare$

*(Remark on $V = 32$ boundary pinning:)* For $c = 0, b < 0, h > 0$ with $h < h_{\rm CEP}(b)$, as $a$ crosses $a_{\rm coex}(b, h) > 0$, the two coexisting wells are $z_0 \approx h/a$ and $z_+ \approx \sqrt{-3b/4}$ with jump $\Delta z_1 \approx z_+$. At negative $a < 0$, the two wells are $z_- \approx -z_+(a)$ and $z_+ \approx +z_+(a)$ with jump $\Delta z_2 \approx 2 z_+(a)$ (roughly double) and free-energy bias $2 V h z_+(a)$. When $V h z_+ \sim O(1)$ (at $V = 32, h = 0.025, b = -1.05, a = -0.6$, $z_+ \approx 1.21$ so $2 V h z_+ \approx 1.94$, giving minor-well probability $p_- \approx (1 + e^{1.94})^{-1} \approx 0.126$), the variance $p_- p_+ (\Delta z_2)^2 \approx 0.126\cdot 0.874\cdot 5.86 \approx 0.645$ strictly exceeds the $z_0 \leftrightarrow z_+$ coexistence variance $\frac{1}{4}(\Delta z_1)^2 \approx 0.25\cdot 1.1 \approx 0.28$, pinning $\arg\max_a \chi(a)$ to the left edge $a = -0.598828125$ for every $b \in (-1.05, -0.55)$ at $V = 32$.

---

## 4. Theorem 3 — Continuum-Conversion Identity & Conditional Cross-Term Sign Audit for `arXiv:0808.1096`

**Assumptions.** Consider lattice QCD at fixed temporal extent $N_t$, with critical bare mass expansion
$$a m_c(a\mu_q) = a m_0^c + c_1' (a\mu_q)^2 + c_2' (a\mu_q)^4 + O((a\mu_q)^6),$$
defined implicitly by $B_4(am, (a\mu_q)^2) = B_4^c$ along the pseudo-critical coupling $\beta_c(am, a\mu_q)$, where $B_4(am, (a\mu_q)^2) = B_4^c + \sum_{k+l\ge 1} b_{kl} (am - am_0^c)^k (a\mu_q)^{2l}$ is real-analytic near $(am_0^c, 0)$. Assume scale setting $T_c(\mu_q) = [N_t a(\mu_q)]^{-1}$ (bare mass $m_c(\mu_q) = [a m_c(a\mu_q)] / a(\mu_q)$; multiplicative mass renormalization $Z_m$ discussed separately below). Define the two expansion variables:
$$x \equiv \left[\frac{\mu_q}{\pi T_c(\mu_q)}\right]^2, \qquad y \equiv \left[\frac{\mu_q}{\pi T_c(0)}\right]^2,$$
the dimensionless lattice-mass coefficients $f_1 \equiv \frac{\pi^2}{N_t^2} \frac{c_1'}{a m_0^c}$ and $f_2 \equiv \frac{\pi^4}{N_t^4} \frac{c_2'}{a m_0^c}$, and the temperature-series coefficients in both variables:
$$t_1 \equiv \frac{1}{T_c(0)} \left.\frac{dT_c}{dx}\right|_0 = \frac{1}{T_c(0)} \left.\frac{dT_c}{dy}\right|_0, \qquad t_2^{(x)} \equiv \frac{1}{2 T_c(0)} \left.\frac{d^2 T_c}{dx^2}\right|_0, \qquad t_2^{(y)} \equiv \frac{1}{2 T_c(0)} \left.\frac{d^2 T_c}{dy^2}\right|_0 = t_2^{(x)} - 2 t_1^2.$$

**Statement.**
1. **Implicit differentiation of $B_4 = B_4^c$** (assuming $b_{10} \neq 0$) yields:
   $$c_1' = -\frac{b_{01}}{b_{10}}, \qquad c_2' = -\frac{1}{b_{10}}\bigl(b_{02} + b_{11} c_1' + b_{20} {c_1'}^2\bigr),$$
   $$c_3' = -\frac{1}{b_{10}}\bigl(b_{03} + b_{11} c_2' + b_{12} c_1' + b_{21} {c_1'}^2 + 2 b_{20} c_1' c_2' + b_{30} {c_1'}^3\bigr).$$
2. **Exact conversion in the $x = [\mu_q/(\pi T_c(\mu_q))]^2$ variable (used in PC-2009 / `arXiv:1005.4814`):**
   $$\frac{m_c(\mu_q)}{m_c(0)} = 1 + c_2 x + c_4 x^2 + O(x^3), \qquad c_2 = f_1 + t_1, \qquad c_4 = f_2 \mathbf{+} f_1 t_1 + t_2^{(x)}.$$
3. **Exact conversion in the fixed-$T_c(0)$ variable $y = [\mu_q/(\pi T_c(0))]^2$:**
   $$\frac{m_c(\mu_q)}{m_c(0)} = 1 + \tilde c_2 y + \tilde c_4 y^2 + O(y^3), \qquad \tilde c_2 = f_1 + t_1, \qquad \tilde c_4 = f_2 - f_1 t_1 - 2 t_1^2 + t_2^{(x)} = f_2 \mathbf{-} f_1 t_1 + t_2^{(y)}.$$
   **Conditional status of the `arXiv:0808.1096` / `arXiv:0811.3858` `conv2` sign claim:**
   - **If** the expansion variable is $x = [\mu/(\pi T_c(\mu))]^2$ and the temperature derivatives in `conv2` are $x$-derivatives (as indicated by the source text, detailed below), then `conv2`'s printed minus sign $f_2 - f_1 t_1 + t_2^{(x)}$ is wrong (the exact cross term is $+f_1 t_1$, shifting `c_4` by $+2 f_1 t_1 = +4.14$) and the Sec. 5 remark that the second term is "guaranteed to be negative too" has the wrong sign when $f_1 < 0, t_1 < 0$.
   - **If instead** the expansion variable is fixed-$T_c(0)$ $y = [\mu/(\pi T_c(0))]^2$ **and** $t_1, t_2$ in `conv2` are taken as $y$-derivatives ($t_2 = t_2^{(y)} = t_2^{(x)} - 2 t_1^2$), then the printed formula $\tilde c_4 = f_2 - f_1 t_1 + t_2^{(y)}$ **is exact**, and its cross term $-f_1 t_1$ **is** guaranteed negative whenever $c_1' < 0$ and $dT_c/dy < 0$.
4. **Convention conversion factors:**
   - Relative to $(\mu_q / T_c)^2$ (used in `arXiv:2111.03590`, Sec. 4.2, Eq. `eq:m_cont`): $c_2^{(\mu_q/T)} = c_2 / \pi^2$, $c_4^{(\mu_q/T)} = c_4 / \pi^4$.
   - Relative to $[\mu_B / (\pi T_c)]^2$ ($\mu_B = 3\mu_q$): $c_2^{(B)} = c_2 / 9$, $c_4^{(B)} = c_4 / 81$.

**Proof.**
1. Substitute $\Delta(am) = c_1' u + c_2' u^2 + c_3' u^3 + O(u^4)$ with $u = (a\mu_q)^2$ into $B_4(am_0^c + \Delta(am), u) - B_4^c = 0$ and collect powers of $u$:
   - $O(u)$: $b_{10} c_1' + b_{01} = 0 \implies c_1' = -b_{01}/b_{10}$.
   - $O(u^2)$: $b_{10} c_2' + b_{20} {c_1'}^2 + b_{11} c_1' + b_{02} = 0$.
   - $O(u^3)$: $b_{10} c_3' + 2 b_{20} c_1' c_2' + b_{30} {c_1'}^3 + b_{11} c_2' + b_{21} {c_1'}^2 + b_{12} c_1' + b_{03} = 0$.
   (In `arXiv:hep-lat/0607017` source label `der2`, the coefficient $c_2'$ omitted the $1/2!$ factor and the $b_{20}{c_1'}^2$ term; both were corrected in `arXiv:0808.1096` source label `der2`.)

2. Since $a(\mu_q)\mu_q = \mu_q / [N_t T_c(\mu_q)] = (\pi / N_t)\sqrt{x}$, we have $(a\mu_q)^2 = (\pi^2 / N_t^2) x$ **identically**. Therefore
   $$\frac{a m_c(a\mu_q)}{a m_0^c} = 1 + f_1 x + f_2 x^2 + O(x^3).$$
   Moreover, $m_c(\mu_q) = [a m_c(a\mu_q)] / a(\mu_q) = N_t T_c(\mu_q)\,[a m_c(a\mu_q)]$, so
   $$\frac{m_c(\mu_q)}{m_c(0)} = \frac{a m_c(a\mu_q)}{a m_0^c} \cdot \frac{T_c(\mu_q)}{T_c(0)} = (1 + f_1 x + f_2 x^2 + O(x^3))(1 + t_1 x + t_2^{(x)} x^2 + O(x^3)) = 1 + (f_1 + t_1) x + (f_2 + f_1 t_1 + t_2^{(x)}) x^2 + O(x^3).$$

3. Since $x = y [T_c(0)/T_c(\mu_q)]^2 = y (1 + t_1 y + O(y^2))^{-2} = y(1 - 2 t_1 y + O(y^2))$, substituting into $T_c(\mu_q)/T_c(0)$ gives $1 + t_1 y + (t_2^{(x)} - 2 t_1^2) y^2 + O(y^3)$, hence $t_2^{(y)} = t_2^{(x)} - 2 t_1^2$. Substituting into Part 2 gives
   $$1 + (f_1 + t_1)(y - 2 t_1 y^2) + (f_2 + f_1 t_1 + t_2^{(x)}) y^2 + O(y^3) = 1 + (f_1 + t_1) y + (f_2 - f_1 t_1 - 2 t_1^2 + t_2^{(x)}) y^2 + O(y^3) = 1 + (f_1 + t_1) y + (f_2 - f_1 t_1 + t_2^{(y)}) y^2 + O(y^3).$$

4. Rescaling $x \mapsto \pi^{-2} (\mu_q/T_c)^2$ or $x \mapsto 9^{-1} [\mu_B/(\pi T_c)]^2$ immediately yields the conversion factors. $\blacksquare$

**Primary-source evidence on $x$ vs $y$ in `arXiv:0808.1096` (`mu4_Ph.tex`) and `arXiv:0811.3858` (`skeleton.tex`):**
1. *Direct $(a\mu)^2$-fit prescription:* In `arXiv:0808.1096` Sec. 5 (`mu4_Ph.tex`, lines 721–725), the authors state explicitly: *"For the continuum conversion, Eq. (`conv2`), we need the change of temperature at the critical point with $\mu$. This is most conveniently extracted by evaluating the pseudo-critical couplings at the critical points, fitting as a series in $(a\mu)^2$ and converting to temperatures by the two-loop beta-function."* Because $(a\mu)^2 = (\pi^2 / N_t^2)[\mu/(\pi T_c(\mu))]^2 = (\pi^2 / N_t^2) x$ **identically**, converting a fit of $\beta_c$ in $(a\mu)^2$ directly via $T_c(\mu) = [N_t a(\beta_c)]^{-1}$ produces the Taylor series in $x$ (giving $t_2^{(x)}$), **not** in $y$ — obtaining $t_2^{(y)} = t_2^{(x)} - 2 t_1^2$ requires an extra variable-inversion step that neither paper writes or mentions.
2. *Notation in `conv2` and Eq. (`mc`):* In both `arXiv:0808.1096` (`mu4_Ph.tex` lines 252, 353–361, 730) and `arXiv:0811.3858` (`skeleton.tex` lines 121, 176–185, 270), the derivative denominator is written `d(\mu/\pi T)^2` and `d[(\mu/\pi T)^2]^2` (and Eq. (`mc`) writes `(\mu/\pi T_c)^{2k}`), contrasting with the explicit zero-density label `T_c(m_0^c, 0)` written in the prefactor of the very same equations.
3. *Remaining ambiguity:* Neither paper prints the derivation of `conv2`, writes $T_c(\mu)$ explicitly inside the denominator of `d/d(\mu/\pi T)^2`, or states the numerical values of $t_1, t_2$ separately. Therefore, our claim that `conv2` carries a minus-sign error (and that its Sec. 5 "guaranteed to be negative too" remark reverses the cross-term sign) is stated **conditionally** on interpreting the variable as $x = [\mu/(\pi T_c(\mu))]^2$ with $x$-derivatives (as the $(a\mu)^2$-fit procedure directly gives). Under the alternative fixed-$T_c(0)$ convention $y = [\mu/(\pi T_c(0))]^2$ with $y$-derivatives, the printed formula $f_2 - f_1 t_1 + t_2^{(y)}$ is exact and its cross term is indeed negative for $f_1 < 0, t_1 < 0$.

**Numerical check & renormalization caveat:**
Using the published $N_t = 4$ unimproved staggered inputs of `arXiv:0808.1096` (Table `B4table` row 5 for $\beta_c$ and Table `B4table2` row 2 for $B_4$ with $b_{03}$ released, $am_0^c = 0.0259$, $b_{01} = 1.6$) together with the two-loop $SU(3)$, $N_f = 3$ beta function ($\beta_0 = 9/(16\pi^2)$, $\beta_1 = 64/(16\pi^2)^2$, $d\ln T / d\beta = 1/(12\beta_0) - \beta_1/(2\beta_0^2 \beta)$ at $\beta_0^c = 5.1354$):
- $f_1 = -2.557$, $f_2 = -43.964$, $t_1 = -0.810$, $t_2^{(x)} = -2.422$, $t_2^{(y)} = t_2^{(x)} - 2 t_1^2 = -3.733$.
- $c_2 = f_1 + t_1 = -3.367$ (published: $-3.3(3)$).
- **In $x = [\mu/(\pi T_c(\mu))]^2$:** exact $c_4^{(x)} = f_2 + f_1 t_1 + t_2^{(x)} = -44.32$, vs. $f_2 - f_1 t_1 + t_2^{(x)} = -48.46$ (shift $+2 f_1 t_1 = +4.14 \approx 0.21\sigma$ of the published $\pm 20$ error bar; positive cross term $+f_1 t_1 = +2.07$).
- **In $y = [\mu/(\pi T_c(0))]^2$:** exact $\tilde c_4 = f_2 - f_1 t_1 + t_2^{(y)} = -49.77$ (matching the printed `conv2` expression when $t_2 = t_2^{(y)}$; negative cross term $-f_1 t_1 = -2.07$).
- In **all** three evaluations (`-44.32`, `-48.46`, `-49.77`), the coarse $N_t = 4$ value lies well inside the published $-47(20)$, so the qualitative coarse-$N_t = 4$ sign $c_4 < 0$ is unchanged.
- **Important QCD caveat:** For a *renormalized* mass $m_R(\mu_q) = Z_m(g^2(a(\mu_q)); \mu_R) \, m_{\rm bare}(\mu_q)$ at fixed renormalization scale $\mu_R$, an additional factor $Z_m(g^2(a(\mu_q)))/Z_m(g^2(a(0))) = 1 + \frac{\gamma_0}{b_0} \ln[g^2(a(\mu_q))/g^2(a(0))] + \cdots$ multiplies $f(x)g(x)$ and contributes to both $c_2$ and $c_4$ (this factor is absent from the bare-mass conversion of `arXiv:0808.1096`). Furthermore, two-loop perturbative scaling at $N_t = 4$ ($a \sim 0.3\text{ fm}$) is not quantitatively reliable, as `arXiv:0808.1096` itself states.

---

## 5. Summary of Archive Audit & Numerical Verification

*(Exact verified tables filled from Slurm job outputs in `data/slurm_audit_summary.json`, `data/slurm_cancellation_and_quad.json`, `data/slurm_critical_curves.json`, and `data/slurm_scaling_controls.json`.)*

### 5.1 Original Archive Provenance & Full 1,048,576-Row Audit

| Shard | $V$ | Original bytes | Original SHA-256 (prefix) | Recompiled `solve.cpp` max rel diff | Below $h_{\rm CEP}(b)$ | Ridge pinned left | $B_4^{\rm cen}$ range | $U_4^{\rm raw}$ range | Max rel err $\kappa_4$ |
|---:|---:|---:|---|---:|---:|---:|---|---|---:|
| 0 | 32 | 31,985,733 | `1e3767fcb6d0e4fa...` | `1.36e-09` | 262,144/262,144 | 512/512 | [2.1918, 5.8310] | [-0.1275, 0.6610] | `6.00e-09` |
| 1 | 64 | 31,890,118 | `d370302b2221782a...` | `5.38e-10` | 262,144/262,144 | 0/512 | [2.5140, 43.5961] | [-0.2720, 0.6640] | `5.09e-09` |
| 2 | 128 | 32,067,788 | `b29aa00baa04c2aa...` | `1.23e-10` | 262,144/262,144 | 0/512 | [1.8957, 926.7834] | [-0.5474, 0.6654] | `2.57e-10` |
| 3 | 256 | 32,484,662 | `2e63fa64dbda799a...` | `1.78e-09` | 262,144/262,144 | 0/512 | [1.4140, 36.1762] | [-1.0552, 0.6660] | `3.36e-09` |

- Recompiled `archive/solve.cpp` agrees with the original precomputed shards to $\le 1.78 \times 10^{-9}$ relative across all $1{,}048{,}576$ rows (minor floating-point rounding/formatting differences from `setprecision(11)` and math-library implementation; `byte_eq = false`).
- Rare-state spike at $V = 128$: $B_4^{\rm cen}$ reaches $926.7834$ where the minority well weight satisfies $p \approx 10^{-3}$, consistent with Theorem 2's $B_4(p) = [1 - 3p(1-p)]/[p(1-p)] \sim 1/p$.
- Exact archive exclusion boundary: $b_c(0.025) = -0.514834042140 > -0.55$; $h_{\rm CEP}(-0.55) = 0.0294902594$, $h_{\rm CEP}(-0.80) = 0.0752483249$, $h_{\rm CEP}(-1.05) = 0.1485063817$.

### 5.2 Raw-Moment Cancellation Stress Test & Domain Truncation

Evaluated at $(a, b, c, h) = (-0.598828125, -1.04951171875, 0, 0.025)$ against 80-bit `long double` adaptive Gauss-Legendre reference:

| $V$ | $\kappa_4$ (`long double`) | Raw-moment rel err | Centered-moment rel err | Raw $\chi$ rel err | Centered $\chi$ rel err |
|---:|---:|---:|---:|---:|---:|
| 32 | `+1.182210e+00` | `1.03e-14` | `5.45e-15` | `1.89e-15` | `2.75e-15` |
| 64 | `+5.992129e-01` | `1.24e-14` | `2.78e-15` | `2.20e-14` | `3.66e-15` |
| 128 | `+1.506280e-02` | `5.44e-13` | `4.15e-15` | `1.47e-13` | `3.44e-15` |
| 256 | `+6.689140e-06` | `1.03e-09` | `1.98e-14` | `4.93e-13` | `1.53e-16` |
| 512 | `+2.694743e-09` | `2.10e-06` | `8.05e-13` | `2.85e-13` | `1.69e-15` |
| 1024 | `+3.310256e-10` | `3.06e-05` | `3.31e-12` | `5.31e-12` | `1.08e-15` |
| 2048 | `+4.103247e-11` | `8.70e-05` | `3.86e-12` | `9.13e-12` | `1.49e-14` |
| 4096 | `+5.107688e-12` | `1.62e-03` | `2.14e-13` | `1.51e-11` | `1.21e-14` |
| 8192 | `+6.371327e-13` | `3.76e-04` | `1.17e-10` | `1.05e-12` | `3.67e-14` |

Domain-truncation comparison (`[-2.5, 2.5]` vs certified adaptive `[-R, R]` at $V = 32$):

| Test case | Adaptive $R$ | $M$ (clipped) | $M$ (adaptive) | Rel err $M$ | Rel err $\chi$ |
|---|---:|---:|---:|---:|---:|
| `b_neg8_peak_outside_2p5` | 10.29 | 2.498470 | 2.832016 | `1.18e-01` | `9.96e-01` |
| `deep_double_well_b_neg4` | 7.27 | 2.493167 | 2.530290 | `1.47e-02` | `8.67e-01` |
| `anomaly_c4_shifted_peak` | 4.20 | 1.811858 | 1.811858 | `1.47e-15` | `1.27e-12` |

### 5.3 Quadrature Convergence (`bins` Midpoint Rule vs 80-bit Adaptive GL)

| Test point | `bins` | Rel err $M$ | Rel err $\chi$ | Rel err $\kappa_4$ | GL panels (`ld`) |
|---|---:|---:|---:|---:|---:|
| `V256_ridge` | 256 | `1.14e-16` | `2.08e-16` | `2.12e-15` | 304 |
| `V256_ridge` | 2048 | `1.14e-15` | `1.25e-15` | `8.62e-15` | 304 |
| `V256_ridge` | 8192 | `5.70e-16` | `7.71e-15` | `3.44e-14` | 304 |
| `V2048_sharp` | 256 | `1.10e-12` | `8.57e-11` | `1.79e-11` | 80 |
| `V2048_sharp` | 2048 | `2.61e-16` | `1.27e-13` | `5.11e-13` | 80 |
| `V2048_sharp` | 8192 | `1.18e-15` | `1.86e-13` | `6.55e-14` | 80 |
| `V8192_ultrasharp` | 256 | `5.87e-06` | `5.01e-03` | `3.38e-01` | 80 |
| `V8192_ultrasharp` | 2048 | `7.71e-16` | `1.95e-12` | `1.26e-09` | 80 |
| `V8192_ultrasharp` | 8192 | `8.99e-16` | `4.45e-12` | `4.59e-07` | 80 |
| `tricritical_V256` | 256 | `8.44e-16` | `7.06e-15` | `4.62e-15` | 112 |
| `tricritical_V256` | 2048 | `1.13e-15` | `7.06e-15` | `1.01e-13` | 112 |
| `tricritical_V256` | 8192 | `1.69e-15` | `2.20e-15` | `2.27e-13` | 112 |

### 5.4 Finite-Volume Critical Curves & Implicit-Differentiation Curvature

Exact 0D critical kurtosis $B_4^{\rm 0D} = 2.1884396152$; 3D Ising sensitivity control $B_4^{\rm 3D\,Ising} = 1.6044$. For `caseA_c0_B40D` ($b(x) = -0.8 + 0.5x$, $c = 0$), exact Theorem 1 values are $h_{\rm CEP} = 0.07524832$, $c_2 = -1.562500$, $c_4 = +0.732422$. At $V \in \{64, 128, 256\}$, no $B_4 = B_4^{\rm target}$ crossing exists on $B_3 = 0$ at $b = -0.8$.

| Case | $V$ | $h_c(V)$ | $b_{10}$ | $b_{01}$ | $c_2(V)$ | $c_4(V)$ | Exact $(c_2, c_4)$ |
|---|---:|---:|---:|---:|---:|---:|---|
| `caseA_c0_B40D` | 512 | 0.06911920 | 11.259 | 1.363 | -1.75161 | +0.74639 | (-1.5625, +0.7324) |
| `caseA_c0_B40D` | 1024 | 0.07239443 | 15.488 | 1.841 | -1.64207 | +0.74765 | (-1.5625, +0.7324) |
| `caseA_c0_B40D` | 2048 | 0.07387987 | 21.440 | 2.533 | -1.59887 | +0.74120 | (-1.5625, +0.7324) |
| `caseA_c0_B40D` | 4096 | 0.07458200 | 29.860 | 3.518 | -1.57977 | +0.73726 | (-1.5625, +0.7324) |
| `caseA_c0_B4Ising_control` | 512 | 0.02484113 | 13.108 | 1.204 | -3.69865 | +1.08324 | (-1.5625, +0.7324) |
| `caseA_c0_B4Ising_control` | 1024 | 0.04001195 | 18.265 | 1.744 | -2.38636 | +1.34795 | (-1.5625, +0.7324) |
| `caseA_c0_B4Ising_control` | 2048 | 0.05025393 | 24.780 | 2.519 | -2.02306 | +1.09392 | (-1.5625, +0.7324) |
| `caseA_c0_B4Ising_control` | 4096 | 0.05749982 | 34.010 | 3.615 | -1.84855 | +0.95810 | (-1.5625, +0.7324) |
| `caseA_neg_c4_c0` | 512 | 0.06911920 | 11.259 | 1.363 | -1.75161 | -4.50841 | (-1.5625, -3.9551) |
| `caseA_neg_c4_c0` | 1024 | 0.07239443 | 15.488 | 1.841 | -1.64207 | -4.17859 | (-1.5625, -3.9551) |
| `caseA_neg_c4_c0` | 2048 | 0.07387987 | 21.440 | 2.533 | -1.59887 | -4.05544 | (-1.5625, -3.9551) |
| `caseA_neg_c4_c0` | 4096 | 0.07458200 | 29.860 | 3.518 | -1.57977 | -4.00210 | (-1.5625, -3.9551) |
| `case_U1A_c065_b05` | 64 | 0.01538028 | 8.891 | 0.606 | -4.42887 | +8.70185 | (-3.6144, +6.0659) |
| `case_U1A_c065_b05` | 512 | 0.02082037 | 21.387 | 1.685 | -3.78507 | +6.50544 | (-3.6144, +6.0659) |
| `case_U1A_c065_b05` | 1024 | 0.02143326 | 29.457 | 2.341 | -3.70783 | +6.29315 | (-3.6144, +6.0659) |
| `case_U1A_c065_b05` | 2048 | 0.02176742 | 40.897 | 3.262 | -3.66421 | +6.18213 | (-3.6144, +6.0659) |
| `case_U1A_c065_b05` | 4096 | 0.02194433 | 57.094 | 4.561 | -3.64046 | +6.12499 | (-3.6144, +6.0659) |
| `case_U1A_c065_b10` | 64 | 0.00661050 | 11.509 | 0.364 | -4.79057 | +10.52346 | (-4.2451, +8.6244) |
| `case_U1A_c065_b10` | 512 | 0.00835093 | 29.627 | 1.075 | -4.34332 | +8.97217 | (-4.2451, +8.6244) |
| `case_U1A_c065_b10` | 1024 | 0.00854071 | 41.201 | 1.513 | -4.29902 | +8.81423 | (-4.2451, +8.6244) |
| `case_U1A_c065_b10` | 2048 | 0.00864550 | 57.566 | 2.127 | -4.27412 | +8.72577 | (-4.2451, +8.6244) |
| `case_U1A_c065_b10` | 4096 | 0.00870176 | 80.709 | 2.992 | -4.26045 | +8.67769 | (-4.2451, +8.6244) |

### 5.5 Imaginary-$\mu$ Truncated Polynomial Fit Bias (`caseA_neg_c4_c0`)

True values: $c_2 = -1.562500$, $c_4 = -3.955078$.

| Fit window $|x_{\min}|$ | Linear fit $c_2$ | Quadratic fit $c_2$ | Quadratic fit $c_4$ |
|---:|---:|---:|---:|
| 0.05 | -1.3554 | -1.5680 | -4.2527 |
| 0.15 | -0.8971 | -1.5997 | -4.6839 |
| 0.30 | -0.1615 | -1.6313 | -4.8992 |
| 0.50 | +0.7330 | -1.4593 | -4.3846 |

Finite-volume $V = 512$ quadratic fit ($|x_{\min}| = 0.25$): $c_2 = -1.8189$, $c_4 = -5.4562$. Note the sign flip of the linear fit $c_2$ at $|x_{\min}| = 0.50$.

### 5.6 Scaling Controls & Exact Asymptotics

- **Tricritical kurtosis** ($a=b=c=h=0$): $B_4(V) = 2$ across all $V \in [32, 4096]$ (max $|B_4 - 2| = 2.04e-14$).
- **Cusp convergence** ($b=-0.8, c=0$): at $V = 16{,}384$, $B_4 = 2.195422$ (exact $2.188440$), $\chi/\sqrt{V} = 0.538878$ (exact $0.534408$).
- **Case B+ opening** ($b_0=0, b_2=0.5$): $h_c(\xi) \propto |\xi|^5$ matches exact cusp to $\le 2.28e-16$ relative.
- **$U(1)_A$ restoration** ($b=1, c \to 0^+$): $h_{\rm CEP} / [c^3/(27 b^2)] = 0.999956$ at $c = 0.01$.

### 5.7 Opened Primary-Source Lattice Comparison

| Quantity / Source | Discretization & Parameters | Value in PC-2009 convention $[\mu_q/(\pi T_c)]^{2k}$ | Notes |
|---|---|---|---|
| `arXiv:0808.1096` (Sec. 5); `arXiv:1005.4814` (`eq:c24`) | $N_f=3$ unimproved staggered, $N_t=4$ ($a \sim 0.3$ fm) | $c_2 = -3.3(3)$, $c_4 = -47(20)$ | Published coarse benchmark |
| Theorem 3 re-evaluation (`B4table` r5 + `B4table2` r2, 2-loop $\beta$) | Same inputs, $x$-variable minus cross term | $c_2 = -3.367$, $c_4 = -48.46$ | Reproduces published range |
| Theorem 3 exact $x$-variable (`+f_1 t_1`, 2-loop $\beta$) | Same inputs, exact product rule in $x$ | $c_2 = -3.367$, $c_4 = -44.32$ | Shift $+2 f_1 t_1 = +4.14$ ($0.21\sigma$) |
| Theorem 3 exact $y$-variable (`-f_1 t_1 + t_2^{(y)}`, 2-loop $\beta$) | Same inputs, fixed $T_c(0)$ ($t_2^{(y)} = t_2^{(x)} - 2t_1^2$) | $\tilde c_2 = -3.367$, $\tilde c_4 = -49.77$ | Matches printed `conv2` formula |
| `arXiv:2107.12739` (`tab:mfit`) vs `arXiv:2512.15418` (`am-nf-fit-coeffs-table`) | Unimproved staggered, $N_\tau = 4 \to 6 \to 8$ | $N_f^{\rm tric}(\mu=0)=1.719(24), 2.23(8), \text{--}$; at $\mu_i=0.27\pi T$: $1.54(15), 2.61(17), 3.2(5)$ | Sign reversal from $N_\tau=4$ to $N_\tau=6,8$; first-order region vanishes toward continuum |
| `arXiv:2111.03590` Sec. 4.2 | Convention note | $(\mu_q/T_c)^2$: divide $c_2$ by $\pi^2$, $c_4$ by $\pi^4$ | Prose typo `$c_1 < 1$` means `$c_1 < 0$` |

---

## 6. Explicit Limitations and Open Status of `PC-002009`

1. **No continuum QCD determination:** Zero gauge ensembles, zero fermion determinants, no $U(3)_L \times U(3)_R$ matrix order parameter $\Phi$, no spatial fluctuations ($d=0$ instead of $d=3$ finite-$T$ EFT), no quark-mass matching, no Roberge-Weiss center transition, and no continuum or chiral extrapolation enter either `archive/solve.cpp` or `solve_fixed.cpp`.
2. **Open status unchanged:** Whether continuum $N_f = 3$ QCD has $m_c(0) > 0$, the continuum values of $(c_2, c_4)$, and whether a first-order region opens at small real $\mu_q$ if $m_c(0) = 0$ remain **open** (`arXiv:2111.03590` Sec. 4.2; `arXiv:2107.12739`; `arXiv:2512.15418`).
3. **Literature metadata accuracy:** `arXiv:2401.06130` (Pisarski & Rennecke 2024, *"The chiral phase transition and the axial anomaly"*) is an effective-Lagrangian/axial-anomaly study citing FRG (`Fejos:2022mso`) and conformal bootstrap (`Kousvos:2022ewl`), not itself an FRG computation. `arXiv:2111.03590` Sec. 4.2 contains a prose typo `$c_1 < 1$` meaning `$c_1 < 0$` and expands in $(\mu/T)^2$ rather than $[\mu/(\pi T)]^2$.
4. **Scope of the `arXiv:0808.1096` cross-term audit:** Our re-evaluation uses the central values of the published tables and the two-loop beta function solely to quantify the algebraic difference between the $x$-variable ($c_4^{(x)} = f_2 + f_1 t_1 + t_2^{(x)} = -44.32$ vs. $-48.46$, $\Delta = +2 f_1 t_1 = +4.14$) and fixed-$T_c(0)$ $y$-variable ($\tilde c_4 = f_2 - f_1 t_1 + t_2^{(y)} = -49.77$, where the printed `conv2` formula is exact); it does not re-analyze raw lattice configurations or propagate the unquoted covariance matrix.
5. **Novelty boundary relative to `arXiv:hep-ph/0210284`:** The $c = 0$ critical endpoint (Theorem 1(2)) is a known result of Hatta & Ikeda (*Phys. Rev. D* **67**, 014028 (2003), `arXiv:hep-ph/0210284`, Eqs. (13)–(15), label `sol`), and Theorem 1(3)–(4) follow from it by direct substitution. New analytical content in Theorem 1–2 consists of the $c > 0$ cubic parametric cusp surface and uniqueness proof, global strict convexity $U''(z) \ge 0$ for all $c \ge 0$, small-$c$ anomaly restoration asymptotics at $b > 0$, 0D kurtosis/tail bounds, and the 4-shard archive audit.
