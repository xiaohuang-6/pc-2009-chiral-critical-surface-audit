# PC-2009 (Partial Result): Rigorous Audit, Exact Sextic/Cubic $N_f = 3$ Landau Theorems, Repaired Solver, and Lattice Curvature Sign-Audit

> **Claim: `partial result`.** This repository does **not** solve the open continuum QCD problem [PC-002009](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2009) (*Curvature of the three-flavour chiral critical surface in the finite-density Columbia plot*). Neither the archived reference code nor the repaired solver contains QCD gauge ensembles, fermion determinants, $U(3)_L \times U(3)_R$ matrix fields, spatial fluctuations, quark-mass matching, or a continuum extrapolation. Whether continuum $N_f = 3$ QCD retains $m_c(0) > 0$, the continuum coefficients $(c_2, c_4)$, and any small-real-$\mu_q$ opening behavior remain **open**.

## What This Work Establishes

1. **Forensic audit of the 4-shard PC-2009 archive (`archive/solve.cpp` + `results_0..3.json`, $1{,}048{,}576$ rows total):**
   - Full SHA-256 verification and recompiled reproduction check across all four shards ($V \in \{32, 64, 128, 256\}$, $512 \times 512$ grid each).
   - **Proved parameter-regime defect:** The archive fixes $c = 0, h = 0.025$ and scans $b \in (-1.05, -0.55)$ — never crossing $b = 0$ (contrary to the archive README's phrasing *"across zero"*) and staying **strictly below** the exact critical-endpoint field $h_{\rm CEP}(b) = \frac{6}{25}\sqrt{\frac{3}{10}}|b|^{5/2} \ge 0.02949\ldots > 0.025$ on **100%** of rows ($b_c(0.025) = -0.51483404\ldots$).
   - **Boundary-pinned susceptibility ridge at $V = 32$:** On **512/512** $b$-slices at $V = 32$, $\arg\max_a \chi$ hits the left grid edge $a = -0.598828125$ because $V h z_+ \sim O(1)$ keeps the $z_- \leftrightarrow z_+$ crossover (jump $\approx 2 z_+$) stronger than the $z_0 \leftrightarrow z_+$ coexistence ridge (jump $\approx z_+$).
   - **Observable defect:** The archive reports the raw ratio $U_4^{\rm raw} = 1 - M_4/(3 M_2^2)$ (which drops negative down to $-1.055$ at $h \neq 0$) instead of the centered kurtosis $B_4 = \mu_4/\mu_2^2$ and centered skewness $B_3 = \mu_3/\mu_2^{3/2}$ used in lattice QCD (`arXiv:0808.1096`, `arXiv:2512.15418`).
   - **Numerical defects repaired in `solve_fixed.cpp.gz`:** Fixed $[-2.5, 2.5]$ truncation replaced with certified coercive domain $[-R, R]$ ($\text{tail} < 4 e^{-120}/(V R^5)$); fixed 2048-bin midpoint rule replaced with peak-aware adaptive 16-point Gauss-Legendre quadrature (relative tolerance $10^{-13}$); raw-moment `var`/`k4` replaced with two-pass centered moments eliminating catastrophic cancellation at large $V$; hidden `argc > 4` silent downshift removed; output upgraded from `setprecision(11)` to `setprecision(17)`; cubic $U(1)_A$ anomaly coupling $c \ge 0$ restored.

2. **Closed-form results for the 0D sextic/cubic Landau reference model (`proof.md`, Theorems 1–2):**
   - **Theorem 1:** Recalls the known $c = 0$ critical endpoint of Hatta & Ikeda (*Phys. Rev. D* **67**, 014028 (2003), `arXiv:hep-ph/0210284`, Eqs. (13)–(15), label `sol`), from which archive exclusion (Part 3) and the $c = 0$ curvature/opening laws ($c_2 = \frac{5}{2} b_2/|b_0|$, $c_4 = \frac{5}{2} b_4/|b_0| + \frac{15}{8}(b_2/|b_0|)^2$, $h_c \propto |\xi|^5$ at $b_0 = 0, b_2 > 0$, and $(\xi^2 - \xi_{\rm tric}^2)^{5/2}$ at $b_0 > 0, b_2 > 0$) follow by direct substitution. **New beyond `hep-ph/0210284`:** exact parametric cusp surface and uniqueness proof for $c > 0$, global strict convexity $U''(z) = (z - z_0)^2[5(z + z_0)^2 + c/z_0] \ge 0$ for all $c \ge 0$, and exact $U(1)_A$-restoration asymptotics $h_{\rm CEP}(b, c) = \frac{c^3}{27 b^2} - \frac{4 c^5}{243 b^5} + O(c^7/b^8)$ for $b > 0, c \to 0^+$.
   - **Theorem 2:** Exact 0D critical endpoint kurtosis $B_4^{\rm 0D} = \Gamma(5/4)\Gamma(1/4)/\Gamma(3/4)^2 = 2.1884396152\ldots \neq B_4^{\rm 3D\,Ising} = 1.6044(10)$, exact tricritical kurtosis $B_4^{\rm tric}(V) = 2$ for all $V > 0$, exact raw-Binder divergence $1 - 1/(3p)$, and certified coercive tail bound.

3. **Exact continuum-conversion identity and conditional published-literature sign audit (`proof.md`, Theorem 3; `data/literature_audit.json`):**
   - In the PC-2009 / `arXiv:1005.4814` variable $x = [\mu_q/(\pi T_c(\mu_q))]^2$, the exact bare-mass conversion from fixed-$N_t$ lattice coefficients $(f_1, f_2, t_1, t_2^{(x)})$ is $c_2 = f_1 + t_1$ and $c_4 = f_2 \mathbf{+} f_1 t_1 + t_2^{(x)}$. **Conditionally** on $t_1, t_2$ in `arXiv:0808.1096` and `arXiv:0811.3858` (Sec. 2, label `conv2`) being $x$-derivatives — as indicated by `arXiv:0808.1096` Sec. 5's prescription of fitting $\beta_c$ in $(a\mu)^2 = (\pi^2/N_t^2) x$ and converting via the two-loop beta function, and by the notation `d/d(\mu/\pi T)^2` vs. `T_c(m_0^c, 0)` — the printed minus sign $f_2 - f_1 t_1 + t_2^{(x)}$ and the Sec. 5 remark that the cross term is "guaranteed to be negative too" have the wrong sign. **Conversely**, if the expansion variable is fixed-$T_c(0)$ $y = [\mu_q/(\pi T_c(0))]^2$ and $t_1, t_2$ are $y$-derivatives ($t_2^{(y)} = t_2^{(x)} - 2 t_1^2$), the printed $f_2 - f_1 t_1 + t_2^{(y)}$ **is exact** and its cross term is negative for $f_1 < 0, t_1 < 0$.
   - Re-evaluating the published $N_t = 4$ unimproved staggered inputs (`arXiv:0808.1096`, Table `B4table` row 5 + Table `B4table2` row 2) with the two-loop $SU(3), N_f = 3$ beta function gives $c_2 = -3.367$ (published: $-3.3(3)$), $c_4^{(x)} = -44.32$ (vs. $-48.46$ with minus cross term, shift $+2 f_1 t_1 = +4.14 \approx 0.21\sigma$), and $\tilde c_4^{(y)} = -49.77$ — all well within published $-47(20)$, so the qualitative coarse-$N_t = 4$ sign $c_4 < 0$ is unchanged.
   - Notes additional convention discrepancies verified directly in the opened arXiv sources (`arXiv:hep-lat/0607017` `der2`, `arXiv:2111.03590` Sec. 4.2, `arXiv:2401.06130` founding summary vs paper text, and `arXiv:2512.15418` vs `arXiv:2107.12739` $N_f^{\rm tric}$ comparison showing the $N_\tau = 4 \to 6, 8$ cutoff-dependent sign reversal at $\mu_i = 0.27\pi T$).

## Key Numbers (Verified from Slurm & `verify.py`)

| Metric | Verified Value |
|---|---|
| Original archive rows audited | 1,048,576 (4 shards, $V \in \{32,64,128,256\}$) |
| Rows strictly below exact $h_{\rm CEP}(b)$ | 1,048,576 / 1,048,576 (100%) |
| Exact archive boundary $b_c(0.025)$ | `-0.514834042140` (outside $(-1.05, -0.55)$) |
| $V = 32$ susceptibility ridge pinned to left edge | 512 / 512 slices (`a = -0.598828125`) |
| Exact 0D critical kurtosis $B_4^{\rm 0D}$ | `2.188439615226` (vs 3D Ising `1.6044`) |
| Exact 0D tricritical kurtosis $B_4^{\rm tric}(V)$ | `2.000000000000` (all $V > 0$) |
| Raw-moment $\kappa_4$ rel error at $V = 4096$ | `1.62e-03` vs centered `2.14e-13` |
| `caseA_c0_B40D` exact vs $V=4096$ implicit $(c_2, c_4)$ | `(-1.5625, +0.7324)` vs `(-1.5798, +0.7373)` |
| `arXiv:0808.1096` published $N_t=4$ staggered $(c_2, c_4)$ | `(-3.3(3), -47(20))` |
| Theorem 3 two-loop check ($x$: `+f_1 t_1` vs `-f_1 t_1`; $y$: exact) | `c_2 = -3.367`, `c_4^(x) = -44.32` vs `-48.46` (`delta = +4.14`), `c_4^(y) = -49.77` |

## Repository Layout

- `archive/solve.cpp`, `archive/README.md` — verbatim copies of the original PC-2009 archive code and documentation (batch script omitted to exclude account/path metadata; redacted parameters recorded in `archive/archive_manifest.json`).
- `archive/results_0..3.json.gz` — exact unmodified rows on a uniform stride-4 subgrid ($128 \times 128 = 16{,}384$ rows/shard, $65{,}536$ total) keeping repository size light (`< 5 MB`); original full-shard SHA-256 digests and reproduction commands are recorded in `archive/archive_manifest.json`.
- `archive/full_grid_ridge_summary.json.gz` — full-resolution ($512 \times 4 = 2{,}048$ $b$-slices) ridge, pinning, and error diagnostics.
- `solve_fixed.cpp.gz` — repaired C++17 solver and critical-surface analyzer.
- `data/slurm_audit_summary.json`, `data/slurm_cancellation_and_quad.json`, `data/slurm_critical_curves.json`, `data/slurm_scaling_controls.json` — converged Slurm CPU run outputs.
- `data/literature_audit.json` — exact opened primary-source numbers and convention checks.
- `proof.md` — complete proofs of Theorems 1–3, explicit assumptions, and open-status disclosure.
- `log.md` — chronological work log.
- `summary.json`, `repo_manifest.json` — machine-readable summary and SHA-256 manifest.
- `verify.py`, `verify.sh`, `check_output.txt` — deterministic standalone verifier (pure Python stdlib + `g++`) with **15 tamper tests**.

## Reproducing the Verification

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Requires Python 3.9+ and `g++` (C++17). Produces deterministic output matching `check_output.txt` byte-for-byte with `PYC_COUNT=0`.

## Disclosures & Open Status

- **Model reduction:** 0D single-mode Landau potential with prescribed parameters; cannot determine physical QCD transition order, critical exponents, or continuum $c_2, c_4$.
- **Approximations:** Two-loop perturbative beta function used solely to audit the `arXiv:0808.1096` cross-term sign at $N_t = 4$ ($a \sim 0.3\text{ fm}$), where non-perturbative scale setting and mass renormalization $Z_m(g^2(a(\mu_q)))/Z_m(g^2(a(0)))$ are absent.
- **Finite-volume drift:** In 0D mean field, $B_4(V)$ converges slowly as $O(V^{-1/4})$ at the cusp (due to the quintic term $\lambda_5 (z - z_{\rm CEP})^5$) and $b_{kl}(V) \sim V^{(k+l)/2}$, distinct from 3D Ising scaling $L^{(k+l)/\nu} = V^{(k+l)/(3\nu)}$.
- **Archive subgrid:** Full 512×512 shards total ~128 MB uncompressed (~37 MB gzip); stride-4 subgrids (`results_0..3.json.gz`) keep the repository light while `archive/solve.cpp` deterministically reproduces the full grids.
