# Work Log — PC-2009 (Partial Result)

All actions were conducted honestly with no fabricated citations, measurements, or synthetic traces. Local usernames, scheduler identifiers, account strings, hostnames, and absolute scratch paths are omitted from this public log.

1. **Problem & duplicate check:** Read `PC-002009` (*Curvature of the three-flavour chiral critical surface in the finite-density Columbia plot*) in the Physics Commons founding catalog. Searched `OpenRSI-Foundation/physics-commons` (`--state all`) for `PC-2009`, `PC-002009`, and `three-flavour chiral critical`: zero existing solutions for PC-2009. Read the live `.github/ISSUE_TEMPLATE/submit-solution.yml` schema verbatim.
2. **Primary literature opened directly (arXiv e-print LaTeX sources downloaded and read):**
   - `arXiv:1005.4814` (Fukushima & Hatsuda 2010/2011): verified `eq:c24` convention and instanton-screening discussion (`eq:mc-expand`).
   - `arXiv:2111.03590` (Philipsen 2021, Sec. 4.2): noted $(\mu/T)^2$ convention ($\pi^2, \pi^4$ scaling) and prose typo `$c_1 < 1$` meaning `$c_1 < 0$`.
   - `arXiv:2107.12739` (Cuteri, Philipsen & Sciarra 2021, Table `tab:mfit`): recorded $\mu = 0$ tricritical points $N_f^{\rm tric}(N_\tau=4) = 1.719(24)$ and $N_f^{\rm tric}(N_\tau=6) = 2.23(8)$.
   - `arXiv:2401.06130` (Pisarski & Rennecke 2024): opened LaTeX source; noted it is an effective-Lagrangian/axial-anomaly analysis citing FRG (`Fejos:2022mso`) and conformal bootstrap (`Kousvos:2022ewl`), rather than itself an FRG computation.
   - `arXiv:2512.15418` (D'Ambrosio, Fromm, Kaiser & Philipsen 2025/2026): recorded fixed $\mu_i = 0.27\pi T$ tricritical points $N_f^{\rm tric} = 1.54(15), 2.61(17), 3.2(5)$ at $N_\tau = 4, 6, 8$ and the $N_\tau = 4 \to 6, 8$ sign reversal.
   - `arXiv:0808.1096` (de Forcrand & Philipsen 2008), `arXiv:0811.3858` (de Forcrand & Philipsen 2008), and `arXiv:hep-lat/0607017` (de Forcrand & Philipsen 2006): verified published $N_t = 4$ benchmark $c_2 = -3.3(3), c_4 = -47(20)$; caught the missing $1/2!$ and $b_{20}{c_1'}^2$ terms in `hep-lat/0607017` (`der2`) and the cross-term minus-sign error in `arXiv:0808.1096` (`conv2`) and `arXiv:0811.3858` (`conv2`). Verified algebraically and numerically with the two-loop $SU(3), N_f = 3$ beta function ($\Delta c_4 = +2 f_1 t_1 = +4.14$ on Table `B4table2` row 2).
3. **Line-by-line archive audit (`archive/solve.cpp`, `results_0..3.json`):**
   - Verified SHA-256 checksums, dimensions ($512 \times 512 \times 4 = 1{,}048{,}576$ rows), and zero non-finite entries.
   - Cross-checked spot points against 50-digit `mpmath` adaptive quadrature.
   - Identified: (a) model mismatch (0D sextic integral, `c = 0`, no QCD physics); (b) parameter-regime exclusion ($b \in (-1.05, -0.55) < b_c(0.025) = -0.51483404\ldots$, so 100% of rows lie strictly below $h_{\rm CEP}(b)$); (c) $V = 32$ susceptibility ridge pinned to the left grid edge on 512/512 slices; (d) raw Binder ratio $U_4^{\rm raw} = 1 - M_4/(3 M_2^2)$ dropping to $-1.055$ instead of centered kurtosis $B_4$ and $B_3 = 0$; (e) raw-moment cancellation in `k4` at large $V$, fixed `[-2.5, 2.5]` truncation, `setprecision(11)`, and hidden `argc > 4` silent downshift.
4. **Proofs & repaired solver (`proof.md`, `solve_fixed.cpp.gz`):**
   - Proved Theorems 1–3 with explicit assumptions, including global convexity $U''(z) = (z - z_0)^2[5(z + z_0)^2 + c/z_0] \ge 0$ along the $c \ge 0$ critical surface, exact curvature and non-analytic opening laws, exact 0D critical ($2.1884396152\ldots$, computed dynamically via `tgamma`; note an unused header comment constant in `solve_fixed.cpp.gz` ended in `...6149` and does not enter any computation) and tricritical ($2$) kurtoses, certified tail bound, and continuum-conversion sign identity.
   - Implemented `solve_fixed.cpp` with adaptive coercive domain `[-R, R]`, peak-aware 16-point Gauss-Legendre quadrature, two-pass centered moments, `c >= 0` support, `B3 = 0` / `B4 = B4_crit` solver, implicit-differentiation curvature extraction, and imaginary-$\mu$ polynomial fit comparison.
5. **Compute execution (Slurm CPU shared allocation, exit 0, 30 s walltime):**
   - Recompiled and re-ran `archive/solve.cpp` for all 4 shards (max relative diff $\le 1.78 \times 10^{-9}$; generated exact deterministic stride-4 subgrid `.json.gz` files totaling ~2.3 MB).
   - Ran `audit_archive` (all 1,048,576 rows), `cancel_and_quad`, `critical_curves`, and `scaling_controls`.
   - Replaced non-standard JSON `nan`/`-nan` tokens (arising where no $B_4 = B_4^{\rm target}$ crossing exists at $V \in \{64, 128, 256\}$) with RFC-8259 `null` in `data/slurm_critical_curves.json`.
   - Initial mental-math draft digits for $b_c(0.025)$ and $h_{\rm CEP}(-0.55)$ were corrected to match the verified Slurm/Python outputs (`-0.514834042140` and `0.0294902594`).
6. **Packaging, leak scan, and deterministic verification:**
   - Built `repo_manifest.json`, `verify.py` (pure Python stdlib + `g++`, 14 tamper tests), and `verify.sh`.
   - Verified double `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` byte-identical PASS, `PYC_COUNT=0`, `LEAK_HITS=0` (plaintext and decompressed `.gz`), balanced `$` delimiters in Markdown docs, repo size `< 25 MB`, and noreply git identity.
