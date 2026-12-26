#!/usr/bin/env python3
"""Deterministic standalone verifier & 15-test tamper suite for PC-2009 (partial result)."""
import copy
import fractions
import gzip
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
ROOT = os.path.dirname(os.path.abspath(__file__))
B4_0D_EXACT = math.gamma(1.25) * math.gamma(0.25) / (math.gamma(0.75) ** 2)
B4_3D_ISING = 1.6044
CUSP_COEFF = (6.0 / 25.0) * math.sqrt(3.0 / 10.0)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json(rel):
    with open(os.path.join(ROOT, rel), "r", encoding="utf-8") as f:
        return json.load(f)


def load_json_gz(rel):
    with gzip.open(os.path.join(ROOT, rel), "rb") as f:
        return json.loads(f.read().decode("utf-8"))


def exact_cusp_from_bc(b, c):
    if c == 0.0:
        z = math.sqrt(-0.3 * b)
    else:
        lo, hi = 0.0, max(1.0, (c / 10.0) ** (1.0 / 3.0) + math.sqrt(max(0.0, -b) / 3.0) + 1.0)
        for _ in range(120):
            mid = 0.5 * (lo + hi)
            if 10.0 * mid**3 + 3.0 * b * mid - c > 0.0:
                hi = mid
            else:
                lo = mid
        z = 0.5 * (lo + hi)
    a = c * z + 5.0 * z**4
    h = (c / 3.0) * z**2 + (8.0 / 3.0) * z**5
    lam4 = c / (12.0 * z) + (5.0 / 3.0) * z**2
    return z, a, h, lam4


def verify_manifest(manifest_obj):
    if not manifest_obj.get("files"):
        raise AssertionError("empty repo manifest")
    for rel, expected in sorted(manifest_obj["files"].items()):
        p = os.path.join(ROOT, rel)
        if not os.path.isfile(p):
            raise AssertionError(f"missing file in manifest: {rel}")
        actual = sha256_file(p)
        if actual != expected["sha256"]:
            raise AssertionError(f"sha256 mismatch for {rel}: {actual} != {expected['sha256']}")
        if os.path.getsize(p) != expected["bytes"]:
            raise AssertionError(f"size mismatch for {rel}")


def verify_archive_manifest(am):
    if len(am["shards"]) != 4:
        raise AssertionError("expected 4 archive shards")
    for sh in am["shards"]:
        rel = sh["archived_gz_file"]
        p = os.path.join(ROOT, rel)
        if sha256_file(p) != sh["archived_gz_sha256"]:
            raise AssertionError(f"archive gz sha mismatch: {rel}")
        if os.path.getsize(p) != sh["archived_gz_bytes"]:
            raise AssertionError(f"archive gz size mismatch: {rel}")
        if sh["nonfinite_count"] != 0:
            raise AssertionError(f"unexpected nonfinite in shard {sh['shard']}")


def verify_theorem1(sc, cc):
    # Check c=0, h=0.025 critical b_c boundary lies strictly outside (-1.05, -0.55)
    bc_ref = -((0.025 / CUSP_COEFF) ** 0.4)
    if abs(sc["bc_at_h025"] - bc_ref) > 1e-12:
        raise AssertionError("bc_at_h025 mismatch")
    if not (bc_ref > -0.55):
        raise AssertionError("bc_at_h025 must exceed -0.55 (archive exclusion)")
    if not (sc["h_CEP_at_b_m055"] > 0.025 and sc["h_CEP_at_b_m105"] > 0.025):
        raise AssertionError("h_CEP must exceed 0.025 across archive")
    # Check exact cubic+sextic parametric relations & global convexity U''(z) >= 0
    for b, c in [(-0.8, 0.0), (-0.55, 0.0), (-1.05, 0.0), (0.5, 0.65), (1.0, 0.65), (1.0, 0.05)]:
        z0, a, h, lam4 = exact_cusp_from_bc(b, c)
        dU = a * z0 - c * z0**2 + b * z0**3 + z0**5 - h
        d2U = a - 2 * c * z0 + 3 * b * z0**2 + 5 * z0**4
        d3U = -2 * c + 6 * b * z0 + 20 * z0**3
        if max(abs(dU), abs(d2U), abs(d3U)) > 1e-12 or lam4 <= 0.0:
            raise AssertionError(f"cusp identity failed at b={b}, c={c}")
        # Verify exact global convexity factorization U''(z) = (z-z0)^2 * (5*(z+z0)^2 + c/z0)
        for zt in [-2.0, -0.5, 0.0, z0, 1.0, 2.5]:
            lhs = a - 2 * c * zt + 3 * b * zt**2 + 5 * zt**4
            rhs = ((zt - z0) ** 2) * (5.0 * (zt + z0) ** 2 + c / z0)
            if abs(lhs - rhs) > 1e-11:
                raise AssertionError("global convexity factorization failed")
    # Case A exact Taylor coefficients (c2 = 5/2 * alpha, c4 = 5/2 * beta + 15/8 * alpha^2)
    alpha = fractions.Fraction(-5, 8)  # b0=-0.8, b2=-0.5 => b(x)=-0.8+0.5x => |b|=0.8(1-5/8 x)
    c2_A = float(fractions.Fraction(5, 2) * alpha)
    c4_A = float(fractions.Fraction(15, 8) * alpha * alpha)
    caseA = [x for x in cc["cases"] if x["name"] == "caseA_c0_B40D"][0]
    if abs(caseA["c2_exact"] - c2_A) > 1e-12 or abs(caseA["c4_exact"] - c4_A) > 1e-12:
        raise AssertionError("Case A exact c2/c4 mismatch")
    # Case B+ |xi|^5 scaling law
    for row in sc["caseB_plus"]:
        expected = CUSP_COEFF * (0.5 ** 2.5) * (row["xi"] ** 5)
        if abs(row["h_asymptotic"] - expected) > 1e-15:
            raise AssertionError("Case B+ exponent/prefactor mismatch")
        if abs(row["h_exact"] - expected) / expected > 1e-12:
            raise AssertionError("Case B+ exact vs asymptotic mismatch")
    # Case C threshold
    for row in sc["caseC"]:
        if row["x"] <= 0.4 + 1e-12:
            if row["h_exact"] != 0.0:
                raise AssertionError("Case C below threshold must vanish")
        else:
            exp_c = CUSP_COEFF * (0.5 * (row["x"] - 0.4)) ** 2.5
            if abs(row["h_exact"] - exp_c) / exp_c > 1e-12:
                raise AssertionError("Case C above threshold mismatch")
    # U(1)_A small-c asymptotics: h_CEP = c^3/(27 b^2) - 4 c^5/(243 b^5) + O(c^7)
    for row in sc["u1a_small_c"]:
        c, b = row["c"], row["b"]
        asym = c**3 / (27.0 * b**2)
        if abs(row["h_asym"] - asym) > 1e-15:
            raise AssertionError("U(1)_A c^3/(27 b^2) mismatch")
        if c <= 0.05:
            asym2 = asym - 4.0 * c**5 / (243.0 * b**5)
            if abs(row["h_exact"] - asym2) / asym2 > 1e-4:
                raise AssertionError("U(1)_A NLO O(c^5) mismatch")


def verify_theorem2(sc, audit, cq):
    # Exact 0D critical kurtosis Gamma(5/4)*Gamma(1/4)/Gamma(3/4)^2
    if abs(sc["cusp_B4_V"][0]["B4"] - B4_0D_EXACT) > 0.7:
        raise AssertionError("unexpected cusp B4")
    if abs(B4_0D_EXACT - B4_3D_ISING) < 0.5:
        raise AssertionError("0D kurtosis must differ from 3D Ising")
    # Check V=16384 converges within 0.01 of B4_0D_EXACT (subleading O(V^{-1/4}))
    last_b08 = [r for r in sc["cusp_B4_V"] if r["b"] == -0.8 and r["V"] == 16384.0][0]
    if abs(last_b08["B4"] - B4_0D_EXACT) > 0.01:
        raise AssertionError(f"0D cusp B4(16384) did not approach exact limit: {last_b08['B4']}")
    # Exact tricritical kurtosis == 2 for ALL V (Euler reflection formula)
    gamma_tric = math.gamma(5.0 / 6.0) * math.gamma(1.0 / 6.0) / (math.gamma(0.5) ** 2)
    if abs(gamma_tric - 2.0) > 1e-14:
        raise AssertionError("Euler reflection formula failed")
    for row in sc["tricritical_V"]:
        if abs(row["B4"] - 2.0) > 1e-11:
            raise AssertionError(f"tricritical B4 != 2 at V={row['V']}: {row['B4']}")
    # Raw-Binder two-state formula check: 1 - 1/(3p) goes negative for p < 1/3
    for p in [0.1, 0.2, 0.5, 1.0]:
        eps = 1e-7
        m2 = (1 - p) * eps**2 + p
        m4 = (1 - p) * eps**4 + p
        if abs((1.0 - m4 / (3.0 * m2 * m2)) - (1.0 - 1.0 / (3.0 * p))) > 1e-11:
            raise AssertionError("raw Binder two-state identity failed")
    # Archive audit invariants: 100% below h_CEP, V=32 pinned 512/512
    sh0 = [s for s in audit["shards"] if s["V"] == 32][0]
    if sh0["below_hCEP_rows"] != 262144:
        raise AssertionError("all V=32 rows must be below h_CEP")
    if sh0["ridge_pinned_left"] != 512:
        raise AssertionError(f"expected V=32 ridge pinned left 512/512, got {sh0['ridge_pinned_left']}")
    for sh in audit["shards"]:
        if sh["below_hCEP_rows"] != 262144:
            raise AssertionError(f"all V={sh['V']} rows must be below h_CEP")
        if sh["min_B_raw"] >= 0.0:
            raise AssertionError(f"expected negative raw Binder in shard V={sh['V']}")
        if sh["min_B4_cen"] <= 0.9 or sh["max_B4_cen"] < 3.0:
            raise AssertionError(f"centered kurtosis out of expected range in shard V={sh['V']}")
    # Cancellation stress check: raw-moment k4 degrades severely at V=8192 while centered stays accurate
    cs_hi = [r for r in cq["cancellation_stress"] if r["V"] == 8192.0 and r["a"] < 0][0]
    if not (cs_hi["rel_cen_k4"] < 1e-9 and cs_hi["rel_raw_k4"] > cs_hi["rel_cen_k4"] * 1000):
        raise AssertionError("cancellation stress test assertion failed")
    # Domain truncation check: b=-8 peak outside [-2.5, 2.5]
    dt = [r for r in cq["domain_truncation"] if "neg8" in r["tag"]][0]
    if dt["rel_M"] < 0.05:
        raise AssertionError("expected large clipping error for b=-8 at L=2.5")


def verify_theorem3_and_lit(lit):
    # Pure exact polynomial algebra check via Fraction for (1 + f1*x + f2*x^2)*(1 + t1*x + t2*x^2)
    f1, f2, t1, t2 = (fractions.Fraction(p, q) for p, q in [(-5, 2), (-44, 1), (-4, 5), (-12, 5)])
    c2_exact = f1 + t1
    c4_exact = f2 + f1 * t1 + t2
    c4_minus = f2 - f1 * t1 + t2
    if c4_exact - c4_minus != 2 * f1 * t1:
        raise AssertionError("cross-term difference identity failed")
    # Also check fixed-Tc(0) variable y via exact truncated multiplication:
    # x = y*(1 + t1*y + t2*y^2)^(-2) = y*(1 - 2*t1*y + O(y^2))
    c4_y = f2 + f1 * t1 + t2 - 2 * t1 * (f1 + t1)
    if c4_y != f2 - f1 * t1 - 2 * t1 * t1 + t2:
        raise AssertionError("fixed-Tc(0) y-variable identity failed")
    # Check literature_audit.json values against recomputed formula
    re_list = lit["continuum_conversion_sign_audit"]["re_evaluations"]
    row0 = re_list[0]
    Nt = row0["inputs"]["Nt"]
    am0 = row0["inputs"]["am0_c"]
    b10 = row0["inputs"]["b10"]
    b20 = row0["inputs"]["b20"]
    b01 = row0["inputs"]["b01"]
    b02 = row0["inputs"]["b02"]
    c1p = -b01 / b10
    c2p = -(b02 + b20 * c1p * c1p) / b10
    ff1 = (math.pi**2 / Nt**2) * c1p / am0
    ff2 = (math.pi**4 / Nt**4) * c2p / am0
    if abs(row0["f1"] - ff1) > 1e-12 or abs(row0["f2"] - ff2) > 1e-12:
        raise AssertionError("literature f1/f2 mismatch")
    tt1, tt2 = row0["t1"], row0["t2"]
    if abs(row0["c4_x_exact"] - (ff2 + ff1 * tt1 + tt2)) > 1e-12:
        raise AssertionError("c4_x_exact cross-term sign mismatch")
    if abs(row0["c4_x_paper_minus_sign"] - (ff2 - ff1 * tt1 + tt2)) > 1e-12:
        raise AssertionError("c4_x_paper_minus_sign mismatch")
    if abs(row0["c4_cross_term_correction_plus_2f1t1"] - 2.0 * ff1 * tt1) > 1e-12:
        raise AssertionError("2*f1*t1 mismatch")
    # Verify fixed-Tc(0) y-variable equivalence: t2_y = t2_x - 2*t1^2 => f2 - f1*t1 + t2_y == c4_y_fixed_Tc0
    tt2_y = tt2 - 2.0 * tt1 * tt1
    if abs(row0["c4_y_fixed_Tc0"] - (ff2 - ff1 * tt1 + tt2_y)) > 1e-12:
        raise AssertionError("c4_y_fixed_Tc0 t2_y equivalence mismatch")
    # Check convention factor pi^2, pi^4
    if abs(row0["c2_mu_over_T"] - row0["c2_x"] / (math.pi**2)) > 1e-12:
        raise AssertionError("mu/T c2 convention factor mismatch")
    if abs(row0["c4_mu_over_T"] - row0["c4_x_exact"] / (math.pi**4)) > 1e-12:
        raise AssertionError("mu/T c4 convention factor mismatch")
    # Verify exact 0808.1096 benchmark values
    pub = lit["published_coarse_staggered_Nt4"]
    if pub["c2"] != -3.3 or pub["c4"] != -47.0:
        raise AssertionError("published Nt=4 benchmark values altered")


def verify_summary(summary, audit, lit):
    if summary.get("claim") != "partial result":
        raise AssertionError("summary claim must be 'partial result'")
    if summary.get("solves_full_qcd_problem") is not False:
        raise AssertionError("solves_full_qcd_problem must be False")
    if summary["archive_total_rows"] != 1048576:
        raise AssertionError("total archive rows must be 1048576")
    sh0 = [s for s in audit["shards"] if s["V"] == 32][0]
    if summary["V32_ridge_pinned_left"] != sh0["ridge_pinned_left"]:
        raise AssertionError("summary V32 pinning count mismatch")
    if abs(summary["c4_cross_term_correction_Table2_row2"] -
           lit["continuum_conversion_sign_audit"]["re_evaluations"][0]["c4_cross_term_correction_plus_2f1t1"]) > 1e-12:
        raise AssertionError("summary cross-term correction mismatch")


def verify_live_cpp(arch_shards, cc):
    tmp = tempfile.mkdtemp(prefix="pc2009_vfy_")
    try:
        fixed_cpp = os.path.join(tmp, "solve_fixed.cpp")
        fixed_bin = os.path.join(tmp, "solve_fixed")
        orig_bin = os.path.join(tmp, "solve_orig")
        with gzip.open(os.path.join(ROOT, "solve_fixed.cpp.gz"), "rb") as gz:
            with open(fixed_cpp, "wb") as out:
                out.write(gz.read())
        subprocess.check_call(
            ["g++", "-O2", "-std=c++17", fixed_cpp, "-o", fixed_bin],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
        )
        # Spot-check live solve_fixed eval against archived exact rows (V=32, 256)
        spot_checks = [
            (0, 0),      # shard 0, row 0 (iy=0, ix=0 in stride-4 subgrid)
            (0, 127),    # shard 0, iy=0, ix=508
            (3, 0),      # shard 3, iy=0, ix=0
            (3, 128 * 128 - 1),  # shard 3, iy=508, ix=508
        ]
        for sh_idx, ridx in spot_checks:
            row = arch_shards[sh_idx]["rows"][ridx]
            V = arch_shards[sh_idx]["V"]
            _, _, a, b, c, h, M_a, chi_a, k4_a, Braw_a, _ = row
            out = subprocess.check_output(
                [fixed_bin, "eval", str(V), repr(a), repr(b), repr(c), repr(h)]
            ).decode("utf-8")
            ev = json.loads(out)
            if abs(ev["mean"] - M_a) / max(abs(ev["mean"]), 1e-30) > 1e-9:
                raise AssertionError(f"live C++ mean mismatch shard={sh_idx} row={ridx}")
            if abs(ev["chi"] - chi_a) / max(abs(ev["chi"]), 1e-30) > 1e-9:
                raise AssertionError(f"live C++ chi mismatch shard={sh_idx} row={ridx}")
            if abs(ev["k4"] - k4_a) / max(abs(ev["k4"]), 1e-30) > 1e-8:
                raise AssertionError(f"live C++ k4 mismatch shard={sh_idx} row={ridx}")
            if abs(ev["B_raw"] - Braw_a) > 1e-9:
                raise AssertionError(f"live C++ B_raw mismatch shard={sh_idx} row={ridx}")
            if ev["tail_bound"] > 1e-30:
                raise AssertionError("live C++ tail bound too large")
        # Also verify exact tricritical B4 == 2 live
        out_t = subprocess.check_output([fixed_bin, "eval", "256", "0", "0", "0", "0"]).decode("utf-8")
        evt = json.loads(out_t)
        if abs(evt["B4"] - 2.0) > 1e-12:
            raise AssertionError(f"live C++ tricritical B4 != 2: {evt['B4']}")
        # Verify archive/solve.cpp compiles and reproduces debug-mode spot sanity + single-row formula
        subprocess.check_call(
            ["g++", "-O2", "-std=c++17", os.path.join(ROOT, "archive", "solve.cpp"), "-o", orig_bin],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
        )
        # Note: passing 4th arg enables N=12, bins=256 debug path; verify it runs cleanly & agrees roughly
        dbg_out = os.path.join(tmp, "dbg.json")
        subprocess.check_call([orig_bin, "2009", "0", dbg_out, "1"])
        dbg = json.load(open(dbg_out))
        if dbg["pc"] != 2009 or dbg["V"] != 32 or len(dbg["rows"]) != 144:
            raise AssertionError("archive/solve.cpp debug-mode contract failed")
        r0 = dbg["rows"][0]
        ev0 = json.loads(subprocess.check_output(
            [fixed_bin, "eval", "32", repr(r0[2]), repr(r0[3]), repr(r0[4]), repr(r0[5])]
        ).decode("utf-8"))
        if abs(ev0["mean"] - r0[6]) / abs(ev0["mean"]) > 1e-8:
            raise AssertionError("archive/solve.cpp vs solve_fixed mismatch")
        # Verify critical_curves c2/c4 convergence at V=4096 for caseA_c0_B40D
        caseA = [x for x in cc["cases"] if x["name"] == "caseA_c0_B40D"][0]
        v_last = [v for v in caseA["volumes"] if v["V"] == 4096.0][0]
        if abs(v_last["c2"] - caseA["c2_exact"]) > 0.05 or abs(v_last["c4"] - caseA["c4_exact"]) > 0.2:
            raise AssertionError("caseA V=4096 curvature failed to converge near exact Theorem 1")
        # Verify U(1)_A case also converges near exact
        caseU = [x for x in cc["cases"] if x["name"] == "case_U1A_c065_b05"][0]
        vu_last = [v for v in caseU["volumes"] if v["V"] == 4096.0][0]
        if abs(vu_last["c2"] - caseU["c2_exact"]) > 0.15:
            raise AssertionError("case_U1A V=4096 c2 failed to converge near exact Theorem 1")
        # Verify B4_raw != B4_cen at archive corner(0,0) V=256
        ev_c = json.loads(subprocess.check_output(
            [fixed_bin, "eval", "256", "-0.598828125", "-1.04951171875", "0", "0.025"]
        ).decode("utf-8"))
        if abs(ev_c["B4"] - ev_c["B_raw"]) < 10.0:
            raise AssertionError("expected large gap between B4_cen and B_raw at ordered corner")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def run_tamper_tests(repo_man, arch_man, sc, cc, audit, cq, lit, summary, arch_shards):
    def expect_fail(name, fn):
        try:
            fn()
        except AssertionError:
            return f"PASS {name}"
        raise AssertionError(f"TAMPER TEST FAILED TO REJECT: {name}")

    results = []

    def t1():
        m = copy.deepcopy(arch_man)
        m["shards"][0]["archived_gz_sha256"] = "0" * 64
        verify_archive_manifest(m)
    results.append(expect_fail("T01_archive_results0_sha_tamper", t1))

    def t2():
        m = copy.deepcopy(repo_man)
        m["files"]["solve_fixed.cpp.gz"]["sha256"] = "f" * 64
        verify_manifest(m)
    results.append(expect_fail("T02_solve_fixed_gz_sha_tamper", t2))

    def t3():
        l = copy.deepcopy(lit)
        r0 = l["continuum_conversion_sign_audit"]["re_evaluations"][0]
        r0["c4_x_exact"] = r0["c4_x_paper_minus_sign"]
        verify_theorem3_and_lit(l)
    results.append(expect_fail("T03_thm3_cross_term_minus_sign_tamper", t3))

    def t4():
        s = copy.deepcopy(sc)
        s["bc_at_h025"] = -0.75
        verify_theorem1(s, cc)
    results.append(expect_fail("T04_bc_boundary_inside_archive_tamper", t4))

    def t5():
        s = copy.deepcopy(sc)
        s["cusp_B4_V"][-9]["B4"] = 1.6044  # b=-0.8, V=16384 replaced with 3D Ising value
        verify_theorem2(s, audit, cq)
    results.append(expect_fail("T05_0D_kurtosis_swapped_with_3D_Ising_tamper", t5))

    def t6():
        s = copy.deepcopy(sc)
        s["tricritical_V"][0]["B4"] = 2.18844
        verify_theorem2(s, audit, cq)
    results.append(expect_fail("T06_tricritical_kurtosis_not_two_tamper", t6))

    def t7():
        a = copy.deepcopy(audit)
        a["shards"][0]["ridge_pinned_left"] = 511
        verify_theorem2(sc, a, cq)
    results.append(expect_fail("T07_V32_pinning_count_tamper", t7))

    def t8():
        a = copy.deepcopy(audit)
        a["shards"][0]["min_B_raw"] = 0.2
        verify_theorem2(sc, a, cq)
    results.append(expect_fail("T08_raw_binder_sign_tamper", t8))

    def t9():
        q = copy.deepcopy(cq)
        for r in q["cancellation_stress"]:
            if r["V"] == 8192.0 and r["a"] < 0:
                r["rel_cen_k4"] = 1e-2
        verify_theorem2(sc, audit, q)
    results.append(expect_fail("T09_cancellation_k4_error_tamper", t9))

    def t10():
        s = copy.deepcopy(sc)
        s["caseB_plus"][0]["h_asymptotic"] *= 2.0
        verify_theorem1(s, cc)
    results.append(expect_fail("T10_caseB_opening_prefactor_tamper", t10))

    def t11():
        l = copy.deepcopy(lit)
        l["continuum_conversion_sign_audit"]["re_evaluations"][0]["c2_mu_over_T"] = \
            l["continuum_conversion_sign_audit"]["re_evaluations"][0]["c2_x"]
        verify_theorem3_and_lit(l)
    results.append(expect_fail("T11_mu_over_T_pi2_convention_tamper", t11))

    def t12():
        s = copy.deepcopy(sc)
        s["u1a_small_c"][-1]["h_asym"] *= 3.0
        verify_theorem1(s, cc)
    results.append(expect_fail("T12_u1a_anomaly_asymptotic_tamper", t12))

    def t13():
        s = copy.deepcopy(summary)
        s["claim"] = "full solution"
        verify_summary(s, audit, lit)
    results.append(expect_fail("T13_overclaim_full_solution_tamper", t13))

    def t14():
        s = copy.deepcopy(summary)
        s["solves_full_qcd_problem"] = True
        verify_summary(s, audit, lit)
    results.append(expect_fail("T14_solves_full_qcd_flag_tamper", t14))

    def t15():
        l = copy.deepcopy(lit)
        l["continuum_conversion_sign_audit"]["re_evaluations"][0]["c4_y_fixed_Tc0"] += 2.0
        verify_theorem3_and_lit(l)
    results.append(expect_fail("T15_thm3_y_variable_t2y_tamper", t15))

    return results


def main():
    repo_man = load_json("repo_manifest.json")
    arch_man = load_json("archive/archive_manifest.json")
    sc = load_json("data/slurm_scaling_controls.json")
    cc = load_json("data/slurm_critical_curves.json")
    audit = load_json("data/slurm_audit_summary.json")
    cq = load_json("data/slurm_cancellation_and_quad.json")
    lit = load_json("data/literature_audit.json")
    summary = load_json("summary.json")
    arch_shards = [load_json_gz(f"archive/results_{i}.json.gz") for i in range(4)]

    verify_manifest(repo_man)
    verify_archive_manifest(arch_man)
    verify_theorem1(sc, cc)
    verify_theorem2(sc, audit, cq)
    verify_theorem3_and_lit(lit)
    verify_summary(summary, audit, lit)
    verify_live_cpp(arch_shards, cc)
    tamper = run_tamper_tests(repo_man, arch_man, sc, cc, audit, cq, lit, summary, arch_shards)

    # Canonical deterministic output (no timestamps, hostnames, PIDs, or paths)
    print("PC-2009 VERIFICATION REPORT (partial result)")
    print(f"claim: {summary['claim']}")
    print(f"solves_full_qcd_problem: {summary['solves_full_qcd_problem']}")
    print(f"manifest_files_checked: {len(repo_man['files'])}")
    print(f"archive_shards_checked: {len(arch_man['shards'])}")
    print(f"archive_total_rows_audited: {summary['archive_total_rows']}")
    print(f"bc_at_h0.025: {sc['bc_at_h025']:.12f}")
    print(f"B4_0D_exact: {B4_0D_EXACT:.12f}")
    print(f"B4_3D_Ising_ref: {B4_3D_ISING:.4f}")
    print(f"V32_ridge_pinned_left: {summary['V32_ridge_pinned_left']}/512")
    r0 = lit["continuum_conversion_sign_audit"]["re_evaluations"][0]
    print(f"0808.1096_Table2_row2_c2: {r0['c2_x']:.6f}")
    print(f"0808.1096_Table2_row2_c4_exact: {r0['c4_x_exact']:.6f}")
    print(f"0808.1096_Table2_row2_c4_paper_minus: {r0['c4_x_paper_minus_sign']:.6f}")
    print(f"0808.1096_Table2_row2_c4_y_exact: {r0['c4_y_fixed_Tc0']:.6f}")
    print(f"0808.1096_cross_term_delta_plus_2f1t1: {r0['c4_cross_term_correction_plus_2f1t1']:.6f}")
    caseA = [x for x in cc["cases"] if x["name"] == "caseA_c0_B40D"][0]
    v_last = [v for v in caseA["volumes"] if v["V"] == 4096.0][0]
    print(f"caseA_c2_exact: {caseA['c2_exact']:.6f} V4096_implicit: {v_last['c2']:.6f}")
    print(f"caseA_c4_exact: {caseA['c4_exact']:.6f} V4096_implicit: {v_last['c4']:.6f}")
    for line in tamper:
        print(line)
    print(f"tamper_tests_passed: {len(tamper)}/{len(tamper)}")
    print("VERIFY_STATUS: PASS")


if __name__ == "__main__":
    main()
