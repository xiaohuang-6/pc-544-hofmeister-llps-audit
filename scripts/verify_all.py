#!/usr/bin/env python3
"""Full independent verification and 18-case tamper/regression-guard suite for PC-000544."""
import argparse
import gzip
import hashlib
import json
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile


def chic_exact(c, N):
    x = 1.0 / (1.0 + math.sqrt(N))
    for _ in range(30):
        u = 1.0 + 3.0 * x
        f3 = -1.0 / (N * x * x) + 1.0 / ((1.0 - x) ** 2) - 13.5 * c / (u ** 3)
        f4 = 2.0 / (N * x ** 3) + 2.0 / ((1.0 - x) ** 3) + 121.5 * c / (u ** 4)
        x -= f3 / f4
    u = 1.0 + 3.0 * x
    return 0.5 * (1.0 / (N * x) + 1.0 / (1.0 - x) + 2.25 * c / (u * u))


def eval_common_chi0_pure_grid(chi0, sa, ha, sb, hb, cstar, t1, t2, N, c_grid, d1_grid, d2_grid, cc_grid, cc_lut, lut_n):
    """Evaluate common-chi0 width-reversal indicators strictly on c_grid = 0.02 j (j=1..40).

    A pair counts on the grid ONLY when qualifying grid points exist on BOTH sides
    of c* (c_j < c* and c_j > c*). Separation at c* alone (e.g., when c* <= 0.02, or
    when c* lies in a cell where one side is mixed on the grid) does NOT qualify.

    Returns (at_cstar_grid, grid_both, grid_any), so at_cstar_grid and
    (grid_both and not at_cstar_grid) partition grid_both exactly.
    """
    bl = br = al = ar = False
    for j in range(len(c_grid)):
        d1, d2, cv = d1_grid[j], d2_grid[j], cc_grid[j]
        s1 = (chi0 + sa * d1 + ha * d2) > cv
        s2 = (chi0 + sb * d1 + hb * d2) > cv
        if not (s1 or s2):
            continue
        cj = c_grid[j]
        if cj < cstar:
            al = True
            if s1 and s2:
                bl = True
        elif cj > cstar:
            ar = True
            if s1 and s2:
                br = True
        if bl and br:
            break
    grid_both = bl and br
    grid_any = al and ar
    if not grid_both:
        return False, False, grid_any
    k_lut = min(lut_n - 1, max(0, int(cstar * lut_n / 0.8)))
    ch_st = chi0 + sa * t1 + ha * t2
    if ch_st > cc_lut[k_lut + 1]:
        cs_sep = True
    elif ch_st >= cc_lut[k_lut]:
        cs_sep = ch_st > chic_exact(cstar, N)
    else:
        cs_sep = False
    return cs_sep, True, True


def assert_pure_grid_guard(eval_fn):
    """Guard Theorem 2.2 against counting pairs without qualifying grid points on both sides of c*."""
    c_grid = [0.02 * j for j in range(1, 41)]
    d1_grid = [c / (1.0 + 3.0 * c) for c in c_grid]
    d2_grid = [c * c for c in c_grid]
    lut_n = 2000

    # Case 1: c* = 0.01 < 0.02, separated at c* and on all grid points >= 0.02, no grid point < c*
    N1 = 10
    cc_grid1 = [chic_exact(c, N1) for c in c_grid]
    cc_lut1 = [chic_exact(0.8 * k / lut_n, N1) for k in range(lut_n + 1)]
    cs1 = 0.01
    r1 = eval_fn(1.5, 0.0103, -1.0, 0.0, 0.0, cs1, cs1 / (1.0 + 3.0 * cs1), cs1 * cs1,
                 N1, c_grid, d1_grid, d2_grid, cc_grid1, cc_lut1, lut_n)
    if r1 != (False, False, False):
        raise AssertionError(f"Pure-grid guard failed for c*=0.01 < 0.02: got {r1}")

    # Case 2: c* = 0.79 in (0.78, 0.80), both separated at c* and c=0.78, both mixed at c=0.80
    cs2 = 0.79
    r2 = eval_fn(1.123, 0.26623, -0.1, 0.0, 0.0, cs2, cs2 / (1.0 + 3.0 * cs2), cs2 * cs2,
                 N1, c_grid, d1_grid, d2_grid, cc_grid1, cc_lut1, lut_n)
    if r2 != (False, False, False):
        raise AssertionError(f"Pure-grid guard failed for c*=0.79 (mixed at 0.80): got {r2}")

    # Case 3: Counterexample 2 (N=30, chi0=0.88), mixed at c*~0.388743 yet jointly reversing on grid
    N3 = 30
    cc_grid3 = [chic_exact(c, N3) for c in c_grid]
    cc_lut3 = [chic_exact(0.8 * k / lut_n, N3) for k in range(lut_n + 1)]
    ds3, dh3 = -1.6 - (-0.8), 1.6 - 0.65
    cs3 = (-1.0 + math.sqrt(1.0 - 12.0 * ds3 / dh3)) / 6.0
    r3 = eval_fn(0.88, -1.6, 1.6, -0.8, 0.65, cs3, cs3 / (1.0 + 3.0 * cs3), cs3 * cs3,
                 N3, c_grid, d1_grid, d2_grid, cc_grid3, cc_lut3, lut_n)
    if r3 != (False, True, True):
        raise AssertionError(f"Pure-grid guard failed for Counterexample 2: got {r3}")


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def run_verify(repo_dir, solver_bin, regenerate=False, ref_cache=None):
    # 1. Verify archive_manifest.json SHA-256 integrity
    am_path = os.path.join(repo_dir, "data", "archive_manifest.json")
    with open(am_path) as f:
        am = json.load(f)
    for rel, info in am["files"].items():
        p = os.path.join(repo_dir, rel)
        if not os.path.isfile(p):
            raise AssertionError(f"Missing archived file: {rel}")
        b = open(p, "rb").read()
        if rel.endswith(".gz"):
            if sha256_bytes(b) != info["gz_sha256"] or len(b) != info["gz_bytes"]:
                raise AssertionError(f"GZ SHA/size mismatch for {rel}")
            raw = gzip.decompress(b)
            if sha256_bytes(raw) != info["raw_sha256"] or len(raw) != info["raw_bytes"]:
                raise AssertionError(f"Raw SHA/size mismatch for {rel}")
        else:
            if sha256_bytes(b) != info["sha256"] or len(b) != info["bytes"]:
                raise AssertionError(f"SHA/size mismatch for {rel}")

    # 2. Replay archive/solve.cpp PRNG via repaired ISO C++17 solve_fixed archive 4096
    if ref_cache is not None and "rep_out" in ref_cache:
        rep_out = ref_cache["rep_out"]
    else:
        rep_out = subprocess.check_output([solver_bin, "archive", "4096"], text=True)
    rep_map = {}
    for line in rep_out.splitlines():
        toks = line.split()
        sh, idx, seed = int(toks[0]), int(toks[1]), int(toks[2])
        chi0, sel, hydr = float(toks[3]), float(toks[4]), float(toks[5])
        ab = [(int(toks[6 + 2 * j]), int(toks[7 + 2 * j])) for j in range(41)]
        rep_map[(sh, idx)] = (seed, chi0, sel, hydr, ab)
    assert len(rep_map) == 2048

    # 3. Audit all 4 archived JSON shards (2,048 replicas x 41 c = 83,968 rows)
    total_rows = 0
    exact_match_ab = 0
    unresolved_b1 = 0
    resolved_gt1 = 0
    nonzero_a_b1 = 0
    col4_ne1_b1 = 0
    max_col4_dev_b1 = 0.0
    max_chi0_trunc = 0.0
    max_s_trunc = 0.0
    max_h_trunc = 0.0
    max_col4_trunc = 0.0
    params_by_shard = [[], [], [], []]

    for sh in range(4):
        gz_path = os.path.join(repo_dir, "archive", f"results_{sh}.json.gz")
        data = json.loads(gzip.decompress(open(gz_path, "rb").read()).decode("utf-8"))
        assert data["pc"] == 544 and data["shard"] == sh and data["target"] == 512
        assert len(data["replicas"]) == 512
        for idx, rep in enumerate(data["replicas"]):
            seed, chi0, sel, hydr, ab = rep_map[(sh, idx)]
            if rep["seed"] != seed:
                raise AssertionError(f"Seed mismatch sh={sh} idx={idx}")
            max_chi0_trunc = max(max_chi0_trunc, abs(rep["chi0"] - chi0))
            max_s_trunc = max(max_s_trunc, abs(rep["selectivity"] - sel))
            max_h_trunc = max(max_h_trunc, abs(rep["interaction_shift"] - hydr))
            params_by_shard[sh].append((chi0, sel, hydr))
            if len(rep["coexistence"]) != 41:
                raise AssertionError(f"Bad coexistence length sh={sh} idx={idx}")
            for j, row in enumerate(rep["coexistence"]):
                total_rows += 1
                c_j, lo_j, hi_j, col4_j = row
                a, b = ab[j]
                lo_r, hi_r = a / 4096.0, b / 4096.0
                c_r = 0.02 * j
                if abs(c_j - c_r) > 1e-6:
                    raise AssertionError(f"Bad c grid sh={sh} idx={idx} j={j}")
                if abs(lo_j - lo_r) > 1e-5 or abs(hi_j - hi_r) > 1e-5:
                    raise AssertionError(f"Hull mismatch sh={sh} idx={idx} j={j}")
                exact_match_ab += 1
                col4_r = math.exp(-sel * (hi_r - lo_r) - hydr * (hi_r * (1.0 - hi_r) - lo_r * (1.0 - lo_r)))
                max_col4_trunc = max(max_col4_trunc, abs(col4_j - col4_r))
                if b - a == 1:
                    unresolved_b1 += 1
                    if a != 0:
                        nonzero_a_b1 += 1
                    if abs(col4_j - 1.0) > 0.0:
                        col4_ne1_b1 += 1
                        max_col4_dev_b1 = max(max_col4_dev_b1, abs(col4_j - 1.0))
                else:
                    resolved_gt1 += 1
    assert total_rows == 83968 and exact_match_ab == 83968

    # 4. Run exact binodal solver on all 83,968 rows and count topologies
    if ref_cache is not None and "ex_out" in ref_cache:
        ex_out = ref_cache["ex_out"]
    else:
        ex_out = subprocess.check_output([solver_bin, "archive_exact"], text=True)
    max_exact_res = 0.0
    exact_sep_total = 0
    topo_counts = {}
    for line in ex_out.splitlines():
        toks = line.split()
        # sh i seed chi0 sel hydr (41 * (sep, x1, x2)) n_sep max_res
        seps = [int(toks[6 + 3 * j]) for j in range(41)]
        n_sep = int(toks[6 + 3 * 41])
        mres = float(toks[6 + 3 * 41 + 1])
        if mres > 1e-11:
            raise AssertionError(f"Exact binodal residual too large: {mres}")
        max_exact_res = max(max_exact_res, mres)
        exact_sep_total += n_sep
        rle = []
        for sv in seps:
            if not rle or rle[-1] != sv:
                rle.append(sv)
        key = "".join(str(v) for v in rle)
        topo_counts[key] = topo_counts.get(key, 0) + 1

    # 5. Convergence sweep m in {512, 4096, 16384, 32768}
    if ref_cache is not None and "conv_out" in ref_cache:
        conv_out = ref_cache["conv_out"]
    else:
        conv_out = subprocess.check_output([solver_bin, "converge", "512,4096,16384,32768"], text=True)
    conv_rows = []
    for line in conv_out.splitlines():
        t = line.split()
        conv_rows.append({
            "m": int(t[0]),
            "n_sep_exact": int(t[1]),
            "n_resolved": int(t[2]),
            "missed_true_gaps": int(t[3]),
            "false_positives": int(t[4]),
            "max_missed_w": float(t[5]),
            "max_w_err": float(t[6]),
            "mean_w_err": float(t[7]),
            "max_ep_err": float(t[8]),
        })
    conv_by_m = {r["m"]: r for r in conv_rows}
    assert conv_by_m[4096]["n_resolved"] == resolved_gt1
    assert conv_by_m[4096]["n_sep_exact"] == exact_sep_total
    assert conv_by_m[4096]["false_positives"] == 0
    if not (conv_by_m[32768]["max_w_err"] < conv_by_m[16384]["max_w_err"] < conv_by_m[4096]["max_w_err"] < conv_by_m[512]["max_w_err"]):
        raise AssertionError("Convergence monotonicity failed")

    conv_path = os.path.join(repo_dir, "data", "convergence_summary.json")
    if regenerate:
        with open(conv_path, "w") as f:
            json.dump({"problem": "PC-000544", "rows": conv_rows}, f, indent=2, sort_keys=True)
            f.write("\n")
    else:
        saved_conv = json.load(open(conv_path))
        if saved_conv["rows"] != conv_rows:
            raise AssertionError("convergence_summary.json mismatch vs live recomputation")

    # 6. Pairwise (s, h) chi_eff-crossing AND pure-grid common-chi0 tie-line-width rank-reversal audit
    #    on c_j = 0.02 j (j = 1..40):
    #    - Unordered within-shard pairs: 4 x 130,816 = 523,264
    #    - Ordered common-chi0 evaluations (chi0 = chi0_a and chi0 = chi0_b): 1,046,528
    #    - A pair counts on the grid ONLY when qualifying grid points exist on BOTH sides of c*.
    assert_pure_grid_guard(eval_common_chi0_pure_grid)
    c_grid = [0.02 * j for j in range(1, 41)]
    d1_grid = [c / (1.0 + 3.0 * c) for c in c_grid]
    d2_grid = [c * c for c in c_grid]
    lut_n = 2000

    total_pairs = 0
    chieff_cross_pos = 0
    chieff_cross_08 = 0
    ordered_total = 0
    width_rev_any_08 = 0
    width_rev_both_08 = 0
    width_rev_at_cstar_08 = 0
    mc_total = 0
    mc_chieff_08 = 0
    mc_any_08 = 0
    mc_both_08 = 0
    mc_at_cstar_08 = 0
    rng = random.Random(544)

    for sh in range(4):
        N = 10 + 20 * sh
        cc_grid = [chic_exact(c, N) for c in c_grid]
        cc_lut = [chic_exact(0.8 * k / lut_n, N) for k in range(lut_n + 1)]

        ps = params_by_shard[sh]
        n = len(ps)
        for a in range(n):
            c0a, sa, ha = ps[a]
            for b in range(a + 1, n):
                c0b, sb, hb = ps[b]
                total_pairs += 1
                ordered_total += 2
                ds = sa - sb
                dh = ha - hb
                if ds * dh < 0.0:
                    chieff_cross_pos += 1
                    if 0.0 < -ds / dh < 2.72:
                        chieff_cross_08 += 1
                        cstar = (-1.0 + math.sqrt(1.0 - 12.0 * ds / dh)) / 6.0
                        t1 = cstar / (1.0 + 3.0 * cstar)
                        t2 = cstar * cstar
                        for chi0 in (c0a, c0b):
                            cs_ok, b_ok, a_ok = eval_common_chi0_pure_grid(
                                chi0, sa, ha, sb, hb, cstar, t1, t2, N,
                                c_grid, d1_grid, d2_grid, cc_grid, cc_lut, lut_n,
                            )
                            if cs_ok:
                                width_rev_at_cstar_08 += 1
                            if b_ok:
                                width_rev_both_08 += 1
                            if a_ok:
                                width_rev_any_08 += 1
        # Independent seeded uniform Monte Carlo (10,000 pairs per N = 40,000 total)
        for _ in range(10000):
            mc_total += 1
            chi0 = rng.uniform(0.45, 1.10)
            sa, ha = rng.uniform(-2.0, 2.0), rng.uniform(-2.0, 2.0)
            sb, hb = rng.uniform(-2.0, 2.0), rng.uniform(-2.0, 2.0)
            ds, dh = sa - sb, ha - hb
            if ds * dh < 0.0 and 0.0 < -ds / dh < 2.72:
                mc_chieff_08 += 1
                cstar = (-1.0 + math.sqrt(1.0 - 12.0 * ds / dh)) / 6.0
                t1 = cstar / (1.0 + 3.0 * cstar)
                t2 = cstar * cstar
                cs_ok, b_ok, a_ok = eval_common_chi0_pure_grid(
                    chi0, sa, ha, sb, hb, cstar, t1, t2, N,
                    c_grid, d1_grid, d2_grid, cc_grid, cc_lut, lut_n,
                )
                if cs_ok:
                    mc_at_cstar_08 += 1
                if b_ok:
                    mc_both_08 += 1
                if a_ok:
                    mc_any_08 += 1
    assert total_pairs == 4 * (512 * 511 // 2) and ordered_total == 2 * total_pairs
    assert 0 <= width_rev_at_cstar_08 <= width_rev_both_08 <= width_rev_any_08
    assert 0 <= mc_at_cstar_08 <= mc_both_08 <= mc_any_08

    # 7. Verify 130-dps Arb certifications deterministically
    cert_path = os.path.join(repo_dir, "data", "arb_certs.json")
    cert_script = os.path.join(repo_dir, "scripts", "certify_arb.py")
    if regenerate:
        subprocess.check_call([sys.executable, cert_script, cert_path])
        certs = json.load(open(cert_path))
    else:
        if ref_cache is not None and "live_certs" in ref_cache:
            live_certs = ref_cache["live_certs"]
        else:
            with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as tf:
                tmp_cert = tf.name
            try:
                subprocess.check_call([sys.executable, cert_script, tmp_cert])
                live_certs = json.load(open(tmp_cert))
            finally:
                if os.path.exists(tmp_cert):
                    os.unlink(tmp_cert)
        certs = json.load(open(cert_path))
        if live_certs != certs:
            raise AssertionError("data/arb_certs.json mismatch vs live 130-dps Arb certification")

    # 8. Cross-check C++ exact solver against Arb-certified critical points and binodals
    max_cpp_vs_arb_crit = 0.0
    for row in certs["thm1_critical_points"]:
        out = subprocess.check_output([solver_bin, "point", str(row["N"]), row["c"], "0.0"], text=True).split()
        xc_cpp, cc_cpp = float(out[1]), float(out[2])
        xc_arb, cc_arb = float(row["xc"]), float(row["chic"])
        max_cpp_vs_arb_crit = max(max_cpp_vs_arb_crit, abs(xc_cpp - xc_arb), abs(cc_cpp - cc_arb))
    if max_cpp_vs_arb_crit > 1e-13:
        raise AssertionError(f"C++ vs Arb critical point diff too large: {max_cpp_vs_arb_crit}")

    max_cpp_vs_arb_bin = 0.0
    for row in certs["thm1_binodals"]:
        out = subprocess.check_output([solver_bin, "point", str(row["N"]), row["c"], row["chi_eff"]], text=True).split()
        if int(out[0]) != 1:
            raise AssertionError("C++ failed to detect separated binodal")
        x1_cpp, x2_cpp, s_cpp = float(out[3]), float(out[4]), float(out[5])
        x1_arb, x2_arb, s_arb = float(row["x_lo"]), float(row["x_hi"]), float(row["slope"])
        max_cpp_vs_arb_bin = max(
            max_cpp_vs_arb_bin,
            abs(x1_cpp - x1_arb),
            abs(x2_cpp - x2_arb),
            abs(s_cpp - s_arb),
        )
    if max_cpp_vs_arb_bin > 1e-12:
        raise AssertionError(f"C++ vs Arb binodal diff too large: {max_cpp_vs_arb_bin}")

    # 9. Verify literature_audit.json schema and exact counts
    lit = json.load(open(os.path.join(repo_dir, "data", "literature_audit.json")))
    assert len(lit["sources"]) == 4
    assert len(lit["verbatim_equation_and_prose_typos"]) == 7
    assert len(certs["thm3_duan_wang"]["fig5_24_points"]) == 24
    assert certs["thm2_reversal"]["witness_chi0_in_sampled_range"] is False
    assert certs["thm2_reversal"]["counterexample_1_no_sep"]["neither_ever_separates"] is True
    assert certs["thm2_reversal"]["counterexample_2_mixed_at_c_star"]["mixed_at_c_star"] is True
    assert certs["thm3_duan_wang"]["electroneutrality"] == "donnan_potential_alpha_0"
    assert certs["thm3_sympy_gibbs_duhem"]["donnan_electroneutrality_residual"] == "0"
    assert certs["thm3_sympy_gibbs_duhem"]["fh_fixed_residual"] == "0"
    assert certs["thm3_sympy_gibbs_duhem"]["elec_fixed_residual"] == "0"
    assert certs["thm3_sympy_gibbs_duhem"]["elec_paper_eq9b_nonzero"] is True
    for r in certs["thm3_duan_wang"]["exact_binodal_slope_checks"]:
        assert r["charge_balance_contains_zero"] is True
    lyso_cross = {r["anion"]: r["phiC_star"] for r in certs["thm3_duan_wang"]["fig5_24_points"] if r["protein"] == "lysozyme" and r["phiC_star"] is not None}
    no3_row = next(r for r in certs["thm3_duan_wang"]["exact_binodal_slope_checks"] if r["anion"] == "NO3-")

    # Verify CLI guard on solve_fixed
    bad = subprocess.run([solver_bin, "point", "-5", "0.1", "1.0"], capture_output=True)
    if bad.returncode == 0:
        raise AssertionError("solve_fixed failed to reject negative N")

    # Summary JSON
    c4096 = conv_by_m[4096]
    c512 = conv_by_m[512]
    c32768 = conv_by_m[32768]
    summary = {
        "archived_col4_dev_max_b1": f"{max_col4_dev_b1:.3e}",
        "archived_col4_ne1_b1": col4_ne1_b1,
        "archived_exact_hull_matches": exact_match_ab,
        "archived_false_pos_4096": c4096["false_positives"],
        "archived_max_chi0_trunc": f"{max_chi0_trunc:.3e}",
        "archived_max_missed_w_4096": f"{c4096['max_missed_w']:.3e}",
        "archived_max_w_err_4096": f"{c4096['max_w_err']:.3e}",
        "archived_max_w_err_512": f"{c512['max_w_err']:.3e}",
        "archived_max_w_err_32768": f"{c32768['max_w_err']:.3e}",
        "archived_missed_true_gaps_4096": c4096["missed_true_gaps"],
        "archived_missed_true_gaps_512": c512["missed_true_gaps"],
        "archived_missed_true_gaps_32768": c32768["missed_true_gaps"],
        "archived_nonzero_a_b1": nonzero_a_b1,
        "archived_replicas": 2048,
        "archived_resolved_gt1": resolved_gt1,
        "archived_rows": total_rows,
        "archived_unresolved_b1": unresolved_b1,
        "claim_type": "partial_result",
        "cpp_vs_arb_max_bin_diff": f"{max_cpp_vs_arb_bin:.3e}",
        "cpp_vs_arb_max_crit_diff": f"{max_cpp_vs_arb_crit:.3e}",
        "exact_max_binodal_res": f"{max_exact_res:.3e}",
        "exact_separated_rows": exact_sep_total,
        "exact_topologies": topo_counts,
        "lit_dw_fig5_points": 24,
        "lit_primary_sources": 4,
        "lit_verbatim_typos": 7,
        "problem": "PC-000544",
        "thm1_arb_binodal_checks": len(certs["thm1_binodals"]),
        "thm1_arb_crit_checks": len(certs["thm1_critical_points"]),
        "thm1_max_binodal_res_ub": certs["thm1_max_binodal_res_ub"],
        "thm1_max_crit_rad": certs["thm1_max_crit_rad"],
        "thm2_chieff_cross_prob_exact_rational": certs["thm2_reversal"]["exact_chieff_crossing_prob_at_68_25_rational"],
        "thm2_mc_chieff_cross_08_frac": f"{mc_chieff_08 / mc_total:.5f}",
        "thm2_mc_total": mc_total,
        "thm2_mc_width_rev_any_08_frac": f"{mc_any_08 / mc_total:.5f}",
        "thm2_mc_width_rev_at_cstar_08_frac": f"{mc_at_cstar_08 / mc_total:.5f}",
        "thm2_mc_width_rev_both_08_frac": f"{mc_both_08 / mc_total:.5f}",
        "thm2_pair_chieff_cross_08_count": chieff_cross_08,
        "thm2_pair_chieff_cross_pos_count": chieff_cross_pos,
        "thm2_pair_ordered_total": ordered_total,
        "thm2_pair_total": total_pairs,
        "thm2_width_rev_any_08_count": width_rev_any_08,
        "thm2_width_rev_any_08_frac": f"{width_rev_any_08 / ordered_total:.5f}",
        "thm2_width_rev_at_cstar_08_count": width_rev_at_cstar_08,
        "thm2_width_rev_both_08_count": width_rev_both_08,
        "thm2_width_rev_both_08_frac": f"{width_rev_both_08 / ordered_total:.5f}",
        "thm2_width_rev_mixed_at_cstar_08_count": width_rev_both_08 - width_rev_at_cstar_08,
        "thm2_witness_chi0_in_sampled_range": certs["thm2_reversal"]["witness_chi0_in_sampled_range"],
        "thm3_NO3_neutral_exact_slope": no3_row["exact_slope"][:11],
        "thm3_donnan_electroneutral": True,
        "thm3_gibbs_duhem_verified": True,
        "thm3_homog_fh_sign_differs_from_eq10": sum(1 for r in certs["thm3_duan_wang"]["exact_binodal_slope_checks"] if r["sign_differs_from_eq10"]),
        "thm3_lBS_298K_A": certs["thm3_duan_wang"]["lBS_298K_epsS80_A"][:10],
        "thm3_lysozyme_phiC_star_neutral": {k: v[:8] for k, v in lyso_cross.items()},
    }
    return summary


def run_tamper_suite(repo_dir, solver_bin):
    # Precompute deterministic solver/Arb reference outputs once from live binaries;
    # each tampered repo copy is still freshly parsed and validated end-to-end.
    ref_cache = {
        "rep_out": subprocess.check_output([solver_bin, "archive", "4096"], text=True),
        "ex_out": subprocess.check_output([solver_bin, "archive_exact"], text=True),
        "conv_out": subprocess.check_output([solver_bin, "converge", "512,4096,16384,32768"], text=True),
    }
    with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as tf:
        tmp_cert = tf.name
    try:
        subprocess.check_call([sys.executable, os.path.join(repo_dir, "scripts", "certify_arb.py"), tmp_cert])
        ref_cache["live_certs"] = json.load(open(tmp_cert))
    finally:
        if os.path.exists(tmp_cert):
            os.unlink(tmp_cert)

    def copy_repo(dst):
        shutil.copytree(repo_dir, dst, ignore=shutil.ignore_patterns(".git", "__pycache__"))

    def mutate_json(path, fn):
        d = json.load(open(path))
        fn(d)
        with open(path, "w") as f:
            json.dump(d, f)

    def t_corrupt_archive_gz(d):
        p = os.path.join(d, "archive", "results_0.json.gz")
        b = bytearray(open(p, "rb").read())
        b[len(b) // 2] ^= 0xFF
        open(p, "wb").write(b)

    def t_corrupt_archive_manifest_sha(d):
        mutate_json(os.path.join(d, "data", "archive_manifest.json"),
                    lambda j: j["files"]["archive/solve.cpp"].__setitem__("sha256", "0" * 64))

    def t_missing_archive_file(d):
        os.unlink(os.path.join(d, "archive", "results_3.json.gz"))

    def t_corrupt_archived_json_val(d):
        p = os.path.join(d, "archive", "results_1.json.gz")
        raw = json.loads(gzip.decompress(open(p, "rb").read()).decode("utf-8"))
        raw["replicas"][0]["coexistence"][0][2] += 0.01
        new_raw = json.dumps(raw).encode("utf-8")
        new_gz = gzip.compress(new_raw)
        open(p, "wb").write(new_gz)
        # Update manifest so payload check catches it!
        mutate_json(os.path.join(d, "data", "archive_manifest.json"), lambda j: j["files"]["archive/results_1.json.gz"].update({
            "gz_bytes": len(new_gz), "gz_sha256": sha256_bytes(new_gz),
            "raw_bytes": len(new_raw), "raw_sha256": sha256_bytes(new_raw),
        }))

    def t_corrupt_archived_seed(d):
        p = os.path.join(d, "archive", "results_2.json.gz")
        raw = json.loads(gzip.decompress(open(p, "rb").read()).decode("utf-8"))
        raw["replicas"][5]["seed"] += 1
        new_raw = json.dumps(raw).encode("utf-8")
        new_gz = gzip.compress(new_raw)
        open(p, "wb").write(new_gz)
        mutate_json(os.path.join(d, "data", "archive_manifest.json"), lambda j: j["files"]["archive/results_2.json.gz"].update({
            "gz_bytes": len(new_gz), "gz_sha256": sha256_bytes(new_gz),
            "raw_bytes": len(new_raw), "raw_sha256": sha256_bytes(new_raw),
        }))

    def t_corrupt_convergence_row(d):
        mutate_json(os.path.join(d, "data", "convergence_summary.json"),
                    lambda j: j["rows"][1].__setitem__("missed_true_gaps", 5))

    def t_corrupt_convergence_false_pos(d):
        mutate_json(os.path.join(d, "data", "convergence_summary.json"),
                    lambda j: j["rows"][1].__setitem__("false_positives", 9))

    def t_corrupt_arb_crit(d):
        mutate_json(os.path.join(d, "data", "arb_certs.json"),
                    lambda j: j["thm1_critical_points"][0].__setitem__("xc", "0.5"))

    def t_corrupt_arb_binodal(d):
        mutate_json(os.path.join(d, "data", "arb_certs.json"),
                    lambda j: j["thm1_binodals"][0].__setitem__("width", "0.1"))

    def t_corrupt_thm2_prob(d):
        mutate_json(os.path.join(d, "data", "arb_certs.json"),
                    lambda j: j["thm2_reversal"].__setitem__("exact_chieff_crossing_prob_at_68_25_rational", "1/2"))

    def t_corrupt_thm2_ce2_flag(d):
        mutate_json(os.path.join(d, "data", "arb_certs.json"),
                    lambda j: j["thm2_reversal"]["counterexample_2_mixed_at_c_star"].__setitem__("mixed_at_c_star", False))

    def t_corrupt_thm3_lBS(d):
        mutate_json(os.path.join(d, "data", "arb_certs.json"),
                    lambda j: j["thm3_duan_wang"].__setitem__("lBS_298K_epsS80_A", "7.5"))

    def t_corrupt_thm3_gibbs(d):
        mutate_json(os.path.join(d, "data", "arb_certs.json"),
                    lambda j: j["thm3_sympy_gibbs_duhem"].__setitem__("elec_fixed_residual", "1"))

    def t_corrupt_thm3_donnan(d):
        mutate_json(os.path.join(d, "data", "arb_certs.json"),
                    lambda j: j["thm3_sympy_gibbs_duhem"].__setitem__("donnan_electroneutrality_residual", "1"))

    def t_corrupt_thm3_lyso_cl(d):
        def fn(j):
            for r in j["thm3_duan_wang"]["fig5_24_points"]:
                if r["protein"] == "lysozyme" and r["anion"] == "Cl-":
                    r["phiC_star"] = "0.731245"
        mutate_json(os.path.join(d, "data", "arb_certs.json"), fn)

    def t_corrupt_lit_typo_count(d):
        mutate_json(os.path.join(d, "data", "literature_audit.json"),
                    lambda j: j["verbatim_equation_and_prose_typos"].pop())

    def t_corrupt_solve_fixed_manifest(d):
        mutate_json(os.path.join(d, "data", "archive_manifest.json"),
                    lambda j: j["files"]["solve_fixed.cpp.gz"].__setitem__("raw_sha256", "a" * 64))

    def legacy_short_circuit_eval(chi0, sa, ha, sb, hb, cstar, t1, t2, N, c_grid, d1_grid, d2_grid, cc_grid, cc_lut, lut_n):
        ch_st = chi0 + sa * t1 + ha * t2
        if ch_st > chic_exact(cstar, N):
            return True, True, True
        return eval_common_chi0_pure_grid(chi0, sa, ha, sb, hb, cstar, t1, t2, N,
                                          c_grid, d1_grid, d2_grid, cc_grid, cc_lut, lut_n)

    def t_corrupt_thm2_grid_side_guard(_d):
        assert_pure_grid_guard(legacy_short_circuit_eval)

    tests = [
        ("corrupt_archive_gz", t_corrupt_archive_gz),
        ("corrupt_archive_manifest_sha", t_corrupt_archive_manifest_sha),
        ("missing_archive_file", t_missing_archive_file),
        ("corrupt_archived_json_val_manifest_updated", t_corrupt_archived_json_val),
        ("corrupt_archived_seed_manifest_updated", t_corrupt_archived_seed),
        ("corrupt_convergence_missed_count", t_corrupt_convergence_row),
        ("corrupt_convergence_false_pos", t_corrupt_convergence_false_pos),
        ("corrupt_arb_critical_point", t_corrupt_arb_crit),
        ("corrupt_arb_binodal_width", t_corrupt_arb_binodal),
        ("corrupt_thm2_exact_prob", t_corrupt_thm2_prob),
        ("corrupt_thm2_ce2_mixed_flag", t_corrupt_thm2_ce2_flag),
        ("corrupt_thm3_lBS_constant", t_corrupt_thm3_lBS),
        ("corrupt_thm3_gibbs_duhem_flag", t_corrupt_thm3_gibbs),
        ("corrupt_thm3_donnan_neutrality", t_corrupt_thm3_donnan),
        ("corrupt_thm3_lysozyme_Cl_crossing", t_corrupt_thm3_lyso_cl),
        ("corrupt_lit_typo_count", t_corrupt_lit_typo_count),
        ("corrupt_solve_fixed_manifest_sha", t_corrupt_solve_fixed_manifest),
        ("corrupt_thm2_grid_side_guard", t_corrupt_thm2_grid_side_guard),
    ]
    rejected = 0
    for name, fn in tests:
        if name == "corrupt_thm2_grid_side_guard":
            try:
                fn(None)
                print(f"TAMPER_LEAK: {name}", file=sys.stderr)
            except AssertionError:
                rejected += 1
            continue
        with tempfile.TemporaryDirectory() as td:
            dst = os.path.join(td, "repo")
            copy_repo(dst)
            fn(dst)
            try:
                run_verify(dst, solver_bin, regenerate=False, ref_cache=ref_cache)
                print(f"TAMPER_LEAK: {name}", file=sys.stderr)
            except Exception:
                rejected += 1
    return rejected, len(tests)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True)
    ap.add_argument("--solver", required=True)
    ap.add_argument("--regenerate", action="store_true")
    ap.add_argument("--tamper", action="store_true")
    args = ap.parse_args()

    if args.tamper:
        rej, tot = run_tamper_suite(args.repo, args.solver)
        print(f"TAMPER_TESTS_REJECTED={rej}/{tot}")
        if rej != tot:
            sys.exit(1)
        return

    summary = run_verify(args.repo, args.solver, regenerate=args.regenerate)
    print("PC-000544 VERIFICATION PASSED")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
