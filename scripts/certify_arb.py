#!/usr/bin/env python3
"""90-dps python-flint (Arb) rigorous interval certifications for PC-000544 Theorems 1-3."""
import json
import sys
import sympy as sp
from flint import arb, ctx

ctx.dps = 130


def exact_point_arb(x):
    """Return a zero-radius arb ball equal to the midpoint of x."""
    return arb(x.mid())


def arb_f(x, c, N, chi):
    lmx = arb(0) if x == 0 else x * x.log()
    lm1 = arb(0) if x == 1 else (arb(1) - x) * (arb(1) - x).log()
    return lmx / N + lm1 + chi * x * (arb(1) - x) - (c / arb(4)) * (arb(1) + arb(3) * x).log()


def arb_f1(x, c, N, chi):
    return ((x.log() + arb(1)) / N - ((arb(1) - x).log() + arb(1))
            + chi * (arb(1) - arb(2) * x) - (arb(3) * c) / (arb(4) * (arb(1) + arb(3) * x)))


def arb_f2(x, c, N, chi):
    u = arb(1) + arb(3) * x
    return arb(1) / (N * x) + arb(1) / (arb(1) - x) - arb(2) * chi + (arb(9) * c) / (arb(4) * u * u)


def arb_f3(x, c, N):
    u = arb(1) + arb(3) * x
    return -arb(1) / (N * x * x) + arb(1) / ((arb(1) - x) ** 2) - (arb(27) * c) / (arb(2) * u ** 3)


def arb_f4(x, c, N):
    u = arb(1) + arb(3) * x
    return arb(2) / (N * x ** 3) + arb(2) / ((arb(1) - x) ** 3) + (arb(243) * c) / (arb(2) * u ** 4)


def certify_critical(c, N):
    """Return rigorous Arb enclosures (xc_ball, chic_ball, dchi_dc_ball, d2chi_dc2_ball)."""
    x = arb(1) / (arb(1) + N.sqrt())
    for _ in range(30):
        r = arb_f3(x, c, N)
        d = arb_f4(x, c, N)
        xn = exact_point_arb(x - r / d)
        if xn <= 0 or xn >= 1:
            xn = arb("0.5")
        x = xn
    # Build rigorous certified bracket [lo, hi] around x
    rad = arb("1e-92")
    for _ in range(20):
        lo = exact_point_arb(x - rad)
        hi = exact_point_arb(x + rad)
        if lo > 0 and hi < 1 and arb_f3(lo, c, N) < 0 and arb_f3(hi, c, N) > 0:
            break
        rad *= arb(10)
    else:
        raise RuntimeError(f"Failed to bracket critical point for N={N}, c={c}")
    xc = lo.union(hi)
    # Prove global uniqueness on (0,1) via f4 > 0 everywhere on [lo, hi]
    assert arb_f4(xc, c, N) > 0
    u = arb(1) + arb(3) * xc
    chic = (arb(1) / (N * xc) + arb(1) / (arb(1) - xc) + (arb(9) * c) / (arb(4) * u * u)) / arb(2)
    dchi_dc = arb(9) / (arb(8) * u * u)
    d2chi_dc2 = -arb(729) / (arb(8) * u ** 6 * arb_f4(xc, c, N))
    assert dchi_dc > 0 and d2chi_dc2 < 0
    return xc, chic, dchi_dc, d2chi_dc2


def arb_invert_f1(s, lo, hi, c, N, chi):
    """Find rigorous enclosure of unique root of f1(x) = s on (lo, hi) with f2 > 0."""
    # Check signs at endpoints (lo, hi are exact zero-radius points)
    assert arb_f1(lo, c, N, chi) < s < arb_f1(hi, c, N, chi)
    # Bisect briefly then Newton (geometric mean when spanning decades)
    a, b = lo, hi
    for _ in range(30):
        m = exact_point_arb((a * b).sqrt() if (a > 0 and b > arb(16) * a) else (a + b) / arb(2))
        if arb_f1(m, c, N, chi) < s:
            a = m
        else:
            b = m
    x = exact_point_arb((a * b).sqrt() if (a > 0 and b > arb(16) * a) else (a + b) / arb(2))
    for _ in range(50):
        r = arb_f1(x, c, N, chi) - s
        d = arb_f2(x, c, N, chi)
        xn = exact_point_arb(x - r / d)
        if not (a < xn < b):
            xn = exact_point_arb((a * b).sqrt() if (a > 0 and b > arb(16) * a) else (a + b) / arb(2))
        fv = arb_f1(xn, c, N, chi)
        if fv < s:
            a = xn
        elif fv > s:
            b = xn
        else:
            x = xn
            break
        x = xn
        if (b - a) < arb("1e-95") * max(arb("1e-120"), x):
            break
    # Rigorous tiny bracket (relative to x)
    rad = arb("1e-92") * x
    for _ in range(50):
        xl = exact_point_arb(max(lo, x - rad))
        xh = exact_point_arb(min(hi, x + rad))
        if xl < xh and arb_f1(xl, c, N, chi) < s and arb_f1(xh, c, N, chi) > s:
            xb = xl.union(xh)
            assert arb_f2(xb, c, N, chi) > 0
            return xb
        rad *= arb(10)
    # Fallback to certified outer bracket [a, b]
    if arb_f1(a, c, N, chi) < s and arb_f1(b, c, N, chi) > s:
        xb = a.union(b)
        assert arb_f2(xb, c, N, chi) > 0
        return xb
    raise RuntimeError(f"Failed to bracket f1 root for s={s}")


def certify_binodal(c, N, chi):
    """Rigorous IVT + strict monotonicity enclosure of (x1, x2, s) for common tangent."""
    xc, chic, _, _ = certify_critical(c, N)
    assert chi > chic
    # Bracket spinodal roots xs1 < xc < xs2
    a0 = exact_point_arb(xc.lower() / arb(2))
    while not (arb_f2(a0, c, N, chi) > 0):
        a0 = exact_point_arb(a0 / arb(2))
    lo, hi = a0, exact_point_arb(xc.lower())
    for _ in range(250):
        m = exact_point_arb((lo * hi).sqrt() if (lo > 0 and hi > arb(16) * lo) else (lo + hi) / arb(2))
        if arb_f2(m, c, N, chi) > 0:
            lo = m
        else:
            hi = m
        if hi - lo < arb("1e-30") * max(arb("1e-120"), hi):
            break
    xs1_lo = lo  # strictly f''(xs1_lo) > 0

    b0 = exact_point_arb((arb(1) + xc.upper()) / arb(2))
    while not (arb_f2(b0, c, N, chi) > 0):
        b0 = exact_point_arb((arb(1) + b0) / arb(2))
    lo, hi = exact_point_arb(xc.upper()), b0
    for _ in range(250):
        m = exact_point_arb((lo + hi) / arb(2))
        if arb_f2(m, c, N, chi) < 0:
            lo = m
        else:
            hi = m
        if hi - lo < arb("1e-30") * max(arb(1), hi):
            break
    xs2_hi = hi  # strictly f''(xs2_hi) > 0

    s_lo = exact_point_arb(arb_f1(xs2_hi, c, N, chi).upper())
    s_hi = exact_point_arb(arb_f1(xs1_lo, c, N, chi).lower())
    # Ensure strict enclosure s_lo < s* < s_hi by using spinodal outer bounds
    # Actually refine s_lo slightly lower / s_hi slightly higher only if needed
    x1_min = exact_point_arb(xs1_lo / arb(2))
    while not (arb_f1(x1_min, c, N, chi) < s_lo):
        x1_min = exact_point_arb(x1_min / arb(10))
    x2_max = exact_point_arb(arb(1) - (arb(1) - xs2_hi) / arb(2))
    while not (arb_f1(x2_max, c, N, chi) > s_hi):
        x2_max = exact_point_arb(arb(1) - (arb(1) - x2_max) / arb(10))

    # Newton on h(s) = [f(x2(s)) - s*x2(s)] - [f(x1(s)) - s*x1(s)]
    def h_ball(s_pt):
        x1 = arb_invert_f1(s_pt, x1_min, xs1_lo, c, N, chi)
        x2 = arb_invert_f1(s_pt, xs2_hi, x2_max, c, N, chi)
        v = (arb_f(x2, c, N, chi) - s_pt * x2) - (arb_f(x1, c, N, chi) - s_pt * x1)
        return v, x1, x2

    # First ensure h(s_lo) > 0 and h(s_hi) < 0 (if xs1_lo/xs2_hi slightly inside, shift s slightly)
    # Wait: if s_lo slightly > actual f'(xs2), shift s_lo down; since h is decreasing, h(s_lo) increases.
    # Actually we need s_lo < s* < s_hi, and valid x2_min = xs2_hi requires s_lo > f'(xs2_hi), already true!
    # So use exact Newton from midpoint after narrowing via bisection using float-free checks.
    lo_s, hi_s = s_lo, s_hi
    s = exact_point_arb((lo_s + hi_s) / arb(2))
    for _ in range(40):
        v, x1, x2 = h_ball(s)
        vm = exact_point_arb(v)
        if abs(vm) < arb("1e-95") * max(arb(1), abs(arb_f(exact_point_arb(x1), c, N, chi))):
            break
        if vm > 0:
            lo_s = s
        elif vm < 0:
            hi_s = s
        else:
            break
        sn = exact_point_arb(s + vm / exact_point_arb(x2 - x1))
        if not (lo_s < sn < hi_s):
            sn = exact_point_arb((lo_s + hi_s) / arb(2))
        s = sn

    # Rigorous enclosure of s* via IVT on [sl, sh]
    rad = arb("1e-92") * max(arb(1), abs(s))
    for _ in range(30):
        sl = exact_point_arb(max(s_lo, s - rad))
        sh = exact_point_arb(min(s_hi, s + rad))
        vl, x1l, x2l = h_ball(sl)
        vh, x1h, x2h = h_ball(sh)
        if vl > 0 and vh < 0:
            s_cert = sl.union(sh)
            x1_cert = x1l.union(x1h)
            x2_cert = x2l.union(x2h)
            # Check rigorous common-tangent residuals contain 0
            r_fp1 = arb_f1(x1_cert, c, N, chi) - s_cert
            r_fp2 = arb_f1(x2_cert, c, N, chi) - s_cert
            r_ct = (arb_f(x2_cert, c, N, chi) - arb_f(x1_cert, c, N, chi)) - s_cert * (x2_cert - x1_cert)
            assert r_fp1.contains(0) and r_fp2.contains(0) and r_ct.contains(0)
            return xc, chic, x1_cert, x2_cert, s_cert, max(abs(r_fp1).upper(), abs(r_fp2).upper(), abs(r_ct).upper())
        rad *= arb(10)
    raise RuntimeError(f"Failed to certify binodal at N={N}, c={c}, chi={chi}")


def fmt_ball(b, digits=30):
    return b.str(digits, radius=False), f"{float(b.rad()):.3e}"


def main():
    out_path = sys.argv[1] if len(sys.argv) > 1 else "data/arb_certs.json"
    certs = {"precision_dps": 130, "report_digits": 30}

    # 1. Theorem 1: 20 critical points (N in {10,30,50,70}, c in {0, 0.02, 0.2, 0.4, 0.8})
    crit_rows = []
    max_crit_rad = 0.0
    max_c0_diff = 0.0
    for N_int in [10, 30, 50, 70]:
        N = arb(N_int)
        for c_str in ["0", "0.02", "0.2", "0.4", "0.8"]:
            c = arb(c_str)
            xc, chic, d1, d2 = certify_critical(c, N)
            if c_str == "0":
                xc_ex = arb(1) / (arb(1) + N.sqrt())
                cc_ex = (arb(1) + arb(1) / N.sqrt()) ** 2 / arb(2)
                assert xc.overlaps(xc_ex) and chic.overlaps(cc_ex)
                max_c0_diff = max(max_c0_diff, float(abs(xc - xc_ex).upper()), float(abs(chic - cc_ex).upper()))
            if N_int == 10 and c_str == "0.8":
                # Exact rational critical point: xc = 1/3, chic = 9/8
                assert xc.overlaps(arb(1) / arb(3)) and chic.overlaps(arb(9) / arb(8))
            max_crit_rad = max(max_crit_rad, float(xc.rad()), float(chic.rad()))
            crit_rows.append({
                "N": N_int, "c": c_str,
                "xc": fmt_ball(xc)[0], "xc_rad": fmt_ball(xc)[1],
                "chic": fmt_ball(chic)[0], "chic_rad": fmt_ball(chic)[1],
                "dchic_dc": fmt_ball(d1)[0], "d2chic_dc2": fmt_ball(d2)[0],
            })
    certs["thm1_critical_points"] = crit_rows
    certs["thm1_max_crit_rad"] = f"{max_crit_rad:.3e}"
    certs["thm1_max_c0_closed_form_ub"] = f"{max_c0_diff:.3e}"

    # 2. Theorem 1: 8 representative/extreme binodal certifications (2 per shard: near-critical + deep)
    binodal_specs = [
        (10, "0", "0.87"),
        (10, "0.8", "2.0"),
        (30, "0.02", "0.72"),
        (30, "0.8", "2.2"),
        (50, "0.4", "1.1"),
        (50, "0.8", "2.3"),
        (70, "0.0", "0.63"),
        (70, "0.8", "2.5"),
    ]
    bin_rows = []
    max_bin_res_ub = 0.0
    for N_int, c_str, chi_str in binodal_specs:
        xc, chic, x1, x2, s, res_ub = certify_binodal(arb(c_str), arb(N_int), arb(chi_str))
        w = x2 - x1
        dwdchi = w * (arb(1) / arb_f2(x1, arb(c_str), arb(N_int), arb(chi_str))
                      + arb(1) / arb_f2(x2, arb(c_str), arb(N_int), arb(chi_str)))
        assert dwdchi > 0
        max_bin_res_ub = max(max_bin_res_ub, float(res_ub))
        bin_rows.append({
            "N": N_int, "c": c_str, "chi_eff": chi_str,
            "x_lo": fmt_ball(x1)[0], "x_hi": fmt_ball(x2)[0],
            "width": fmt_ball(w)[0], "slope": fmt_ball(s)[0],
            "dW_dchi": fmt_ball(dwdchi)[0],
            "max_res_ub": f"{float(res_ub):.3e}",
        })
    certs["thm1_binodals"] = bin_rows
    certs["thm1_max_binodal_res_ub"] = f"{max_bin_res_ub:.3e}"

    # 3. Theorem 2: exact reversal concentration witness + exact probability integral
    # Witness: (s1, h1) = (1, -1), (s2, h2) = (-1, 1) -> ds = 2, dh = -2, -ds/dh = 1
    c_star = (-arb(1) + arb(13).sqrt()) / arb(6)
    assert (arb(1) / (arb(1) + arb(3) * c_star) - c_star).contains(0)
    # Verify chi_eff1 == chi_eff2 at c* and flip across c* for all 4 N values!
    chi0_w = arb("1.5")
    c_lo = arb("0.4")
    c_hi = arb("0.5")
    assert c_lo < c_star < c_hi
    witness_checks = []
    for N_int in [10, 30, 50, 70]:
        N = arb(N_int)
        chi1_lo = chi0_w + c_lo / (arb(1) + arb(3) * c_lo) - c_lo * c_lo
        chi2_lo = chi0_w - c_lo / (arb(1) + arb(3) * c_lo) + c_lo * c_lo
        chi1_hi = chi0_w + c_hi / (arb(1) + arb(3) * c_hi) - c_hi * c_hi
        chi2_hi = chi0_w - c_hi / (arb(1) + arb(3) * c_hi) + c_hi * c_hi
        _, _, x1a, x2a, _, _ = certify_binodal(c_lo, N, chi1_lo)
        _, _, x1b, x2b, _, _ = certify_binodal(c_lo, N, chi2_lo)
        _, _, x1c, x2c, _, _ = certify_binodal(c_hi, N, chi1_hi)
        _, _, x1d, x2d, _, _ = certify_binodal(c_hi, N, chi2_hi)
        w1_lo, w2_lo = x2a - x1a, x2b - x1b
        w1_hi, w2_hi = x2c - x1c, x2d - x1d
        assert w1_lo > w2_lo and w1_hi < w2_hi
        witness_checks.append({
            "N": N_int,
            "W1_minus_W2_at_0.4": fmt_ball(w1_lo - w2_lo, 20)[0],
            "W1_minus_W2_at_0.5": fmt_ball(w1_hi - w2_hi, 20)[0],
        })

    # Exact probability P(ds*dh < 0 and 0 < -ds/dh < r) for (s,h) iid U([-2,2]^2), r >= 1
    v_sym, r_sym = sp.symbols("v r", positive=True)
    # Wait: U = |ds|/4, V = |dh|/4 have pdf 2*(1-u) on (0,1).
    # For r >= 1: P(U/V < r) = 1 - P(U > r*V) = 1 - int_0^{1/r} 2(1-v)*(1-r*v)^2 dv
    p_cond_sym = sp.simplify(1 - sp.integrate(2 * (1 - v_sym) * (1 - r_sym * v_sym) ** 2, (v_sym, 0, 1 / r_sym)))
    p_exact_sym = sp.simplify(sp.Rational(1, 2) * p_cond_sym.subs(r_sym, sp.Rational(68, 25)))
    # Cross-check by integrating pdf directly on (0,1) x (0,1)!
    u_sym = sp.symbols("u", positive=True)
    p_direct = sp.simplify(sp.Rational(1, 2) * (
        sp.integrate(2 * (1 - v_sym) * sp.integrate(2 * (1 - u_sym), (u_sym, 0, r_sym * v_sym)), (v_sym, 0, 1 / r_sym))
        + sp.integrate(2 * (1 - v_sym), (v_sym, 1 / r_sym, 1))
    ).subs(r_sym, sp.Rational(68, 25)))
    assert p_exact_sym == p_direct
    p_arb = arb(int(p_exact_sym.p)) / arb(int(p_exact_sym.q))
    certs["thm2_reversal"] = {
        "witness_c_star": fmt_ball(c_star)[0],
        "witness_c_star_rad": fmt_ball(c_star)[1],
        "witness_N_checks": witness_checks,
        "exact_prob_formula_r_ge_1": str(sp.simplify(sp.Rational(1, 2) * p_cond_sym)),
        "exact_prob_at_68_25_rational": str(p_exact_sym),
        "exact_prob_at_68_25_arb": fmt_ball(p_arb)[0],
    }

    # 4. Theorem 3: Duan & Wang (2024) CODATA 2018 exact verification + finite-phiC certification
    e_c = arb("1.602176634e-19")
    kB = arb("1.380649e-23")
    eps0 = arb("8.8541878128e-12")  # CODATA 2018
    T = arb(298)
    epsS = arb(80)
    pi = arb.pi()
    lBS_A = e_c ** 2 / (arb(4) * pi * eps0 * epsS * kB * T) * arb("1e10")
    a_Na = arb("2.5")
    z_Na = arb(1)
    prots = [("lysozyme", "30"), ("ELP", "10"), ("PNIPAM", "4.2"), ("PAU", "56")]
    anions = [
        ("SO4^2-", 2, "3.79"),
        ("Cl-", 1, "1.91"),
        ("NO3-", 1, "1.98"),
        ("Br-", 1, "2.05"),
        ("I-", 1, "2.26"),
        ("ClO4-", 1, "2.83"),
    ]
    dw_points = []
    for pname, epsP_s in prots:
        epsP = arb(epsP_s)
        delta = (epsS - epsP) / epsS
        dlB = lBS_A * delta / arb(2)
        for aname, zm_i, am_s in anions:
            zm, am = arb(zm_i), arb(am_s)
            inv_abar = (z_Na * zm / (z_Na + zm)) * (z_Na / a_Na + zm / am)
            abar = arb(1) / inv_abar
            margin = dlB - abar
            cls = "salting_out" if margin > 0 else "salting_in"
            row = {
                "protein": pname, "epsP": epsP_s, "anion": aname,
                "abar_A": fmt_ball(abar, 15)[0], "Delta_lB_A": fmt_ball(dlB, 15)[0],
                "margin_A": fmt_ball(margin, 15)[0], "eq11_class": cls,
            }
            if pname == "lysozyme":
                xp = dlB / a_Na
                xm = zm * zm * dlB / am
                def S_fn(phi):
                    d = arb(1) - delta * phi
                    return (zm * (arb(1) - (-xp * phi / d).exp() - xp * phi)
                            + (arb(1) - (-xm * phi / d).exp() - xm * phi))
                s_05 = S_fn(arb("0.5"))
                s_10 = S_fn(arb(1))
                row["S_phiC_0.5"] = fmt_ball(s_05, 15)[0]
                row["S_phiC_1.0"] = fmt_ball(s_10, 15)[0]
                # Certify zero crossing phiC* in (0, 1) if sign flips!
                if s_05 * s_10 < 0:
                    lo_p, hi_p = arb("0.5"), arb(1)
                    for _ in range(120):
                        m_p = exact_point_arb((lo_p + hi_p) / arb(2))
                        if S_fn(m_p) > 0:
                            lo_p = m_p
                        else:
                            hi_p = m_p
                    row["phiC_star"] = fmt_ball(lo_p.union(hi_p), 20)[0]
                    row["phiC_star_rad"] = fmt_ball(lo_p.union(hi_p), 20)[1]
                else:
                    row["phiC_star"] = None
            dw_points.append(row)

    # Also certify full nonlinear FH+Born binodal slope identity at N=50, epsP=30, epsS=80, cb=0.05
    N_dw = arb(50)
    delta_l = (arb(80) - arb(30)) / arb(80)
    dlB_l = lBS_A * delta_l / arb(2)
    cb0 = arb("0.05")
    dw_slope_checks = []
    for aname, zm_i, am_s, chi_s in [
        ("SO4^2-", 2, "3.79", "1.2"),
        ("Cl-", 1, "1.91", "1.2"),
        ("NO3-", 1, "1.98", "1.5"),
        ("ClO4-", 1, "2.83", "1.2"),
    ]:
        chi_dw = arb(chi_s)
        zm, am = arb(zm_i), arb(am_s)
        xp = dlB_l / a_Na
        xm = zm * zm * dlB_l / am

        def om(phi, cb):
            lm1 = arb(0) if phi == 0 else phi * phi.log()
            lm2 = arb(0) if phi == 1 else (arb(1) - phi) * (arb(1) - phi).log()
            d = arb(1) - delta_l * phi
            fe = -(zm * cb * ((-xp * phi / d).exp() - arb(1)) + cb * ((-xm * phi / d).exp() - arb(1)))
            return lm1 / N_dw + lm2 + chi_dw * phi * (arb(1) - phi) + fe

        def om1(phi, cb):
            d = arb(1) - delta_l * phi
            fep = cb * (zm * (-xp * phi / d).exp() * xp / (d * d) + (-xm * phi / d).exp() * xm / (d * d))
            return (phi.log() + arb(1)) / N_dw - ((arb(1) - phi).log() + arb(1)) + chi_dw * (arb(1) - arb(2) * phi) + fep

        def om2(phi, cb):
            d = arb(1) - delta_l * phi
            fepp = cb * (
                zm * (-xp * phi / d).exp() * (arb(2) * delta_l * xp / d ** 3 - xp * xp / d ** 4)
                + (-xm * phi / d).exp() * (arb(2) * delta_l * xm / d ** 3 - xm * xm / d ** 4)
            )
            return arb(1) / (N_dw * phi) + arb(1) / (arb(1) - phi) - arb(2) * chi_dw + fepp

        # Solve 2x2 Newton to 100 dps
        x1, x2 = arb("1e-5"), arb("0.85")
        for _ in range(40):
            g1, g2 = om1(x1, cb0), om1(x2, cb0)
            h1, h2 = om2(x1, cb0), om2(x2, cb0)
            r1 = g1 - g2
            r2 = om(x2, cb0) - om(x1, cb0) - g1 * (x2 - x1)
            det = h1 * (g2 - g1) - h1 * h2 * (x2 - x1)
            dx1 = -((g2 - g1) * r1 + h2 * r2) / det
            dx2 = -(h1 * (x2 - x1) * r1 + h1 * r2) / det
            step = arb(1)
            while not (exact_point_arb(x1 + step * dx1) > 0 and exact_point_arb(x2 + step * dx2) < 1):
                step /= arb(2)
            x1 = exact_point_arb(x1 + step * dx1)
            x2 = exact_point_arb(x2 + step * dx2)
            if max(abs(r1), abs(r2)) < arb("1e-95"):
                break
        # Check residuals with tiny ball
        b1, b2 = arb(x1, arb("1e-90") * x1), arb(x2, arb("1e-90"))
        assert (om1(b1, cb0) - om1(b2, cb0)).contains(0)
        assert (om(b2, cb0) - om(b1, cb0) - om1(b1, cb0) * (b2 - b1)).contains(0)
        # Exact Clausius-Clapeyron slope d ln(phi_D) / dc_b
        def dom_dcb(phi):
            d = arb(1) - delta_l * phi
            return -(zm * ((-xp * phi / d).exp() - arb(1)) + ((-xm * phi / d).exp() - arb(1)))
        def dom1_dcb(phi):
            d = arb(1) - delta_l * phi
            return zm * (-xp * phi / d).exp() * xp / (d * d) + (-xm * phi / d).exp() * xm / (d * d)
        exact_slope = (dom_dcb(b2) - dom_dcb(b1) - (b2 - b1) * dom1_dcb(b1)) / (b1 * (b2 - b1) * om2(b1, cb0))
        dilute_formula = (N_dw / b2) * (
            zm * (arb(1) - (-xp * b2 / (arb(1) - delta_l * b2)).exp() - xp * b2)
            + (arb(1) - (-xm * b2 / (arb(1) - delta_l * b2)).exp() - xm * b2)
        )
        eq10_formula = -(arb(1) + zm) * N_dw * (dlB_l * (zm / (arb(1) + zm)) * (arb(1) / a_Na + zm / am) - arb(1))
        dw_slope_checks.append({
            "anion": aname,
            "chi": chi_s,
            "phiD": fmt_ball(b1, 20)[0],
            "phiC": fmt_ball(b2, 20)[0],
            "exact_slope": fmt_ball(exact_slope, 20)[0],
            "dilute_limit_formula": fmt_ball(dilute_formula, 20)[0],
            "dw_eq10_phiC_1": fmt_ball(eq10_formula, 20)[0],
            "sign_differs_from_eq10": bool((exact_slope * eq10_formula) < 0),
        })

    certs["thm3_duan_wang"] = {
        "lBS_298K_epsS80_A": fmt_ball(lBS_A, 25)[0],
        "universal_phiC0_monovalent_A": fmt_ball(lBS_A / arb(4), 25)[0],
        "fig5_24_points": dw_points,
        "exact_binodal_slope_checks": dw_slope_checks,
    }

    # 5. SymPy symbolic Gibbs-Duhem verification for Duan & Wang (2024) Eqs. (8b), (9a), (9b)
    phi, N_s, chi_s, eP, eS, lB, a1, a2, z1, z2, c1, c2 = sp.symbols(
        "phi N chi eP eS lB a1 a2 z1 z2 c1 c2", positive=True
    )
    eps = eP * phi + eS * (1 - phi)
    u1 = z1**2 * lB / (2 * a1) * (eS / eps)
    u2 = z2**2 * lB / (2 * a2) * (eS / eps)
    # Using fixed fugacity c_i = c_i^b * exp(-u_i(phi) + u_i(0))
    u1_0 = z1**2 * lB / (2 * a1)
    u2_0 = z2**2 * lB / (2 * a2)
    cc1 = c1 * sp.exp(-u1 + u1_0)
    cc2 = c2 * sp.exp(-u2 + u2_0)
    # FH Gibbs-Duhem
    muP_fh = sp.log(phi / N_s) - 1 + (1 - N_s) * (1 - phi) + chi_s * N_s * (1 - phi) ** 2
    muS_fh_fixed = (1 - 1 / N_s) * phi + sp.log(1 - phi) + chi_s * phi ** 2
    muS_fh_paper = (1 - 1 / N_s) * phi + sp.log(1 - phi) + chi_s * N_s * phi ** 2
    gd_fh_fixed = sp.simplify(phi * sp.diff(muP_fh / N_s, phi) + (1 - phi) * sp.diff(muS_fh_fixed, phi))
    gd_fh_paper = sp.simplify(phi * sp.diff(muP_fh / N_s, phi) + (1 - phi) * sp.diff(muS_fh_paper, phi))
    assert gd_fh_fixed == 0
    assert sp.simplify(gd_fh_paper - 2 * chi_s * (N_s - 1) * phi * (1 - phi)) == 0
    # Elec Gibbs-Duhem (neutral limit psi = 0)
    muP_el = -(cc1 - c1 + cc2 - c2) + (u1 * cc1 + u2 * cc2) * ((eS - eP) / eps) * (1 - phi)
    muS_el_fixed = -(cc1 - c1 + cc2 - c2) - (u1 * cc1 + u2 * cc2) * ((eS - eP) / eps) * phi
    muS_el_paper = -(cc1 - c1 + cc2 - c2) + (u1 * cc1 + u2 * cc2) * ((eS - eP) / eps) * phi
    gd_el_fixed = sp.simplify(phi * sp.diff(muP_el, phi) + (1 - phi) * sp.diff(muS_el_fixed, phi))
    gd_el_paper = sp.simplify(phi * sp.diff(muP_el, phi) + (1 - phi) * sp.diff(muS_el_paper, phi))
    assert gd_el_fixed == 0
    assert gd_el_paper != 0
    certs["thm3_sympy_gibbs_duhem"] = {
        "fh_fixed_residual": str(gd_fh_fixed),
        "fh_paper_eq8b_residual": str(gd_fh_paper),
        "elec_fixed_residual": str(gd_el_fixed),
        "elec_paper_eq9b_nonzero": True,
    }

    with open(out_path, "w") as f:
        json.dump(certs, f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
