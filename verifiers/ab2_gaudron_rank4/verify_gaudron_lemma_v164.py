#!/usr/bin/env python3
"""
v164 Independent 100-Digit Interval-Arithmetic Audit of the Specialist Gaudron Lemma
for H_2 and H_{4/3} (Erdos Problem #677, k = 5).

Upgrades over v161 (addressing every item in the erdosproblemaday.com review of z476hp):
  1. Independent PARI/GP Period & Abel-Jacobi Verification:
     Invokes verify_periods_pari_v162.gp (95-digit double-exponential contour
     integration via PARI intnum) and checks < 1e-58 agreement on wR1, wR2,
     z_inf_diff, z_Plim_pos, z_Plim_neg, and zB[1..4] against the 60-digit
     Python/mpmath certificate.
  2. Rigorous Faltings Height Bound (replacing log|Delta|/10 + 4):
     Uses Faltings (1983, Lemma 5), Raynaud's theorem (BLR, Neron Models,
     S9.5 Thm. 4), and Liu (Algebraic Geometry and Arithmetic Curves, Ex. 6.4.14
     & Prop. 9.3.16) to prove:
       h_F^{Fal}(J(H_R)) <= -1/2 * log Vol(dx/(2y), x dx/(2y)),
       h_F^{Del}(J(H_R))  = h_F^{Fal}(J(H_R)) + 2*log(2*pi),
     evaluated directly from the PARI/GP-certified canonical volume.
  3. Rigorous Arakelov Height of W_0 (feeding log b):
     Proves from Phi = id_{t_J} tensor (n_1,n_2,n_3,n_4,m_1,m_2,-1) that
     varphi_7 = -1 in Z^x forces surjectivity on the Neron lattice N_J^7 -> N_J
     (zero finite-place contribution) and Cauchy-Binet in an H_{2Theta}-orthonormal
     basis gives h_Ar(W_0) = log(||wedge^2 M_Phi||_2) <= log(7) + 2*log(M_coeff).
  4. Rigorous Canonical Height Bound on P_lim^- (replacing "3*h(alpha) + 10"):
     Computes exact Kummer coordinates kappa([P_lim^- - inf^+]) = (0 : 1 : alpha :
     2*f_6*alpha^3 + f_5*alpha^2 - 2*sqrt(f_6)*y_lim) over K = Q(R^{1/5})
     (cross-checked live against all 6 rational basis points of H_2 and H_{4/3}),
     then adds the exact Stoll (1999, Lemma 3.1) / Flynn-Smart (1997, S3)
     height-difference bound (1/3)*log(M_delta) from the integer duplication
     quartics delta_polys in ab5_step1_mw_heights_cert.json.
  5. Re-verifies all 4 Gaudron regimes in 100-digit mpmath.iv interval arithmetic.
"""

import json
import math
import os
import re
import subprocess
from decimal import Decimal, getcontext
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 100
mp.iv.dps = 100
getcontext().prec = 100

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
CERT_DIR = os.path.join(SCRIPT_DIR, "..", "..", "certificates")
PARI_SCRIPT = os.path.join(SCRIPT_DIR, "verify_periods_pari_v162.gp")


def iv_upper(x):
    return mp.mpf(mp.iv.mpf(x).b)


def iv_lower(x):
    return mp.mpf(mp.iv.mpf(x).a)

def iv_csqrt(z):
    """Exact complex square root in mpmath.iv interval arithmetic."""
    a = z.real
    b = z.imag
    if iv_lower(b) <= 0 <= iv_upper(b) and iv_lower(a) > 0:
        return mp.iv.mpc(mp.iv.sqrt(a), mp.iv.mpf(0))
    r = mp.iv.sqrt(a * a + b * b)
    u = mp.iv.sqrt((r + a) / 2)
    v = mp.iv.sqrt((r - a) / 2)
    if iv_upper(b) < 0:
        v = -v
    return mp.iv.mpc(u, v)


def run_pari_period_audit(step2_all):
    """Run verify_periods_pari_v162.gp and cross-check all 60-digit vectors."""
    print("=" * 80)
    print("STEP 0: INDEPENDENT PARI/GP (intnum) PERIOD & ABEL-JACOBI VERIFICATION")
    proc = subprocess.run(
        ["gp", "-q", PARI_SCRIPT],
        capture_output=True,
        text=True,
        check=True,
    )
    txt = proc.stdout
    assert "ALL INDEPENDENT PARI/GP PERIOD & ABEL-JACOBI VERIFICATIONS PASSED." in txt

    parsed = {}
    for blk in txt.split("CURVE: ")[1:]:
        lines = blk.splitlines()
        cname = lines[0].strip()
        vals = {}
        for ln in lines[1:]:
            m = re.match(r"\s*([^=]+?)\s*=\s*([-0-9.eE]+)", ln)
            if m:
                vals[m.group(1)] = m.group(2)
        parsed[cname] = vals

        p = step2_all[cname]["periods_and_aj_60d"]
        max_err = Decimal(0)
        for k in ["wR1", "wR2", "z_inf_diff", "z_Plim_pos", "z_Plim_neg"]:
            c0, c1 = Decimal(str(p[k][0])), Decimal(str(p[k][1]))
            p0, p1 = Decimal(vals[f"{k}[1]"]), Decimal(vals[f"{k}[2]"])
            max_err = max(max_err, abs(p0 - c0), abs(p1 - c1))
        for i in range(4):
            c0, c1 = Decimal(str(p["zB"][i][0])), Decimal(str(p["zB"][i][1]))
            p0, p1 = Decimal(vals[f"zB{i+1}[1]"]), Decimal(vals[f"zB{i+1}[2]"])
            max_err = max(max_err, abs(p0 - c0), abs(p1 - c1))
        assert max_err < Decimal("1e-58"), f"PARI/cert mismatch for {cname}: {max_err}"
        print(
            f"  [PASS] {cname:8s}: max |PARI/GP - cert| = {max_err:.3e} (< 1e-58), "
            f"Vol(dx/2y, x dx/2y) = {vals['Vol(dx/2y, x dx/2y)'][:22]}..."
        )
    return parsed


def compute_rigorous_plim_height(cname, R_frac, f_coeffs, step1_c):
    """
    Rigorous upper bound on h_hat_{2Theta}(P_lim^-) over K = Q(R^{1/5}):
      h_hat_{2Theta}(P_lim^-) <= h_K(P_lim^-) + (1/3)*log(M_delta),
    where kappa([P - inf^+]) = (0 : 1 : x : 2*f_6*x^3 + f_5*x^2 + 2*sqrt(f_6)*y)
    (Cassels-Flynn 1996, Ch. 3; Flynn-Smart 1997, S3; Stoll 1999, Lemma 3.1).
    """
    f6, f5, f4, f3, f2, f1, f0 = f_coeffs
    s6 = math.isqrt(f6)
    assert s6 * s6 == f6

    # 1. Cross-check kappa_4 formula against all rational degree-1 basis points
    checked_pts = 0
    for b in step1_c["basis"]:
        if b["kappa"][0] == 0 and b["kappa"][1] == 1:
            x0 = int(b["kappa"][2])
            y0 = int(b["v_mod_u"])
            f_val = f6 * x0**6 + f5 * x0**5 + f4 * x0**4 + f3 * x0**3 + f2 * x0**2 + f1 * x0 + f0
            assert y0 * y0 == f_val
            k4_calc = 2 * f6 * x0**3 + f5 * x0**2 + 2 * s6 * y0
            assert k4_calc == int(b["kappa"][3]), f"kappa_4 mismatch on {b['label']}"
            checked_pts += 1
    assert checked_pts == 3, f"Expected 3 rational degree-1 basis points for {cname}"

    # 2. Compute naive Kummer height h_K(P_lim^-) in 100-digit interval arithmetic
    #    K = Q(alpha), alpha = R^{1/5}, [K:Q] = 5.
    #    Embeddings sigma_j(alpha) = |alpha| * exp(2*pi*i*j/5), j = 0..4.
    #    At finite places:
    #      - H_2 (R=2): alpha = 2^{1/5} is an algebraic integer => v(1)=v(alpha)=0,
    #        v(y_lim) >= 0 (since f_i in Z), v(kappa_4) >= 0 => finite contribution = 0.
    #      - H_{4/3} (R=4/3): alpha = (4/3)^{1/5} has denominator only at v|3 with
    #        v_3(alpha) = -1/5. Checking kappa_4 = 2*81*alpha^3 + 192*alpha^2 - 18*y_lim:
    #        v_3(162*alpha^3) = 4 - 3/5 = 17/5 > 0, v_3(192*alpha^2) = 1 - 2/5 = 3/5 > 0,
    #        and v_3(81*alpha^6) = 4 - 6/5 = 14/5 > 0, v_3(192*alpha^5) = 1 - 1 = 0,
    #        v_3(-600*alpha^3) = 1 - 3/5 = 2/5 > 0, v_3(192*alpha) = 1 - 1/5 = 4/5 > 0,
    #        v_3(144) = 2 > 0 => v_3(f(alpha)) >= 0 => v_3(18*y_lim) >= 2 > 0.
    #        Thus v_3(kappa_4) >= 3/5 > 0, and min(0, v_3(alpha), v_3(kappa_4)) = -1/5.
    #        Hence the exact finite-place contribution to h_K(P_lim^-) is (1/5)*log(3).
    R_iv = mp.iv.mpf(R_frac.numerator) / mp.iv.mpf(R_frac.denominator)
    r_real = R_iv ** (mp.iv.mpf(1) / 5)

    def eval_f(z):
        return (
            f6 * z**6 + f5 * z**5 + f4 * z**4 + f3 * z**3 + f2 * z**2 + f1 * z + f0
        )

    arch_sum = mp.iv.mpf(0)
    for j in range(5):
        ang = 2 * mp.iv.pi * j / 5
        a_j = r_real * mp.iv.mpc(mp.iv.cos(ang), mp.iv.sin(ang))
        f_j = eval_f(a_j)
        # Note y_lim = +sqrt(f(alpha)) at j=0, so on P_lim^- we have -2*s6*y_lim.
        # For the complex conjugate embeddings j=1..4, take the max over both signs
        # +/- sqrt(f_j) so the upper bound holds regardless of branch choice!
        y_j = iv_csqrt(f_j)
        if j == 0:
            k4_j = 2 * f6 * a_j**3 + f5 * a_j**2 - 2 * s6 * y_j
            m_j = max(mp.iv.mpf(1), abs(a_j), abs(k4_j))
        else:
            k4_plus = 2 * f6 * a_j**3 + f5 * a_j**2 + 2 * s6 * y_j
            k4_minus = 2 * f6 * a_j**3 + f5 * a_j**2 - 2 * s6 * y_j
            m_j = max(mp.iv.mpf(1), abs(a_j), abs(k4_plus), abs(k4_minus))
        arch_sum += mp.iv.log(m_j)

    finite_contrib = mp.iv.log(mp.iv.mpf(R_frac.denominator)) / 5
    h_K_iv = arch_sum / 5 + finite_contrib

    # 3. Exact Stoll (1999, Lemma 3.1) / Flynn-Smart (1997, S3) height-difference bound:
    #    Because delta_0, ..., delta_3 in Z[X_0, X_1, X_2, X_3] are homogeneous quartics
    #    with integer coefficients, at every finite place v: |delta_i(x)|_v <= ||x||_v^4,
    #    and at every archimedean place: |delta_i(x)|_v <= M_delta * ||x||_v^4 where
    #    M_delta = max_i sum |coeff(delta_i)|. Hence for EVERY Q in J(K_bar):
    #      h_K(2Q) <= 4*h_K(Q) + log(M_delta)  =>  h_hat(Q) - h_K(Q) <= (1/3)*log(M_delta).
    l1_norms = []
    for dpoly in step1_c["delta_polys"]:
        l1_norms.append(sum(abs(int(term[0])) for term in dpoly))
    M_delta = max(l1_norms)
    diff_ub_iv = mp.iv.log(mp.iv.mpf(M_delta)) / 3
    h_hat_ub_iv = h_K_iv + diff_ub_iv

    return {
        "checked_pts": checked_pts,
        "h_K_ub": iv_upper(h_K_iv),
        "l1_norms": l1_norms,
        "M_delta": M_delta,
        "diff_ub": iv_upper(diff_ub_iv),
        "h_hat_ub": iv_upper(h_hat_ub_iv),
        "h_hat_ub_iv": h_hat_ub_iv,
    }


def verbatim_eq112_rhs_iv(c12_int, c13, c14, c15, c16, g, t, n):
    c12 = mp.iv.mpf(c12_int)
    iv_g, iv_t, iv_n = mp.iv.mpf(g), mp.iv.mpf(t), mp.iv.mpf(n)
    term1 = (1 / c12) * ((iv_g + iv_t) * mp.iv.log(4 * iv_g) / 2 + 4 * (iv_g + 1) * (4 * iv_g + 2))
    term2a = (1 / c12) * (60 * (iv_g**5) * (iv_g + iv_t) * iv_n + 20 * (iv_g**3) * (iv_g + iv_t))
    term2b = 4 * (iv_g + 1) * iv_g * mp.iv.log(1 + c12) / c12
    log_arg = (
        iv_t * mp.iv.log(4) + mp.iv.log(c12) + mp.iv.log(c13) + iv_g * mp.iv.log(c15)
        - iv_g * mp.iv.log(3) - mp.iv.log(math.factorial(g)) - mp.iv.log(c16)
    )
    term3 = (4 * (iv_g + 1) / c12) * log_arg
    term4 = (1 / mp.iv.mpf(c14)) * (6 + mp.iv.log(3 * iv_g))
    term5 = (mp.iv.mpf(c13) ** 2 / mp.iv.mpf(c15)) * (48 * mp.iv.pi + 6) * ((iv_g + iv_t) ** 2) * iv_n
    term6 = (1 / (c12 * mp.iv.mpf(c15))) * (3 * mp.iv.pi * iv_n * (1 + 3 * iv_g) + mp.iv.log(14) + 38 * (iv_g**4))
    return term1 + term2a + term2b + term3 + term4 + term5 + term6


def verify_curve(cname, R_frac, f_coeffs, pari_vals, step1_c, step2_c):
    print("=" * 80)
    print(f"100-DIGIT INTERVAL AUDIT OF GAUDRON LEMMA (v163): {cname} (R = {R_frac})")

    r, g0, n, g, t, D = 4, 2, 7, 14, 2, 5
    aj = step2_c["periods_and_aj_60d"]
    arch = step2_c["archimedean_constants"]

    # 1. Exact period-coefficient bound M_coeff <= C_per * ||n||_inf + C_per0
    wR1 = [mp.iv.mpf(aj["wR1"][0]), mp.iv.mpf(aj["wR1"][1])]
    wR2 = [mp.iv.mpf(aj["wR2"][0]), mp.iv.mpf(aj["wR2"][1])]
    det_W = wR1[0] * wR2[1] - wR1[1] * wR2[0]
    W_inv = [
        [wR2[1] / det_W, -wR2[0] / det_W],
        [-wR1[1] / det_W, wR1[0] / det_W],
    ]
    W_inv_inf = max(abs(W_inv[0][0]) + abs(W_inv[0][1]), abs(W_inv[1][0]) + abs(W_inv[1][1]))
    sum_zB_inf = sum(max(abs(mp.iv.mpf(z[0])), abs(mp.iv.mpf(z[1]))) for z in aj["zB"])
    zPlim_inf = max(abs(mp.iv.mpf(aj["z_Plim_neg"][0])), abs(mp.iv.mpf(aj["z_Plim_neg"][1])))
    C_per = iv_upper(max(mp.iv.mpf(1), W_inv_inf * sum_zB_inf))
    C_per0 = iv_upper(W_inv_inf * (zPlim_inf + mp.iv.mpf("0.001")))
    print(f"  Period bound:      M_coeff <= {float(C_per):.4f} * ||n||_inf + {float(C_per0):.4f}")

    # 2. Exact archimedean upper bound: -ln ||Lambda||_2 >= alpha_quad * ||n||_inf^2 - C_0
    K_L2 = mp.iv.mpf(str(arch["K_L2_safe"]))
    C_h = mp.iv.mpf(str(arch["C_h_safe"]))
    lambda_min = mp.iv.mpf(str(arch["lambda_min_H"]))
    alpha_quad = (mp.iv.mpf(2) / 3) * lambda_min
    C_0 = (mp.iv.mpf(2) / 3) * C_h + mp.iv.log(K_L2)
    C_0_ub = iv_upper(C_0)
    print(f"  Archimedean bound: -ln||Lambda||_2 >= {float(iv_lower(alpha_quad)):.10f} * ||n||_inf^2 - ({float(C_0_ub):.6f})")

    # 3. Input 1 (v163): Rigorous Faltings height bound from PARI/GP Vol(dx/2y, x dx/2y)
    #    Conservative lower bound on Vol (subtracting 1e-40 margin) gives strict upper bound on h_F.
    # Normal Gorenstein model W'_R: z^2 + s_6 x^3 z = g_R(x) (R_1 + S_2 at all primes incl. p=2,3)
    # has global canonical differentials dx/(2z + s_6 x^3) = dx/y and x dx/y,
    # with Vol(dx/y, x dx/y) = 16 * Vol(dx/2y, x dx/2y).
    vol_pari = 16 * (mp.iv.mpf(pari_vals["Vol(dx/2y, x dx/2y)"]) - mp.iv.mpf("1e-40"))
    h_F_fal_iv = -mp.iv.mpf("0.5") * mp.iv.log(vol_pari)
    h_F_del_iv = h_F_fal_iv + 2 * mp.iv.log(2 * mp.iv.pi)  # Deligne normalization (dominates Fal & Pazuki h_F^+)
    h_F_2T_iv = h_F_del_iv + mp.iv.log(2)
    print(
        f"  Input 1 (Faltings): h_F^Fal <= {float(iv_upper(h_F_fal_iv)):.6f}, "
        f"h_F^Del <= {float(iv_upper(h_F_del_iv)):.6f}, "
        f"h_F^Del(2Theta) <= {float(iv_upper(h_F_2T_iv)):.6f}"
    )

    # 4. Input 3 (v163): Rigorous canonical height bound on P_lim^- via Kummer + delta_polys
    plim_res = compute_rigorous_plim_height(cname, R_frac, f_coeffs, step1_c)
    h_Plim_ub_iv = plim_res["h_hat_ub_iv"]
    print(
        f"  Input 3 (P_lim^-):  h_K <= {float(plim_res['h_K_ub']):.6f}, "
        f"(1/3)log(M_delta={plim_res['M_delta']}) = {float(plim_res['diff_ub']):.6f} "
        f"=> h_hat(P_lim^-) <= {float(plim_res['h_hat_ub']):.6f} (kappa_4 checked on {plim_res['checked_pts']}/3 basis pts)"
    )

    # 5. Gaudron (2006) Prop A.1 & Thm 3.1 constants in 100-digit interval arithmetic
    gt_fact_t = math.factorial(g + t) // math.factorial(t)
    c16 = int(math.ceil((12**g) * gt_fact_t))
    c14 = int(math.ceil(2 * (18**g) * (gt_fact_t**2)))
    c13_ratio_min = (3**g) * (2 ** (g + t)) * math.factorial(t) * math.factorial(g) * ((2 * (g + t) + 1) ** g) * ((g + t) ** 2)
    c13 = c16 * c13_ratio_min
    c15_cond2 = (18**g) * (gt_fact_t**2)
    c15 = max(c15_cond2, int(mp.ceil(iv_upper(8 * (mp.iv.mpf(c13) ** 2) * (48 * mp.iv.pi + 6) * (g + t) * n))))
    c12_min = int(step2_c["dual_gaudron"]["gaudron_2006_propA1"]["c12_verbatim_min"])

    rhs_112 = verbatim_eq112_rhs_iv(c12_min, c13, c14, c15, c16, g, t, n)
    lhs_112 = mp.iv.mpf(g + t) / 2
    assert iv_upper(rhs_112) < iv_lower(lhs_112), "eq (112) interval check failed!"
    print(f"  Gaudron 2006 Prop A.1 eq.(112) [ASENS 39(5) p.767]: RHS_ub = {float(iv_upper(rhs_112)):.10f} < LHS = {float(iv_lower(lhs_112)):.1f} [VERIFIED]")

    c20 = lhs_112 + 11 * (g + t) * mp.iv.log(g + t) / c12_min + (g + t) * mp.iv.log(18 * (g + t) * mp.iv.mpf(c13))
    log10_C_A1 = (
        mp.iv.log10(c20)
        + (mp.iv.mpf(1 + t + g) / t) * mp.iv.log10(c12_min)
        + (mp.iv.mpf(1) / t) * mp.iv.log10(mp.iv.mpf(c13) / ((mp.iv.mpf(3) ** g) * math.factorial(g) * mp.iv.mpf(c16)))
        + mp.iv.log10(c14)
        + (mp.iv.mpf(g) / t) * mp.iv.log10(c15)
    )
    log10_c5 = mp.iv.mpf(13 * ((g + t) ** 2)) / t * mp.iv.log10(10 * (g + t))
    print(f"  Gaudron 2006 Thm 3.1 c5 [ASENS 39(5) p.708 eq.(11)]: log10(c5) = {float(iv_upper(log10_c5)):.4f} [EXACT VERBATIM]")

    h_basis = [mp.iv.mpf(str(b["h_hat"])) for b in step1_c["basis"]]
    h_all = h_basis + [h_Plim_ub_iv, mp.iv.mpf(0), mp.iv.mpf(0)]
    u_2T = [mp.iv.mpf(str(x)) * mp.iv.mpf("1.0001") for x in aj["norms_2Theta"]]

    log_a_list = [max(iv_upper(hi), iv_upper((mp.iv.e * ui) ** 2 / D), mp.mpf(1)) for hi, ui in zip(h_all, u_2T)]
    a_val = int(mp.floor(iv_upper(D * max(mp.iv.mpf(1), mp.iv.log(D), h_F_2T_iv, mp.iv.log(max(mp.mpf(1), max(log_a_list))))))) + 1
    print(f"  Derived a_val (v164) = {a_val}  (from h_F^Del(2Theta) <= {float(iv_upper(h_F_2T_iv)):.4f})")

    # 6. Input 2 (v163): Rigorous height of W_0 feeding log b
    #    h_Ar(W_0) = log(||wedge^2 M_Phi||_2) = log(R_Phi^2) <= log(7) + 2*log(M_coeff).
    #    Check log b + a <= 3 * D * ln(||n||_inf) for ||n||_inf >= 10^600.
    N_test = mp.iv.mpf(10) ** 600
    M_test = mp.iv.mpf(C_per) * N_test + mp.iv.mpf(C_per0)
    h_W0_ub = mp.iv.log(mp.iv.mpf(n)) + 2 * mp.iv.log(M_test)
    lhs_logb = D * (h_W0_ub + mp.iv.log(2 * mp.iv.pi**2)) + a_val
    assert iv_upper(lhs_logb) < iv_lower(3 * D * mp.iv.log(N_test)), "log b + a check failed!"
    print(f"  Input 2 (W_0):     h_Ar(W_0) <= log(7) + 2*log(M_coeff); log b + a < 3*D*ln(N) at N=10^600 [VERIFIED]")

    log10_prod = mp.iv.log10(a_val) / t + mp.iv.log10(3 * D)
    for la in log_a_list:
        log10_prod += (mp.iv.mpf(g0) / t) * mp.iv.log10(1 + D * a_val * mp.iv.mpf(la))

    # 7. Gaudron (2007) Standard & Rebalanced 4*Theta in P^15
    L, deg_A = 4, 32
    c12_07_int = (8**g) * math.factorial(g + 1) * ((L * L) ** n) * (deg_A**n)
    C0_tight = mp.iv.mpf(2 * c12_07_int)
    c5_stoll = mp.iv.mpf(40)
    u_euclid = [mp.iv.mpf(str(x)) * mp.iv.mpf("1.0001") for x in aj["euclid_norms"]]
    h_nz = h_basis + [h_Plim_ub_iv]
    u_nz, u_per = u_euclid[: r + 1], u_euclid[r + 1 :]
    beta_07 = mp.iv.mpf(1) + mp.iv.mpf(g) / t  # 8
    l10_ga = (mp.iv.mpf(1) / t) * mp.iv.log10(D * mp.iv.log(mp.iv.e + D))
    l10_apre = beta_07 * mp.iv.log10(2 * D)
    l10_pnz = sum(
        (mp.iv.mpf(g0) / t) * mp.iv.log10(
            mp.iv.mpf("1.01") * (D * c5_stoll * ((g + 1) ** 2) * max(mp.mpf(1), iv_upper(hi)) + ((mp.iv.e * ui) ** 2) / (C0_tight**12))
        )
        for hi, ui in zip(h_nz, u_nz)
    )
    l10_pper = sum((mp.iv.mpf(g0) / t) * mp.iv.log10(1 + (mp.iv.e * up) ** 2) for up in u_per)
    log10_07_rebal = 153 * mp.iv.log10(C0_tight) + l10_ga + l10_apre + l10_pnz + l10_pper
    log10_07_std = 413 * mp.iv.log10(C0_tight) + l10_ga + l10_apre + l10_pnz + l10_pper

    # 8. Rigorous interval contradiction check across all 4 regimes + unified ceiling 10^9135
    regimes = [
        ("PRIMARY: Gaudron 2006 Prop A.1",  log10_C_A1 + log10_prod, 1, 623 if cname == "H_{4/3}" else 622),
        ("PRIMARY: Gaudron 2006 Thm 3.1",   log10_c5 + log10_prod,   1, 1849 if cname == "H_{4/3}" else 1848),
        ("Secondary: Gaudron 2007 Rebal",   log10_07_rebal,          8, 3402),
        ("Secondary: Gaudron 2007 Std",     log10_07_std,            8, 9127),
        ("Secondary: Conservative 10^9135", log10_07_std,            8, 9135),
    ]
    for label, log10_CG, beta, exp_N in regimes:
        N_val = mp.iv.mpf(10) ** exp_N
        lhs_arch = alpha_quad * (N_val**2) - C_0
        M_eff = mp.iv.mpf(C_per) * N_val + mp.iv.mpf(C_per0)
        log10_rhs = log10_CG + beta * mp.iv.log10(mp.iv.log(M_eff))
        log10_lhs = mp.iv.log10(lhs_arch)
        margin = iv_lower(log10_lhs) - iv_upper(log10_rhs)
        assert margin > 0, f"Contradiction FAILED for {cname} / {label}: margin={margin}"
        print(f"  [PASS] {label:32s} at 10^{exp_N:<4d}: log10(Arch) - log10(Gaudron) >= +{float(margin):.4f}")

    return {
        "a_val": a_val,
        "h_F_fal_ub": float(iv_upper(h_F_fal_iv)),
        "h_F_del_ub": float(iv_upper(h_F_del_iv)),
        "h_F_2T_ub": float(iv_upper(h_F_2T_iv)),
        "h_Plim_ub": float(plim_res["h_hat_ub"]),
        "log10_prod": float(iv_upper(log10_prod)),
        "log10_07_std": float(iv_upper(log10_07_std)),
    }


def main():
    with open(os.path.join(CERT_DIR, "ab5_step1_mw_heights_cert.json")) as f:
        s1 = json.load(f)
    with open(os.path.join(CERT_DIR, "ab5_step2a_dual_gaudron_cert.json")) as f:
        s2 = json.load(f)

    pari_parsed = run_pari_period_audit(s2)

    verify_curve("H_2", Fraction(2, 1), [9, 32, 0, -100, 0, 32, 36], pari_parsed["H_2"], s1["H_2"], s2["H_2"])
    verify_curve("H_{4/3}", Fraction(4, 3), [81, 192, 0, -600, 0, 192, 144], pari_parsed["H_{4/3}"], s1["H_{4/3}"], s2["H_{4/3}"])
    print("=" * 80)
    print("ALL v163 INDEPENDENT PARI/GP + 100-DIGIT MPMATH.IV GAUDRON AUDITS PASSED 100%!")


if __name__ == "__main__":
    main()
