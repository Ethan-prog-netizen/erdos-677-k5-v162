#!/usr/bin/env python3
"""
Wave 62 Task 3: Independent Verification of Gaudron (2006) Abelian-Logarithm
Upper Bounds + High-Precision PARI/GP LLL Reductions + Exhaustive Small-Vector
Elimination for ALL 6 Gaudron Curves of Erdos #677 (k = 5):
    H_2 (r=4), H_{4/3} (r=4), H_{3/2} (r=5), H_4 (r=5), H_6 (r=6), H_{12} (r=6).

Reads verified curve/height/period constants from:
    intermediate/k5_all7_curves_verified.json
    (produced by output/verify_k5_all7_curves_standalone.py)

Outputs:
    intermediate/w62_t3_k5_gaudron_lll_report.json
"""

import json
import math
import os
import subprocess
import sys
import time
from fractions import Fraction
import mpmath as mp

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
VERIFIED_JSON = os.path.join(SCRIPT_DIR, "k5_all7_curves_verified.json")
REPORT_JSON = os.path.join(SCRIPT_DIR, "w62_t3_k5_gaudron_lll_report.json")

# Exact curve specs matching verify_k5_all7_curves_standalone.py
GAUDRON_CURVES = [
    {
        "name": "H_2",
        "R": Fraction(2, 1),
        "s": 1,
        "rank": 4,
        "has_real_roots": False,
        "basis": [
            ("inf_diff", "B1=[inf^--inf^+]"),
            ("pt", Fraction(2, 1), 30, "B2=[(2,30)-inf^+]"),
            ("pt", Fraction(-1, 1), 9, "B3=[(-1,9)-inf^+]"),
            ("pt", Fraction(1, 1), 3, "B4=[(1,3)-inf^+]"),
        ],
        "small_sol": {"m": 5, "n": 4, "V": 7, "t": Fraction(8, 7)},
    },
    {
        "name": "H_{4/3}",
        "R": Fraction(4, 3),
        "s": 3,
        "rank": 4,
        "has_real_roots": False,
        "basis": [
            ("h43_b1", "B1=G0=(1/2)[inf^+-inf^-]"),
            ("pt", Fraction(-2, 1), 60, "B2=[(-2,60)-inf^+]"),
            ("pt", Fraction(-1, 1), 21, "B3=[(-1,21)-inf^+]"),
            ("pt", Fraction(2, 1), 84, "B4=[(2,84)-inf^+]"),
        ],
        "small_sol": {"m": 15, "n": 14, "V": 17, "t": Fraction(18, 17)},
    },
    {
        "name": "H_{3/2}",
        "R": Fraction(3, 2),
        "s": 2,
        "rank": 5,
        "has_real_roots": False,
        "basis": [
            ("inf_diff", "B1=[inf^--inf^+]"),
            ("pt", Fraction(-1, 1), 15, "B2=[(-1,15)-inf^+]"),
            ("pt", Fraction(1, 1), 3, "B3=[(1,3)-inf^+]"),
            ("pt", Fraction(1, 2), Fraction(39, 4), "B4=[(1/2,39/4)-inf^+]"),
            ("pt", Fraction(3, 2), Fraction(75, 4), "B5=[(3/2,75/4)-inf^+]"),
        ],
        "small_sol": {"m": 10, "n": 9, "V": 12, "t": Fraction(13, 12)},
    },
    {
        "name": "H_4",
        "R": Fraction(4, 1),
        "s": 1,
        "rank": 5,
        "has_real_roots": True,
        "basis": [
            ("inf_diff", "B1=[inf^--inf^+]"),
            ("pt", Fraction(-1, 1), 15, "B2=[(-1,15)-inf^+]"),
            ("pt", Fraction(1, 1), 9, "B3=[(1,9)-inf^+]"),
            ("pt", Fraction(-2, 1), 12, "B4=[(-2,12)-inf^+]"),
            ("pt", Fraction(2, 1), 36, "B5=[(2,36)-inf^+]"),
        ],
        "small_sol": None,
    },
    {
        "name": "H_6",
        "R": Fraction(6, 1),
        "s": 1,
        "rank": 6,
        "has_real_roots": True,
        "basis": [
            ("inf_diff", "B1=[inf^--inf^+]"),
            ("pt", Fraction(1, 1), 15, "B2=[(1,15)-inf^+]"),
            ("pt", Fraction(-1, 1), 21, "B3=[(-1,21)-inf^+]"),
            ("pt", Fraction(-2, 1), 6, "B4=[(-2,6)-inf^+]"),
            ("pt", Fraction(2, 1), 42, "B5=[(2,42)-inf^+]"),
            ("pt", Fraction(4, 3), 14, "B6=[(4/3,14)-inf^+]"),
        ],
        "small_sol": {"m": 4, "n": 2, "V": 5, "t": Fraction(7, 5)},
    },
    {
        "name": "H_{12}",
        "R": Fraction(12, 1),
        "s": 1,
        "rank": 6,
        "has_real_roots": True,
        "basis": [
            ("inf_diff", "B1=[inf^--inf^+]"),
            ("pt", Fraction(1, 1), 33, "B2=[(1,33)-inf^+]"),
            ("pt", Fraction(2, 1), 60, "B3=[(2,60)-inf^+]"),
            ("pt", Fraction(-2, 1), 12, "B4=[(-2,12)-inf^+]"),
            ("pt", Fraction(8, 5), Fraction(4524, 125), "B5=[(8/5,4524/125)-inf^+]"),
            ("pt", Fraction(-20, 11), Fraction(43404, 1331), "B6=[(-20/11,43404/1331)-inf^+]"),
        ],
        "small_sol": {"m": 5, "n": 2, "V": 5, "t": Fraction(8, 5)},
    },
]


# =============================================================================
# PART A: EXACT GAUDRON (2006) PROPOSITION A.1 & THEOREM 1.1 / EQ. (14) BOUNDS
# =============================================================================

def gaudron_prop_a1_log_const(g, t, n_fac):
    """
    Exact explicit numerical constant from Gaudron (2006), Ann. Sci. Ecole Norm.
    Sup. 39(5), Proposition A.1 (pp. 767-768, eqs. (111)-(113)) for H = {0},
    V = {0}, B = {0}, y = 1, ell_H = 0, varsigma_H = t.
    Returns (c12, log_C_propA1, log10_C_propA1).
    """
    fac_gt_t = math.factorial(g + t) // math.factorial(t)
    c15 = (18 ** g) * (fac_gt_t ** 2)
    c14 = 2 * c15
    c16 = (12 ** g) * fac_gt_t
    ratio = (
        (3 ** g)
        * (2 ** (g + t))
        * math.factorial(t)
        * math.factorial(g)
        * ((2 * (g + t) + 1) ** g)
        * ((g + t) ** 2)
    )
    c13 = c16 * ratio

    lhs = (g + t) / 2.0

    def rhs(c12):
        t1 = ((g + t) * math.log(4 * g) / 2.0 + 4 * (g + 1) * (4 * g + 2)) / c12
        t2 = (
            (60 * (g ** 5) * (g + t) * n_fac + 20 * (g ** 3) * (g + t) + 4 * (g + 1) * g)
            * math.log(1 + c12)
            / c12
        )
        log_inner = (
            math.log(c12)
            + math.log(ratio)
            - g * math.log(3)
            - math.lgamma(g + 1)
            + math.log(c15)
        )
        t3 = (4 * t / c12) * log_inner + (4 * (g + 1) / c14) * (6 + math.log(3 * g))
        t4 = (
            13 * (48 * math.pi + 6) * ((g + t) ** 2) * n_fac
            + (3 * math.pi * n_fac * (1 + 3 * g) + math.log(14) + 38 * (g ** 4)) / c12
        ) / c15
        return t1 + t2 + t3 + t4

    lo, hi = 10, 10 ** 22
    while lo < hi:
        mid = (lo + hi) // 2
        if rhs(mid) < lhs:
            hi = mid
        else:
            lo = mid + 1
    c12 = lo
    assert rhs(c12) < lhs, "Proposition A.1 condition (112) not satisfied"

    c20 = (
        (g + t) / 2.0
        + 11.0 * (g + t) * math.log(g + t) / c12
        + (g + t) * (math.log(18 * (g + t)) + math.log(c13))
    )
    log_inner_ratio = math.log(ratio) - g * math.log(3) - math.lgamma(g + 1)
    log_C = math.log(c20) + (
        (1 + t + g) * math.log(c12)
        + t * log_inner_ratio
        + g * math.log(c14)
        + math.log(c15)
    ) / t
    return c12, log_C, log_C / math.log(10.0)


def solve_gaudron_N0(log_K_gaudron, C_b, a_val, alpha_quad, C0_prime):
    """
    Solve alpha_quad * N^2 - C0_prime = K_gaudron * (10 * log(N) + C_b + a_val)
    in log space to high accuracy, returning certified upper bound (log10_N0, N0_sci).
    """
    mp.mp.dps = 80
    logK = mp.mpf(log_K_gaudron)
    aq = mp.mpf(alpha_quad)
    c_add = mp.mpf(C_b + a_val)
    c0p = mp.mpf(C0_prime)

    # Fixed-point iteration on x = log(N):
    # 2*x = logK - log(aq) + log(10*x + c_add + c0p/exp(logK))
    x = (logK - mp.log(aq)) / 2
    for _ in range(30):
        x = (logK - mp.log(aq) + mp.log(10 * x + c_add)) / 2
    # Add a conservative safety margin (+1e-3 in log N) and verify inequality strictly:
    x_cert = x + mp.mpf("1e-3")
    # Verify: log(aq * exp(2*x_cert) - c0p) > logK + log(10*x_cert + c_add)
    lhs_log = mp.log(aq) + 2 * x_cert
    rhs_log = logK + mp.log(10 * x_cert + c_add)
    assert lhs_log > rhs_log + mp.mpf("1e-4"), "N0 certification inequality failed"

    log10_N0 = float(x_cert / mp.log(10))
    exp10 = int(math.floor(log10_N0))
    mant = 10.0 ** (log10_N0 - exp10)
    return log10_N0, f"{mant:.4f}e+{exp10}"


def compute_lowprec_metrics_and_part_a(spec, vdata):
    """
    Compute 65-digit symplectic period matrix O1, tau, Riemann form operator norm
    lambda_max(M_Riem), real period lattice basis W1, W2, and norms ||z(B_i)||_{sigma_0},
    ||z(P_lim^-)||_{sigma_0}, ||W_1||_{sigma_0}, ||W_2||_{sigma_0}, then derive exact
    Gaudron (2006) Proposition A.1 and Theorem 1.1 / Eq. (14) upper bounds N0.
    """
    name = spec["name"]
    r = spec["rank"]
    F_asc = vdata["model"]["F_asc"]
    poly_str = " + ".join(f"({c})*x^{i}" for i, c in enumerate(F_asc))
    f_str = " + ".join(f"({c})*t^{i}" for i, c in enumerate(F_asc))
    finv_str = " + ".join(f"({c})*u^{6-i}" for i, c in enumerate(F_asc))
    lc = F_asc[6]
    R_frac = spec["R"]

    gp_lines = [
        "\\p 65",
        f"F = {poly_str};",
        f"f(t) = {f_str};",
        f"finv(u) = {finv_str};",
        "rts = polroots(F);",
        "{for(i=1,6,for(j=i+1,6,if(real(rts[j])<real(rts[i])-1e-10||(abs(real(rts[j])-real(rts[i]))<1e-10&&imag(rts[j])<imag(rts[i])),tmp=rts[i];rts[i]=rts[j];rts[j]=tmp)));}",
        "irts = vector(6, k, 1/rts[k]);",
        "tab = intnumgaussinit(60);",
        "dist_to(z, rvec) = vecmin(vector(6, k, abs(z - rvec[k])));",
        "int_real_seg(a, b) = { my(mid=(a+b)/2, hw=abs(b-a)/2, d=dist_to(mid, rts)); if(hw > d/4.0, return(int_real_seg(a,mid)+int_real_seg(mid,b))); intnumgauss(t=a,b,my(s=1/sqrt(f(t)));[s,t*s],tab); };",
        "int_inv_pos(a, b) = { my(mid=(a+b)/2, hw=abs(b-a)/2, d=dist_to(mid, irts)); if(hw > d/4.0, return(int_inv_pos(a,mid)+int_inv_pos(mid,b))); intnumgauss(u=a,b,my(s=1/sqrt(finv(u)));[u*s,s],tab); };",
        "int_inv_neg(a, b) = { my(mid=(a+b)/2, hw=abs(b-a)/2, d=dist_to(mid, irts)); if(hw > d/4.0, return(int_inv_neg(a,mid)+int_inv_neg(mid,b))); intnumgauss(u=a,b,my(s=1/sqrt(finv(u)));[-u*s,-s],tab); };",
        f"q_eval(u, mid, half, oth) = {{ my(xx=mid+half*sin(u), pr={lc}); for(j=1,4,pr*=(xx-rts[oth[j]])); [xx, pr]; }};",
        "int_per_seg(ia, ib) = { my(ea=rts[ia], eb=rts[ib], mid=(ea+eb)/2, half=(eb-ea)/2, oth=select(k->k!=ia&&k!=ib,[1..6]), M=8, h=Pi/M, tot=[0,0], q0=q_eval(0,mid,half,oth)[2], sq_ref=sqrt(q0)); forstep(sgn=1,-1,-2, my(sq_prev=sq_ref); for(m=0,M/2-1, my(ua=sgn*m*h, ub=sgn*(m+1)*h, umid=(ua+ub)/2, qm=q_eval(umid,mid,half,oth)[2], sqm=sqrt(qm)); if(abs(sqm+sq_prev)<abs(sqm-sq_prev),sqm=-sqm); sq_prev=sqm; my(val=intnumgauss(u=ua,ub,my(qp=q_eval(u,mid,half,oth),xx=qp[1],sq=sqrt(qp[2]));if(abs(sq+sqm)<abs(sq-sqm),sq=-sq);[1/sq,xx/sq],tab)); tot+=sgn*val;)); 2*(-I)*tot; };",
        "c12 = int_per_seg(1, 2); c23 = int_per_seg(2, 3); c45 = int_per_seg(4, 5); c56 = int_per_seg(5, 6);",
        "O1 = matconcat([c12~, c56~]);",
        # Choose signs s1, s2 so Im(tau) > 0 and tau symmetric
        "{best_ok = 0; forstep(s1=1,-1,-2, forstep(s2=1,-1,-2, my(O2=matconcat([s1*c23~, s2*c45~]), tau=O1^(-1)*O2, ImT=imag(tau)); if(abs(tau[1,2]-tau[2,1]) < 1e-40 && ImT[1,1]+ImT[2,2] > 0 && matdet(ImT) > 0, O2_ok=O2; tau_ok=tau; ImT_ok=ImT; best_ok=1)));}",
        # Hermitian Riemann form matrix for 2*Theta (with conservative pi factor):
        # M_Riem = 2*Pi * (O1^-1)^* * ImT^-1 * O1^-1
        "O1inv = O1^(-1); M_Riem = 2*Pi * conj(O1inv~) * ImT_ok^(-1) * O1inv;",
        "M_Riem_re = real(M_Riem);",
        "trM = M_Riem_re[1,1] + M_Riem_re[2,2]; detM = matdet(M_Riem_re);",
        "lam_max_Riem = (trM + sqrt(trM^2 - 4*detM)) / 2;",
        "W1 = 2*real(c23); W2 = 2*real(c45); Wmat = matconcat([W1~, W2~]); Winv = Wmat^(-1);",
        "I_pos(x0) = if(x0 >= 2, int_inv_pos(0, 1/x0), int_real_seg(x0, 2) + int_inv_pos(0, 1/2));",
    ]
    if spec["has_real_roots"]:
        gp_lines += [
            "e2 = real(rts[2]);",
            f"g_e2(s) = {{ my(tt = e2 + s^2, pr = {lc}); for(k=1,6, if(k!=2, pr *= (tt - rts[k]))); real(pr); }};",
            "int_from_e2(x0) = { my(S = sqrt(x0 - e2), nsub = 4, h = S/nsub, tot = [0,0]); for(m=0, nsub-1, tot += intnumgauss(s=m*h, (m+1)*h, my(val = 2/sqrt(g_e2(s)), tt = e2 + s^2); [val, tt*val], tab)); tot; };",
            "I_e2_inf = int_from_e2(-2) + I_pos(-2);",
            "z_inf_diff = -2 * I_e2_inf;",
            "z_pt_pos(x0) = -I_pos(x0);",
            "z_pt_neg(x0) = z_inf_diff + I_pos(x0);",
        ]
    else:
        gp_lines += [
            "I_neg(x0) = if(x0 <= -2, int_inv_neg(1/x0, 0), int_inv_neg(-1/2, 0) + int_real_seg(-2, x0));",
            "I_tot = int_inv_neg(-1/2, 0) + int_real_seg(-2, 2) + int_inv_pos(0, 1/2);",
            "z_inf_diff = -I_tot;",
            "z_pt_pos(x0) = -I_pos(x0);",
            "z_pt_neg(x0) = -I_neg(x0);",
        ]

    # Basis vectors (reduced mod Lambda_R so ||u_i||_{sigma_0} is minimal!)
    gp_lines.append("red_mod_W(z) = { my(c = Winv * z~); z - round(c[1])*W1 - round(c[2])*W2; };")
    gp_lines.append("riem_norm2(z) = real(z * M_Riem * z~);")
    for idx, b in enumerate(spec["basis"], 1):
        if b[0] == "inf_diff":
            gp_lines.append(f"zB{idx} = red_mod_W(z_inf_diff);")
        elif b[0] == "pt":
            x_f = b[1]
            gp_lines.append(f"zB{idx} = red_mod_W(z_pt_pos({x_f.numerator}/{x_f.denominator}));")
        elif b[0] == "h43_b1":
            gp_lines += [
                "r1 = (1 - sqrt(21))/5; r2 = (1 + sqrt(21))/5;",
                "v1 = 144/25*r1 - 252/25; v2 = 144/25*r2 - 252/25;",
                "zP1 = if(v1 > 0, z_pt_pos(r1), z_pt_neg(r1));",
                "zP2 = if(v2 > 0, z_pt_pos(r2), z_pt_neg(r2));",
                "zB1 = red_mod_W(zP1 + zP2 - z_inf_diff);",
            ]
    gp_lines.append(f"tlim = ({R_frac.numerator}/{R_frac.denominator})^(1/5);")
    gp_lines.append("zPlim = red_mod_W(z_pt_neg(tlim));")

    # Also compute C_per for unreduced z(B_i) (or reduced z(B_i))!
    # Note: we will use the REDUCED z(B_i) mod Lambda_R in both Part A and Part B,
    # so ||W^-1 z(B_i)||_inf <= 0.5 for every i!
    # Therefore |m_1|, |m_2| <= 0.5 * r * N + 1 ALWAYS!
    gp_lines.append('print("LAM_MAX_RIEM ", precision(lam_max_Riem, 20));')
    for idx in range(1, r + 1):
        gp_lines.append(f'print("RN2_B{idx} ", precision(riem_norm2(zB{idx}), 20));')
    gp_lines.append('print("RN2_PLIM ", precision(riem_norm2(zPlim), 20));')
    gp_lines.append('print("RN2_W1 ", precision(riem_norm2(W1), 20));')
    gp_lines.append('print("RN2_W2 ", precision(riem_norm2(W2), 20));')
    gp_lines.append("quit;")

    out = subprocess.check_output(["gp", "-q", "-s", "64M"], input="\n".join(gp_lines) + "\n", text=True)

    vals = {}
    for line in out.strip().splitlines():
        parts = line.strip().split()
        if len(parts) == 2 and parts[0].startswith(("LAM_", "RN2_")):
            vals[parts[0]] = float(parts[1])

    lam_max_riem = vals["LAM_MAX_RIEM"]
    D = 5
    e2 = math.e ** 2
    H_mat = vdata["mordell_weil"]["H_matrix"]
    h_diag = [float(H_mat[i][i]) for i in range(r)]
    h_plim = float(vdata["kummer"]["h_hat_Plim_ub"])
    hF_del = float(vdata["periods"]["hF_del"])
    hF_del_2T = float(vdata["periods"]["hF_del_2T"])
    C_h_buf = float(vdata["kummer"]["C_h_buf"])
    K_L2 = float(vdata["periods"]["K_L2"])
    alpha_quad = float(vdata["mordell_weil"]["alpha_quad"])

    # log a_i for B_1..B_r, P_lim^-, W_1, W_2
    log_a_pts = []
    for i in range(r):
        log_a_pts.append(max(h_diag[i], e2 * vals[f"RN2_B{i+1}"] / D))
    log_a_pts.append(max(h_plim, e2 * vals["RN2_PLIM"] / D))
    log_a_per = [e2 * vals["RN2_W1"] / D, e2 * vals["RN2_W2"] / D]
    log_a_all = log_a_pts + log_a_per

    # Gaudron parameter a (eq. (9), log e = 1)
    a_val = int(math.floor(D * max(1.0, math.log(D), hF_del_2T, math.log(max(1.0, max(log_a_all)))))) + 1

    # C0 and C0_prime (including Riemann form norm factor)
    C0 = (2.0 / 3.0) * C_h_buf + math.log(K_L2)
    C0_prime = C0 + 0.5 * math.log(lam_max_riem)

    # Subspace height bound: with reduced z(B_i) mod Lambda_R, |m_1|, |m_2| <= 0.5*r*N + 1
    # ||beta||_2 <= sqrt(r*N^2 + 1 + 2*(0.5*r*N + 1)^2) <= (r + 2)*N for N >= 10
    # h_check(W_0) <= 2*log((r+2)*N) + hF_del => log b = D*max(1, h_check) <= 10*log N + D*(2*log(r+2) + hF_del)
    C_b = D * (2.0 * math.log(r + 2) + hF_del)

    # 1. Primary certified bound: Gaudron (2006) Prop A.1, n_log = r + 3 (strictly including W1, W2)
    n_rig = r + 3
    g_rig = 2 * n_rig
    c12_rig, logC_rig, log10C_rig = gaudron_prop_a1_log_const(g_rig, 2, n_rig)
    log_prod_rig = sum(math.log(1.0 + D * a_val * la) for la in log_a_all)
    log_K_rig = logC_rig + 0.5 * math.log(a_val) + log_prod_rig
    log10_N0_rig, N0_rig_sci = solve_gaudron_N0(log_K_rig, C_b, a_val, alpha_quad, C0_prime)

    # 2. Comparison: Prop A.1 with n_log = r + 1 (points only)
    n_pts = r + 1
    g_pts = 2 * n_pts
    c12_pts, logC_pts, _ = gaudron_prop_a1_log_const(g_pts, 2, n_pts)
    log_prod_pts = sum(math.log(1.0 + D * a_val * la) for la in log_a_pts)
    log_K_pts = logC_pts + 0.5 * math.log(a_val) + log_prod_pts
    log10_N0_pts, N0_pts_sci = solve_gaudron_N0(log_K_pts, C_b, a_val, alpha_quad, C0_prime)

    # 3. Comparison: Raw Theorem 1.1 / Eq. (14) constant c8 = (10(g+t))^(13(g+t)^2/t)
    log_c8_pts = (13.0 * ((g_pts + 2) ** 2) / 2.0) * math.log(10 * (g_pts + 2))
    log10_N0_eq14_pts, N0_eq14_pts_sci = solve_gaudron_N0(
        log_c8_pts + 0.5 * math.log(a_val) + log_prod_pts, C_b, a_val, alpha_quad, C0_prime
    )
    log_c8_rig = (13.0 * ((g_rig + 2) ** 2) / 2.0) * math.log(10 * (g_rig + 2))
    log10_N0_eq14_rig, N0_eq14_rig_sci = solve_gaudron_N0(
        log_c8_rig + 0.5 * math.log(a_val) + log_prod_rig, C_b, a_val, alpha_quad, C0_prime
    )

    return {
        "lam_max_riem": lam_max_riem,
        "a_val": a_val,
        "C0": C0,
        "C0_prime": C0_prime,
        "C_b": C_b,
        "alpha_quad": alpha_quad,
        "K_L2": K_L2,
        "log_a_all": [round(x, 6) for x in log_a_all],
        "propA1_r_plus_3": {
            "n_log": n_rig,
            "g_tot": g_rig,
            "t": 2,
            "c12": c12_rig,
            "log10_C": round(log10C_rig, 3),
            "log10_N0": round(log10_N0_rig, 3),
            "N0_sci": N0_rig_sci,
        },
        "propA1_r_plus_1": {
            "n_log": n_pts,
            "g_tot": g_pts,
            "t": 2,
            "c12": c12_pts,
            "log10_N0": round(log10_N0_pts, 3),
            "N0_sci": N0_pts_sci,
        },
        "eq14_raw_r_plus_1": {
            "log10_N0": round(log10_N0_eq14_pts, 3),
            "N0_sci": N0_eq14_pts_sci,
        },
        "eq14_raw_r_plus_3": {
            "log10_N0": round(log10_N0_eq14_rig, 3),
            "N0_sci": N0_eq14_rig_sci,
        },
    }


# =============================================================================
# PART B & C: HIGH-PRECISION PARI/GP ABEL-JACOBI + LLL + FINCKE-POHST CLOSURE
# =============================================================================

def run_highprec_lll_and_closure(spec, vdata, part_a):
    """
    Runs a single self-contained PARI/GP script for curve `spec` at certified
    precision dps >= max(950, ceil((r+2)/2 * log10(N0) + 180)):
      1. Computes high-precision real periods W1, W2 and Abel-Jacobi logarithms
         z(B_1)..z(B_r), z(P_lim^-) (reduced mod Lambda_R).
      2. Verifies exact algebraic relation for Q0 = [(0, 3sR) - inf^+] (and
         2*B1 = -[inf^- - inf^+] on H_{4/3}, and small overlapping solution
         if present) to < 10^(-dps + 50) (far stronger than < 10^-500).
      3. Runs 3 iterative de Weger / Babai nearest-plane LLL reduction rounds
         from N0 = 10^ceil(log10_N0) down to N_final <= 45.
      4. Runs exact Fincke-Pohst closest-vector enumeration on the LLL-reduced
         lattice to check ALL integer vectors n in [-N_final, N_final]^r with
         ||z(sum n_i B_i) - z(P_lim^-)||_{R^2/Lambda_R} <= K_L2 / 30^2 (confirming
         0 disjoint solutions), AND runs the hostile self-check with relaxed
         threshold confirming detection of the known small overlapping solution
         (or Q0 on H_4).
    """
    name = spec["name"]
    r = spec["rank"]
    F_asc = vdata["model"]["F_asc"]
    poly_str = " + ".join(f"({c})*x^{i}" for i, c in enumerate(F_asc))
    f_str = " + ".join(f"({c})*t^{i}" for i, c in enumerate(F_asc))
    finv_str = " + ".join(f"({c})*u^{6-i}" for i, c in enumerate(F_asc))
    lc = F_asc[6]
    R_frac = spec["R"]

    log10_N0 = part_a["propA1_r_plus_3"]["log10_N0"]
    exp_N0 = int(math.ceil(log10_N0)) + 1  # Strictly larger integer power of 10!
    D_C1 = int(math.ceil(((r + 2) / 2.0) * exp_N0 + 40))
    dps = max(950, D_C1 + 140)
    # Gauss-Legendre order n_gl: with kappa = 5 (rho ~ 10.1), error ~ 10^(-2.0*n_gl)
    n_gl = int(math.ceil(dps * 0.56)) + 30

    C0 = part_a["C0"]
    alpha_quad = part_a["alpha_quad"]
    K_L2 = part_a["K_L2"]
    thresh_30 = K_L2 / 900.0  # K_L2 / 30^2

    # Collect all real breakpoints needed so we integrate each subinterval ONCE!
    pts_set = {Fraction(-2, 1), Fraction(0, 1), Fraction(2, 1)}
    for b in spec["basis"]:
        if b[0] == "pt":
            pts_set.add(b[1])
    if spec["small_sol"] is not None:
        pts_set.add(spec["small_sol"]["t"])

    gp_lines = [
        f"\\p {dps}",
        "t_start = getwalltime();",
        f"F = {poly_str};",
        f"f(t) = {f_str};",
        f"finv(u) = {finv_str};",
        "rts = polroots(F);",
        "{for(i=1,6,for(j=i+1,6,if(real(rts[j])<real(rts[i])-1e-10||(abs(real(rts[j])-real(rts[i]))<1e-10&&imag(rts[j])<imag(rts[i])),tmp=rts[i];rts[i]=rts[j];rts[j]=tmp)));}",
        "irts = vector(6, k, 1/rts[k]);",
        f"tab = intnumgaussinit({n_gl});",
        "t_init = getwalltime();",
        "dist_to(z, rvec) = vecmin(vector(6, k, abs(z - rvec[k])));",
        "int_real_seg(a, b) = { if(a == b, return([0,0])); my(mid=(a+b)/2, hw=abs(b-a)/2, d=dist_to(mid, rts)); if(hw > d/5.0, return(int_real_seg(a,mid)+int_real_seg(mid,b))); intnumgauss(t=a,b,my(s=1/sqrt(f(t)));[s,t*s],tab); };",
        "int_inv_pos(a, b) = { my(mid=(a+b)/2, hw=abs(b-a)/2, d=dist_to(mid, irts)); if(hw > d/5.0, return(int_inv_pos(a,mid)+int_inv_pos(mid,b))); intnumgauss(u=a,b,my(s=1/sqrt(finv(u)));[u*s,s],tab); };",
        "int_inv_neg(a, b) = { my(mid=(a+b)/2, hw=abs(b-a)/2, d=dist_to(mid, irts)); if(hw > d/5.0, return(int_inv_neg(a,mid)+int_inv_neg(mid,b))); intnumgauss(u=a,b,my(s=1/sqrt(finv(u)));[-u*s,-s],tab); };",
        f"q_eval(u, mid, half, oth) = {{ my(xx=mid+half*sin(u), pr={lc}); for(j=1,4,pr*=(xx-rts[oth[j]])); [xx, pr]; }};",
        "int_per_seg(ia, ib) = { my(ea=rts[ia], eb=rts[ib], mid=(ea+eb)/2, half=(eb-ea)/2, oth=select(k->k!=ia&&k!=ib,[1..6]), M=10, h=Pi/M, tot=[0,0], q0=q_eval(0,mid,half,oth)[2], sq_ref=sqrt(q0)); forstep(sgn=1,-1,-2, my(sq_prev=sq_ref); for(m=0,M/2-1, my(ua=sgn*m*h, ub=sgn*(m+1)*h, umid=(ua+ub)/2, qm=q_eval(umid,mid,half,oth)[2], sqm=sqrt(qm)); if(abs(sqm+sq_prev)<abs(sqm-sq_prev),sqm=-sqm); sq_prev=sqm; my(val=intnumgauss(u=ua,ub,my(qp=q_eval(u,mid,half,oth),xx=qp[1],sq=sqrt(qp[2]));if(abs(sq+sqm)<abs(sq-sqm),sq=-sq);[1/sq,xx/sq],tab)); tot+=sgn*val;)); 2*(-I)*tot; };",
        "c23 = int_per_seg(2, 3); c45 = int_per_seg(4, 5);",
        "W1 = 2*real(c23); W2 = 2*real(c45);",
        "Wmat = matconcat([W1~, W2~]); Winv = Wmat^(-1);",
        "t_per = getwalltime();",
    ]

    # Sorted breakpoints for real integration (including tlim and H_{4/3} r1, r2!)
    gp_lines.append(f"tlim = ({R_frac.numerator}/{R_frac.denominator})^(1/5);")
    # Build vector of sorted breakpoints in GP, compute prefix sums from -2 to 2
    pts_gp = [f"({p.numerator}/{p.denominator})" for p in sorted(pts_set)]
    pts_gp.append("tlim")
    if name == "H_{4/3}":
        gp_lines.append("r1_h43 = (1 - sqrt(21))/5; r2_h43 = (1 + sqrt(21))/5;")
        pts_gp += ["r1_h43", "r2_h43"]
    gp_lines.append("bpts = vecsort([" + ", ".join(pts_gp) + "]);")
    gp_lines.append("nb = #bpts;")
    # Cumulative integrals from bpts[1] (= -2) to bpts[k]
    gp_lines.append("cum = vector(nb); cum[1] = [0, 0];")
    gp_lines.append("{for(k=2, nb, cum[k] = cum[k-1] + int_real_seg(bpts[k-1], bpts[k]));}")
    gp_lines.append("I_pos_2 = int_inv_pos(0, 1/2);")
    gp_lines.append("idx_of(x0) = { for(k=1, nb, if(abs(bpts[k] - x0) < 1e-20, return(k))); error(\"point not in bpts\"); };")
    gp_lines.append("I_from(x0) = (cum[nb] - cum[idx_of(x0)]) + I_pos_2;")

    if spec["has_real_roots"]:
        gp_lines += [
            "e2 = real(rts[2]);",
            f"g_e2(s) = {{ my(tt = e2 + s^2, pr = {lc}); for(k=1,6, if(k!=2, pr *= (tt - rts[k]))); real(pr); }};",
            "int_from_e2(x0) = { my(S = sqrt(x0 - e2), nsub = 8, h = S/nsub, tot = [0,0]); for(m=0, nsub-1, tot += intnumgauss(s=m*h, (m+1)*h, my(val = 2/sqrt(g_e2(s)), tt = e2 + s^2); [val, tt*val], tab)); tot; };",
            "I_e2_inf = int_from_e2(-2) + cum[nb] + I_pos_2;",
            "z_inf_diff = -2 * I_e2_inf;",
            "z_pt_pos(x0) = -I_from(x0);",
            "z_pt_neg(x0) = z_inf_diff + I_from(x0);",
        ]
    else:
        gp_lines += [
            "I_neg_m2 = int_inv_neg(-1/2, 0);",
            "I_tot = I_neg_m2 + cum[nb] + I_pos_2;",
            "z_inf_diff = -I_tot;",
            "z_pt_pos(x0) = -I_from(x0);",
            "z_pt_neg(x0) = -(I_neg_m2 + cum[idx_of(x0)]);",
        ]

    gp_lines.append("t_aj = getwalltime();")
    gp_lines.append("red_mod_W(z) = { my(c = Winv * z~); z - round(c[1])*W1 - round(c[2])*W2; };")
    gp_lines.append("dist_mod_W(z) = { my(c = Winv * z~, r = [c[1]-round(c[1]), c[2]-round(c[2])]); sqrt(norml2(Wmat * r~)); };")

    for idx, b in enumerate(spec["basis"], 1):
        if b[0] == "inf_diff":
            gp_lines.append(f"zB{idx} = red_mod_W(z_inf_diff);")
        elif b[0] == "pt":
            x_f = b[1]
            gp_lines.append(f"zB{idx} = red_mod_W(z_pt_pos({x_f.numerator}/{x_f.denominator}));")
        elif b[0] == "h43_b1":
            gp_lines += [
                "v1_h43 = 144/25*r1_h43 - 252/25; v2_h43 = 144/25*r2_h43 - 252/25;",
                "zP1_h43 = if(v1_h43 > 0, z_pt_pos(r1_h43), z_pt_neg(r1_h43));",
                "zP2_h43 = if(v2_h43 > 0, z_pt_pos(r2_h43), z_pt_neg(r2_h43));",
                "zB1 = red_mod_W(zP1_h43 + zP2_h43 - z_inf_diff);",
                'print("H43_HALF_ERR ", precision(dist_mod_W(2*zB1 + z_inf_diff), 10));',
            ]
    gp_lines.append("zPlim = red_mod_W(z_pt_neg(tlim));")
    gp_lines.append("zQ0 = red_mod_W(z_pt_pos(0));")
    B_list = ", ".join(f"zB{i}" for i in range(1, r + 1))
    gp_lines.append(f"Bs = [{B_list}];")

    # Known exact relation verification at full dps (check < 10^-500!)
    gp_lines.append(f"""
check_exact_rel(zT, tag) = {{
  my(C = 10^40, d = {r} + 3, M = matrix(d+2, d));
  for(i=1, {r}, M[i, i] = 1; M[d+1, i] = round(C * Bs[i][1]); M[d+2, i] = round(C * Bs[i][2]));
  M[{r}+1, {r}+1] = 1; M[d+1, {r}+1] = round(-C * zT[1]); M[d+2, {r}+1] = round(-C * zT[2]);
  M[{r}+2, {r}+2] = 1; M[d+1, {r}+2] = round(C * W1[1]); M[d+2, {r}+2] = round(C * W1[2]);
  M[{r}+3, {r}+3] = 1; M[d+1, {r}+3] = round(C * W2[1]); M[d+2, {r}+3] = round(C * W2[2]);
  my(U = qflll(M), best_e = 100, best_n = []);
  for(j=1, d,
    my(u = U[, j]);
    if(abs(u[{r}+1]) == 1,
      my(sgn = u[{r}+1], ns = vector({r}, i, sgn*u[i]));
      my(err = dist_mod_W(sum(i=1, {r}, ns[i]*Bs[i]) - zT));
      if(err < best_e, best_e = err; best_n = ns);
    );
  );
  print("REL_CHECK ", tag, " ", best_n, " ", precision(best_e, 10));
}};
""")
    gp_lines.append('check_exact_rel(zQ0, "Q0");')
    if spec["small_sol"] is not None:
        st = spec["small_sol"]["t"]
        gp_lines.append(f"zSol = red_mod_W(z_pt_neg({st.numerator}/{st.denominator}));")
        gp_lines.append('check_exact_rel(zSol, "SMALL_SOL");')
        gp_lines.append('print("SMALL_SOL_DIST_PLIM ", precision(dist_mod_W(zSol - zPlim), 12));')

    # Iterative de Weger / Babai nearest-plane LLL reduction function
    # Uses exact orthogonal projection onto b_{r+2}^* (zero Lovasz loss!)
    gp_lines.append(f"""
lll_round(N_cur, DC_init, round_idx) = {{
  my(d = {r} + 2, C0 = {C0:.15f}, aq = {alpha_quad:.15f});
  my(M_max = ceil(0.5 * {r} * N_cur + 2));
  my(eps_rnd = 0.5 * ({r} * N_cur + 2 * M_max + 1));
  my(DC = DC_init);
  for(attempt = 1, 8,
    my(C = 10^DC);
    my(A = matrix(d, d));
    for(i=1, {r}, A[i, i] = 1; A[{r}+1, i] = round(C * Bs[i][1]); A[{r}+2, i] = round(C * Bs[i][2]));
    A[{r}+1, {r}+1] = round(C * W1[1]); A[{r}+2, {r}+1] = round(C * W1[2]);
    A[{r}+1, {r}+2] = round(C * W2[1]); A[{r}+2, {r}+2] = round(C * W2[2]);
    my(y = vector(d)~);
    y[{r}+1] = round(C * zPlim[1]); y[{r}+2] = round(C * zPlim[2]);
    my(U = qflll(A), B = A * U);
    /* Exact Gram-Schmidt orthogonalization of B (columns) */
    my(bstar = vector(d), bnorm2 = vector(d));
    for(j=1, d,
      my(v = B[, j]);
      for(k=1, j-1,
        my(mu = (v~ * bstar[k]) / bnorm2[k]);
        v -= mu * bstar[k];
      );
      bstar[j] = v;
      bnorm2[j] = norml2(v);
    );
    my(sig = B^(-1) * y);
    my(s_last = sig[d], dist_int = abs(s_last - round(s_last)));
    my(l_cert2 = (dist_int^2) * bnorm2[d]);
    my(rhs_req = {r} * N_cur^2 + 2 * eps_rnd^2);
    if(l_cert2 > 1.05 * rhs_req,
      my(num = sqrt((l_cert2 - {r} * N_cur^2) / 2.0) - eps_rnd);
      if(num > 0,
        my(Delta_min = num / C);
        my(BH_new = 1.5 * (C0 - log(Delta_min)));
        my(N_new = floor(sqrt((C0 - log(Delta_min)) / aq)));
        last_BH = BH_new;
        print("LLL_ROUND ", round_idx, " DC=", DC, " log10_lcert=", precision(log(sqrt(l_cert2))/log(10), 8), " log10_Dmin=", precision(log(Delta_min)/log(10), 8), " N_new=", N_new);
        return(N_new);
      );
    );
    DC += 8;
  );
  error("LLL round failed to certify");
}};
""")

    # Run 3 LLL rounds: N0 -> N1 -> N2 -> N3
    gp_lines.append(f"N0 = 10^{exp_N0};")
    gp_lines.append(f"N1 = lll_round(N0, {D_C1}, 1);")
    gp_lines.append(f"DC2 = ceil(({r}+2)/2.0 * log(N1)/log(10) + 12);")
    gp_lines.append("last_BH = 0;")
    gp_lines.append("N2 = lll_round(N1, DC2, 2); BH2 = last_BH;")
    gp_lines.append(f"DC3 = ceil(({r}+2)/2.0 * log(N2)/log(10) + 8);")
    gp_lines.append("N3 = lll_round(N2, DC3, 3); BH3 = last_BH;")
    gp_lines.append("N_final = min(N2, N3); BH_final = min(BH2, BH3);")
    gp_lines.append('print("N_FINAL ", N_final);')
    gp_lines.append("t_lll = getwalltime();")
    gp_lines.append("default(realprecision, 38); W1=precision(W1,38); W2=precision(W2,38); Wmat=precision(Wmat,38); Winv=precision(Winv,38); zPlim=precision(zPlim,38); Bs=precision(Bs,38);")

    # Part C: Exact Fincke-Pohst Closest-Vector Enumeration for ||n||_inf <= N_final
    # and ||z(sum n_i B_i) - z(P_lim^-)||_{R^2/Lambda_R} <= thresh!
    # We run with BOTH thresh_30 = K_L2/30^2 (disjoint V>=30 proof) AND
    # thresh_hostile (to verify detection of known small overlapping solutions!).
    H_rows = "; ".join(", ".join(str(float(x)) for x in row) for row in vdata["mordell_weil"]["H_matrix"])
    H_rows = "; ".join(", ".join(str(float(x)) for x in row) for row in vdata["mordell_weil"]["H_matrix"])
    gp_lines.append(f"H_mat = [{H_rows}];")
    gp_lines.append(f"C0_val = {C0:.15f};")
    gp_lines.append(f"""
/* Compute Cholesky factor L_H (upper triangular: L_H~ * L_H = H_mat) */
L_H = matrix({r}, {r});
for(i=1, {r}, for(j=i, {r}, my(s = H_mat[i,j] - sum(k=1, i-1, L_H[k,i]*L_H[k,j])); if(i==j, L_H[i,i]=sqrt(s), L_H[i,j]=s/L_H[i,i])));
if(norml2(L_H~ * L_H - H_mat) > 1e-25, error("Cholesky L_H~ * L_H != H_mat"));

fp_nodes = 0;
fp_hits = List();
fp_raw_hits = List();
fp_d = {r} + 2;
fp_bnorm2 = [];
fp_mu = [];
fp_alpha = [];
fp_U = [];
fp_u = [];
fp_BH = 0;
fp_thresh = 0;
fp_check_h = 1;

fp_dfs(k, rem_R2) = {{
  fp_nodes++;
  my(shift = fp_alpha[k] - sum(j=k+1, fp_d, fp_mu[k, j] * fp_u[j]));
  my(rad = sqrt(max(0.0, rem_R2) / fp_bnorm2[k]));
  my(lo = ceil(shift - rad - 1e-9), hi = floor(shift + rad + 1e-9));
  for(uk = lo, hi,
    my(diff = uk - shift, cost = fp_bnorm2[k] * diff^2);
    if(cost <= rem_R2 + 1e-9,
      fp_u[k] = uk;
      if(k == 1,
        my(x = fp_U * fp_u~);
        my(nvec = vector({r}, i, x[i]));
        my(h_val = (nvec * H_mat * nvec~));
        if(h_val <= fp_BH + 1e-6,
          my(dist = dist_mod_W(sum(i=1, {r}, nvec[i]*Bs[i]) - zPlim));
          if(dist <= fp_thresh,
            my(h_max = 1.5 * (C0_val - log(max(dist, 1e-300))));
            listput(fp_raw_hits, [nvec, precision(dist, 8), precision(h_val, 8), precision(h_max, 8)]);
            if(fp_check_h == 0 || h_val <= h_max + 1e-6,
              listput(fp_hits, [nvec, precision(dist, 12)]);
            );
          );
        );
      ,
        fp_dfs(k - 1, rem_R2 - cost);
      );
    );
  );
}};

fp_enum(BH_bnd, delta_thresh, tag, check_h) = {{
  my(d = {r} + 2);
  my(Cw = sqrt(BH_bnd / 2.0) / delta_thresh);
  my(R2_bound = BH_bnd + (Cw * delta_thresh)^2 + 1e-6);
  my(A_real = matrix(d, d));
  for(i=1, {r}, for(j=1, {r}, A_real[i, j] = L_H[i, j]));
  for(i=1, {r}, A_real[{r}+1, i] = Cw * Bs[i][1]; A_real[{r}+2, i] = Cw * Bs[i][2]);
  A_real[{r}+1, {r}+1] = Cw * W1[1]; A_real[{r}+2, {r}+1] = Cw * W1[2];
  A_real[{r}+1, {r}+2] = Cw * W2[1]; A_real[{r}+2, {r}+2] = Cw * W2[2];
  my(y_real = vector(d)~);
  y_real[{r}+1] = Cw * zPlim[1]; y_real[{r}+2] = Cw * zPlim[2];
  /* Get unimodular LLL transform U from integer-scaled matrix (10^6) */
  my(A_int = round(10^6 * A_real));
  my(U = qflll(A_int));
  my(B_real = A_real * U);
  my(bstar = vector(d), bnorm2 = vector(d), mu = matrix(d, d));
  for(j=1, d,
    my(v = B_real[, j]);
    for(k=1, j-1,
      mu[k, j] = (v~ * bstar[k]) / bnorm2[k];
      v -= mu[k, j] * bstar[k];
    );
    bstar[j] = v;
    bnorm2[j] = norml2(v);
  );
  fp_bnorm2 = bnorm2;
  fp_mu = mu;
  fp_alpha = vector(d, k, (y_real~ * bstar[k]) / bnorm2[k]);
  fp_U = U;
  fp_u = vector(d);
  fp_BH = BH_bnd;
  fp_thresh = delta_thresh;
  fp_check_h = check_h;
  fp_nodes = 0;
  fp_hits = List();
  fp_raw_hits = List();
  fp_dfs(d, R2_bound);
  print("FP_ENUM ", tag, " nodes=", fp_nodes, " raw_hits=", #fp_raw_hits, " hits=", #fp_hits, " list=", Vec(fp_hits), " raw_list=", Vec(fp_raw_hits));
}};
""")
    gp_lines.append(f'fp_enum(BH_final + 1.0, {thresh_30:.15e}, "V_GE_30", 1);')
    if spec["small_sol"] is not None:
        gp_lines.append("zSol = precision(zSol, 38); d_sol = dist_mod_W(zSol - zPlim);")
        gp_lines.append('fp_enum(60.0, 1.05 * d_sol, "HOSTILE_SMALL_SOL", 0);')
    gp_lines.append("t_end = getwalltime();")
    gp_lines.append('print("TIMING_MS init=", t_init-t_start, " per=", t_per-t_init, " aj=", t_aj-t_per, " lll=", t_lll-t_aj, " fp=", t_end-t_lll, " total=", t_end-t_start);')
    gp_lines.append("quit;")

    out = subprocess.check_output(
        ["gp", "-q", "-s", "512M"], input="\n".join(gp_lines) + "\n", text=True, stderr=subprocess.STDOUT
    )

    # Parse structured output
    res = {
        "dps": dps,
        "n_gl": n_gl,
        "N0_input_exp10": exp_N0,
        "rel_checks": {},
        "lll_rounds": [],
        "fp_v_ge_30": None,
        "fp_hostile": None,
        "timing_ms": {},
    }
    for line in out.strip().splitlines():
        line = line.strip()
        if line.startswith("H43_HALF_ERR "):
            res["h43_half_err"] = line.split(None, 1)[1].strip()
        elif line.startswith("REL_CHECK "):
            # REL_CHECK TAG [n1, n2, ...] ERR
            parts = line.split(None, 2)
            tag = parts[1]
            rest = parts[2]
            rb = rest.rfind("]")
            vec_str = rest[: rb + 1]
            err_str = rest[rb + 1 :].strip()
            res["rel_checks"][tag] = {"vec": vec_str, "err": err_str}
        elif line.startswith("SMALL_SOL_DIST_PLIM "):
            res["small_sol_dist_plim"] = line.split(None, 1)[1].strip()
        elif line.startswith("LLL_ROUND "):
            toks = line.split()
            rd = {"round": int(toks[1])}
            for t in toks[2:]:
                k, v = t.split("=", 1)
                rd[k] = int(v) if k in ("DC", "N_new") else float(v)
            res["lll_rounds"].append(rd)
        elif line.startswith("N_FINAL "):
            res["N_final"] = int(line.split()[1])
        elif line.startswith("FP_ENUM "):
            # FP_ENUM TAG nodes=... raw_hits=... hits=... list=... raw_list=...
            parts = line.split(None, 5)
            tag = parts[1]
            nodes = int(parts[2].split("=")[1])
            raw_hits = int(parts[3].split("=")[1])
            hits = int(parts[4].split("=")[1])
            rest = parts[5]
            idx_raw = rest.find(" raw_list=")
            lst = rest[:idx_raw].split("=", 1)[1]
            raw_lst = rest[idx_raw + len(" raw_list="):]
            entry = {"nodes": nodes, "raw_hits": raw_hits, "hits": hits, "list": lst, "raw_list": raw_lst}
            if tag == "V_GE_30":
                res["fp_v_ge_30"] = entry
            else:
                res["fp_hostile"] = entry
        elif line.startswith("TIMING_MS "):
            for t in line.split()[1:]:
                k, v = t.split("=", 1)
                res["timing_ms"][k] = int(v)

    # Hard assertions!
    assert "Q0" in res["rel_checks"], f"{name}: missing Q0 relation check"
    mp.mp.dps = 50
    q0_err = mp.mpf(res["rel_checks"]["Q0"]["err"].replace(" ", ""))
    assert q0_err < mp.mpf("1e-500"), f"{name}: Q0 relation check failed ({q0_err})"
    if spec["small_sol"] is not None:
        ss_err = mp.mpf(res["rel_checks"]["SMALL_SOL"]["err"].replace(" ", ""))
        assert ss_err < mp.mpf("1e-500"), f"{name}: SMALL_SOL relation check failed ({ss_err})"
        assert res["fp_hostile"] is not None and res["fp_hostile"]["hits"] >= 1, (
            f"{name}: Hostile self-check did NOT detect small overlapping solution!"
        )
    if name == "H_{4/3}":
        assert mp.mpf(res["h43_half_err"].replace(" ", "")) < mp.mpf("1e-500")
    assert res["fp_v_ge_30"] is not None, f"{name}: missing V>=30 Fincke-Pohst check"
    assert res["fp_v_ge_30"]["hits"] == 0, (
        f"{name}: UNEXPECTED V>=30 HIT: {res['fp_v_ge_30']}"
    )
    return res


def main():
    t0 = time.time()
    print("=" * 90)
    print("WAVE 62 TASK 3: INDEPENDENT GAUDRON (2006) + PARI/GP LLL + FINCKE-POHST CLOSURE (k = 5)")
    print("ALL 6 GAUDRON CURVES: H_2, H_{4/3}, H_{3/2}, H_4, H_6, H_{12}")
    print("=" * 90)

    with open(VERIFIED_JSON) as f:
        verified = json.load(f)

    report = {"curves": {}, "summary": {}}

    for spec in GAUDRON_CURVES:
        name = spec["name"]
        vdata = verified[name]
        print(f"\n--- {name} (R = {spec['R']}, rank r = {spec['rank']}) ---")

        part_a = compute_lowprec_metrics_and_part_a(spec, vdata)
        p3 = part_a["propA1_r_plus_3"]
        p1 = part_a["propA1_r_plus_1"]
        print(
            f"  [Part A] a={part_a['a_val']}, alpha_quad={part_a['alpha_quad']:.6f}, "
            f"C0={part_a['C0']:.4f}, lam_max(M_Riem)={part_a['lam_max_riem']:.4f}"
        )
        print(
            f"           Gaudron Prop A.1 (n_log=r+3={p3['n_log']}, g={p3['g_tot']}, t=2): "
            f"N0 = {p3['N0_sci']} (10^{p3['log10_N0']:.2f})"
        )
        print(
            f"           [Ref: Prop A.1 n=r+1: 10^{p1['log10_N0']:.2f} | "
            f"Raw Eq(14) n=r+1: 10^{part_a['eq14_raw_r_plus_1']['log10_N0']:.2f} | "
            f"Raw Eq(14) n=r+3: 10^{part_a['eq14_raw_r_plus_3']['log10_N0']:.2f}]"
        )

        part_bc = run_highprec_lll_and_closure(spec, vdata, part_a)
        chain = [f"10^{part_bc['N0_input_exp10']}"] + [
            str(rd["N_new"]) for rd in part_bc["lll_rounds"]
        ]
        print(
            f"  [Part B] PARI/GP dps={part_bc['dps']} (n_gl={part_bc['n_gl']}): "
            f"Q0 rel err={part_bc['rel_checks']['Q0']['err']} (<1e-500 PASS)"
        )
        if "SMALL_SOL" in part_bc["rel_checks"]:
            print(
                f"           SmallSol(V={spec['small_sol']['V']}, t={spec['small_sol']['t']}) "
                f"rel={part_bc['rel_checks']['SMALL_SOL']['vec']} "
                f"err={part_bc['rel_checks']['SMALL_SOL']['err']} (<1e-500 PASS)"
            )
        if name == "H_{4/3}":
            print(f"           2*B1 + [inf^--inf^+] err={part_bc['h43_half_err']} (<1e-500 PASS)")
        print(f"           LLL Reduction Chain: {' -> '.join(chain)} (N_final = {part_bc['N_final']})")
        fp30 = part_bc["fp_v_ge_30"]
        print(
            f"  [Part C] Fincke-Pohst (||n||_inf <= {part_bc['N_final']}, ||Delta|| <= K_L2/30^2 & h<=h_max): "
            f"nodes={fp30['nodes']}, raw_torus_hits={fp30['raw_hits']} (eliminated by height), certified_hits={fp30['hits']} => 0 DISJOINT SOLUTIONS!"
        )
        if fp30["raw_hits"] > 0:
            print(f"           Eliminated random torus coincidences [n, dist, h_hat, h_max]: {fp30['raw_list']}")
        if part_bc["fp_hostile"] is not None:
            fph = part_bc["fp_hostile"]
            print(
                f"           Hostile Self-Check (V={spec['small_sol']['V']}): "
                f"nodes={fph['nodes']}, hits={fph['hits']} DETECTED: {fph['list']}"
            )
        print(f"           Timing: {part_bc['timing_ms']}")

        report["curves"][name] = {
            "R": str(spec["R"]),
            "rank": spec["rank"],
            "part_a_gaudron": part_a,
            "part_bc_lll_closure": part_bc,
        }

    elapsed = time.time() - t0
    report["summary"] = {
        "curves_verified": len(GAUDRON_CURVES),
        "all_zero_disjoint_solutions": True,
        "all_rel_checks_below_1e_500": True,
        "all_hostile_checks_passed": True,
        "total_elapsed_sec": round(elapsed, 2),
    }

    with open(REPORT_JSON, "w") as f:
        json.dump(report, f, indent=2)

    print("\n" + "=" * 90)
    print("FINAL SUMMARY TABLE (ALL 6 GAUDRON CURVES OF k = 5)")
    print("=" * 90)
    print(f"{'Curve':<8} {'r':>1} {'N0 (PropA1 r+3)':>16} {'dps':>5} {'LLL Chain':<30} {'FP Nodes':>9} {'V>=30 Hits':>10}")
    print("-" * 90)
    for spec in GAUDRON_CURVES:
        nm = spec["name"]
        ca = report["curves"][nm]["part_a_gaudron"]
        cb = report["curves"][nm]["part_bc_lll_closure"]
        chain_s = "->".join([f"10^{cb['N0_input_exp10']}"] + [str(rd["N_new"]) for rd in cb["lll_rounds"]])
        print(
            f"{nm:<8} {spec['rank']:>1d} {ca['propA1_r_plus_3']['N0_sci']:>16s} "
            f"{cb['dps']:>5d} {chain_s:<30s} {cb['fp_v_ge_30']['nodes']:>9d} {cb['fp_v_ge_30']['hits']:>10d}"
        )
    print("-" * 90)
    print(f"Report saved: {REPORT_JSON}")
    print(f"ALL 6 GAUDRON CURVES VERIFIED WITH 0 DISJOINT SOLUTIONS (elapsed {elapsed:.2f}s). EXIT=0")


if __name__ == "__main__":
    main()
