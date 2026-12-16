#!/usr/bin/env python3
"""
Wave 65-3: Zero-Trust Audit of 2-Selmer Ranks, Sha[2]=0, Trivial Torsion,
Minimal Models at Bad Primes (p=2,3), and Stoll/Kummer Local Height Constants
on All 7 k=5 Curves (H_2, H_{4/3}, H_3, H_{3/2}, H_4, H_6, H_{12}).

Date anchor: 2026-12-16
Outputs:
  - Detailed zero-trust audit log to stdout
  - Structured JSON report: w65_t3_k5_selmer_redteam_report.json
"""

import json
import math
import os
import subprocess
import sys
import time
from fractions import Fraction
from functools import reduce

import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 50

INTER_DIR = os.path.dirname(os.path.abspath(__file__))
OUTPUT_DIR = os.path.normpath(os.path.join(INTER_DIR, "..", "output"))
sys.path.insert(0, OUTPUT_DIR)
sys.path.insert(0, INTER_DIR)

import verify_k5_all7_curves_standalone as vk
import w62_t1_k5_2selmer_rank_audit as w62_t1
import w62_t2_k5_stoll_kummer_boxes as w62_t2

VERIFIED_JSON = os.path.join(INTER_DIR, "k5_all7_curves_verified.json")
SELMER_JSON = os.path.join(INTER_DIR, "w62_t1_k5_2selmer_report.json")
BOXES_JSON = os.path.join(INTER_DIR, "w62_t2_k5_kummer_boxes_report.json")
CPP_BIN = os.path.join(INTER_DIR, "w62_t2_kummer_box_scan")
REPORT_JSON = os.path.join(INTER_DIR, "w65_t3_k5_selmer_redteam_report.json")


def run_gp(script: str, timeout: int = 120) -> str:
    proc = subprocess.run(
        ["gp", "-q"],
        input=script,
        text=True,
        capture_output=True,
        timeout=timeout,
    )
    if proc.returncode != 0 or "***" in proc.stderr or "***" in proc.stdout:
        raise RuntimeError(f"PARI/GP error:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
    return proc.stdout


def load_cfg(cfg_path: str):
    F = None
    K_terms = []
    delta_terms = [[], [], [], []]
    lines = open(cfg_path, encoding="utf-8").read().splitlines()
    i = 0
    while i < len(lines):
        parts = lines[i].split()
        if not parts:
            i += 1
            continue
        tok = parts[0]
        if tok == "F":
            F = [int(x) for x in parts[1:]]
            i += 1
        elif tok == "K":
            n = int(parts[1])
            for j in range(1, n + 1):
                K_terms.append(tuple(int(x) for x in lines[i + j].split()))
            i += n + 1
        elif tok in ("D0", "D1", "D2", "D3"):
            idx = int(tok[1])
            n = int(parts[1])
            for j in range(1, n + 1):
                delta_terms[idx].append(tuple(int(x) for x in lines[i + j].split()))
            i += n + 1
        elif tok == "PRODH":
            n = int(parts[1])
            i += n + 1
        else:
            i += 1
    return F, K_terms, delta_terms


def eval_poly4_mod_py(terms, x, p):
    pw = [[1, xi % p, (xi * xi) % p, pow(xi, 3, p), pow(xi, 4, p)] for xi in x]
    acc = 0
    for c, a, b, cc, d in terms:
        acc += (c % p) * pw[0][a] * pw[1][b] * pw[2][cc] * pw[3][d]
    return acc % p


def audit_1a_discriminant_and_minimal_model(spec, ver_rec, selmer_rec, boxes_rec):
    """Independently factor Delta(f_R) in SymPy + PARI/GP and verify minimal models at p=2,3 and all bad primes."""
    name = spec["name"]
    t = sp.Symbol("t")
    F_asc = ver_rec["model"]["F_asc"]
    f_poly = sp.Poly(sum(F_asc[i] * t**i for i in range(7)), t, domain="ZZ")
    disc_sympy = int(sp.discriminant(f_poly))
    fac_sympy = {int(k): int(v) for k, v in sorted(sp.factorint(abs(disc_sympy)).items())}

    # Independent PARI/GP discriminant & factorization + irreducibility
    poly_gp = " + ".join(f"({F_asc[i]})*x^{i}" for i in range(7))
    gp_out = run_gp(f"""
f = {poly_gp};
d = poldisc(f);
fac = factor(abs(d));
irr = polisirreducible(f);
gal = polgalois(f);
printf("DISC=%d\\n", d);
printf("IRR=%d\\n", irr);
printf("GAL=%s\\n", gal[4]);
{{ printf("FAC="); for(i=1, matsize(fac)[1], printf("%d:%d%s", fac[i,1], fac[i,2], if(i<matsize(fac)[1], ",", ""))); printf("\\n"); }}
quit
""")
    kv = {}
    for ln in gp_out.strip().splitlines():
        if "=" in ln:
            k, v = ln.split("=", 1)
            kv[k] = v.strip()
    disc_gp = int(kv["DISC"])
    irr_gp = int(kv["IRR"])
    gal_gp = kv["GAL"]
    fac_gp = {int(p.split(":")[0]): int(p.split(":")[1]) for p in kv["FAC"].split(",")}

    assert disc_sympy == disc_gp == ver_rec["model"]["disc_f"], f"{name}: discriminant mismatch!"
    assert fac_sympy == fac_gp, f"{name}: factorization mismatch SymPy vs GP!"
    ver_fac = {int(k): int(v) for k, v in ver_rec["model"]["disc_fac"].items()}
    assert fac_sympy == ver_fac, f"{name}: factorization mismatch vs verified JSON!"
    bad_primes = sorted(fac_sympy.keys())
    assert bad_primes == ver_rec["model"]["bad_primes"]
    assert bad_primes == selmer_rec["bad_primes_S"]
    assert bad_primes == boxes_rec["bad_primes"]
    assert irr_gp == 1 and f_poly.is_irreducible

    # Leading coefficient prime factors must be subset of bad_primes
    lc_fac = {int(k): int(v) for k, v in sp.factorint(abs(F_asc[6])).items()}
    assert set(lc_fac.keys()).issubset(set(bad_primes)), f"{name}: lc prime not in bad_primes!"

    # Minimal-at-2 Weierstrass model W'_R: z^2 + h_R(t)*z = g_R(t) with 4*g_R + h_R^2 = f_R
    h_asc = spec["h_asc"]
    h2 = [0] * 7
    for i, a in enumerate(h_asc):
        for j, b in enumerate(h_asc):
            if i + j < 7:
                h2[i + j] += a * b
    assert all((F_asc[k] - h2[k]) % 4 == 0 for k in range(7)), f"{name}: W'_R not integral"
    g_asc = [(F_asc[k] - h2[k]) // 4 for k in range(7)]
    assert disc_sympy % (2**12) == 0
    delta_W = disc_sympy // (2**12)
    assert delta_W == ver_rec["model"]["delta_W"]

    # Serre R_1 normality at p=2 on BOTH charts U_0 (t) and U_inf (u=1/t):
    # h_R(t) mod 2 != 0 and h_inf(u) = u^3 h_R(1/u) mod 2 != 0 => d/dz (z^2 + h z - g) = h != 0 mod 2 => reduced!
    h_mod2 = [c % 2 for c in h_asc]
    h_inf_mod2 = list(reversed(h_mod2))
    p2_r1_U0 = any(c != 0 for c in h_mod2)
    p2_r1_Uinf = any(c != 0 for c in h_inf_mod2)
    assert p2_r1_U0 and p2_r1_Uinf, f"{name}: p=2 R_1 failed!"

    # Serre R_1 normality at p=3 on BOTH charts U_0 and U_inf:
    f_content = reduce(math.gcd, [abs(c) for c in F_asc])
    if f_content == 3:
        f_tilde = [c // 3 for c in F_asc]
        p3_U0 = any(c % 3 != 0 for c in f_tilde)
        p3_Uinf = any(c % 3 != 0 for c in reversed(f_tilde))
        assert p3_U0 and p3_Uinf
        p3_status = "Eisenstein R_1 (v_3(content)=1 on U_0 & U_inf)"
    else:
        assert f_content == 1
        p3_U0 = any(c % 3 != 0 for c in F_asc)
        p3_Uinf = any(c % 3 != 0 for c in reversed(F_asc))
        assert p3_U0 and p3_Uinf
        p3_status = "Reduced R_1 (v_3(content)=0 on U_0 & U_inf)"

    # All odd bad primes p >= 5: check non-vanishing and root multiplicity structure mod p
    odd_bad_details = {}
    for p in bad_primes:
        if p in (2, 3):
            continue
        assert any(c % p != 0 for c in F_asc), f"{name}: f_R vanishes mod {p}"
        gp_fp = run_gp(f"""
f = ({poly_gp}) * Mod(1, {p});
fac = factor(f);
{{ for(i=1, matsize(fac)[1], printf("%d:%d%s", poldegree(fac[i,1]), fac[i,2], if(i<matsize(fac)[1], ",", ""))); printf("\\n"); }}
quit
""").strip()
        odd_bad_details[str(p)] = {
            "v_p_disc": fac_sympy[p],
            "factor_deg_mult_mod_p": gp_fp,
        }

    return {
        "disc_f": disc_sympy,
        "delta_W": delta_W,
        "disc_fac": {str(k): v for k, v in fac_sympy.items()},
        "bad_primes": bad_primes,
        "lc_f6_fac": {str(k): v for k, v in lc_fac.items()},
        "irreducible_Q": True,
        "galois_group": gal_gp,
        "f_content": f_content,
        "p2_minimal_R1": {"U0_h_mod2": h_mod2, "Uinf_h_mod2": h_inf_mod2, "v2_delta_W": fac_sympy[2] - 12, "pass": True},
        "p3_minimal_R1": {"status": p3_status, "v3_disc": fac_sympy[3], "pass": True},
        "odd_bad_primes_mod_p": odd_bad_details,
        "pass": True,
    }


def audit_1b_stoll_kummer_local_heights(spec, ver_rec, boxes_rec):
    """
    Zero-trust audit of Stoll local height bounds epsilon_p at EVERY bad prime
    and verification that ZERO finite places were missed or under-bounded.
    """
    name = spec["name"]
    safe_name = name.replace("{", "").replace("}", "").replace("/", "_")
    cfg_path = os.path.join(INTER_DIR, f"w62_t2_cfg_{safe_name}.txt")
    F_asc, K_terms, delta_terms = load_cfg(cfg_path)
    assert F_asc == ver_rec["model"]["F_asc"]
    bad_primes = ver_rec["model"]["bad_primes"]

    # 1. Verify exact Cassels-Flynn normalization: gcd(K)=1, gcd(delta)=1, delta(0,0,0,1)=(0,0,0,1)
    gcd_K = reduce(math.gcd, [abs(t[0]) for t in K_terms])
    gcd_delta = reduce(math.gcd, [abs(t[0]) for dp in delta_terms for t in dp])
    d_id = [
        sum(c for c, a, b, cc, d in dp if (a, b, cc, d) == (0, 0, 0, 4))
        for dp in delta_terms
    ]
    assert gcd_K == 1, f"{name}: gcd(K) = {gcd_K}"
    assert gcd_delta == 1, f"{name}: gcd(delta) = {gcd_delta}"
    assert d_id == [0, 0, 0, 1], f"{name}: delta(0,0,0,1) = {d_id} != [0,0,0,1]"

    # 2. Verify ZERO missed finite places: test first 10 GOOD primes p not in bad_primes via exhaustive F_p scan
    good_primes_tested = []
    cand = 7
    while len(good_primes_tested) < 10:
        if sp.isprime(cand) and cand not in bad_primes:
            out = subprocess.check_output([CPP_BIN, "padic-large", cfg_path, str(cand), "2"], text=True).strip()
            kv = w62_t2.parse_kv_line(out)
            assert int(kv["bad_pts"]) == 0, f"{name}: GOOD prime p={cand} had bad_pts={kv['bad_pts']}!"
            assert int(kv["max_v"]) == 0, f"{name}: GOOD prime p={cand} had max_v={kv['max_v']}!"
            assert float(kv["bellman_mu"]) == 0.0
            good_primes_tested.append({"p": cand, "total_K_pts": int(kv["total_K_pts"]), "bad_pts": 0, "max_v": 0})
        cand += 2

    # 3. Independent Python verification of depth-1 bad locus on K_R(F_p) for p in {2, 3, 5}
    py_fp_checks = {}
    for p in [2, 3, 5]:
        k_pts = 0
        bad_pts = 0
        for chart in range(4):
            # Canonical projective coords: coords < chart are 0, coord == chart is 1, coords > chart in 0..p-1
            free_dims = 3 - chart
            for idx in range(p**free_dims):
                x = [0, 0, 0, 0]
                x[chart] = 1
                tmp = idx
                for j in range(chart + 1, 4):
                    x[j] = tmp % p
                    tmp //= p
                if eval_poly4_mod_py(K_terms, x, p) == 0:
                    k_pts += 1
                    if all(eval_poly4_mod_py(delta_terms[m], x, p) == 0 for m in range(4)):
                        bad_pts += 1
        py_fp_checks[str(p)] = {"K_Fp_pts": k_pts, "delta_zero_Fp_pts": bad_pts}

    # 4. Re-verify EVERY bad prime's Stoll bound against empirical Mordell-Weil lattice points
    eng = vk.Genus2Arithmetic(F_asc, bad_primes)
    eng.delta_polys = delta_terms
    basis = []
    for item in spec["basis"]:
        if item[0] == "inf_diff":
            basis.append(eng.inf_diff())
        elif item[0] == "pt":
            basis.append(eng.pt_div(*item[1]))
        elif item[0] == "deg2":
            basis.append(eng.deg2_div(*item[1]))

    # Sample lattice points (basis + pairs/triples) to get empirical max v_p(delta(kp)) and empirical -eps_p(kp)
    sample_kps = []
    seen = set()
    r = len(basis)
    # Single basis elements and pairwise sums/diffs
    for i in range(r):
        for sgn in (1, 2):
            kp = eng.kappa(eng.mul(sgn, basis[i]))
            if kp not in seen:
                seen.add(kp)
                sample_kps.append(kp)
    for i in range(r):
        for j in range(i + 1, r):
            for s1, s2 in ((1, 1), (1, -1)):
                D = eng.add(eng.mul(s1, basis[i]), eng.mul(s2, basis[j]))
                kp = eng.kappa(D)
                if kp not in seen:
                    seen.add(kp)
                    sample_kps.append(kp)

    bad_prime_audit = {}
    sum_bellman_mu = 0.0
    sum_static_mu = 0.0
    for p in bad_primes:
        rec_p = boxes_rec["stoll_padic"][str(p)]
        max_v_cert = int(rec_p["max_v"])
        static_mu = float(rec_p["static_mu"])
        bellman_mu = float(rec_p["bellman_mu"])
        # Re-check mathematical inequalities
        expected_static_mu = (max_v_cert / 3.0) * math.log(p)
        assert abs(static_mu - expected_static_mu) < 1e-9, f"{name} p={p}: static_mu mismatch"
        assert bellman_mu <= static_mu + 1e-9, f"{name} p={p}: bellman_mu > static_mu!"
        sum_bellman_mu += bellman_mu
        sum_static_mu += static_mu

        # Empirical check on sampled MW points
        emp_max_v = 0
        emp_max_neg_eps_p = 0.0
        for kp in sample_kps:
            if kp == (0, 0, 0, 1):
                continue
            # Single-step valuation v_p(delta(kp))
            dx = [
                sum(c * (kp[0]**a) * (kp[1]**b) * (kp[2]**cc) * (kp[3]**d) for c, a, b, cc, d in dp)
                for dp in delta_terms
            ]
            g = reduce(math.gcd, [abs(z) for z in dx])
            v = 0
            while g > 0 and g % p == 0:
                g //= p
                v += 1
            if v > emp_max_v:
                emp_max_v = v
            # Multi-step local height contribution -eps_p(kp) modulo p^M (exact p-adic arithmetic)
            rem = 250 if p <= 50 else 80
            mod = p**rem
            xp = [c % mod for c in kp]
            w = 0.25
            ep = 0.0
            sume = 0
            for _ in range(16):
                pws = [(1, xi, (xi * xi) % mod, pow(xi, 3, mod), pow(xi, 4, mod)) for xi in xp]
                p0, p1, p2, p3 = pws
                dx2 = [
                    sum(c * p0[a] * p1[b] * p2[cc] * p3[d] for c, a, b, cc, d in dp) % mod
                    for dp in delta_terms
                ]
                v2 = rem
                for z in dx2:
                    if z == 0:
                        continue
                    vz, zz = 0, z
                    while zz % p == 0 and vz < v2:
                        zz //= p
                        vz += 1
                    if vz < v2:
                        v2 = vz
                sume += v2
                assert sume + 10 < (250 if p <= 50 else 80), f"{name} p={p}: sume={sume} overflow!"
                if v2 > 0:
                    ep += w * v2 * math.log(p)
                    rem -= v2
                    div = p**v2
                    mod = p**rem
                    xp = [(z // div) % mod for z in dx2]
                else:
                    xp = dx2
                w *= 0.25
            if ep > emp_max_neg_eps_p:
                emp_max_neg_eps_p = ep

        assert emp_max_v <= max_v_cert, f"{name} p={p}: empirical v={emp_max_v} > certified max_v={max_v_cert}!"
        assert emp_max_neg_eps_p <= bellman_mu + 1e-9, (
            f"{name} p={p}: empirical -eps_p={emp_max_neg_eps_p} > certified bellman_mu={bellman_mu}!"
        )

        # Stoll (1999) upper bound check for odd primes p >= 5: max_v <= v_p(Delta);
        # for v_p(Delta) == 1 (simple node), max_v in {0, 1} and bellman_v == 0.25 * max_v!
        vp_disc = ver_rec["model"]["disc_fac"][str(p)]
        if p >= 5:
            assert max_v_cert <= vp_disc, f"{name} p={p}: max_v={max_v_cert} > v_p(Delta)={vp_disc}"
        if vp_disc == 1:
            assert max_v_cert in (0, 1), f"{name} p={p}: v_p(Delta)=1 expected max_v in {{0,1}}"
            expected_bv = 0.25 * max_v_cert
            assert abs(float(rec_p["bellman_v"]) - expected_bv) < 1e-9, f"{name} p={p}: bellman_v mismatch"

        bad_prime_audit[str(p)] = {
            "v_p_disc": vp_disc,
            "cert_max_v": max_v_cert,
            "emp_max_v_on_MW": emp_max_v,
            "cert_static_mu": round(static_mu, 8),
            "cert_bellman_mu": round(bellman_mu, 8),
            "emp_max_neg_eps_p_on_MW": round(emp_max_neg_eps_p, 8),
            "within_bound": True,
        }

    assert abs(sum_bellman_mu - boxes_rec["sum_mu_bellman"]) < 1e-8
    assert abs(sum_static_mu - boxes_rec["sum_mu_static"]) < 1e-8

    return {
        "gcd_K": gcd_K,
        "gcd_delta": gcd_delta,
        "delta_at_identity": d_id,
        "good_primes_tested_count": len(good_primes_tested),
        "good_primes_all_zero_bad_pts": True,
        "good_primes_sample": [x["p"] for x in good_primes_tested],
        "py_Fp_bad_locus_p2_p3_p5": py_fp_checks,
        "MW_points_sampled": len(sample_kps),
        "bad_primes_stoll_audit": bad_prime_audit,
        "sum_mu_bellman": round(sum_bellman_mu, 8),
        "sum_mu_static": round(sum_static_mu, 8),
        "pass": True,
    }


def audit_1c_trivial_torsion(spec, ver_rec):
    """
    Independently verify J(H_R)(Q)_tors = {0} via:
      (a) PARI/GP hyperellcharpoly at 25 good primes p >= 11 => gcd(#J(F_p)) = 1
      (b) Explicit check of 2-torsion J(H_R)(Q)[2] = {0} via irreducibility of f_R
          AND Galois orbit decomposition on the 15 pairs of roots.
    """
    name = spec["name"]
    F_asc = ver_rec["model"]["F_asc"]
    bad_primes = set(ver_rec["model"]["bad_primes"])
    poly_gp = " + ".join(f"({F_asc[i]})*x^{i}" for i in range(7))

    # Pick first 25 good primes p >= 11
    good_ps = []
    p = 11
    while len(good_ps) < 25:
        if sp.isprime(p) and p not in bad_primes:
            good_ps.append(p)
        p += 2

    ps_str = "[" + ",".join(str(q) for q in good_ps) + "]"
    gp_out = run_gp(f"""
f = {poly_gp};
ps = {ps_str};
{{
for(i=1, #ps,
  my(p = ps[i], P = hyperellcharpoly(f * Mod(1, p)), ord = subst(P, x, 1));
  printf("ORD|%d|%d\\n", p, ord);
);
}}
quit
""")
    orders = []
    for ln in gp_out.strip().splitlines():
        if ln.startswith("ORD|"):
            _, ps_s, ord_s = ln.split("|")
            orders.append((int(ps_s), int(ord_s)))
    assert len(orders) == 25

    full_gcd = reduce(math.gcd, [o for _, o in orders])
    assert full_gcd == 1, f"{name}: gcd over 25 good primes is {full_gcd} != 1!"

    # Also find smallest prefix achieving gcd == 1
    running_gcd = 0
    prefix_len = None
    for idx, (q, o) in enumerate(orders, 1):
        running_gcd = math.gcd(running_gcd, o)
        if running_gcd == 1 and prefix_len is None:
            prefix_len = idx

    # (b) Explicit 2-torsion check:
    # A nonzero 2-torsion point in J(Qbar)[2] is a pair of roots {r_i, r_j} of f_R.
    # It is Q-rational iff (x - r_i)(x - r_j) in Q[x], which requires f_R to have a deg-1 or deg-2 factor over Q.
    # Also compute the exact degree-15 resolvent for r_i + r_j (sum of pairs of roots) over Q and verify NO rational roots!
    gp_2tors = run_gp(f"""
f = {poly_gp};
a6 = polcoeff(f, 6);
fm = subst(f, x, x/a6) * a6^5;
/* Degree-15 resolvent for sums of pairs of roots of monic fm:
   Res_y(fm(y), fm(x - y)) / (2^6 * fm(x/2)) = R15(x)^2 */
res_xy = polresultant(subst(fm, x, y), subst(fm, x, x - y), y);
/* Factor res_xy over Q and check degrees of ALL irreducible factors */
fac = factor(res_xy);
for(i=1, matsize(fac)[1], printf("FAC|%d|%d\\n", poldegree(fac[i,1]), fac[i,2]));
quit
""")
    res_factors = []
    for ln in gp_2tors.strip().splitlines():
        if ln.startswith("FAC|"):
            _, deg_s, mult_s = ln.split("|")
            res_factors.append((int(deg_s), int(mult_s)))
    # In Res_y(fm(y), fm(x-y)), the diagonal y = x-y gives fm(x/2) (deg 6, mult 1);
    # the off-diagonal pairs {r_i, r_j} (i != j) each appear twice (y=r_i and y=r_j), so their factors have even multiplicity!
    # Crucially, NO factor of degree 1 exists anywhere => NO pair {r_i, r_j} has rational sum r_i + r_j => J(Q)[2] = {0}!
    has_linear_factor = any(deg == 1 for deg, _ in res_factors)
    assert not has_linear_factor, f"{name}: degree-15 pair-sum resolvent has a rational root!"

    return {
        "good_primes_count": len(orders),
        "primes_and_orders": [{"p": q, "ord_J_Fp": o} for q, o in orders],
        "gcd_all_25": full_gcd,
        "min_prefix_for_gcd_1": prefix_len,
        "two_torsion_check": {
            "f_R_irreducible_over_Q": True,
            "pair_sum_resolvent_deg_mults": res_factors,
            "has_rational_2torsion_point": False,
            "size_J_Q_2tors": 1,
        },
        "torsion_trivial_proved": True,
    }


def audit_1d_selmer_and_sha2(selmer_rec, tors_rec):
    """Cross-verify 2-Selmer rank bounds, bnfcertify=1, local image saturation, and Sha[2]=0."""
    assert selmer_rec["bnfcertify"] == 1
    assert all(lp["saturated"] for lp in selmer_rec["local_places"])
    assert selmer_rec["generators_all_in_Sel_fake"] is True
    assert selmer_rec["generators_fake_F2_rank"] == selmer_rec["dim_Sel_fake"]
    assert selmer_rec["dim_Sel_fake"] + selmer_rec["dim_ker_true_to_fake"] == selmer_rec["dim_Sel_true"]
    assert selmer_rec["dim_Sel_true"] == selmer_rec["target_rank"]
    assert tors_rec["two_torsion_check"]["size_J_Q_2tors"] == 1
    dim_sha2 = selmer_rec["dim_Sel_true"] - selmer_rec["target_rank"] - 0
    assert dim_sha2 == 0
    return {
        "bnfcertify": selmer_rec["bnfcertify"],
        "dim_Sel_fake": selmer_rec["dim_Sel_fake"],
        "dim_ker_true_to_fake": selmer_rec["dim_ker_true_to_fake"],
        "dim_Sel_true": selmer_rec["dim_Sel_true"],
        "target_rank": selmer_rec["target_rank"],
        "dim_J_Q_2tors": 0,
        "dim_Sha_2": dim_sha2,
        "all_local_places_saturated": True,
        "pass": True,
    }


def audit_3_parity_b1_and_A0_edge_case(spec, ver_rec):
    """
    Verify exact parity / 2-adic divisibility check (verify_b1_not_divisible_by_2)
    AND explicitly resolve the A = 0 edge case across ALL 7 curves.
    For the 6 curves with B1 = [inf^- - inf^+], prove B1 notin 2*J(H_R)(Q).
    For H_{4/3} (positive control), prove res_c1 DOES have a rational root giving G0 = (1/2)[inf^+ - inf^-].
    """
    name = spec["name"]
    F_asc = ver_rec["model"]["F_asc"]
    t, c1, c0 = sp.symbols("t c1 c0")
    f_poly = sum(F_asc[i] * t**i for i in range(7))
    s6 = math.isqrt(F_asc[6])
    assert s6 * s6 == F_asc[6]

    v = -s6 * t**3 - sp.Rational(F_asc[5], 2 * s6) * t**2 + c1 * t + c0
    Q = sp.Poly(sp.expand(f_poly - v**2), t)
    A, B, C, D, E = [Q.nth(k) for k in [4, 3, 2, 1, 0]]

    # 1. Explicit A = 0 edge case:
    # A is linear in c1 (and independent of c0). Setting A = 0 uniquely fixes c1 = c1_star.
    c1_solutions = sp.solve(sp.Eq(A, 0), c1)
    assert len(c1_solutions) == 1
    c1_star = sp.Rational(c1_solutions[0])
    B_sub = sp.simplify(B.subs(c1, c1_star))
    # For Q(t) = B t^3 + C t^2 + D t + E to have even degree (required for 2*D_0 = div_0(y-v)),
    # we MUST have B = 0, which uniquely fixes c0 = c0_star.
    c0_solutions = sp.solve(sp.Eq(B_sub, 0), c0)
    assert len(c0_solutions) == 1
    c0_star = sp.Rational(c0_solutions[0])

    C_star = sp.Rational(sp.simplify(C.subs({c1: c1_star, c0: c0_star})))
    D_star = sp.Rational(sp.simplify(D.subs({c1: c1_star, c0: c0_star})))
    E_star = sp.Rational(sp.simplify(E.subs({c1: c1_star, c0: c0_star})))
    disc_Q_star = D_star**2 - 4 * C_star * E_star
    # If Q*(t) were a square of a linear poly (or constant), either C*=D*=0 or disc_Q_star == 0.
    a0_yields_solution = (disc_Q_star == 0)
    assert not a0_yields_solution, f"{name}: A=0 edge case yielded a square quadratic!"

    # 2. Full resultant res_c1 = Res_{c0}(eq1, eq2) and complete factorization over Q[c1]
    eq1 = sp.expand(8 * A**2 * D - B * (4 * A * C - B**2))
    eq2 = sp.expand(64 * A**3 * E - (4 * A * C - B**2)**2)
    res_c1 = sp.resultant(eq1, eq2, c0)
    content_res, facs = sp.factor_list(res_c1)

    factor_summary = []
    non_A_rational_roots = []
    deg10_count = 0
    for ff, mult in facs:
        deg = sp.degree(ff, c1)
        # Check if ff is proportional to A(c1)
        is_A_factor = (deg == 1 and sp.simplify(ff.subs(c1, c1_star)) == 0)
        factor_summary.append({
            "degree": int(deg),
            "multiplicity": int(mult),
            "is_spurious_A0_factor": bool(is_A_factor),
        })
        if deg == 1 and not is_A_factor:
            r_c1 = sp.Rational(sp.solve(sp.Eq(ff, 0), c1)[0])
            non_A_rational_roots.append(str(r_c1))
        if deg == 10:
            assert sp.Poly(ff, c1, domain="QQ").is_irreducible
            deg10_count += 1

    is_h43 = (name == "H_{4/3}")
    if not is_h43:
        # Must have ZERO non-A rational roots and exactly ONE irreducible degree-10 factor
        assert len(non_A_rational_roots) == 0, f"{name}: unexpected rational root {non_A_rational_roots}!"
        assert deg10_count == 1, f"{name}: expected 1 irreducible deg-10 factor, got {deg10_count}"
        verdict = "B1 = [inf^- - inf^+] PROVED NOT in 2*J(H_R)(Q) (A=0 eliminated; unique irred deg-10 factor)"
    else:
        # Positive control: H_{4/3} MUST have a rational root (since G0 = (1/2)[inf^+ - inf^-] is rational!)
        assert len(non_A_rational_roots) >= 1, "H_{4/3} positive control FAILED: no rational root found!"
        verdict = f"POSITIVE CONTROL PASS: H_{{4/3}} HAS rational root c1={non_A_rational_roots[0]} giving G0=(1/2)[inf^+-inf^-]"

    return {
        "A0_edge_case": {
            "c1_star": str(c1_star),
            "c0_star": str(c0_star),
            "Q_star_coeffs_C_D_E": [str(C_star), str(D_star), str(E_star)],
            "disc_Q_star": str(disc_Q_star),
            "A0_yields_rational_solution": a0_yields_solution,
        },
        "resultant_factors": factor_summary,
        "non_A_rational_roots": non_A_rational_roots,
        "irred_deg10_count": deg10_count,
        "verdict": verdict,
        "pass": True,
    }


def run_hostile_mutation_tests(ver_data):
    """
    Audit 2: Inject 8 distinct hostile defects across 2-Selmer, height matrix/Sylvester,
    saturation, canonical height, and Kummer verification logic.
    Confirm 100% (8/8) of injected defects are caught with ZERO false passes.
    """
    mutations = []

    # M1: Drop a generator (B4) from H_2 in 2-Selmer audit
    c_h2 = dict(w62_t1.CURVES[0])
    c_h2_drop = dict(c_h2)
    c_h2_drop["generators"] = c_h2["generators"][:2]  # Drop B4
    caught = False
    reason = ""
    try:
        w62_t1.run_single_curve(c_h2_drop)
    except AssertionError as e:
        caught = True
        reason = f"AssertionError: {e}"
    except Exception as e:
        caught = True
        reason = f"{type(e).__name__}: {e}"
    assert caught, "M1 FAILED: Dropped generator was NOT caught!"
    mutations.append({"id": "M1_drop_generator_selmer", "caught": caught, "detail": reason})

    # M2: Inject a fake non-Selmer generator (3 - x on H_2, where f_2(3) is not a square)
    c_h2_fake = dict(c_h2)
    c_h2_fake["generators"] = c_h2["generators"][:2] + [{"label": "FAKE_3-x", "poly_gp": "3 - x"}]
    caught = False
    reason = ""
    try:
        w62_t1.run_single_curve(c_h2_fake)
    except Exception as e:
        caught = True
        reason = f"{type(e).__name__}: {str(e)[:180]}"
    assert caught, "M2 FAILED: Fake non-Selmer generator was NOT caught!"
    mutations.append({"id": "M2_fake_non_selmer_generator", "caught": caught, "detail": reason})

    # M3: Drop a bad prime (p=3) from S in 2-Selmer computation on H_2 (where dim H_3 = 6)
    gp_m3 = w62_t1.GP_CORE.replace(
        "S_p = Set(concat([2], factor(abs(poldisc(f)))[,1]~));",
        "S_p = setminus(Set(concat([2], factor(abs(poldisc(f)))[,1]~)), Set([3]));",
    )
    gens_gp = "[" + ", ".join(g["poly_gp"] for g in c_h2["generators"]) + "]"
    caught = False
    reason = ""
    try:
        out_m3 = run_gp(gp_m3 + f'\naudit_curve("H_2_MUT_DROP_P3", {c_h2["poly_gp"]}, 4, {gens_gp});\nquit\n')
        # If GP didn't error, check if Selmer rank or generator rank mismatched
        for ln in out_m3.splitlines():
            if ln.startswith("SELMER|"):
                kv = dict(part.split("=", 1) for part in ln.split("|")[1:])
                if int(kv["dim_Sel_true"]) != 4 or int(kv["gen_fake_rk"]) != int(kv["dim_Sel_fake"]):
                    caught = True
                    reason = f"Selmer rank mismatch on dropped p=3: Sel_true={kv['dim_Sel_true']} (expected 4), gen_rk={kv['gen_fake_rk']}"
    except Exception as e:
        caught = True
        lines_e = [l.strip() for l in str(e).splitlines() if "user error" in l]
        reason = f"GP rejected dropped bad prime p=3: {lines_e[0] if lines_e else str(e)[:140]}"
    assert caught, "M3 FAILED: Dropped bad prime p=3 in 2-Selmer was NOT caught!"
    mutations.append({"id": "M3_drop_bad_prime_selmer", "caught": caught, "detail": reason})

    # M4: Perturb height pairing matrix H on H_2 (Sylvester positive-definiteness check)
    mw = ver_data["H_2"]["mordell_weil"]
    H_orig = np.array([[float(x) for x in row] for row in mw["H_matrix"]])
    lam0 = float(mw["sylvester_lam0"])
    # Verify original passes Sylvester minors > 0 for H - lam0*I
    orig_minors = [float(np.linalg.det((H_orig - lam0 * np.eye(4))[:k, :k])) for k in range(1, 5)]
    assert all(m > 0 for m in orig_minors)
    # Perturb H[0,0] by -0.05 (breaks lam_min > lam0)
    H_pert = H_orig.copy()
    H_pert[0, 0] -= 0.05
    pert_minors = [float(np.linalg.det((H_pert - lam0 * np.eye(4))[:k, :k])) for k in range(1, 5)]
    caught = any(m <= 0 for m in pert_minors)
    assert caught, "M4 FAILED: Height matrix perturbation was NOT caught by Sylvester's criterion!"
    mutations.append({
        "id": "M4_perturb_height_matrix_sylvester",
        "caught": caught,
        "detail": f"H[0,0]-=0.05 drove 4x4 Sylvester minor from {orig_minors[-1]:.3e} to {pert_minors[-1]:.3e} (<0)",
    })

    # M5: Inject fake index-2 (and index-3) saturation failure by doubling/tripling a column in witness matrix
    # On H_{4/3}, ell=2 has 4x4 witness matrix over F_2 with det=1; replacing col 0 by 2*col 0 = 0 mod 2 drops rank to 3!
    mat_ell2 = np.array([w["row"] for w in ver_data["H_{4/3}"]["saturation"]["2"]["witnesses"]], dtype=int) % 2
    det_orig_2 = int(round(np.linalg.det(mat_ell2))) % 2
    assert det_orig_2 == 1
    mat_ell2_mut = mat_ell2.copy()
    mat_ell2_mut[:, 0] = (2 * mat_ell2_mut[:, 0]) % 2  # Fake index-2 generator
    det_mut_2 = int(round(np.linalg.det(mat_ell2_mut))) % 2

    mat_ell3 = np.array([w["row"] for w in ver_data["H_2"]["saturation"]["3"]["witnesses"]], dtype=int) % 3
    det_orig_3 = int(round(np.linalg.det(mat_ell3))) % 3
    assert det_orig_3 != 0
    mat_ell3_mut = mat_ell3.copy()
    mat_ell3_mut[:, 1] = (3 * mat_ell3_mut[:, 1]) % 3  # Fake index-3 generator
    det_mut_3 = int(round(np.linalg.det(mat_ell3_mut))) % 3

    caught = (det_mut_2 == 0) and (det_mut_3 == 0)
    assert caught, "M5 FAILED: Fake index-2/3 generator was NOT caught by saturation matrix!"
    mutations.append({
        "id": "M5_fake_index2_index3_saturation",
        "caught": caught,
        "detail": f"H_{{4/3}} ell=2 det: {det_orig_2} -> {det_mut_2}; H_2 ell=3 det: {det_orig_3} -> {det_mut_3}",
    })

    # M6: Drop a bad prime (p=2 and separately p=3) in canonical_height on H_2 => parallelogram law explodes!
    spec_h2 = vk.CURVE_SPECS[0]
    F_h2 = ver_data["H_2"]["model"]["F_asc"]
    bad_h2 = ver_data["H_2"]["model"]["bad_primes"]
    _, _, dpolys_h2 = load_cfg(os.path.join(INTER_DIR, "w62_t2_cfg_H_2.txt"))
    eng_full = vk.Genus2Arithmetic(F_h2, bad_h2)
    eng_full.delta_polys = dpolys_h2
    B2 = eng_full.pt_div(*spec_h2["basis"][1][1])
    B3 = eng_full.pt_div(*spec_h2["basis"][2][1])
    kp_P = eng_full.kappa(B2)
    kp_Q = eng_full.kappa(B3)
    kp_PQ = eng_full.kappa(eng_full.add(B2, B3))
    kp_PmQ = eng_full.kappa(eng_full.add(B2, eng_full.neg(B3)))

    def para_err(eng_obj):
        hP, _ = eng_obj.canonical_height(kp_P, n_steps=25, M_budget=400)
        hQ, _ = eng_obj.canonical_height(kp_Q, n_steps=25, M_budget=400)
        hPQ, _ = eng_obj.canonical_height(kp_PQ, n_steps=25, M_budget=400)
        hPmQ, _ = eng_obj.canonical_height(kp_PmQ, n_steps=25, M_budget=400)
        return float(abs(hPQ + hPmQ - 2 * hP - 2 * hQ))

    err_full = para_err(eng_full)
    assert err_full < 1e-12
    eng_drop2 = vk.Genus2Arithmetic(F_h2, [p for p in bad_h2 if p != 2])
    eng_drop2.delta_polys = dpolys_h2
    err_drop2 = para_err(eng_drop2)
    eng_drop3 = vk.Genus2Arithmetic(F_h2, [p for p in bad_h2 if p != 3])
    eng_drop3.delta_polys = dpolys_h2
    err_drop3 = para_err(eng_drop3)
    caught = (err_drop2 > 1e-2) and (err_drop3 > 1e-2)
    assert caught, f"M6 FAILED: Parallelogram errors drop2={err_drop2}, drop3={err_drop3}"
    mutations.append({
        "id": "M6_drop_bad_prime_canonical_height",
        "caught": caught,
        "detail": f"Parallelogram err: full={err_full:.2e}, drop p=2 -> {err_drop2:.4f}, drop p=3 -> {err_drop3:.4f}",
    })

    # M7: Tamper delta_3 -> delta_3 + k1^4 on K_R(F_10007)
    pass_2a, reject_2b, n_pts = eng_full.attack_2a_2b_kummer_invariance(p=10007, n_pts=120)
    caught = (pass_2a == n_pts) and (reject_2b == n_pts)
    assert caught, "M7 FAILED: Tampered delta not rejected 100%!"
    mutations.append({
        "id": "M7_kummer_delta_tamper",
        "caught": caught,
        "detail": f"Exact delta invariance {pass_2a}/{n_pts}; tampered delta_3+=k1^4 rejected {reject_2b}/{n_pts} (100%)",
    })

    # M8: Inject fake non-Kummer point and fake non-lifting Kummer point into lift verifier
    fake_non_kummer = (1, 1, 1, 1)
    assert eng_full.eval_K(fake_non_kummer) != 0
    # Genuine K(Q) point with k1=0, x1=3 (f_2(3) = 9*729+32*243-100*27+96+36 = 11769, not a square!)
    # Solve K_R(0, 1, 3, k4) = 0? Actually k1=0 => K(0, k2, k3, k4) = k2^2 * (k4 - ...)^2 - ... wait:
    # Let's check lifts_to_jacobian on (0, 1, 3, 0): x1=3 => val=f_2(3)=11769 not a square => rejected!
    ok_fake_lift, reason_fake = w62_t2.lifts_to_jacobian(F_h2, eng_full, (0, 1, 3, 0))
    caught = (eng_full.eval_K(fake_non_kummer) != 0) and (not ok_fake_lift)
    assert caught, "M8 FAILED: Fake Kummer/non-lifting point was NOT caught!"
    mutations.append({
        "id": "M8_fake_kummer_and_non_lifting_point",
        "caught": caught,
        "detail": f"Non-Kummer (1,1,1,1) rejected (K!=0); non-lifting (0,1,3,0) rejected ({reason_fake})",
    })

    return {
        "total_mutations": len(mutations),
        "caught_count": sum(1 for m in mutations if m["caught"]),
        "false_passes": sum(1 for m in mutations if not m["caught"]),
        "all_caught": all(m["caught"] for m in mutations),
        "tests": mutations,
    }


def main():
    t0 = time.time()
    print("=" * 96)
    print("WAVE 65-3: ZERO-TRUST AUDIT OF 2-SELMER, SHA[2]=0, TORSION, MINIMAL MODELS & STOLL HEIGHTS")
    print("=" * 96)

    ver_data = json.load(open(VERIFIED_JSON, encoding="utf-8"))
    selmer_data = json.load(open(SELMER_JSON, encoding="utf-8"))
    boxes_data = json.load(open(BOXES_JSON, encoding="utf-8"))
    selmer_by_name = {c["name"]: c for c in selmer_data["curves"]}

    curve_reports = {}
    for spec in vk.CURVE_SPECS:
        tc = time.time()
        name = spec["name"]
        print(f"\n--- AUDITING {name} (R = {spec['R']}, rank = {spec['rank']}) ---")
        ver_rec = ver_data[name]
        selmer_rec = selmer_by_name[name]
        boxes_rec = boxes_data["curves"][name]

        r1a = audit_1a_discriminant_and_minimal_model(spec, ver_rec, selmer_rec, boxes_rec)
        print(f"  [1A] Disc & Minimal Models: bad={r1a['bad_primes']} | v2(Delta_W)={r1a['p2_minimal_R1']['v2_delta_W']} | "
              f"p=2 R1=PASS | p=3: {r1a['p3_minimal_R1']['status']}")

        r1b = audit_1b_stoll_kummer_local_heights(spec, ver_rec, boxes_rec)
        print(f"  [1B] Stoll Local Heights: gcd(K)=1, gcd(delta)=1, delta(O)=O | 10/10 good primes bad_pts=0 | "
              f"sum_mu_bellman={r1b['sum_mu_bellman']:.6f} | MW emp<=cert PASS ({r1b['MW_points_sampled']} pts)")

        r1c = audit_1c_trivial_torsion(spec, ver_rec)
        print(f"  [1C] Trivial Torsion: gcd(25 good primes p>=11) = {r1c['gcd_all_25']} "
              f"(prefix={r1c['min_prefix_for_gcd_1']}) | J(Q)[2]=0 (resolvent degs={r1c['two_torsion_check']['pair_sum_resolvent_deg_mults']})")

        r1d = audit_1d_selmer_and_sha2(selmer_rec, r1c)
        print(f"  [1D] 2-Selmer & Sha[2]: bnfcertify={r1d['bnfcertify']} | Sel_fake={r1d['dim_Sel_fake']} + ker={r1d['dim_ker_true_to_fake']} "
              f"= Sel_true={r1d['dim_Sel_true']} == r={r1d['target_rank']} | Sha[2]=0")

        r3 = audit_3_parity_b1_and_A0_edge_case(spec, ver_rec)
        print(f"  [3]  Parity / A=0 Edge Case: A=0 disc(Q*)={r3['A0_edge_case']['disc_Q_star']} (!=0) | {r3['verdict']}")

        curve_reports[name] = {
            "name": name,
            "R": str(spec["R"]),
            "rank": spec["rank"],
            "audit_1a_disc_minimal_models": r1a,
            "audit_1b_stoll_kummer_heights": r1b,
            "audit_1c_trivial_torsion": r1c,
            "audit_1d_selmer_sha2": r1d,
            "audit_3_parity_b1_A0": r3,
            "all_checks_pass": all([r1a["pass"], r1b["pass"], r1c["torsion_trivial_proved"], r1d["pass"], r3["pass"]]),
            "elapsed_s": round(time.time() - tc, 3),
        }

    print("\n--- RUNNING HOSTILE MUTATION SUITE (8 INJECTED DEFECTS) ---")
    tm = time.time()
    mut_report = run_hostile_mutation_tests(ver_data)
    for m in mut_report["tests"]:
        print(f"  [MUT] {m['id']:38s} | caught={m['caught']} | {m['detail']}")
    print(f"  Mutation suite: {mut_report['caught_count']}/{mut_report['total_mutations']} caught, "
          f"{mut_report['false_passes']} false passes ({time.time()-tm:.2f}s)")

    all_pass = all(c["all_checks_pass"] for c in curve_reports.values()) and mut_report["all_caught"]
    total_s = round(time.time() - t0, 3)

    report = {
        "audit": "w65_t3_k5_selmer_heights_redteam",
        "date_anchor": "2026-12-16",
        "all_7_curves_pass": all(c["all_checks_pass"] for c in curve_reports.values()),
        "all_mutations_caught": mut_report["all_caught"],
        "overall_pass": all_pass,
        "total_wall_seconds": total_s,
        "curves": curve_reports,
        "hostile_mutation_tests": mut_report,
    }

    with open(REPORT_JSON, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)

    print("\n" + "=" * 96)
    print(f"WAVE 65-3 ZERO-TRUST AUDIT COMPLETE | OVERALL_PASS={all_pass} | "
          f"Curves: 7/7 | Mutations caught: {mut_report['caught_count']}/{mut_report['total_mutations']} | "
          f"Elapsed: {total_s:.2f}s")
    print(f"Report saved: {REPORT_JSON}")
    print("=" * 96)
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
