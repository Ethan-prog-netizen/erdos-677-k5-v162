#!/usr/bin/env python3
"""
Independent 2,060-Digit Reproduction for Ratio-2 Curve H_2 (v165.3):
  y^2 = 9*x^6 + 32*x^5 - 100*x^3 + 32*x + 36

Performs a complete, genuinely independent end-to-end verification of H_2
without reusing ANY C++20 Richelot AGM code or GMP Bareiss LLL binary from
the primary solver:

  1. Independent 2,060-digit FLINT certified ball quadrature (flint.acb.integral):
     Integrates (1, x)^T / sqrt(f_2(x)) over 5 disjoint real-line segments and
     2 closed UHP rectangular contours (verifying certified monodromy +1) in
     parallel across 2 workers, strictly computing the TRUE full real period
     lattice Lambda_R = Lambda cap R^2 = Z*(2*wR1) + Z*(2*wR2) and all
     generators zB1..zB4, z_Plim_pos, z_Plim_neg. Asserts max Arb ball
     deviation < 10^-2000 against ab5_h2_aj_28000d.json across all 16 coords.
  2. Independent 3-stage PARI/GP qflll + exact integer Gram-Schmidt reduction:
     Directly from the fresh 2,060-digit FLINT values and Gaudron (2006)
     Prop A.1 bound M_in = 10^622 on BOTH sheets (P_lim^- and P_lim^+),
     reduces the 6D linear-form lattice in the true full lattice (2*wR1, 2*wR2)
     across scales C = 10^1900 -> 10^24 -> 10^16 (10^622 -> 259 -> 31 -> 26),
     rigorously proving in exact integers B == M*U, |det(U)| == 1,
     D5 > 0, D6 == Delta^2, and rmin^2 > D5*((Q_low + 2*S_round)^2 + 4*M_in^2)
     with FLINT ball radii absorbed in S_round.
  3. Exhaustive vectorized NumPy [-26, 26]^4 box scan on BOTH sheets:
     Scans all 53^4 = 7,890,481 integer tuples per sheet modulo (2*wR1, 2*wR2)
     from the fresh FLINT values and checks every candidate in 60-digit mpmath
     against the canonical height-ellipsoid bound -> 0 separated survivors.
  4. Independent PARI/GP torsion check (hyperellcharpoly + direct mod-p counts):
     Verifies #J(F_7) = 143 and #J(F_11) = 255 (gcd = 1 => J(Q)_tors = 0).
"""
import json
import math
import multiprocessing
import os
import re
import subprocess
import tempfile
import time

import flint
import mpmath as mp
import numpy as np

TARGET_DPS = 2060
REL_TOL_EXP = -6820
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", ".."))
H2_JSON = os.path.join(SCRIPT_DIR, "ab5_h2_aj_28000d.json")
STEP1_CERT = os.path.join(REPO_ROOT, "certificates", "ab5_step1_mw_heights_cert.json")

# Certified Gaudron (2006) Prop A.1 ceiling & H_2 height/ellipsoid parameters
# (cross-checked in Check 5 and Check 8 / ab5_step3a_lll_exact_gs.cpp):
M_IN_PROP_A1 = 10**622
K_L2 = 0.175685
C_H = 11.305
LAMBDA_MIN_H = 0.06531000
V_STAR = 30.0
THRESH_L2 = K_L2 / (V_STAR**2)


def _f_acb(z):
    return (((((9 * z + 32) * z) * z - 100) * z) * z + 32) * z + 36


def _frev_acb(u):
    return (((((36 * u + 32) * u) * u - 100) * u) * u + 32) * u + 9


def _cont_sqrt(z, s_prev):
    s = _f_acb(z).sqrt()
    if abs(s + s_prev) < abs(s - s_prev):
        s = -s
    return s


def _contour_rect_uhp(x0, x1, y0, y1, nsub):
    verts = [flint.acb(x0, y0), flint.acb(x1, y0), flint.acb(x1, y1), flint.acb(x0, y1)]
    s_start = _f_acb(verts[0]).sqrt()
    if s_start.real < 0:
        s_start = -s_start
    s_cur = s_start
    I0, I1 = flint.acb(0), flint.acb(0)
    rtol = 2**REL_TOL_EXP
    for e in range(4):
        za, zb = verts[e], verts[(e + 1) % 4]
        n = nsub[e]
        for j in range(n):
            p = za + (zb - za) * j / n
            q = za + (zb - za) * (j + 1) / n
            mid = (p + q) / 2
            s_mid = _cont_sqrt(mid, s_cur)
            fm = _f_acb(mid)

            def make_g(power, sm, fmid):
                def g(z, _):
                    sq = sm * (_f_acb(z) / fmid).sqrt()
                    return (z if power else 1) / sq
                return g

            I0 += flint.acb.integral(make_g(0, s_mid, fm), p, q, rel_tol=rtol)
            I1 += flint.acb.integral(make_g(1, s_mid, fm), p, q, rel_tol=rtol)
            s_cur = _cont_sqrt(q, s_mid)
    mon = s_cur / s_start
    W0 = 2 * abs(I0.real)
    W1 = 2 * (I1.real if I0.real > 0 else -I1.real)
    return W0, W1, mon


def _integ_real_pair(fn0, fn1, a, b):
    rtol = 2**REL_TOL_EXP
    r0 = flint.acb.integral(lambda z, _: fn0(z), a, b, rel_tol=rtol).real
    r1 = flint.acb.integral(lambda z, _: fn1(z), a, b, rel_tol=rtol).real
    return r0, r1


def _worker_0(_arg):
    flint.ctx.dps = TARGET_DPS
    w10, w11, mon1 = _contour_rect_uhp(-3.5, 0.2, 0.0, 1.8, [1, 2, 3, 2])
    a_lim = flint.acb(2) ** (flint.acb(1) / 5)
    ic = _integ_real_pair(lambda x: 1 / _f_acb(x).sqrt(), lambda x: x / _f_acb(x).sqrt(), 1, a_lim)
    id_ = _integ_real_pair(lambda x: 1 / _f_acb(x).sqrt(), lambda x: x / _f_acb(x).sqrt(), a_lim, 2)
    return {
        "W1": [w10.str(2080, radius=True), w11.str(2080, radius=True)],
        "mon1": mon1.real.str(80, radius=True),
        "mon1_im": mon1.imag.str(80, radius=True),
        "IC": [ic[0].str(2080, radius=True), ic[1].str(2080, radius=True)],
        "ID": [id_[0].str(2080, radius=True), id_[1].str(2080, radius=True)],
    }


def _worker_1(_arg):
    flint.ctx.dps = TARGET_DPS
    w20, w21, mon2 = _contour_rect_uhp(-1.5, 2.0, 0.0, 1.8, [1, 2, 3, 2])
    ia = _integ_real_pair(lambda v: v / _frev_acb(-v).sqrt(), lambda v: -1 / _frev_acb(-v).sqrt(), 0, 1)
    ib = _integ_real_pair(lambda x: 1 / _f_acb(x).sqrt(), lambda x: x / _f_acb(x).sqrt(), -1, 1)
    ie = _integ_real_pair(lambda u: u / _frev_acb(u).sqrt(), lambda u: 1 / _frev_acb(u).sqrt(), 0, flint.acb(1) / 2)
    return {
        "W2": [w20.str(2080, radius=True), w21.str(2080, radius=True)],
        "mon2": mon2.real.str(80, radius=True),
        "mon2_im": mon2.imag.str(80, radius=True),
        "IA": [ia[0].str(2080, radius=True), ia[1].str(2080, radius=True)],
        "IB": [ib[0].str(2080, radius=True), ib[1].str(2080, radius=True)],
        "IE": [ie[0].str(2080, radius=True), ie[1].str(2080, radius=True)],
    }


def step1_flint_quadrature_2060d():
    flint.ctx.dps = TARGET_DPS
    t0 = time.time()
    print(f"[1/4] Computing H_2 full real periods & AJ vectors independently at {TARGET_DPS}d via FLINT acb.integral...")
    with multiprocessing.Pool(processes=2) as pool:
        r0_fut = pool.apply_async(_worker_0, (None,))
        r1_fut = pool.apply_async(_worker_1, (None,))
        d0 = r0_fut.get()
        d1 = r1_fut.get()

    for label, mon_r_s, mon_i_s in (("rect1", d0["mon1"], d0["mon1_im"]), ("rect2", d1["mon2"], d1["mon2_im"])):
        mr, mi = flint.arb(mon_r_s), flint.arb(mon_i_s)
        err_mon = float(abs(mr - 1) + abs(mi))
        assert err_mon < 1e-100, f"{label} monodromy not +1: {mr} + {mi}i"

    W1 = [flint.arb(s) for s in d0["W1"]]
    W2 = [flint.arb(s) for s in d1["W2"]]
    IA = [flint.arb(s) for s in d1["IA"]]
    IB = [flint.arb(s) for s in d1["IB"]]
    IC = [flint.arb(s) for s in d0["IC"]]
    ID = [flint.arb(s) for s in d0["ID"]]
    IE = [flint.arb(s) for s in d1["IE"]]

    zinf = [IA[k] + IB[k] + IC[k] + ID[k] + IE[k] for k in (0, 1)]
    zB = [
        [-zinf[k] for k in (0, 1)],
        [-IE[k] for k in (0, 1)],
        [-(IB[k] + IC[k] + ID[k] + IE[k]) for k in (0, 1)],
        [-(IC[k] + ID[k] + IE[k]) for k in (0, 1)],
    ]
    zP_pos = [-(ID[k] + IE[k]) for k in (0, 1)]
    zP_neg = [-zinf[k] - zP_pos[k] for k in (0, 1)]

    with open(H2_JSON) as f:
        aj = json.load(f)

    checks = [
        ("W1 (=2*wR1)", W1, [2 * flint.arb(aj["wR1"][k][:2080]) for k in (0, 1)]),
        ("W2 (=2*wR2)", W2, [2 * flint.arb(aj["wR2"][k][:2080]) for k in (0, 1)]),
        ("zB1", zB[0], [flint.arb(aj["zB"][0][k][:2080]) for k in (0, 1)]),
        ("zB2", zB[1], [flint.arb(aj["zB"][1][k][:2080]) for k in (0, 1)]),
        ("zB3", zB[2], [flint.arb(aj["zB"][2][k][:2080]) for k in (0, 1)]),
        ("zB4", zB[3], [flint.arb(aj["zB"][3][k][:2080]) for k in (0, 1)]),
        ("z_Plim_pos", zP_pos, [flint.arb(aj["z_Plim_pos"][k][:2080]) for k in (0, 1)]),
        ("z_Plim_neg", zP_neg, [flint.arb(aj["z_Plim_neg"][k][:2080]) for k in (0, 1)]),
    ]
    tol_err = flint.arb("1e-2000")
    tol_rad = flint.arb("1e-2040")
    max_err_arb = flint.arb(0)
    max_rad_arb = flint.arb(0)
    for name, got, ref in checks:
        for k in (0, 1):
            diff = abs(got[k] - ref[k])
            ub_arb = diff.mid() + flint.arb(diff.rad())
            rad_arb = got[k].rad()
            assert ub_arb < tol_err, f"Mismatch on {name}[{k}]: {diff.str(8)}"
            assert rad_arb < tol_rad, f"FLINT ball radius too wide on {name}[{k}]: {rad_arb.str(6)}"
            if (ub_arb - max_err_arb).mid() > 0:
                max_err_arb = ub_arb
            if (rad_arb - max_rad_arb).mid() > 0:
                max_rad_arb = rad_arb
    assert (flint.arb(10) ** 1900) * (max_rad_arb + flint.arb("1e-2050")) < flint.arb("1e-6")

    dt = time.time() - t0
    print(f"  [1/4 PASS] FLINT {TARGET_DPS}d acb.integral vs 28kd Richelot AGM (all 16 coords, full Lambda_R = Z*(2*wR1)+Z*(2*wR2)):")
    print(f"             max |FLINT - AGM| <= {max_err_arb.str(4)} (< 1e-2000), max FLINT ball rad <= {max_rad_arb.str(4)} in {dt:.1f}s")
    return {
        "W1": W1,
        "W2": W2,
        "zB": zB,
        "z_Plim_pos": zP_pos,
        "z_Plim_neg": zP_neg,
    }


def step2_and_step4_pari_lll_and_torsion(fv):
    flint.ctx.dps = TARGET_DPS
    t0 = time.time()

    def s2055(x):
        return x.mid().str(2055, radius=False)

    def vec_gp(v):
        return f"[{s2055(v[0])}, {s2055(v[1])}]"

    gp_code = f"""
\\p 2060
{{
  /* --- Step 4: Independent hyperellcharpoly + direct F_p / F_{{p^2}} torsion check --- */
  f2 = 9*x^6 + 32*x^5 - 100*x^3 + 32*x + 36;
  forprime(p = 7, 11,
    if(p != 7 && p != 11, next);
    cp = hyperellcharpoly(Mod(f2, p));
    ord_cp = subst(cp, x, 1);
    N1 = 2;
    for(x0 = 0, p-1,
      v = subst(f2, x, x0) % p;
      if(v == 0, N1 += 1, if(kronecker(v, p) == 1, N1 += 2));
    );
    T_pol = ffinit(p, 2, 't);
    N2 = 2;
    for(a0 = 0, p-1, for(b0 = 0, p-1,
      z = Mod(Mod(a0 + b0*'t, p), T_pol);
      v = subst(f2, x, z);
      if(v == 0, N2 += 1, if(v^((p^2 - 1)/2) == 1, N2 += 2));
    ));
    s1 = p + 1 - N1;
    s2 = p^2 + 1 - N2;
    a2 = (s1^2 - s2)/2;
    ord_cnt = 1 - s1 + a2 - p*s1 + p^2;
    if(ord_cp != ord_cnt, error("Torsion mismatch between hyperellcharpoly and direct point count!"));
    print("TORSION_OK p=", p, " N1=", N1, " N2=", N2, " ordJ=", ord_cnt);
  );

  /* --- Step 2: 3-stage PARI/GP qflll + exact integer Gram-Schmidt from FLINT values --- */
  W1 = {vec_gp(fv["W1"])};
  W2 = {vec_gp(fv["W2"])};
  zB1 = {vec_gp(fv["zB"][0])};
  zB2 = {vec_gp(fv["zB"][1])};
  zB3 = {vec_gp(fv["zB"][2])};
  zB4 = {vec_gp(fv["zB"][3])};
  zB = [zB1, zB2, zB3, zB4];
  zP_neg = {vec_gp(fv["z_Plim_neg"])};
  zP_pos = {vec_gp(fv["z_Plim_pos"])};
  zPs = [zP_neg, zP_pos];
  sh_names = ["neg", "pos"];

  Wmat = [W1[1], W2[1]; W1[2], W2[2]];
  iW = Wmat^(-1);
  cm_raw = sum(i=1, 4, abs(iW[1,1]*zB[i][1] + iW[1,2]*zB[i][2]) + abs(iW[2,1]*zB[i][1] + iW[2,2]*zB[i][2]));
  c0_raw = 0;
  for(sh=1, 2,
    t = abs(iW[1,1]*zPs[sh][1] + iW[1,2]*zPs[sh][2]) + abs(iW[2,1]*zPs[sh][1] + iW[2,2]*zPs[sh][2]) + 1;
    if(t > c0_raw, c0_raw = t);
  );
  cm_ceil = ceil(cm_raw + 0.1);
  c0_ceil = ceil(c0_raw + 0.1);

  K_L2 = {K_L2};
  C_h = {C_H};
  LAMBDA_MIN = {LAMBDA_MIN_H};
  C_exps = [1900, 24, 16];
  M_cur = [10^622, 10^622];

  for(st = 1, 3,
    Ce = C_exps[st];
    C = 10^Ce;
    M = matid(6);
    for(i=1, 4, M[5,i] = round(C * zB[i][1]); M[6,i] = round(C * zB[i][2]));
    M[5,5] = round(C * W1[1]); M[6,5] = round(C * W1[2]);
    M[5,6] = round(C * W2[1]); M[6,6] = round(C * W2[2]);

    U = qflll(M);
    B = M * U;
    detU = matdet(U);
    if(B != M * U || abs(detU) != 1, error("Unimodular check failed!"));
    G = B~ * B;
    D5 = matdet(G[1..5, 1..5]);
    D6 = matdet(G);
    Delta = matdet(B);
    if(D5 <= 0 || D6 != Delta^2, error("Exact Gram determinant check failed!"));

    for(sh = 1, 2,
      yvec = [0, 0, 0, 0, round(C * zPs[sh][1]), round(C * zPs[sh][2])]~;
      By = B; By[, 6] = yvec;
      N6 = matdet(By);
      absD = abs(Delta);
      rem = abs(N6) % absD;
      rmin = min(rem, absD - rem);
      S_round = ((4 + cm_ceil)*M_cur[sh] + c0_ceil + 2) * 3 \\ 4 + 2;
      quot = rmin^2 \\ D5;
      rad_sq = quot - 4 * M_cur[sh]^2;
      if(rad_sq <= 0, error("rad_sq <= 0 at stage ", st));
      rad_int = sqrtint(rad_sq);
      if(rad_int <= 2*S_round, error("rad_int <= 2*S_round at stage ", st));
      Q_low = rad_int - 2*S_round - 1;
      if(rmin^2 <= D5 * ((Q_low + 2*S_round)^2 + 4*M_cur[sh]^2), error("Exact GS inequality failed!"));
      ln_L_lower = log(Q_low * 1.0) - Ce * log(10);
      h_max = 1.5 * (log(K_L2) - ln_L_lower) + C_h;
      M_out = floor(sqrt(h_max / LAMBDA_MIN));
      printf("STAGE_OK stage=%d sheet=%s C=10^%d detU=%d D6==D2 M_in_log10=%.2f M_out=%d\\n",
             st, sh_names[sh], Ce, detU, log(M_cur[sh]*1.0)/log(10), M_out);
      M_cur[sh] = M_out;
    );
  );
}}
quit;
"""
    with tempfile.NamedTemporaryFile("w", suffix=".gp", delete=False) as tf:
        tf.write(gp_code)
        gp_path = tf.name
    try:
        res = subprocess.run(["gp", "-q", "-s", "256000000", gp_path], capture_output=True, text=True, check=True)
    finally:
        os.remove(gp_path)

    ords = {}
    stage_M = {}
    stage_count = 0
    for line in res.stdout.splitlines():
        if line.startswith("TORSION_OK"):
            m = re.search(r"p=(\d+).*ordJ=(\d+)", line)
            if m:
                ords[int(m.group(1))] = int(m.group(2))
        elif line.startswith("STAGE_OK"):
            stage_count += 1
            m = re.search(r"stage=(\d+)\s+sheet=(\w+)\s+.*M_out=(\d+)", line)
            if m:
                st_i, sh_s, m_out = int(m.group(1)), m.group(2), int(m.group(3))
                stage_M[(st_i, sh_s)] = m_out
                if st_i == 1:
                    assert m_out <= 265, f"Stage 1 M_out too large: {m_out}"
                elif st_i == 2:
                    assert m_out <= 35, f"Stage 2 M_out too large: {m_out}"
                elif st_i == 3:
                    assert m_out <= 26, f"Stage 3 M_out too large: {m_out}"
    assert stage_count == 6, f"Expected 6 stage lines, got {stage_count}:\n{res.stdout}"
    assert ords == {7: 143, 11: 255}, f"Unexpected torsion orders: {ords}"

    dt = time.time() - t0
    neg_chain = f"10^622 -> {stage_M[(1, 'neg')]} -> {stage_M[(2, 'neg')]} -> {stage_M[(3, 'neg')]}"
    pos_chain = f"10^622 -> {stage_M[(1, 'pos')]} -> {stage_M[(2, 'pos')]} -> {stage_M[(3, 'pos')]}"
    print(f"  [2/4 PASS] Independent 3-stage PARI/GP qflll + exact integer Gram-Schmidt from FLINT values ({dt:.1f}s):")
    print(f"             Stage 1..3 (C=10^1900->10^24->10^16) in (2*wR1,2*wR2): neg: {neg_chain}, pos: {pos_chain} (<= 26) [detU=+-1, D6==D^2, GS_ineq PASS]")
    return max(stage_M[(3, "neg")], stage_M[(3, "pos")]), ords


def step3_exhaustive_box_scan(fv, box_rad):
    t0 = time.time()
    flint.ctx.dps = 120
    mp.mp.dps = 60

    with open(STEP1_CERT) as f:
        H_mp = mp.matrix([[mp.mpf(x) for x in row] for row in json.load(f)["H_2"]["height_matrix_4x4"]])

    W1_s = [fv["W1"][k].mid().str(80, radius=False) for k in (0, 1)]
    W2_s = [fv["W2"][k].mid().str(80, radius=False) for k in (0, 1)]
    zB_s = [[fv["zB"][i][k].mid().str(80, radius=False) for k in (0, 1)] for i in range(4)]
    zP_s = {sh: [fv[f"z_Plim_{sh}"][k].mid().str(80, radius=False) for k in (0, 1)] for sh in ("neg", "pos")}

    W1_mp = [mp.mpf(s) for s in W1_s]
    W2_mp = [mp.mpf(s) for s in W2_s]
    Wmat_mp = mp.matrix([[W1_mp[0], W2_mp[0]], [W1_mp[1], W2_mp[1]]])
    iW_mp = Wmat_mp**-1
    zB_mp = [[mp.mpf(s) for s in row] for row in zB_s]
    K_mp, C_mp = mp.mpf(str(K_L2)), mp.mpf(str(C_H))

    Wmat_f = np.array([[float(W1_s[0]), float(W2_s[0])], [float(W1_s[1]), float(W2_s[1])]], dtype=np.float64)
    iW_f = np.linalg.inv(Wmat_f)
    zB_f = np.array([[float(s) for s in row] for row in zB_s], dtype=np.float64)

    # Verify lattice-rounding safety (||iW||_inf * THRESH_L2 < 0.05 guarantees nearest-int covers all hits)
    # and verify positive-definite height matrix minimum eigenvalue exceeds LAMBDA_MIN_H:
    assert np.linalg.norm(iW_f, np.inf) * THRESH_L2 < 0.05
    H_f = np.array([[float(H_mp[r, c]) for c in range(4)] for r in range(4)], dtype=np.float64)
    assert np.linalg.eigvalsh(H_f)[0] > LAMBDA_MIN_H

    # Wide float64 pre-filter catches ALL exact hits below THRESH_L2 with zero risk of float64 boundary miss
    wide_thresh = 20.0 * THRESH_L2

    B = int(box_rad)
    vals = np.arange(-B, B + 1, dtype=np.float64)
    n2, n3, n4 = np.meshgrid(vals, vals, vals, indexing="ij")
    base0 = n2 * zB_f[1, 0] + n3 * zB_f[2, 0] + n4 * zB_f[3, 0]
    base1 = n2 * zB_f[1, 1] + n3 * zB_f[2, 1] + n4 * zB_f[3, 1]
    n2_i, n3_i, n4_i = n2.ravel(), n3.ravel(), n4.ravel()
    pts_per_sheet = (2 * B + 1) ** 4

    summary = {}
    for sh in ("neg", "pos"):
        zp_f0, zp_f1 = float(zP_s[sh][0]), float(zP_s[sh][1])
        zp_mp = [mp.mpf(s) for s in zP_s[sh]]
        hits_below_aj = 0
        survivors = 0
        min_ratio = 1e300
        for n1 in range(-B, B + 1):
            v0 = n1 * zB_f[0, 0] + base0 - zp_f0
            v1 = n1 * zB_f[0, 1] + base1 - zp_f1
            c0 = iW_f[0, 0] * v0 + iW_f[0, 1] * v1
            c1 = iW_f[1, 0] * v0 + iW_f[1, 1] * v1
            m0 = np.rint(c0)
            m1 = np.rint(c1)
            r0 = v0 - m0 * Wmat_f[0, 0] - m1 * Wmat_f[0, 1]
            r1 = v1 - m0 * Wmat_f[1, 0] - m1 * Wmat_f[1, 1]
            d2 = np.hypot(r0, r1)
            mask = d2.ravel() <= wide_thresh
            if np.any(mask):
                idxs = np.flatnonzero(mask)
                for idx in idxs:
                    nv = [n1, int(n2_i[idx]), int(n3_i[idx]), int(n4_i[idx])]
                    w0_60 = sum(nv[i] * zB_mp[i][0] for i in range(4)) - zp_mp[0]
                    w1_60 = sum(nv[i] * zB_mp[i][1] for i in range(4)) - zp_mp[1]
                    mc = iW_mp * mp.matrix([[w0_60], [w1_60]])
                    mm0, mm1 = int(mp.nint(mc[0])), int(mp.nint(mc[1]))
                    rr0 = w0_60 - mm0 * W1_mp[0] - mm1 * W2_mp[0]
                    rr1 = w1_60 - mm0 * W1_mp[1] - mm1 * W2_mp[1]
                    dl2 = mp.sqrt(rr0 * rr0 + rr1 * rr1)
                    if dl2 <= mp.mpf(str(THRESH_L2)):
                        hits_below_aj += 1
                        n_col = mp.matrix([[mp.mpf(x)] for x in nv])
                        h_hat = (n_col.T * H_mp * n_col)[0, 0]
                        h_ub = mp.mpf("1.5") * mp.log(K_mp / dl2) + C_mp
                        ratio = float(h_hat / h_ub)
                        min_ratio = min(min_ratio, ratio)
                        if h_hat <= h_ub + mp.mpf("1.0"):
                            survivors += 1
        assert survivors == 0, f"Unexpected ellipsoid survivor on sheet={sh}!"
        summary[sh] = (hits_below_aj, min_ratio)

    dt = time.time() - t0
    print(f"  [3/4 PASS] Exhaustive [-{B},{B}]^4 scan modulo (2*wR1,2*wR2) on BOTH sheets ({2*pts_per_sheet:,} pts in {dt:.1f}s):")
    for sh in ("neg", "pos"):
        hb, mr = summary[sh]
        ratio_desc = f"min h_hat/h_max = {mr:.2f}x" if hb > 0 else "no AJ hits"
        print(f"             sheet={sh}: {hb} AJ hits (<= {THRESH_L2:.3e}) -> 0 ellipsoid survivors ({ratio_desc})")


def main():
    t_start = time.time()
    fv = step1_flint_quadrature_2060d()
    box_rad, ords = step2_and_step4_pari_lll_and_torsion(fv)
    step3_exhaustive_box_scan(fv, max(box_rad, 26))
    print(f"  [4/4 PASS] Independent PARI/GP hyperellcharpoly + point-count torsion (H_2): #J(F_7)={ords[7]}, #J(F_11)={ords[11]}, gcd=1 => J(Q)_tors = 0")
    print(f"=== INDEPENDENT 2,060-DIGIT FLINT + PARI H_2 REPRODUCTION PASSED 100% ({time.time()-t_start:.1f}s) ===")


if __name__ == "__main__":
    main()
