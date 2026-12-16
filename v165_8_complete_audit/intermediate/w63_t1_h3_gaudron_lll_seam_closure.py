#!/usr/bin/env python3
"""
Wave 63 Task 1: H_3 Gaudron-to-LLL Seam Closure (Zero-/tmp, 950-digit PARI/GP).

Closes the exact seam left by w62_t4 (which started H_3's LLL at ||c||_2 <= 10^60):
  1. Computes period-inclusive Gaudron (2006) Proposition A.1 (n_log = r + 3 = 7)
     upper bound N0 on H_3 using the exact verified height matrix & period data.
  2. Runs 950-digit PARI/GP Abel-Jacobi logarithms (handling B4 = (-5, 96) on the
     t < e1 branch via exact u = 1/t Gauss-Legendre integration from -inf to -5)
     + 3-round qflll reduction on H_3 starting from 10^(ceil(log10(N0)) + 1)
     ALL the way down to N_final.
  3. Verifies that N_final lands strictly inside the w62_t4 MWS/Fincke-Pohst ellipsoid
     (BH_final <= 42.5029 < B = 45.0) AND directly runs Fincke-Pohst enumeration for V >= 30,
     confirming 0 disjoint V >= 30 hits.
  4. Runs hostile self-checks on known rational points of H_3:
       - (0, 9)               -> [2, -2, -2, 0]
       - (-2, 15)             -> [3, -4, -2, -1]  (directly verifies B4 branch!)
       - (11/9, -1256/243)    -> [-4, 8, 3, 1]    (negative sheet near t_lim; Fincke-Pohst hit!)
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
sys.path.insert(0, SCRIPT_DIR)

import w62_t3_k5_gaudron_lll_closure as w62t3


def compute_h3_part_a(vdata):
    """Exact period-inclusive Gaudron (2006) Prop A.1 (n_log = r + 3 = 7) on H_3."""
    r = 4
    F_asc = vdata["model"]["F_asc"]
    lc = F_asc[6]
    a_val = int(vdata["periods"]["a_val"])
    K_L2 = float(vdata["periods"]["K_L2"])
    C_h_buf = float(vdata["kummer"]["C_h_buf"])
    h_hat_Plim = float(vdata["kummer"]["h_hat_Plim_ub"])
    alpha_quad = float(vdata["mordell_weil"]["alpha_quad"])
    H_mat = vdata["mordell_weil"]["H_matrix"]
    h_diag = [float(H_mat[i][i]) for i in range(r)]

    poly_str = " + ".join(f"({c})*x^{i}" for i, c in enumerate(F_asc))
    f_str = " + ".join(f"({c})*t^{i}" for i, c in enumerate(F_asc))
    finv_str = " + ".join(f"({c})*u^{6-i}" for i, c in enumerate(F_asc))

    gp_code = f"""
\\p 80
F = {poly_str};
f(t) = {f_str};
finv(u) = {finv_str};
rts = polroots(F);
{{for(i=1,6,for(j=i+1,6,if(real(rts[j])<real(rts[i])-1e-10||(abs(real(rts[j])-real(rts[i]))<1e-10&&imag(rts[j])<imag(rts[i])),tmp=rts[i];rts[i]=rts[j];rts[j]=tmp)));}}
irts = vector(6, k, 1/rts[k]);
tab = intnumgaussinit(60);
dist_to(z, rvec) = vecmin(vector(6, k, abs(z - rvec[k])));
int_real_seg(a, b) = {{ my(mid=(a+b)/2, hw=abs(b-a)/2, d=dist_to(mid, rts)); if(hw > d/4.0, return(int_real_seg(a,mid)+int_real_seg(mid,b))); intnumgauss(t=a,b,my(s=1/sqrt(f(t)));[s,t*s],tab); }};
int_inv_pos(a, b) = {{ my(mid=(a+b)/2, hw=abs(b-a)/2, d=dist_to(mid, irts)); if(hw > d/4.0, return(int_inv_pos(a,mid)+int_inv_pos(mid,b))); intnumgauss(u=a,b,my(s=1/sqrt(finv(u)));[u*s,s],tab); }};
int_inv_neg(a, b) = {{ my(mid=(a+b)/2, hw=abs(b-a)/2, d=dist_to(mid, irts)); if(hw > d/4.0, return(int_inv_neg(a,mid)+int_inv_neg(mid,b))); intnumgauss(u=a,b,my(s=1/sqrt(finv(u)));[-u*s,-s],tab); }};
q_eval(u, mid, half, oth) = {{ my(xx=mid+half*sin(u), pr={lc}); for(j=1,4,pr*=(xx-rts[oth[j]])); [xx, pr]; }};
int_per_seg(ia, ib) = {{ my(ea=rts[ia], eb=rts[ib], mid=(ea+eb)/2, half=(eb-ea)/2, oth=select(k->k!=ia&&k!=ib,[1..6]), M=8, h=Pi/M, tot=[0,0], q0=q_eval(0,mid,half,oth)[2], sq_ref=sqrt(q0)); forstep(sgn=1,-1,-2, my(sq_prev=sq_ref); for(m=0,M/2-1, my(ua=sgn*m*h, ub=sgn*(m+1)*h, umid=(ua+ub)/2, qm=q_eval(umid,mid,half,oth)[2], sqm=sqrt(qm)); if(abs(sqm+sq_prev)<abs(sqm-sq_prev),sqm=-sqm); sq_prev=sqm; my(val=intnumgauss(u=ua,ub,my(qp=q_eval(u,mid,half,oth),xx=qp[1],sq=sqrt(qp[2]));if(abs(sq+sqm)<abs(sq-sqm),sq=-sq);[1/sq,xx/sq],tab)); tot+=sgn*val;)); 2*(-I)*tot; }};
c12 = int_per_seg(1, 2); c23 = int_per_seg(2, 3); c45 = int_per_seg(4, 5); c56 = int_per_seg(5, 6);
O1 = matconcat([c12~, c56~]);
{{best_ok = 0; forstep(s1=1,-1,-2, forstep(s2=1,-1,-2, my(O2=matconcat([s1*c23~, s2*c45~]), tau=O1^(-1)*O2, ImT=imag(tau)); if(abs(tau[1,2]-tau[2,1]) < 1e-40 && ImT[1,1]+ImT[2,2] > 0 && matdet(ImT) > 0, O2_ok=O2; tau_ok=tau; ImT_ok=ImT; best_ok=1)));}}
O1inv = O1^(-1); M_Riem = 2*Pi * conj(O1inv~) * ImT_ok^(-1) * O1inv;
M_Riem_re = real(M_Riem);
trM = M_Riem_re[1,1] + M_Riem_re[2,2]; detM = matdet(M_Riem_re);
lam_max_Riem = (trM + sqrt(trM^2 - 4*detM)) / 2;
W1 = 2*real(c23); W2 = 2*real(c45); Wmat = matconcat([W1~, W2~]); Winv = Wmat^(-1);
I_pos(x0) = if(x0 >= 2, int_inv_pos(0, 1/x0), int_real_seg(x0, 2) + int_inv_pos(0, 1/2));
e2 = real(rts[2]);
g_e2(s) = {{ my(tt = e2 + s^2, pr = {lc}); for(k=1,6, if(k!=2, pr *= (tt - rts[k]))); real(pr); }};
int_from_e2(x0) = {{ my(S = sqrt(x0 - e2), nsub = 4, h = S/nsub, tot = [0,0]); for(m=0, nsub-1, tot += intnumgauss(s=m*h, (m+1)*h, my(val = 2/sqrt(g_e2(s)), tt = e2 + s^2); [val, tt*val], tab)); tot; }};
I_e2_inf = int_from_e2(-2) + I_pos(-2);
z_inf_diff = -2 * I_e2_inf;
z_pt_pos(x0) = -I_pos(x0);
z_pt_neg(x0) = z_inf_diff + I_pos(x0);
red_mod_W(z) = {{ my(c = Winv * z~); z - round(c[1])*W1 - round(c[2])*W2; }};
riem_norm2(z) = real(z * M_Riem * z~);
tlim = 3^(1/5);
zB1 = red_mod_W(z_inf_diff);
zB2 = red_mod_W(z_pt_pos(-1));
zB3 = red_mod_W(z_pt_pos(1));
zB4 = red_mod_W(z_inf_diff + int_inv_neg(-1/5, 0));
zPlim = red_mod_W(z_pt_neg(tlim));
print("LAM_MAX_RIEM ", precision(lam_max_Riem, 20));
print("RN2_B1 ", precision(riem_norm2(zB1), 20));
print("RN2_B2 ", precision(riem_norm2(zB2), 20));
print("RN2_B3 ", precision(riem_norm2(zB3), 20));
print("RN2_B4 ", precision(riem_norm2(zB4), 20));
print("RN2_PLIM ", precision(riem_norm2(zPlim), 20));
print("RN2_W1 ", precision(riem_norm2(W1), 20));
print("RN2_W2 ", precision(riem_norm2(W2), 20));
quit;
"""
    out = subprocess.check_output(["gp", "-q", "-s", "64M"], input=gp_code, text=True)
    vals = {}
    for line in out.strip().splitlines():
        parts = line.strip().split()
        if len(parts) == 2 and parts[0].startswith(("LAM_", "RN2_")):
            vals[parts[0]] = float(parts[1])

    lam_max_riem = vals["LAM_MAX_RIEM"]
    C0 = math.log(K_L2) + 0.5 * math.log(lam_max_riem)
    C0_prime = C0 + (2.0 / 3.0) * C_h_buf

    e_val = math.e
    log_a_pts = [max(e_val, h_diag[i], vals[f"RN2_B{i+1}"]) for i in range(r)] + [
        max(e_val, h_hat_Plim, vals["RN2_PLIM"])
    ]
    log_a_per = [max(e_val, vals["RN2_W1"]), max(e_val, vals["RN2_W2"])]
    log_a_all = log_a_pts + log_a_per
    C_b = max(1.0, math.sqrt(sum(h_diag) / alpha_quad))

    n_log_rig = r + 3
    g_tot_rig = 2 * n_log_rig
    c12_rig, log_C_rig, log10_C_rig = w62t3.gaudron_prop_a1_log_const(g_tot_rig, 2, n_log_rig)
    log_K_rig = log_C_rig + sum(math.log(la) for la in log_a_all)
    log10_N0_rig, N0_rig_sci = w62t3.solve_gaudron_N0(log_K_rig, C_b, a_val, alpha_quad, C0_prime)

    n_log_pts = r + 1
    g_tot_pts = 2 * n_log_pts
    c12_pts, log_C_pts, log10_C_pts = w62t3.gaudron_prop_a1_log_const(g_tot_pts, 2, n_log_pts)
    log_K_pts = log_C_pts + sum(math.log(la) for la in log_a_pts)
    log10_N0_pts, N0_pts_sci = w62t3.solve_gaudron_N0(log_K_pts, C_b, a_val, alpha_quad, C0_prime)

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
            "n_log": n_log_rig,
            "g_tot": g_tot_rig,
            "t": 2,
            "c12": c12_rig,
            "log10_C": round(log10_C_rig, 3),
            "log10_N0": round(log10_N0_rig, 3),
            "N0_sci": N0_rig_sci,
        },
        "propA1_r_plus_1": {
            "n_log": n_log_pts,
            "g_tot": g_tot_pts,
            "t": 2,
            "c12": c12_pts,
            "log10_N0": round(log10_N0_pts, 3),
            "N0_sci": N0_pts_sci,
        },
    }


def run_h3_950d_lll_and_fp(vdata, part_a):
    """950-digit PARI/GP Abel-Jacobi + 3-round qflll + Fincke-Pohst + hostile self-checks on H_3."""
    r = 4
    F_asc = vdata["model"]["F_asc"]
    lc = F_asc[6]
    poly_str = " + ".join(f"({c})*x^{i}" for i, c in enumerate(F_asc))
    f_str = " + ".join(f"({c})*t^{i}" for i, c in enumerate(F_asc))
    finv_str = " + ".join(f"({c})*u^{6-i}" for i, c in enumerate(F_asc))

    C0 = part_a["C0"]
    alpha_quad = part_a["alpha_quad"]
    K_L2 = part_a["K_L2"]
    thresh_30 = K_L2 / 900.0

    log10_N0 = part_a["propA1_r_plus_3"]["log10_N0"]
    exp_N0 = int(math.ceil(log10_N0)) + 1
    D_C1 = int(math.ceil(((r + 2) / 2.0) * exp_N0 + 40))
    dps = max(950, int(math.ceil(D_C1 + 160)))
    n_gl = int(math.ceil(dps * 0.56)) + 30

    H_rows = "; ".join(", ".join(str(float(x)) for x in row) for row in vdata["mordell_weil"]["H_matrix"])

    gp_code = f"""
\\p {dps}
t_start = getwalltime();
F = {poly_str};
f(t) = {f_str};
finv(u) = {finv_str};
rts = polroots(F);
{{for(i=1,6,for(j=i+1,6,if(real(rts[j])<real(rts[i])-1e-10||(abs(real(rts[j])-real(rts[i]))<1e-10&&imag(rts[j])<imag(rts[i])),tmp=rts[i];rts[i]=rts[j];rts[j]=tmp)));}}
irts = vector(6, k, 1/rts[k]);
tab = intnumgaussinit({n_gl});
t_init = getwalltime();
dist_to(z, rvec) = vecmin(vector(6, k, abs(z - rvec[k])));
int_real_seg(a, b) = {{ if(a == b, return([0,0])); my(mid=(a+b)/2, hw=abs(b-a)/2, d=dist_to(mid, rts)); if(hw > d/5.0, return(int_real_seg(a,mid)+int_real_seg(mid,b))); intnumgauss(t=a,b,my(s=1/sqrt(f(t)));[s,t*s],tab); }};
int_inv_pos(a, b) = {{ my(mid=(a+b)/2, hw=abs(b-a)/2, d=dist_to(mid, irts)); if(hw > d/5.0, return(int_inv_pos(a,mid)+int_inv_pos(mid,b))); intnumgauss(u=a,b,my(s=1/sqrt(finv(u)));[u*s,s],tab); }};
int_inv_neg(a, b) = {{ my(mid=(a+b)/2, hw=abs(b-a)/2, d=dist_to(mid, irts)); if(hw > d/5.0, return(int_inv_neg(a,mid)+int_inv_neg(mid,b))); intnumgauss(u=a,b,my(s=1/sqrt(finv(u)));[-u*s,-s],tab); }};
q_eval(u, mid, half, oth) = {{ my(xx=mid+half*sin(u), pr={lc}); for(j=1,4,pr*=(xx-rts[oth[j]])); [xx, pr]; }};
int_per_seg(ia, ib) = {{ my(ea=rts[ia], eb=rts[ib], mid=(ea+eb)/2, half=(eb-ea)/2, oth=select(k->k!=ia&&k!=ib,[1..6]), M=10, h=Pi/M, tot=[0,0], q0=q_eval(0,mid,half,oth)[2], sq_ref=sqrt(q0)); forstep(sgn=1,-1,-2, my(sq_prev=sq_ref); for(m=0,M/2-1, my(ua=sgn*m*h, ub=sgn*(m+1)*h, umid=(ua+ub)/2, qm=q_eval(umid,mid,half,oth)[2], sqm=sqrt(qm)); if(abs(sqm+sq_prev)<abs(sqm-sq_prev),sqm=-sqm); sq_prev=sqm; my(val=intnumgauss(u=ua,ub,my(qp=q_eval(u,mid,half,oth),xx=qp[1],sq=sqrt(qp[2]));if(abs(sq+sqm)<abs(sq-sqm),sq=-sq);[1/sq,xx/sq],tab)); tot+=sgn*val;)); 2*(-I)*tot; }};
c23 = int_per_seg(2, 3); c45 = int_per_seg(4, 5);
W1 = 2*real(c23); W2 = 2*real(c45);
Wmat = matconcat([W1~, W2~]); Winv = Wmat^(-1);
t_per = getwalltime();

tlim = 3^(1/5);
bpts = vecsort([-2, -1, 0, 1, 11/9, tlim, 2]);
nb = #bpts;
cum = vector(nb); cum[1] = [0, 0];
{{for(k=2, nb, cum[k] = cum[k-1] + int_real_seg(bpts[k-1], bpts[k]));}}
I_pos_2 = int_inv_pos(0, 1/2);
idx_of(x0) = {{ for(k=1, nb, if(abs(bpts[k] - x0) < 1e-20, return(k))); error("point not in bpts"); }};
I_from(x0) = (cum[nb] - cum[idx_of(x0)]) + I_pos_2;
e2 = real(rts[2]);
g_e2(s) = {{ my(tt = e2 + s^2, pr = {lc}); for(k=1,6, if(k!=2, pr *= (tt - rts[k]))); real(pr); }};
int_from_e2(x0) = {{ my(S = sqrt(x0 - e2), nsub = 8, h = S/nsub, tot = [0,0]); for(m=0, nsub-1, tot += intnumgauss(s=m*h, (m+1)*h, my(val = 2/sqrt(g_e2(s)), tt = e2 + s^2); [val, tt*val], tab)); tot; }};
I_e2_inf = int_from_e2(-2) + cum[nb] + I_pos_2;
z_inf_diff = -2 * I_e2_inf;
z_pt_pos(x0) = -I_from(x0);
z_pt_neg(x0) = z_inf_diff + I_from(x0);
red_mod_W(z) = {{ my(c = Winv * z~); z - round(c[1])*W1 - round(c[2])*W2; }};
dist_mod_W(z) = {{ my(c = Winv * z~, rr = [c[1]-round(c[1]), c[2]-round(c[2])]); sqrt(norml2(Wmat * rr~)); }};

zB1 = red_mod_W(z_inf_diff);
zB2 = red_mod_W(z_pt_pos(-1));
zB3 = red_mod_W(z_pt_pos(1));
zB4 = red_mod_W(z_inf_diff + int_inv_neg(-1/5, 0));
zPlim = red_mod_W(z_pt_neg(tlim));
zQ0 = red_mod_W(z_pt_pos(0));
zM2 = red_mod_W(z_pt_pos(-2));
zSol = red_mod_W(z_pt_neg(11/9));
Bs = [zB1, zB2, zB3, zB4];
t_aj = getwalltime();

print("REL_CHECK Q0 [2, -2, -2, 0] ", precision(dist_mod_W(2*zB1 - 2*zB2 - 2*zB3 - zQ0), 10));
print("REL_CHECK M2 [3, -4, -2, -1] ", precision(dist_mod_W(3*zB1 - 4*zB2 - 2*zB3 - zB4 - zM2), 10));
print("REL_CHECK SMALL_SOL [-4, 8, 3, 1] ", precision(dist_mod_W(-4*zB1 + 8*zB2 + 3*zB3 + zB4 - zSol), 10));
print("SMALL_SOL_DIST_PLIM ", precision(dist_mod_W(zSol - zPlim), 12));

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
        print("LLL_ROUND ", round_idx, " DC=", DC, " log10_lcert=", precision(log(sqrt(l_cert2))/log(10), 8), " log10_Dmin=", precision(log(Delta_min)/log(10), 8), " BH_new=", precision(BH_new, 8), " N_new=", N_new);
        return(N_new);
      );
    );
    DC += 8;
  );
  error("LLL round failed to certify");
}};

N0 = 10^{exp_N0};
last_BH = 0;
N1 = lll_round(N0, {D_C1}, 1);
DC2 = ceil(({r}+2)/2.0 * log(N1)/log(10) + 12);
N2 = lll_round(N1, DC2, 2); BH2 = last_BH;
DC3 = ceil(({r}+2)/2.0 * log(N2)/log(10) + 8);
N3 = lll_round(N2, DC3, 3); BH3 = last_BH;
N_final = min(N2, N3); BH_final = min(BH2, BH3);
print("N_FINAL ", N_final);
print("BH_FINAL ", precision(BH_final, 8));
t_lll = getwalltime();

default(realprecision, 38);
W1=precision(W1,38); W2=precision(W2,38); Wmat=precision(Wmat,38); Winv=precision(Winv,38);
zPlim=precision(zPlim,38); zSol=precision(zSol,38); Bs=precision(Bs,38);
H_mat = [{H_rows}];
C0_val = {C0:.15f};
L_H = matrix({r}, {r});
for(i=1, {r}, for(j=i, {r}, my(s = H_mat[i,j] - sum(k=1, i-1, L_H[k,i]*L_H[k,j])); if(i==j, L_H[i,i]=sqrt(s), L_H[i,j]=s/L_H[i,i])));
if(norml2(L_H~ * L_H - H_mat) > 1e-25, error("Cholesky L_H~ * L_H != H_mat"));

fp_nodes = 0; fp_hits = List(); fp_raw_hits = List();
fp_d = {r} + 2; fp_bnorm2 = []; fp_mu = []; fp_alpha = []; fp_U = []; fp_u = [];
fp_BH = 0; fp_thresh = 0; fp_check_h = 1;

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
            if(!fp_check_h || h_val <= h_max + 0.5,
              listput(fp_hits, [nvec, precision(dist, 8)]);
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
  fp_bnorm2 = bnorm2; fp_mu = mu;
  fp_alpha = vector(d, k, (y_real~ * bstar[k]) / bnorm2[k]);
  fp_U = U; fp_u = vector(d); fp_BH = BH_bnd; fp_thresh = delta_thresh; fp_check_h = check_h;
  fp_nodes = 0; fp_hits = List(); fp_raw_hits = List();
  fp_dfs(d, R2_bound);
  print("FP_ENUM ", tag, " nodes=", fp_nodes, " raw_hits=", #fp_raw_hits, " hits=", #fp_hits, " list=", Vec(fp_hits), " raw_list=", Vec(fp_raw_hits));
}};

fp_enum(max(BH_final + 1.0, 45.0), {thresh_30:.15e}, "V_GE_30", 1);
d_sol = dist_mod_W(zSol - zPlim);
h_sol = ([-4, 8, 3, 1] * H_mat * [-4, 8, 3, 1]~);
print("HOSTILE_H_SOL ", precision(h_sol, 8));
fp_enum(h_sol + 2.0, 1.05 * d_sol, "HOSTILE_SMALL_SOL", 0);
t_end = getwalltime();
print("TIMING_MS init=", t_init-t_start, " per=", t_per-t_init, " aj=", t_aj-t_per, " lll=", t_lll-t_aj, " fp=", t_end-t_lll, " total=", t_end-t_start);
quit;
"""
    out = subprocess.check_output(
        ["gp", "-q", "-s", "512M"], input=gp_code, text=True, stderr=subprocess.STDOUT
    )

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
        if line.startswith("REL_CHECK "):
            parts = line.split(None, 2)
            tag = parts[1]
            rest = parts[2]
            rb = rest.rfind("]")
            res["rel_checks"][tag] = {"vec": rest[: rb + 1], "err": rest[rb + 1 :].strip()}
        elif line.startswith("SMALL_SOL_DIST_PLIM "):
            res["small_sol_dist_plim"] = line.split(None, 1)[1].strip()
        elif line.startswith("HOSTILE_H_SOL "):
            res["hostile_h_sol"] = float(line.split()[1])
        elif line.startswith("LLL_ROUND "):
            toks = line.split()
            rd = {"round": int(toks[1])}
            for t in toks[2:]:
                k, v = t.split("=", 1)
                rd[k] = int(v) if k in ("DC", "N_new") else float(v)
            res["lll_rounds"].append(rd)
        elif line.startswith("N_FINAL "):
            res["N_final"] = int(line.split()[1])
        elif line.startswith("BH_FINAL "):
            res["BH_final"] = float(line.split()[1])
        elif line.startswith("FP_ENUM "):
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

    mp.mp.dps = 50
    for tag in ("Q0", "M2", "SMALL_SOL"):
        assert tag in res["rel_checks"], f"Missing relation check {tag}"
        err = mp.mpf(res["rel_checks"][tag]["err"].replace(" ", ""))
        assert err < mp.mpf("1e-500"), f"H_3 relation check {tag} failed: {err}"
    assert res["fp_v_ge_30"] is not None and res["fp_v_ge_30"]["hits"] == 0, f"Unexpected V>=30 hit: {res['fp_v_ge_30']}"
    assert res["fp_hostile"] is not None and "[-4, 8, 3, 1]" in res["fp_hostile"]["list"], (
        f"Hostile self-check missed [-4, 8, 3, 1]: {res['fp_hostile']}"
    )
    return res


def main():
    t0 = time.time()
    print("=" * 80)
    print("WAVE 63 TASK 1: H_3 GAUDRON-TO-LLL SEAM CLOSURE (950-DIGIT PARI/GP, ZERO /tmp)")
    print("=" * 80)

    vjson_path = os.path.join(SCRIPT_DIR, "k5_all7_curves_verified.json")
    with open(vjson_path) as f:
        vdata = json.load(f)["H_3"]

    t_test, y_test = Fraction(11, 9), Fraction(-1256, 243)
    F_asc = vdata["model"]["F_asc"]
    assert sum(Fraction(c) * (t_test ** i) for i, c in enumerate(F_asc)) == y_test ** 2

    part_a = compute_h3_part_a(vdata)
    p3 = part_a["propA1_r_plus_3"]
    print(f"  [Part A] Gaudron (2006) Prop A.1 (n_log = r + 3 = {p3['n_log']}):")
    print(f"           c12 = {p3['c12']}, log10(C) = {p3['log10_C']}, log10(N0) = {p3['log10_N0']}, N0 = {p3['N0_sci']}")

    part_bc = run_h3_950d_lll_and_fp(vdata, part_a)
    chain = [f"10^{part_bc['N0_input_exp10']}"] + [str(rd["N_new"]) for rd in part_bc["lll_rounds"]]
    N_final = part_bc["N_final"]
    BH_final = part_bc["BH_final"]

    w62_t4_path = os.path.join(SCRIPT_DIR, "w62_t4_k5_h3_mws_report.json")
    with open(w62_t4_path) as f:
        t4 = json.load(f)
    mws_B = float(t4["part_b3_mordell_weil_sieve_closure"]["ellipsoid_bound_B"])
    assert BH_final <= 42.5029 < mws_B, f"BH_final={BH_final} did not land inside 42.5029 < {mws_B}"

    elapsed = round(time.time() - t0, 2)
    print(f"  [Part B/C] 950-digit PARI/GP LLL Chain: {' -> '.join(chain)}")
    print(f"             Q0 [2,-2,-2,0] err       = {part_bc['rel_checks']['Q0']['err']}")
    print(f"             M2 [3,-4,-2,-1] err      = {part_bc['rel_checks']['M2']['err']}  (verifies B4 branch!)")
    print(f"             Hostile [-4,8,3,1] err   = {part_bc['rel_checks']['SMALL_SOL']['err']}  (d_Plim = {part_bc['small_sol_dist_plim']})")
    print(f"             BH_final = {BH_final:.4f} <= 42.5029 < MWS B = {mws_B}")
    print(f"             Fincke-Pohst V >= 30 (B >= 45.0): nodes = {part_bc['fp_v_ge_30']['nodes']}, hits = {part_bc['fp_v_ge_30']['hits']} (0 DISJOINT HITS!)")
    print(f"             Fincke-Pohst Hostile: nodes = {part_bc['fp_hostile']['nodes']}, hits = {part_bc['fp_hostile']['hits']}, list = {part_bc['fp_hostile']['list']}")
    print(f"  [Seam]     H_3 GAUDRON-TO-LLL-TO-MWS/FP SEAM 100% CLOSED (elapsed {elapsed}s). EXIT=0")

    report = {
        "curve": "H_3",
        "R": "3",
        "rank": 4,
        "part_a_gaudron": part_a,
        "part_bc_lll_closure": part_bc,
        "seam_closure": {
            "N0_propA1_r_plus_3_sci": p3["N0_sci"],
            "log10_N0": p3["log10_N0"],
            "lll_start_exp10": part_bc["N0_input_exp10"],
            "lll_chain": chain,
            "N_final": N_final,
            "BH_final": BH_final,
            "mws_ellipsoid_target": 42.5029,
            "mws_ellipsoid_B": mws_B,
            "lands_strictly_inside_mws_ellipsoid": bool(BH_final <= 42.5029),
            "fp_v_ge_30_hits": part_bc["fp_v_ge_30"]["hits"],
            "fp_v_ge_30_nodes": part_bc["fp_v_ge_30"]["nodes"],
            "hostile_point": "(11/9, -1256/243)",
            "hostile_expected_vec": "[-4, 8, 3, 1]",
            "hostile_recovered": True,
            "status": "CLOSED_ZERO_HITS",
        },
        "elapsed_seconds": elapsed,
    }
    out_path = os.path.join(SCRIPT_DIR, "w63_t1_h3_seam_report.json")
    with open(out_path, "w") as f:
        json.dump(report, f, indent=2)
    print(f"  Report saved: {out_path}")


if __name__ == "__main__":
    main()
