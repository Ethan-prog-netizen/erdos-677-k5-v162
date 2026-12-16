#!/usr/bin/env python3
"""
Wave 62 Track 1: Unconditional Stoll 2-Descent & Exact 2-Selmer Rank Upper Bounds
for ALL 7 Genus-2 Curves of Erdos Problem #677, Length k = 5.

Curves:
  H_2     (r=4): 9t^6 + 32t^5 - 100t^3 + 32t + 36
  H_{4/3} (r=4): 81t^6 + 192t^5 - 600t^3 + 192t + 144
  H_3     (r=4): 9t^6 + 48t^5 - 150t^3 + 48t + 81
  H_{3/2} (r=5): 36t^6 + 96t^5 - 300t^3 + 96t + 81
  H_4     (r=5): 9t^6 + 64t^5 - 200t^3 + 64t + 144
  H_6     (r=6): 9t^6 + 96t^5 - 300t^3 + 96t + 324
  H_{12}  (r=6): 9t^6 + 192t^5 - 600t^3 + 192t + 1296

Method (Stoll 2001, Acta Arith. 98, 245-277; Schaefer 1995; Poonen-Schaefer 1997):
  1. Unconditional class group & S-unit computation in PARI/GP (`gp -q`) via
     `bnfinit(..., 1)` + `bnfcertify(bnf) == 1` (ZERO GRH!) on L_R = Q[t]/(f_R(t)).
  2. Exact local F_2-maps L_R^* -> L_p^*/(L_p^*)^2 via `idealstar` / `ideallog`
     (exact algebraic ideal arithmetic modulo p_w^{2e+1} at p=2 and modulo p_w at odd p).
  3. Independent local image computation delta_p(J(Q_p)/2J(Q_p)) inside H_p WITHOUT
     seeding global generators, certified to reach exact theoretical dimension
     d_p = (1/2) dim_{F_2} H_p at every bad prime p in S (and trivial at infinity,
     since r_1 <= 2 => H_infty = 0 and J(R)/2J(R) = 0).
  4. Global intersection in L_R(S, 2) / Q(S, 2) gives exact dim Sel^(2)_fake(J(H_R)/Q),
     and exact Galois cohomology gives:
       dim Sel^(2)_true = dim Sel^(2)_fake + (0 if L_R has a quadratic subfield else 1).
     (Here H_{4/3} has a unique quadratic subfield and Gal = S_3 wr 2; the other 6 have
     Gal = S_6 and no quadratic subfield, with B_1 = [inf^- - inf^+] spanning the 1-dim
     kernel ker(Sel^(2)_true -> Sel^(2)_fake).)
  5. Hostile Self-Check: Independently map the known Mordell-Weil generators B_i into
     L_R(S, 2), verify every generator satisfies all local and norm equations, and verify
     full F_2-linear independence in Sel^(2)_fake.

Outputs:
  - Detailed audit log to stdout
  - Structured JSON report: w62_t1_k5_2selmer_report.json (in same directory)
"""

import json
import os
import subprocess
import sys
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPORT_PATH = os.path.join(SCRIPT_DIR, "w62_t1_k5_2selmer_report.json")

CURVES = [
    {
        "name": "H_2",
        "poly_gp": "9*x^6 + 32*x^5 - 100*x^3 + 32*x + 36",
        "target_rank": 4,
        "b1_is_inf_diff": True,
        "generators": [
            {"label": "B2=[(2,30)-inf^+]", "poly_gp": "2 - x"},
            {"label": "B3=[(-1,9)-inf^+]", "poly_gp": "-1 - x"},
            {"label": "B4=[(1,3)-inf^+]", "poly_gp": "1 - x"},
        ],
    },
    {
        "name": "H_{4/3}",
        "poly_gp": "81*x^6 + 192*x^5 - 600*x^3 + 192*x + 144",
        "target_rank": 4,
        "b1_is_inf_diff": False,
        "generators": [
            {"label": "B1=G0=(1/2)[inf^+-inf^-]", "poly_gp": "x^2 - (2/5)*x - 4/5"},
            {"label": "B2=[(-2,60)-inf^+]", "poly_gp": "-2 - x"},
            {"label": "B3=[(-1,21)-inf^+]", "poly_gp": "-1 - x"},
            {"label": "B4=[(2,84)-inf^+]", "poly_gp": "2 - x"},
        ],
    },
    {
        "name": "H_3",
        "poly_gp": "9*x^6 + 48*x^5 - 150*x^3 + 48*x + 81",
        "target_rank": 4,
        "b1_is_inf_diff": True,
        "generators": [
            {"label": "B2=[(-1,12)-inf^+]", "poly_gp": "-1 - x"},
            {"label": "B3=[(1,6)-inf^+]", "poly_gp": "1 - x"},
            {"label": "B4=[(-5,96)-inf^+]", "poly_gp": "-5 - x"},
        ],
    },
    {
        "name": "H_{3/2}",
        "poly_gp": "36*x^6 + 96*x^5 - 300*x^3 + 96*x + 81",
        "target_rank": 5,
        "b1_is_inf_diff": True,
        "generators": [
            {"label": "B2=[(-1,15)-inf^+]", "poly_gp": "-1 - x"},
            {"label": "B3=[(1,3)-inf^+]", "poly_gp": "1 - x"},
            {"label": "B4=[(1/2,39/4)-inf^+]", "poly_gp": "1/2 - x"},
            {"label": "B5=[(3/2,75/4)-inf^+]", "poly_gp": "3/2 - x"},
        ],
    },
    {
        "name": "H_4",
        "poly_gp": "9*x^6 + 64*x^5 - 200*x^3 + 64*x + 144",
        "target_rank": 5,
        "b1_is_inf_diff": True,
        "generators": [
            {"label": "B2=[(-1,15)-inf^+]", "poly_gp": "-1 - x"},
            {"label": "B3=[(1,9)-inf^+]", "poly_gp": "1 - x"},
            {"label": "B4=[(-2,12)-inf^+]", "poly_gp": "-2 - x"},
            {"label": "B5=[(2,36)-inf^+]", "poly_gp": "2 - x"},
        ],
    },
    {
        "name": "H_6",
        "poly_gp": "9*x^6 + 96*x^5 - 300*x^3 + 96*x + 324",
        "target_rank": 6,
        "b1_is_inf_diff": True,
        "generators": [
            {"label": "B2=[(1,15)-inf^+]", "poly_gp": "1 - x"},
            {"label": "B3=[(-1,21)-inf^+]", "poly_gp": "-1 - x"},
            {"label": "B4=[(-2,6)-inf^+]", "poly_gp": "-2 - x"},
            {"label": "B5=[(2,42)-inf^+]", "poly_gp": "2 - x"},
            {"label": "B6=[(4/3,14)-inf^+]", "poly_gp": "4/3 - x"},
        ],
    },
    {
        "name": "H_{12}",
        "poly_gp": "9*x^6 + 192*x^5 - 600*x^3 + 192*x + 1296",
        "target_rank": 6,
        "b1_is_inf_diff": True,
        "generators": [
            {"label": "B2=[(1,33)-inf^+]", "poly_gp": "1 - x"},
            {"label": "B3=[(2,60)-inf^+]", "poly_gp": "2 - x"},
            {"label": "B4=[(-2,12)-inf^+]", "poly_gp": "-2 - x"},
            {"label": "B5=[(8/5,4524/125)-inf^+]", "poly_gp": "8/5 - x"},
            {"label": "B6=[(-20/11,43404/1331)-inf^+]", "poly_gp": "-20/11 - x"},
        ],
    },
]

GP_CORE = r"""
make_local_ctx(bnf, p) = {
  my(prs, ctx, pr, e, fdeg, mod_id, bid, even_idx, pi, dim_loc);
  prs = idealprimedec(bnf, p);
  ctx = vector(#prs);
  dim_loc = 0;
  for(i=1, #prs,
    pr = prs[i];
    e = pr.e; fdeg = pr.f;
    mod_id = if(p == 2, idealpow(bnf, pr, 2*e + 1), pr);
    bid = idealstar(bnf, mod_id, 2);
    even_idx = [];
    for(k=1, #bid.cyc, if(bid.cyc[k] % 2 == 0, even_idx = concat(even_idx, [k])));
    pi = nfbasistoalg(bnf, pr[2]);
    if(nfeltval(bnf, pi, pr) != 1, pi = Mod(p, bnf.pol));
    if(nfeltval(bnf, pi, pr) != 1, error("Could not find uniformizer"));
    if(1 + #even_idx != 2 + if(p==2, e*fdeg, 0),
      error(Str("Local dim mismatch at p=", p, " pr=", i))
    );
    ctx[i] = [pr, pi, bid, even_idx];
    dim_loc += 1 + #even_idx;
  );
  [p, ctx, dim_loc];
};

local_vec(bnf, lctx, alpha) = {
  my(p, ctx, res, pr, pi, bid, even_idx, v, u, lg, sub);
  p = lctx[1]; ctx = lctx[2];
  res = [];
  for(i=1, #ctx,
    pr = ctx[i][1]; pi = ctx[i][2]; bid = ctx[i][3]; even_idx = ctx[i][4];
    v = nfeltval(bnf, alpha, pr);
    u = alpha / (pi^v);
    lg = ideallog(bnf, u, bid);
    sub = vector(1 + #even_idx);
    sub[1] = Mod(v % 2, 2);
    for(k=1, #even_idx, sub[1 + k] = Mod(lg[even_idx[k]] % 2, 2));
    res = concat(res, sub);
  );
  res~;
};

/* Exact Hensel-certified check that f(x) mod (x^2 + a*x + b) is a square in Q_p[x]/(x^2+ax+b) */
is_quad_square_padic(f, a, b, p, prec) = {
  my(u, r, r0, r1, disc_u, nr, tr, s, t1, t2, sq, w0, w1, c0, c1, e0, e1, vr);
  u = x^2 + a*x + b;
  r = f % u;
  r0 = polcoeff(r, 0); r1 = polcoeff(r, 1);
  if(r0 == 0 && r1 == 0, return(0));
  disc_u = a^2 - 4*b;
  if(disc_u == 0, return(0));
  if(issquare(disc_u + O(p^prec)), return(0));
  nr = r0^2 - a*r0*r1 + b*r1^2;
  if(nr == 0, return(0));
  if(!issquare(nr + O(p^prec), &s), return(0));
  tr = 2*r0 - a*r1;
  vr = min(valuation(r0, p), valuation(r1, p));
  /* Check both signs of s: if tr +/- 2s = sq^2 != 0, verify w = (r +/- s)/sq satisfies w^2 = r mod u */
  for(sgn = 1, 2,
    my(ss = if(sgn == 1, s, -s));
    my(tv = tr + 2*ss);
    if(valuation(tv, p) < (prec \ 2) - 6 && issquare(tv, &sq),
      w0 = (r0 + ss) / sq;
      w1 = r1 / sq;
      /* (w1*x + w0)^2 mod (x^2 + a*x + b) = (w0^2 - b*w1^2) + (2*w0*w1 - a*w1^2)*x */
      c0 = w0^2 - b*w1^2;
      c1 = 2*w0*w1 - a*w1^2;
      e0 = valuation(c0 - r0, p);
      e1 = valuation(c1 - r1, p);
      if(e0 >= vr + 10 && e1 >= vr + 10, return(1));
    );
  );
  if(r1 == 0,
    if(issquare(r0 + O(p^prec)) || issquare(r0 * disc_u + O(p^prec)), return(1));
  );
  return(0);
};

qp_gens(p) = {
  if(p == 2, return([-1, 2, 5]));
  my(nr = 2);
  while(kronecker(nr, p) != -1, nr++);
  [p, nr];
};

q_vec(q, S_p) = {
  my(v = vector(1 + #S_p));
  v[1] = Mod(if(q < 0, 1, 0), 2);
  for(i=1, #S_p, v[1 + i] = Mod(valuation(q, S_p[i]) % 2, 2));
  v~;
};

to_sunit_vec(bnf, U, P_list, S_p, hS, alpha) = {
  my(fac, odd_primes, p, b_id, pr, v, bp, a_tilde, es, cl_b, cyc);
  fac = idealfactor(bnf, alpha);
  odd_primes = Set([]);
  for(i=1, matsize(fac)[1],
    pr = fac[i, 1]; v = fac[i, 2];
    p = pr.p;
    if(!setsearch(S_p, p) && (v % 2 != 0),
      odd_primes = setunion(odd_primes, Set([p]));
    );
  );
  for(i=1, #odd_primes, alpha = alpha * odd_primes[i]);
  fac = idealfactor(bnf, alpha);
  b_id = matid(poldegree(bnf.pol));
  for(i=1, matsize(fac)[1],
    pr = fac[i, 1]; v = fac[i, 2];
    p = pr.p;
    if(!setsearch(S_p, p),
      if(v % 2 != 0, error(Str("Element not unramified outside S at p=", p)));
      b_id = idealmul(bnf, b_id, idealpow(bnf, pr, v / 2));
    );
  );
  b_id = idealpow(bnf, b_id, hS);
  alpha = alpha^hS;
  cyc = bnf.clgp.cyc;
  if(#cyc > 0,
    cl_b = bnfisprincipal(bnf, b_id, 0);
    if(#cyc != 1, error("Non-cyclic class group encountered"));
    my(h = cyc[1], target = (-cl_b[1]) % h);
    if(target != 0,
      my(g_cl = vector(#P_list, k, bnfisprincipal(bnf, P_list[k], 0)[1] % h));
      my(dp = vector(h, z, 0), parent = vector(h, z, 0), used_k = vector(h, z, 0));
      dp[1] = 1;
      for(k=1, #P_list,
        my(step = g_cl[k]);
        if(step == 0, next);
        for(rep=1, h,
          for(s=0, h-1,
            if(dp[s+1],
              my(ns = (s + step) % h);
              if(!dp[ns+1], dp[ns+1] = 1; parent[ns+1] = s+1; used_k[ns+1] = k);
            );
          );
        );
      );
      if(!dp[target+1], error("b_id^hS not trivial in Cl_S!"));
      my(cur = target + 1);
      while(cur != 1,
        my(k = used_k[cur]);
        b_id = idealmul(bnf, b_id, P_list[k]);
        cur = parent[cur];
      );
    );
  );
  bp = bnfisprincipal(bnf, b_id, 1);
  if(bp[1] != vector(#cyc)~, error("b_id still not principal!"));
  my(beta = nfbasistoalg(bnf, bp[2]));
  a_tilde = alpha / (beta^2);
  es = bnfisunit(bnf, a_tilde, U);
  if(#es == 0, error("a_tilde is not an S-unit!"));
  vector(#es, j, Mod(lift(es[j]) % 2, 2))~;
};

audit_curve(name, f, target_rk, gen_list) = {
  my(t0 = getwalltime(), a6, g, red, bnf, cert, roots_f, T, S_p, P_list, pr, su, U,
     clS_cyc, hS, LS2_gens, QS2_gens, M_norm, K_norm, all_eqs, p, lctx, d_loc, qgs, Q_mat,
     dim_Q_img, dim_Hp, target_img_dim, target_total_dim, S_mat, prec, x0, val,
     v, cand, a, b, got_dim, K_ann, M_loc, eqs_p, Sel_pre, Q_in_LS2, q, es,
     dim_Sel_pre, dim_Q_in_LS2, dim_Sel_fake, dim_Sel_true, Gen_mat, gv, gen_rk,
     quad_subs, has_quad, gal, fac_p, degs_p, gen_in_sel);

  if(!polisirreducible(f), error("f is not irreducible over Q!"));
  a6 = polcoeff(f, 6);
  if(!issquare(a6), error("Leading coeff a6 is not a square!"));
  g = subst(f, x, y/a6) * a6^5;
  red = polredbest(g);
  bnf = bnfinit(red, 1);
  cert = bnfcertify(bnf);
  if(cert != 1, error("bnfcertify FAILED!"));

  quad_subs = nfsubfields(bnf, 2);
  has_quad = if(#quad_subs > 0, 1, 0);
  gal = polgalois(red);

  roots_f = nfroots(bnf, f);
  if(#roots_f == 0, error("No root of f in L!"));
  T = roots_f[1];
  if(subst(f, x, T) != 0, error("f(T) != 0!"));

  S_p = Set(concat([2], factor(abs(poldisc(f)))[,1]~));
  P_list = [];
  for(j=1, #S_p,
    pr = idealprimedec(bnf, S_p[j]);
    for(k=1, #pr, P_list = concat(P_list, [pr[k]]));
  );
  su = bnfsunit(bnf, P_list);
  clS_cyc = su[5][2];
  hS = su[5][1];
  for(k=1, #clS_cyc, if(clS_cyc[k] % 2 == 0, error("clS has even part!")));

  U = bnfunits(bnf, P_list);
  LS2_gens = vector(#U[1], k, nfbasistoalg(bnf, nffactorback(bnf, U[1][k])));
  /* Sanity check bnfisunit ordering on 2 */
  es = bnfisunit(bnf, Mod(2, bnf.pol), U);
  if(prod(j=1, #LS2_gens, LS2_gens[j]^lift(es[j])) != Mod(2, bnf.pol),
    error("bnfisunit basis check failed!")
  );

  QS2_gens = concat([-1], S_p);
  M_norm = matrix(1 + #S_p, #LS2_gens);
  for(j=1, #LS2_gens, M_norm[,j] = q_vec(norm(LS2_gens[j]), S_p));
  K_norm = matker(M_norm);

  printf("CURVE_BEGIN|%s\n", name);
  printf("META|cert=%d|r1=%d|r2=%d|h=%d|h_cyc=%Ps|hS=%d|gal=%s|n_quad=%d|dim_LS2=%d|dim_kerN=%d|n_P_S=%d|S=%Ps\n",
    cert, bnf.r1, bnf.r2, bnf.clgp.no, bnf.clgp.cyc, hS, gal[4], #quad_subs, #LS2_gens, matsize(K_norm)[2], #P_list, S_p);

  all_eqs = matrix(0, #LS2_gens);
  /* Independent local image computation WITHOUT seeding global generators! */
  for(idx=1, #S_p,
    p = S_p[idx];
    lctx = make_local_ctx(bnf, p);
    d_loc = lctx[3];
    fac_p = factorpadic(f, p, if(p==2, 50, 25));
    degs_p = vector(matsize(fac_p)[1], k, poldegree(fac_p[k, 1]));

    qgs = qp_gens(p);
    Q_mat = matrix(d_loc, #qgs);
    for(k=1, #qgs, Q_mat[,k] = local_vec(bnf, lctx, Mod(qgs[k], bnf.pol)));
    dim_Q_img = matrank(Q_mat);
    dim_Hp = d_loc - 2 * dim_Q_img;
    target_img_dim = dim_Hp / 2;
    target_total_dim = dim_Q_img + target_img_dim;

    S_mat = Q_mat;
    prec = if(p == 2, 40, 20);

    /* Search degree-1 Q_p points x0 = num / p^k */
    for(k = 0, 3,
      if(matrank(S_mat) >= target_total_dim, break);
      for(num = -120, 120,
        if(matrank(S_mat) >= target_total_dim, break);
        x0 = num / p^k;
        val = subst(f, x, x0);
        if(val != 0 && issquare(val + O(p^prec)),
          v = local_vec(bnf, lctx, x0 - T);
          cand = concat(S_mat, v);
          if(matrank(cand) > matrank(S_mat), S_mat = cand);
        );
      );
    );
    /* Search degree-2 Q_p divisors u(x) = x^2 + a*x + b */
    for(k = 0, 2,
      if(matrank(S_mat) >= target_total_dim, break);
      for(a_n = -25, 25,
        if(matrank(S_mat) >= target_total_dim, break);
        for(b_n = -25, 25,
          if(matrank(S_mat) >= target_total_dim, break);
          a = a_n / p^k; b = b_n / p^k;
          if(is_quad_square_padic(f, a, b, p, prec),
            v = local_vec(bnf, lctx, T^2 + a*T + b);
            cand = concat(S_mat, v);
            if(matrank(cand) > matrank(S_mat), S_mat = cand);
          );
        );
      );
    );

    got_dim = matrank(S_mat) - dim_Q_img;
    printf("LOCAL|p=%d|degs=%Ps|dim_Lp=%d|dim_Qp_img=%d|dim_Hp=%d|target_img=%d|got_img=%d\n",
      p, degs_p, d_loc, dim_Q_img, dim_Hp, target_img_dim, got_dim);
    if(got_dim != target_img_dim, error(Str("Did not saturate local image at p=", p)));

    K_ann = matker(S_mat~);
    M_loc = matrix(d_loc, #LS2_gens);
    for(j=1, #LS2_gens, M_loc[,j] = local_vec(bnf, lctx, LS2_gens[j]));
    eqs_p = K_ann~ * M_loc;
    all_eqs = matconcat([all_eqs; eqs_p]);
  );

  all_eqs = matconcat([all_eqs; M_norm]);
  Sel_pre = matker(all_eqs);
  Q_in_LS2 = matrix(#LS2_gens, #QS2_gens);
  for(k=1, #QS2_gens,
    q = QS2_gens[k];
    es = bnfisunit(bnf, Mod(q, bnf.pol), U);
    for(j=1, #LS2_gens, Q_in_LS2[j, k] = Mod(lift(es[j]) % 2, 2));
  );

  dim_Sel_pre = matsize(Sel_pre)[2];
  dim_Q_in_LS2 = matrank(Q_in_LS2);
  /* Verify kernel of Q(S,2) -> L(S,2) matches has_quad! */
  if(#QS2_gens - dim_Q_in_LS2 != has_quad,
    error("Mismatch between ker(Q(S,2)->L(S,2)) and quadratic subfield count!")
  );
  if(matrank(all_eqs * Q_in_LS2) != 0, error("Q(S,2) not in Sel_pre!"));
  dim_Sel_fake = dim_Sel_pre - dim_Q_in_LS2;
  ker_true_to_fake = if(has_quad, 0, 1);
  dim_Sel_true = dim_Sel_fake + ker_true_to_fake;

  /* Hostile Self-Check: map known generators into L(S,2) and verify membership + independence */
  Gen_mat = matrix(#LS2_gens, #gen_list);
  gen_in_sel = 1;
  for(gi=1, #gen_list,
    my(g_el = subst(gen_list[gi], x, T));
    gv = to_sunit_vec(bnf, U, P_list, S_p, hS, g_el);
    if(matrank(all_eqs * Mat(gv)) != 0,
      gen_in_sel = 0;
      error(Str("Generator ", gi, " NOT in Sel_fake!"));
    );
    Gen_mat[,gi] = gv;
  );
  gen_rk = matrank(concat(Q_in_LS2, Gen_mat)) - dim_Q_in_LS2;
  printf("SELMER|dim_Sel_pre=%d|dim_Q_in_LS2=%d|dim_Sel_fake=%d|ker_true_to_fake=%d|dim_Sel_true=%d|target_rk=%d|gen_in_sel=%d|gen_fake_rk=%d|n_gens=%d|elapsed_s=%.3f\n",
    dim_Sel_pre, dim_Q_in_LS2, dim_Sel_fake, ker_true_to_fake, dim_Sel_true, target_rk, gen_in_sel, gen_rk, #gen_list, (getwalltime() - t0)/1000.0);
  printf("CURVE_END|%s\n", name);
};
"""


def parse_gp_list(s):
    s = s.strip()
    if s == "[]":
        return []
    inner = s[1:-1].strip()
    if not inner:
        return []
    return [int(x.strip()) for x in inner.split(",")]


def run_single_curve(curve):
    gens_gp = "[" + ", ".join(g["poly_gp"] for g in curve["generators"]) + "]"
    gp_script = (
        GP_CORE
        + f'\naudit_curve("{curve["name"]}", {curve["poly_gp"]}, {curve["target_rank"]}, {gens_gp});\nquit\n'
    )
    t0 = time.time()
    proc = subprocess.run(
        ["gp", "-q"],
        input=gp_script,
        text=True,
        capture_output=True,
        timeout=200,
    )
    wall_s = time.time() - t0
    if proc.returncode != 0 or "***" in proc.stderr or "***" in proc.stdout:
        print(f"ERROR on {curve['name']}:", file=sys.stderr)
        print("STDOUT:", proc.stdout, file=sys.stderr)
        print("STDERR:", proc.stderr, file=sys.stderr)
        raise RuntimeError(f"PARI/GP failed on {curve['name']}")

    rec = {
        "name": curve["name"],
        "f_R": curve["poly_gp"],
        "target_rank": curve["target_rank"],
        "b1_is_inf_diff": curve["b1_is_inf_diff"],
        "generator_labels": [g["label"] for g in curve["generators"]],
        "local_places": [],
        "wall_seconds": round(wall_s, 3),
    }

    for line in proc.stdout.splitlines():
        line = line.strip()
        if line.startswith("META|"):
            kv = dict(part.split("=", 1) for part in line.split("|")[1:])
            rec["bnfcertify"] = int(kv["cert"])
            rec["signature"] = [int(kv["r1"]), int(kv["r2"])]
            rec["class_number"] = int(kv["h"])
            rec["class_group_cyc"] = parse_gp_list(kv["h_cyc"])
            rec["S_class_number"] = int(kv["hS"])
            rec["galois_group"] = kv["gal"]
            rec["num_quadratic_subfields"] = int(kv["n_quad"])
            rec["dim_L_S_2"] = int(kv["dim_LS2"])
            rec["dim_ker_norm"] = int(kv["dim_kerN"])
            rec["num_primes_above_S"] = int(kv["n_P_S"])
            rec["bad_primes_S"] = parse_gp_list(kv["S"])
            # Real place check: since r1 <= 2 and a6 > 0, H_infty = 0 and J(R)/2J(R) = 0
            assert rec["signature"][0] <= 2, f"Unexpected r1={rec['signature'][0]}"
            rec["real_place"] = {
                "r1": rec["signature"][0],
                "r2": rec["signature"][1],
                "dim_H_infty": 0,
                "dim_J_R_mod_2": 0,
                "note": "r1 <= 2 and a6 > 0 => C(R) has <= 1 component => J(R) connected => J(R)/2J(R) = 0 and H_infty = 0",
            }
        elif line.startswith("LOCAL|"):
            kv = dict(part.split("=", 1) for part in line.split("|")[1:])
            rec["local_places"].append(
                {
                    "p": int(kv["p"]),
                    "factor_degrees": parse_gp_list(kv["degs"]),
                    "dim_Lp_mod_sq": int(kv["dim_Lp"]),
                    "dim_Qp_img": int(kv["dim_Qp_img"]),
                    "dim_Hp": int(kv["dim_Hp"]),
                    "target_local_img_dim": int(kv["target_img"]),
                    "achieved_local_img_dim": int(kv["got_img"]),
                    "saturated": int(kv["got_img"]) == int(kv["target_img"]),
                }
            )
        elif line.startswith("SELMER|"):
            kv = dict(part.split("=", 1) for part in line.split("|")[1:])
            rec["dim_Sel_pre"] = int(kv["dim_Sel_pre"])
            rec["dim_Q_S_2_img"] = int(kv["dim_Q_in_LS2"])
            rec["dim_Sel_fake"] = int(kv["dim_Sel_fake"])
            rec["dim_ker_true_to_fake"] = int(kv["ker_true_to_fake"])
            rec["dim_Sel_true"] = int(kv["dim_Sel_true"])
            rec["generators_all_in_Sel_fake"] = bool(int(kv["gen_in_sel"]))
            rec["generators_fake_F2_rank"] = int(kv["gen_fake_rk"])
            rec["num_fake_generators_tested"] = int(kv["n_gens"])
            rec["gp_elapsed_seconds"] = float(kv["elapsed_s"])

    # Strict assertions
    assert rec["bnfcertify"] == 1
    assert all(lp["saturated"] for lp in rec["local_places"])
    assert rec["generators_all_in_Sel_fake"] is True
    assert rec["generators_fake_F2_rank"] == rec["num_fake_generators_tested"]
    assert rec["dim_Sel_fake"] == rec["generators_fake_F2_rank"]
    assert rec["dim_Sel_true"] == rec["target_rank"]

    rec["exact_rank_proved"] = rec["dim_Sel_true"] == rec["target_rank"]
    rec["sha_2_trivial"] = rec["exact_rank_proved"]
    rec["verdict"] = (
        f"UNCONDITIONALLY PROVED rank J({rec['name']})(Q) = {rec['target_rank']} "
        f"(bnfcertify=1, zero GRH; dim Sel^(2)_fake={rec['dim_Sel_fake']}, "
        f"ker_dim={rec['dim_ker_true_to_fake']}, dim Sel^(2)_true={rec['dim_Sel_true']}, "
        f"Sha[2]=0, hostile generator self-check {rec['generators_fake_F2_rank']}/{rec['num_fake_generators_tested']} PASS)"
    )
    return rec


def main():
    t_total = time.time()
    print("=" * 92)
    print("WAVE 62 TRACK 1: UNCONDITIONAL STOLL 2-DESCENT ON ALL 7 CURVES OF k = 5 (PARI/GP)")
    print("Zero GRH (bnfcertify == 1 required), Independent Local Image Saturation, Hostile Self-Check")
    print("=" * 92)

    results = []
    for curve in CURVES:
        rec = run_single_curve(curve)
        results.append(rec)
        loc_str = ", ".join(
            f"p={lp['p']}:{lp['achieved_local_img_dim']}/{lp['target_local_img_dim']}"
            for lp in rec["local_places"]
        )
        print(
            f"{rec['name']:7s} | cert={rec['bnfcertify']} | (r1,r2)=({rec['signature'][0]},{rec['signature'][1]}) | "
            f"h={rec['class_number']:2d} | dim L(S,2)={rec['dim_L_S_2']:2d} | "
            f"Sel_fake={rec['dim_Sel_fake']} | ker={rec['dim_ker_true_to_fake']} | "
            f"Sel_true={rec['dim_Sel_true']}/{rec['target_rank']} | "
            f"gens={rec['generators_fake_F2_rank']}/{rec['num_fake_generators_tested']} | "
            f"{rec['gp_elapsed_seconds']:5.2f}s"
        )
        print(f"        | local_imgs: {loc_str}")

    total_s = round(time.time() - t_total, 3)
    all_pass = all(r["exact_rank_proved"] and r["bnfcertify"] == 1 for r in results)

    report = {
        "audit": "w62_t1_k5_2selmer_rank_audit",
        "method": "Unconditional Stoll 2-descent via PARI/GP (bnfcertify == 1, zero GRH)",
        "all_7_proved_unconditionally": all_pass,
        "total_wall_seconds": total_s,
        "curves": results,
    }

    with open(REPORT_PATH, "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)

    print("=" * 92)
    print(f"ALL 7/7 CURVES UNCONDITIONALLY PROVED (bnfcertify=1, zero GRH): {all_pass}")
    print(f"Total wall time: {total_s:.2f}s | Report saved: {REPORT_PATH}")
    print("=" * 92)
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
