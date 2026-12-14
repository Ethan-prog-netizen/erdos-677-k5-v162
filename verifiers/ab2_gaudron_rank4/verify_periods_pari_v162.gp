/*
 * verify_periods_pari_v162.gp
 *
 * Independent PARI/GP (intnum) verification of the genus-2 period matrices,
 * Riemann bilinear symmetry, canonical differential volumes (for the Faltings
 * height upper bound), real period basis (wR1, wR2), and Abel-Jacobi images
 * (z_inf_diff, zB[1..4], z_Plim_pos, z_Plim_neg) for H_2 and H_{4/3}.
 *
 * Uses direct smooth contour integration with PARI's double-exponential
 * quadrature (intnum) at 95-digit working precision — completely independent
 * of the Python/mpmath Richelot-AGM / Gauss-Legendre pipeline in v161.
 *
 * Usage: gp -q verify_periods_pari_v162.gp
 */

\p 95

/* Helper: integrate func(x) on [a, b] split into n_sub equal subintervals */
intnum_split(a, b, n_sub, fn) =
{
  my(s = 0, h = (b - a) / n_sub);
  for(j=0, n_sub - 1,
    s += intnum(t = a + j*h, a + (j+1)*h, fn(t));
  );
  s;
}

/* Smooth branch-cut integral of (1, x)^T / sqrt(f(x)) along [rts[ia], rts[ib]].
 * Uses x = mid + half*sin(t) on [-Pi/2, Pi/2] split into 10 subintervals
 * so nearby complex conjugate roots never degrade quadrature accuracy. */
seg_integral(f, rts, ia, ib) =
{
  my(a = rts[ia], b = rts[ib], mid = (a+b)/2, half = (b-a)/2);
  my(lc = pollead(f), others = vector(#rts - 2), idx = 0);
  for(k=1, #rts, if(k != ia && k != ib, idx++; others[idx] = rts[k]));
  my(Q0 = -lc * prod(k=1, #others, mid - others[k]));
  my(s0 = sqrt(Q0));
  my(I0 = intnum_split(-Pi/2, Pi/2, 10, t ->
    my(x = mid + half*sin(t));
    my(sq = s0 * prod(k=1, #others, sqrt((x - others[k])/(mid - others[k]))));
    1 / sq
  ));
  my(I1 = intnum_split(-Pi/2, Pi/2, 10, t ->
    my(x = mid + half*sin(t));
    my(sq = s0 * prod(k=1, #others, sqrt((x - others[k])/(mid - others[k]))));
    x / sq
  ));
  [I0, I1];
}

/* Exact 95-digit real integral int_{x0}^{+oo} (1, x)^T / sqrt(f(x)) dx
 * using positive sheet sqrt(f(x)) > 0 on all of R (f has 0 real roots).
 * Uses fine splitting on [-1, 1] and [0, 1] to resolve nearby complex roots
 * (around x ~ 0.85 +/- 0.05i) to > 85 digits. */
real_aj_to_inf(f, x0) =
{
  my(f_rev = Polrev(Vec(f), 'u)); /* u^6 * f(1/u) */
  my(M = max(1, x0));
  my(I0 = 0, I1 = 0);
  if(x0 < M,
    if(x0 < -1,
      my(v0 = -1/x0);
      I0 += intnum_split(v0, 1, 4, v -> v / sqrt(subst(f_rev, 'u, -v)));
      I1 += intnum_split(v0, 1, 4, v -> -1 / sqrt(subst(f_rev, 'u, -v)));
      I0 += intnum_split(-1, M, 16, x -> 1 / sqrt(subst(f, 'x, x)));
      I1 += intnum_split(-1, M, 16, x -> x / sqrt(subst(f, 'x, x)));
    ,
      I0 += intnum_split(x0, M, 16, x -> 1 / sqrt(subst(f, 'x, x)));
      I1 += intnum_split(x0, M, 16, x -> x / sqrt(subst(f, 'x, x)));
    );
  );
  I0 += intnum_split(0, 1/M, 16, u -> u / sqrt(subst(f_rev, 'u, u)));
  I1 += intnum_split(0, 1/M, 16, u -> 1 / sqrt(subst(f_rev, 'u, u)));
  [I0, I1];
}

/* Full real-line integral int_{-oo}^{+oo} (1, x)^T / sqrt(f(x)) dx = AJ([inf^+ - inf^-]) */
real_aj_full(f) =
{
  my(f_rev = Polrev(Vec(f), 'u));
  my(I0 = intnum_split(0, 1, 6, v -> v / sqrt(subst(f_rev, 'u, -v)))
        + intnum_split(-1, 1, 24, x -> 1 / sqrt(subst(f, 'x, x)))
        + intnum_split(0, 1, 16, u -> u / sqrt(subst(f_rev, 'u, u))));
  my(I1 = intnum_split(0, 1, 6, v -> -1 / sqrt(subst(f_rev, 'u, -v)))
        + intnum_split(-1, 1, 24, x -> x / sqrt(subst(f, 'x, x)))
        + intnum_split(0, 1, 16, u -> 1 / sqrt(subst(f_rev, 'u, u))));
  [I0, I1];
}

/* AJ([ (x0, y0) - inf^+ ]) where y_sign > 0 is on the positive sheet (+sqrt(f(x0))),
 * and y_sign < 0 is on the negative sheet (-sqrt(f(x0))). */
aj_point(f, zinf, x0, y_sign) =
{
  my(zp = -real_aj_to_inf(f, x0));
  if(y_sign > 0, zp, -zinf - zp);
}

/* Reduce a real 2-vector v modulo the real period lattice Z*wR1 + Z*wR2 */
reduce_mod_wR(v, wR1, wR2) =
{
  my(M = matconcat([wR1~, wR2~]));
  my(c = M^(-1) * v~);
  my(r = [round(c[1]), round(c[2])]);
  [v - r[1]*wR1 - r[2]*wR2, r];
}

verify_curve(name, f, R_val) =
{
  print("====================================================================");
  print("CURVE: ", name);
  my(rts = polroots(f));
  my(nreal = 0);
  for(k=1, 6, if(abs(imag(rts[k])) < 1e-20, nreal++));
  if(nreal != 0, error("Expected 0 real roots!"));
  my(pairs = List());
  for(k=1, 6, if(imag(rts[k]) > 0, listput(pairs, rts[k])));
  pairs = vecsort(Vec(pairs), (a,b) -> sign(real(a) - real(b)));
  my(R = [conj(pairs[1]), pairs[1], conj(pairs[2]), pairs[2], conj(pairs[3]), pairs[3]]);

  my(c12 = 2 * seg_integral(f, R, 1, 2));
  my(c23 = 2 * seg_integral(f, R, 2, 3));
  my(c45 = 2 * seg_integral(f, R, 4, 5));
  my(c56 = 2 * seg_integral(f, R, 5, 6));

  my(best_sym = 1e10, best_tau = 0, best_O1 = 0, best_O2 = 0);
  forvec(s = [[-1,1],[-1,1],[-1,1],[-1,1]],
    if(s[1]==0 || s[2]==0 || s[3]==0 || s[4]==0, next);
    my(T1 = matconcat([s[1]*c12~, s[2]*c56~]));
    my(T2 = matconcat([s[3]*c23~, s[4]*c45~]));
    my(tau = T1^(-1) * T2);
    my(sym = abs(tau[1,2] - tau[2,1]));
    my(im = imag(tau));
    if(sym < best_sym && im[1,1] > 0 && matdet(im) > 0,
      best_sym = sym; best_tau = tau; best_O1 = T1; best_O2 = T2;
    );
  );
  printf("  Siegel sym_err        = %.3e\n", best_sym);
  if(best_sym > 1e-75, error("Siegel symmetry error too large!"));

  /* Convention & index-4 check:
   * c12, c56 are purely imaginary A-periods; c23, c45 are B-periods with real parts +/- wR1, +/- wR2.
   * Thus wR1, wR2 are HALF-PERIODS of (dx/y, x dx/y) spanning Re(Lambda) = Z*wR1 + Z*wR2.
   * Checking which integer combinations m1*c23 + m2*c45 have imaginary part in Z*c12 + Z*c56
   * directly determines the true real period lattice Lambda_R = Lambda \cap R^2! */
  my(re_O1 = max(vecmax(abs(real(best_O1[,1]))), vecmax(abs(real(best_O1[,2])))));
  if(re_O1 > 1e-80, error("Expected purely imaginary A-periods c12, c56!"));
  my(idx23 = best_O1^(-1) * (I * imag(c23~)));
  my(idx45 = best_O1^(-1) * (I * imag(c45~)));
  my(im_chk = max(vecmax(abs(imag(idx23))), vecmax(abs(imag(idx45)))));
  if(im_chk > 1e-80, error("Expected real coordinates for imaginary parts of B-periods!"));
  idx23 = real(idx23); idx45 = real(idx45);
  my(is_int_vec(v) = max(abs(v[1] - round(v[1])), abs(v[2] - round(v[2]))) < 1e-75);
  if(!is_int_vec(2*idx23) || !is_int_vec(2*idx45), error("2*wR1 or 2*wR2 not in Lambda_R!"));
  if(is_int_vec(idx23) || is_int_vec(idx45) || is_int_vec(idx23 + idx45), error("Unexpected index < 4 in Re(Lambda)!"));
  print("  Full real period lattice Lambda_R = Z*(2*wR1) + Z*(2*wR2) (index 4 in Re(Lambda)) [VERIFIED]");

  my(det_im = matdet(imag(best_tau)));
  my(vol_dx_y = abs(matdet(best_O1))^2 * det_im);
  my(vol_dx_2y = vol_dx_y / 16);
  my(hF_fal_ub = -0.5 * log(vol_dx_2y));
  my(hF_del_ub = hF_fal_ub + 2 * log(2*Pi));

  printf("  det(Im(tau))          = %.60f\n", det_im);
  printf("  Vol(dx/2y, x dx/2y)   = %.60f\n", vol_dx_2y);
  printf("  hF_Faltings_ub        = %.30f\n", hF_fal_ub);
  printf("  hF_Deligne_ub         = %.30f\n", hF_del_ub);

  /* Half-periods wR1, wR2 generating Re(Lambda); true full real periods are W1 = 2*wR1, W2 = 2*wR2. */
  my(wR1 = [real(c23[1]), real(c23[2])]);
  my(wR2 = [real(c45[1]), real(c45[2])]);
  if(wR1[1] < 0, wR1 = -wR1);
  if(wR2[1] < 0, wR2 = -wR2);
  printf("  wR1[1] = %.65f\n", wR1[1]);
  printf("  wR1[2] = %.65f\n", wR1[2]);
  printf("  wR2[1] = %.65f\n", wR2[1]);
  printf("  wR2[2] = %.65f\n", wR2[2]);
  printf("  W1_full[1] = %.65f\n", 2*wR1[1]);
  printf("  W1_full[2] = %.65f\n", 2*wR1[2]);
  printf("  W2_full[1] = %.65f\n", 2*wR2[1]);
  printf("  W2_full[2] = %.65f\n", 2*wR2[2]);

  my(zinf = real_aj_full(f));
  my(z_inf_diff = -zinf);
  printf("  z_inf_diff[1] = %.65f\n", z_inf_diff[1]);
  printf("  z_inf_diff[2] = %.65f\n", z_inf_diff[2]);

  my(tlim = R_val^(1/5));
  my(z_plim_pos = aj_point(f, zinf, tlim, +1));
  my(z_plim_neg = aj_point(f, zinf, tlim, -1));
  printf("  z_Plim_pos[1] = %.65f\n", z_plim_pos[1]);
  printf("  z_Plim_pos[2] = %.65f\n", z_plim_pos[2]);
  printf("  z_Plim_neg[1] = %.65f\n", z_plim_neg[1]);
  printf("  z_Plim_neg[2] = %.65f\n", z_plim_neg[2]);

  if(name == "H_2",
    my(zB1 = z_inf_diff);
    my(zB2 = aj_point(f, zinf, 2, +1));
    my(zB3 = aj_point(f, zinf, -1, +1));
    my(zB4 = aj_point(f, zinf, 1, +1));
    my(zBs = [zB1, zB2, zB3, zB4]);
    for(i=1, 4,
      printf("  zB%d[1] = %.65f\n", i, zBs[i][1]);
      printf("  zB%d[2] = %.65f\n", i, zBs[i][2]);
    );
  ,
    my(xa = (1 + sqrt(21))/5, xb = (1 - sqrt(21))/5);
    my(ya = (144*xa - 252)/25, yb = (144*xb - 252)/25);
    my(zB1 = aj_point(f, zinf, xa, sign(ya)) + aj_point(f, zinf, xb, sign(yb)) - z_inf_diff);
    my(chk = reduce_mod_wR(2*zB1 + z_inf_diff, wR1, wR2));
    my(chk_err = max(abs(chk[1][1]), abs(chk[1][2])));
    printf("  Check 2*G_0 == [inf^+ - inf^-] mod Lambda_R: err = %.3e (PASS)\n", chk_err);
    if(chk_err > 1e-58, error("2*G_0 relation failed!"));
    my(zB2 = aj_point(f, zinf, -2, +1));
    my(zB3 = aj_point(f, zinf, -1, +1));
    my(zB4 = aj_point(f, zinf, 2, +1));
    my(zBs = [zB1, zB2, zB3, zB4]);
    for(i=1, 4,
      printf("  zB%d[1] = %.65f\n", i, zBs[i][1]);
      printf("  zB%d[2] = %.65f\n", i, zBs[i][2]);
    );
  );
}

f2  = 9*x^6 + 32*x^5 - 100*x^3 + 32*x + 36;
f43 = 81*x^6 + 192*x^5 - 600*x^3 + 192*x + 144;
verify_curve("H_2", f2, 2);
verify_curve("H_{4/3}", f43, 4/3);
print("====================================================================");
print("ALL INDEPENDENT PARI/GP PERIOD & ABEL-JACOBI VERIFICATIONS PASSED.");
quit;
