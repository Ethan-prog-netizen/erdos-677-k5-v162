\\ Independent PARI/GP verification of H_2 Kummer surface K, exact duplication
\\ quartics delta_0..delta_3, all 10 entries of the 4x4 Neron-Tate height pairing
\\ matrix H via 60-step Stoll local heights at 110-digit precision, and Sylvester
\\ positivity of both H - 0.06531*I_4 and H - 0.06400*I_4.
\\
\\ Usage (from repo root): gp -q verifiers/ab2_gaudron_rank4/verify_h2_heights_pari.gp

default(realprecision, 110);

read("certificates/h2_kummer_duplication_quartics_exact.txt");

eval_delta(v) = [delta_0(v[1],v[2],v[3],v[4]), delta_1(v[1],v[2],v[3],v[4]), delta_2(v[1],v[2],v[3],v[4]), delta_3(v[1],v[2],v[3],v[4])];
f2(x) = 9*x^6 + 32*x^5 - 100*x^3 + 32*x + 36;

poly_coeffs(P) = {
  my(c = List());
  if(type(P) == "t_INT", return([P]));
  for(i = 0, poldegree(P),
    my(ci = polcoeff(P, i));
    if(ci != 0,
      my(sub = poly_coeffs(ci));
      for(j = 1, #sub, listput(c, sub[j]));
    );
  );
  Vec(c);
};

proj_eq(u, v) = {
  my(iu = 0);
  for(i = 1, 4, if(u[i] != 0, iu = i; break));
  if(iu == 0 || v[iu] == 0, return(0));
  for(i = 1, 4, if(u[i]*v[iu] != v[i]*u[iu], return(0)));
  return(1);
};

mu_p(v_init, p, n_steps=60) = {
  my(M = 800, modp = p^M, v = v_init, total = 0.0, g0, w, e, sume = 0);
  g0 = content(v);
  v = v / g0;
  for(n = 1, n_steps,
    w = eval_delta(v);
    e = vecmin(vector(4, k, if(w[k] == 0, M, valuation(w[k], p))));
    sume += e;
    if(sume + 20 >= M, error("p-adic precision budget exceeded!"));
    if(e > 0, total += e * log(p) / 4^n);
    v = vector(4, k, (w[k] / p^e) % modp);
  );
  return(total);
};

mu_inf(v_init, n_steps=60) = {
  my(v = v_init * 1.0, m0, total = 0.0, w, m);
  m0 = vecmax(apply(abs, v));
  v = v / m0;
  for(n = 1, n_steps,
    w = eval_delta(v);
    m = vecmax(apply(abs, w));
    total += log(m) / 4^n;
    v = w / m;
  );
  return(total);
};

stoll_height(v_init, bad_primes, n_steps=60) = {
  my(g0 = content(v_init), v = v_init / g0, h_naive, corr_inf, corr_fin = 0.0);
  h_naive = log(vecmax(apply(abs, v)) * 1.0);
  corr_inf = mu_inf(v, n_steps);
  for(idx = 1, #bad_primes,
    corr_fin += mu_p(v, bad_primes[idx], n_steps);
  );
  return(h_naive + corr_inf - corr_fin);
};

check_sylvester(M_mat, mu_str, mu_val) = {
  my(A = M_mat - mu_val * matid(4));
  printf("  Sylvester minors of H - %s*I_4:\n", mu_str);
  for(k = 1, 4,
    my(mk = matdet(A[1..k, 1..k]));
    if(mk <= 0, error("Sylvester minor non-positive!"));
    printf("    M_%d = %.15e > 0 [PASS]\n", k, mk);
  );
};

{
  \\ 1. Symbolic check of Kummer surface K(0, 1, x, 18*x^3 + 32*x^2 + 6*y) == 0 mod (y^2 - f_2(x))
  my(K_sub = K_H2(0, 1, x, 18*x^3 + 32*x^2 + 6*y));
  my(K_rem = subst(K_sub, y, Mod(y, y^2 - f2(x))));
  if(K_rem != 0, error("Kummer surface identity failed!"));
  print("[PARI 1/5] Kummer surface K(0,1,x,18x^3+32x^2+6y) == 0 mod (y^2 - f_2(x)) [PASS]");

  \\ 2. Check delta(0,0,0,1) = (0,0,0,1), primitive gcd = 1, and L1 norms / M_delta
  if(eval_delta([0, 0, 0, 1]) != [0, 0, 0, 1], error("delta(O) != O!"));
  my(all_c = List(), l1s = vector(4));
  my(Ps = [delta_0(k1,k2,k3,k4), delta_1(k1,k2,k3,k4), delta_2(k1,k2,k3,k4), delta_3(k1,k2,k3,k4)]);
  for(i = 1, 4,
    my(cs = poly_coeffs(Ps[i]));
    l1s[i] = vecsum(apply(abs, cs));
    for(j = 1, #cs, listput(all_c, cs[j]));
  );
  if(content(Vec(all_c)) != 1, error("gcd(delta coeffs) != 1!"));
  if(l1s != [8177360, 28715604, 15196532, 778792385], error("L1 norms mismatch!"));
  print("[PARI 2/5] delta(O)=O, gcd=1, L1=", l1s, ", M_delta=", vecmax(l1s), " [PASS]");

  \\ 3. Check K(P)=0 for all 10 points and projective Cantor doubling delta(B_i) ~ 2*B_i
  my(pts_B = [[0, 0, 9, 256], [0, 1, 2, 452], [0, 1, -1, 68], [0, 1, 1, 68]]);
  my(pts_2B = [[217242, 153171, -105876, 9442412], [353, -1528, -2884, -193760], [26, -7, -10, 2276], [2, -5, 2, -20]]);
  my(pts_sum = [[1575, -6248, 9797, 5216], [1071, -2323, -5066, -234860], [45, 173, -34, 8596], [28, -119, 145, -3868], [20, -75, -77, -3948], [8, -9, -26, -612]]);
  for(i = 1, 4,
    if(K_H2(pts_B[i][1], pts_B[i][2], pts_B[i][3], pts_B[i][4]) != 0, error("K(B_i) != 0"));
    if(!proj_eq(eval_delta(pts_B[i]), pts_2B[i]), error("delta(B_i) != 2*B_i"));
  );
  for(i = 1, 6,
    if(K_H2(pts_sum[i][1], pts_sum[i][2], pts_sum[i][3], pts_sum[i][4]) != 0, error("K(B_i+B_j) != 0"));
  );
  print("[PARI 3/5] K(P)=0 for all 10 points and projective Cantor doubling delta(B_i)=2B_i (i=1..4) [PASS]");

  \\ 4. Compute 4x4 height matrix H via 60-step Stoll local heights at 110-digit precision
  my(disc_f2 = poldisc(f2(x)));
  my(bad_primes = factor(abs(2 * disc_f2))[,1]~);
  print("  Bad primes dividing 2*disc(f_2): ", bad_primes);
  my(h_diag = vector(4, i, stoll_height(pts_B[i], bad_primes, 60)));
  my(H = matrix(4, 4));
  for(i = 1, 4, H[i, i] = h_diag[i]);
  my(idx_s = 0);
  for(i = 1, 4,
    for(j = i + 1, 4,
      idx_s++;
      my(hij = stoll_height(pts_sum[idx_s], bad_primes, 60));
      H[i, j] = (hij - h_diag[i] - h_diag[j]) / 2;
      H[j, i] = H[i, j];
    );
  );
  print("[PARI 4/5] 4x4 Neron-Tate Height Matrix H (60-step Stoll, 40 digits):");
  for(i = 1, 4,
    for(j = i, 4,
      printf("  H[%d,%d] = %.40f\n", i, j, H[i, j]);
    );
  );
  my(R_G = matdet(H));
  my(eigs = vecsort(qfjacobi(H)[1]));
  printf("  det(H) = R_G  = %.20f\n", R_G);
  printf("  eigenvalues   = [%.15f, %.15f, %.15f, %.15f]\n", eigs[1], eigs[2], eigs[3], eigs[4]);

  \\ 5. Sylvester leading principal minors for BOTH mu = 0.06531 and wide-margin mu = 0.06400
  check_sylvester(H, "0.06531", 6531/100000);
  check_sylvester(H, "0.06400", 64/1000);
  print("[PARI 5/5] ALL INDEPENDENT PARI/GP HEIGHT & SYLVESTER CHECKS PASSED.");
}
quit;
