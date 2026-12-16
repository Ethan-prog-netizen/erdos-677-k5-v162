/-
Erdos677K5ElementaryReduction.lean
Pure-Init Lean 4.14.0 formal certificate module (Module #66):
  Elementary Reduction & Exact {2,3}-Valuation Profile Algebra for k = 5
  (Bridging M(n, 5) = M(m, 5) Directly to the Exact 7 Genus-2 Curve Ratios
  H_{4/3}, H_{3/2}, H_2, H_3, H_4, H_6, H_{12} in k5_all7_curves_verified.json).

  - Section 1 (14 theorems): Exact pairwise GCD bounds and prime-separation
    for 5 consecutive integers {n+1, ..., n+5}. Formalizes `gcd(a, a+d) = gcd(a, d)`,
    exact step-1/2/3/4 divisibility, `gcd(n+i, n+j) | (j - i)` for 1 <= i < j <= 5,
    `gcd(n+i, n+j) <= 4` and `gcd(n+i, n+j) | 12`, prime separation showing no prime
    p >= 5 divides two distinct terms of {n+1, ..., n+5}, and positivity of `prod5`
    and `lcm5`.
  - Section 2 (20 theorems): Step-by-step LCM/GCD factorization and exact
    {2,3}-valuation profile mod 12 / mod 24. Formalizes the exact telescopic identity
    `prod5 n = g2 n * g3 n * g4 n * g5 n * lcm5 n`, closed-form formulas for each
    individual step GCD `g2, g3, g4, g5`, the master exact identity
    `prod5 n = D_k5 n * lcm5 n` and `prod5 n / lcm5 n = D_k5 n`, period-12 and
    period-24 invariance, the complete mod-12 lookup table `[2, 12, 6, 8, 6, 12, 2,
    24, 6, 4, 6, 24]`, and exact divisor/range bounds (`D_k5 n ∈ {2, 4, 6, 8, 12, 24}`,
    `D_k5 n | 24`, `D_two n | 8`, `D_three n | 3`).
  - Section 3 (14 theorems): Cross-multiplication, strict monotonicity, and exact
    7-ratio classification. Proves `lcm5 n = lcm5 m -> prod5 m * D_k5 n = prod5 n * D_k5 m`,
    strict monotonicity `n + 5 <= m -> prod5 n < prod5 m`, strict excess inequality
    `D_k5 n < D_k5 m` (immediately ruling out R <= 1, D(n) = 24, D(m) = 2, and
    `n % 12 = m % 12`), the exact 7-ratio classification `R ∈ {4/3, 3/2, 2, 3, 4, 6, 12}`,
    coprimality and pairwise distinctness of all 7 reduced pairs `(r, s)`, and
    global ratio envelope `4/3 <= prod5 m / prod5 n <= 12`.
  - Section 4 (12 theorems): Midpoint quintic and exact homogeneous genus-2
    discriminant reduction. Formalizes `prod5 n = P5_int (n + 3)` with
    `P5_int x = x^5 - 5x^3 + 4x`, odd symmetry, exact quadratic reduction in `x^2`
    from `s * P5_int y = r * P5_int x` and `q * y = p * x`, completing-the-square
    and the exact homogeneous discriminant identity
    `B^2 - 4*A*C = q^4 * F_hom r s p q`, the master lift from `s * prod5 m = r * prod5 n`
    to `W^2 = q^4 * F_hom r s p q`, dehomogenization `F_hom r s t 1 = f_curve r s t`,
    degree-6 homogeneity, sum-of-squares decomposition
    `f_curve r s t = (3*s*t^3 - 3*r)^2 + 16*r*s*t*(t^2 - 1)^2`, and strict positivity
    for `t >= 0`.
  - Section 5 (12 theorems): Exact instantiation of all 7 genus-2 curves
    `H_2, H_{4/3}, H_3, H_{3/2}, H_4, H_6, H_{12}` matching `k5_all7_curves_verified.json`
    coefficient-for-coefficient, universal rational points `(0, ±3r)`, `(1, ±3(r-s))`,
    `(-1, ±3(r+s))`, verification of the `H_2` Mordell-Weil generator `B2 = (2, 30)`,
    and the end-to-end master theorem `K5ER_master_lcm5_to_all7_curves` directly
    reducing `lcm5 n = lcm5 m` (`n + 5 <= m`) to the 7 homogeneous genus-2 curve
    equations.

Verification guarantees:
- Pure-Init standalone module (zero external imports).
- Constructive proofs only (zero forbidden tokens).
- Compiles cleanly under `lean -DwarningAsError=true` with zero warnings.
- Every public theorem has minimal kernel dependencies (`[]` or `[propext]`).
-/

namespace Erdos677K5ElementaryReduction

/-! ==========================================================================
§0. Core Pure-Init Definitions & Private Constructive Arithmetic Helpers
========================================================================== -/

/-- Product of 5 consecutive integers `(n+1)(n+2)(n+3)(n+4)(n+5)`. -/
def prod5 (n : Nat) : Nat :=
  (n + 1) * (n + 2) * (n + 3) * (n + 4) * (n + 5)

/-- Cumulative LCMs of `(n+1)..(n+k)` for `k = 2, 3, 4, 5`. -/
def L2 (n : Nat) : Nat := Nat.lcm (n + 1) (n + 2)
def L3 (n : Nat) : Nat := Nat.lcm (L2 n) (n + 3)
def L4 (n : Nat) : Nat := Nat.lcm (L3 n) (n + 4)
def lcm5 (n : Nat) : Nat := Nat.lcm (L4 n) (n + 5)

/-- Step-by-step GCD factors in the telescopic LCM identity. -/
def g2 (n : Nat) : Nat := Nat.gcd (n + 1) (n + 2)
def g3 (n : Nat) : Nat := Nat.gcd (L2 n) (n + 3)
def g4 (n : Nat) : Nat := Nat.gcd (L3 n) (n + 4)
def g5 (n : Nat) : Nat := Nat.gcd (L4 n) (n + 5)

/-- Primality predicate in Pure-Init. -/
def IsPrime (p : Nat) : Prop :=
  2 ≤ p ∧ ∀ d, d ∣ p → d = 1 ∨ d = p

/-- Exact 2-adic excess factor `D_2(n)` determined by `n mod 4`. -/
def D_two (n : Nat) : Nat :=
  match n % 4 with
  | 0 => 2
  | 1 => 4
  | 2 => 2
  | _ => 8

/-- Exact 3-adic excess factor `D_3(n)` determined by `n mod 3`. -/
def D_three (n : Nat) : Nat :=
  match n % 3 with
  | 0 => 1
  | _ => 3

/-- Exact total excess factor `D(n) = prod5(n) / lcm5(n) = D_2(n) * D_3(n)`. -/
def D_k5 (n : Nat) : Nat := D_two n * D_three n

/-- Midpoint quintic `P5_int x = x * (x^2 - 1) * (x^2 - 4)`. -/
def P5_int (x : Int) : Int :=
  x * (x * x - 1) * (x * x - 4)

/-- Homogeneous sextic polynomial `F_hom r s p q` of degree 6 in `(p, q)`. -/
def F_hom (r s p q : Int) : Int :=
  9 * (s * s) * (p * p * p * p * p * p)
  + 16 * (r * s) * (p * p * p * p * p * q)
  - 50 * (r * s) * (p * p * p * q * q * q)
  + 16 * (r * s) * (p * q * q * q * q * q)
  + 9 * (r * r) * (q * q * q * q * q * q)

/-- Affine sextic curve polynomial `f_curve r s t = F_hom r s t 1`. -/
def f_curve (r s t : Int) : Int :=
  9 * (s * s) * (t * t * t * t * t * t)
  + 16 * (r * s) * (t * t * t * t * t)
  - 50 * (r * s) * (t * t * t)
  + 16 * (r * s) * t
  + 9 * (r * r)

/-- The 7 exact genus-2 curve models from `k5_all7_curves_verified.json`. -/
def f_H2 (t : Int) : Int :=
  9 * (t * t * t * t * t * t) + 32 * (t * t * t * t * t) - 100 * (t * t * t) + 32 * t + 36

def f_H4_3 (t : Int) : Int :=
  81 * (t * t * t * t * t * t) + 192 * (t * t * t * t * t) - 600 * (t * t * t) + 192 * t + 144

def f_H3 (t : Int) : Int :=
  9 * (t * t * t * t * t * t) + 48 * (t * t * t * t * t) - 150 * (t * t * t) + 48 * t + 81

def f_H3_2 (t : Int) : Int :=
  36 * (t * t * t * t * t * t) + 96 * (t * t * t * t * t) - 300 * (t * t * t) + 96 * t + 81

def f_H4 (t : Int) : Int :=
  9 * (t * t * t * t * t * t) + 64 * (t * t * t * t * t) - 200 * (t * t * t) + 64 * t + 144

def f_H6 (t : Int) : Int :=
  9 * (t * t * t * t * t * t) + 96 * (t * t * t * t * t) - 300 * (t * t * t) + 96 * t + 324

def f_H12 (t : Int) : Int :=
  9 * (t * t * t * t * t * t) + 192 * (t * t * t * t * t) - 600 * (t * t * t) + 192 * t + 1296

/-- Private helper: if `d ∣ a` and `d ∣ a + b`, then `d ∣ b`. -/
private theorem dvd_of_dvd_add_left {d a b : Nat} (ha : d ∣ a) (hab : d ∣ a + b) : d ∣ b := by
  rcases ha with ⟨x, rfl⟩
  rcases hab with ⟨y, hy⟩
  refine ⟨y - x, ?_⟩
  rw [Nat.mul_sub_left_distrib]
  have h2 : d * y - d * x = b := by
    rw [← hy, Nat.add_sub_cancel_left]
  exact h2.symm

/-- Private helper: `d ∣ 1 → d = 1`. -/
private theorem eq_one_of_dvd_one {d : Nat} (h : d ∣ 1) : d = 1 :=
  Nat.dvd_antisymm h (Nat.one_dvd d)

/-- Private helper: Euclid's lemma in Pure-Init: `gcd a b = 1 → a ∣ b * c → a ∣ c`. -/
private theorem dvd_of_coprime_mul_left {a b c : Nat} (hcop : Nat.gcd a b = 1) (hdvd : a ∣ b * c) :
    a ∣ c := by
  have h1 : a ∣ Nat.gcd (a * c) (b * c) := Nat.dvd_gcd (Nat.dvd_mul_right a c) hdvd
  rw [Nat.gcd_mul_right, hcop, Nat.one_mul] at h1
  exact h1

/-- Private helper: if `d ∣ a` and `gcd a b = 1`, then `gcd d b = 1`. -/
private theorem coprime_of_dvd_left {a b d : Nat} (hd : d ∣ a) (hcop : Nat.gcd a b = 1) :
    Nat.gcd d b = 1 := by
  apply eq_one_of_dvd_one
  rw [← hcop]
  exact Nat.dvd_gcd (Nat.dvd_trans (Nat.gcd_dvd_left d b) hd) (Nat.gcd_dvd_right d b)

/-- Private helper: `gcd a c = 1 → gcd (a * b) c = gcd b c`. -/
private theorem gcd_mul_left_of_coprime_right {a b c : Nat} (hcop : Nat.gcd a c = 1) :
    Nat.gcd (a * b) c = Nat.gcd b c := by
  apply Nat.dvd_antisymm
  · have hd_ab : Nat.gcd (a * b) c ∣ a * b := Nat.gcd_dvd_left (a * b) c
    have hd_c : Nat.gcd (a * b) c ∣ c := Nat.gcd_dvd_right (a * b) c
    have hcop_da : Nat.gcd (Nat.gcd (a * b) c) a = 1 :=
      coprime_of_dvd_left hd_c (by rw [Nat.gcd_comm]; exact hcop)
    have hd_b : Nat.gcd (a * b) c ∣ b := dvd_of_coprime_mul_left hcop_da hd_ab
    exact Nat.dvd_gcd hd_b hd_c
  · exact Nat.dvd_gcd (Nat.dvd_trans (Nat.gcd_dvd_left b c) (Nat.dvd_mul_left b a))
      (Nat.gcd_dvd_right b c)

/-- Private helper: `gcd b c = 1 → gcd (a * b) c = gcd a c`. -/
private theorem gcd_mul_right_of_coprime_right {a b c : Nat} (hcop : Nat.gcd b c = 1) :
    Nat.gcd (a * b) c = Nat.gcd a c := by
  rw [Nat.mul_comm]
  exact gcd_mul_left_of_coprime_right hcop

/-- Private helper: `gcd a b = 1 → gcd (a * b) c = gcd a c * gcd b c`. -/
private theorem gcd_mul_of_coprime {a b c : Nat} (hcop : Nat.gcd a b = 1) :
    Nat.gcd (a * b) c = Nat.gcd a c * Nat.gcd b c := by
  rcases Nat.gcd_dvd_left a c with ⟨a1, ha⟩
  rcases Nat.gcd_dvd_right a c with ⟨c1, hc⟩
  by_cases hg1 : Nat.gcd a c = 0
  · have ha0 : a = 0 := by rw [ha, hg1, Nat.zero_mul]
    have hc0 : c = 0 := by rw [hc, hg1, Nat.zero_mul]
    rw [ha0, hc0, Nat.zero_mul, Nat.gcd_zero_left, Nat.zero_mul]
  · have hpos : 0 < Nat.gcd a c := Nat.pos_of_ne_zero hg1
    have hcop_a1c1 : Nat.gcd a1 c1 = 1 := by
      have hmul : Nat.gcd a c * Nat.gcd a1 c1 = Nat.gcd a c * 1 := by
        rw [← Nat.gcd_mul_left, ← ha, ← hc, Nat.mul_one]
      exact Nat.eq_of_mul_eq_mul_left hpos hmul
    have hcop_g1b : Nat.gcd (Nat.gcd a c) b = 1 := coprime_of_dvd_left (Nat.gcd_dvd_left a c) hcop
    have hstep1 : Nat.gcd (a * b) c = Nat.gcd a c * Nat.gcd (a1 * b) c1 := by
      have heq1 : Nat.gcd (a * b) c = Nat.gcd (Nat.gcd a c * a1 * b) (Nat.gcd a c * c1) := by
        exact congrArg (fun x => Nat.gcd (x * b) c) ha |>.trans (congrArg (Nat.gcd _) hc)
      rw [heq1, Nat.mul_assoc, Nat.gcd_mul_left]
    have hstep2 : Nat.gcd (a1 * b) c1 = Nat.gcd b c1 :=
      gcd_mul_left_of_coprime_right hcop_a1c1
    have hstep3 : Nat.gcd b c = Nat.gcd b c1 := by
      conv => lhs; rw [hc]
      rw [Nat.gcd_comm, gcd_mul_left_of_coprime_right hcop_g1b, Nat.gcd_comm]
    rw [hstep1, hstep2, ← hstep3]

/-- Private helper: `0 < a → 0 < b → 0 < Nat.lcm a b`. -/
private theorem lcm_pos {a b : Nat} (ha : 0 < a) (hb : 0 < b) : 0 < Nat.lcm a b := by
  have hmul : 0 < a * b := Nat.mul_pos ha hb
  rw [← Nat.gcd_mul_lcm] at hmul
  exact Nat.pos_of_mul_pos_left hmul

/-- Private helper: `Nat.gcd (a % b) b = Nat.gcd a b`. -/
private theorem gcd_mod_left (a b : Nat) : Nat.gcd (a % b) b = Nat.gcd a b := by
  have hdiv : b * (a / b) + a % b = a := Nat.div_add_mod a b
  apply Nat.dvd_antisymm
  · apply Nat.dvd_gcd
    · have hadd : Nat.gcd (a % b) b ∣ b * (a / b) + a % b :=
        Nat.dvd_add (Nat.dvd_trans (Nat.gcd_dvd_right (a % b) b) (Nat.dvd_mul_right b (a / b)))
          (Nat.gcd_dvd_left (a % b) b)
      rw [hdiv] at hadd
      exact hadd
    · exact Nat.gcd_dvd_right (a % b) b
  · apply Nat.dvd_gcd
    · have h1 : Nat.gcd a b ∣ b * (a / b) :=
        Nat.dvd_trans (Nat.gcd_dvd_right a b) (Nat.dvd_mul_right b (a / b))
      have h2 : Nat.gcd a b ∣ b * (a / b) + a % b := by rw [hdiv]; exact Nat.gcd_dvd_left a b
      exact dvd_of_dvd_add_left h1 h2
    · exact Nat.gcd_dvd_right a b

private theorem gcd_two_of_mod_two_eq_one {a : Nat} (h : a % 2 = 1) : Nat.gcd a 2 = 1 := by
  rw [← gcd_mod_left, h]; rfl

private theorem gcd_two_of_mod_two_eq_zero {a : Nat} (h : a % 2 = 0) : Nat.gcd a 2 = 2 := by
  rw [← gcd_mod_left, h]; rfl

private theorem gcd_four_of_mod_four_eq_zero {a : Nat} (h : a % 4 = 0) : Nat.gcd a 4 = 4 := by
  rw [← gcd_mod_left, h]; rfl

private theorem gcd_four_of_mod_four_eq_one {a : Nat} (h : a % 4 = 1) : Nat.gcd a 4 = 1 := by
  rw [← gcd_mod_left, h]; rfl

private theorem gcd_four_of_mod_four_eq_two {a : Nat} (h : a % 4 = 2) : Nat.gcd a 4 = 2 := by
  rw [← gcd_mod_left, h]; rfl

private theorem gcd_four_of_mod_four_eq_three {a : Nat} (h : a % 4 = 3) : Nat.gcd a 4 = 1 := by
  rw [← gcd_mod_left, h]; rfl

private theorem gcd_three_of_mod_three_eq_zero {a : Nat} (h : a % 3 = 0) : Nat.gcd a 3 = 3 := by
  rw [← gcd_mod_left, h]; rfl

private theorem gcd_three_of_mod_three_eq_one {a : Nat} (h : a % 3 = 1) : Nat.gcd a 3 = 1 := by
  rw [← gcd_mod_left, h]; rfl

private theorem gcd_three_of_mod_three_eq_two {a : Nat} (h : a % 3 = 2) : Nat.gcd a 3 = 1 := by
  rw [← gcd_mod_left, h]; rfl

private theorem add_mod_const {n m r c : Nat} (_hm : 0 < m) (h : n % m = r) :
    (n + c) % m = (r + c) % m := by
  rw [Nat.add_mod n c m, Nat.add_mod r c m, ← h, Nat.mod_mod]

private theorem coprime_gcd_n1_3_n5 (n : Nat) :
    Nat.gcd (Nat.gcd (n + 1) 3) (n + 5) = 1 := by
  have hmod : n % 3 < 3 := Nat.mod_lt n (by decide)
  match h : n % 3 with
  | 0 =>
    have hn1 : (n + 1) % 3 = 1 := add_mod_const (by decide) h
    rw [gcd_three_of_mod_three_eq_one hn1, Nat.gcd_one_left]
  | 1 =>
    have hn1 : (n + 1) % 3 = 2 := add_mod_const (by decide) h
    rw [gcd_three_of_mod_three_eq_two hn1, Nat.gcd_one_left]
  | 2 =>
    have hn1 : (n + 1) % 3 = 0 := add_mod_const (by decide) h
    have hn5 : (n + 5) % 3 = 1 := add_mod_const (by decide) h
    rw [gcd_three_of_mod_three_eq_zero hn1, Nat.gcd_comm, gcd_three_of_mod_three_eq_one hn5]
  | k + 3 =>
    rw [h] at hmod
    exact False.elim (Nat.not_lt_of_ge (Nat.le_add_left 3 k) hmod)

private theorem gcd_n1_3_mul_gcd_n2_3 (n : Nat) :
    Nat.gcd (n + 1) 3 * Nat.gcd (n + 2) 3 = D_three n := by
  unfold D_three
  have hmod : n % 3 < 3 := Nat.mod_lt n (by decide)
  match h : n % 3 with
  | 0 =>
    have hn1 : (n + 1) % 3 = 1 := add_mod_const (by decide) h
    have hn2 : (n + 2) % 3 = 2 := add_mod_const (by decide) h
    rw [gcd_three_of_mod_three_eq_one hn1, gcd_three_of_mod_three_eq_two hn2]; rfl
  | 1 =>
    have hn1 : (n + 1) % 3 = 2 := add_mod_const (by decide) h
    have hn2 : (n + 2) % 3 = 0 := add_mod_const (by decide) h
    rw [gcd_three_of_mod_three_eq_two hn1, gcd_three_of_mod_three_eq_zero hn2]; rfl
  | 2 =>
    have hn1 : (n + 1) % 3 = 0 := add_mod_const (by decide) h
    have hn2 : (n + 2) % 3 = 1 := add_mod_const (by decide) h
    rw [gcd_three_of_mod_three_eq_zero hn1, gcd_three_of_mod_three_eq_one hn2]; rfl
  | k + 3 =>
    rw [h] at hmod
    exact False.elim (Nat.not_lt_of_ge (Nat.le_add_left 3 k) hmod)

private theorem nat_sub_le_sub {a b c d : Nat} (hab : a ≤ b) (hcd : c ≤ d) : a - d ≤ b - c :=
  Nat.le_trans (Nat.sub_le_sub_right hab d) (Nat.sub_le_sub_left hcd b)

private theorem nat_lt_of_mul_lt_mul_left_strict {a b c : Nat} (_ha : 0 < a) (h : a * b < a * c) :
    b < c := by
  by_cases hbc : b < c
  · exact hbc
  · have hcb : c ≤ b := Nat.le_of_not_lt hbc
    have hle : a * c ≤ a * b := Nat.mul_le_mul_left a hcb
    exact False.elim (Nat.not_lt_of_ge hle h)

private theorem nat_mul_lt_mul_of_pos_strict {a b c d : Nat}
    (hab : a < b) (hcd : c < d) : a * c < b * d := by
  have h1 : a * c ≤ b * c := Nat.mul_le_mul_right c (Nat.le_of_lt hab)
  have hb : 0 < b := Nat.lt_of_le_of_lt (Nat.zero_le a) hab
  have h2 : b * c < b * d := Nat.mul_lt_mul_of_pos_left hcd hb
  exact Nat.lt_of_le_of_lt h1 h2

private theorem int_sub_sq (a b : Int) :
    (a - b) * (a - b) = a * a - 2 * (a * b) + b * b := by
  have h1 : (a - b) * (a - b) = a * a + -(a * b) + -(a * b) + b * b := by
    simp only [Int.sub_eq_add_neg, Int.add_mul, Int.mul_add, Int.neg_mul, Int.mul_neg,
               Int.neg_neg, Int.neg_add, Int.add_assoc]
    rw [Int.mul_comm b a]
  have h2 : a * a - 2 * (a * b) + b * b = a * a + -(a * b) + -(a * b) + b * b := by
    have htwo : (2 : Int) * (a * b) = a * b + a * b := by
      rw [show (2 : Int) = 1 + 1 from rfl, Int.add_mul, Int.one_mul]
    rw [Int.sub_eq_add_neg, htwo, Int.neg_add, Int.add_assoc, Int.add_assoc]
    simp only [Int.add_assoc]
  rw [h1, h2]

private theorem int_abstract_disc_id {u5 u3 u1 v : Int} (hsq : u5 * u1 = u3 * u3) :
    (-5 * (u3 - v)) * (-5 * (u3 - v)) - 4 * (u5 - v) * (4 * (u1 - v))
    = 9 * (u3 * u3) + 16 * (v * u5) - 50 * (v * u3) + 16 * (v * u1) + 9 * (v * v) := by
  have hL1 : (-5 * (u3 - v)) * (-5 * (u3 - v)) = 25 * ((u3 - v) * (u3 - v)) := by
    rw [Int.mul_assoc, Int.mul_left_comm (u3 - v) (-5) (u3 - v), ← Int.mul_assoc]
    rfl
  have hL2 : 4 * (u5 - v) * (4 * (u1 - v)) = 16 * ((u5 - v) * (u1 - v)) := by
    rw [Int.mul_assoc, Int.mul_left_comm (u5 - v) 4 (u1 - v), ← Int.mul_assoc]
    rfl
  rw [hL1, hL2, int_sub_sq]
  have h1 : 25 * (u3 * u3 - 2 * (u3 * v) + v * v)
      = 25 * (u3 * u3) + -(50 * (v * u3)) + 25 * (v * v) := by
    simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg]
    rw [← Int.mul_assoc 25 2 (u3 * v), Int.mul_comm u3 v]
    rfl
  have h2 : 16 * ((u5 - v) * (u1 - v))
      = 16 * (u3 * u3) + -(16 * (v * u5)) + -(16 * (v * u1)) + 16 * (v * v) := by
    have hexp : (u5 - v) * (u1 - v) = u3 * u3 + -(v * u5) + -(v * u1) + v * v := by
      simp only [Int.sub_eq_add_neg, Int.add_mul, Int.mul_add, Int.neg_mul, Int.mul_neg,
                 Int.neg_neg, Int.neg_add, Int.add_assoc]
      rw [hsq, Int.mul_comm u5 v, Int.add_left_comm (-(v * u1)) (-(v * u5))]
    rw [hexp]
    simp only [Int.mul_add, Int.mul_neg]
  rw [h1, h2]
  simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg]
  have h25_16 : ∀ x : Int, 25 * x + -(16 * x) = 9 * x := fun x => by
    rw [← Int.neg_mul, ← Int.add_mul]; rfl
  have hrearr :
      (25 * (u3 * u3) + -(50 * (v * u3)) + 25 * (v * v)) +
        (-(16 * (u3 * u3)) + 16 * (v * u5) + 16 * (v * u1) + -(16 * (v * v)))
      = (25 * (u3 * u3) + -(16 * (u3 * u3))) + 16 * (v * u5) + -(50 * (v * u3)) +
        16 * (v * u1) + (25 * (v * v) + -(16 * (v * v))) := by
    simp only [Int.add_assoc]
    rw [Int.add_left_comm (-(50 * (v * u3))) (25 * (v * v)),
        Int.add_left_comm (-(50 * (v * u3))) (-(16 * (u3 * u3))),
        Int.add_left_comm (25 * (v * v)) (-(16 * (u3 * u3))),
        Int.add_left_comm (-(50 * (v * u3))) (16 * (v * u5)),
        Int.add_left_comm (25 * (v * v)) (16 * (v * u5)),
        Int.add_left_comm (25 * (v * v)) (-(50 * (v * u3))),
        Int.add_left_comm (25 * (v * v)) (16 * (v * u1))]
  rw [hrearr, h25_16, h25_16]

/-! ==========================================================================
§1. Exact Pairwise GCD Bounds & Prime-Separation for 5 Consecutive Integers
========================================================================== -/

/-- Theorem 1: Shifting the right argument by a multiple of the left preserves GCD. -/
theorem K5ER_gcd_add_right (a d : Nat) : Nat.gcd a (a + d) = Nat.gcd a d := by
  apply Nat.dvd_antisymm
  · exact Nat.dvd_gcd (Nat.gcd_dvd_left a (a + d))
      (dvd_of_dvd_add_left (Nat.gcd_dvd_left a (a + d)) (Nat.gcd_dvd_right a (a + d)))
  · exact Nat.dvd_gcd (Nat.gcd_dvd_left a d)
      (Nat.dvd_add (Nat.gcd_dvd_left a d) (Nat.gcd_dvd_right a d))

/-- Theorem 2: For any `i < j`, `gcd(n + i, n + j) ∣ (j - i)`. -/
theorem K5ER_gcd_shift_dvd_diff {n i j : Nat} (hij : i < j) :
    Nat.gcd (n + i) (n + j) ∣ (j - i) := by
  have hsplit : n + j = (n + i) + (j - i) := by
    rw [Nat.add_assoc, Nat.add_sub_of_le (Nat.le_of_lt hij)]
  rw [hsplit, K5ER_gcd_add_right]
  exact Nat.gcd_dvd_right (n + i) (j - i)

/-- Theorem 3: Consecutive integers are always coprime. -/
theorem K5ER_gcd_consec_one (n i : Nat) : Nat.gcd (n + i) (n + i + 1) = 1 := by
  rw [K5ER_gcd_add_right, Nat.gcd_one_right]

/-- Theorem 4: Terms at distance 2 have GCD dividing 2. -/
theorem K5ER_gcd_step2_dvd (n i : Nat) : Nat.gcd (n + i) (n + i + 2) ∣ 2 := by
  rw [K5ER_gcd_add_right]
  exact Nat.gcd_dvd_right (n + i) 2

/-- Theorem 5: Terms at distance 3 have GCD dividing 3. -/
theorem K5ER_gcd_step3_dvd (n i : Nat) : Nat.gcd (n + i) (n + i + 3) ∣ 3 := by
  rw [K5ER_gcd_add_right]
  exact Nat.gcd_dvd_right (n + i) 3

/-- Theorem 6: Terms at distance 4 have GCD dividing 4. -/
theorem K5ER_gcd_step4_dvd (n i : Nat) : Nat.gcd (n + i) (n + i + 4) ∣ 4 := by
  rw [K5ER_gcd_add_right]
  exact Nat.gcd_dvd_right (n + i) 4

/-- Theorem 7: For `1 <= i < j <= 5`, `gcd(n + i, n + j)` divides one of `{1, 2, 3, 4}`. -/
theorem K5ER_pairwise_gcd_dvd_1234 {n i j : Nat} (hi : 1 ≤ i) (hij : i < j) (hj : j ≤ 5) :
    Nat.gcd (n + i) (n + j) ∣ 1 ∨ Nat.gcd (n + i) (n + j) ∣ 2 ∨
    Nat.gcd (n + i) (n + j) ∣ 3 ∨ Nat.gcd (n + i) (n + j) ∣ 4 := by
  have hdvd : Nat.gcd (n + i) (n + j) ∣ (j - i) := K5ER_gcd_shift_dvd_diff hij
  have hpos : 1 ≤ j - i := Nat.sub_pos_of_lt hij
  have hle : j - i ≤ 4 := by
    have h1 : j - i ≤ 5 - 1 := nat_sub_le_sub hj hi
    exact h1
  match hdiff : j - i with
  | 0 => rw [hdiff] at hpos; exact False.elim (Nat.not_lt_of_ge hpos (Nat.lt_succ_self 0))
  | 1 => exact Or.inl (by rw [← hdiff]; exact hdvd)
  | 2 => exact Or.inr (Or.inl (by rw [← hdiff]; exact hdvd))
  | 3 => exact Or.inr (Or.inr (Or.inl (by rw [← hdiff]; exact hdvd)))
  | 4 => exact Or.inr (Or.inr (Or.inr (by rw [← hdiff]; exact hdvd)))
  | k + 5 =>
    rw [hdiff] at hle
    exact False.elim (Nat.not_lt_of_ge hle (Nat.lt_succ_of_le (Nat.le_add_left 4 k)))

/-- Theorem 8: Every pairwise GCD among `{n+1, ..., n+5}` is at most 4. -/
theorem K5ER_pairwise_gcd_le_4 {n i j : Nat} (hi : 1 ≤ i) (hij : i < j) (hj : j ≤ 5) :
    Nat.gcd (n + i) (n + j) ≤ 4 := by
  have hdvd : Nat.gcd (n + i) (n + j) ∣ (j - i) := K5ER_gcd_shift_dvd_diff hij
  have hpos : 0 < j - i := Nat.sub_pos_of_lt hij
  have h1 : Nat.gcd (n + i) (n + j) ≤ j - i := Nat.le_of_dvd hpos hdvd
  have h2 : j - i ≤ 4 := nat_sub_le_sub hj hi
  exact Nat.le_trans h1 h2

/-- Theorem 9: Every pairwise GCD among `{n+1, ..., n+5}` divides 12. -/
theorem K5ER_pairwise_gcd_dvd_12 {n i j : Nat} (hi : 1 ≤ i) (hij : i < j) (hj : j ≤ 5) :
    Nat.gcd (n + i) (n + j) ∣ 12 := by
  rcases K5ER_pairwise_gcd_dvd_1234 (n := n) hi hij hj with h1 | h2 | h3 | h4
  · exact Nat.dvd_trans h1 (by decide)
  · exact Nat.dvd_trans h2 (by decide)
  · exact Nat.dvd_trans h3 (by decide)
  · exact Nat.dvd_trans h4 (by decide)

/-- Theorem 10: No prime `p >= 5` divides any integer `d` with `1 <= d <= 4`. -/
theorem K5ER_prime_ge5_not_dvd_1234 {p d : Nat} (_hp : IsPrime p) (hp5 : 5 ≤ p)
    (hd1 : 1 ≤ d) (hd4 : d ≤ 4) : ¬ (p ∣ d) := by
  intro hdvd
  have hle : p ≤ d := Nat.le_of_dvd hd1 hdvd
  have h54 : 5 ≤ 4 := Nat.le_trans hp5 (Nat.le_trans hle hd4)
  exact Nat.not_lt_of_ge h54 (Nat.lt_succ_self 4)

/-- Theorem 11: No prime `p >= 5` divides two distinct terms of `{n+1, ..., n+5}`. -/
theorem K5ER_prime_ge5_no_two_terms {p n i j : Nat} (hp : IsPrime p) (hp5 : 5 ≤ p)
    (hi : 1 ≤ i) (hij : i < j) (hj : j ≤ 5) (hdi : p ∣ n + i) : ¬ (p ∣ n + j) := by
  intro hdj
  have hdg : p ∣ Nat.gcd (n + i) (n + j) := Nat.dvd_gcd hdi hdj
  have hdvd : p ∣ (j - i) := Nat.dvd_trans hdg (K5ER_gcd_shift_dvd_diff hij)
  have hd1 : 1 ≤ j - i := Nat.sub_pos_of_lt hij
  have hd4 : j - i ≤ 4 := nat_sub_le_sub hj hi
  exact K5ER_prime_ge5_not_dvd_1234 hp hp5 hd1 hd4 hdvd

/-- Theorem 12: No prime `p >= 5` divides `gcd(n + i, n + j)` for `1 <= i < j <= 5`. -/
theorem K5ER_prime_ge5_coprime_pair {p n i j : Nat} (hp : IsPrime p) (hp5 : 5 ≤ p)
    (hi : 1 ≤ i) (hij : i < j) (hj : j ≤ 5) : ¬ (p ∣ Nat.gcd (n + i) (n + j)) := by
  intro hdg
  exact K5ER_prime_ge5_no_two_terms hp hp5 hi hij hj
    (Nat.dvd_trans hdg (Nat.gcd_dvd_left (n + i) (n + j)))
    (Nat.dvd_trans hdg (Nat.gcd_dvd_right (n + i) (n + j)))

/-- Theorem 13: `prod5 n` is strictly positive for all `n`. -/
theorem K5ER_prod5_pos (n : Nat) : 0 < prod5 n := by
  unfold prod5
  exact Nat.mul_pos (Nat.mul_pos (Nat.mul_pos (Nat.mul_pos
    (Nat.succ_pos n) (Nat.succ_pos (n + 1))) (Nat.succ_pos (n + 2)))
    (Nat.succ_pos (n + 3))) (Nat.succ_pos (n + 4))

/-- Theorem 14: `lcm5 n` is strictly positive for all `n`. -/
theorem K5ER_lcm5_pos (n : Nat) : 0 < lcm5 n := by
  unfold lcm5 L4 L3 L2
  exact lcm_pos (lcm_pos (lcm_pos (lcm_pos
    (Nat.succ_pos n) (Nat.succ_pos (n + 1))) (Nat.succ_pos (n + 2)))
    (Nat.succ_pos (n + 3))) (Nat.succ_pos (n + 4))

/-! ==========================================================================
§2. Step-by-Step LCM/GCD Factorization & Exact {2,3}-Valuation Profile Mod 12/24
========================================================================== -/

/-- Theorem 15: Exact telescopic identity `prod5 n = g2 n * g3 n * g4 n * g5 n * lcm5 n`. -/
theorem K5ER_prod5_eq_g_mul_lcm5 (n : Nat) :
    prod5 n = g2 n * g3 n * g4 n * g5 n * lcm5 n := by
  have h2 : g2 n * L2 n = (n + 1) * (n + 2) := Nat.gcd_mul_lcm (n + 1) (n + 2)
  have h3 : g3 n * L3 n = L2 n * (n + 3) := Nat.gcd_mul_lcm (L2 n) (n + 3)
  have h4 : g4 n * L4 n = L3 n * (n + 4) := Nat.gcd_mul_lcm (L3 n) (n + 4)
  have h5 : g5 n * lcm5 n = L4 n * (n + 5) := Nat.gcd_mul_lcm (L4 n) (n + 5)
  calc
    prod5 n
        = (n + 1) * (n + 2) * (n + 3) * (n + 4) * (n + 5) := rfl
    _   = (g2 n * L2 n) * (n + 3) * (n + 4) * (n + 5) := by rw [← h2]
    _   = g2 n * (L2 n * (n + 3)) * (n + 4) * (n + 5) := by rw [Nat.mul_assoc (g2 n)]
    _   = g2 n * (g3 n * L3 n) * (n + 4) * (n + 5) := by rw [← h3]
    _   = (g2 n * g3 n) * (L3 n * (n + 4)) * (n + 5) := by
          simp only [Nat.mul_assoc]
    _   = (g2 n * g3 n) * (g4 n * L4 n) * (n + 5) := by rw [← h4]
    _   = (g2 n * g3 n * g4 n) * (L4 n * (n + 5)) := by
          simp only [Nat.mul_assoc]
    _   = (g2 n * g3 n * g4 n) * (g5 n * lcm5 n) := by rw [← h5]
    _   = g2 n * g3 n * g4 n * g5 n * lcm5 n := by simp only [Nat.mul_assoc]

/-- Theorem 16: `g2 n = 1` for all `n`. -/
theorem K5ER_g2_eq_one (n : Nat) : g2 n = 1 :=
  K5ER_gcd_consec_one n 1

/-- Theorem 17: `g3 n = gcd(n + 1, 2)` for all `n`. -/
theorem K5ER_g3_eq_gcd_two (n : Nat) : g3 n = Nat.gcd (n + 1) 2 := by
  have hL2 : L2 n = (n + 1) * (n + 2) := by
    have h := Nat.gcd_mul_lcm (n + 1) (n + 2)
    change g2 n * L2 n = (n + 1) * (n + 2) at h
    rw [K5ER_g2_eq_one, Nat.one_mul] at h
    exact h
  unfold g3
  rw [hL2, gcd_mul_right_of_coprime_right (K5ER_gcd_consec_one n 2)]
  exact K5ER_gcd_add_right (n + 1) 2

/-- Theorem 18: When `n` is even, `g4 n = 2 * gcd(n + 1, 3)`. -/
theorem K5ER_g4_even {n : Nat} (heven : n % 2 = 0) : g4 n = 2 * Nat.gcd (n + 1) 3 := by
  have hn1 : (n + 1) % 2 = 1 := add_mod_const (by decide) heven
  have hn2 : (n + 2) % 2 = 0 := add_mod_const (by decide) heven
  have hg3 : g3 n = 1 := by rw [K5ER_g3_eq_gcd_two, gcd_two_of_mod_two_eq_one hn1]
  have hL2 : L2 n = (n + 1) * (n + 2) := by
    have h := Nat.gcd_mul_lcm (n + 1) (n + 2)
    change g2 n * L2 n = (n + 1) * (n + 2) at h
    rw [K5ER_g2_eq_one, Nat.one_mul] at h
    exact h
  have hL3 : L3 n = (n + 1) * (n + 2) * (n + 3) := by
    have h := Nat.gcd_mul_lcm (L2 n) (n + 3)
    change g3 n * L3 n = L2 n * (n + 3) at h
    rw [hg3, Nat.one_mul, hL2] at h
    exact h
  unfold g4
  rw [hL3, gcd_mul_right_of_coprime_right (K5ER_gcd_consec_one n 3),
      gcd_mul_of_coprime (K5ER_gcd_consec_one n 1)]
  have h14 : Nat.gcd (n + 1) (n + 4) = Nat.gcd (n + 1) 3 := K5ER_gcd_add_right (n + 1) 3
  have h24 : Nat.gcd (n + 2) (n + 4) = 2 := by
    rw [K5ER_gcd_add_right (n + 2) 2, gcd_two_of_mod_two_eq_zero hn2]
  rw [h14, h24, Nat.mul_comm]

/-- Theorem 19: When `n` is odd, `g4 n = gcd(n + 1, 3)`. -/
theorem K5ER_g4_odd {n : Nat} (hodd : n % 2 = 1) : g4 n = Nat.gcd (n + 1) 3 := by
  have hn1 : (n + 1) % 2 = 0 := add_mod_const (by decide) hodd
  have hn2 : (n + 2) % 2 = 1 := add_mod_const (by decide) hodd
  have hn4 : (n + 4) % 2 = 1 := add_mod_const (by decide) hodd
  have hg3 : g3 n = 2 := by rw [K5ER_g3_eq_gcd_two, gcd_two_of_mod_two_eq_zero hn1]
  have hL2 : L2 n = (n + 1) * (n + 2) := by
    have h := Nat.gcd_mul_lcm (n + 1) (n + 2)
    change g2 n * L2 n = (n + 1) * (n + 2) at h
    rw [K5ER_g2_eq_one, Nat.one_mul] at h
    exact h
  have h2L3 : 2 * L3 n = (n + 1) * (n + 2) * (n + 3) := by
    have h := Nat.gcd_mul_lcm (L2 n) (n + 3)
    change g3 n * L3 n = L2 n * (n + 3) at h
    rw [hg3, hL2] at h
    exact h
  have hcop2 : Nat.gcd 2 (n + 4) = 1 := by
    rw [Nat.gcd_comm, gcd_two_of_mod_two_eq_one hn4]
  unfold g4
  rw [← gcd_mul_left_of_coprime_right hcop2, h2L3,
      gcd_mul_right_of_coprime_right (K5ER_gcd_consec_one n 3),
      gcd_mul_of_coprime (K5ER_gcd_consec_one n 1)]
  have h14 : Nat.gcd (n + 1) (n + 4) = Nat.gcd (n + 1) 3 := K5ER_gcd_add_right (n + 1) 3
  have h24 : Nat.gcd (n + 2) (n + 4) = 1 := by
    rw [K5ER_gcd_add_right (n + 2) 2, gcd_two_of_mod_two_eq_one hn2]
  rw [h14, h24, Nat.mul_one]

/-- Theorem 20: When `n` is even, `g5 n = gcd(n + 2, 3)`. -/
theorem K5ER_g5_even {n : Nat} (heven : n % 2 = 0) : g5 n = Nat.gcd (n + 2) 3 := by
  have hn1 : (n + 1) % 2 = 1 := add_mod_const (by decide) heven
  have hn3 : (n + 3) % 2 = 1 := add_mod_const (by decide) heven
  have hn5 : (n + 5) % 2 = 1 := add_mod_const (by decide) heven
  have hg3 : g3 n = 1 := by rw [K5ER_g3_eq_gcd_two, gcd_two_of_mod_two_eq_one hn1]
  have hg4 : g4 n = 2 * Nat.gcd (n + 1) 3 := K5ER_g4_even heven
  have hL4 : (2 * Nat.gcd (n + 1) 3) * L4 n = (n + 1) * (n + 2) * (n + 3) * (n + 4) := by
    have h2 : g2 n * L2 n = (n + 1) * (n + 2) := Nat.gcd_mul_lcm (n + 1) (n + 2)
    have h3 : g3 n * L3 n = L2 n * (n + 3) := Nat.gcd_mul_lcm (L2 n) (n + 3)
    have h4 : g4 n * L4 n = L3 n * (n + 4) := Nat.gcd_mul_lcm (L3 n) (n + 4)
    rw [K5ER_g2_eq_one, Nat.one_mul] at h2
    rw [hg3, Nat.one_mul, h2] at h3
    rw [hg4, h3] at h4
    exact h4
  have hcop2 : Nat.gcd 2 (n + 5) = 1 := by
    rw [Nat.gcd_comm, gcd_two_of_mod_two_eq_one hn5]
  have hcop3 : Nat.gcd (Nat.gcd (n + 1) 3) (n + 5) = 1 := coprime_gcd_n1_3_n5 n
  have hcop15 : Nat.gcd (n + 1) (n + 5) = 1 := by
    have h2 : Nat.gcd (n + 1) 4 ∣ 4 := Nat.gcd_dvd_right (n + 1) 4
    have _ := h2
    rw [K5ER_gcd_add_right (n + 1) 4]
    have hmod4 : (n + 1) % 4 < 4 := Nat.mod_lt (n + 1) (by decide)
    have hmod2 : ((n + 1) % 4) % 2 = 1 := by
      rw [Nat.mod_mod_of_dvd (n + 1) (by decide : 2 ∣ 4)]; exact hn1
    match hm : (n + 1) % 4 with
    | 0 => rw [hm] at hmod2; exact False.elim (Nat.zero_ne_one hmod2)
    | 1 => exact gcd_four_of_mod_four_eq_one hm
    | 2 => rw [hm] at hmod2; exact False.elim (Nat.zero_ne_one hmod2)
    | 3 => exact gcd_four_of_mod_four_eq_three hm
    | k + 4 => rw [hm] at hmod4; exact False.elim (Nat.not_lt_of_ge (Nat.le_add_left 4 k) hmod4)
  have hcop35 : Nat.gcd (n + 3) (n + 5) = 1 := by
    rw [K5ER_gcd_add_right (n + 3) 2, gcd_two_of_mod_two_eq_one hn3]
  unfold g5
  rw [← gcd_mul_left_of_coprime_right hcop3, ← gcd_mul_left_of_coprime_right hcop2,
      ← Nat.mul_assoc, hL4,
      gcd_mul_right_of_coprime_right (K5ER_gcd_consec_one n 4),
      gcd_mul_right_of_coprime_right hcop35,
      gcd_mul_left_of_coprime_right hcop15]
  exact K5ER_gcd_add_right (n + 2) 3

/-- Theorem 21: When `n ≡ 1 (mod 4)`, `g5 n = 2 * gcd(n + 2, 3)`. -/
theorem K5ER_g5_mod4_eq1 {n : Nat} (h4 : n % 4 = 1) : g5 n = 2 * Nat.gcd (n + 2) 3 := by
  have hodd : n % 2 = 1 := by
    rw [← Nat.mod_mod_of_dvd n (by decide : 2 ∣ 4), h4]
  have hn1 : (n + 1) % 4 = 2 := add_mod_const (by decide) h4
  have hn3 : (n + 3) % 4 = 0 := add_mod_const (by decide) h4
  have hn5 : (n + 5) % 4 = 2 := add_mod_const (by decide) h4
  have hg3 : g3 n = 2 := by
    rw [K5ER_g3_eq_gcd_two, gcd_two_of_mod_two_eq_zero (add_mod_const (by decide) hodd)]
  have hg4 : g4 n = Nat.gcd (n + 1) 3 := K5ER_g4_odd hodd
  have hdiv2 : n + 1 = 2 * ((n + 1) / 2) := by
    have h := Nat.div_add_mod (n + 1) 2
    have hm : (n + 1) % 2 = 0 := add_mod_const (by decide) hodd
    rw [hm, Nat.add_zero] at h
    exact h.symm
  have hhalf_odd : ((n + 1) / 2) % 2 = 1 := by
    have h := Nat.div_add_mod (n + 1) 4
    rw [hn1] at h
    have hq : (n + 1) / 2 = 2 * ((n + 1) / 4) + 1 := by
      have hmul : 2 * ((n + 1) / 2) = 2 * (2 * ((n + 1) / 4) + 1) := by
        rw [← hdiv2, Nat.mul_add, ← Nat.mul_assoc]
        exact h.symm
      exact Nat.eq_of_mul_eq_mul_left (by decide : 0 < 2) hmul
    rw [hq, Nat.add_mod, Nat.mul_mod_right, Nat.zero_add]
  have hL4 : Nat.gcd (n + 1) 3 * L4 n = ((n + 1) / 2) * (n + 2) * (n + 3) * (n + 4) := by
    have h2 : g2 n * L2 n = (n + 1) * (n + 2) := Nat.gcd_mul_lcm (n + 1) (n + 2)
    have h3 : g3 n * L3 n = L2 n * (n + 3) := Nat.gcd_mul_lcm (L2 n) (n + 3)
    have h4eq : g4 n * L4 n = L3 n * (n + 4) := Nat.gcd_mul_lcm (L3 n) (n + 4)
    rw [K5ER_g2_eq_one, Nat.one_mul] at h2
    rw [hg3, h2, hdiv2] at h3
    have hL3 : L3 n = ((n + 1) / 2) * (n + 2) * (n + 3) := by
      apply Nat.eq_of_mul_eq_mul_left (by decide : 0 < 2)
      rw [h3, Nat.mul_assoc 2, Nat.mul_assoc 2]
    rw [hg4, hL3] at h4eq
    exact h4eq
  have hcop_half : Nat.gcd ((n + 1) / 2) (n + 5) = 1 := by
    have hsub : Nat.gcd ((n + 1) / 2) (n + 5) ∣ Nat.gcd (n + 1) (n + 5) := by
      apply Nat.dvd_gcd
      · have hmul : (n + 1) / 2 ∣ n + 1 := by
          refine ⟨2, ?_⟩
          rw [Nat.mul_comm]
          exact hdiv2
        exact Nat.dvd_trans (Nat.gcd_dvd_left _ _) hmul
      · exact Nat.gcd_dvd_right _ _
    have hg15 : Nat.gcd (n + 1) (n + 5) = 2 := by
      rw [K5ER_gcd_add_right (n + 1) 4, gcd_four_of_mod_four_eq_two hn1]
    rw [hg15] at hsub
    have hodd_d : Nat.gcd ((n + 1) / 2) (n + 5) ∣ 1 := by
      have hcop2 : Nat.gcd ((n + 1) / 2) 2 = 1 := gcd_two_of_mod_two_eq_one hhalf_odd
      have hd : Nat.gcd ((n + 1) / 2) (n + 5) ∣ Nat.gcd ((n + 1) / 2) 2 :=
        Nat.dvd_gcd (Nat.gcd_dvd_left _ _) hsub
      rw [hcop2] at hd
      exact hd
    exact eq_one_of_dvd_one hodd_d
  have hcop3 : Nat.gcd (Nat.gcd (n + 1) 3) (n + 5) = 1 := coprime_gcd_n1_3_n5 n
  have hcop23 : Nat.gcd (n + 2) (n + 3) = 1 := K5ER_gcd_consec_one n 2
  have hg35 : Nat.gcd (n + 3) (n + 5) = 2 := by
    rw [K5ER_gcd_add_right (n + 3) 2]
    have hm : (n + 3) % 2 = 0 := by
      rw [← Nat.mod_mod_of_dvd (n + 3) (by decide : 2 ∣ 4), hn3]
    exact gcd_two_of_mod_two_eq_zero hm
  unfold g5
  rw [← gcd_mul_left_of_coprime_right hcop3, hL4,
      gcd_mul_right_of_coprime_right (K5ER_gcd_consec_one n 4),
      Nat.mul_assoc ((n + 1) / 2) (n + 2) (n + 3),
      gcd_mul_left_of_coprime_right hcop_half,
      gcd_mul_of_coprime hcop23,
      K5ER_gcd_add_right (n + 2) 3, hg35, Nat.mul_comm]

/-- Theorem 22: When `n ≡ 3 (mod 4)`, `g5 n = 4 * gcd(n + 2, 3)`. -/
theorem K5ER_g5_mod4_eq3 {n : Nat} (h4 : n % 4 = 3) : g5 n = 4 * Nat.gcd (n + 2) 3 := by
  have hodd : n % 2 = 1 := by
    rw [← Nat.mod_mod_of_dvd n (by decide : 2 ∣ 4), h4]
  have hn1 : (n + 1) % 4 = 0 := add_mod_const (by decide) h4
  have hn3 : (n + 3) % 4 = 2 := add_mod_const (by decide) h4
  have hg3 : g3 n = 2 := by
    rw [K5ER_g3_eq_gcd_two, gcd_two_of_mod_two_eq_zero (add_mod_const (by decide) hodd)]
  have hg4 : g4 n = Nat.gcd (n + 1) 3 := K5ER_g4_odd hodd
  have hdiv2 : n + 3 = 2 * ((n + 3) / 2) := by
    have h := Nat.div_add_mod (n + 3) 2
    have hm : (n + 3) % 2 = 0 := add_mod_const (by decide) hodd
    rw [hm, Nat.add_zero] at h
    exact h.symm
  have hhalf_odd : ((n + 3) / 2) % 2 = 1 := by
    have h := Nat.div_add_mod (n + 3) 4
    rw [hn3] at h
    have hq : (n + 3) / 2 = 2 * ((n + 3) / 4) + 1 := by
      have hmul : 2 * ((n + 3) / 2) = 2 * (2 * ((n + 3) / 4) + 1) := by
        rw [← hdiv2, Nat.mul_add, ← Nat.mul_assoc]
        exact h.symm
      exact Nat.eq_of_mul_eq_mul_left (by decide : 0 < 2) hmul
    rw [hq, Nat.add_mod, Nat.mul_mod_right, Nat.zero_add]
  have hL4 : Nat.gcd (n + 1) 3 * L4 n = (n + 1) * (n + 2) * ((n + 3) / 2) * (n + 4) := by
    have h2 : g2 n * L2 n = (n + 1) * (n + 2) := Nat.gcd_mul_lcm (n + 1) (n + 2)
    have h3 : g3 n * L3 n = L2 n * (n + 3) := Nat.gcd_mul_lcm (L2 n) (n + 3)
    have h4eq : g4 n * L4 n = L3 n * (n + 4) := Nat.gcd_mul_lcm (L3 n) (n + 4)
    rw [K5ER_g2_eq_one, Nat.one_mul] at h2
    rw [hg3, h2, hdiv2] at h3
    have hL3 : L3 n = (n + 1) * (n + 2) * ((n + 3) / 2) := by
      apply Nat.eq_of_mul_eq_mul_left (by decide : 0 < 2)
      rw [h3]
      simp only [Nat.mul_assoc, Nat.mul_left_comm]
    rw [hg4, hL3] at h4eq
    exact h4eq
  have hcop_half : Nat.gcd ((n + 3) / 2) (n + 5) = 1 := by
    have hsub : Nat.gcd ((n + 3) / 2) (n + 5) ∣ Nat.gcd (n + 3) (n + 5) := by
      apply Nat.dvd_gcd
      · have hmul : (n + 3) / 2 ∣ n + 3 := by
          refine ⟨2, ?_⟩
          rw [Nat.mul_comm]
          exact hdiv2
        exact Nat.dvd_trans (Nat.gcd_dvd_left _ _) hmul
      · exact Nat.gcd_dvd_right _ _
    have hg35 : Nat.gcd (n + 3) (n + 5) = 2 := by
      rw [K5ER_gcd_add_right (n + 3) 2]
      have hm : (n + 3) % 2 = 0 := add_mod_const (by decide) hodd
      exact gcd_two_of_mod_two_eq_zero hm
    rw [hg35] at hsub
    have hodd_d : Nat.gcd ((n + 3) / 2) (n + 5) ∣ 1 := by
      have hcop2 : Nat.gcd ((n + 3) / 2) 2 = 1 := gcd_two_of_mod_two_eq_one hhalf_odd
      rw [← hcop2]
      exact Nat.dvd_gcd (Nat.gcd_dvd_left _ _) hsub
    exact eq_one_of_dvd_one hodd_d
  have hcop3 : Nat.gcd (Nat.gcd (n + 1) 3) (n + 5) = 1 := coprime_gcd_n1_3_n5 n
  have hg15 : Nat.gcd (n + 1) (n + 5) = 4 := by
    rw [K5ER_gcd_add_right (n + 1) 4, gcd_four_of_mod_four_eq_zero hn1]
  unfold g5
  rw [← gcd_mul_left_of_coprime_right hcop3, hL4,
      gcd_mul_right_of_coprime_right (K5ER_gcd_consec_one n 4),
      gcd_mul_right_of_coprime_right hcop_half,
      gcd_mul_of_coprime (K5ER_gcd_consec_one n 1),
      hg15, K5ER_gcd_add_right (n + 2) 3]

/-- Theorem 23: The product of the four step GCDs equals `D_k5 n = D_two n * D_three n`. -/
theorem K5ER_g_prod_eq_D_k5 (n : Nat) :
    g2 n * g3 n * g4 n * g5 n = D_k5 n := by
  unfold D_k5 D_two
  have hmod4 : n % 4 < 4 := Nat.mod_lt n (by decide)
  match h4 : n % 4 with
  | 0 =>
    have heven : n % 2 = 0 := by rw [← Nat.mod_mod_of_dvd n (by decide : 2 ∣ 4), h4]
    have hg3 : g3 n = 1 := by
      rw [K5ER_g3_eq_gcd_two, gcd_two_of_mod_two_eq_one (add_mod_const (by decide) heven)]
    rw [K5ER_g2_eq_one, hg3, K5ER_g4_even heven, K5ER_g5_even heven,
        Nat.one_mul, Nat.mul_assoc, gcd_n1_3_mul_gcd_n2_3]; rfl
  | 1 =>
    have hodd : n % 2 = 1 := by rw [← Nat.mod_mod_of_dvd n (by decide : 2 ∣ 4), h4]
    have hg3 : g3 n = 2 := by
      rw [K5ER_g3_eq_gcd_two, gcd_two_of_mod_two_eq_zero (add_mod_const (by decide) hodd)]
    rw [K5ER_g2_eq_one, hg3, K5ER_g4_odd hodd, K5ER_g5_mod4_eq1 h4, Nat.one_mul]
    calc
      2 * Nat.gcd (n + 1) 3 * (2 * Nat.gcd (n + 2) 3)
          = (2 * 2) * (Nat.gcd (n + 1) 3 * Nat.gcd (n + 2) 3) := by
            rw [Nat.mul_assoc 2, Nat.mul_left_comm (Nat.gcd (n + 1) 3) 2, ← Nat.mul_assoc 2 2]
      _   = 4 * D_three n := by rw [gcd_n1_3_mul_gcd_n2_3]
  | 2 =>
    have heven : n % 2 = 0 := by rw [← Nat.mod_mod_of_dvd n (by decide : 2 ∣ 4), h4]
    have hg3 : g3 n = 1 := by
      rw [K5ER_g3_eq_gcd_two, gcd_two_of_mod_two_eq_one (add_mod_const (by decide) heven)]
    rw [K5ER_g2_eq_one, hg3, K5ER_g4_even heven, K5ER_g5_even heven,
        Nat.one_mul, Nat.mul_assoc, gcd_n1_3_mul_gcd_n2_3]; rfl
  | 3 =>
    have hodd : n % 2 = 1 := by rw [← Nat.mod_mod_of_dvd n (by decide : 2 ∣ 4), h4]
    have hg3 : g3 n = 2 := by
      rw [K5ER_g3_eq_gcd_two, gcd_two_of_mod_two_eq_zero (add_mod_const (by decide) hodd)]
    rw [K5ER_g2_eq_one, hg3, K5ER_g4_odd hodd, K5ER_g5_mod4_eq3 h4, Nat.one_mul]
    calc
      2 * Nat.gcd (n + 1) 3 * (4 * Nat.gcd (n + 2) 3)
          = (2 * 4) * (Nat.gcd (n + 1) 3 * Nat.gcd (n + 2) 3) := by
            rw [Nat.mul_assoc 2, Nat.mul_left_comm (Nat.gcd (n + 1) 3) 4, ← Nat.mul_assoc 2 4]
      _   = 8 * D_three n := by rw [gcd_n1_3_mul_gcd_n2_3]
  | k + 4 =>
    rw [h4] at hmod4
    exact False.elim (Nat.not_lt_of_ge (Nat.le_add_left 4 k) hmod4)

/-- Theorem 24: Master exact identity `prod5 n = D_k5 n * lcm5 n` for all `n`. -/
theorem K5ER_prod5_eq_D_k5_mul_lcm5 (n : Nat) :
    prod5 n = D_k5 n * lcm5 n := by
  rw [K5ER_prod5_eq_g_mul_lcm5, K5ER_g_prod_eq_D_k5]

/-- Theorem 25: Exact quotient `prod5 n / lcm5 n = D_k5 n` for all `n`. -/
theorem K5ER_prod5_div_lcm5 (n : Nat) :
    prod5 n / lcm5 n = D_k5 n := by
  rw [K5ER_prod5_eq_D_k5_mul_lcm5, Nat.mul_div_cancel (D_k5 n) (K5ER_lcm5_pos n)]

/-- Theorem 26: `D_k5` is periodic with period 12. -/
theorem K5ER_D_k5_periodic_12 (n : Nat) : D_k5 (n + 12) = D_k5 n := by
  unfold D_k5 D_two D_three
  have h4 : (n + 12) % 4 = n % 4 := by
    rw [Nat.add_mod, show 12 % 4 = 0 from rfl, Nat.add_zero, Nat.mod_mod]
  have h3 : (n + 12) % 3 = n % 3 := by
    rw [Nat.add_mod, show 12 % 3 = 0 from rfl, Nat.add_zero, Nat.mod_mod]
  rw [h4, h3]

/-- Theorem 27: `D_k5` is periodic with period 24. -/
theorem K5ER_D_k5_periodic_24 (n : Nat) : D_k5 (n + 24) = D_k5 n := by
  rw [show n + 24 = (n + 12) + 12 from by rw [Nat.add_assoc],
      K5ER_D_k5_periodic_12, K5ER_D_k5_periodic_12]

/-- Theorem 28: Exact mod-12 valuation table for residues `0, 1, 2, 3, 4, 5`. -/
theorem K5ER_D_k5_mod12_table_0_to_5 (n : Nat) :
    (n % 12 = 0 → D_k5 n = 2) ∧
    (n % 12 = 1 → D_k5 n = 12) ∧
    (n % 12 = 2 → D_k5 n = 6) ∧
    (n % 12 = 3 → D_k5 n = 8) ∧
    (n % 12 = 4 → D_k5 n = 6) ∧
    (n % 12 = 5 → D_k5 n = 12) := by
  have h4 : n % 4 = (n % 12) % 4 := (Nat.mod_mod_of_dvd n (by decide : 4 ∣ 12)).symm
  have h3 : n % 3 = (n % 12) % 3 := (Nat.mod_mod_of_dvd n (by decide : 3 ∣ 12)).symm
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> intro hm <;>
    (unfold D_k5 D_two D_three; rw [h4, h3, hm]; rfl)

/-- Theorem 29: Exact mod-12 valuation table for residues `6, 7, 8, 9, 10, 11`. -/
theorem K5ER_D_k5_mod12_table_6_to_11 (n : Nat) :
    (n % 12 = 6 → D_k5 n = 2) ∧
    (n % 12 = 7 → D_k5 n = 24) ∧
    (n % 12 = 8 → D_k5 n = 6) ∧
    (n % 12 = 9 → D_k5 n = 4) ∧
    (n % 12 = 10 → D_k5 n = 6) ∧
    (n % 12 = 11 → D_k5 n = 24) := by
  have h4 : n % 4 = (n % 12) % 4 := (Nat.mod_mod_of_dvd n (by decide : 4 ∣ 12)).symm
  have h3 : n % 3 = (n % 12) % 3 := (Nat.mod_mod_of_dvd n (by decide : 3 ∣ 12)).symm
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> intro hm <;>
    (unfold D_k5 D_two D_three; rw [h4, h3, hm]; rfl)

/-- Theorem 30: `D_k5 n` always belongs to `{2, 4, 6, 8, 12, 24}`. -/
theorem K5ER_D_k5_mem_six_values (n : Nat) :
    D_k5 n = 2 ∨ D_k5 n = 4 ∨ D_k5 n = 6 ∨ D_k5 n = 8 ∨ D_k5 n = 12 ∨ D_k5 n = 24 := by
  unfold D_k5 D_two D_three
  have h4 : n % 4 < 4 := Nat.mod_lt n (by decide)
  have h3 : n % 3 < 3 := Nat.mod_lt n (by decide)
  match hm4 : n % 4, hm3 : n % 3 with
  | 0, 0 => exact Or.inl rfl
  | 0, 1 => exact Or.inr (Or.inr (Or.inl rfl))
  | 0, 2 => exact Or.inr (Or.inr (Or.inl rfl))
  | 1, 0 => exact Or.inr (Or.inl rfl)
  | 1, 1 => exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl))))
  | 1, 2 => exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl))))
  | 2, 0 => exact Or.inl rfl
  | 2, 1 => exact Or.inr (Or.inr (Or.inl rfl))
  | 2, 2 => exact Or.inr (Or.inr (Or.inl rfl))
  | 3, 0 => exact Or.inr (Or.inr (Or.inr (Or.inl rfl)))
  | 3, 1 => exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inr rfl))))
  | 3, 2 => exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inr rfl))))
  | k + 4, _ =>
    rw [hm4] at h4
    exact False.elim (Nat.not_lt_of_ge (Nat.le_add_left 4 k) h4)
  | _, k + 3 =>
    rw [hm3] at h3
    exact False.elim (Nat.not_lt_of_ge (Nat.le_add_left 3 k) h3)

/-- Theorem 31: `D_k5 n` always divides 24. -/
theorem K5ER_D_k5_dvd_24 (n : Nat) : D_k5 n ∣ 24 := by
  rcases K5ER_D_k5_mem_six_values n with h | h | h | h | h | h <;> rw [h] <;> decide

/-- Theorem 32: `2 <= D_k5 n <= 24` for all `n`. -/
theorem K5ER_D_k5_bounds (n : Nat) : 2 ≤ D_k5 n ∧ D_k5 n ≤ 24 := by
  rcases K5ER_D_k5_mem_six_values n with h | h | h | h | h | h <;> rw [h] <;> exact ⟨by decide, by decide⟩

/-- Theorem 33: The 2-adic excess `D_two n` always divides 8. -/
theorem K5ER_D_two_dvd_8 (n : Nat) : D_two n ∣ 8 := by
  unfold D_two
  cases n % 4 with
  | zero => decide
  | succ k =>
    cases k with
    | zero => decide
    | succ k2 =>
      cases k2 with
      | zero => decide
      | succ _ => exact Nat.dvd_refl 8

/-- Theorem 34: The 3-adic excess `D_three n` always divides 3. -/
theorem K5ER_D_three_dvd_3 (n : Nat) : D_three n ∣ 3 := by
  unfold D_three
  cases n % 3 with
  | zero => decide
  | succ _ => exact Nat.dvd_refl 3

/-! ==========================================================================
§3. Cross-Multiplication, Strict Monotonicity & Exact 7-Ratio Classification
========================================================================== -/

/-- Theorem 35: Equal LCMs imply the exact cross-product identity
    `prod5 m * D_k5 n = prod5 n * D_k5 m`. -/
theorem K5ER_lcm5_eq_implies_cross_prod {n m : Nat} (heq : lcm5 n = lcm5 m) :
    prod5 m * D_k5 n = prod5 n * D_k5 m := by
  rw [K5ER_prod5_eq_D_k5_mul_lcm5 m, K5ER_prod5_eq_D_k5_mul_lcm5 n, heq]
  simp only [Nat.mul_comm, Nat.mul_left_comm]

/-- Theorem 36: `prod5` is strictly increasing on `Nat`. -/
theorem K5ER_prod5_strict_mono {n m : Nat} (hnm : n < m) : prod5 n < prod5 m := by
  unfold prod5
  have h1 : n + 1 < m + 1 := Nat.add_lt_add_right hnm 1
  have h2 : n + 2 < m + 2 := Nat.add_lt_add_right hnm 2
  have h3 : n + 3 < m + 3 := Nat.add_lt_add_right hnm 3
  have h4 : n + 4 < m + 4 := Nat.add_lt_add_right hnm 4
  have h5 : n + 5 < m + 5 := Nat.add_lt_add_right hnm 5
  exact nat_mul_lt_mul_of_pos_strict
    (nat_mul_lt_mul_of_pos_strict
      (nat_mul_lt_mul_of_pos_strict
        (nat_mul_lt_mul_of_pos_strict h1 h2) h3) h4) h5

/-- Theorem 37: For disjoint blocks `n + 5 <= m`, `prod5 n < prod5 m` strictly. -/
theorem K5ER_prod5_disjoint_strict_lt {n m : Nat} (hdisj : n + 5 ≤ m) :
    prod5 n < prod5 m := by
  have hnm : n < m := Nat.lt_of_lt_of_le (Nat.lt_add_of_pos_right (by decide : 0 < 5)) hdisj
  exact K5ER_prod5_strict_mono hnm

/-- Theorem 38: Strict excess inequality: `n + 5 <= m` and `lcm5 n = lcm5 m` force
    `D_k5 n < D_k5 m` strictly (immediately ruling out `R <= 1`). -/
theorem K5ER_lcm5_eq_disjoint_D_strict_lt {n m : Nat}
    (hdisj : n + 5 ≤ m) (heq : lcm5 n = lcm5 m) : D_k5 n < D_k5 m := by
  have hlt : prod5 n < prod5 m := K5ER_prod5_disjoint_strict_lt hdisj
  rw [K5ER_prod5_eq_D_k5_mul_lcm5 n, K5ER_prod5_eq_D_k5_mul_lcm5 m, heq,
      Nat.mul_comm (D_k5 n) (lcm5 m), Nat.mul_comm (D_k5 m) (lcm5 m)] at hlt
  exact nat_lt_of_mul_lt_mul_left_strict (K5ER_lcm5_pos m) hlt

/-- Theorem 39: Contrapositive: if `n + 5 <= m` and `D_k5 m <= D_k5 n`, then `lcm5 n ≠ lcm5 m`. -/
theorem K5ER_lcm5_eq_rules_out_D_ge {n m : Nat}
    (hdisj : n + 5 ≤ m) (hge : D_k5 m ≤ D_k5 n) : lcm5 n ≠ lcm5 m := by
  intro heq
  exact Nat.not_lt_of_ge hge (K5ER_lcm5_eq_disjoint_D_strict_lt hdisj heq)

/-- Theorem 40: No disjoint solution exists with `D_k5 n = 24` (`n ≡ 7, 11 mod 12`). -/
theorem K5ER_lcm5_eq_rules_out_Dn_24 {n m : Nat}
    (hdisj : n + 5 ≤ m) (h24 : D_k5 n = 24) : lcm5 n ≠ lcm5 m := by
  apply K5ER_lcm5_eq_rules_out_D_ge hdisj
  rw [h24]
  exact (K5ER_D_k5_bounds m).2

/-- Theorem 41: No disjoint solution exists with `D_k5 m = 2` (`m ≡ 0, 6 mod 12`). -/
theorem K5ER_lcm5_eq_rules_out_Dm_2 {n m : Nat}
    (hdisj : n + 5 ≤ m) (h2 : D_k5 m = 2) : lcm5 n ≠ lcm5 m := by
  apply K5ER_lcm5_eq_rules_out_D_ge hdisj
  rw [h2]
  exact (K5ER_D_k5_bounds n).1

/-- Theorem 42: No disjoint solution exists with `n % 12 = m % 12`. -/
theorem K5ER_lcm5_eq_rules_out_same_mod12 {n m : Nat}
    (hdisj : n + 5 ≤ m) (hmod : n % 12 = m % 12) : lcm5 n ≠ lcm5 m := by
  apply K5ER_lcm5_eq_rules_out_D_ge hdisj
  have hD : D_k5 m = D_k5 n := by
    unfold D_k5 D_two D_three
    have h4m : m % 4 = (m % 12) % 4 := (Nat.mod_mod_of_dvd m (by decide : 4 ∣ 12)).symm
    have h4n : n % 4 = (n % 12) % 4 := (Nat.mod_mod_of_dvd n (by decide : 4 ∣ 12)).symm
    have h3m : m % 3 = (m % 12) % 3 := (Nat.mod_mod_of_dvd m (by decide : 3 ∣ 12)).symm
    have h3n : n % 3 = (n % 12) % 3 := (Nat.mod_mod_of_dvd n (by decide : 3 ∣ 12)).symm
    rw [h4m, h4n, h3m, h3n, hmod]
  rw [hD]
  exact Nat.le_refl (D_k5 n)

/-- Theorem 43: Exact 7-ratio classification for any `dn < dm` in `{2, 4, 6, 8, 12, 24}`:
    `dm / dn ∈ {4/3, 3/2, 2, 3, 4, 6, 12}`. -/
theorem K5ER_ratio_classification_7 {dn dm : Nat}
    (hn : dn = 2 ∨ dn = 4 ∨ dn = 6 ∨ dn = 8 ∨ dn = 12 ∨ dn = 24)
    (hm : dm = 2 ∨ dm = 4 ∨ dm = 6 ∨ dm = 8 ∨ dm = 12 ∨ dm = 24)
    (hlt : dn < dm) :
    (3 * dm = 4 * dn) ∨ (2 * dm = 3 * dn) ∨ (dm = 2 * dn) ∨
    (dm = 3 * dn) ∨ (dm = 4 * dn) ∨ (dm = 6 * dn) ∨ (dm = 12 * dn) := by
  rcases hn with rfl | rfl | rfl | rfl | rfl | rfl <;>
  rcases hm with rfl | rfl | rfl | rfl | rfl | rfl
  · exact False.elim (Nat.lt_irrefl _ hlt)
  · exact Or.inr (Or.inr (Or.inl rfl))
  · exact Or.inr (Or.inr (Or.inr (Or.inl rfl)))
  · exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl))))
  · exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl)))))
  · exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr rfl)))))
  · exact False.elim (Nat.not_lt_of_ge (by decide : 2 ≤ 4) hlt)
  · exact False.elim (Nat.lt_irrefl _ hlt)
  · exact Or.inr (Or.inl rfl)
  · exact Or.inr (Or.inr (Or.inl rfl))
  · exact Or.inr (Or.inr (Or.inr (Or.inl rfl)))
  · exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl)))))
  · exact False.elim (Nat.not_lt_of_ge (by decide : 2 ≤ 6) hlt)
  · exact False.elim (Nat.not_lt_of_ge (by decide : 4 ≤ 6) hlt)
  · exact False.elim (Nat.lt_irrefl _ hlt)
  · exact Or.inl rfl
  · exact Or.inr (Or.inr (Or.inl rfl))
  · exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inl rfl))))
  · exact False.elim (Nat.not_lt_of_ge (by decide : 2 ≤ 8) hlt)
  · exact False.elim (Nat.not_lt_of_ge (by decide : 4 ≤ 8) hlt)
  · exact False.elim (Nat.not_lt_of_ge (by decide : 6 ≤ 8) hlt)
  · exact False.elim (Nat.lt_irrefl _ hlt)
  · exact Or.inr (Or.inl rfl)
  · exact Or.inr (Or.inr (Or.inr (Or.inl rfl)))
  · exact False.elim (Nat.not_lt_of_ge (by decide : 2 ≤ 12) hlt)
  · exact False.elim (Nat.not_lt_of_ge (by decide : 4 ≤ 12) hlt)
  · exact False.elim (Nat.not_lt_of_ge (by decide : 6 ≤ 12) hlt)
  · exact False.elim (Nat.not_lt_of_ge (by decide : 8 ≤ 12) hlt)
  · exact False.elim (Nat.lt_irrefl _ hlt)
  · exact Or.inr (Or.inr (Or.inl rfl))
  · exact False.elim (Nat.not_lt_of_ge (by decide : 2 ≤ 24) hlt)
  · exact False.elim (Nat.not_lt_of_ge (by decide : 4 ≤ 24) hlt)
  · exact False.elim (Nat.not_lt_of_ge (by decide : 6 ≤ 24) hlt)
  · exact False.elim (Nat.not_lt_of_ge (by decide : 8 ≤ 24) hlt)
  · exact False.elim (Nat.not_lt_of_ge (by decide : 12 ≤ 24) hlt)
  · exact False.elim (Nat.lt_irrefl _ hlt)

/-- Theorem 44: Every disjoint solution `lcm5 n = lcm5 m` (`n + 5 <= m`) satisfies
    one of the exact 7 scaled product equations `s * prod5 m = r * prod5 n`. -/
theorem K5ER_lcm5_eq_7_ratio_equations {n m : Nat}
    (hdisj : n + 5 ≤ m) (heq : lcm5 n = lcm5 m) :
    (3 * prod5 m = 4 * prod5 n) ∨
    (2 * prod5 m = 3 * prod5 n) ∨
    (prod5 m = 2 * prod5 n) ∨
    (prod5 m = 3 * prod5 n) ∨
    (prod5 m = 4 * prod5 n) ∨
    (prod5 m = 6 * prod5 n) ∨
    (prod5 m = 12 * prod5 n) := by
  have hlt : D_k5 n < D_k5 m := K5ER_lcm5_eq_disjoint_D_strict_lt hdisj heq
  have hclass := K5ER_ratio_classification_7 (K5ER_D_k5_mem_six_values n)
    (K5ER_D_k5_mem_six_values m) hlt
  have hpm : prod5 m = D_k5 m * lcm5 m := K5ER_prod5_eq_D_k5_mul_lcm5 m
  have hpn : prod5 n = D_k5 n * lcm5 m := by rw [← heq]; exact K5ER_prod5_eq_D_k5_mul_lcm5 n
  rcases hclass with h | h | h | h | h | h | h
  · left; rw [hpm, hpn, ← Nat.mul_assoc, ← Nat.mul_assoc, h]
  · right; left; rw [hpm, hpn, ← Nat.mul_assoc, ← Nat.mul_assoc, h]
  · right; right; left; rw [hpm, hpn, ← Nat.mul_assoc, h]
  · right; right; right; left; rw [hpm, hpn, ← Nat.mul_assoc, h]
  · right; right; right; right; left; rw [hpm, hpn, ← Nat.mul_assoc, h]
  · right; right; right; right; right; left; rw [hpm, hpn, ← Nat.mul_assoc, h]
  · right; right; right; right; right; right; rw [hpm, hpn, ← Nat.mul_assoc, h]

/-- Theorem 45: All 7 reduced curve ratio pairs `(r, s)` are coprime with `s < r`. -/
theorem K5ER_7_ratios_coprime :
    (Nat.gcd 4 3 = 1 ∧ 3 < 4) ∧
    (Nat.gcd 3 2 = 1 ∧ 2 < 3) ∧
    (Nat.gcd 2 1 = 1 ∧ 1 < 2) ∧
    (Nat.gcd 3 1 = 1 ∧ 1 < 3) ∧
    (Nat.gcd 4 1 = 1 ∧ 1 < 4) ∧
    (Nat.gcd 6 1 = 1 ∧ 1 < 6) ∧
    (Nat.gcd 12 1 = 1 ∧ 1 < 12) := by
  decide

/-- Theorem 46: The 7 curve ratios `4/3 < 3/2 < 2 < 3 < 4 < 6 < 12` are strictly ordered
    (hence pairwise distinct). -/
theorem K5ER_7_ratios_pairwise_distinct :
    4 * 2 < 3 * 3 ∧
    3 * 1 < 2 * 2 ∧
    2 < 3 ∧ 3 < 4 ∧ 4 < 6 ∧ 6 < 12 := by
  decide

/-- Theorem 47: Global upper bound `prod5 m <= 12 * prod5 n` for any disjoint solution. -/
theorem K5ER_prod5_ratio_upper_bound {n m : Nat}
    (_hdisj : n + 5 ≤ m) (heq : lcm5 n = lcm5 m) : prod5 m ≤ 12 * prod5 n := by
  have hcross : prod5 m * D_k5 n = prod5 n * D_k5 m := K5ER_lcm5_eq_implies_cross_prod heq
  have hDn : 2 ≤ D_k5 n := (K5ER_D_k5_bounds n).1
  have hDm : D_k5 m ≤ 24 := (K5ER_D_k5_bounds m).2
  have h1 : prod5 m * 2 ≤ prod5 m * D_k5 n := Nat.mul_le_mul_left (prod5 m) hDn
  have h2 : prod5 n * D_k5 m ≤ prod5 n * 24 := Nat.mul_le_mul_left (prod5 n) hDm
  have h3 : 2 * prod5 m ≤ 2 * (12 * prod5 n) := by
    rw [Nat.mul_comm 2 (prod5 m), ← Nat.mul_assoc, Nat.mul_comm 24 (prod5 n)]
    exact Nat.le_trans h1 (by rw [hcross]; exact h2)
  exact Nat.le_of_mul_le_mul_left h3 (by decide : 0 < 2)

/-- Theorem 48: Global lower bound `4 * prod5 n <= 3 * prod5 m` for any disjoint solution. -/
theorem K5ER_prod5_ratio_lower_bound {n m : Nat}
    (hdisj : n + 5 ≤ m) (heq : lcm5 n = lcm5 m) : 4 * prod5 n ≤ 3 * prod5 m := by
  rcases K5ER_lcm5_eq_7_ratio_equations hdisj heq with h | h | h | h | h | h | h
  · rw [h]; exact Nat.le_refl _
  · have h3 : 2 * (3 * prod5 m) = 3 * (2 * prod5 m) := by
      rw [← Nat.mul_assoc, ← Nat.mul_assoc]
    have hge : 2 * (4 * prod5 n) ≤ 2 * (3 * prod5 m) := by
      rw [h3, h, ← Nat.mul_assoc, ← Nat.mul_assoc]
      exact Nat.mul_le_mul_right (prod5 n) (by decide : 8 ≤ 9)
    exact Nat.le_of_mul_le_mul_left hge (by decide : 0 < 2)
  · rw [h, ← Nat.mul_assoc]; exact Nat.mul_le_mul_right (prod5 n) (by decide : 4 ≤ 6)
  · rw [h, ← Nat.mul_assoc]; exact Nat.mul_le_mul_right (prod5 n) (by decide : 4 ≤ 9)
  · rw [h, ← Nat.mul_assoc]; exact Nat.mul_le_mul_right (prod5 n) (by decide : 4 ≤ 12)
  · rw [h, ← Nat.mul_assoc]; exact Nat.mul_le_mul_right (prod5 n) (by decide : 4 ≤ 18)
  · rw [h, ← Nat.mul_assoc]; exact Nat.mul_le_mul_right (prod5 n) (by decide : 4 ≤ 36)

/-! ==========================================================================
§4. Midpoint Quintic & Exact Homogeneous Genus-2 Discriminant Reduction
========================================================================== -/

/-- Theorem 49: Midpoint factorization `(prod5 n : Int) = P5_int ((n : Int) + 3)`. -/
theorem K5ER_prod5_midpoint_int (n : Nat) :
    ((prod5 n : Nat) : Int) = P5_int ((n : Int) + 3) := by
  let x : Int := (n : Int) + 3
  have hx1 : ((n + 1 : Nat) : Int) = x - 2 := by
    simp only [x, Int.natCast_add, Int.sub_eq_add_neg, Int.add_assoc]; rfl
  have hx2 : ((n + 2 : Nat) : Int) = x - 1 := by
    simp only [x, Int.natCast_add, Int.sub_eq_add_neg, Int.add_assoc]; rfl
  have hx3 : ((n + 3 : Nat) : Int) = x := by
    simp only [x, Int.natCast_add]; rfl
  have hx4 : ((n + 4 : Nat) : Int) = x + 1 := by
    simp only [x, Int.natCast_add, Int.add_assoc]; rfl
  have hx5 : ((n + 5 : Nat) : Int) = x + 2 := by
    simp only [x, Int.natCast_add, Int.add_assoc]; rfl
  have hdiff1 : (x - 1) * (x + 1) = x * x - 1 := by
    simp only [Int.sub_eq_add_neg, Int.add_mul, Int.mul_add, Int.neg_mul,
               Int.one_mul, Int.mul_one, Int.add_assoc]
    rw [← Int.add_assoc (-x) x (-1), Int.add_left_neg, Int.zero_add]
  have hdiff2 : (x - 2) * (x + 2) = x * x - 4 := by
    simp only [Int.sub_eq_add_neg, Int.add_mul, Int.mul_add, Int.neg_mul,
               Int.add_assoc]
    rw [Int.mul_comm x 2, ← Int.add_assoc (-(2 * x)) (2 * x), Int.add_left_neg, Int.zero_add]
    rfl
  unfold prod5 P5_int
  simp only [Int.natCast_mul]
  rw [hx1, hx2, hx3, hx4, hx5]
  calc
    (x - 2) * (x - 1) * x * (x + 1) * (x + 2)
        = x * ((x - 1) * (x + 1)) * ((x - 2) * (x + 2)) := by
          simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    _   = x * (x * x - 1) * (x * x - 4) := by rw [hdiff1, hdiff2]

/-- Theorem 50: Expanded quintic form `P5_int x = x^5 - 5x^3 + 4x`. -/
theorem K5ER_P5_int_expanded (x : Int) :
    P5_int x = x * x * x * x * x - 5 * (x * x * x) + 4 * x := by
  unfold P5_int
  have h1 : (x * x - 1) * (x * x - 4) = x * x * (x * x) - 5 * (x * x) + 4 := by
    simp only [Int.sub_eq_add_neg, Int.add_mul, Int.mul_add, Int.neg_mul, Int.mul_neg,
               Int.one_mul, Int.neg_neg, Int.neg_add, Int.add_assoc]
    have h5 : -(x * x * 4) + -(x * x) = -(5 * (x * x)) := by
      have h4 : -(x * x * 4) = (-4 : Int) * (x * x) := by rw [Int.mul_comm (x * x) 4, ← Int.neg_mul]
      have h1' : -(x * x) = (-1 : Int) * (x * x) := by rw [Int.neg_mul, Int.one_mul]
      rw [h4, h1', ← Int.add_mul]
      have hc : ((-4 : Int) + (-1)) * (x * x) = -(5 * (x * x)) := by
        rw [show (-4 : Int) + (-1) = -5 from rfl, Int.neg_mul]
      exact hc
    rw [Int.add_left_comm (-(x * x)) (-(x * x * 4)),
        ← Int.add_assoc (-(x * x * 4)) (-(x * x)), h5]
  rw [Int.mul_assoc x (x * x - 1) (x * x - 4), h1]
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg]
  have ha : x * (x * x * (x * x)) = x * x * x * x * x := by simp only [Int.mul_assoc]
  have hb : x * (5 * (x * x)) = 5 * (x * x * x) := by simp only [Int.mul_assoc, Int.mul_comm]
  have hc : x * 4 = 4 * x := Int.mul_comm x 4
  rw [ha, hb, hc]

/-- Theorem 51: `P5_int` is an odd polynomial: `P5_int (-x) = - P5_int x`. -/
theorem K5ER_P5_int_odd (x : Int) : P5_int (-x) = - P5_int x := by
  unfold P5_int
  rw [Int.neg_mul_neg, Int.neg_mul, Int.neg_mul]

/-- Theorem 52: Exact quadratic reduction in `u = x^2` from `s * P5_int y = r * P5_int x`
    and `q * y = p * x` (`x ≠ 0`). -/
theorem K5ER_scaled_midpoint_quadratic {r s x y p q : Int}
    (heq : s * P5_int y = r * P5_int x) (hrat : q * y = p * x) (hx : x ≠ 0) :
    (s * (p * p * p * p * p) - r * (q * q * q * q * q)) * (x * x) * (x * x)
    + (-5 * (s * (p * p * p) * (q * q) - r * (q * q * q * q * q))) * (x * x)
    + 4 * (s * p * (q * q * q * q) - r * (q * q * q * q * q)) = 0 := by
  have hmul : q * q * q * q * q * (s * P5_int y) = q * q * q * q * q * (r * P5_int x) :=
    congrArg (fun z => q * q * q * q * q * z) heq
  have hLHS : q * q * q * q * q * (s * P5_int y)
      = x * (s * (p * p * p * p * p) * (x * x) * (x * x)
             - 5 * (s * (p * p * p) * (q * q)) * (x * x)
             + 4 * (s * p * (q * q * q * q))) := by
    rw [K5ER_P5_int_expanded y]
    simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg]
    have hqy5 : q * q * q * q * q * (s * (y * y * y * y * y))
        = x * (s * (p * p * p * p * p) * (x * x) * (x * x)) := by
      have h5 : (q * y) * (q * y) * (q * y) * (q * y) * (q * y)
          = (p * x) * (p * x) * (p * x) * (p * x) * (p * x) := by rw [hrat]
      have hL : q * q * q * q * q * (s * (y * y * y * y * y))
          = s * ((q * y) * (q * y) * (q * y) * (q * y) * (q * y)) := by
        simp only [Int.mul_comm, Int.mul_left_comm]
      have hR : x * (s * (p * p * p * p * p) * (x * x) * (x * x))
          = s * ((p * x) * (p * x) * (p * x) * (p * x) * (p * x)) := by
        simp only [Int.mul_comm, Int.mul_left_comm]
      rw [hL, h5, ← hR]
    have hqy3 : q * q * q * q * q * (s * (5 * (y * y * y)))
        = x * (5 * (s * (p * p * p) * (q * q)) * (x * x)) := by
      have h3 : (q * y) * (q * y) * (q * y) = (p * x) * (p * x) * (p * x) := by rw [hrat]
      have hL : q * q * q * q * q * (s * (5 * (y * y * y)))
          = 5 * s * (q * q) * ((q * y) * (q * y) * (q * y)) := by
        simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      have hR : x * (5 * (s * (p * p * p) * (q * q)) * (x * x))
          = 5 * s * (q * q) * ((p * x) * (p * x) * (p * x)) := by
        simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      rw [hL, h3, ← hR]
    have hqy1 : q * q * q * q * q * (s * (4 * y))
        = x * (4 * (s * p * (q * q * q * q))) := by
      have hL : q * q * q * q * q * (s * (4 * y))
          = 4 * s * (q * q * q * q) * (q * y) := by
        simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      have hR : x * (4 * (s * p * (q * q * q * q)))
          = 4 * s * (q * q * q * q) * (p * x) := by
        simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      rw [hL, hrat, ← hR]
    rw [hqy5, hqy3, hqy1]
  have hRHS : q * q * q * q * q * (r * P5_int x)
      = x * (r * (q * q * q * q * q) * (x * x) * (x * x)
             - 5 * (r * (q * q * q * q * q)) * (x * x)
             + 4 * (r * (q * q * q * q * q))) := by
    rw [K5ER_P5_int_expanded x]
    simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg]
    have hr5 : q * q * q * q * q * (r * (x * x * x * x * x))
        = x * (r * (q * q * q * q * q) * (x * x) * (x * x)) := by
      simp only [Int.mul_comm, Int.mul_left_comm]
    have hr3 : q * q * q * q * q * (r * (5 * (x * x * x)))
        = x * (5 * (r * (q * q * q * q * q)) * (x * x)) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have hr1 : q * q * q * q * q * (r * (4 * x))
        = x * (4 * (r * (q * q * q * q * q))) := by
      simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    rw [hr5, hr3, hr1]
  rw [hLHS, hRHS] at hmul
  have hsub : x * ((s * (p * p * p * p * p) - r * (q * q * q * q * q)) * (x * x) * (x * x)
      + (-5 * (s * (p * p * p) * (q * q) - r * (q * q * q * q * q))) * (x * x)
      + 4 * (s * p * (q * q * q * q) - r * (q * q * q * q * q))) = 0 := by
    have hdiff : x * (s * (p * p * p * p * p) * (x * x) * (x * x)
             - 5 * (s * (p * p * p) * (q * q)) * (x * x)
             + 4 * (s * p * (q * q * q * q)))
        - x * (r * (q * q * q * q * q) * (x * x) * (x * x)
             - 5 * (r * (q * q * q * q * q)) * (x * x)
             + 4 * (r * (q * q * q * q * q))) = 0 :=
      Int.sub_eq_zero.mpr hmul
    rw [← Int.mul_sub] at hdiff
    have hsub3 : ∀ a1 a2 a3 b1 b2 b3 : Int,
        (a1 - a2 + a3) - (b1 - b2 + b3) = (a1 - b1) + (b2 - a2) + (a3 - b3) := fun a1 a2 a3 b1 b2 b3 => by
      simp only [Int.sub_eq_add_neg, Int.neg_add, Int.neg_neg, Int.add_assoc]
      rw [Int.add_left_comm (-a2) a3, Int.add_left_comm (-a2) (-b1),
          Int.add_left_comm a3 (-b1), Int.add_left_comm a3 (-a2),
          Int.add_left_comm a3 b2, Int.add_left_comm (-a2) b2]
    have hinner :
        (s * (p * p * p * p * p) * (x * x) * (x * x)
           - 5 * (s * (p * p * p) * (q * q)) * (x * x)
           + 4 * (s * p * (q * q * q * q)))
        - (r * (q * q * q * q * q) * (x * x) * (x * x)
           - 5 * (r * (q * q * q * q * q)) * (x * x)
           + 4 * (r * (q * q * q * q * q)))
        = (s * (p * p * p * p * p) - r * (q * q * q * q * q)) * (x * x) * (x * x)
          + (-5 * (s * (p * p * p) * (q * q) - r * (q * q * q * q * q))) * (x * x)
          + 4 * (s * p * (q * q * q * q) - r * (q * q * q * q * q)) := by
      rw [hsub3]
      have ht1 : s * (p * p * p * p * p) * (x * x) * (x * x) - r * (q * q * q * q * q) * (x * x) * (x * x)
          = (s * (p * p * p * p * p) - r * (q * q * q * q * q)) * (x * x) * (x * x) := by
        rw [Int.sub_mul, Int.sub_mul]
      have ht2 : 5 * (r * (q * q * q * q * q)) * (x * x) - 5 * (s * (p * p * p) * (q * q)) * (x * x)
          = (-5 * (s * (p * p * p) * (q * q) - r * (q * q * q * q * q))) * (x * x) := by
        rw [Int.mul_sub, Int.neg_mul, Int.neg_mul, Int.sub_eq_add_neg, Int.sub_eq_add_neg,
            Int.neg_neg, Int.add_comm (-(5 * (s * (p * p * p) * (q * q)))), Int.add_mul, ← Int.neg_mul]
      have ht3 : 4 * (s * p * (q * q * q * q)) - 4 * (r * (q * q * q * q * q))
          = 4 * (s * p * (q * q * q * q) - r * (q * q * q * q * q)) := by
        rw [Int.mul_sub]
      rw [ht1, ht2, ht3]
    rw [← hinner]
    exact hdiff
  rcases Int.mul_eq_zero.mp hsub with hx0 | hquad
  · exact False.elim (hx hx0)
  · exact hquad

/-- Theorem 53: Completing the square over `Int`: `A*u^2 + B*u + C = 0 → (2*A*u + B)^2 = B^2 - 4*A*C`. -/
theorem K5ER_completing_square_int {A B C u : Int} (hq : A * u * u + B * u + C = 0) :
    (2 * A * u + B) * (2 * A * u + B) = B * B - 4 * A * C := by
  have h4A : 4 * A * (A * u * u + B * u + C) = 0 := by rw [hq, Int.mul_zero]
  have hid : (2 * A * u + B) * (2 * A * u + B) - (B * B - 4 * A * C)
      = 4 * A * (A * u * u + B * u + C) := by
    have hL : (2 * A * u + B) * (2 * A * u + B)
        = 4 * A * (A * u * u) + 4 * A * (B * u) + B * B := by
      simp only [Int.add_mul, Int.mul_add]
      have h1 : 2 * A * u * (2 * A * u) = 4 * A * (A * u * u) := by
        have h22 : (2 : Int) * 2 = 4 := rfl
        rw [← h22]; simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      have h2 : 2 * A * u * B + B * (2 * A * u) = 4 * A * (B * u) := by
        have hsym : B * (2 * A * u) = 2 * A * u * B := Int.mul_comm B (2 * A * u)
        rw [hsym, ← Int.add_mul, ← Int.add_mul, ← Int.add_mul,
            show (2 : Int) + 2 = 4 from rfl]
        simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
      rw [h1]
      simp only [Int.add_assoc]
      rw [Int.add_comm (B * (2 * A * u)) (2 * A * u * B + B * B),
          Int.add_assoc (2 * A * u * B), Int.add_comm (B * B) (B * (2 * A * u)),
          ← Int.add_assoc (2 * A * u * B), h2]
    rw [hL]
    simp only [Int.sub_eq_add_neg, Int.mul_add, Int.neg_add, Int.neg_neg, Int.add_assoc]
    rw [← Int.add_assoc (B * B) (-(B * B)), Int.add_right_neg, Int.zero_add]
  exact Int.sub_eq_zero.mp (by rw [hid, h4A])

/-- Theorem 54: Exact homogeneous discriminant identity `B^2 - 4*A*C = q^4 * F_hom r s p q`. -/
theorem K5ER_discriminant_eq_q4_F_hom (r s p q : Int) :
    (-5 * (s * (p * p * p) * (q * q) - r * (q * q * q * q * q))) *
      (-5 * (s * (p * p * p) * (q * q) - r * (q * q * q * q * q)))
    - 4 * (s * (p * p * p * p * p) - r * (q * q * q * q * q)) *
      (4 * (s * p * (q * q * q * q) - r * (q * q * q * q * q)))
    = (q * q * q * q) * F_hom r s p q := by
  let u5 := s * (p * p * p * p * p)
  let u3 := s * (p * p * p) * (q * q)
  let u1 := s * p * (q * q * q * q)
  let v  := r * (q * q * q * q * q)
  have hsq : u5 * u1 = u3 * u3 := by
    simp only [u5, u3, u1, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  change (-5 * (u3 - v)) * (-5 * (u3 - v)) - 4 * (u5 - v) * (4 * (u1 - v))
      = (q * q * q * q) * F_hom r s p q
  rw [int_abstract_disc_id hsq]
  unfold F_hom
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg]
  have ht1 : 9 * (u3 * u3) = (q * q * q * q) * (9 * (s * s) * (p * p * p * p * p * p)) := by
    simp only [u3, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  have ht2 : 16 * (v * u5) = (q * q * q * q) * (16 * (r * s) * (p * p * p * p * p * q)) := by
    simp only [v, u5, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  have ht3 : 50 * (v * u3) = (q * q * q * q) * (50 * (r * s) * (p * p * p * q * q * q)) := by
    simp only [v, u3, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  have ht4 : 16 * (v * u1) = (q * q * q * q) * (16 * (r * s) * (p * q * q * q * q * q)) := by
    simp only [v, u1, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  have ht5 : 9 * (v * v) = (q * q * q * q) * (9 * (r * r) * (q * q * q * q * q * q)) := by
    simp only [v, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  rw [ht1, ht2, ht3, ht4, ht5]

/-- Theorem 55: Master homogeneous genus-2 lift: any nonzero solution of
    `s * P5_int y = r * P5_int x` with `q * y = p * x` yields an integer `W` with
    `W * W = q^4 * F_hom r s p q`. -/
theorem K5ER_master_genus2_homogeneous_lift {r s x y p q : Int}
    (heq : s * P5_int y = r * P5_int x) (hrat : q * y = p * x) (hx : x ≠ 0) :
    ∃ W : Int, W * W = (q * q * q * q) * F_hom r s p q := by
  have hquad := K5ER_scaled_midpoint_quadratic heq hrat hx
  have hsq := K5ER_completing_square_int hquad
  rw [K5ER_discriminant_eq_q4_F_hom] at hsq
  exact ⟨_, hsq⟩

/-- Theorem 56: Direct lift from the `Nat` scaled product equation `s * prod5 m = r * prod5 n`
    to the homogeneous genus-2 curve `W^2 = q^4 * F_hom r s p q`. -/
theorem K5ER_master_genus2_from_lcm5 {r s n m : Nat} {p q : Int}
    (heq : s * prod5 m = r * prod5 n)
    (hrat : q * ((m : Int) + 3) = p * ((n : Int) + 3)) :
    ∃ W : Int, W * W = (q * q * q * q) * F_hom (r : Int) (s : Int) p q := by
  have heqZ : (s : Int) * P5_int ((m : Int) + 3) = (r : Int) * P5_int ((n : Int) + 3) := by
    rw [← K5ER_prod5_midpoint_int m, ← K5ER_prod5_midpoint_int n]
    have hcast : ((s * prod5 m : Nat) : Int) = ((r * prod5 n : Nat) : Int) :=
      congrArg Int.ofNat heq
    simp only [Int.natCast_mul] at hcast
    exact hcast
  have hx : ((n : Int) + 3) ≠ 0 := by omega
  exact K5ER_master_genus2_homogeneous_lift heqZ hrat hx

/-- Theorem 57: Dehomogenization: `F_hom r s t 1 = f_curve r s t`. -/
theorem K5ER_F_hom_dehomogenize (r s t : Int) :
    F_hom r s t 1 = f_curve r s t := by
  unfold F_hom f_curve
  simp only [Int.mul_one]

/-- Theorem 58: Degree-6 homogeneity: `F_hom r s (c * p) (c * q) = c^6 * F_hom r s p q`. -/
theorem K5ER_F_hom_degree6_scale (r s c p q : Int) :
    F_hom r s (c * p) (c * q) = (c * c * c * c * c * c) * F_hom r s p q := by
  unfold F_hom
  simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg]
  have h1 : 9 * (s * s) * ((c * p) * (c * p) * (c * p) * (c * p) * (c * p) * (c * p))
      = (c * c * c * c * c * c) * (9 * (s * s) * (p * p * p * p * p * p)) := by
    simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  have h2 : 16 * (r * s) * ((c * p) * (c * p) * (c * p) * (c * p) * (c * p) * (c * q))
      = (c * c * c * c * c * c) * (16 * (r * s) * (p * p * p * p * p * q)) := by
    simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  have h3 : 50 * (r * s) * ((c * p) * (c * p) * (c * p) * (c * q) * (c * q) * (c * q))
      = (c * c * c * c * c * c) * (50 * (r * s) * (p * p * p * q * q * q)) := by
    simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  have h4 : 16 * (r * s) * ((c * p) * (c * q) * (c * q) * (c * q) * (c * q) * (c * q))
      = (c * c * c * c * c * c) * (16 * (r * s) * (p * q * q * q * q * q)) := by
    simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  have h5 : 9 * (r * r) * ((c * q) * (c * q) * (c * q) * (c * q) * (c * q) * (c * q))
      = (c * c * c * c * c * c) * (9 * (r * r) * (q * q * q * q * q * q)) := by
    simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  rw [h1, h2, h3, h4, h5]

/-- Theorem 59: Exact sum-of-squares decomposition
    `f_curve r s t = (3*s*t^3 - 3*r)^2 + 16*r*s*t*(t^2 - 1)^2`. -/
theorem K5ER_f_curve_sum_of_squares_form (r s t : Int) :
    f_curve r s t =
      (3 * s * (t * t * t) - 3 * r) * (3 * s * (t * t * t) - 3 * r)
      + 16 * (r * s) * t * ((t * t - 1) * (t * t - 1)) := by
  have h1 : (3 * s * (t * t * t) - 3 * r) * (3 * s * (t * t * t) - 3 * r)
      = 9 * (s * s) * (t * t * t * t * t * t) - 18 * (r * s) * (t * t * t) + 9 * (r * r) := by
    rw [int_sub_sq]
    have ha : (3 * s * (t * t * t)) * (3 * s * (t * t * t))
        = 9 * (s * s) * (t * t * t * t * t * t) := by
      have h9 : (3 : Int) * 3 = 9 := rfl
      rw [← h9]; simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have hb : 2 * (3 * s * (t * t * t) * (3 * r)) = 18 * (r * s) * (t * t * t) := by
      have h18 : (2 : Int) * 3 * 3 = 18 := rfl
      rw [← h18]; simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have hc : (3 * r) * (3 * r) = 9 * (r * r) := by
      have h9 : (3 : Int) * 3 = 9 := rfl
      rw [← h9]; simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    rw [ha, hb, hc]
  have h2 : 16 * (r * s) * t * ((t * t - 1) * (t * t - 1))
      = 16 * (r * s) * (t * t * t * t * t) - 32 * (r * s) * (t * t * t) + 16 * (r * s) * t := by
    rw [int_sub_sq, Int.mul_one, Int.one_mul]
    simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg]
    have ht5 : 16 * (r * s) * t * (t * t * (t * t)) = 16 * (r * s) * (t * t * t * t * t) := by
      simp only [Int.mul_assoc]
    have ht3 : 16 * (r * s) * t * (2 * (t * t)) = 32 * (r * s) * (t * t * t) := by
      have h32 : (16 : Int) * 2 = 32 := rfl
      rw [← h32]; simp only [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
    have ht1 : 16 * (r * s) * t * 1 = 16 * (r * s) * t := Int.mul_one _
    rw [ht5, ht3, ht1]
  rw [h1, h2]
  unfold f_curve
  simp only [Int.sub_eq_add_neg, Int.add_assoc]
  have h50 : -(18 * (r * s) * (t * t * t)) + -(32 * (r * s) * (t * t * t))
      = -(50 * (r * s) * (t * t * t)) := by
    rw [← Int.neg_mul, ← Int.neg_mul, ← Int.neg_mul, ← Int.neg_mul,
        ← Int.add_mul, ← Int.add_mul, show (-18 : Int) + (-32) = -50 from rfl,
        Int.neg_mul, Int.neg_mul]
  rw [← h50]
  simp only [Int.add_assoc, Int.add_comm, Int.add_left_comm]

/-- Theorem 60: Strict positivity `0 < f_curve r s t` for all `r > 0`, `s > 0`, `t >= 0`
    (with `r ≠ s` or `t ≠ 1`, in fact whenever `s < r` and `0 <= t`). -/
theorem K5ER_f_curve_pos_for_t_ge_0 {r s t : Int} (hs : 0 < s) (hsr : s < r) (ht : 0 ≤ t) :
    0 < f_curve r s t := by
  rw [K5ER_f_curve_sum_of_squares_form]
  have hr : 0 < r := Int.lt_trans hs hsr
  have hsq1 : 0 ≤ (3 * s * (t * t * t) - 3 * r) * (3 * s * (t * t * t) - 3 * r) := by
    let u := 3 * s * (t * t * t) - 3 * r
    rcases Int.le_total 0 u with hu | hu
    · exact Int.mul_nonneg hu hu
    · have hnu : 0 ≤ -u := Int.neg_nonneg_of_nonpos hu
      rw [← Int.neg_mul_neg]
      exact Int.mul_nonneg hnu hnu
  have hsq2 : 0 ≤ (t * t - 1) * (t * t - 1) := by
    let v := t * t - 1
    rcases Int.le_total 0 v with hv | hv
    · exact Int.mul_nonneg hv hv
    · have hnv : 0 ≤ -v := Int.neg_nonneg_of_nonpos hv
      rw [← Int.neg_mul_neg]
      exact Int.mul_nonneg hnv hnv
  have hterm2 : 0 ≤ 16 * (r * s) * t * ((t * t - 1) * (t * t - 1)) :=
    Int.mul_nonneg (Int.mul_nonneg (Int.mul_nonneg (by decide : (0 : Int) ≤ 16)
      (Int.mul_nonneg (Int.le_of_lt hr) (Int.le_of_lt hs))) ht) hsq2
  by_cases h1 : t = 1
  · rw [h1]
    have hdiff : 3 * s * (1 * 1 * 1) - 3 * r < 0 := by
      simp only [Int.mul_one]
      have hlt : 3 * s < 3 * r := Int.mul_lt_mul_of_pos_left hsr (by decide : (0 : Int) < 3)
      exact Int.sub_neg_of_lt hlt
    have hpos1 : 0 < (3 * s * (1 * 1 * 1) - 3 * r) * (3 * s * (1 * 1 * 1) - 3 * r) := by
      have hneg : 0 < -(3 * s * (1 * 1 * 1) - 3 * r) := Int.neg_pos_of_neg hdiff
      rw [← Int.neg_mul_neg]
      exact Int.mul_pos hneg hneg
    have hterm2' : 0 ≤ 16 * (r * s) * 1 * ((1 * 1 - 1) * (1 * 1 - 1)) := by
      simpa only [h1] using hterm2
    exact Int.lt_of_lt_of_le hpos1 (Int.le_add_of_nonneg_right hterm2')
  · by_cases h0 : t = 0
    · rw [h0]
      have h3r : 0 < 3 * r := Int.mul_pos (by decide : (0 : Int) < 3) hr
      have hpos1 : 0 < (3 * s * (0 * 0 * 0) - 3 * r) * (3 * s * (0 * 0 * 0) - 3 * r) := by
        simp only [Int.mul_zero, Int.zero_sub, Int.neg_mul_neg]
        exact Int.mul_pos h3r h3r
      have hterm2' : 0 ≤ 16 * (r * s) * 0 * ((0 * 0 - 1) * (0 * 0 - 1)) := by
        simpa only [h0] using hterm2
      exact Int.lt_of_lt_of_le hpos1 (Int.le_add_of_nonneg_right hterm2')
    · have htpos : 0 < t := by
        rcases Int.lt_or_gt_of_ne (Ne.symm h0) with h | h
        · exact h
        · exact False.elim (Int.not_lt.mpr ht h)
      have hne : t * t - 1 ≠ 0 := by
        intro hzz
        have htt : t * t = 1 := Int.sub_eq_zero.mp hzz
        rcases Int.lt_or_gt_of_ne h1 with hlt1 | hgt1
        · have ht0 : t ≤ 0 := Int.le_of_lt_add_one (by simpa using hlt1)
          exact Int.not_lt.mpr ht0 htpos
        · have h2 : 1 * 1 < t * t :=
            Int.mul_lt_mul_of_pos_left hgt1 htpos |> fun h =>
              Int.lt_of_le_of_lt (Int.mul_le_mul_of_nonneg_right (Int.le_of_lt hgt1) (by decide : (0 : Int) ≤ 1)) h
          rw [htt] at h2
          exact Int.lt_irrefl 1 h2
      have hpos_v : 0 < (t * t - 1) * (t * t - 1) := by
        rcases Int.lt_or_gt_of_ne hne with hneg | hpos
        · rw [← Int.neg_mul_neg]
          exact Int.mul_pos (Int.neg_pos_of_neg hneg) (Int.neg_pos_of_neg hneg)
        · exact Int.mul_pos hpos hpos
      have hpos2 : 0 < 16 * (r * s) * t * ((t * t - 1) * (t * t - 1)) :=
        Int.mul_pos (Int.mul_pos (Int.mul_pos (by decide : (0 : Int) < 16) (Int.mul_pos hr hs)) htpos) hpos_v
      exact Int.lt_of_lt_of_le hpos2 (Int.le_add_of_nonneg_left hsq1)

/-! ==========================================================================
§5. Exact Instantiation of All 7 Genus-2 Curves H_R & Master Reduction Theorem
========================================================================== -/

/-- Theorem 61: Exact model match for `H_2` (`R = 2`, `r = 2, s = 1`). -/
theorem K5ER_curve_H2_eq (t : Int) : f_curve 2 1 t = f_H2 t := by
  unfold f_curve f_H2; rfl

/-- Theorem 62: Exact model match for `H_{4/3}` (`R = 4/3`, `r = 4, s = 3`). -/
theorem K5ER_curve_H4_3_eq (t : Int) : f_curve 4 3 t = f_H4_3 t := by
  unfold f_curve f_H4_3; rfl

/-- Theorem 63: Exact model match for `H_3` (`R = 3`, `r = 3, s = 1`). -/
theorem K5ER_curve_H3_eq (t : Int) : f_curve 3 1 t = f_H3 t := by
  unfold f_curve f_H3; rfl

/-- Theorem 64: Exact model match for `H_{3/2}` (`R = 3/2`, `r = 3, s = 2`). -/
theorem K5ER_curve_H3_2_eq (t : Int) : f_curve 3 2 t = f_H3_2 t := by
  unfold f_curve f_H3_2; rfl

/-- Theorem 65: Exact model match for `H_4` (`R = 4`, `r = 4, s = 1`). -/
theorem K5ER_curve_H4_eq (t : Int) : f_curve 4 1 t = f_H4 t := by
  unfold f_curve f_H4; rfl

/-- Theorem 66: Exact model match for `H_6` (`R = 6`, `r = 6, s = 1`). -/
theorem K5ER_curve_H6_eq (t : Int) : f_curve 6 1 t = f_H6 t := by
  unfold f_curve f_H6; rfl

/-- Theorem 67: Exact model match for `H_{12}` (`R = 12`, `r = 12, s = 1`). -/
theorem K5ER_curve_H12_eq (t : Int) : f_curve 12 1 t = f_H12 t := by
  unfold f_curve f_H12; rfl

/-- Theorem 68: Universal rational point `(0, ±3r)` on all 7 genus-2 curves. -/
theorem K5ER_all7_curves_at_t0 (r s : Int) :
    f_curve r s 0 = (3 * r) * (3 * r) := by
  unfold f_curve
  simp only [Int.mul_zero, Int.add_zero, Int.zero_add, Int.sub_zero]
  simp only [Int.mul_assoc]
  rw [Int.mul_left_comm r 3, ← Int.mul_assoc 3 3]
  rfl

/-- Theorem 69: Universal rational point `(1, ±3(s - r))` on all 7 genus-2 curves
    (e.g. `(1, 3)` on `H_2`). -/
theorem K5ER_all7_curves_at_t1 (r s : Int) :
    f_curve r s 1 = (3 * s - 3 * r) * (3 * s - 3 * r) := by
  rw [K5ER_f_curve_sum_of_squares_form]
  simp only [Int.mul_one, Int.sub_self, Int.mul_zero, Int.add_zero]

/-- Theorem 70: Universal rational point `(-1, ±3(s + r))` on all 7 genus-2 curves
    (e.g. `(-1, 9)` on `H_2`). -/
theorem K5ER_all7_curves_at_tm1 (r s : Int) :
    f_curve r s (-1) = (3 * s + 3 * r) * (3 * s + 3 * r) := by
  rw [K5ER_f_curve_sum_of_squares_form]
  have hm1 : (-1 : Int) * (-1) - 1 = 0 := rfl
  have hm3 : (-1 : Int) * (-1) * (-1) = -1 := rfl
  rw [hm1, hm3, Int.mul_zero, Int.mul_zero, Int.add_zero]
  have hneg : 3 * s * (-1) - 3 * r = -(3 * s + 3 * r) := by
    simp only [Int.mul_neg, Int.mul_one, Int.sub_eq_add_neg, Int.neg_add]
  rw [hneg, Int.neg_mul_neg]

/-- Theorem 71: Verification of the non-trivial Mordell-Weil generator `B2 = [(2, 30) - inf^+]`
    on `H_2` from `k5_all7_curves_verified.json`. -/
theorem K5ER_H2_basis_point_B2 : f_H2 2 = 30 * 30 := by
  rfl

/-- Theorem 72: End-to-end master reduction theorem: any disjoint solution `lcm5 n = lcm5 m`
    with `n + 5 <= m` yields an integer point on the homogeneous genus-2 curve `H_R` for one
    of the exact 7 ratios `R ∈ {4/3, 3/2, 2, 3, 4, 6, 12}` with `p = m + 3, q = n + 3`. -/
theorem K5ER_master_lcm5_to_all7_curves {n m : Nat}
    (hdisj : n + 5 ≤ m) (heq : lcm5 n = lcm5 m) :
    let p : Int := (m : Int) + 3
    let q : Int := (n : Int) + 3
    (∃ W : Int, W * W = (q * q * q * q) * F_hom 4 3 p q) ∨
    (∃ W : Int, W * W = (q * q * q * q) * F_hom 3 2 p q) ∨
    (∃ W : Int, W * W = (q * q * q * q) * F_hom 2 1 p q) ∨
    (∃ W : Int, W * W = (q * q * q * q) * F_hom 3 1 p q) ∨
    (∃ W : Int, W * W = (q * q * q * q) * F_hom 4 1 p q) ∨
    (∃ W : Int, W * W = (q * q * q * q) * F_hom 6 1 p q) ∨
    (∃ W : Int, W * W = (q * q * q * q) * F_hom 12 1 p q) := by
  dsimp only
  have hrat : ((n : Int) + 3) * ((m : Int) + 3) = ((m : Int) + 3) * ((n : Int) + 3) :=
    Int.mul_comm _ _
  rcases K5ER_lcm5_eq_7_ratio_equations hdisj heq with h | h | h | h | h | h | h
  · exact Or.inl (K5ER_master_genus2_from_lcm5 (r := 4) (s := 3) h hrat)
  · exact Or.inr (Or.inl (K5ER_master_genus2_from_lcm5 (r := 3) (s := 2) h hrat))
  · exact Or.inr (Or.inr (Or.inl
      (K5ER_master_genus2_from_lcm5 (r := 2) (s := 1) (by rw [Nat.one_mul]; exact h) hrat)))
  · exact Or.inr (Or.inr (Or.inr (Or.inl
      (K5ER_master_genus2_from_lcm5 (r := 3) (s := 1) (by rw [Nat.one_mul]; exact h) hrat))))
  · exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inl
      (K5ER_master_genus2_from_lcm5 (r := 4) (s := 1) (by rw [Nat.one_mul]; exact h) hrat)))))
  · exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inl
      (K5ER_master_genus2_from_lcm5 (r := 6) (s := 1) (by rw [Nat.one_mul]; exact h) hrat))))))
  · exact Or.inr (Or.inr (Or.inr (Or.inr (Or.inr (Or.inr
      (K5ER_master_genus2_from_lcm5 (r := 12) (s := 1) (by rw [Nat.one_mul]; exact h) hrat))))))

end Erdos677K5ElementaryReduction
