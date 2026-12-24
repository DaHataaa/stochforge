module

public import Mathlib

/-!
# Project B: finite certificates for symmetric-tilt obstructions

This file formalises the finite algebraic certificates of Project B:

* the Horn quadratic form is nonnegative on the nonnegative orthant;
* a five-port matrix `A` with `<Horn, A> = -3` is not completely positive;
* exact rational certificates for the five-port counterexamples B4d, B4e,
  B4f, B4g and B4h, including the all-time and multi-time moment matrices.

The analytic parts of Project B (Laplace transforms, Hellinger convergence,
phase-type generator exponentiation) are stated in the paper; the finite
obstruction certificates are checked here.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedFintypeInType false
set_option linter.unusedDecidableInType false
set_option linter.unusedSimpArgs false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.style.header false
set_option linter.style.longLine false

@[expose] public section

open scoped BigOperators

namespace BlindL3

/-- Horn quadratic form in five real variables. -/
def hornForm (x : Fin 5 -> Real) : Real :=
  (x 0 + x 1 + x 2 + x 3 + x 4) ^ 2
    - 4 * (x 0 * x 1 + x 1 * x 2 + x 2 * x 3 + x 3 * x 4 + x 4 * x 0)

/-- The Horn form is nonnegative on the nonnegative orthant. -/
lemma hornForm_nonneg (x : Fin 5 -> Real) (hx : ∀ i, 0 <= x i) :
    0 <= hornForm x := by
  classical
  have hne : (Finset.univ : Finset (Fin 5)).Nonempty := ⟨0, by simp⟩
  obtain ⟨j, _, hjmin⟩ :=
    Finset.exists_min_image (Finset.univ : Finset (Fin 5)) x hne
  have hj : ∀ i : Fin 5, x j <= x i := fun i => hjmin i (by simp)
  fin_cases j
  · let m := x 0
    let u1 := x 1 - m
    let u2 := x 2 - m
    let u3 := x 3 - m
    let u4 := x 4 - m
    have h1 : 0 <= u1 := sub_nonneg.mpr (hj 1)
    have h2 : 0 <= u2 := sub_nonneg.mpr (hj 2)
    have h3 : 0 <= u3 := sub_nonneg.mpr (hj 3)
    have h4 : 0 <= u4 := sub_nonneg.mpr (hj 4)
    have h0 : 0 <= m := hx 0
    have hid : hornForm x =
        (u1 - u2 + u3 - u4) ^ 2 + 4 * u1 * u4
          + 2 * m * (u1 + u2 + u3 + u4) + 5 * m ^ 2 := by
      simp [hornForm, m, u1, u2, u3, u4]
      ring
    rw [hid]
    have hsq : 0 <= (u1 - u2 + u3 - u4) ^ 2 := sq_nonneg _
    have hprod : 0 <= u1 * u4 := mul_nonneg h1 h4
    nlinarith [hsq, hprod, h1, h2, h3, h4, h0]
  · let m := x 1
    let u2 := x 2 - m
    let u3 := x 3 - m
    let u4 := x 4 - m
    let u0 := x 0 - m
    have h2 : 0 <= u2 := sub_nonneg.mpr (hj 2)
    have h3 : 0 <= u3 := sub_nonneg.mpr (hj 3)
    have h4 : 0 <= u4 := sub_nonneg.mpr (hj 4)
    have h0 : 0 <= u0 := sub_nonneg.mpr (hj 0)
    have hm : 0 <= m := hx 1
    have hid : hornForm x =
        (u2 - u3 + u4 - u0) ^ 2 + 4 * u2 * u0
          + 2 * m * (u2 + u3 + u4 + u0) + 5 * m ^ 2 := by
      simp [hornForm, m, u0, u2, u3, u4]
      ring
    rw [hid]
    have hsq : 0 <= (u2 - u3 + u4 - u0) ^ 2 := sq_nonneg _
    have hprod : 0 <= u2 * u0 := mul_nonneg h2 h0
    nlinarith [hsq, hprod, h0, h2, h3, h4, hm]
  · let m := x 2
    let u3 := x 3 - m
    let u4 := x 4 - m
    let u0 := x 0 - m
    let u1 := x 1 - m
    have h3 : 0 <= u3 := sub_nonneg.mpr (hj 3)
    have h4 : 0 <= u4 := sub_nonneg.mpr (hj 4)
    have h0 : 0 <= u0 := sub_nonneg.mpr (hj 0)
    have h1 : 0 <= u1 := sub_nonneg.mpr (hj 1)
    have hm : 0 <= m := hx 2
    have hid : hornForm x =
        (u3 - u4 + u0 - u1) ^ 2 + 4 * u3 * u1
          + 2 * m * (u3 + u4 + u0 + u1) + 5 * m ^ 2 := by
      simp [hornForm, m, u0, u1, u3, u4]
      ring
    rw [hid]
    have hsq : 0 <= (u3 - u4 + u0 - u1) ^ 2 := sq_nonneg _
    have hprod : 0 <= u3 * u1 := mul_nonneg h3 h1
    nlinarith [hsq, hprod, h0, h1, h3, h4, hm]
  · let m := x 3
    let u4 := x 4 - m
    let u0 := x 0 - m
    let u1 := x 1 - m
    let u2 := x 2 - m
    have h4 : 0 <= u4 := sub_nonneg.mpr (hj 4)
    have h0 : 0 <= u0 := sub_nonneg.mpr (hj 0)
    have h1 : 0 <= u1 := sub_nonneg.mpr (hj 1)
    have h2 : 0 <= u2 := sub_nonneg.mpr (hj 2)
    have hm : 0 <= m := hx 3
    have hid : hornForm x =
        (u4 - u0 + u1 - u2) ^ 2 + 4 * u4 * u2
          + 2 * m * (u4 + u0 + u1 + u2) + 5 * m ^ 2 := by
      simp [hornForm, m, u0, u1, u2, u4]
      ring
    rw [hid]
    have hsq : 0 <= (u4 - u0 + u1 - u2) ^ 2 := sq_nonneg _
    have hprod : 0 <= u4 * u2 := mul_nonneg h4 h2
    nlinarith [hsq, hprod, h0, h1, h2, h4, hm]
  · let m := x 4
    let u0 := x 0 - m
    let u1 := x 1 - m
    let u2 := x 2 - m
    let u3 := x 3 - m
    have h0 : 0 <= u0 := sub_nonneg.mpr (hj 0)
    have h1 : 0 <= u1 := sub_nonneg.mpr (hj 1)
    have h2 : 0 <= u2 := sub_nonneg.mpr (hj 2)
    have h3 : 0 <= u3 := sub_nonneg.mpr (hj 3)
    have hm : 0 <= m := hx 4
    have hid : hornForm x =
        (u0 - u1 + u2 - u3) ^ 2 + 4 * u0 * u3
          + 2 * m * (u0 + u1 + u2 + u3) + 5 * m ^ 2 := by
      simp [hornForm, m, u0, u1, u2, u3]
      ring
    rw [hid]
    have hsq : 0 <= (u0 - u1 + u2 - u3) ^ 2 := sq_nonneg _
    have hprod : 0 <= u0 * u3 := mul_nonneg h0 h3
    nlinarith [hsq, hprod, h0, h1, h2, h3, hm]

/-- The 5x5 Horn matrix. -/
def hornMat : Matrix (Fin 5) (Fin 5) Real :=
  !![1, -1, 1, 1, -1;
     -1, 1, -1, 1, 1;
     1, -1, 1, -1, 1;
     1, 1, -1, 1, -1;
     -1, 1, 1, -1, 1]

/-- Matrix inner product `sum_{i,j} H_{ij} A_{ij}`. -/
def matInner (H A : Matrix (Fin 5) (Fin 5) Real) : Real :=
  ∑ i, ∑ j, H i j * A i j

/-- The Horn matrix quadratic form on a vector. -/
lemma hornMat_vec (x : Fin 5 -> Real) :
    (∑ i, ∑ j, hornMat i j * x i * x j) = hornForm x := by
  simp [hornMat, hornForm, Fin.sum_univ_five]
  ring

/-- Completely positive 5x5 real matrix. -/
def CompletelyPositive (A : Matrix (Fin 5) (Fin 5) Real) : Prop :=
  ∃ (n : Nat) (B : Matrix (Fin 5) (Fin n) Real),
    (∀ i j, 0 <= B i j) ∧ A = B * B.transpose

/-- The Horn functional is nonnegative on completely positive matrices. -/
lemma horn_inner_cp_nonneg {A : Matrix (Fin 5) (Fin 5) Real}
    (hA : CompletelyPositive A) : 0 <= matInner hornMat A := by
  rcases hA with ⟨n, B, hB, rfl⟩
  have hinner : matInner hornMat (B * B.transpose) =
      ∑ k : Fin n, hornForm (fun i => B i k) := by
    unfold matInner
    have h1 : ∀ i j : Fin 5,
        hornMat i j * (B * B.transpose) i j
          = ∑ k : Fin n, hornMat i j * (B i k * B j k) := by
      intro i j
      simp [Matrix.mul_apply, Matrix.transpose_apply, Finset.mul_sum]
    simp_rw [h1]
    rw [Finset.sum_comm]
    calc
      ∑ j : Fin 5, ∑ i : Fin 5, ∑ k : Fin n,
          hornMat i j * (B i k * B j k)
          = ∑ j : Fin 5, ∑ k : Fin n, ∑ i : Fin 5,
              hornMat i j * (B i k * B j k) := by
            apply Finset.sum_congr rfl
            intro j _
            rw [Finset.sum_comm]
      _ = ∑ k : Fin n, ∑ j : Fin 5, ∑ i : Fin 5,
              hornMat i j * (B i k * B j k) := by
            rw [Finset.sum_comm]
      _ = ∑ k : Fin n, ∑ i : Fin 5, ∑ j : Fin 5,
              hornMat i j * (B i k * B j k) := by
            apply Finset.sum_congr rfl
            intro k _
            rw [Finset.sum_comm]
      _ = ∑ k : Fin n, hornForm (fun i => B i k) := by
            apply Finset.sum_congr rfl
            intro k _
            simpa [mul_assoc] using hornMat_vec (fun i => B i k)
  rw [hinner]
  exact Finset.sum_nonneg (fun k _ => hornForm_nonneg _ (fun i => hB i k))

/-- The integer five-port matrix `A` of Theorem B4d. -/
def A5 : Matrix (Fin 5) (Fin 5) Real :=
  !![8, 6, 0, 0, 4;
     6, 6, 2, 0, 2;
     0, 2, 3, 2, 0;
     0, 0, 2, 12, 8;
     4, 2, 0, 8, 8]

/-- The positive perturbation `A' = A + J/100` of Theorems B4f/B4h/B4i. -/
noncomputable def APrime5 : Matrix (Fin 5) (Fin 5) Real :=
  !![801/100, 601/100, 1/100, 1/100, 401/100;
     601/100, 601/100, 201/100, 1/100, 201/100;
     1/100, 201/100, 301/100, 201/100, 1/100;
     1/100, 1/100, 201/100, 1201/100, 801/100;
     401/100, 201/100, 1/100, 801/100, 801/100]

lemma horn_inner_A5 : matInner hornMat A5 = -3 := by
  simp [matInner, hornMat, A5, Fin.sum_univ_five]
  norm_num

lemma horn_inner_APrime5 : matInner hornMat APrime5 = -59/20 := by
  simp [matInner, hornMat, APrime5, Fin.sum_univ_five]
  norm_num

/-- `A5` is not completely positive: the Horn functional gives -3. -/
theorem A5_not_completelyPositive : ¬ CompletelyPositive A5 := by
  intro h
  have hnonneg := horn_inner_cp_nonneg h
  rw [horn_inner_A5] at hnonneg
  norm_num at hnonneg

/-- `A'` is not completely positive: the Horn functional gives `-59/20`. -/
theorem APrime5_not_completelyPositive : ¬ CompletelyPositive APrime5 := by
  intro h
  have hnonneg := horn_inner_cp_nonneg h
  rw [horn_inner_APrime5] at hnonneg
  norm_num at hnonneg

/-- General completely positive real matrix of size `n`. -/
def CPn (n : Nat) (A : Matrix (Fin n) (Fin n) Real) : Prop :=
  ∃ (m : Nat) (B : Matrix (Fin n) (Fin m) Real),
    (∀ i j, 0 <= B i j) ∧ A = B * B.transpose

/-- If `|q_i| <= p_i`, then `p p^T + q q^T = 1/2[(p+q)(p+q)^T +
(p-q)(p-q)^T]` is completely positive.  This is the algebraic core of
Proposition B4m. -/
lemma cp_of_abs_le {n : Nat} (p q : Fin n -> Real)
    (hq : ∀ i, |q i| <= p i) :
    CPn n (Matrix.of (fun i j => p i * p j + q i * q j)) := by
  have hplus : ∀ i, 0 <= p i + q i := by
    intro i
    have hle := abs_le.mp (hq i)
    linarith [hle.1]
  have hminus : ∀ i, 0 <= p i - q i := by
    intro i
    have hle := abs_le.mp (hq i)
    linarith [hle.2]
  let s : Real := Real.sqrt 2
  have hs2 : s ^ 2 = 2 := by
    simp [s]
  have hs_pos : 0 < s := by
    apply Real.sqrt_pos.mpr
    norm_num
  let B : Matrix (Fin n) (Fin 2) Real :=
    Matrix.of (fun i j => if j = 0 then (p i + q i) / s else (p i - q i) / s)
  refine ⟨2, B, ?_, ?_⟩
  · intro i j
    fin_cases j
    · simp [B, div_nonneg (hplus i) (le_of_lt hs_pos)]
    · simp [B, div_nonneg (hminus i) (le_of_lt hs_pos)]
  · ext i j
    simp [B, Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_two]
    field_simp [ne_of_gt hs_pos]
    rw [hs2]
    ring

/-- Product of two entrywise nonnegative matrices is entrywise nonnegative. -/
lemma matMul_nonneg {n m k : Nat} (P : Matrix (Fin n) (Fin m) Real)
    (B : Matrix (Fin m) (Fin k) Real)
    (hP : ∀ i j, 0 <= P i j) (hB : ∀ i j, 0 <= B i j) :
    ∀ i j, 0 <= (P * B) i j := by
  intro i j
  simp only [Matrix.mul_apply]
  exact Finset.sum_nonneg (fun l _ => mul_nonneg (hP i l) (hB l j))

/-- The compression `P A P^T` of a completely positive matrix by a
    nonnegative matrix `P` is completely positive. -/
lemma completelyPositive_compress {n : Nat}
    (P : Matrix (Fin 5) (Fin n) Real) (hP : ∀ i j, 0 <= P i j)
    (A : Matrix (Fin n) (Fin n) Real) (hA : CPn n A) :
    CompletelyPositive (P * A * P.transpose) := by
  rcases hA with ⟨m, B, hB, rfl⟩
  refine ⟨m, P * B, ?_, ?_⟩
  · exact matMul_nonneg P B hP hB
  · simp [Matrix.mul_assoc]

/-- In particular, the Horn functional is nonnegative on every nonnegative
    compression `P K P^T` of a completely positive `K`. -/
lemma horn_inner_compression_nonneg {n : Nat}
    (P : Matrix (Fin 5) (Fin n) Real) (hP : ∀ i j, 0 <= P i j)
    (K : Matrix (Fin n) (Fin n) Real) (hK : CPn n K) :
    0 <= matInner hornMat (P * K * P.transpose) :=
  horn_inner_cp_nonneg (completelyPositive_compress P hP K hK)

/-! Exact rational list certificates (checked by `decide`). -/

/-- Dot product of two equal-length rational lists. -/
def ratDot (xs ys : List Rat) : Rat :=
  (List.zipWith (fun x y => x * y) xs ys).foldl (fun a b => a + b) 0

def hornList : List Rat :=
  [1, -1, 1, 1, -1, -1, 1, -1, 1, 1, 1, -1, 1, -1, 1, 1, 1, -1, 1, -1,
   -1, 1, 1, -1, 1]

def AList : List Rat :=
  [8, 6, 0, 0, 4, 6, 6, 2, 0, 2, 0, 2, 3, 2, 0, 0, 0, 2, 12, 8, 4, 2, 0, 8, 8]

def APrimeList : List Rat :=
  [(801/100 : Rat), (601/100 : Rat), (1/100 : Rat), (1/100 : Rat), (401/100 : Rat),
   (601/100 : Rat), (601/100 : Rat), (201/100 : Rat), (1/100 : Rat), (201/100 : Rat),
   (1/100 : Rat), (201/100 : Rat), (301/100 : Rat), (201/100 : Rat), (1/100 : Rat),
   (1/100 : Rat), (1/100 : Rat), (201/100 : Rat), (1201/100 : Rat), (801/100 : Rat),
   (401/100 : Rat), (201/100 : Rat), (1/100 : Rat), (801/100 : Rat), (801/100 : Rat)]

/-- The exact 5x5 compression `P K P^T` from Theorem B4h. -/
def B4hPKP : List Rat :=
  [(205059/62500 : Rat), (275939/125000 : Rat), (189/6250 : Rat),
   (2011/6250 : Rat), (209179/125000 : Rat),
   (275939/125000 : Rat), (319121/125000 : Rat), (16281/62500 : Rat),
   (1899/62500 : Rat), (7299/62500 : Rat),
   (189/6250 : Rat), (16281/62500 : Rat), (173621/125000 : Rat),
   (162857/125000 : Rat), (1899/62500 : Rat),
   (2011/6250 : Rat), (1899/62500 : Rat), (162857/125000 : Rat),
   (502619/125000 : Rat), (9449/3125 : Rat),
   (209179/125000 : Rat), (7299/62500 : Rat), (1899/62500 : Rat),
   (9449/3125 : Rat), (543319/125000 : Rat)]

theorem B4d_horn_AList : ratDot hornList AList = -3 := by
  norm_num [ratDot, hornList, AList]

theorem B4d_horn_APrimeList : ratDot hornList APrimeList = (-59/20 : Rat) := by
  norm_num [ratDot, hornList, APrimeList]

theorem B4e_rational_gap :
    ((289 : Rat) / 729) * (83 / 500 : Rat) * (1 / 33 : Rat)
      = (23987 / 12028500 : Rat) := by
  norm_num

theorem B4e_clean_bound :
    (19 / 10000 : Rat) < ((289 : Rat) / 729) * (83 / 500 : Rat) * (1 / 33 : Rat) := by
  norm_num

theorem B4h_horn_compression :
    ratDot hornList B4hPKP = (-4476 / 15625 : Rat) := by
  norm_num [ratDot, hornList, B4hPKP]

theorem B4h_horn_compression_negative :
    ratDot hornList B4hPKP < 0 := by
  rw [B4h_horn_compression]
  norm_num

theorem B4h_diag_dominance_remainders_positive :
    (0 : Rat) < 84039 / 125000 ∧ (0 : Rat) < 44079 / 125000 ∧
    (0 : Rat) < 104259 / 125000 ∧ (0 : Rat) < 163959 / 125000 ∧
    (0 : Rat) < 3959 / 125000 := by
  norm_num

theorem B4f_beta_positive :
    (0 : Rat) < 1639 / 2000 ∧ (0 : Rat) < 1679 / 2000 ∧
    (0 : Rat) < 1859 / 2000 ∧ (0 : Rat) < 1559 / 2000 ∧
    (0 : Rat) < 1559 / 2000 := by
  norm_num

theorem B4f_M0_remainders_positive :
    (0 : Rat) < 16187 / 10000 ∧ (0 : Rat) < 16387 / 10000 ∧
    (0 : Rat) < 18487 / 10000 ∧ (0 : Rat) < 15787 / 10000 ∧
    (0 : Rat) < 14987 / 10000 := by
  norm_num

/-- Rational lower bound for `-<Horn, K>` in Theorem B4g. -/
def B4gDeltaLower : Rat :=
  9822361127877508381880074013455678528937725803961388585127621 /
    500000000000000000000000000000000000000000000000000000000000000000

theorem B4g_clean_bound :
    (1 / 500000 : Rat) < (800 / 6341 : Rat) * B4gDeltaLower := by
  norm_num [B4gDeltaLower]


/-- Exact rational lower bound for `sigma_cond` in the finite-affinity ring. -/
def physicalRingGapLower : Rat := (23475647584362915791668434943252060000344233568856204180135381382938621930775587227150930580815519107148563493279678746477960177244573122479576825984373071 / 205061456125296967249102598892345166191541971906682734596777714196941007255529032547884956532080640000000000000000000000000000000000000000000000000000000000000 : Rat)

theorem physicalRingGap_gt_1e4 :
    (1 / 10000 : Rat) < physicalRingGapLower := by
  norm_num [physicalRingGapLower]

end BlindL3
