module

public import LeanL2.PhaseType

/-!
# L3: explicit spectral phase-type kernel for the non-diagonal block `D={3,4}`

We diagonalise the 2×2 sub-generator `canonicalQD a b c d rho` of block
`D={3,4}` of the blind-cycle model:

* `canonicalTrace`, `canonicalDet`, `canonicalDisc` (discriminant > 0);
* eigenvalues `canonicalLamPlus = (tr + sqrt disc)/2`,
  `canonicalLamMinus = (tr - sqrt disc)/2` with Vieta identities
  `lam+ + lam- = tr`, `lam+ * lam- = det`, `lam+ ≠ lam-`, both negative;
* spectral projectors
  `canonicalProj Q lam mu = (Q - mu I)/(lam - mu)`,
  `P+ + P- = I`, and spectral decomposition
  `Q = lam+ P+ + lam- P-`;
* explicit mixture kernel for arbitrary entry/exit vectors:
  `canonicalPhaseKernel v r t = c+ exp(lam+ t) + c- exp(lam- t)`,
  which is the spectral form of `v exp(Q t) r` (and in particular the
  exponential-mixture phase-type kernel for the D-block).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedFintypeInType false
set_option linter.unusedDecidableInType false
set_option linter.unusedSimpArgs false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.style.header false

@[expose] public section

open scoped BigOperators
open MeasureTheory

namespace BlindL3

/-! ### Auxiliary 2×2 matrix algebra for the spectral phase kernel -/

/-- Explicit 2×2 matrix `[[a, b], [c, d]]`. -/
def mat2 {K : Type*} (a b c d : K) : Matrix (Fin 2) (Fin 2) K :=
  fun i j => if i = 0 then (if j = 0 then a else b) else (if j = 0 then c else d)

@[simp] lemma mat2_00 {K : Type*} (a b c d : K) : mat2 a b c d 0 0 = a := by simp [mat2]
@[simp] lemma mat2_01 {K : Type*} (a b c d : K) : mat2 a b c d 0 1 = b := by simp [mat2]
@[simp] lemma mat2_10 {K : Type*} (a b c d : K) : mat2 a b c d 1 0 = c := by simp [mat2]
@[simp] lemma mat2_11 {K : Type*} (a b c d : K) : mat2 a b c d 1 1 = d := by simp [mat2]

lemma mat2_mul {K : Type*} [CommRing K] (a b c d e f g h : K) :
    mat2 a b c d * mat2 e f g h
      = mat2 (a * e + b * g) (a * f + b * h) (c * e + d * g) (c * f + d * h) := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_two]

/-- Row action of the spectral projector `P1 = (Q - l2 I) / (l1 - l2)`
on the negative row-sum vector `r_j = -(Q_{j0} + Q_{j1})`:
`∑_j P1_{ij} r_j = (-l1) ∑_j P1_{ij}`. -/
lemma proj1_row_action {K : Type*} [Field K] (q00 q01 q10 q11 l1 l2 : K)
    (hΔ : l1 - l2 ≠ 0)
    (hsum : l1 + l2 = q00 + q11) (hprod : l1 * l2 = q00 * q11 - q01 * q10) (i : Fin 2) :
    (∑ j : Fin 2, ((mat2 q00 q01 q10 q11 i j - if i = j then l2 else 0) / (l1 - l2)) *
        (-(mat2 q00 q01 q10 q11 j 0 + mat2 q00 q01 q10 q11 j 1)))
      = (-l1) * (∑ j : Fin 2,
          ((mat2 q00 q01 q10 q11 i j - if i = j then l2 else 0) / (l1 - l2))) := by
  fin_cases i <;>
    simp (config := {decide := true}) only [Fin.sum_univ_two, mat2, ite_true, ite_false]
  all_goals field_simp
  all_goals ring_nf
  · linear_combination (q00 + q01) * hsum - hprod
  · linear_combination (q10 + q11) * hsum - hprod

/-- Row action of the second spectral projector `P2 = (Q - l1 I) / (l2 - l1)`
on the negative row-sum vector. -/
lemma proj2_row_action {K : Type*} [Field K] (q00 q01 q10 q11 l1 l2 : K)
    (hΔ : l2 - l1 ≠ 0)
    (hsum : l1 + l2 = q00 + q11) (hprod : l1 * l2 = q00 * q11 - q01 * q10) (i : Fin 2) :
    (∑ j : Fin 2, ((mat2 q00 q01 q10 q11 i j - if i = j then l1 else 0) / (l2 - l1)) *
        (-(mat2 q00 q01 q10 q11 j 0 + mat2 q00 q01 q10 q11 j 1)))
      = (-l2) * (∑ j : Fin 2,
          ((mat2 q00 q01 q10 q11 i j - if i = j then l1 else 0) / (l2 - l1))) := by
  fin_cases i <;>
    simp (config := {decide := true}) only [Fin.sum_univ_two, mat2, ite_true, ite_false]
  all_goals field_simp
  all_goals ring_nf
  · linear_combination (q00 + q01) * hsum - hprod
  · linear_combination (q10 + q11) * hsum - hprod

/-- Positivity of a two-exponential mixture `c1 e^{l1 t} + c2 e^{l2 t}` on
`t ≥ 0` under `l2 ≤ l1`, `c1 ≥ 0` and `c1 + c2 ≥ 0`: if `c2 ≥ 0` both terms
are nonnegative, otherwise `e^{l2 t} ≤ e^{l1 t}` and the sum dominates
`(c1 + c2) e^{l1 t} ≥ 0`. -/
lemma phaseKernel2_nonneg_of_coeff {l1 l2 c1 c2 : ℝ} (hl : l2 ≤ l1) (hc1 : 0 ≤ c1)
    (hsum : 0 ≤ c1 + c2) {t : ℝ} (ht : 0 ≤ t) :
    0 ≤ phaseKernel2 l1 l2 c1 c2 t := by
  unfold phaseKernel2
  have hexp_le : Real.exp (l2 * t) ≤ Real.exp (l1 * t) :=
    Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_right hl ht)
  rcases le_total 0 c2 with hc2 | hc2
  · exact add_nonneg (mul_nonneg hc1 (Real.exp_pos _).le) (mul_nonneg hc2 (Real.exp_pos _).le)
  · have hmul : c2 * Real.exp (l1 * t) ≤ c2 * Real.exp (l2 * t) :=
      mul_le_mul_of_nonpos_left hexp_le hc2
    have hbase : 0 ≤ (c1 + c2) * Real.exp (l1 * t) :=
      mul_nonneg hsum (Real.exp_pos _).le
    have hsplit : (c1 + c2) * Real.exp (l1 * t)
        = c1 * Real.exp (l1 * t) + c2 * Real.exp (l1 * t) := by ring
    linarith

/-- Right inverse `V` of the eigenvector matrix `U` of a 2×2 matrix with
distinct eigenvalues `l1, l2`. -/
lemma eig_right_inv {K : Type*} [Field K] (q00 q01 q10 q11 l1 l2 : K)
    (hq01 : q01 ≠ 0) (hΔ : l2 - l1 ≠ 0) :
    let U := mat2 q01 q01 (l1 - q00) (l2 - q00)
    let V := mat2 ((l2 - q00) / (q01 * (l2 - l1))) (-q01 / (q01 * (l2 - l1)))
                  (-(l1 - q00) / (q01 * (l2 - l1))) (q01 / (q01 * (l2 - l1)))
    U * V = 1 := by
  intro U V
  have hdet : q01 * (l2 - l1) ≠ 0 := mul_ne_zero hq01 hΔ
  rw [show U * V = _ from mat2_mul _ _ _ _ _ _ _ _]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp (config := {decide := true}) only [mat2, Matrix.one_apply, ite_true, ite_false]
  all_goals field_simp
  all_goals ring

/-- Spectral projector onto the eigenspace of `l1` as `U diag(1,0) V`. -/
lemma eig_proj_eq {K : Type*} [Field K] (q00 q01 q10 q11 l1 l2 : K)
    (hq01 : q01 ≠ 0) (hΔ : l2 - l1 ≠ 0)
    (hsum : l1 + l2 = q00 + q11) (hprod : l1 * l2 = q00 * q11 - q01 * q10) :
    let U := mat2 q01 q01 (l1 - q00) (l2 - q00)
    let V := mat2 ((l2 - q00) / (q01 * (l2 - l1))) (-q01 / (q01 * (l2 - l1)))
                  (-(l1 - q00) / (q01 * (l2 - l1))) (q01 / (q01 * (l2 - l1)))
    U * mat2 1 0 0 0 * V
      = Matrix.of (fun i j =>
          (mat2 q00 q01 q10 q11 i j - if i = j then l2 else 0) / (l1 - l2)) := by
  intro U V
  have hdet : q01 * (l2 - l1) ≠ 0 := mul_ne_zero hq01 hΔ
  have hΔ' : l1 - l2 ≠ 0 := by
    have h : l1 - l2 = -(l2 - l1) := by ring
    rw [h]
    exact neg_ne_zero.mpr hΔ
  rw [show U * mat2 1 0 0 0 * V = (U * mat2 1 0 0 0) * V from rfl,
    show U * mat2 1 0 0 0 = _ from mat2_mul _ _ _ _ _ _ _ _, mat2_mul]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp (config := {decide := true}) only [mat2, Matrix.of_apply, ite_true, ite_false]
  all_goals field_simp
  all_goals ring_nf
  all_goals try linear_combination (l1 - l2) * hprod + q00 * (l2 - l1) * hsum
  all_goals try linear_combination -(l1 - l2) * hsum

/-- Spectral projector onto the eigenspace of `l2` as `U diag(0,1) V`. -/
lemma eig_proj2_eq {K : Type*} [Field K] (q00 q01 q10 q11 l1 l2 : K)
    (hq01 : q01 ≠ 0) (hΔ : l2 - l1 ≠ 0)
    (hsum : l1 + l2 = q00 + q11) (hprod : l1 * l2 = q00 * q11 - q01 * q10) :
    let U := mat2 q01 q01 (l1 - q00) (l2 - q00)
    let V := mat2 ((l2 - q00) / (q01 * (l2 - l1))) (-q01 / (q01 * (l2 - l1)))
                  (-(l1 - q00) / (q01 * (l2 - l1))) (q01 / (q01 * (l2 - l1)))
    U * mat2 0 0 0 1 * V
      = Matrix.of (fun i j =>
          (mat2 q00 q01 q10 q11 i j - if i = j then l1 else 0) / (l2 - l1)) := by
  intro U V
  have hdet : q01 * (l2 - l1) ≠ 0 := mul_ne_zero hq01 hΔ
  rw [show U * mat2 0 0 0 1 * V = (U * mat2 0 0 0 1) * V from rfl,
    show U * mat2 0 0 0 1 = _ from mat2_mul _ _ _ _ _ _ _ _, mat2_mul]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp (config := {decide := true}) only [mat2, Matrix.of_apply, ite_true, ite_false]
  all_goals field_simp
  all_goals ring_nf
  all_goals try linear_combination q00 * hsum - hprod
  all_goals try linear_combination hsum

/-- Eigenvector equation: `Q U = U diag(l1, l2)`. -/
lemma eigvec_mul {K : Type*} [Field K] (q00 q01 q10 q11 l1 l2 : K)
    (hsum : l1 + l2 = q00 + q11) (hprod : l1 * l2 = q00 * q11 - q01 * q10) :
    mat2 q00 q01 q10 q11 * mat2 q01 q01 (l1 - q00) (l2 - q00)
      = mat2 q01 q01 (l1 - q00) (l2 - q00) * mat2 l1 0 0 l2 := by
  have h1 : l1 ^ 2 = (q00 + q11) * l1 - (q00 * q11 - q01 * q10) := by
    linear_combination l1 * hsum - hprod
  have h2 : l2 ^ 2 = (q00 + q11) * l2 - (q00 * q11 - q01 * q10) := by
    linear_combination l2 * hsum - hprod
  rw [mat2_mul, mat2_mul]
  congr 1
  all_goals ring_nf
  all_goals try linear_combination -h1
  all_goals try linear_combination -h2

/-- Explicit matrix exponential of a real 2×2 matrix with distinct eigenvalues:
`exp(t Q) = exp(l1 t) P1 + exp(l2 t) P2`, where `P1, P2` are the spectral
projectors. Proved via eigenvector diagonalisation and Mathlib's
`Matrix.exp_conj` / `Matrix.exp_diagonal`. -/
lemma exp_spectral2 (q00 q01 q10 q11 l1 l2 t : ℝ)
    (hq01 : q01 ≠ 0) (hΔ : l2 - l1 ≠ 0)
    (hsum : l1 + l2 = q00 + q11) (hprod : l1 * l2 = q00 * q11 - q01 * q10) :
    NormedSpace.exp (t • mat2 q00 q01 q10 q11)
      = Real.exp (l1 * t) •
          Matrix.of (fun i j =>
            (mat2 q00 q01 q10 q11 i j - if i = j then l2 else 0) / (l1 - l2))
        + Real.exp (l2 * t) •
          Matrix.of (fun i j =>
            (mat2 q00 q01 q10 q11 i j - if i = j then l1 else 0) / (l2 - l1)) := by
  let U := mat2 q01 q01 (l1 - q00) (l2 - q00)
  let V := mat2 ((l2 - q00) / (q01 * (l2 - l1))) (-q01 / (q01 * (l2 - l1)))
                (-(l1 - q00) / (q01 * (l2 - l1))) (q01 / (q01 * (l2 - l1)))
  let Q := mat2 q00 q01 q10 q11
  let D1 := mat2 l1 0 0 l2
  let Dt := mat2 (l1 * t) 0 0 (l2 * t)
  have hUV : U * V = 1 := eig_right_inv q00 q01 q10 q11 l1 l2 hq01 hΔ
  have hUinv : U⁻¹ = V := Matrix.inv_eq_right_inv hUV
  have hdet : U.det ≠ 0 := by
    rw [show U.det = q01 * (l2 - l1) from by
      rw [Matrix.det_fin_two]
      simp [U]
      ring]
    exact mul_ne_zero hq01 hΔ
  have hUunit : IsUnit U :=
    (Matrix.isUnit_iff_isUnit_det U).mpr (isUnit_iff_ne_zero.mpr hdet)
  have hQU : Q * U = U * D1 := eigvec_mul q00 q01 q10 q11 l1 l2 hsum hprod
  have hQconj : Q = U * D1 * V := by
    have h := congrArg (fun M : Matrix (Fin 2) (Fin 2) ℝ => M * V) hQU
    rw [Matrix.mul_assoc, hUV, Matrix.mul_one] at h
    exact h
  have hDt : t • D1 = Dt := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp (config := {decide := true}) only
        [D1, Dt, mat2, Matrix.smul_apply, smul_eq_mul, ite_true, ite_false]
    all_goals ring
  have hsmulQ : t • Q = U * Dt * V := by
    rw [hQconj, ← hDt]
    rw [← Matrix.smul_mul, ← Matrix.mul_smul]
  have hconj := Matrix.exp_conj U Dt hUunit
  rw [hUinv] at hconj
  have hexpQ : NormedSpace.exp (t • Q) = U * NormedSpace.exp Dt * V := by
    rw [hsmulQ]
    exact hconj
  rw [hexpQ]
  have hdiag : Dt = Matrix.diagonal (fun k : Fin 2 => if k = 0 then l1 * t else l2 * t) := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp (config := {decide := true}) only
        [Dt, mat2, Matrix.diagonal_apply, ite_true, ite_false]
  rw [hdiag]
  rw [Matrix.exp_diagonal]
  rw [Pi.exp_def]
  have hexpdiag : (Matrix.diagonal
      (fun k : Fin 2 => NormedSpace.exp (if k = 0 then l1 * t else l2 * t)))
      = mat2 (Real.exp (l1 * t)) 0 0 (Real.exp (l2 * t)) := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp (config := {decide := true}) only
        [Matrix.diagonal_apply, mat2, ite_true, ite_false]
    all_goals rw [← Real.exp_eq_exp_ℝ]
  rw [hexpdiag]
  have hlin : mat2 (Real.exp (l1 * t)) 0 0 (Real.exp (l2 * t))
      = Real.exp (l1 * t) • mat2 1 0 0 0 + Real.exp (l2 * t) • mat2 0 0 0 1 := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp (config := {decide := true}) only
        [mat2, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul, ite_true, ite_false]
    all_goals ring
  rw [hlin]
  rw [Matrix.mul_add, Matrix.add_mul]
  rw [Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul]
  have hp1 : U * mat2 1 0 0 0 * V
      = Matrix.of (fun i j =>
          (mat2 q00 q01 q10 q11 i j - if i = j then l2 else 0) / (l1 - l2)) :=
    eig_proj_eq q00 q01 q10 q11 l1 l2 hq01 hΔ hsum hprod
  have hp2 : U * mat2 0 0 0 1 * V
      = Matrix.of (fun i j =>
          (mat2 q00 q01 q10 q11 i j - if i = j then l1 else 0) / (l2 - l1)) :=
    eig_proj2_eq q00 q01 q10 q11 l1 l2 hq01 hΔ hsum hprod
  rw [hp1, hp2]

/-- `α = c + ρ b`: total exit rate from hidden state 3 (to A plus to 4). -/
noncomputable def canonicalAlpha (b c rho : ℝ) : ℝ := c + rho * b

/-- `δ = ρ c + ρ a + d`: total exit rate from hidden state 4. -/
noncomputable def canonicalDelta (a c d rho : ℝ) : ℝ := rho * c + rho * a + d

/-- Trace of the D-block sub-generator. -/
noncomputable def canonicalTrace (a b c d rho : ℝ) : ℝ :=
  -(canonicalAlpha b c rho + canonicalDelta a c d rho)

/-- Determinant of the D-block sub-generator. -/
noncomputable def canonicalDet (a b c d rho : ℝ) : ℝ :=
  canonicalAlpha b c rho * canonicalDelta a c d rho - c * (rho * c)

/-- Discriminant of the characteristic polynomial. -/
noncomputable def canonicalDisc (a b c d rho : ℝ) : ℝ :=
  canonicalTrace a b c d rho ^ 2 - 4 * canonicalDet a b c d rho

/-- Larger eigenvalue of `canonicalQD`. -/
noncomputable def canonicalLamPlus (a b c d rho : ℝ) : ℝ :=
  (canonicalTrace a b c d rho + Real.sqrt (canonicalDisc a b c d rho)) / 2

/-- Smaller eigenvalue of `canonicalQD`. -/
noncomputable def canonicalLamMinus (a b c d rho : ℝ) : ℝ :=
  (canonicalTrace a b c d rho - Real.sqrt (canonicalDisc a b c d rho)) / 2

lemma canonicalDisc_eq (a b c d rho : ℝ) :
    canonicalDisc a b c d rho =
      (canonicalAlpha b c rho - canonicalDelta a c d rho) ^ 2 + 4 * c * (rho * c) := by
  unfold canonicalDisc canonicalTrace canonicalDet
  ring

lemma canonicalDisc_pos {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    0 < canonicalDisc a b c d rho := by
  have h4 : 0 < 4 * c * (rho * c) := by positivity
  rw [canonicalDisc_eq]
  nlinarith [sq_nonneg (canonicalAlpha b c rho - canonicalDelta a c d rho)]

lemma canonicalTrace_neg {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    canonicalTrace a b c d rho < 0 := by
  unfold canonicalTrace canonicalAlpha canonicalDelta
  have : 0 < c + rho * b + (rho * c + rho * a + d) := by positivity
  linarith

lemma canonicalDet_pos {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    0 < canonicalDet a b c d rho := by
  have h : canonicalDet a b c d rho =
      c * (rho * a + d) + rho * b * (rho * c + rho * a + d) := by
    unfold canonicalDet canonicalAlpha canonicalDelta
    ring
  rw [h]
  positivity

lemma canonicalLam_sum (a b c d rho : ℝ) :
    canonicalLamPlus a b c d rho + canonicalLamMinus a b c d rho
      = canonicalTrace a b c d rho := by
  unfold canonicalLamPlus canonicalLamMinus
  ring

lemma canonicalLam_prod {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    canonicalLamPlus a b c d rho * canonicalLamMinus a b c d rho
      = canonicalDet a b c d rho := by
  have hdisc := canonicalDisc_pos ha hb hc hd hrho
  have hsq : Real.sqrt (canonicalDisc a b c d rho) *
      Real.sqrt (canonicalDisc a b c d rho) = canonicalDisc a b c d rho := by
    simpa [sq] using Real.sq_sqrt hdisc.le
  set tr := canonicalTrace a b c d rho
  set det := canonicalDet a b c d rho
  set s := Real.sqrt (canonicalDisc a b c d rho)
  have hdisc' : canonicalDisc a b c d rho = tr ^ 2 - 4 * det := rfl
  have hsq' : s * s = tr ^ 2 - 4 * det := by
    rw [← hdisc']; exact hsq
  unfold canonicalLamPlus canonicalLamMinus
  change ((tr + s) / 2) * ((tr - s) / 2) = det
  calc
    ((tr + s) / 2) * ((tr - s) / 2) = (tr ^ 2 - s * s) / 4 := by ring
    _ = (tr ^ 2 - (tr ^ 2 - 4 * det)) / 4 := by rw [hsq']
    _ = det := by ring

lemma canonicalLam_ne {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    canonicalLamPlus a b c d rho ≠ canonicalLamMinus a b c d rho := by
  have hdisc := canonicalDisc_pos ha hb hc hd hrho
  have hspos : 0 < Real.sqrt (canonicalDisc a b c d rho) := Real.sqrt_pos.mpr hdisc
  have hdiff : canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho
      = Real.sqrt (canonicalDisc a b c d rho) := by
    unfold canonicalLamPlus canonicalLamMinus
    ring
  intro h
  have : canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho = 0 := by rw [h, sub_self]
  rw [hdiff] at this
  linarith

lemma canonicalLamPlus_neg {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    canonicalLamPlus a b c d rho < 0 := by
  have hsum := canonicalLam_sum a b c d rho
  have hprod := canonicalLam_prod ha hb hc hd hrho
  have htr := canonicalTrace_neg ha hb hc hd hrho
  have hdet := canonicalDet_pos ha hb hc hd hrho
  by_contra h
  have hge : 0 ≤ canonicalLamPlus a b c d rho := le_of_not_gt h
  have hbm : canonicalLamMinus a b c d rho < 0 := by linarith
  have hnonpos : canonicalLamPlus a b c d rho * canonicalLamMinus a b c d rho ≤ 0 :=
    mul_nonpos_of_nonneg_of_nonpos hge hbm.le
  linarith

lemma canonicalLamMinus_neg {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    canonicalLamMinus a b c d rho < 0 := by
  have hsum := canonicalLam_sum a b c d rho
  have hprod := canonicalLam_prod ha hb hc hd hrho
  have htr := canonicalTrace_neg ha hb hc hd hrho
  have hdet := canonicalDet_pos ha hb hc hd hrho
  have hplus := canonicalLamPlus_neg ha hb hc hd hrho
  by_contra h
  have hge : 0 ≤ canonicalLamMinus a b c d rho := le_of_not_gt h
  have hnonpos : canonicalLamPlus a b c d rho * canonicalLamMinus a b c d rho ≤ 0 :=
    mul_nonpos_of_nonpos_of_nonneg hplus.le hge
  linarith

/-- Spectral projector `(Q - mu I)/(lam - mu)` of a 2-state operator. -/
noncomputable def canonicalProj (a b c d rho lam mu : ℝ) (i j : Fin 2) : ℝ :=
  (canonicalQD a b c d rho i j - if i = j then mu else 0) / (lam - mu)

/-- Spectral projector onto the eigenvalue `lamPlus`. -/
noncomputable def canonicalPPlus (a b c d rho : ℝ) (i j : Fin 2) : ℝ :=
  canonicalProj a b c d rho (canonicalLamPlus a b c d rho)
    (canonicalLamMinus a b c d rho) i j

/-- Spectral projector onto the eigenvalue `lamMinus`. -/
noncomputable def canonicalPMinus (a b c d rho : ℝ) (i j : Fin 2) : ℝ :=
  canonicalProj a b c d rho (canonicalLamMinus a b c d rho)
    (canonicalLamPlus a b c d rho) i j

lemma canonicalPPlus_add_PMinus {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) (i j : Fin 2) :
    canonicalPPlus a b c d rho i j + canonicalPMinus a b c d rho i j
      = if i = j then 1 else 0 := by
  have hne := canonicalLam_ne ha hb hc hd hrho
  have hdiff : canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho ≠ 0 :=
    sub_ne_zero.mpr hne
  unfold canonicalPPlus canonicalPMinus canonicalProj
  by_cases hij : i = j
  · subst j
    simp only [if_true]
    field_simp [hdiff]
    ring
  · simp only [if_neg hij]
    field_simp [hdiff]
    ring

lemma canonicalQD_spectral {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) (i j : Fin 2) :
    canonicalQD a b c d rho i j =
      canonicalLamPlus a b c d rho * canonicalPPlus a b c d rho i j +
        canonicalLamMinus a b c d rho * canonicalPMinus a b c d rho i j := by
  have hne := canonicalLam_ne ha hb hc hd hrho
  have hdiff : canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho ≠ 0 :=
    sub_ne_zero.mpr hne
  unfold canonicalPPlus canonicalPMinus canonicalProj
  by_cases hij : i = j
  · subst j
    simp only [if_true]
    field_simp [hdiff]
    ring
  · simp only [if_neg hij]
    field_simp [hdiff]
    ring

/-- Bilinear form of the spectral exponential matrix
`v (exp(lam+ t) P+ + exp(lam- t) P-) r`. -/
noncomputable def canonicalSpectralKernel (a b c d rho : ℝ)
    (v r : Fin 2 → ℝ) (t : ℝ) : ℝ :=
  ∑ i : Fin 2, ∑ j : Fin 2,
    v i * (Real.exp (canonicalLamPlus a b c d rho * t) * canonicalPPlus a b c d rho i j +
      Real.exp (canonicalLamMinus a b c d rho * t) * canonicalPMinus a b c d rho i j) * r j

/-- Coefficients of the two-exponential mixture representation. -/
noncomputable def canonicalCoeffPlus (a b c d rho : ℝ) (v r : Fin 2 → ℝ) : ℝ :=
  ∑ i : Fin 2, ∑ j : Fin 2, v i * canonicalPPlus a b c d rho i j * r j

noncomputable def canonicalCoeffMinus (a b c d rho : ℝ) (v r : Fin 2 → ℝ) : ℝ :=
  ∑ i : Fin 2, ∑ j : Fin 2, v i * canonicalPMinus a b c d rho i j * r j

/-- Explicit exponential-mixture phase-type kernel for the non-diagonal block
`D={3,4}`: `c+ exp(lam+ t) + c- exp(lam- t)`. -/
noncomputable def canonicalPhaseKernel (a b c d rho : ℝ)
    (v r : Fin 2 → ℝ) (t : ℝ) : ℝ :=
  phaseKernel2 (canonicalLamPlus a b c d rho) (canonicalLamMinus a b c d rho)
    (canonicalCoeffPlus a b c d rho v r) (canonicalCoeffMinus a b c d rho v r) t

lemma canonicalPhaseKernel_eq_spectral (a b c d rho : ℝ)
    (v r : Fin 2 → ℝ) (t : ℝ) :
    canonicalPhaseKernel a b c d rho v r t
      = canonicalSpectralKernel a b c d rho v r t := by
  unfold canonicalPhaseKernel phaseKernel2 canonicalCoeffPlus canonicalCoeffMinus
    canonicalSpectralKernel
  have hP : (∑ i : Fin 2, ∑ j : Fin 2,
        v i * canonicalPPlus a b c d rho i j * r j) *
      Real.exp (canonicalLamPlus a b c d rho * t)
      = ∑ i : Fin 2, ∑ j : Fin 2,
          v i * (Real.exp (canonicalLamPlus a b c d rho * t) *
            canonicalPPlus a b c d rho i j) * r j := by
    rw [Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro i _
    rw [Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro j _
    ring
  have hM : (∑ i : Fin 2, ∑ j : Fin 2,
        v i * canonicalPMinus a b c d rho i j * r j) *
      Real.exp (canonicalLamMinus a b c d rho * t)
      = ∑ i : Fin 2, ∑ j : Fin 2,
          v i * (Real.exp (canonicalLamMinus a b c d rho * t) *
            canonicalPMinus a b c d rho i j) * r j := by
    rw [Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro i _
    rw [Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro j _
    ring
  rw [hP, hM, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro j _
  ring

lemma canonicalPhaseKernel_zero {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (v r : Fin 2 → ℝ) :
    canonicalPhaseKernel a b c d rho v r 0 = ∑ i : Fin 2, v i * r i := by
  rw [canonicalPhaseKernel_eq_spectral]
  unfold canonicalSpectralKernel
  simp only [mul_zero, Real.exp_zero, one_mul]
  have hinner : ∀ i : Fin 2,
      (∑ j : Fin 2, v i * (canonicalPPlus a b c d rho i j + canonicalPMinus a b c d rho i j) * r j)
        = v i * r i := by
    intro i
    rw [Fin.sum_univ_two,
      canonicalPPlus_add_PMinus ha hb hc hd hrho i 0,
      canonicalPPlus_add_PMinus ha hb hc hd hrho i 1]
    fin_cases i <;> simp <;> ring
  simp_rw [hinner]

lemma canonicalPhaseKernel_hasDerivAt {a b c d rho : ℝ}
    (v r : Fin 2 → ℝ) (t : ℝ) :
    HasDerivAt (fun s => canonicalPhaseKernel a b c d rho v r s)
      (canonicalCoeffPlus a b c d rho v r * canonicalLamPlus a b c d rho *
          Real.exp (canonicalLamPlus a b c d rho * t) +
        canonicalCoeffMinus a b c d rho v r * canonicalLamMinus a b c d rho *
          Real.exp (canonicalLamMinus a b c d rho * t)) t := by
  unfold canonicalPhaseKernel phaseKernel2
  have h1 : HasDerivAt (fun s : ℝ => Real.exp (canonicalLamPlus a b c d rho * s))
      (Real.exp (canonicalLamPlus a b c d rho * t) * canonicalLamPlus a b c d rho) t := by
    have hcomp := (Real.hasDerivAt_exp (canonicalLamPlus a b c d rho * t)).comp t
      ((hasDerivAt_id t).const_mul (canonicalLamPlus a b c d rho))
    simpa [Function.comp_def, mul_comm, mul_left_comm, mul_assoc] using hcomp
  have h2 : HasDerivAt (fun s : ℝ => Real.exp (canonicalLamMinus a b c d rho * s))
      (Real.exp (canonicalLamMinus a b c d rho * t) * canonicalLamMinus a b c d rho) t := by
    have hcomp := (Real.hasDerivAt_exp (canonicalLamMinus a b c d rho * t)).comp t
      ((hasDerivAt_id t).const_mul (canonicalLamMinus a b c d rho))
    simpa [Function.comp_def, mul_comm, mul_left_comm, mul_assoc] using hcomp
  have hA := (h1.const_mul (canonicalCoeffPlus a b c d rho v r))
  have hB := (h2.const_mul (canonicalCoeffMinus a b c d rho v r))
  convert hA.add hB using 1
  ring

/-- D-block kernel `A -> D -> B` (entry `v_A`, exit `r_B`). -/
noncomputable def canonicalKernelDB (a b c d rho : ℝ) (t : ℝ) : ℝ :=
  canonicalPhaseKernel a b c d rho (canonicalEntryA a b) (canonicalExitB d) t

/-- D-block kernel `A -> D -> A` (entry `v_A`, exit `r_A`). -/
noncomputable def canonicalKernelDA (a b c d rho : ℝ) (t : ℝ) : ℝ :=
  canonicalPhaseKernel a b c d rho (canonicalEntryA a b) (canonicalExitA a b rho) t

/-! ### Matrix-exponential form of the D-block phase-type kernel -/

/-- `canonicalQD` viewed as a `2×2` real matrix. -/
noncomputable def canonicalQMat (a b c d rho : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  Matrix.of (canonicalQD a b c d rho)

/-- Spectral projector `P+` viewed as a matrix. -/
noncomputable def canonicalPPlusMat (a b c d rho : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  Matrix.of (canonicalPPlus a b c d rho)

/-- Spectral projector `P-` viewed as a matrix. -/
noncomputable def canonicalPMinusMat (a b c d rho : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  Matrix.of (canonicalPMinus a b c d rho)

lemma canonicalQMat_eq_mat2 (a b c d rho : ℝ) :
    canonicalQMat a b c d rho
      = mat2 (-canonicalAlpha b c rho) c (rho * c) (-canonicalDelta a c d rho) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [canonicalQMat, mat2, canonicalQD, canonicalAlpha, canonicalDelta]

lemma canonicalPPlusMat_eq_of (a b c d rho : ℝ) :
    canonicalPPlusMat a b c d rho
      = Matrix.of (fun i j =>
          (canonicalQD a b c d rho i j - if i = j then canonicalLamMinus a b c d rho else 0) /
            (canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho)) := by
  ext i j
  simp [canonicalPPlusMat, canonicalPPlus, canonicalProj]

lemma canonicalPMinusMat_eq_of (a b c d rho : ℝ) :
    canonicalPMinusMat a b c d rho
      = Matrix.of (fun i j =>
          (canonicalQD a b c d rho i j - if i = j then canonicalLamPlus a b c d rho else 0) /
            (canonicalLamMinus a b c d rho - canonicalLamPlus a b c d rho)) := by
  ext i j
  simp [canonicalPMinusMat, canonicalPMinus, canonicalProj]

/-- Explicit matrix exponential of the non-diagonal D-block sub-generator:
`exp(t Q_D) = exp(λ+ t) P+ + exp(λ- t) P-`. -/
lemma canonicalQMat_exp_spectral {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) (t : ℝ) :
    NormedSpace.exp (t • canonicalQMat a b c d rho)
      = Real.exp (canonicalLamPlus a b c d rho * t) • canonicalPPlusMat a b c d rho
        + Real.exp (canonicalLamMinus a b c d rho * t) • canonicalPMinusMat a b c d rho := by
  have hq01 : c ≠ 0 := hc.ne'
  have hne := canonicalLam_ne ha hb hc hd hrho
  have hΔ : canonicalLamMinus a b c d rho - canonicalLamPlus a b c d rho ≠ 0 :=
    sub_ne_zero.mpr (Ne.symm hne)
  have hsum : canonicalLamPlus a b c d rho + canonicalLamMinus a b c d rho
      = (-canonicalAlpha b c rho) + (-canonicalDelta a c d rho) := by
    rw [canonicalLam_sum]
    unfold canonicalTrace canonicalAlpha canonicalDelta
    ring
  have hprod : canonicalLamPlus a b c d rho * canonicalLamMinus a b c d rho
      = (-canonicalAlpha b c rho) * (-canonicalDelta a c d rho) - c * (rho * c) := by
    rw [canonicalLam_prod ha hb hc hd hrho]
    unfold canonicalDet
    ring
  have h := exp_spectral2 (-canonicalAlpha b c rho) c (rho * c) (-canonicalDelta a c d rho)
    (canonicalLamPlus a b c d rho) (canonicalLamMinus a b c d rho) t hq01 hΔ hsum hprod
  rw [← canonicalQMat_eq_mat2 a b c d rho] at h
  simp only [canonicalQMat, Matrix.of_apply] at h
  rw [← canonicalPPlusMat_eq_of a b c d rho, ← canonicalPMinusMat_eq_of a b c d rho] at h
  exact h

/-- The bilinear form `v exp(t Q_D) r` is exactly the explicit two-exponential
phase-type kernel `canonicalPhaseKernel`. -/
lemma canonicalQMat_exp_bilinear {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (v r : Fin 2 → ℝ) (t : ℝ) :
    (∑ i : Fin 2, ∑ j : Fin 2,
        v i * (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j * r j)
      = canonicalPhaseKernel a b c d rho v r t := by
  rw [canonicalPhaseKernel_eq_spectral, canonicalQMat_exp_spectral ha hb hc hd hrho]
  unfold canonicalSpectralKernel
  simp only [Matrix.add_apply, Matrix.smul_apply, canonicalPPlusMat, canonicalPMinusMat,
    Matrix.of_apply, smul_eq_mul]

/-- Integrability of the D-block phase-type kernel on `(0, ∞)`. -/
lemma integrableOn_canonicalPhaseKernel {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (v r : Fin 2 → ℝ) :
    IntegrableOn (fun t : ℝ => canonicalPhaseKernel a b c d rho v r t) (Set.Ioi 0) :=
  integrableOn_phaseKernel2 (canonicalLamPlus_neg ha hb hc hd hrho)
    (canonicalLamMinus_neg ha hb hc hd hrho)

/-- Exact integral of the D-block phase-type kernel:
`∫₀^∞ (c+ e^{λ+ t} + c- e^{λ- t}) dt = c+ / (−λ+) + c- / (−λ-)`. -/
lemma integral_canonicalPhaseKernel {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (v r : Fin 2 → ℝ) :
    (∫ t in Set.Ioi (0 : ℝ), canonicalPhaseKernel a b c d rho v r t)
      = canonicalCoeffPlus a b c d rho v r / (-canonicalLamPlus a b c d rho)
        + canonicalCoeffMinus a b c d rho v r / (-canonicalLamMinus a b c d rho) :=
  integral_phaseKernel2 (canonicalLamPlus_neg ha hb hc hd hrho)
    (canonicalLamMinus_neg ha hb hc hd hrho)

/-! ### Normalisation of the D-block exit kernel -/

/-- Total exit-rate vector from block `D={3,4}`: exits to `A` and to `B`. -/
noncomputable def canonicalExitD (a b d rho : ℝ) (i : Fin 2) : ℝ :=
  canonicalExitA a b rho i + canonicalExitB d i

lemma canonicalExitD_eq_neg_row_sum (a b c d rho : ℝ) (j : Fin 2) :
    canonicalExitD a b d rho j
      = -(canonicalQD a b c d rho j 0 + canonicalQD a b c d rho j 1) := by
  rw [canonicalExitD, canonicalQD_row_balance (a := a) (b := b) (c := c) (d := d) (rho := rho) j]
  ring

lemma canonicalQD_eq_mat2_apply (a b c d rho : ℝ) (i j : Fin 2) :
    canonicalQD a b c d rho i j
      = mat2 (-canonicalAlpha b c rho) c (rho * c) (-canonicalDelta a c d rho) i j := by
  have h := congr_fun (congr_fun (canonicalQMat_eq_mat2 a b c d rho) i) j
  simpa [canonicalQMat, Matrix.of_apply] using h

lemma canonicalPPlus_eq_proj_apply (a b c d rho : ℝ) (i j : Fin 2) :
    canonicalPPlus a b c d rho i j
      = (mat2 (-canonicalAlpha b c rho) c (rho * c) (-canonicalDelta a c d rho) i j -
          if i = j then canonicalLamMinus a b c d rho else 0) /
        (canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho) := by
  simp [canonicalPPlus, canonicalProj, canonicalQD_eq_mat2_apply]

lemma canonicalPMinus_eq_proj_apply (a b c d rho : ℝ) (i j : Fin 2) :
    canonicalPMinus a b c d rho i j
      = (mat2 (-canonicalAlpha b c rho) c (rho * c) (-canonicalDelta a c d rho) i j -
          if i = j then canonicalLamPlus a b c d rho else 0) /
        (canonicalLamMinus a b c d rho - canonicalLamPlus a b c d rho) := by
  simp [canonicalPMinus, canonicalProj, canonicalQD_eq_mat2_apply]

/-- The spectral projector `P+` is entrywise nonnegative for the canonical
sub-generator: its diagonal entries are `(s ± (δ-α))/(2s)` with
`s = sqrt(Δ) ≥ |δ-α|`, and its off-diagonal entries are `c/s`, `ρc/s ≥ 0`. -/
lemma canonicalPPlus_nonneg {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (i j : Fin 2) : 0 ≤ canonicalPPlus a b c d rho i j := by
  have hdisc := canonicalDisc_pos ha hb hc hd hrho
  set s := Real.sqrt (canonicalDisc a b c d rho) with hsdef
  have hspos : 0 < s := Real.sqrt_pos.mpr hdisc
  have habs : |canonicalAlpha b c rho - canonicalDelta a c d rho| ≤ s := by
    rw [← Real.sqrt_sq_eq_abs]
    apply Real.sqrt_le_sqrt
    rw [canonicalDisc_eq]
    nlinarith [mul_pos hc (mul_pos hrho hc)]
  have hαδ : canonicalAlpha b c rho - canonicalDelta a c d rho ≤ s := (abs_le.mp habs).2
  have hδα : canonicalDelta a c d rho - canonicalAlpha b c rho ≤ s := by
    linarith [(abs_le.mp habs).1]
  have h00 : canonicalPPlus a b c d rho 0 0 =
      (s + canonicalDelta a c d rho - canonicalAlpha b c rho) / (2 * s) := by
    rw [canonicalPPlus_eq_proj_apply]
    simp (config := {decide := true}) only [mat2, ite_true, ite_false]
    unfold canonicalLamPlus canonicalLamMinus canonicalTrace
    rw [← hsdef]
    field_simp [hspos.ne']
    ring
  have h11 : canonicalPPlus a b c d rho 1 1 =
      (s + canonicalAlpha b c rho - canonicalDelta a c d rho) / (2 * s) := by
    rw [canonicalPPlus_eq_proj_apply]
    simp (config := {decide := true}) only [mat2, ite_true, ite_false]
    unfold canonicalLamPlus canonicalLamMinus canonicalTrace
    rw [← hsdef]
    field_simp [hspos.ne']
    ring
  have h01 : canonicalPPlus a b c d rho 0 1 = c / s := by
    rw [canonicalPPlus_eq_proj_apply]
    simp (config := {decide := true}) only [mat2, ite_true, ite_false]
    unfold canonicalLamPlus canonicalLamMinus canonicalTrace
    rw [← hsdef]
    field_simp [hspos.ne']
    ring
  have h10 : canonicalPPlus a b c d rho 1 0 = rho * c / s := by
    rw [canonicalPPlus_eq_proj_apply]
    simp (config := {decide := true}) only [mat2, ite_true, ite_false]
    unfold canonicalLamPlus canonicalLamMinus canonicalTrace
    rw [← hsdef]
    field_simp [hspos.ne']
    ring
  have h00n : 0 ≤ canonicalPPlus a b c d rho 0 0 := by
    rw [h00]; apply div_nonneg _ (by positivity); linarith
  have h11n : 0 ≤ canonicalPPlus a b c d rho 1 1 := by
    rw [h11]; apply div_nonneg _ (by positivity); linarith
  have h01n : 0 ≤ canonicalPPlus a b c d rho 0 1 := by
    rw [h01]; exact div_nonneg hc.le hspos.le
  have h10n : 0 ≤ canonicalPPlus a b c d rho 1 0 := by
    rw [h10]; exact div_nonneg (mul_pos hrho hc).le hspos.le
  fin_cases i <;> fin_cases j
  · exact h00n
  · exact h01n
  · exact h10n
  · exact h11n

lemma canonicalPPlus_row_action {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) (i : Fin 2) :
    (∑ j : Fin 2, canonicalPPlus a b c d rho i j *
        (-(canonicalQD a b c d rho j 0 + canonicalQD a b c d rho j 1)))
      = (-canonicalLamPlus a b c d rho) *
          (∑ j : Fin 2, canonicalPPlus a b c d rho i j) := by
  have hne := canonicalLam_ne ha hb hc hd hrho
  have hΔ : canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho ≠ 0 :=
    sub_ne_zero.mpr hne
  have hsum : canonicalLamPlus a b c d rho + canonicalLamMinus a b c d rho
      = (-canonicalAlpha b c rho) + (-canonicalDelta a c d rho) := by
    rw [canonicalLam_sum]
    unfold canonicalTrace canonicalAlpha canonicalDelta
    ring
  have hprod : canonicalLamPlus a b c d rho * canonicalLamMinus a b c d rho
      = (-canonicalAlpha b c rho) * (-canonicalDelta a c d rho) - c * (rho * c) := by
    rw [canonicalLam_prod ha hb hc hd hrho]
    unfold canonicalDet
    ring
  have h := proj1_row_action (-canonicalAlpha b c rho) c (rho * c)
    (-canonicalDelta a c d rho) (canonicalLamPlus a b c d rho)
    (canonicalLamMinus a b c d rho) hΔ hsum hprod i
  simpa only [canonicalQD_eq_mat2_apply, canonicalPPlus_eq_proj_apply] using h

lemma canonicalPMinus_row_action {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) (i : Fin 2) :
    (∑ j : Fin 2, canonicalPMinus a b c d rho i j *
        (-(canonicalQD a b c d rho j 0 + canonicalQD a b c d rho j 1)))
      = (-canonicalLamMinus a b c d rho) *
          (∑ j : Fin 2, canonicalPMinus a b c d rho i j) := by
  have hne := canonicalLam_ne ha hb hc hd hrho
  have hΔ : canonicalLamMinus a b c d rho - canonicalLamPlus a b c d rho ≠ 0 :=
    sub_ne_zero.mpr (Ne.symm hne)
  have hsum : canonicalLamPlus a b c d rho + canonicalLamMinus a b c d rho
      = (-canonicalAlpha b c rho) + (-canonicalDelta a c d rho) := by
    rw [canonicalLam_sum]
    unfold canonicalTrace canonicalAlpha canonicalDelta
    ring
  have hprod : canonicalLamPlus a b c d rho * canonicalLamMinus a b c d rho
      = (-canonicalAlpha b c rho) * (-canonicalDelta a c d rho) - c * (rho * c) := by
    rw [canonicalLam_prod ha hb hc hd hrho]
    unfold canonicalDet
    ring
  have h := proj2_row_action (-canonicalAlpha b c rho) c (rho * c)
    (-canonicalDelta a c d rho) (canonicalLamPlus a b c d rho)
    (canonicalLamMinus a b c d rho) hΔ hsum hprod i
  simpa only [canonicalQD_eq_mat2_apply, canonicalPMinus_eq_proj_apply] using h

/-- Nonnegativity of the D-block phase kernel for nonnegative entry/exit
vectors and `t ≥ 0`: `P+` is entrywise nonnegative, hence so is `c+`, while
`c+ + c- = v · r ≥ 0`; `phaseKernel2_nonneg_of_coeff` then applies. -/
lemma canonicalPhaseKernel_nonneg {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    {v r : Fin 2 → ℝ} (hv : ∀ i, 0 ≤ v i) (hr : ∀ i, 0 ≤ r i) {t : ℝ} (ht : 0 ≤ t) :
    0 ≤ canonicalPhaseKernel a b c d rho v r t := by
  unfold canonicalPhaseKernel
  refine phaseKernel2_nonneg_of_coeff (t := t) ?_ ?_ ?_ ht
  · have hspos : 0 < Real.sqrt (canonicalDisc a b c d rho) :=
      Real.sqrt_pos.mpr (canonicalDisc_pos ha hb hc hd hrho)
    have hdiff : canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho
        = Real.sqrt (canonicalDisc a b c d rho) := by
      unfold canonicalLamPlus canonicalLamMinus
      ring
    linarith
  · unfold canonicalCoeffPlus
    apply Finset.sum_nonneg; intro i _
    apply Finset.sum_nonneg; intro j _
    exact mul_nonneg (mul_nonneg (hv i) (canonicalPPlus_nonneg ha hb hc hd hrho i j)) (hr j)
  · have hsum : canonicalCoeffPlus a b c d rho v r + canonicalCoeffMinus a b c d rho v r
        = ∑ i : Fin 2, v i * r i := by
      unfold canonicalCoeffPlus canonicalCoeffMinus
      rw [← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl; intro i _
      rw [← Finset.sum_add_distrib]
      have hterm : ∀ j : Fin 2,
          v i * canonicalPPlus a b c d rho i j * r j +
              v i * canonicalPMinus a b c d rho i j * r j
            = if i = j then v i * r j else 0 := by
        intro j
        rw [← add_mul, ← mul_add, canonicalPPlus_add_PMinus ha hb hc hd hrho i j]
        by_cases hij : i = j
        · subst j; simp
        · simp [hij]
      simp_rw [hterm]
      fin_cases i <;> simp
    rw [hsum]
    exact Finset.sum_nonneg (fun i _ => mul_nonneg (hv i) (hr i))

lemma canonicalCoeffPlus_exitD {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    canonicalCoeffPlus a b c d rho (canonicalEntryA a b) (canonicalExitD a b d rho)
      = (-canonicalLamPlus a b c d rho) *
          (∑ i : Fin 2, canonicalEntryA a b i *
            (∑ j : Fin 2, canonicalPPlus a b c d rho i j)) := by
  unfold canonicalCoeffPlus
  have h : ∀ i : Fin 2,
      (∑ j : Fin 2, canonicalEntryA a b i * canonicalPPlus a b c d rho i j *
          canonicalExitD a b d rho j)
        = canonicalEntryA a b i *
            (∑ j : Fin 2, canonicalPPlus a b c d rho i j *
              (-(canonicalQD a b c d rho j 0 + canonicalQD a b c d rho j 1))) := by
    intro i
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro j _
    rw [canonicalExitD_eq_neg_row_sum]
    ring
  simp_rw [h]
  simp_rw [canonicalPPlus_row_action ha hb hc hd hrho]
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  ring

lemma canonicalCoeffMinus_exitD {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    canonicalCoeffMinus a b c d rho (canonicalEntryA a b) (canonicalExitD a b d rho)
      = (-canonicalLamMinus a b c d rho) *
          (∑ i : Fin 2, canonicalEntryA a b i *
            (∑ j : Fin 2, canonicalPMinus a b c d rho i j)) := by
  unfold canonicalCoeffMinus
  have h : ∀ i : Fin 2,
      (∑ j : Fin 2, canonicalEntryA a b i * canonicalPMinus a b c d rho i j *
          canonicalExitD a b d rho j)
        = canonicalEntryA a b i *
            (∑ j : Fin 2, canonicalPMinus a b c d rho i j *
              (-(canonicalQD a b c d rho j 0 + canonicalQD a b c d rho j 1))) := by
    intro i
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro j _
    rw [canonicalExitD_eq_neg_row_sum]
    ring
  simp_rw [h]
  simp_rw [canonicalPMinus_row_action ha hb hc hd hrho]
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  ring

/-- The total D-block exit kernel `A -> D -> {A,B}` is a probability density on
`(0, ∞)`: its integral equals `1`. -/
lemma canonicalPhaseKernel_integral_one_D_block {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    (∫ t in Set.Ioi (0 : ℝ),
        canonicalPhaseKernel a b c d rho (canonicalEntryA a b)
          (canonicalExitD a b d rho) t) = 1 := by
  rw [integral_canonicalPhaseKernel ha hb hc hd hrho,
    canonicalCoeffPlus_exitD ha hb hc hd hrho,
    canonicalCoeffMinus_exitD ha hb hc hd hrho]
  have hlamP : canonicalLamPlus a b c d rho ≠ 0 := (canonicalLamPlus_neg ha hb hc hd hrho).ne
  have hlamM : canonicalLamMinus a b c d rho ≠ 0 := (canonicalLamMinus_neg ha hb hc hd hrho).ne
  have hnegP : -canonicalLamPlus a b c d rho ≠ 0 := neg_ne_zero.mpr hlamP
  have hnegM : -canonicalLamMinus a b c d rho ≠ 0 := neg_ne_zero.mpr hlamM
  rw [mul_div_cancel_left₀ _ hnegP, mul_div_cancel_left₀ _ hnegM]
  have hrow : ∀ i : Fin 2,
      (∑ j : Fin 2, canonicalPPlus a b c d rho i j) +
        (∑ j : Fin 2, canonicalPMinus a b c d rho i j) = 1 := by
    intro i
    rw [← Finset.sum_add_distrib]
    have hterm : ∀ j : Fin 2,
        canonicalPPlus a b c d rho i j + canonicalPMinus a b c d rho i j
          = if i = j then (1 : ℝ) else 0 :=
      fun j => canonicalPPlus_add_PMinus ha hb hc hd hrho i j
    simp_rw [hterm]
    fin_cases i <;> simp [Fin.sum_univ_two]
  have hS : (∑ i : Fin 2, canonicalEntryA a b i *
        (∑ j : Fin 2, canonicalPPlus a b c d rho i j)) +
      (∑ i : Fin 2, canonicalEntryA a b i *
        (∑ j : Fin 2, canonicalPMinus a b c d rho i j)) = 1 := by
    rw [← Finset.sum_add_distrib]
    have h1 : ∀ i : Fin 2,
        canonicalEntryA a b i * (∑ j : Fin 2, canonicalPPlus a b c d rho i j) +
          canonicalEntryA a b i * (∑ j : Fin 2, canonicalPMinus a b c d rho i j)
        = canonicalEntryA a b i := by
      intro i
      rw [← mul_add, hrow i, mul_one]
    simp_rw [h1]
    rw [Fin.sum_univ_two]
    exact canonicalEntryA_sum (a := a) (b := b) (by positivity)
  exact hS

/-- Linearity of the phase kernel in the exit vector. -/
lemma canonicalPhaseKernel_add_right (a b c d rho : ℝ) (v r1 r2 : Fin 2 → ℝ) (t : ℝ) :
    canonicalPhaseKernel a b c d rho v (fun i => r1 i + r2 i) t
      = canonicalPhaseKernel a b c d rho v r1 t + canonicalPhaseKernel a b c d rho v r2 t := by
  unfold canonicalPhaseKernel phaseKernel2 canonicalCoeffPlus canonicalCoeffMinus
  have hP : (∑ i : Fin 2, ∑ j : Fin 2,
        v i * canonicalPPlus a b c d rho i j * (r1 j + r2 j))
      = (∑ i : Fin 2, ∑ j : Fin 2, v i * canonicalPPlus a b c d rho i j * r1 j) +
        (∑ i : Fin 2, ∑ j : Fin 2, v i * canonicalPPlus a b c d rho i j * r2 j) := by
    simp_rw [mul_add, Finset.sum_add_distrib]
  have hM : (∑ i : Fin 2, ∑ j : Fin 2,
        v i * canonicalPMinus a b c d rho i j * (r1 j + r2 j))
      = (∑ i : Fin 2, ∑ j : Fin 2, v i * canonicalPMinus a b c d rho i j * r1 j) +
        (∑ i : Fin 2, ∑ j : Fin 2, v i * canonicalPMinus a b c d rho i j * r2 j) := by
    simp_rw [mul_add, Finset.sum_add_distrib]
  rw [hP, hM]
  ring

/-- Sum of the two D-block exit kernels equals the total exit kernel. -/
lemma canonicalKernelD_sum (a b c d rho : ℝ) (t : ℝ) :
    canonicalKernelDB a b c d rho t + canonicalKernelDA a b c d rho t
      = canonicalPhaseKernel a b c d rho (canonicalEntryA a b) (canonicalExitD a b d rho) t := by
  have h := canonicalPhaseKernel_add_right a b c d rho (canonicalEntryA a b)
    (canonicalExitB d) (canonicalExitA a b rho) t
  unfold canonicalKernelDB canonicalKernelDA canonicalExitD
  rw [← h]
  congr 1
  funext i
  ring

lemma canonicalExitA_nonneg {a b rho : ℝ} (ha : 0 < a) (hb : 0 < b) (hrho : 0 < rho)
    (i : Fin 2) : 0 ≤ canonicalExitA a b rho i := by
  fin_cases i <;> simp [canonicalExitA] <;> positivity

lemma canonicalExitB_nonneg {d : ℝ} (hd : 0 < d) (i : Fin 2) : 0 ≤ canonicalExitB d i := by
  fin_cases i <;> simp [canonicalExitB] <;> positivity

lemma canonicalExitD_nonneg {a b d rho : ℝ} (ha : 0 < a) (hb : 0 < b) (hd : 0 < d)
    (hrho : 0 < rho) (i : Fin 2) : 0 ≤ canonicalExitD a b d rho i :=
  add_nonneg (canonicalExitA_nonneg ha hb hrho i) (canonicalExitB_nonneg hd i)

lemma canonicalKernelDB_nonneg {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    {t : ℝ} (ht : 0 ≤ t) : 0 ≤ canonicalKernelDB a b c d rho t :=
  canonicalPhaseKernel_nonneg ha hb hc hd hrho (canonicalEntryA_nonneg ha hb)
    (canonicalExitB_nonneg hd) ht

lemma canonicalKernelDA_nonneg {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    {t : ℝ} (ht : 0 ≤ t) : 0 ≤ canonicalKernelDA a b c d rho t :=
  canonicalPhaseKernel_nonneg ha hb hc hd hrho (canonicalEntryA_nonneg ha hb)
    (canonicalExitA_nonneg ha hb hrho) ht

lemma canonicalKernelD_nonneg {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    {t : ℝ} (ht : 0 ≤ t) :
    0 ≤ canonicalKernelDB a b c d rho t + canonicalKernelDA a b c d rho t :=
  add_nonneg (canonicalKernelDB_nonneg ha hb hc hd hrho ht)
    (canonicalKernelDA_nonneg ha hb hc hd hrho ht)

lemma integrableOn_canonicalKernelDB {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    IntegrableOn (fun t : ℝ => canonicalKernelDB a b c d rho t) (Set.Ioi 0) :=
  integrableOn_canonicalPhaseKernel ha hb hc hd hrho _ _

lemma integrableOn_canonicalKernelDA {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    IntegrableOn (fun t : ℝ => canonicalKernelDA a b c d rho t) (Set.Ioi 0) :=
  integrableOn_canonicalPhaseKernel ha hb hc hd hrho _ _

/-- Integrals of the two D-block exit densities sum to `1`. -/
lemma integral_canonicalKernelDB_add_DA {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    (∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t)
      + (∫ t in Set.Ioi (0 : ℝ), canonicalKernelDA a b c d rho t) = 1 := by
  rw [← MeasureTheory.integral_add (integrableOn_canonicalKernelDB ha hb hc hd hrho)
    (integrableOn_canonicalKernelDA ha hb hc hd hrho)]
  have hfun : (fun t : ℝ => canonicalKernelDB a b c d rho t + canonicalKernelDA a b c d rho t)
      = (fun t : ℝ => canonicalPhaseKernel a b c d rho (canonicalEntryA a b)
          (canonicalExitD a b d rho) t) := by
    funext t
    exact canonicalKernelD_sum a b c d rho t
  rw [hfun]
  exact canonicalPhaseKernel_integral_one_D_block ha hb hc hd hrho

end BlindL3
