module

public import LeanL2.DBlockBounds

/-!
# Project A: general finite-dimensional matrix-exponential and phase-type layer

This file generalises the finite-matrix facts used for the canonical D-block to an
arbitrary finite index type.  They are the algebraic core of the Markov-renewal
reduction of a block-observed CTMC.

* `matrix_exp_shift_general`: for any finite matrix `Q` and shift `B`,
  `exp(t Q) = exp(-B t) * exp(t (Q + B I))`;
* `matrix_exp_entry_nonneg_general` and `matrix_exp_diag_ge_one_general`:
  if `Q + B I` is entrywise nonnegative (and bounded), then every entry of
  `exp(t Q)` is nonnegative and diagonal entries are at least `exp(-B t)`;
* `phaseKernelGen`: finite-dimensional phase-type kernel
  `sum_i sum_j v_i exp(t Q)_{ij} r_j`, with nonnegativity for nonnegative
  entry/exit vectors.

The file is self-contained in the `BlindL3` namespace and does not depend on the
canonical model.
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

open scoped BigOperators Matrix Topology
open MeasureTheory Filter

namespace BlindL3

variable {n : Type*} [Fintype n] [DecidableEq n]

lemma matrix_pow_entry_nonneg_general {A : Matrix n n ℝ}
    (hA : ∀ i j, 0 ≤ A i j) : ∀ (m : ℕ) (i j : n), 0 ≤ (A ^ m) i j
  | 0, i, j => by
      simp only [pow_zero, Matrix.one_apply]
      split_ifs <;> norm_num
  | m + 1, i, j => by
      rw [pow_succ, Matrix.mul_apply]
      exact Finset.sum_nonneg fun k _ =>
        mul_nonneg (matrix_pow_entry_nonneg_general hA m i k) (hA k j)

lemma matrix_pow_entry_le_general {A : Matrix n n ℝ} {M : ℝ}
    (hA0 : ∀ i j, 0 ≤ A i j) (hAM : ∀ i j, A i j ≤ M) (hM : 0 ≤ M) :
    ∀ (m : ℕ) (i j : n), (A ^ m) i j ≤ ((Fintype.card n : ℝ) * M) ^ m
  | 0, i, j => by
      rw [pow_zero, Matrix.one_apply]
      split_ifs <;> norm_num
  | m + 1, i, j => by
      rw [pow_succ, Matrix.mul_apply, pow_succ]
      set c : ℝ := (Fintype.card n : ℝ) * M
      have hc_nn : 0 ≤ c := by
        apply mul_nonneg (Nat.cast_nonneg _) hM
      have hpow_nn : 0 ≤ c ^ m := pow_nonneg hc_nn m
      calc
        ∑ k : n, (A ^ m) i k * A k j
            ≤ ∑ _k : n, c ^ m * M := by
              apply Finset.sum_le_sum
              intro k _
              exact mul_le_mul (matrix_pow_entry_le_general hA0 hAM hM m i k)
                (hAM k j) (hA0 k j) hpow_nn
        _ = (Fintype.card n : ℝ) * (c ^ m * M) := by
              rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
        _ = c ^ m * c := by
              simp only [c]
              ring
        _ = c ^ (m + 1) := by rw [pow_succ]

lemma smul_matrix_pow_general (s : ℝ) (A : Matrix n n ℝ) (m : ℕ) :
    (s • A) ^ m = s ^ m • A ^ m := by
  induction m with
  | zero => simp
  | succ m ih =>
      rw [pow_succ, ih, pow_succ, Matrix.smul_mul, Matrix.mul_smul, smul_smul, pow_succ]

lemma matrix_exp_entry_hasSum_general {A : Matrix n n ℝ} {M : ℝ}
    (hA0 : ∀ i j, 0 ≤ A i j) (hAM : ∀ i j, A i j ≤ M) (hM : 0 ≤ M)
    {s : ℝ} (hs : 0 ≤ s) (i j : n) :
    HasSum (fun m : ℕ => (((m.factorial : ℝ)⁻¹) • (s • A) ^ m) i j)
      ((NormedSpace.exp (s • A)) i j) := by
  let g : ℕ → Matrix n n ℝ := fun m => ((m.factorial : ℝ)⁻¹) • (s • A) ^ m
  have hterm : ∀ m : ℕ, ∀ i j : n, g m i j
      = (m.factorial : ℝ)⁻¹ * (s ^ m * (A ^ m) i j) := by
    intro m i j
    simp only [g, Matrix.smul_apply, smul_matrix_pow_general, Matrix.smul_apply, smul_eq_mul]
  have hsummable_entry : ∀ i j : n, Summable (fun m : ℕ => g m i j) := by
    intro i' j'
    have hbound : ∀ m : ℕ, g m i' j'
        ≤ ((Fintype.card n : ℝ) * M * s) ^ m / (m.factorial : ℝ) := by
      intro m
      rw [hterm m i' j', div_eq_mul_inv, mul_comm]
      apply mul_le_mul_of_nonneg_right _ (by positivity : (0 : ℝ) ≤ (m.factorial : ℝ)⁻¹)
      have hspow : 0 ≤ s ^ m := pow_nonneg hs m
      have hp := matrix_pow_entry_le_general hA0 hAM hM m i' j'
      have hle := mul_le_mul_of_nonneg_left hp hspow
      calc
        s ^ m * (A ^ m) i' j'
            ≤ s ^ m * ((Fintype.card n : ℝ) * M) ^ m := hle
        _ = (s * ((Fintype.card n : ℝ) * M)) ^ m := by rw [← mul_pow]
        _ = ((Fintype.card n : ℝ) * M * s) ^ m := by ring_nf
    have hnonneg : ∀ m : ℕ, 0 ≤ g m i' j' := by
      intro m
      rw [hterm m i' j']
      have hspow : 0 ≤ s ^ m := pow_nonneg hs m
      have hp := matrix_pow_entry_nonneg_general hA0 m i' j'
      positivity
    exact Summable.of_nonneg_of_le hnonneg hbound
      (Real.summable_pow_div_factorial ((Fintype.card n : ℝ) * M * s))
  have hsummable : Summable g := Matrix.summable_iff.mpr hsummable_entry
  have htsum : (NormedSpace.exp (s • A)) i j = ∑' m, g m i j := by
    have hexp := congrFun (NormedSpace.exp_eq_tsum ℝ) (s • A)
    rw [hexp, Matrix.tsum_apply hsummable i j]
  rw [htsum]
  exact (hsummable_entry i j).hasSum

lemma matrix_exp_entry_nonneg_general {A : Matrix n n ℝ} {M : ℝ}
    (hA0 : ∀ i j, 0 ≤ A i j) (hAM : ∀ i j, A i j ≤ M) (hM : 0 ≤ M)
    {s : ℝ} (hs : 0 ≤ s) (i j : n) :
    0 ≤ (NormedSpace.exp (s • A)) i j := by
  have hHS := matrix_exp_entry_hasSum_general hA0 hAM hM hs i j
  have hterm : ∀ m : ℕ, 0 ≤ (((m.factorial : ℝ)⁻¹) • (s • A) ^ m) i j := by
    intro m
    rw [Matrix.smul_apply, smul_matrix_pow_general, Matrix.smul_apply, smul_eq_mul]
    have hspow : 0 ≤ s ^ m := pow_nonneg hs m
    have hp := matrix_pow_entry_nonneg_general hA0 m i j
    exact mul_nonneg (inv_nonneg.mpr (Nat.cast_nonneg _)) (mul_nonneg hspow hp)
  exact HasSum.nonneg hterm hHS

lemma matrix_exp_diag_ge_one_general {A : Matrix n n ℝ} {M : ℝ}
    (hA0 : ∀ i j, 0 ≤ A i j) (hAM : ∀ i j, A i j ≤ M) (hM : 0 ≤ M)
    {s : ℝ} (hs : 0 ≤ s) (i : n) :
    1 ≤ (NormedSpace.exp (s • A)) i i := by
  have hHS := matrix_exp_entry_hasSum_general hA0 hAM hM hs i i
  have hterm : ∀ m : ℕ, 0 ≤ (((m.factorial : ℝ)⁻¹) • (s • A) ^ m) i i := by
    intro m
    rw [Matrix.smul_apply, smul_matrix_pow_general, Matrix.smul_apply, smul_eq_mul]
    have hspow : 0 ≤ s ^ m := pow_nonneg hs m
    have hp := matrix_pow_entry_nonneg_general hA0 m i i
    exact mul_nonneg (inv_nonneg.mpr (Nat.cast_nonneg _)) (mul_nonneg hspow hp)
  have hle := hHS.summable.le_tsum 0 (fun m hm => hterm m)
  have h0 : ((((0 : ℕ).factorial : ℝ)⁻¹) • (s • A) ^ 0) i i = 1 := by
    simp [Matrix.one_apply]
  rw [h0, hHS.tsum_eq] at hle
  exact hle

lemma matrix_exp_smul_one_general {c : ℝ} :
    NormedSpace.exp (c • (1 : Matrix n n ℝ)) = Real.exp c • (1 : Matrix n n ℝ) := by
  have hdiag : c • (1 : Matrix n n ℝ) = Matrix.diagonal (fun _ : n => c) := by
    ext i j
    simp [Matrix.diagonal_apply, Matrix.one_apply, Matrix.smul_apply]
  rw [hdiag, Matrix.exp_diagonal, Pi.exp_def]
  ext i j
  simp only [Matrix.diagonal_apply, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul]
  split_ifs
  · rw [← Real.exp_eq_exp_ℝ]
    ring
  · simp

lemma commute_smul_one_general (t c : ℝ) (A : Matrix n n ℝ) :
    Commute (t • A) (c • (1 : Matrix n n ℝ)) := by
  unfold Commute
  calc
    (t • A) * (c • (1 : Matrix n n ℝ))
        = t • (A * (c • (1 : Matrix n n ℝ))) := Matrix.smul_mul _ _ _
    _ = t • (c • (A * (1 : Matrix n n ℝ))) := by rw [Matrix.mul_smul]
    _ = t • (c • A) := by rw [Matrix.mul_one]
    _ = (t * c) • A := by rw [smul_smul]
    _ = (c * t) • A := by rw [mul_comm t]
    _ = c • (t • A) := by rw [smul_smul]
    _ = c • ((1 : Matrix n n ℝ) * (t • A)) := by rw [Matrix.one_mul]
    _ = (c • (1 : Matrix n n ℝ)) * (t • A) := by rw [Matrix.smul_mul, Matrix.one_mul]

lemma matrix_exp_shift_general (Q : Matrix n n ℝ) (B t : ℝ) :
    NormedSpace.exp (t • Q)
      = Real.exp (-(B * t)) •
          NormedSpace.exp (t • (Q + B • (1 : Matrix n n ℝ))) := by
  let A : Matrix n n ℝ := Q + B • 1
  have hsplit : t • Q = t • A + (-(B * t)) • (1 : Matrix n n ℝ) := by
    simp only [A, smul_add, smul_smul]
    rw [add_assoc, ← add_smul]
    have hcoef : t * B + -(B * t) = 0 := by ring
    rw [hcoef, zero_smul, add_zero]
  rw [hsplit, Matrix.exp_add_of_commute _ _ (commute_smul_one_general t (-(B * t)) A),
    matrix_exp_smul_one_general]
  rw [Matrix.mul_smul, Matrix.mul_one]

/-- Entrywise nonnegativity of `exp(t Q)` deduced from a nonnegative shift
`Q + B I`. -/
lemma matrix_exp_entry_nonneg_of_shift_general (Q : Matrix n n ℝ) {B M : ℝ}
    (hM : 0 ≤ M)
    (hA0 : ∀ i j, 0 ≤ (Q + B • (1 : Matrix n n ℝ)) i j)
    (hAM : ∀ i j, (Q + B • (1 : Matrix n n ℝ)) i j ≤ M)
    {t : ℝ} (ht : 0 ≤ t) (i j : n) :
    0 ≤ (NormedSpace.exp (t • Q)) i j := by
  rw [matrix_exp_shift_general Q B t]
  simp only [Matrix.smul_apply, smul_eq_mul]
  exact mul_nonneg (Real.exp_pos _).le
    (matrix_exp_entry_nonneg_general hA0 hAM hM ht i j)

/-- Diagonal lower bound `exp(t Q)_{ii} >= exp(-B t)` from a nonnegative
shift `Q + B I`. -/
lemma matrix_exp_diag_ge_one_of_shift_general (Q : Matrix n n ℝ) {B M : ℝ}
    (hM : 0 ≤ M)
    (hA0 : ∀ i j, 0 ≤ (Q + B • (1 : Matrix n n ℝ)) i j)
    (hAM : ∀ i j, (Q + B • (1 : Matrix n n ℝ)) i j ≤ M)
    {t : ℝ} (ht : 0 ≤ t) (i : n) :
    Real.exp (-(B * t)) ≤ (NormedSpace.exp (t • Q)) i i := by
  rw [matrix_exp_shift_general Q B t]
  simp only [Matrix.smul_apply, smul_eq_mul]
  have h1 := matrix_exp_diag_ge_one_general hA0 hAM hM ht i
  have hpos : 0 < Real.exp (-(B * t)) := Real.exp_pos _
  simpa [mul_comm] using mul_le_mul_of_nonneg_left h1 hpos.le

/-- General finite-dimensional phase-type kernel `v exp(t Q) r`. -/
noncomputable def phaseKernelGen (Q : Matrix n n ℝ) (v r : n → ℝ) (t : ℝ) : ℝ :=
  ∑ i : n, ∑ j : n, v i * (NormedSpace.exp (t • Q)) i j * r j

lemma phaseKernelGen_nonneg_of_shift (Q : Matrix n n ℝ) {B M : ℝ}
    (hM : 0 ≤ M)
    (hA0 : ∀ i j, 0 ≤ (Q + B • (1 : Matrix n n ℝ)) i j)
    (hAM : ∀ i j, (Q + B • (1 : Matrix n n ℝ)) i j ≤ M)
    {v r : n → ℝ} (hv : ∀ i, 0 ≤ v i) (hr : ∀ j, 0 ≤ r j)
    {t : ℝ} (ht : 0 ≤ t) :
    0 ≤ phaseKernelGen Q v r t := by
  unfold phaseKernelGen
  apply Finset.sum_nonneg
  intro i _
  apply Finset.sum_nonneg
  intro j _
  have hE : 0 ≤ (NormedSpace.exp (t • Q)) i j :=
    matrix_exp_entry_nonneg_of_shift_general Q hM hA0 hAM ht i j
  exact mul_nonneg (mul_nonneg (hv i) hE) (hr j)

end BlindL3
