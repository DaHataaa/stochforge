module

public import LeanL2.ObservedReduction

/-!
# Project A: transparent blocks have exponential phase-type kernels

A block with state-independent exit rates has a sub-generator `Q` whose rows
sum to the same negative value `-s`. For any finite dimension `n`, we prove
that the matrix exponential preserves the constant row-sum vector:

  `(exp(t Q) *ᵥ 1)_i = exp(-s t)`.

Consequently the phase-type exit kernel from any entry distribution `v`
(summing to one) and any state-independent exit vector `r = r0 • 1` is the
single exponential `r0 * exp(-s t)`, independently of `v` and of the internal
transition rates inside the block. This is the algebraic core of the
transparent-block construction behind Theorems A7, A9 and A11.

The proof shifts `Q` by a large scalar `B` so that `A = Q + B I` is entrywise
nonnegative, uses the series representation of `exp(t A)` and the identity
`A^m *ᵥ 1 = r^m *ᵥ 1` for constant row sum `r = B - s`, then removes the
shift with `matrix_exp_shift_general`.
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

/-- Powers of a matrix with constant row sum `r` have constant row sum
`r ^ m`. -/
lemma sum_row_pow_of_row_sum (A : Matrix n n ℝ) (r : ℝ)
    (hrow : ∀ i, ∑ j, A i j = r) :
    ∀ (m : ℕ) (i : n), ∑ j, (A ^ m) i j = r ^ m := by
  intro m
  induction m with
  | zero =>
      intro i
      simp [Matrix.one_apply]
  | succ m ih =>
      intro i
      calc
        (∑ j : n, (A ^ (m + 1)) i j)
            = ∑ j : n, ∑ k : n, (A ^ m) i k * A k j := by
                simp only [pow_succ, Matrix.mul_apply]
        _ = ∑ k : n, ∑ j : n, (A ^ m) i k * A k j := Finset.sum_comm
        _ = ∑ k : n, (A ^ m) i k * r := by
              apply Finset.sum_congr rfl
              intro k _
              rw [← Finset.mul_sum, hrow k]
        _ = r * ∑ k : n, (A ^ m) i k := by
              rw [Finset.mul_sum]
              apply Finset.sum_congr rfl
              intro k _
              ring
        _ = r * r ^ m := by rw [ih i]
        _ = r ^ (m + 1) := by ring

/-- For a nonnegative bounded matrix `A` with constant row sum `r`, the row
sums of `exp(t A)` equal `exp(t r)` for every `t ≥ 0`. -/
lemma sum_row_exp_eq_exp_of_row_sum (A : Matrix n n ℝ) {M r : ℝ}
    (hA0 : ∀ i j, 0 ≤ A i j) (hAM : ∀ i j, A i j ≤ M) (hM : 0 ≤ M)
    (hrow : ∀ i, ∑ j, A i j = r) {t : ℝ} (ht : 0 ≤ t) (i : n) :
    ∑ j : n, (NormedSpace.exp (t • A)) i j = Real.exp (t * r) := by
  have hHS : ∀ j : n,
      HasSum (fun m : ℕ => (((m.factorial : ℝ)⁻¹) • (t • A) ^ m) i j)
        ((NormedSpace.exp (t • A)) i j) :=
    fun j => matrix_exp_entry_hasSum_general hA0 hAM hM ht i j
  have hsumHS : HasSum
      (fun m : ℕ => ∑ j : n, (((m.factorial : ℝ)⁻¹) • (t • A) ^ m) i j)
      (∑ j : n, (NormedSpace.exp (t • A)) i j) := by
    refine Finset.induction_on (Finset.univ : Finset n) ?base ?step
    · simpa using hasSum_zero (R := ℝ)
    · intro a s has ih
      have hstep : HasSum
          (fun m : ℕ => (((m.factorial : ℝ)⁻¹) • (t • A) ^ m) i a
            + ∑ j ∈ s, (((m.factorial : ℝ)⁻¹) • (t • A) ^ m) i j)
          ((NormedSpace.exp (t • A)) i a
            + ∑ j ∈ s, (NormedSpace.exp (t • A)) i j) :=
        (hHS a).add ih
      simpa [Finset.sum_insert has] using hstep
  have hterm : ∀ m : ℕ,
      (∑ j : n, (((m.factorial : ℝ)⁻¹) • (t • A) ^ m) i j)
        = (t * r) ^ m / (m.factorial : ℝ) := by
    intro m
    have hpow : (t • A) ^ m = t ^ m • (A ^ m) := smul_matrix_pow_general t A m
    have hrowpow : ∑ j : n, (A ^ m) i j = r ^ m :=
      sum_row_pow_of_row_sum A r hrow m i
    rw [hpow]
    simp only [Matrix.smul_apply, smul_eq_mul]
    simp_rw [← mul_assoc]
    rw [← Finset.mul_sum, mul_assoc, hrowpow, mul_pow, div_eq_mul_inv]
    ring
  have hsumHS' : HasSum (fun m : ℕ => (t * r) ^ m / (m.factorial : ℝ))
      (∑ j : n, (NormedSpace.exp (t • A)) i j) := by
    have hfun : (fun m : ℕ => ∑ j : n, (((m.factorial : ℝ)⁻¹) • (t • A) ^ m) i j)
        = fun m : ℕ => (t * r) ^ m / (m.factorial : ℝ) := by
      funext m
      exact hterm m
    rw [hfun] at hsumHS
    exact hsumHS
  have hExp : HasSum (fun m : ℕ => (t * r) ^ m / (m.factorial : ℝ))
      (Real.exp (t * r)) := by
    have h := NormedSpace.expSeries_div_hasSum_exp (t * r)
    have h' : NormedSpace.exp (t * r) = Real.exp (t * r) :=
      (congrFun Real.exp_eq_exp_ℝ (t * r)).symm
    rwa [h'] at h
  exact hsumHS'.unique hExp

/-- Shifted form for a sub-generator `Q` with constant row sum `-s`:
choosing `B` such that `Q + B I` is nonnegative bounded gives
`∑_j exp(t Q)_{ij} = exp(-s t)`. -/
lemma sum_row_exp_eq_exp_of_row_sum_neg (Q : Matrix n n ℝ) {s B M : ℝ}
    (hA0 : ∀ i j, 0 ≤ (Q + B • (1 : Matrix n n ℝ)) i j)
    (hAM : ∀ i j, (Q + B • (1 : Matrix n n ℝ)) i j ≤ M) (hM : 0 ≤ M)
    (hrow : ∀ i, ∑ j, Q i j = -s) {t : ℝ} (ht : 0 ≤ t) (i : n) :
    ∑ j : n, (NormedSpace.exp (t • Q)) i j = Real.exp (-s * t) := by
  let A : Matrix n n ℝ := Q + B • (1 : Matrix n n ℝ)
  have hrowA : ∀ i, ∑ j, A i j = B - s := by
    intro i
    have h1 : ∑ j : n, (B • (1 : Matrix n n ℝ)) i j = B := by
      simp [Matrix.one_apply]
    have h2 : ∑ j : n, (Q + B • (1 : Matrix n n ℝ)) i j
        = (∑ j : n, Q i j) + ∑ j : n, (B • (1 : Matrix n n ℝ)) i j := by
      simp only [Matrix.add_apply, Finset.sum_add_distrib]
    rw [h2, hrow i, h1]
    ring
  have hshift : NormedSpace.exp (t • Q)
      = Real.exp (-(B * t)) • NormedSpace.exp (t • A) :=
    matrix_exp_shift_general Q B t
  calc
    (∑ j : n, (NormedSpace.exp (t • Q)) i j)
        = ∑ j : n, Real.exp (-(B * t)) * (NormedSpace.exp (t • A)) i j := by
            rw [hshift]
            apply Finset.sum_congr rfl
            intro j _
            simp [Matrix.smul_apply]
    _ = Real.exp (-(B * t)) * ∑ j : n, (NormedSpace.exp (t • A)) i j := by
            rw [Finset.mul_sum]
    _ = Real.exp (-(B * t)) * Real.exp (t * (B - s)) := by
            rw [sum_row_exp_eq_exp_of_row_sum A hA0 hAM hM hrowA ht i]
    _ = Real.exp (-s * t) := by
            rw [← Real.exp_add]
            congr 1
            ring

/-- Transparent-block phase-type kernel: if `v` sums to one, the exit vector is
state-independent `r0 • 1`, and `Q` has constant row sum `-s` with a
nonnegative bounded shift, then every phase-type kernel from `v` is the
single exponential `r0 * exp(-s t)`. -/
theorem phaseKernelGen_transparent (Q : Matrix n n ℝ) {s B M r0 : ℝ}
    (hA0 : ∀ i j, 0 ≤ (Q + B • (1 : Matrix n n ℝ)) i j)
    (hAM : ∀ i j, (Q + B • (1 : Matrix n n ℝ)) i j ≤ M) (hM : 0 ≤ M)
    (hrow : ∀ i, ∑ j, Q i j = -s) (v : n → ℝ) (hv : ∑ i : n, v i = 1)
    {t : ℝ} (ht : 0 ≤ t) :
    phaseKernelGen Q v (fun _ => r0) t = r0 * Real.exp (-s * t) := by
  unfold phaseKernelGen
  have hE : ∀ i : n,
      (∑ j : n, (NormedSpace.exp (t • Q)) i j * r0)
        = r0 * Real.exp (-s * t) := by
    intro i
    rw [← Finset.sum_mul, sum_row_exp_eq_exp_of_row_sum_neg Q hA0 hAM hM hrow ht i]
    ring
  have hinner : ∀ i : n,
      (∑ j : n, v i * (NormedSpace.exp (t • Q)) i j * (fun _ => r0) j)
        = v i * (r0 * Real.exp (-s * t)) := by
    intro i
    have hpull : (∑ j : n, v i * (NormedSpace.exp (t • Q)) i j * r0)
        = v i * ∑ j : n, (NormedSpace.exp (t • Q)) i j * r0 := by
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro j _
      ring
    rw [hpull, hE i]
  simp_rw [hinner]
  rw [← Finset.sum_mul, hv, one_mul]

end BlindL3
