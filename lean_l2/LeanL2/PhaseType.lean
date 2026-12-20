module

public import LeanL2.CTMCIntegral

/-!
# L3: phase-type mixture kernels and time-reversal kernel involution

This file adds the next continuous-time semi-Markov layer:

* `phaseKernel2`: a two-component exponential phase-type waiting-time density
  `w1 exp(lam1 t) + w2 exp(lam2 t)` (the diagonalizable two-state block form);
* `phaseKernel2_nonneg`, `integrableOn_phaseKernel2`, `integral_phaseKernel2`,
  `phaseKernel2_integral_normalized`: positivity, integrability and exact
  normalisation condition `w1/(-lam1) + w2/(-lam2) = 1`;
* `revKernel ρ rev ψ`: the semi-Markov time-reversed kernel
  `(ρ (rev f) / ρ (rev e)) ψ (rev f) (rev e) t`;
* `revKernel_involutive`: time reversal is an involution on kernels;
* canonical hidden-block algebra for the blind-cycle model: `canonicalQD`
  (the 2×2 sub-generator of block `D={3,4}`), `canonicalEntryA`,
  `canonicalExitA`, `canonicalExitB`, and the row-balance identity showing
  its exits are exactly `A` and `B`.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedFintypeInType false
set_option linter.unusedDecidableInType false
set_option linter.unusedSimpArgs false
set_option linter.unusedVariables false
set_option linter.style.header false

@[expose] public section

open scoped BigOperators
open MeasureTheory

namespace BlindL3

/-- Two-component exponential (phase-type) waiting-time kernel. -/
noncomputable def phaseKernel2 (lam1 lam2 w1 w2 : ℝ) (t : ℝ) : ℝ :=
  w1 * Real.exp (lam1 * t) + w2 * Real.exp (lam2 * t)

lemma phaseKernel2_nonneg {lam1 lam2 w1 w2 : ℝ}
    (hw1 : 0 ≤ w1) (hw2 : 0 ≤ w2) (t : ℝ) :
    0 ≤ phaseKernel2 lam1 lam2 w1 w2 t := by
  unfold phaseKernel2
  exact add_nonneg (mul_nonneg hw1 (Real.exp_pos _).le)
    (mul_nonneg hw2 (Real.exp_pos _).le)

lemma integrableOn_exp_mul_Ioi_zero {lam : ℝ} (h : lam < 0) :
    IntegrableOn (fun t : ℝ => Real.exp (lam * t)) (Set.Ioi 0) :=
  integrableOn_exp_mul_Ioi h 0

lemma integral_exp_mul_Ioi_zero {lam : ℝ} (h : lam < 0) :
    ∫ t in Set.Ioi (0 : ℝ), Real.exp (lam * t) = -1 / lam := by
  simpa using integral_exp_mul_Ioi h 0

lemma integrableOn_phaseKernel2 {lam1 lam2 w1 w2 : ℝ}
    (h1 : lam1 < 0) (h2 : lam2 < 0) :
    IntegrableOn (fun t : ℝ => phaseKernel2 lam1 lam2 w1 w2 t) (Set.Ioi 0) := by
  have hi1 : IntegrableOn (fun t : ℝ => w1 * Real.exp (lam1 * t)) (Set.Ioi 0) :=
    MeasureTheory.Integrable.const_mul
      (μ := volume.restrict (Set.Ioi (0 : ℝ))) (integrableOn_exp_mul_Ioi_zero h1) w1
  have hi2 : IntegrableOn (fun t : ℝ => w2 * Real.exp (lam2 * t)) (Set.Ioi 0) :=
    MeasureTheory.Integrable.const_mul
      (μ := volume.restrict (Set.Ioi (0 : ℝ))) (integrableOn_exp_mul_Ioi_zero h2) w2
  have hsum : IntegrableOn
      (fun t : ℝ => w1 * Real.exp (lam1 * t) + w2 * Real.exp (lam2 * t)) (Set.Ioi 0) := by
    exact Integrable.add hi1 hi2
  refine hsum.congr_fun ?_ measurableSet_Ioi
  intro t ht
  rfl

lemma integral_phaseKernel2 {lam1 lam2 w1 w2 : ℝ}
    (h1 : lam1 < 0) (h2 : lam2 < 0) :
    ∫ t in Set.Ioi (0 : ℝ), phaseKernel2 lam1 lam2 w1 w2 t
      = w1 / (-lam1) + w2 / (-lam2) := by
  have hi1 : IntegrableOn (fun t : ℝ => w1 * Real.exp (lam1 * t)) (Set.Ioi 0) :=
    MeasureTheory.Integrable.const_mul
      (μ := volume.restrict (Set.Ioi (0 : ℝ))) (integrableOn_exp_mul_Ioi_zero h1) w1
  have hi2 : IntegrableOn (fun t : ℝ => w2 * Real.exp (lam2 * t)) (Set.Ioi 0) :=
    MeasureTheory.Integrable.const_mul
      (μ := volume.restrict (Set.Ioi (0 : ℝ))) (integrableOn_exp_mul_Ioi_zero h2) w2
  have hfun : (fun t : ℝ => phaseKernel2 lam1 lam2 w1 w2 t)
      = (fun t : ℝ => w1 * Real.exp (lam1 * t) + w2 * Real.exp (lam2 * t)) := rfl
  rw [hfun, MeasureTheory.integral_add hi1 hi2]
  rw [MeasureTheory.integral_const_mul, MeasureTheory.integral_const_mul]
  rw [integral_exp_mul_Ioi_zero h1, integral_exp_mul_Ioi_zero h2]
  field_simp [h1.ne, h2.ne]

/-- Bilinear form `v exp(diagonal μ) r` on `Fin 2` in terms of `Real.exp`. -/
lemma diagonal_exp_bilinear (v r μ : Fin 2 → ℝ) :
    (∑ i : Fin 2, ∑ j : Fin 2,
        v i * (NormedSpace.exp (Matrix.diagonal μ)) i j * r j)
      = v 0 * r 0 * Real.exp (μ 0) + v 1 * r 1 * Real.exp (μ 1) := by
  rw [Matrix.exp_diagonal]
  simp [Fin.sum_univ_two, Matrix.diagonal_apply, ← Real.exp_eq_exp_ℝ]
  ring

/-- `phaseKernel2` is exactly the diagonal two-state phase-type kernel
`v exp(Q t) r` with `Q = diagonal(λ1, λ2)`, entries `v = (v0,v1)`,
`r = (r0,r1)` and weights `w_i = v_i r_i`. -/
lemma diagonal_phaseType_kernel (v r : Fin 2 → ℝ) (lam1 lam2 : ℝ) (t : ℝ) :
    (∑ i : Fin 2, ∑ j : Fin 2,
        v i * (NormedSpace.exp (Matrix.diagonal
          (fun k : Fin 2 => if k = 0 then lam1 * t else lam2 * t))) i j * r j)
      = phaseKernel2 lam1 lam2 (v 0 * r 0) (v 1 * r 1) t := by
  rw [diagonal_exp_bilinear]
  unfold phaseKernel2
  simp

/-- Normalised two-component phase-type density (integral equals 1). -/
lemma phaseKernel2_integral_normalized {lam1 lam2 w1 w2 : ℝ}
    (h1 : lam1 < 0) (h2 : lam2 < 0)
    (hnorm : w1 / (-lam1) + w2 / (-lam2) = 1) :
    ∫ t in Set.Ioi (0 : ℝ), phaseKernel2 lam1 lam2 w1 w2 t = 1 := by
  rw [integral_phaseKernel2 h1 h2, hnorm]

/-- Time-reversed semi-Markov kernel on a finite edge space with involution
`rev` and positive stationary edge weights `ρ`. -/
noncomputable def revKernel {E : Type*} (ρ : E → ℝ) (rev : E → E) (ψ : E → E → ℝ → ℝ)
    (e f : E) (t : ℝ) : ℝ :=
  (ρ (rev f) / ρ (rev e)) * ψ (rev f) (rev e) t

/-- Time reversal twice returns the original kernel: the second application
uses the reversed stationary weights `ρR e = ρ (rev e)`. -/
lemma revKernel_involutive {E : Type*} (ρ : E → ℝ) (rev : E → E)
    (hrev : ∀ e, rev (rev e) = e) (hρ : ∀ e, ρ e ≠ 0)
    (ψ : E → E → ℝ → ℝ) (e f : E) (t : ℝ) :
    revKernel (fun e => ρ (rev e)) rev (revKernel ρ rev ψ) e f t = ψ e f t := by
  unfold revKernel
  simp only [hrev]
  field_simp [hρ (rev f), hρ (rev e), hρ f, hρ e]

/-- The involution `rev` as an equivalence (when `rev (rev e) = e`). -/
def revEquiv {E : Type*} (rev : E → E) (hrev : ∀ e, rev (rev e) = e) : E ≃ E where
  toFun := rev
  invFun := rev
  left_inv := hrev
  right_inv := hrev

lemma integral_revKernel {E : Type*} (ρ : E → ℝ) (rev : E → E)
    (ψ : E → E → ℝ → ℝ) (e f : E) :
    ∫ t in Set.Ioi (0 : ℝ), revKernel ρ rev ψ e f t
      = (ρ (rev f) / ρ (rev e)) * ∫ t in Set.Ioi (0 : ℝ), ψ (rev f) (rev e) t := by
  unfold revKernel
  exact MeasureTheory.integral_const_mul _ _

/-- If `ρ` is stationary for the embedded chain `P[e,f] = ∫ ψ_{e,f}`,
then the time-reversed semi-Markov kernel `revKernel` is row-stochastic. -/
lemma revKernel_row_stochastic {E : Type*} [Fintype E]
    (ρ : E → ℝ) (rev : E → E) (hrev : ∀ e, rev (rev e) = e)
    (hρ : ∀ e, 0 < ρ e) (ψ : E → E → ℝ → ℝ)
    (hstat : ∀ f, ∑ e : E, ρ e * (∫ t in Set.Ioi (0 : ℝ), ψ e f t) = ρ f)
    (e : E) :
    ∑ f : E, ∫ t in Set.Ioi (0 : ℝ), revKernel ρ rev ψ e f t = 1 := by
  have hterm : ∀ f : E,
      ∫ t in Set.Ioi (0 : ℝ), revKernel ρ rev ψ e f t
        = (ρ (rev f) / ρ (rev e)) * (∫ t in Set.Ioi (0 : ℝ), ψ (rev f) (rev e) t) :=
    fun f => integral_revKernel ρ rev ψ e f
  simp_rw [hterm]
  -- reindex the sum by the involution `rev`
  have hreindex :
      (∑ f : E, (ρ (rev f) / ρ (rev e)) * (∫ t in Set.Ioi (0 : ℝ),
          ψ (rev f) (rev e) t))
      = (∑ f : E, ρ (rev f) * (∫ t in Set.Ioi (0 : ℝ), ψ (rev f) (rev e) t))
          / ρ (rev e) := by
    rw [Finset.sum_div]
    apply Finset.sum_congr rfl
    intro f _
    ring
  rw [hreindex]
  have hsum_rev : (∑ f : E, ρ (rev f) * (∫ t in Set.Ioi (0 : ℝ), ψ (rev f) (rev e) t))
      = ∑ g : E, ρ g * (∫ t in Set.Ioi (0 : ℝ), ψ g (rev e) t) := by
    exact Fintype.sum_equiv (revEquiv rev hrev)
      (fun f : E => ρ (rev f) * (∫ t in Set.Ioi (0 : ℝ), ψ (rev f) (rev e) t))
      (fun g : E => ρ g * (∫ t in Set.Ioi (0 : ℝ), ψ g (rev e) t))
      (by intro f; rfl)
  rw [hsum_rev, hstat (rev e)]
  exact div_self (hρ (rev e)).ne'

/-! ### Canonical hidden block `D = {3,4}` -/

/-- The 2×2 sub-generator of block `D={3,4}` in the blind-cycle model.
Indices `0,1` represent hidden states `3,4`. -/
noncomputable def canonicalQD (a b c d rho : ℝ) (i j : Fin 2) : ℝ :=
  if i = 0 ∧ j = 0 then -(c + rho * b)
  else if i = 0 ∧ j = 1 then c
  else if i = 1 ∧ j = 0 then rho * c
  else -(rho * c + rho * a + d)

/-- Entry vector into `D` from block `A={1}` (states `[3,4]`):
`(b, a)/(a+b)`. -/
noncomputable def canonicalEntryA (a b : ℝ) (j : Fin 2) : ℝ :=
  if j = 0 then b / (a + b) else a / (a + b)

/-- Exit-rate vector from `D` to `A={1}` (states `[3,4]`): `(ρ b, ρ a)`. -/
noncomputable def canonicalExitA (a b rho : ℝ) (i : Fin 2) : ℝ :=
  if i = 0 then rho * b else rho * a

/-- Exit-rate vector from `D` to `B={0}` (states `[3,4]`): `(0, d)`. -/
noncomputable def canonicalExitB (d : ℝ) (i : Fin 2) : ℝ :=
  if i = 0 then 0 else d

lemma canonicalEntryA_sum {a b : ℝ} (hab : a + b ≠ 0) :
    canonicalEntryA a b 0 + canonicalEntryA a b 1 = 1 := by
  unfold canonicalEntryA
  simp
  field_simp [hab]
  ring

lemma canonicalEntryA_nonneg {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (j : Fin 2) :
    0 ≤ canonicalEntryA a b j := by
  fin_cases j <;> unfold canonicalEntryA <;> simp <;>
    positivity

lemma canonicalQD_offdiag_nonneg {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    canonicalQD a b c d rho 0 1 = c ∧
    canonicalQD a b c d rho 1 0 = rho * c ∧
    0 ≤ canonicalQD a b c d rho 0 1 ∧
    0 ≤ canonicalQD a b c d rho 1 0 := by
  simp [canonicalQD]
  exact ⟨le_of_lt hc, mul_pos hrho hc |>.le⟩

/-- Row-balance identity for block `D`: each row sum of the sub-generator
equals minus the total exit rate to `A` and `B`. -/
lemma canonicalQD_row_balance {a b c d rho : ℝ} (i : Fin 2) :
    canonicalQD a b c d rho i 0 + canonicalQD a b c d rho i 1
      = -(canonicalExitA a b rho i + canonicalExitB d i) := by
  fin_cases i <;> simp [canonicalQD, canonicalExitA, canonicalExitB] <;> ring

lemma canonicalQD_exit_balance (a b c d rho : ℝ) (i : Fin 2) :
    canonicalExitA a b rho i + canonicalExitB d i
      = -(canonicalQD a b c d rho i 0 + canonicalQD a b c d rho i 1) := by
  rw [canonicalQD_row_balance i]
  ring

end BlindL3
