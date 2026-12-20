module

public import LeanL2.SemiMarkovHidden

/-!
# Project A: embedded jump-chain dissipation and timing decomposition

For a finite directed-edge set `E` with time-reversal involution `rev`, a
stationary embedded edge chain `P` with positive stationary weights `ρ` and
mean waiting time `m`, define the jump-chain (topological) entropy-production
rate

  `edgeChainRate ρ rev P m
     = m⁻¹ * ∑ e, ρ e * ∑ f, P e f *
         log (P e f / ((ρ (rev f) / ρ (rev e)) * P (rev f) (rev e)))`.

This file proves:

* `revTransition_row_sum`: the time-reversed transition kernel has unit row
  sums when `ρ` is stationary for `P`;
* `edgeChainKL_nonneg` and `edgeChainRate_nonneg`: the embedded jump-chain
  contribution to the observed relative-entropy rate is nonnegative;
* `edgeChainKL_eq_zero_of_detailed_balance` and
  `edgeChainRate_eq_zero_of_detailed_balance`: it vanishes when the embedded
  edge chain is reversible under the edge involution.

Together with the paper's exact decomposition
`R_obs = R_edge + R_time` this gives the first layer of the hierarchy
`0 ≤ R_edge ≤ R_obs ≤ σ_hidden`.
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

variable {E : Type*} [Fintype E]

/-- Time-reversed transition probability of the embedded edge chain. -/
noncomputable def revTransition (ρ : E → ℝ) (rev : E → E) (P : E → E → ℝ)
    (e f : E) : ℝ :=
  (ρ (rev f) / ρ (rev e)) * P (rev f) (rev e)

/-- One-row KL divergence of the embedded edge chain against its
time-reversed transition row. -/
noncomputable def edgeChainKL (ρ : E → ℝ) (rev : E → E) (P : E → E → ℝ)
    (e : E) : ℝ :=
  ∑ f : E, P e f * Real.log (P e f / revTransition ρ rev P e f)

/-- Embedded jump-chain relative-entropy rate per unit time (for mean waiting
time `m`). -/
noncomputable def edgeChainRate (ρ : E → ℝ) (rev : E → E) (P : E → E → ℝ)
    (m : ℝ) : ℝ :=
  m⁻¹ * ∑ e : E, ρ e * edgeChainKL ρ rev P e

/-- The involution `rev` as an equivalence (when `rev (rev e) = e`). -/
private def revInvEquiv (rev : E → E) (hrev : ∀ e, rev (rev e) = e) : E ≃ E where
  toFun := rev
  invFun := rev
  left_inv := hrev
  right_inv := hrev

/-- If `ρ` is stationary for `P`, the time-reversed transition kernel
`revTransition` has unit row sums. -/
lemma revTransition_row_sum (ρ : E → ℝ) (rev : E → E) (P : E → E → ℝ)
    (hrev : ∀ e, rev (rev e) = e) (hρ : ∀ e, 0 < ρ e)
    (hstat : ∀ f, ∑ e : E, ρ e * P e f = ρ f) (e : E) :
    ∑ f : E, revTransition ρ rev P e f = 1 := by
  unfold revTransition
  have hfactor :
      (∑ f : E, (ρ (rev f) / ρ (rev e)) * P (rev f) (rev e))
        = (∑ f : E, ρ (rev f) * P (rev f) (rev e)) / ρ (rev e) := by
    rw [Finset.sum_div]
    apply Finset.sum_congr rfl
    intro f _
    ring
  rw [hfactor]
  have hreindex :
      (∑ f : E, ρ (rev f) * P (rev f) (rev e))
        = ∑ g : E, ρ g * P g (rev e) := by
    exact Fintype.sum_equiv (revInvEquiv rev hrev)
      (fun f : E => ρ (rev f) * P (rev f) (rev e))
      (fun g : E => ρ g * P g (rev e))
      (by intro f; rfl)
  rw [hreindex, hstat (rev e)]
  exact div_self (hρ (rev e)).ne'

/-- Embedded jump-chain KL divergence against the time-reversed chain is
nonnegative. Supports can be sparse provided forward support is contained in
the reversed support. -/
lemma edgeChainKL_nonneg (ρ : E → ℝ) (rev : E → E) (P : E → E → ℝ)
    (hrev : ∀ e, rev (rev e) = e) (hρ : ∀ e, 0 < ρ e)
    (hP : ∀ e f, 0 ≤ P e f)
    (hrow : ∀ e, ∑ f : E, P e f = 1)
    (hstat : ∀ f, ∑ e : E, ρ e * P e f = ρ f)
    (hsupp : ∀ e f, P e f ≠ 0 → 0 < P (rev f) (rev e))
    (e : E) :
    0 ≤ edgeChainKL ρ rev P e := by
  have hPR_nonneg : ∀ f : E, 0 ≤ revTransition ρ rev P e f := by
    intro f
    unfold revTransition
    exact mul_nonneg (div_nonneg (hρ (rev f)).le (hρ (rev e)).le) (hP (rev f) (rev e))
  have hPR_pos : ∀ f : E, P e f ≠ 0 → 0 < revTransition ρ rev P e f := by
    intro f hf
    unfold revTransition
    exact mul_pos (div_pos (hρ (rev f)) (hρ (rev e))) (hsupp e f hf)
  have hsum : ∑ f : E, P e f = ∑ f : E, revTransition ρ rev P e f := by
    rw [hrow e, revTransition_row_sum ρ rev P hrev hρ hstat e]
  have hKL := BlindL2.klDiv_nonneg_support (fun f : E => P e f)
    (fun f : E => revTransition ρ rev P e f) (hP e) hPR_nonneg hPR_pos hsum
  simpa [edgeChainKL, BlindL2.klDiv] using hKL

/-- The embedded jump-chain relative-entropy rate is nonnegative. -/
lemma edgeChainRate_nonneg (ρ : E → ℝ) (rev : E → E) (P : E → E → ℝ) (m : ℝ)
    (hrev : ∀ e, rev (rev e) = e) (hρ : ∀ e, 0 < ρ e)
    (hP : ∀ e f, 0 ≤ P e f)
    (hrow : ∀ e, ∑ f : E, P e f = 1)
    (hstat : ∀ f, ∑ e : E, ρ e * P e f = ρ f)
    (hsupp : ∀ e f, P e f ≠ 0 → 0 < P (rev f) (rev e))
    (hm : 0 < m) :
    0 ≤ edgeChainRate ρ rev P m := by
  unfold edgeChainRate
  apply mul_nonneg (inv_nonneg.mpr hm.le)
  apply Finset.sum_nonneg
  intro e _
  exact mul_nonneg (hρ e).le (edgeChainKL_nonneg ρ rev P hrev hρ hP hrow hstat hsupp e)

/-- If the embedded edge chain is reversible under the edge involution
(`P^R = P`), every row KL divergence vanishes. -/
lemma edgeChainKL_eq_zero_of_detailed_balance (ρ : E → ℝ) (rev : E → E)
    (P : E → E → ℝ) (hρ : ∀ e, ρ e ≠ 0)
    (hdb : ∀ e f, ρ (rev e) * P e f = ρ (rev f) * P (rev f) (rev e))
    (e : E) :
    edgeChainKL ρ rev P e = 0 := by
  unfold edgeChainKL
  have hrev_eq : ∀ f : E, revTransition ρ rev P e f = P e f := by
    intro f
    unfold revTransition
    have hρe : ρ (rev e) ≠ 0 := hρ (rev e)
    have h := hdb e f
    apply (mul_left_cancel₀ hρe)
    calc
      ρ (rev e) * ((ρ (rev f) / ρ (rev e)) * P (rev f) (rev e))
          = ρ (rev f) * P (rev f) (rev e) := by
            field_simp [hρe]
      _ = ρ (rev e) * P e f := h.symm
  apply Finset.sum_eq_zero
  intro f _
  rw [hrev_eq f]
  by_cases hpf : P e f = 0
  · simp [hpf]
  · rw [div_self hpf, Real.log_one, mul_zero]

/-- Reversible embedded edge chain gives zero jump-chain relative-entropy
rate. -/
lemma edgeChainRate_eq_zero_of_detailed_balance (ρ : E → ℝ) (rev : E → E)
    (P : E → E → ℝ) (m : ℝ) (hρ : ∀ e, ρ e ≠ 0)
    (hdb : ∀ e f, ρ (rev e) * P e f = ρ (rev f) * P (rev f) (rev e)) :
    edgeChainRate ρ rev P m = 0 := by
  unfold edgeChainRate
  have hzero : ∀ e : E, edgeChainKL ρ rev P e = 0 :=
    fun e => edgeChainKL_eq_zero_of_detailed_balance ρ rev P hρ hdb e
  simp [hzero]

end BlindL3
