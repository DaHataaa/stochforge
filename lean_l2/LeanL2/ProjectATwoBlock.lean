module

public import LeanL2.SemiMarkovHidden

/-!
# Project A: two-edge (two-block) shielding theorem in the abstract semi-Markov layer

If there are only two directed edges, reversal swaps them, the two edge weights
are equal, and self-transitions have zero kernel, then the reversed kernel
coincides with the forward kernel on every compatible transition. Hence every
edge KL integral vanishes and `R_obs = 0` identically, independently of the
waiting-time laws. This is the abstract algebraic core of Proposition A6
(two-block shielding of hidden dissipation).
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
open MeasureTheory

namespace BlindL3

/-- For a two-edge semi-Markov model with equal stationary weights `ρ false = ρ true`,
reversal swapping `false ↔ true`, and zero diagonal kernels, every edge KL
integral is zero. -/
lemma edgeKLIntegral_two_eq_zero
    (ρ : Bool → ℝ) (rev : Bool → Bool) (ψ : Bool → Bool → ℝ → ℝ)
    (hrev0 : rev false = true) (hrev1 : rev true = false)
    (hρ : ρ false = ρ true) (hρne : ∀ e, ρ e ≠ 0)
    (hψ00 : ∀ t, ψ false false t = 0)
    (hψ11 : ∀ t, ψ true true t = 0)
    (e f : Bool) :
    edgeKLIntegral ρ rev ψ e f = 0 := by
  unfold edgeKLIntegral
  cases e <;> cases f
  · -- false, false
    have hzero : ∀ t, ψ false false t = 0 := hψ00
    simp [hzero]
  · -- false, true
    have hrevK : ∀ t, revKernel ρ rev ψ false true t = ψ false true t := by
      intro t
      unfold revKernel
      rw [hrev0, hrev1, hρ, div_self (hρne true), one_mul]
    have hcongr : ∀ t : ℝ,
        ψ false true t * Real.log (ψ false true t / revKernel ρ rev ψ false true t)
          = 0 := by
      intro t
      rw [hrevK t]
      by_cases h : ψ false true t = 0
      · simp [h]
      · rw [div_self h, Real.log_one, mul_zero]
    simp [hcongr]
  · -- true, false
    have hrevK : ∀ t, revKernel ρ rev ψ true false t = ψ true false t := by
      intro t
      unfold revKernel
      rw [hrev0, hrev1]
      have hρ' : ρ true = ρ false := hρ.symm
      rw [hρ', div_self (hρne false), one_mul]
    have hcongr : ∀ t : ℝ,
        ψ true false t * Real.log (ψ true false t / revKernel ρ rev ψ true false t)
          = 0 := by
      intro t
      rw [hrevK t]
      by_cases h : ψ true false t = 0
      · simp [h]
      · rw [div_self h, Real.log_one, mul_zero]
    simp [hcongr]
  · -- true, true
    have hzero : ∀ t, ψ true true t = 0 := hψ11
    simp [hzero]

/-- Two-edge semi-Markov observed relative-entropy rate vanishes identically
under the two-block shielding hypotheses. -/
lemma semiMarkovRateObs_two_eq_zero
    (ρ : Bool → ℝ) (rev : Bool → Bool) (ψ : Bool → Bool → ℝ → ℝ)
    (hrev0 : rev false = true) (hrev1 : rev true = false)
    (hρ : ρ false = ρ true) (hρne : ∀ e, ρ e ≠ 0)
    (hψ00 : ∀ t, ψ false false t = 0)
    (hψ11 : ∀ t, ψ true true t = 0) :
    semiMarkovRateObs ρ rev ψ = 0 := by
  have hKL : ∀ e f : Bool, edgeKLIntegral ρ rev ψ e f = 0 :=
    edgeKLIntegral_two_eq_zero ρ rev ψ hrev0 hrev1 hρ hρne hψ00 hψ11
  rw [semiMarkovRateObs_eq]
  simp [hKL]

end BlindL3
