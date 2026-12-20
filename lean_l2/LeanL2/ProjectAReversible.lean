module

public import LeanL2.SemiMarkovHidden

/-!
# Project A: reversible semi-Markov laws have zero observed rate

If a stationary semi-Markov law on finite directed edges is reversible in the
strong sense that its reversed kernel coincides with the forward kernel at
every time,
`revKernel ρ rev ψ e f t = ψ e f t`,
then every edge KL integrand vanishes and `semiMarkovRateObs ρ rev ψ = 0`,
independently of positivity assumptions. This generalises the two-edge
shielding core and gives an abstract equality case for `kappa = 0`.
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

variable {E : Type*} [Fintype E] [DecidableEq E]

/-- If the reversed kernel agrees with the forward kernel pointwise, every
edge KL integral vanishes. -/
lemma edgeKLIntegral_eq_zero_of_revKernel_eq
    (ρ : E → ℝ) (rev : E → E) (ψ : E → E → ℝ → ℝ)
    (hrev : ∀ e f t, revKernel ρ rev ψ e f t = ψ e f t) (e f : E) :
    edgeKLIntegral ρ rev ψ e f = 0 := by
  unfold edgeKLIntegral
  have hzero : ∀ t : ℝ,
      ψ e f t * Real.log (ψ e f t / revKernel ρ rev ψ e f t) = 0 := by
    intro t
    rw [hrev e f t]
    by_cases hψ : ψ e f t = 0
    · simp [hψ]
    · rw [div_self hψ, Real.log_one, mul_zero]
  simp [hzero]

/-- Reversible semi-Markov laws have zero observed relative-entropy rate. -/
lemma semiMarkovRateObs_eq_zero_of_revKernel_eq
    (ρ : E → ℝ) (rev : E → E) (ψ : E → E → ℝ → ℝ)
    (hrev : ∀ e f t, revKernel ρ rev ψ e f t = ψ e f t) :
    semiMarkovRateObs ρ rev ψ = 0 := by
  have hKL : ∀ e f : E, edgeKLIntegral ρ rev ψ e f = 0 :=
    edgeKLIntegral_eq_zero_of_revKernel_eq ρ rev ψ hrev
  rw [semiMarkovRateObs_eq]
  simp [hKL]

end BlindL3
