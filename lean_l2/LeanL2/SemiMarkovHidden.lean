module

public import LeanL2.PhaseType

/-!
# L3: abstract hidden semi-Markov relative-entropy rate and path reversal

For a finite set of directed observed edges `E` with time-reversal involution
`rev : E → E`, forward waiting-time/next-edge kernels `ψ : E → E → ℝ → ℝ` and
stationary edge weights `ρ : E → ℝ` at jump epochs, we define the exact
semi-Markov observed-path relative-entropy rate

  `semiMarkovRateObs ρ rev ψ
     = (meanJumpTime ρ ψ)⁻¹ *
         ∑ e, ρ e * ∑ f, ∫_{t>0} ψ e f t *
           log (ψ e f t / revKernel ρ rev ψ e f t) dt`,

where `revKernel ρ rev ψ e f t = (ρ (rev f) / ρ (rev e)) * ψ (rev f) (rev e) t`
and `meanJumpTime ρ ψ = ∑ e, ρ e * ∫_{t>0} t * ∑ f, ψ e f t dt`.

This is the exact Markov-renewal formula of Theorem 1 of the article,
formalised at the level of finite edge states and Lebesgue integrals.

The file also proves the exact finite-path reversal identity for stationary
semi-Markov processes: the path weight of the time-reversed edge/time sequence
under the reversed semi-Markov law `(ρ^R, ψ^R)` equals the original path
weight under `(ρ, ψ)`:

  `edgePathWeight (ρ ∘ rev) (revKernel ρ rev ψ) (revPath e) (revTimes τ)
      = edgePathWeight ρ ψ e τ`.

Together with `revKernel_row_stochastic` and `revKernel_involutive` from
`PhaseType.lean`, this gives the abstract semi-Markov reversal layer behind
Theorem 1.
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

variable {E : Type*} [Fintype E] [DecidableEq E]

/-- Embedded transition kernel on directed observed edges:
`edgeP ψ e f = ∫_{t>0} ψ e f t`. -/
noncomputable def edgeP (ψ : E → E → ℝ → ℝ) (e f : E) : ℝ :=
  ∫ t in Set.Ioi (0 : ℝ), ψ e f t

/-- Mean waiting time spent in edge state `e` before the next observed jump:
`edgeMean ψ e = ∫_{t>0} t * ∑_f ψ e f t dt`. -/
noncomputable def edgeMean (ψ : E → E → ℝ → ℝ) (e : E) : ℝ :=
  ∫ t in Set.Ioi (0 : ℝ), t * (∑ f : E, ψ e f t)

/-- Mean time per observed jump in stationarity:
`meanJumpTime ρ ψ = ∑_e ρ_e * edgeMean ψ e`. -/
noncomputable def meanJumpTime (ρ : E → ℝ) (ψ : E → E → ℝ → ℝ) : ℝ :=
  ∑ e : E, ρ e * edgeMean ψ e

/-- Exact observed-path relative-entropy rate of a stationary hidden
semi-Markov model on directed edges. -/
noncomputable def semiMarkovRateObs (ρ : E → ℝ) (rev : E → E) (ψ : E → E → ℝ → ℝ) : ℝ :=
  (meanJumpTime ρ ψ)⁻¹ *
    ∑ e : E, ρ e * ∑ f : E,
      ∫ t in Set.Ioi (0 : ℝ),
        ψ e f t * Real.log (ψ e f t / revKernel ρ rev ψ e f t)

/-- Transition probability matrix of the reversed embedded chain at a single
time `t`: the kernel `revKernel`.  (Its `t`-dependence is kept explicit for
path weights.) -/
lemma revKernel_nonneg {ρ : E → ℝ} {rev : E → E} {ψ : E → E → ℝ → ℝ}
    (hρ : ∀ e, 0 ≤ ρ e) (hψ : ∀ e f t, 0 ≤ ψ e f t) (e f : E) (t : ℝ) :
    0 ≤ revKernel ρ rev ψ e f t := by
  unfold revKernel
  exact mul_nonneg (div_nonneg (hρ _) (hρ _)) (hψ _ _ _)

/-- Nonnegative log-ratio integrand of a single transition `e → f`. -/
noncomputable def edgeKLIntegral (ρ : E → ℝ) (rev : E → E) (ψ : E → E → ℝ → ℝ)
    (e f : E) : ℝ :=
  ∫ t in Set.Ioi (0 : ℝ),
    ψ e f t * Real.log (ψ e f t / revKernel ρ rev ψ e f t)

/-- The semi-Markov rate is the mean-time-normalised weighted sum of the
edge KL integrals. -/
lemma semiMarkovRateObs_eq (ρ : E → ℝ) (rev : E → E) (ψ : E → E → ℝ → ℝ) :
    semiMarkovRateObs ρ rev ψ
      = (meanJumpTime ρ ψ)⁻¹ *
          ∑ e : E, ρ e * ∑ f : E, edgeKLIntegral ρ rev ψ e f := rfl

/-! ### Finite-path reversal identity -/

/-- Telescoping product in a field:
`∏_{i<n} f i / f (i+1) = f 0 / f n`. -/
lemma prod_range_div_field {K : Type*} [Field K] (f : ℕ → K) (n : ℕ)
    (hf : ∀ i, i ≤ n → f i ≠ 0) :
    (∏ i ∈ Finset.range n, f i / f (i + 1)) = f 0 / f n := by
  induction n with
  | zero => simp [hf 0 (Nat.le_refl 0)]
  | succ n ih =>
      rw [Finset.prod_range_succ]
      rw [ih (fun i hi => hf i (Nat.le_succ_of_le hi))]
      have h1 : f n ≠ 0 := hf n (Nat.le_succ n)
      have h2 : f (n + 1) ≠ 0 := hf (n + 1) (Nat.le_refl _)
      field_simp

/-- Weight of a finite edge path `e : Fin (N+1) → E` with waiting times
`τ : Fin N → ℝ` for a stationary semi-Markov process with edge weights `ρ`
and kernels `ψ`:
`ρ(e_0) * ∏_{k<N} ψ(e_k, e_{k+1}, τ_k)`. -/
noncomputable def edgePathWeight (ρ : E → ℝ) (ψ : E → E → ℝ → ℝ)
    {N : ℕ} (e : Fin (N + 1) → E) (τ : Fin N → ℝ) : ℝ :=
  ρ (e 0) * ∏ k : Fin N, ψ (e k.castSucc) (e k.succ) (τ k)

/-- Reversal of a finite edge path: `(revPath rev e)_j = rev (e_{N-j})`. -/
def revPath {E : Type*} (rev : E → E) {N : ℕ} (e : Fin (N + 1) → E) :
    Fin (N + 1) → E :=
  fun j => rev (e j.rev)

/-- Reversal of waiting times: `(revTimes τ)_j = τ_{N-1-j}`. -/
def revTimes {N : ℕ} (τ : Fin N → ℝ) : Fin N → ℝ :=
  fun j => τ j.rev

/-- **Exact finite-path reversal identity.**  For a stationary semi-Markov
law `(ρ, ψ)`, the weight of the reversed path under the reversed law
`(ρ^R_e = ρ_{e^R}, ψ^R = revKernel ρ rev ψ)` equals the original path weight. -/
lemma edgePathWeight_rev (ρ : E → ℝ) (rev : E → E)
    (hrev : ∀ e, rev (rev e) = e) (hρ : ∀ e, ρ e ≠ 0) (ψ : E → E → ℝ → ℝ)
    {N : ℕ} (e : Fin (N + 1) → E) (τ : Fin N → ℝ) :
    edgePathWeight (fun e => ρ (rev e)) (revKernel ρ rev ψ)
        (revPath rev e) (revTimes τ)
      = edgePathWeight ρ ψ e τ := by
  unfold edgePathWeight
  simp only [revPath, revTimes, Fin.rev_zero, hrev]
  have hterm : ∀ k : Fin N,
      revKernel ρ rev ψ (rev (e k.castSucc.rev)) (rev (e k.succ.rev)) (τ k.rev)
        = (ρ (e k.rev.castSucc) / ρ (e k.rev.succ)) *
            ψ (e k.rev.castSucc) (e k.rev.succ) (τ k.rev) := by
    intro k
    unfold revKernel
    simp only [Fin.rev_castSucc, Fin.rev_succ, hrev]
  simp_rw [hterm]
  rw [Finset.prod_mul_distrib]
  have hreindex : (∏ k : Fin N, ρ (e k.rev.castSucc) / ρ (e k.rev.succ))
      = ∏ k : Fin N, ρ (e k.castSucc) / ρ (e k.succ) := by
    symm
    refine Fintype.prod_equiv Fin.revPerm _ _ ?_
    intro k
    simp
  have hreindex2 : (∏ k : Fin N, ψ (e k.rev.castSucc) (e k.rev.succ) (τ k.rev))
      = ∏ k : Fin N, ψ (e k.castSucc) (e k.succ) (τ k) := by
    symm
    refine Fintype.prod_equiv Fin.revPerm _ _ ?_
    intro k
    simp
  rw [hreindex, hreindex2]
  have htel : (∏ k : Fin N, ρ (e k.castSucc) / ρ (e k.succ))
      = ρ (e 0) / ρ (e (Fin.last N)) := by
    let a : ℕ → ℝ := fun i => if h : i < N + 1 then ρ (e ⟨i, h⟩) else 0
    have h1 : (∏ k : Fin N, ρ (e k.castSucc) / ρ (e k.succ))
        = ∏ k : Fin N, a k.val / a (k.val + 1) := by
      apply Finset.prod_congr rfl
      intro k _
      have hkN : k.val < N := k.isLt
      have h1 : k.val < N + 1 := by omega
      have h2 : k.val + 1 < N + 1 := by omega
      simp only [a, dif_pos h1, dif_pos h2]
      have hcast : k.castSucc = (⟨k.val, h1⟩ : Fin (N + 1)) := rfl
      have hsucc : k.succ = (⟨k.val + 1, h2⟩ : Fin (N + 1)) := rfl
      rw [hcast, hsucc]
    rw [h1, Fin.prod_univ_eq_prod_range (fun i => a i / a (i + 1)) N]
    rw [prod_range_div_field a N]
    · have ha0 : a 0 = ρ (e 0) := by
        have h : 0 < N + 1 := Nat.zero_lt_succ N
        simp only [a, dif_pos h]
        congr 1
      have haN : a N = ρ (e (Fin.last N)) := by
        have h : N < N + 1 := Nat.lt_succ_self N
        simp only [a, dif_pos h]
        congr 1
      rw [ha0, haN]
    · intro i hi
      have h : i < N + 1 := by omega
      simp only [a, dif_pos h]
      exact hρ _
  rw [htel]
  have hlast : ρ (e (Fin.last N)) ≠ 0 := hρ _
  field_simp [hlast, hρ (e 0)]

end BlindL3
