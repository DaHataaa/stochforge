module

public import LeanL2.HMMStep

/-!
# L3: continuous-time Markov chains, uniformization and entropy production

We start the continuous-time layer (`BlindL3`) by formalising the
Poisson/uniformization bridge between a finite-state CTMC generator `W` and its
discrete-time skeleton `P = I + W / λ`:

* `reverseW π W`: time-reversed generator (with diagonal `W i i`);
* `uniformP W λ`: skeleton stochastic matrix;
* `uniformP_row_sum`, `uniformP_nonneg`, `uniformP_stationary`;
* `reverseP_uniformP`: time reversal commutes with uniformization;
* `sigmaCTMC_uniform`: `sigmaCTMC π W = λ * sigmaDTMC π (uniformP W λ)`.

Thus the L2 finite-horizon observed-path KL theorem transfers to the
continuous-time entropy-production rate through uniformization.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedFintypeInType false
set_option linter.unusedDecidableInType false
set_option linter.unusedSimpArgs false

@[expose] public section

open scoped BigOperators
open Finset

namespace BlindL3

variable {S : Type*} [Fintype S] [DecidableEq S]

/-- Time-reversed generator with the same diagonal as `W`:
`reverseW π W i j = π j * W j i / π i` off the diagonal. -/
noncomputable def reverseW (π : S → ℝ) (W : S → S → ℝ) (i j : S) : ℝ :=
  if i = j then W i i else π j * W j i / π i

/-- Entropy production rate of a finite-state CTMC, summed over ordered pairs
(the diagonal contributes zero). -/
noncomputable def sigmaCTMC (π : S → ℝ) (W : S → S → ℝ) : ℝ :=
  ∑ i : S, ∑ j : S,
    if i = j then 0 else
      π i * W i j * Real.log (W i j / reverseW π W i j)

/-- Uniformized skeleton `P = I + W / λ`. -/
noncomputable def uniformP (W : S → S → ℝ) (lam : ℝ) (i j : S) : ℝ :=
  (if i = j then 1 else 0) + W i j / lam

lemma reverseW_self (π : S → ℝ) (W : S → S → ℝ) (i : S) :
    reverseW π W i i = W i i := by
  simp [reverseW]

lemma reverseW_offdiag (π : S → ℝ) (W : S → S → ℝ) {i j : S} (hij : i ≠ j) :
    reverseW π W i j = π j * W j i / π i := by
  simp [reverseW, hij]

lemma uniformP_apply (W : S → S → ℝ) (lam : ℝ) (i j : S) :
    uniformP W lam i j = (if i = j then 1 else 0) + W i j / lam := rfl

lemma uniformP_row_sum (W : S → S → ℝ) (lam : ℝ)
    (hrow : ∀ i, ∑ j, W i j = 0) (hlam : lam ≠ 0) (i : S) :
    ∑ j, uniformP W lam i j = 1 := by
  unfold uniformP
  rw [Finset.sum_add_distrib]
  have hdiag : (∑ j : S, if i = j then (1 : ℝ) else 0) = 1 := by
    simp
  rw [hdiag, ← Finset.sum_div, hrow i]
  simp

lemma uniformP_nonneg (W : S → S → ℝ) (lam : ℝ)
    (hlam : 0 < lam)
    (hoff : ∀ i j, i ≠ j → 0 ≤ W i j)
    (hdiag : ∀ i, -lam ≤ W i i) (i j : S) :
    0 ≤ uniformP W lam i j := by
  unfold uniformP
  by_cases hij : i = j
  · subst j
    simp only [if_true, zero_add]
    have h : (1 : ℝ) + W i i / lam = (lam + W i i) / lam := by field_simp
    rw [h]
    exact div_nonneg (by linarith [hdiag i]) hlam.le
  · simp only [hij, if_false, zero_add]
    exact div_nonneg (hoff i j hij) hlam.le

lemma uniformP_pos (W : S → S → ℝ) (lam : ℝ)
    (hlam : 0 < lam)
    (hoff : ∀ i j, i ≠ j → 0 < W i j)
    (hdiag : ∀ i, -lam < W i i) (i j : S) :
    0 < uniformP W lam i j := by
  unfold uniformP
  by_cases hij : i = j
  · subst j
    simp only [if_true, zero_add]
    have h : (1 : ℝ) + W i i / lam = (lam + W i i) / lam := by field_simp
    rw [h]
    exact div_pos (by linarith [hdiag i]) hlam
  · simp only [hij, if_false, zero_add]
    exact div_pos (hoff i j hij) hlam

lemma uniformP_stationary (π : S → ℝ) (W : S → S → ℝ) (lam : ℝ)
    (hrow : ∀ i, ∑ j, W i j = 0)
    (hlam : lam ≠ 0)
    (hstat : ∀ j, ∑ i, π i * W i j = 0) (j : S) :
    ∑ i, π i * uniformP W lam i j = π j := by
  unfold uniformP
  have hsplit : ∀ i : S,
      π i * ((if i = j then (1 : ℝ) else 0) + W i j / lam) =
        (if i = j then π i else 0) + (π i * W i j) / lam := by
    intro i
    split_ifs <;> ring
  simp_rw [hsplit]
  rw [Finset.sum_add_distrib]
  have hdiag : (∑ i : S, if i = j then π i else 0) = π j := by
    simp
  rw [hdiag, ← Finset.sum_div]
  have hzero : (∑ i : S, π i * W i j) = 0 := hstat j
  rw [hzero]
  simp

lemma reverseP_uniformP (π : S → ℝ) (W : S → S → ℝ) (lam : ℝ)
    (hπ : ∀ i, π i ≠ 0) (hlam : lam ≠ 0) (i j : S) :
    BlindL2.reverseP π (uniformP W lam) i j = uniformP (reverseW π W) lam i j := by
  by_cases hij : i = j
  · subst j
    unfold BlindL2.reverseP uniformP
    rw [reverseW_self]
    simp
    field_simp [hπ i]
  · unfold BlindL2.reverseP uniformP
    rw [reverseW_offdiag π W hij]
    have hji : j ≠ i := fun h => hij h.symm
    simp only [hij, hji, if_false, zero_add]
    field_simp [hπ i, hlam]

/-- **L3 uniformization identity**: the CTMC entropy production rate equals
`λ` times the entropy production rate of its DTMC skeleton `P = I + W/λ`. -/
theorem sigmaCTMC_uniform (π : S → ℝ) (W : S → S → ℝ) (lam : ℝ)
    (hπ : ∀ i, 0 < π i)
    (hlam : 0 < lam)
    (hWrow : ∀ i, ∑ j, W i j = 0)
    (hWstat : ∀ j, ∑ i, π i * W i j = 0)
    (hWsupp : ∀ i j, i ≠ j → W i j ≠ 0 → W j i ≠ 0) :
    sigmaCTMC π W = lam * BlindL2.sigmaDTMC π (uniformP W lam) := by
  unfold sigmaCTMC BlindL2.sigmaDTMC
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j _
  by_cases hij : i = j
  · subst j
    simp only [if_true]
    -- diagonal term of RHS: λ * (π i * P i i * log (P i i / P^R i i)) = 0
    rw [reverseP_uniformP π W lam (fun k => (hπ k).ne') hlam.ne' i i]
    have hdiag_eq : uniformP W lam i i = uniformP (reverseW π W) lam i i := by
      unfold uniformP
      simp [reverseW_self]
    rw [hdiag_eq]
    by_cases hp : uniformP (reverseW π W) lam i i = 0
    · simp [hp]
    · rw [div_self hp, Real.log_one]
      ring
  · -- off-diagonal term
    have hratio :
        (W i j / lam) / (reverseW π W i j / lam) =
          W i j / reverseW π W i j := by
      field_simp [hlam.ne']
    by_cases hW : W i j = 0
    · have hP0 : uniformP W lam i j = 0 := by
        unfold uniformP
        simp [hij, hW]
      simp [hW, hP0]
    · have hWrev : W j i ≠ 0 := hWsupp i j hij hW
      have hπj : π j ≠ 0 := (hπ j).ne'
      have hπi : π i ≠ 0 := (hπ i).ne'
      have hrevW : reverseW π W i j ≠ 0 := by
        rw [reverseW_offdiag π W hij]
        exact div_ne_zero (mul_ne_zero hπj hWrev) hπi
      simp only [hij, if_false]
      rw [reverseP_uniformP π W lam (fun k => (hπ k).ne') hlam.ne' i j]
      have hpij : uniformP (reverseW π W) lam i j = reverseW π W i j / lam := by
        unfold uniformP
        simp [hij]
      have hPij : uniformP W lam i j = W i j / lam := by
        unfold uniformP
        simp [hij]
      rw [hpij, hPij, hratio]
      field_simp [hlam.ne', hrevW, hW, (hπ i).ne']

/-- **L3 second law**: the CTMC entropy production rate is nonnegative. -/
theorem sigmaCTMC_nonneg (π : S → ℝ) (W : S → S → ℝ) (lam : ℝ)
    (hπ : ∀ i, 0 < π i)
    (hπsum : ∑ i, π i = 1)
    (hlam : 0 < lam)
    (hWrow : ∀ i, ∑ j, W i j = 0)
    (hWstat : ∀ j, ∑ i, π i * W i j = 0)
    (hWoff : ∀ i j, i ≠ j → 0 < W i j)
    (hWdiag : ∀ i, -lam < W i i) :
    0 ≤ sigmaCTMC π W := by
  classical
  have hPpos : ∀ i j, 0 < uniformP W lam i j :=
    uniformP_pos W lam hlam hWoff hWdiag
  have hProw : ∀ i, ∑ j, uniformP W lam i j = 1 :=
    fun i => uniformP_row_sum W lam hWrow hlam.ne' i
  have hsupp : ∀ i j, i ≠ j → W i j ≠ 0 → W j i ≠ 0 :=
    fun i j hij _ => (hWoff j i (Ne.symm hij)).ne'
  have hsig := sigmaCTMC_uniform π W lam hπ hlam hWrow hWstat hsupp
  rw [hsig]
  exact mul_nonneg hlam.le
    (BlindL2.sigmaDTMC_nonneg π (uniformP W lam) hπ hπsum hPpos hProw)

/-- **L3 second law with sparse support**: `W ≥ 0` off-diagonal with symmetric
support (e.g. the canonical blind-cycle generator for `rho > 0`). -/
theorem sigmaCTMC_nonneg_support (π : S → ℝ) (W : S → S → ℝ) (lam : ℝ)
    (hπ : ∀ i, 0 < π i)
    (hπsum : ∑ i, π i = 1)
    (hlam : 0 < lam)
    (hWrow : ∀ i, ∑ j, W i j = 0)
    (hWstat : ∀ j, ∑ i, π i * W i j = 0)
    (hWoff0 : ∀ i j, i ≠ j → 0 ≤ W i j)
    (hWdiag : ∀ i, -lam ≤ W i i)
    (hWsupp : ∀ i j, i ≠ j → W i j ≠ 0 → W j i ≠ 0) :
    0 ≤ sigmaCTMC π W := by
  classical
  have hP0 : ∀ i j, 0 ≤ uniformP W lam i j :=
    uniformP_nonneg W lam hlam hWoff0 hWdiag
  have hProw : ∀ i, ∑ j, uniformP W lam i j = 1 :=
    fun i => uniformP_row_sum W lam hWrow hlam.ne' i
  have hPsupp : ∀ i j, uniformP W lam i j ≠ 0 → uniformP W lam j i ≠ 0 := by
    intro i j hij
    by_cases hEq : i = j
    · subst j; exact hij
    · have hji : j ≠ i := fun h => hEq h.symm
      have hWij : W i j ≠ 0 := by
        intro h
        apply hij
        unfold uniformP
        simp [hEq, h]
      have hWji : W j i ≠ 0 := hWsupp i j hEq hWij
      unfold uniformP
      simp only [hji, if_false, zero_add]
      exact div_ne_zero hWji hlam.ne'
  have h0 : 0 ≤ BlindL2.sigmaDTMC π (uniformP W lam) :=
    BlindL2.sigmaDTMC_nonneg_support π (uniformP W lam) hπ hπsum hP0 hProw hPsupp
  have hsig := sigmaCTMC_uniform π W lam hπ hlam hWrow hWstat hWsupp
  rw [hsig]
  exact mul_nonneg hlam.le h0

end BlindL3
