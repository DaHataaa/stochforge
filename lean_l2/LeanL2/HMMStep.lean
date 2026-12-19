module

public import LeanL2.FiniteKL

/-!
# L2: finite one-step hidden Markov observed-KL bound

For a finite-state discrete-time Markov chain with strictly positive transition
matrix `P` and stationary distribution `π`, define the time-reversed transition
matrix `P^R i j = π j * P j i / π i`.  For a deterministic observation
`g : S → O`, the joint law of `(X_t, X_{t+1})` is `pairWeight π P`, and the
reversed joint law is `pairWeight π P^R`.  Deterministic data processing
(`klDiv_push_le`) gives

  KL(observed pair) ≤ KL(hidden pair)
                   = ∑ i j, π i * P i j * log (P i j / P^R i j) =: sigma.

This is the finite-horizon (one-step) form of the observed-path KL bound,
formally verified with Mathlib real analysis and our finite DPI development.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedFintypeInType false
set_option linter.unusedSimpArgs false

@[expose] public section

open scoped BigOperators
open Finset

namespace BlindL2

variable {S O : Type*} [Fintype S] [Fintype O]

/-- Time-reversed transition probabilities for stationary `π` and `P`. -/
noncomputable def reverseP (π : S → ℝ) (P : S → S → ℝ) (i j : S) : ℝ :=
  π j * P j i / π i

/-- Joint law of a consecutive pair `(X_t, X_{t+1})` under stationarity. -/
noncomputable def pairWeight (π : S → ℝ) (P : S → S → ℝ) (x : S × S) : ℝ :=
  π x.1 * P x.1 x.2

/-- One-step discrete-time entropy production rate for stationary `(π, P)`. -/
noncomputable def sigmaDTMC (π : S → ℝ) (P : S → S → ℝ) : ℝ :=
  ∑ i : S, ∑ j : S, π i * P i j * Real.log (P i j / reverseP π P i j)

/-- Deterministic pairwise observation map. -/
def pairObs (g : S → O) : S × S → O × O := fun x => (g x.1, g x.2)

lemma reverseP_apply (π : S → ℝ) (P : S → S → ℝ) (i j : S) :
    reverseP π P i j = π j * P j i / π i := rfl

lemma reverseP_pos (π : S → ℝ) (P : S → S → ℝ)
    (hπ : ∀ i, 0 < π i) (hP : ∀ i j, 0 < P i j) (i j : S) :
    0 < reverseP π P i j := by
  unfold reverseP
  exact div_pos (mul_pos (hπ j) (hP j i)) (hπ i)

lemma reverseP_row_sum (π : S → ℝ) (P : S → S → ℝ)
    (hπ : ∀ i, 0 < π i) (hstat : ∀ i, ∑ j, π j * P j i = π i) (i : S) :
    ∑ j, reverseP π P i j = 1 := by
  have hpi : π i ≠ 0 := (hπ i).ne'
  calc
    ∑ j, reverseP π P i j = ∑ j, (π j * P j i) / π i := by
      apply Finset.sum_congr rfl; intro j _; rfl
    _ = (∑ j, π j * P j i) / π i := by rw [Finset.sum_div]
    _ = π i / π i := by rw [hstat i]
    _ = 1 := div_self hpi

lemma reverseP_stationary (π : S → ℝ) (P : S → S → ℝ)
    (hπ : ∀ i, 0 < π i) (hProw : ∀ j, ∑ i, P j i = 1) (j : S) :
    ∑ i, π i * reverseP π P i j = π j := by
  calc
    ∑ i, π i * reverseP π P i j = ∑ i, π j * P j i := by
      apply Finset.sum_congr rfl
      intro i _
      unfold reverseP
      field_simp [(hπ i).ne']
    _ = π j * ∑ i, P j i := by rw [Finset.mul_sum]
    _ = π j * 1 := by rw [hProw j]
    _ = π j := by ring

lemma pairWeight_nonneg (π : S → ℝ) (P : S → S → ℝ)
    (hπ : ∀ i, 0 ≤ π i) (hP : ∀ i j, 0 ≤ P i j) (x : S × S) :
    0 ≤ pairWeight π P x := by
  unfold pairWeight
  exact mul_nonneg (hπ x.1) (hP x.1 x.2)

lemma pairWeight_pos (π : S → ℝ) (P : S → S → ℝ)
    (hπ : ∀ i, 0 < π i) (hP : ∀ i j, 0 < P i j) (x : S × S) :
    0 < pairWeight π P x := by
  unfold pairWeight
  exact mul_pos (hπ x.1) (hP x.1 x.2)

lemma pairWeight_sum (π : S → ℝ) (P : S → S → ℝ)
    (hProw : ∀ i, ∑ j, P i j = 1) :
    ∑ x : S × S, pairWeight π P x = ∑ i : S, π i := by
  rw [Fintype.sum_prod_type]
  apply Finset.sum_congr rfl
  intro i _
  simp only [pairWeight, Prod.fst, Prod.snd]
  rw [← Finset.mul_sum, hProw i, mul_one]

lemma reverse_pairWeight_sum (π : S → ℝ) (P : S → S → ℝ)
    (hπ : ∀ i, 0 < π i) (hProw : ∀ j, ∑ i, P j i = 1) :
    ∑ x : S × S, pairWeight π (reverseP π P) x = ∑ j : S, π j := by
  rw [Fintype.sum_prod_type]
  calc
    ∑ i : S, ∑ j : S, pairWeight π (reverseP π P) (i, j)
        = ∑ i : S, ∑ j : S, π j * P j i := by
          apply Finset.sum_congr rfl; intro i _
          apply Finset.sum_congr rfl; intro j _
          unfold pairWeight reverseP
          field_simp [(hπ i).ne']
    _ = ∑ j : S, π j * ∑ i : S, P j i := by
          rw [Finset.sum_comm]
          apply Finset.sum_congr rfl; intro j _
          rw [Finset.mul_sum]
    _ = ∑ j : S, π j := by
          apply Finset.sum_congr rfl; intro j _; rw [hProw j, mul_one]

/-- Hidden pair KL equals the one-step entropy production `sigmaDTMC`. -/
lemma pairWeight_klDiv_eq_sigma (π : S → ℝ) (P : S → S → ℝ)
    (hπ : ∀ i, 0 < π i) :
    klDiv (pairWeight π P) (pairWeight π (reverseP π P)) = sigmaDTMC π P := by
  unfold klDiv sigmaDTMC
  rw [Fintype.sum_prod_type]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  unfold pairWeight
  have hpi : π i ≠ 0 := (hπ i).ne'
  have hratio :
      π i * P i j / (π i * reverseP π P i j) = P i j / reverseP π P i j := by
    field_simp [hpi]
  rw [hratio]

/-- **L2 finite one-step hidden-Markov observed-KL bound.** -/
theorem observed_pair_kl_le_sigma [DecidableEq O] (π : S → ℝ) (P : S → S → ℝ) (g : S → O)
    (hπ_pos : ∀ i, 0 < π i)
    (hπ_sum : ∑ i, π i = 1)
    (hP_pos : ∀ i j, 0 < P i j)
    (hP_row : ∀ i, ∑ j, P i j = 1)
    (hstat : ∀ i, ∑ j, π j * P j i = π i) :
    klDiv (push (pairObs g) (pairWeight π P))
          (push (pairObs g) (pairWeight π (reverseP π P)))
      ≤ sigmaDTMC π P := by
  classical
  have hProw_rev : ∀ i, ∑ j, reverseP π P i j = 1 :=
    fun i => reverseP_row_sum π P hπ_pos hstat i
  have hp_nonneg : ∀ x : S × S, 0 ≤ pairWeight π P x :=
    pairWeight_nonneg π P (fun i => le_of_lt (hπ_pos i)) (fun i j => le_of_lt (hP_pos i j))
  have hp_pos : ∀ x : S × S, 0 < pairWeight π P x :=
    pairWeight_pos π P hπ_pos hP_pos
  have hq_pos : ∀ x : S × S, 0 < pairWeight π (reverseP π P) x :=
    pairWeight_pos π (reverseP π P) hπ_pos (reverseP_pos π P hπ_pos hP_pos)
  have hsumP : ∑ x : S × S, pairWeight π P x = 1 := by
    rw [pairWeight_sum π P hP_row, hπ_sum]
  have hsumQ : ∑ x : S × S, pairWeight π (reverseP π P) x = 1 := by
    rw [reverse_pairWeight_sum π P hπ_pos hP_row, hπ_sum]
  have hdpi := klDiv_push_le (pairObs g) (pairWeight π P)
    (pairWeight π (reverseP π P)) hp_nonneg hq_pos (by rw [hsumP, hsumQ])
  have hkl := pairWeight_klDiv_eq_sigma π P hπ_pos
  rw [hkl] at hdpi
  exact hdpi

/-- Hidden one-step relative entropy is nonnegative and bounded by `sigmaDTMC`. -/
lemma sigmaDTMC_nonneg (π : S → ℝ) (P : S → S → ℝ)
    (hπ_pos : ∀ i, 0 < π i)
    (hπ_sum : ∑ i, π i = 1)
    (hP_pos : ∀ i j, 0 < P i j)
    (hP_row : ∀ i, ∑ j, P i j = 1) :
    0 ≤ sigmaDTMC π P := by
  rw [← pairWeight_klDiv_eq_sigma π P hπ_pos]
  apply klDiv_nonneg
  · exact pairWeight_nonneg π P (fun i => le_of_lt (hπ_pos i)) (fun i j => le_of_lt (hP_pos i j))
  · exact pairWeight_pos π (reverseP π P) hπ_pos (reverseP_pos π P hπ_pos hP_pos)
  · rw [pairWeight_sum π P hP_row, hπ_sum]
    -- reverse sum uses row stochasticity and positivity
    -- (prove directly from row sums, without stationarity)
    have hrev : ∑ x : S × S, pairWeight π (reverseP π P) x = ∑ j : S, π j := by
      rw [Fintype.sum_prod_type]
      calc
        ∑ i : S, ∑ j : S, pairWeight π (reverseP π P) (i, j)
            = ∑ i : S, ∑ j : S, π j * P j i := by
              apply Finset.sum_congr rfl; intro i _
              apply Finset.sum_congr rfl; intro j _
              unfold pairWeight reverseP
              field_simp [(hπ_pos i).ne']
        _ = ∑ j : S, π j * ∑ i : S, P j i := by
              rw [Finset.sum_comm]
              apply Finset.sum_congr rfl; intro j _
              rw [Finset.mul_sum]
        _ = ∑ j : S, π j := by
              apply Finset.sum_congr rfl; intro j _; rw [hP_row j, mul_one]
    rw [hrev, hπ_sum]

/-- One-step entropy production is nonnegative with sparse support
(`P ≥ 0`, symmetric support `P i j ≠ 0 → P j i ≠ 0`). -/
lemma sigmaDTMC_nonneg_support (π : S → ℝ) (P : S → S → ℝ)
    (hπ_pos : ∀ i, 0 < π i)
    (hπ_sum : ∑ i, π i = 1)
    (hP0 : ∀ i j, 0 ≤ P i j)
    (hP_row : ∀ i, ∑ j, P i j = 1)
    (hP_supp : ∀ i j, P i j ≠ 0 → P j i ≠ 0) :
    0 ≤ sigmaDTMC π P := by
  classical
  rw [← pairWeight_klDiv_eq_sigma π P hπ_pos]
  apply klDiv_nonneg_support
  · exact pairWeight_nonneg π P (fun i => le_of_lt (hπ_pos i)) hP0
  · intro x
    rcases x with ⟨i, j⟩
    unfold pairWeight reverseP
    have hπi := (hπ_pos i).ne'
    have hsimp : π i * (π j * P j i / π i) = π j * P j i := by
      field_simp [hπi]
    rw [hsimp]
    exact mul_nonneg (le_of_lt (hπ_pos j)) (hP0 j i)
  · intro x hx
    rcases x with ⟨i, j⟩
    have hpne : P i j ≠ 0 := by
      intro h
      apply hx
      unfold pairWeight
      simp [h]
    have hpji : P j i ≠ 0 := hP_supp i j hpne
    unfold pairWeight reverseP
    have hπi := (hπ_pos i).ne'
    have hsimp : π i * (π j * P j i / π i) = π j * P j i := by
      field_simp [hπi]
    rw [hsimp]
    exact mul_pos (hπ_pos j) (lt_of_le_of_ne (hP0 j i) (Ne.symm hpji))
  · rw [pairWeight_sum π P hP_row, hπ_sum,
      reverse_pairWeight_sum π P hπ_pos hP_row, hπ_sum]

end BlindL2
