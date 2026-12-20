module

public import LeanL2.HMMPath

/-!
# Project A: finite-horizon observed/hidden dissipation decomposition

For a deterministic observation `g : X -> Y`, the KL divergence between two
finite distributions decomposes exactly into the KL of the pushed-forward
distributions plus the sum of fiberwise residual KL terms. Applied to the
hidden path law and its time reversal, this gives the finite-horizon version of
the Project A residual decomposition `sigma_hidden = R_obs + sigma_cond`:

* `fiberKL g p q y` is the hidden conditional KL inside the observation fiber
  `g = y`;
* `klDiv_eq_push_add_sum_fiberKL` is the exact chain rule;
* `observed_path_kl_eq_hidden_minus_residual` states
  `KL(observed path || reversed) = N * sigmaDTMC - residual`;
* `observed_path_residual_nonneg` shows the residual is nonnegative.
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
open Finset

namespace BlindL2

variable {X Y : Type*} [Fintype X] [Fintype Y] [DecidableEq Y]

/-- Fiberwise residual KL: hidden KL inside the observation fiber `g = j`
minus the contribution of the pushed-forward masses. -/
noncomputable def fiberKL (g : X → Y) (p q : X → ℝ) (j : Y) : ℝ :=
  (∑ x ∈ (Finset.univ.filter (fun x => g x = j)), p x * Real.log (p x / q x))
    - push g p j * Real.log (push g p j / push g q j)

lemma fiberKL_nonneg (g : X → Y) (p q : X → ℝ)
    (hp : ∀ x, 0 ≤ p x) (hq : ∀ x, 0 < q x) (j : Y) :
    0 ≤ fiberKL g p q j := by
  unfold fiberKL
  exact sub_nonneg.mpr (fiber_kl_le g p q hp hq j)

lemma sum_fiberKL (g : X → Y) (p q : X → ℝ) :
    (∑ j : Y, fiberKL g p q j)
      = klDiv p q - klDiv (push g p) (push g q) := by
  unfold fiberKL klDiv
  rw [Finset.sum_sub_distrib]
  have hfiber :
      (∑ j : Y, ∑ x ∈ (Finset.univ.filter (fun x => g x = j)),
          p x * Real.log (p x / q x))
        = ∑ x : X, p x * Real.log (p x / q x) := by
    rw [← Finset.sum_fiberwise Finset.univ (fun x : X => g x)
      (fun x => p x * Real.log (p x / q x))]
  rw [hfiber]

/-- Exact finite chain rule: hidden KL = pushed-forward KL + sum of fiberwise
conditional residuals. -/
lemma klDiv_eq_push_add_sum_fiberKL (g : X → Y) (p q : X → ℝ) :
    klDiv p q = klDiv (push g p) (push g q) + ∑ j : Y, fiberKL g p q j := by
  have h := sum_fiberKL g p q
  linarith

variable {S Z : Type*} [Fintype S] [DecidableEq S] [Fintype Z] [DecidableEq Z]

/-- Finite-horizon exact residual decomposition for a hidden Markov path
observed deterministically through `g`. -/
theorem observed_path_kl_residual_decomp
    (π : S → ℝ) (P : S → S → ℝ) (g : S → Z)
    (hπ_pos : ∀ i, 0 < π i) (hπ_sum : ∑ i, π i = 1)
    (hP_pos : ∀ i j, 0 < P i j) (hP_row : ∀ i, ∑ j, P i j = 1)
    (hstat : ∀ i, ∑ j, π j * P j i = π i) (N : ℕ) :
    klDiv (pathWeight π P N) (pathWeight π (reverseP π P) N)
      = klDiv (push (pathObs g N) (pathWeight π P N))
          (push (pathObs g N) (pathWeight π (reverseP π P) N))
        + ∑ y : (Fin (N + 1) → Z),
            fiberKL (pathObs g N) (pathWeight π P N)
              (pathWeight π (reverseP π P) N) y :=
  klDiv_eq_push_add_sum_fiberKL (pathObs g N)
    (pathWeight π P N) (pathWeight π (reverseP π P) N)

/-- The finite-horizon hidden conditional residual is nonnegative. -/
theorem observed_path_residual_nonneg
    (π : S → ℝ) (P : S → S → ℝ) (g : S → Z)
    (hπ_pos : ∀ i, 0 < π i) (hπ_sum : ∑ i, π i = 1)
    (hP_pos : ∀ i j, 0 < P i j) (hP_row : ∀ i, ∑ j, P i j = 1)
    (hstat : ∀ i, ∑ j, π j * P j i = π i) (N : ℕ) :
    0 ≤ ∑ y : (Fin (N + 1) → Z),
      fiberKL (pathObs g N) (pathWeight π P N)
        (pathWeight π (reverseP π P) N) y := by
  apply Finset.sum_nonneg
  intro y _
  apply fiberKL_nonneg
  · exact pathWeight_nonneg π P (fun i => le_of_lt (hπ_pos i))
      (fun i j => le_of_lt (hP_pos i j)) N
  · exact pathWeight_pos π (reverseP π P) hπ_pos
      (fun i j => reverseP_pos π P hπ_pos hP_pos i j) N

/-- Finite-horizon version of `sigma_hidden = R_obs + sigma_cond`:
observed KL = `N * sigmaDTMC` minus the nonnegative hidden conditional residual. -/
theorem observed_path_kl_eq_hidden_minus_residual
    (π : S → ℝ) (P : S → S → ℝ) (g : S → Z)
    (hπ_pos : ∀ i, 0 < π i) (hπ_sum : ∑ i, π i = 1)
    (hP_pos : ∀ i j, 0 < P i j) (hP_row : ∀ i, ∑ j, P i j = 1)
    (hstat : ∀ i, ∑ j, π j * P j i = π i) (N : ℕ) :
    klDiv (push (pathObs g N) (pathWeight π P N))
        (push (pathObs g N) (pathWeight π (reverseP π P) N))
      = (N : ℝ) * sigmaDTMC π P
        - ∑ y : (Fin (N + 1) → Z),
            fiberKL (pathObs g N) (pathWeight π P N)
              (pathWeight π (reverseP π P) N) y := by
  have hdecomp := observed_path_kl_residual_decomp π P g hπ_pos hπ_sum
    hP_pos hP_row hstat N
  have hhidden := pathWeight_klDiv_eq π P hπ_pos hP_pos hP_row hstat N
  linarith

/-- Sparse-support version of fiberwise residual nonnegativity. -/
lemma fiberKL_nonneg_support (g : X → Y) (p q : X → ℝ)
    (hp : ∀ x, 0 ≤ p x) (hq0 : ∀ x, 0 ≤ q x)
    (hqs : ∀ x, p x ≠ 0 → 0 < q x) (j : Y) :
    0 ≤ fiberKL g p q j := by
  unfold fiberKL
  exact sub_nonneg.mpr (fiber_kl_le_support g p q hp hq0 hqs j)

/-- Sparse-support finite-horizon residual nonnegativity. -/
theorem observed_path_residual_nonneg_support
    (π : S → ℝ) (P : S → S → ℝ) (g : S → Z)
    (hπ_pos : ∀ i, 0 < π i) (hπ_sum : ∑ i, π i = 1)
    (hP0 : ∀ i j, 0 ≤ P i j)
    (hP_supp : ∀ i j, P i j ≠ 0 → P j i ≠ 0)
    (hP_row : ∀ i, ∑ j, P i j = 1)
    (hstat : ∀ i, ∑ j, π j * P j i = π i) (N : ℕ) :
    0 ≤ ∑ y : (Fin (N + 1) → Z),
      fiberKL (pathObs g N) (pathWeight π P N)
        (pathWeight π (reverseP π P) N) y := by
  apply Finset.sum_nonneg
  intro y _
  apply fiberKL_nonneg_support
  · exact pathWeight_nonneg π P (fun i => le_of_lt (hπ_pos i)) hP0 N
  · exact pathWeight_nonneg π (reverseP π P) (fun i => le_of_lt (hπ_pos i))
      (fun i j => reverseP_nonneg π P hπ_pos hP0 i j) N
  · intro x hx
    exact pathWeight_reverse_pos_of_ne_zero π P hπ_pos hP0 hP_supp N x hx

/-- Sparse-support finite-horizon decomposition
`KL_obs = N * sigmaDTMC - residual`. -/
theorem observed_path_kl_eq_hidden_minus_residual_support
    (π : S → ℝ) (P : S → S → ℝ) (g : S → Z)
    (hπ_pos : ∀ i, 0 < π i) (hπ_sum : ∑ i, π i = 1)
    (hP0 : ∀ i j, 0 ≤ P i j)
    (hP_supp : ∀ i j, P i j ≠ 0 → P j i ≠ 0)
    (hP_row : ∀ i, ∑ j, P i j = 1)
    (hstat : ∀ i, ∑ j, π j * P j i = π i) (N : ℕ) :
    klDiv (push (pathObs g N) (pathWeight π P N))
        (push (pathObs g N) (pathWeight π (reverseP π P) N))
      = (N : ℝ) * sigmaDTMC π P
        - ∑ y : (Fin (N + 1) → Z),
            fiberKL (pathObs g N) (pathWeight π P N)
              (pathWeight π (reverseP π P) N) y := by
  have hdecomp := klDiv_eq_push_add_sum_fiberKL (pathObs g N)
    (pathWeight π P N) (pathWeight π (reverseP π P) N)
  have hhidden := pathWeight_klDiv_eq_support π P hπ_pos hP0 hP_supp hP_row hstat N
  linarith

/-- For an injective observation map, every fiber residual vanishes. -/
lemma fiberKL_of_injective (g : X → Y) (hg : Function.Injective g)
    (p q : X → ℝ) (j : Y) : fiberKL g p q j = 0 := by
  unfold fiberKL
  by_cases hj : ∃ x, g x = j
  · rcases hj with ⟨x0, hx0⟩
    have hfilter : Finset.univ.filter (fun x => g x = j) = {x0} := by
      ext x
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_singleton]
      constructor
      · intro hx
        exact hg (hx.trans hx0.symm)
      · intro hx
        rw [hx]
        exact hx0
    have hp : push g p j = p x0 := by
      rw [push_apply, hfilter, Finset.sum_singleton]
    have hq : push g q j = q x0 := by
      rw [push_apply, hfilter, Finset.sum_singleton]
    rw [hfilter, Finset.sum_singleton, hp, hq]
    ring
  · push_neg at hj
    have hfilter : Finset.univ.filter (fun x => g x = j) = ∅ := by
      ext x
      simp [hj x]
    have hp : push g p j = 0 := by
      rw [push_apply, hfilter]
      simp
    have hq : push g q j = 0 := by
      rw [push_apply, hfilter]
      simp
    rw [hfilter, hp, hq]
    simp

/-- Injective observation has zero total residual. -/
lemma sum_fiberKL_eq_zero_of_injective (g : X → Y) (hg : Function.Injective g)
    (p q : X → ℝ) :
    (∑ j : Y, fiberKL g p q j) = 0 := by
  apply Finset.sum_eq_zero
  intro j _
  exact fiberKL_of_injective g hg p q j

/-- For an injective observation of a finite path, observed KL equals hidden KL
(fully observed equality case of Theorem A4). -/
theorem observed_path_kl_eq_hidden_of_injective
    (π : S → ℝ) (P : S → S → ℝ) (g : S → Z) (hg : Function.Injective g) (N : ℕ) :
    klDiv (push (pathObs g N) (pathWeight π P N))
        (push (pathObs g N) (pathWeight π (reverseP π P) N))
      = klDiv (pathWeight π P N) (pathWeight π (reverseP π P) N) := by
  have hpath : Function.Injective (pathObs g N) := by
    intro x y h
    funext k
    exact hg (congrFun h k)
  have hsum : (∑ y : (Fin (N + 1) → Z),
      fiberKL (pathObs g N) (pathWeight π P N)
        (pathWeight π (reverseP π P) N) y) = 0 :=
    sum_fiberKL_eq_zero_of_injective (pathObs g N) hpath _ _
  have hdecomp := klDiv_eq_push_add_sum_fiberKL (pathObs g N)
    (pathWeight π P N) (pathWeight π (reverseP π P) N)
  linarith

end BlindL2
