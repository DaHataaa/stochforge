module

public import LeanL2.FiniteKL

/-!
# Project A: path-weight reversibility from detailed balance

This file formalizes the finite-sequence algebraic core of the criterion for
residual-free Markov-renewal lifts (Theorem A16).  If a block sub-generator
`Q` is detailed-balanced with respect to positive weights `γ`,
`γ i * Q i j = γ j * Q j i`, and entry/exit vectors satisfy
`v_a i = c_a * γ i * r_a i`, then every hidden path weight inside the block
satisfies the exact reverse-channel proportionality
`c_c * w_{a->c}(path) = c_a * w_{c->a}(revPath)`.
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

variable {I : Type*}

/-- Product of transition rates along a finite path `x 0, x 1, ..., x n`. -/
noncomputable def pathRateProduct (Q : I → I → ℝ) (x : ℕ → I) (n : ℕ) : ℝ :=
  ∏ k ∈ Finset.range n, Q (x k) (x (k + 1))

/-- Product of reversed transition rates along the reversed path. -/
noncomputable def revPathRateProduct (Q : I → I → ℝ) (x : ℕ → I) (n : ℕ) : ℝ :=
  ∏ k ∈ Finset.range n, Q (x (k + 1)) (x k)

/-- Telescoping identity for products of positive weights shifted by one index.
-/
lemma prod_shift_mul (γ : I → ℝ) (x : ℕ → I) (n : ℕ)
    (hγ : ∀ i, γ i ≠ 0) :
    (∏ k ∈ Finset.range n, γ (x (k + 1))) * γ (x 0)
      = (∏ k ∈ Finset.range n, γ (x k)) * γ (x n) := by
  induction n with
  | zero => simp
  | succ n ih =>
      rw [Finset.prod_range_succ, Finset.prod_range_succ]
      calc
        (∏ k ∈ Finset.range n, γ (x (k + 1))) * γ (x (n + 1)) * γ (x 0)
            = ((∏ k ∈ Finset.range n, γ (x (k + 1))) * γ (x 0)) *
                γ (x (n + 1)) := by ring
        _ = ((∏ k ∈ Finset.range n, γ (x k)) * γ (x n)) *
                γ (x (n + 1)) := by rw [ih]
        _ = (∏ k ∈ Finset.range n, γ (x k)) * γ (x n) *
                γ (x (n + 1)) := by ring

/-- Detailed balance converts the reversed rate product times the terminal
weight into the forward rate product times the initial weight. -/
lemma gamma_terminal_mul_revRateProduct
    (γ : I → ℝ) (Q : I → I → ℝ) (x : ℕ → I) (n : ℕ)
    (hγ : ∀ i, γ i ≠ 0)
    (hQ : ∀ i j, γ i * Q i j = γ j * Q j i) :
    γ (x 0) * pathRateProduct Q x n
      = γ (x n) * revPathRateProduct Q x n := by
  have hprod :
      (∏ k ∈ Finset.range n, γ (x k)) * pathRateProduct Q x n
        = (∏ k ∈ Finset.range n, γ (x (k + 1))) *
            revPathRateProduct Q x n := by
    rw [pathRateProduct, revPathRateProduct]
    rw [← Finset.prod_mul_distrib, ← Finset.prod_mul_distrib]
    apply Finset.prod_congr rfl
    intro k _
    rw [hQ (x k) (x (k + 1))]
  have hP : (∏ k ∈ Finset.range n, γ (x k)) ≠ 0 :=
    Finset.prod_ne_zero_iff.mpr (fun k _ => hγ (x k))
  have hshift := prod_shift_mul γ x n hγ
  have hx0 : γ (x 0) ≠ 0 := hγ (x 0)
  have hmain :
      (∏ k ∈ Finset.range n, γ (x k)) *
          (γ (x 0) * pathRateProduct Q x n)
        = (∏ k ∈ Finset.range n, γ (x k)) *
          (γ (x n) * revPathRateProduct Q x n) := by
    calc
      (∏ k ∈ Finset.range n, γ (x k)) *
          (γ (x 0) * pathRateProduct Q x n)
          = γ (x 0) * ((∏ k ∈ Finset.range n, γ (x k)) *
              pathRateProduct Q x n) := by ring
      _ = γ (x 0) * ((∏ k ∈ Finset.range n, γ (x (k + 1))) *
              revPathRateProduct Q x n) := by rw [hprod]
      _ = ((∏ k ∈ Finset.range n, γ (x (k + 1))) * γ (x 0)) *
              revPathRateProduct Q x n := by ring
      _ = ((∏ k ∈ Finset.range n, γ (x k)) * γ (x n)) *
              revPathRateProduct Q x n := by rw [hshift]
      _ = (∏ k ∈ Finset.range n, γ (x k)) *
              (γ (x n) * revPathRateProduct Q x n) := by ring
  exact mul_left_cancel₀ hP hmain

/-- Finite-path weight ratio under detailed balance and entry/exit
factorization of Theorem A16.  The holding-time exponential factors cancel
between a path and its reversal and are omitted here. -/
theorem path_weight_ratio_of_detailed_balance
    (γ : I → ℝ) (Q : I → I → ℝ)
    (vA vC rA rC : I → ℝ) (cA cC : ℝ)
    (x : ℕ → I) (n : ℕ)
    (hγ : ∀ i, γ i ≠ 0)
    (hQ : ∀ i j, γ i * Q i j = γ j * Q j i)
    (hvA : ∀ i, vA i = cA * γ i * rA i)
    (hvC : ∀ i, vC i = cC * γ i * rC i) :
    cC * (vA (x 0) * pathRateProduct Q x n * rC (x n))
      = cA * (vC (x n) * revPathRateProduct Q x n * rA (x 0)) := by
  have hbal := gamma_terminal_mul_revRateProduct γ Q x n hγ hQ
  rw [hvA (x 0), hvC (x n)]
  calc
    cC * (cA * γ (x 0) * rA (x 0) * pathRateProduct Q x n * rC (x n))
        = cA * cC * rA (x 0) * rC (x n) *
            (γ (x 0) * pathRateProduct Q x n) := by ring
    _ = cA * cC * rA (x 0) * rC (x n) *
            (γ (x n) * revPathRateProduct Q x n) := by rw [hbal]
    _ = cA * (cC * γ (x n) * rC (x n) *
            revPathRateProduct Q x n * rA (x 0)) := by ring

end BlindL3
