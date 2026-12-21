module

public import LeanL2.CanonicalPhase

/-!
# Project A: algebraic strict-gap certificate for the canonical blind-cycle model

For the canonical block `D={3,4}`, the observed D-block kernels are
`H_{ac}(t) = v_a exp(t Q_D) r_c` for `a,c ∈ {A,B}`.  A hidden realization
whose conditional hidden path law given the observed path is time-reversal
invariant would force `H_{AB}(t) / H_{BA}(t)` to be independent of `t`.
This file proves the algebraic obstruction at `t = 0`:

  `H_AB(0) * H_BA'(0) - H_AB'(0) * H_BA(0)
      = a b c d rho (1 - rho) / (a + b)`,

which is nonzero for `a,b,c,d,rho > 0` and `rho ≠ 1`.

The derivative at zero of `exp(t Q_D)` is `Q_D`; here we formalize the
resulting finite-dimensional expression `v_a Q_D r_c` directly.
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

open scoped BigOperators Matrix

namespace BlindL3

/-- The two-state sub-generator of the canonical block `D={3,4}`. -/
noncomputable def strictGapQD (a b c d rho : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![-(c + rho * b), c; rho * c, -(rho * c + rho * a + d)]

/-- Entry distribution into `D` from block `A={1}`. -/
noncomputable def strictGapVA (a b : ℝ) : Fin 2 → ℝ :=
  ![b / (a + b), a / (a + b)]

/-- Entry distribution into `D` from block `B={0}`. -/
noncomputable def strictGapVB : Fin 2 → ℝ := ![0, 1]

/-- Exit-rate vector from `D` to block `A`. -/
noncomputable def strictGapRA (a b rho : ℝ) : Fin 2 → ℝ := ![rho * b, rho * a]

/-- Exit-rate vector from `D` to block `B`. -/
noncomputable def strictGapRB (d : ℝ) : Fin 2 → ℝ := ![0, d]

/-- Value at `t=0` of the kernel `A -> D -> B`. -/
noncomputable def strictGapHAB0 (a b d : ℝ) : ℝ :=
  strictGapVA a b ⬝ᵥ strictGapRB d

/-- Value at `t=0` of the kernel `B -> D -> A`. -/
noncomputable def strictGapHBA0 (a b rho : ℝ) : ℝ :=
  strictGapVB ⬝ᵥ strictGapRA a b rho

/-- Derivative at `t=0` of the kernel `A -> D -> B`. -/
noncomputable def strictGapHAB1 (a b c d rho : ℝ) : ℝ :=
  strictGapVA a b ⬝ᵥ ((strictGapQD a b c d rho) *ᵥ strictGapRB d)

/-- Derivative at `t=0` of the kernel `B -> D -> A`. -/
noncomputable def strictGapHBA1 (a b c d rho : ℝ) : ℝ :=
  strictGapVB ⬝ᵥ ((strictGapQD a b c d rho) *ᵥ strictGapRA a b rho)

lemma strictGapHAB0_eq (a b d : ℝ) :
    strictGapHAB0 a b d = a * d / (a + b) := by
  simp [strictGapHAB0, strictGapVA, strictGapRB, dotProduct, Fin.sum_univ_two]
  ring

lemma strictGapHBA0_eq (a b rho : ℝ) :
    strictGapHBA0 a b rho = a * rho := by
  simp [strictGapHBA0, strictGapVB, strictGapRA, dotProduct, Fin.sum_univ_two]
  ring

lemma strictGapHAB1_eq (a b c d rho : ℝ) :
    strictGapHAB1 a b c d rho =
      -d * (a ^ 2 * rho + a * c * rho + a * d - b * c) / (a + b) := by
  simp [strictGapHAB1, strictGapVA, strictGapQD, strictGapRB, Matrix.mulVec, dotProduct,
    Fin.sum_univ_two]
  field_simp
  ring

lemma strictGapHBA1_eq (a b c d rho : ℝ) :
    strictGapHBA1 a b c d rho =
      -rho * (a ^ 2 * rho + a * c * rho + a * d - b * c * rho) := by
  simp [strictGapHBA1, strictGapVB, strictGapQD, strictGapRA, Matrix.mulVec, dotProduct,
    Fin.sum_univ_two]
  ring

/-- Non-constancy of the ratio `H_AB / H_BA` at `t=0`: the Wronskian-type
determinant is explicitly nonzero for positive rates and `rho ≠ 1`. -/
theorem strictGap_wronskian_ne_zero {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hrho : 0 < rho) (hrho1 : rho ≠ 1) :
    strictGapHAB1 a b c d rho * strictGapHBA0 a b rho
      - strictGapHAB0 a b d * strictGapHBA1 a b c d rho ≠ 0 := by
  have hsum : a + b ≠ 0 := by positivity
  have hden : a * b * c * d * rho * (1 - rho) / (a + b) ≠ 0 := by
    have h1 : a * b * c * d * rho ≠ 0 := by positivity
    have h2 : (1 - rho) ≠ 0 := by
      intro h; apply hrho1; linarith
    exact div_ne_zero (mul_ne_zero h1 h2) hsum
  have hcalc :
      strictGapHAB1 a b c d rho * strictGapHBA0 a b rho
        - strictGapHAB0 a b d * strictGapHBA1 a b c d rho
      = a * b * c * d * rho * (1 - rho) / (a + b) := by
    rw [strictGapHAB1_eq, strictGapHBA0_eq, strictGapHAB0_eq, strictGapHBA1_eq]
    field_simp
    ring
  rw [hcalc]
  exact hden

/-- Sign-specialized certificate for the canonical physical range `rho < 1`:
the determinant equals a strictly positive quantity. -/
theorem strictGap_wronskian_pos {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hrho : 0 < rho) (hrho1 : rho < 1) :
    0 < strictGapHAB1 a b c d rho * strictGapHBA0 a b rho
      - strictGapHAB0 a b d * strictGapHBA1 a b c d rho := by
  have hcalc :
      strictGapHAB1 a b c d rho * strictGapHBA0 a b rho
        - strictGapHAB0 a b d * strictGapHBA1 a b c d rho
      = a * b * c * d * rho * (1 - rho) / (a + b) := by
    rw [strictGapHAB1_eq, strictGapHBA0_eq, strictGapHAB0_eq, strictGapHBA1_eq]
    field_simp
    ring
  rw [hcalc]
  positivity

end BlindL3
