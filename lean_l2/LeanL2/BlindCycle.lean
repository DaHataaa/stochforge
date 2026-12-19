module

public import Mathlib

/-!
# L2: general real-parameter algebra of the canonical blind-cycle model

For arbitrary positive real rates `k,a,b,c,d,e,g` we define the unidirectional
stationary weights, activities and visibility `kappa`, and prove in Lean:

* `bc_den_pos`, `bc_pi_sum`, `bc_pi_balance_*`: the closed-form stationary
  distribution is positive, normalised and satisfies the flow balances;
* `bc_A_obs_eq`, `bc_kappa_formula`: `A_obs = A_hidden - pi3*c` and
  `A_obs/A_hidden = 3(a+b+e)/(3a+4b+3e)`;
* `bc_kappa_bounds`: `3/4 <= kappa <= 1`.

Together with `LeanL2/HMMPath.lean` (finite-horizon observed-KL bound and DPI)
and `lean/BlindCertificate.lean` (rational L1 instance incl. TUR/Lean
certificate) this gives a full Lean L1+L2 spine for the article.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedFintypeInType false
set_option linter.unusedSimpArgs false
set_option linter.unusedVariables false

@[expose] public section

open scoped BigOperators

namespace BlindL2

/-- Denominator of the unidirectional stationary distribution. -/
def bcDen (k a b c d e g : ℝ) : ℝ :=
  c * d * g * (a + b + e) + c * d * g * k + c * d * e * k +
    b * d * g * k + c * g * k * (a + b)

def bcW0 (k a b c d e g : ℝ) : ℝ := c * d * g * (a + b + e)
def bcW1 (k a b c d e g : ℝ) : ℝ := c * d * g * k
def bcW2 (k a b c d e g : ℝ) : ℝ := c * d * e * k
def bcW3 (k a b c d e g : ℝ) : ℝ := b * d * g * k
def bcW4 (k a b c d e g : ℝ) : ℝ := c * g * k * (a + b)

noncomputable def bcPi0 (k a b c d e g : ℝ) : ℝ := bcW0 k a b c d e g / bcDen k a b c d e g
noncomputable def bcPi1 (k a b c d e g : ℝ) : ℝ := bcW1 k a b c d e g / bcDen k a b c d e g
noncomputable def bcPi2 (k a b c d e g : ℝ) : ℝ := bcW2 k a b c d e g / bcDen k a b c d e g
noncomputable def bcPi3 (k a b c d e g : ℝ) : ℝ := bcW3 k a b c d e g / bcDen k a b c d e g
noncomputable def bcPi4 (k a b c d e g : ℝ) : ℝ := bcW4 k a b c d e g / bcDen k a b c d e g

/-- Hidden forward activity in the unidirectional limit. -/
noncomputable def bcAHidden (k a b c d e g : ℝ) : ℝ :=
  c * d * g * k * (3 * a + 4 * b + 3 * e) / bcDen k a b c d e g

/-- Observed block-jump activity in the unidirectional limit. -/
noncomputable def bcAObs (k a b c d e g : ℝ) : ℝ :=
  3 * c * d * g * k * (a + b + e) / bcDen k a b c d e g

/-- Visibility `kappa`. -/
noncomputable def bcKappa (k a b c d e g : ℝ) : ℝ := bcAObs k a b c d e g / bcAHidden k a b c d e g

lemma bc_den_pos {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hd : 0 < d) (he : 0 < e) (hg : 0 < g) :
    0 < bcDen k a b c d e g := by
  unfold bcDen
  positivity

lemma bc_weights_pos {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hd : 0 < d) (he : 0 < e) (hg : 0 < g) :
    0 < bcW0 k a b c d e g ∧ 0 < bcW1 k a b c d e g ∧
    0 < bcW2 k a b c d e g ∧ 0 < bcW3 k a b c d e g ∧
    0 < bcW4 k a b c d e g := by
  unfold bcW0 bcW1 bcW2 bcW3 bcW4
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> positivity

lemma bc_pi_sum {k a b c d e g : ℝ} (hD : bcDen k a b c d e g ≠ 0) :
    bcPi0 k a b c d e g + bcPi1 k a b c d e g + bcPi2 k a b c d e g +
      bcPi3 k a b c d e g + bcPi4 k a b c d e g = 1 := by
  unfold bcPi0 bcPi1 bcPi2 bcPi3 bcPi4 bcW0 bcW1 bcW2 bcW3 bcW4
  field_simp [hD]
  unfold bcDen
  ring

lemma bc_pi_balance_A {k a b c d e g : ℝ} (hD : bcDen k a b c d e g ≠ 0) :
    bcPi1 k a b c d e g * (a + b + e) = bcPi0 k a b c d e g * k := by
  unfold bcPi0 bcPi1 bcW0 bcW1
  field_simp [hD]

lemma bc_pi_balance_C {k a b c d e g : ℝ} (hD : bcDen k a b c d e g ≠ 0) :
    bcPi2 k a b c d e g * g = bcPi1 k a b c d e g * e := by
  unfold bcPi2 bcPi1 bcW2 bcW1
  field_simp [hD]

lemma bc_pi_balance_D3 {k a b c d e g : ℝ} (hD : bcDen k a b c d e g ≠ 0) :
    bcPi3 k a b c d e g * c = bcPi1 k a b c d e g * b := by
  unfold bcPi3 bcPi1 bcW3 bcW1
  field_simp [hD]

lemma bc_pi_balance_D4 {k a b c d e g : ℝ} (hD : bcDen k a b c d e g ≠ 0) :
    bcPi4 k a b c d e g * d = bcPi1 k a b c d e g * (a + b) := by
  unfold bcPi4 bcPi1 bcW4 bcW1
  field_simp [hD]

lemma bc_pi_balance_B {k a b c d e g : ℝ} (hD : bcDen k a b c d e g ≠ 0) :
    bcPi0 k a b c d e g * k =
      bcPi4 k a b c d e g * d + bcPi2 k a b c d e g * g := by
  unfold bcPi0 bcPi4 bcPi2 bcW0 bcW4 bcW2
  field_simp [hD]

/-- Hidden activity as the sum of forward stationary fluxes. -/
lemma bc_AHidden_eq_flux {k a b c d e g : ℝ} (hD : bcDen k a b c d e g ≠ 0) :
    bcAHidden k a b c d e g =
      (bcPi0 k a b c d e g * k + bcPi1 k a b c d e g * (a + b) +
        bcPi1 k a b c d e g * e + bcPi2 k a b c d e g * g +
        bcPi3 k a b c d e g * c + bcPi4 k a b c d e g * d) := by
  unfold bcAHidden bcPi0 bcPi1 bcPi2 bcPi3 bcPi4 bcW0 bcW1 bcW2 bcW3 bcW4
  field_simp [hD]
  ring

/-- Observed activity equals hidden activity minus the invisible `3 -> 4` flux. -/
lemma bc_AObs_eq {k a b c d e g : ℝ} (hD : bcDen k a b c d e g ≠ 0) :
    bcAObs k a b c d e g =
      bcAHidden k a b c d e g - bcPi3 k a b c d e g * c := by
  unfold bcAObs bcAHidden bcPi3 bcW3
  field_simp [hD]
  ring

/-- Closed form of the visibility `kappa`. -/
lemma bc_kappa_formula {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hd : 0 < d) (he : 0 < e) (hg : 0 < g) :
    bcKappa k a b c d e g = 3 * (a + b + e) / (3 * a + 4 * b + 3 * e) := by
  have hD : bcDen k a b c d e g ≠ 0 := (bc_den_pos hk ha hb hc hd he hg).ne'
  have hnum : 3 * a + 4 * b + 3 * e ≠ 0 := by positivity
  unfold bcKappa bcAObs bcAHidden
  field_simp [hD, hnum]

/-- Visibility lies in `[3/4, 1]`. -/
lemma bc_kappa_bounds {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hd : 0 < d) (he : 0 < e) (hg : 0 < g) :
    (3 / 4 : ℝ) ≤ bcKappa k a b c d e g ∧ bcKappa k a b c d e g ≤ 1 := by
  rw [bc_kappa_formula hk ha hb hc hd he hg]
  have hden : 0 < 3 * a + 4 * b + 3 * e := by positivity
  constructor
  · rw [le_div_iff₀ hden]
    nlinarith
  · rw [div_le_iff₀ hden]
    nlinarith

end BlindL2
