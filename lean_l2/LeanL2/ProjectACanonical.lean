module

public import LeanL2.ObservedAsymptotics
public import LeanL2.ObservedReduction

/-!
# Project A: canonical blind-cycle residual dissipation

The hidden-minus-observed activity in the unidirectional blind-cycle limit is
the invisible internal flux `pi_3^0 * c`.  Consequently the residual
`sigmaCTMC - canonicalRObs`, divided by `log(1/rho)`, tends to `pi_3^0 * c`.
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

open scoped BigOperators Matrix Topology
open MeasureTheory Filter

namespace BlindL3

lemma canonical_residual_activity {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) :
    BlindL2.bcAHidden k a b c d e g - BlindL2.bcAObs k a b c d e g
      = canonicalPi0 k a b c d e g 3 * c := by
  have hD : BlindL2.bcDen k a b c d e g ≠ 0 :=
    (BlindL2.bc_den_pos hk ha hb hc hd he hg).ne'
  have h := BlindL2.bc_AObs_eq hD
  have hpi3 : canonicalPi0 k a b c d e g 3 = BlindL2.bcPi3 k a b c d e g := by
    simp [canonicalPi0]
  rw [hpi3]
  linarith

lemma canonical_residual_div_log_tendsto {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (π : ℝ → Fin 5 → ℝ)
    (hπpos : ∀ rho : ℝ, 0 < rho → ∀ i, 0 < π rho i)
    (hπsum : ∀ rho : ℝ, 0 < rho → ∑ i : Fin 5, π rho i = 1)
    (hstat : ∀ rho : ℝ, 0 < rho →
      ∀ j : Fin 5, ∑ i : Fin 5, π rho i * canonicalHiddenW k a b c d e g rho i j = 0) :
    Tendsto (fun rho : ℝ =>
        (sigmaCTMC (π rho) (canonicalHiddenW k a b c d e g rho)
          - canonicalRObs (π rho) k a b c d e g rho) / Real.log (1 / rho))
      (nhdsWithin (0 : ℝ) (Set.Ioi 0))
      (𝓝 (canonicalPi0 k a b c d e g 3 * c)) := by
  let l := nhdsWithin (0 : ℝ) (Set.Ioi 0)
  have hS := sigmaCTMC_canonical_asymptotic hk ha hb hc hd he hg π hπpos hπsum hstat
  have hR := canonicalRObs_div_log_tendsto hk ha hb hc hd he hg π hπpos hπsum hstat
  have hsub := hS.sub hR
  have hdiff : BlindL2.bcAHidden k a b c d e g - BlindL2.bcAObs k a b c d e g
      = canonicalPi0 k a b c d e g 3 * c :=
    canonical_residual_activity hk ha hb hc hd he hg
  rw [hdiff] at hsub
  refine hsub.congr' ?_
  filter_upwards with rho
  rw [sub_div]

end BlindL3
