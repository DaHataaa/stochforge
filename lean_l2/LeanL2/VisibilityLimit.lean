module

public import LeanL2.CanonicalSemiMarkov
public import LeanL2.BlindCycle

/-!
# L3 point 3: visibility limit `rho -> 0` (Theorem 2 of the article)

This file formalises the asymptotic analysis of the canonical blind-cycle
model as the reverse-rate parameter `rho` tends to `0`:

* convergence of the stationary hidden distribution `pi_rho` to the
  unidirectional stationary vector `bcPi *`;
* the entropy-production asymptotic
  `sigma(pi_rho, W_rho) = A_hidden ln(1/rho) + O(1)`;
* the observed semi-Markov asymptotic
  `R_obs(rho) = A_obs ln(1/rho) + O(1)`;
* hence `R_obs(rho) / sigma(rho) -> kappa = A_obs / A_hidden`.

The analytic core uses explicit exponential/phase-type kernels and elementary
estimates; the formal proof is complete.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedFintypeInType false
set_option linter.unusedDecidableInType false
set_option linter.unusedSimpArgs false
set_option linter.unusedVariables false
set_option linter.style.header false

@[expose] public section

open scoped BigOperators Matrix Topology
open MeasureTheory Filter

namespace BlindL3

/-! ### Stationary distribution convergence -/

/-- Unidirectional (`rho = 0`) stationary distribution of the canonical model,
reused from the L2 `BlindCycle` algebra (`bcPi0..bcPi4`). -/
noncomputable def canonicalPi0 (k a b c d e g : ℝ) : Fin 5 → ℝ :=
  fun i =>
    if i = 0 then BlindL2.bcPi0 k a b c d e g
    else if i = 1 then BlindL2.bcPi1 k a b c d e g
    else if i = 2 then BlindL2.bcPi2 k a b c d e g
    else if i = 3 then BlindL2.bcPi3 k a b c d e g
    else BlindL2.bcPi4 k a b c d e g

/-- The `5 × 5` linear system for the stationary distribution: first row is
the normalisation `∑ π_i = 1`, rows `1..4` are the stationary balance
equations at hidden states `0,1,2,3` (the fifth follows from row sums). -/
noncomputable def canonicalStationMatrix (k a b c d e g rho : ℝ) :
    Matrix (Fin 5) (Fin 5) ℝ :=
  Matrix.of fun r j =>
    if r = 0 then 1
    else if r = 1 then canonicalHiddenW k a b c d e g rho j 0
    else if r = 2 then canonicalHiddenW k a b c d e g rho j 1
    else if r = 3 then canonicalHiddenW k a b c d e g rho j 2
    else canonicalHiddenW k a b c d e g rho j 3

/-- Right-hand side of the stationary linear system. -/
noncomputable def stationRhs : Fin 5 → ℝ := fun r => if r = 0 then 1 else 0

lemma canonicalStationMatrix_mulVec_pi {k a b c d e g rho : ℝ} (π : Fin 5 → ℝ)
    (hπsum : ∑ i : Fin 5, π i = 1)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0) :
    (canonicalStationMatrix k a b c d e g rho).mulVec π = stationRhs := by
  funext r
  fin_cases r <;>
    simp [canonicalStationMatrix, stationRhs, Matrix.mulVec, dotProduct, Fin.sum_univ_five]
  · simpa [Fin.sum_univ_five] using hπsum
  · simpa [Fin.sum_univ_five, mul_comm] using hstat 0
  · simpa [Fin.sum_univ_five, mul_comm] using hstat 1
  · simpa [Fin.sum_univ_five, mul_comm] using hstat 2
  · simpa [Fin.sum_univ_five, mul_comm] using hstat 3

lemma canonicalStationMatrix_zero_mulVec_pi0 {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) :
    (canonicalStationMatrix k a b c d e g 0).mulVec (canonicalPi0 k a b c d e g) = stationRhs := by
  have hD : 0 < BlindL2.bcDen k a b c d e g := BlindL2.bc_den_pos hk ha hb hc hd he hg
  funext r
  fin_cases r <;>
    simp [canonicalStationMatrix, canonicalPi0, stationRhs, canonicalHiddenW, Matrix.mulVec,
      dotProduct, Fin.sum_univ_five]
  · exact BlindL2.bc_pi_sum hD.ne'
  · simp only [BlindL2.bcPi0, BlindL2.bcPi2, BlindL2.bcPi4]
    field_simp [hD.ne']
    unfold BlindL2.bcW0 BlindL2.bcW2 BlindL2.bcW4
    ring
  · simp only [BlindL2.bcPi0, BlindL2.bcPi1]
    field_simp [hD.ne']
    unfold BlindL2.bcW0 BlindL2.bcW1
    ring
  · simp only [BlindL2.bcPi1, BlindL2.bcPi2]
    field_simp [hD.ne']
    unfold BlindL2.bcW1 BlindL2.bcW2
    ring
  · simp only [BlindL2.bcPi1, BlindL2.bcPi3]
    field_simp [hD.ne']
    unfold BlindL2.bcW1 BlindL2.bcW3
    ring

lemma canonicalStationMatrix_zero_det_ne_zero {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) :
    (canonicalStationMatrix k a b c d e g 0).det ≠ 0 := by
  intro hdet
  rcases (Matrix.exists_mulVec_eq_zero_iff).mpr hdet with ⟨v, hvne, hv0⟩
  have h0 : v 0 + v 1 + v 2 + v 3 + v 4 = 0 := by
    have := congrFun hv0 0
    simpa [canonicalStationMatrix, canonicalHiddenW, Matrix.mulVec, dotProduct,
      Fin.sum_univ_five] using this
  have h1 : -(k * v 0) + g * v 2 + d * v 4 = 0 := by
    have := congrFun hv0 1
    simpa [canonicalStationMatrix, canonicalHiddenW, Matrix.mulVec, dotProduct,
      Fin.sum_univ_five] using this
  have h2 : k * v 0 - (a + b + e) * v 1 = 0 := by
    have := congrFun hv0 2
    simp [canonicalStationMatrix, canonicalHiddenW, Matrix.mulVec, dotProduct,
      Fin.sum_univ_five] at this
    linear_combination this
  have h3 : e * v 1 - g * v 2 = 0 := by
    have := congrFun hv0 3
    simp [canonicalStationMatrix, canonicalHiddenW, Matrix.mulVec, dotProduct,
      Fin.sum_univ_five] at this
    linear_combination this
  have h4 : b * v 1 - c * v 3 = 0 := by
    have := congrFun hv0 4
    simp [canonicalStationMatrix, canonicalHiddenW, Matrix.mulVec, dotProduct,
      Fin.sum_univ_five] at this
    linear_combination this
  have hv0' : v 0 = (a + b + e) / k * v 1 := by
    field_simp [hk.ne']; linarith
  have hv2' : v 2 = e / g * v 1 := by
    field_simp [hg.ne']; linarith
  have hv3' : v 3 = b / c * v 1 := by
    field_simp [hc.ne']; linarith
  have hv4' : v 4 = (a + b) / d * v 1 := by
    field_simp [hd.ne']; nlinarith
  have hsum : v 0 + v 1 + v 2 + v 3 + v 4
      = ((a + b + e) / k + 1 + e / g + b / c + (a + b) / d) * v 1 := by
    rw [hv0', hv2', hv3', hv4']; ring
  rw [hsum] at h0
  have hpos : 0 < (a + b + e) / k + 1 + e / g + b / c + (a + b) / d := by positivity
  have hv1 : v 1 = 0 := by
    rcases mul_eq_zero.mp h0 with h | h
    · linarith
    · exact h
  have hv0z : v 0 = 0 := by rw [hv0', hv1]; ring
  have hv2z : v 2 = 0 := by rw [hv2', hv1]; ring
  have hv3z : v 3 = 0 := by rw [hv3', hv1]; ring
  have hv4z : v 4 = 0 := by rw [hv4', hv1]; ring
  apply hvne
  funext i
  fin_cases i <;> simp [hv0z, hv1, hv2z, hv3z, hv4z]

lemma continuous_canonicalStationMatrix (k a b c d e g : ℝ) :
    Continuous fun rho : ℝ => canonicalStationMatrix k a b c d e g rho := by
  apply continuous_matrix
  intro r j
  fin_cases r <;> fin_cases j <;>
    simp [canonicalStationMatrix, canonicalHiddenW] <;> continuity

lemma continuous_canonicalStationMatrix_adjugate (k a b c d e g : ℝ) (i j : Fin 5) :
    Continuous fun rho : ℝ => (canonicalStationMatrix k a b c d e g rho).adjugate i j := by
  simp_rw [Matrix.adjugate_apply]
  apply Continuous.matrix_det
  apply continuous_matrix
  intro row col
  simp_rw [Matrix.updateRow_apply]
  by_cases hr : row = j
  · subst hr
    simp only [if_true]
    exact continuous_const
  · simp only [if_neg hr]
    exact (continuous_apply col).comp ((continuous_apply row).comp
      (continuous_canonicalStationMatrix k a b c d e g))

lemma canonicalStationMatrix_inv_entry_tendsto {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (i j : Fin 5) :
    Tendsto (fun rho : ℝ => (canonicalStationMatrix k a b c d e g rho)⁻¹ i j)
      (nhdsWithin (0 : ℝ) (Set.Ioi 0))
      (𝓝 ((canonicalStationMatrix k a b c d e g 0)⁻¹ i j)) := by
  let M : ℝ → Matrix (Fin 5) (Fin 5) ℝ := fun rho => canonicalStationMatrix k a b c d e g rho
  have hdet0 : (M 0).det ≠ 0 := canonicalStationMatrix_zero_det_ne_zero hk ha hb hc hd he hg
  have hdet_cont : Continuous fun rho : ℝ => (M rho).det :=
    Continuous.matrix_det (continuous_canonicalStationMatrix k a b c d e g)
  have hdet_t : Tendsto (fun rho : ℝ => (M rho).det) (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (𝓝 ((M 0).det)) :=
    (hdet_cont.continuousAt.tendsto).mono_left nhdsWithin_le_nhds
  have hadj_t : Tendsto (fun rho : ℝ => (M rho).adjugate i j) (nhdsWithin (0 : ℝ) (Set.Ioi 0))
      (𝓝 ((M 0).adjugate i j)) :=
    ((continuous_canonicalStationMatrix_adjugate k a b c d e g i j).continuousAt.tendsto).mono_left
      nhdsWithin_le_nhds
  have hinv_t : Tendsto (fun rho : ℝ => ((M rho).det)⁻¹) (nhdsWithin (0 : ℝ) (Set.Ioi 0))
      (𝓝 (((M 0).det)⁻¹)) :=
    hdet_t.inv₀ hdet0
  have hprod := hinv_t.mul hadj_t
  have hfun : ∀ rho : ℝ, (M rho)⁻¹ i j = ((M rho).det)⁻¹ * (M rho).adjugate i j := by
    intro rho
    rw [Matrix.inv_def, Ring.inverse_eq_inv']
    simp [Matrix.smul_apply, smul_eq_mul]
  have hprod' : Tendsto (fun rho : ℝ => (M rho)⁻¹ i j) (nhdsWithin (0 : ℝ) (Set.Ioi 0))
      (𝓝 (((M 0).det)⁻¹ * (M 0).adjugate i j)) := by
    simpa only [hfun] using hprod
  have h0eq : ((M 0).det)⁻¹ * (M 0).adjugate i j = (M 0)⁻¹ i j := (hfun 0).symm
  rw [h0eq] at hprod'
  exact hprod'

lemma canonicalStationary_tendsto_pi0 {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (π : ℝ → Fin 5 → ℝ)
    (hπsum : ∀ rho : ℝ, 0 < rho → ∑ i : Fin 5, π rho i = 1)
    (hstat : ∀ rho : ℝ, 0 < rho →
      ∀ j : Fin 5, ∑ i : Fin 5, π rho i * canonicalHiddenW k a b c d e g rho i j = 0)
    (i : Fin 5) :
    Tendsto (fun rho : ℝ => π rho i) (nhdsWithin (0 : ℝ) (Set.Ioi 0))
      (𝓝 (canonicalPi0 k a b c d e g i)) := by
  let M : ℝ → Matrix (Fin 5) (Fin 5) ℝ := fun rho => canonicalStationMatrix k a b c d e g rho
  have hdet0 : (M 0).det ≠ 0 := canonicalStationMatrix_zero_det_ne_zero hk ha hb hc hd he hg
  have hdet_cont : Continuous fun rho : ℝ => (M rho).det :=
    Continuous.matrix_det (continuous_canonicalStationMatrix k a b c d e g)
  have hdet_t : Tendsto (fun rho : ℝ => (M rho).det) (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (𝓝 ((M 0).det)) :=
    (hdet_cont.continuousAt.tendsto).mono_left nhdsWithin_le_nhds
  have hev_det : ∀ᶠ rho in nhdsWithin (0 : ℝ) (Set.Ioi 0), (M rho).det ≠ 0 :=
    hdet_t.eventually_ne hdet0
  have hev_pos : ∀ᶠ rho in nhdsWithin (0 : ℝ) (Set.Ioi 0), 0 < rho := self_mem_nhdsWithin
  have hpi_eq : ∀ᶠ rho in nhdsWithin (0 : ℝ) (Set.Ioi 0), π rho i = (M rho)⁻¹ i 0 := by
    filter_upwards [hev_det, hev_pos] with rho hdetne hpos
    have hMπ : (M rho).mulVec (π rho) = stationRhs :=
      canonicalStationMatrix_mulVec_pi (π rho) (hπsum rho hpos) (hstat rho hpos)
    have hunit : IsUnit (M rho).det := isUnit_iff_ne_zero.mpr hdetne
    have hleft : (M rho)⁻¹ * M rho = 1 := Matrix.nonsing_inv_mul (M rho) hunit
    have hpivec : (M rho)⁻¹ *ᵥ stationRhs = π rho := by
      calc
        (M rho)⁻¹ *ᵥ stationRhs
            = (M rho)⁻¹ *ᵥ ((M rho).mulVec (π rho)) := by rw [hMπ]
        _ = ((M rho)⁻¹ * M rho) *ᵥ π rho := by rw [Matrix.mulVec_mulVec]
        _ = (1 : Matrix (Fin 5) (Fin 5) ℝ) *ᵥ π rho := by rw [hleft]
        _ = π rho := Matrix.one_mulVec _
    have hcomponent := congrFun hpivec i
    simpa [Matrix.mulVec, dotProduct, stationRhs, Fin.sum_univ_five] using hcomponent.symm
  have h0deg : (M 0)⁻¹ i 0 = canonicalPi0 k a b c d e g i := by
    have hM0π : (M 0).mulVec (canonicalPi0 k a b c d e g) = stationRhs :=
      canonicalStationMatrix_zero_mulVec_pi0 hk ha hb hc hd he hg
    have hunit : IsUnit (M 0).det := isUnit_iff_ne_zero.mpr hdet0
    have hleft : (M 0)⁻¹ * M 0 = 1 := Matrix.nonsing_inv_mul (M 0) hunit
    have hpivec : (M 0)⁻¹ *ᵥ stationRhs = canonicalPi0 k a b c d e g := by
      calc
        (M 0)⁻¹ *ᵥ stationRhs
            = (M 0)⁻¹ *ᵥ ((M 0).mulVec (canonicalPi0 k a b c d e g)) := by rw [hM0π]
        _ = ((M 0)⁻¹ * M 0) *ᵥ canonicalPi0 k a b c d e g := by rw [Matrix.mulVec_mulVec]
        _ = (1 : Matrix (Fin 5) (Fin 5) ℝ) *ᵥ canonicalPi0 k a b c d e g := by rw [hleft]
        _ = canonicalPi0 k a b c d e g := Matrix.one_mulVec _
    have hcomponent := congrFun hpivec i
    simpa [Matrix.mulVec, dotProduct, stationRhs, Fin.sum_univ_five] using hcomponent
  have hinv_t := canonicalStationMatrix_inv_entry_tendsto hk ha hb hc hd he hg i 0
  have hlim : Tendsto (fun rho : ℝ => (M rho)⁻¹ i 0) (nhdsWithin (0 : ℝ) (Set.Ioi 0))
      (𝓝 (canonicalPi0 k a b c d e g i)) := by
    have h := hinv_t
    rw [h0deg] at h
    exact h
  have hpi_eq' : (fun rho : ℝ => (M rho)⁻¹ i 0) =ᶠ[nhdsWithin (0 : ℝ) (Set.Ioi 0)]
      (fun rho : ℝ => π rho i) :=
    hpi_eq.mono (fun rho h => h.symm)
  exact Filter.Tendsto.congr' hpi_eq' hlim

/-! ### Entropy-production asymptotic -/

lemma log_forward_ratio {x y r rho : ℝ} (hx : 0 < x) (hy : 0 < y)
    (hr : 0 < r) (hrho : 0 < rho) :
    Real.log (r / (y * (rho * r) / x)) = Real.log (1 / rho) + Real.log (x / y) := by
  have harg : r / (y * (rho * r) / x) = x / (y * rho) := by
    field_simp [hx.ne', hy.ne', hr.ne', hrho.ne']
  rw [harg, Real.log_div hx.ne' (mul_pos hy hrho).ne',
    Real.log_mul hy.ne' hrho.ne']
  rw [Real.log_div one_ne_zero hrho.ne', Real.log_div hx.ne' hy.ne', Real.log_one]
  ring

lemma log_reverse_ratio {x y r rho : ℝ} (hx : 0 < x) (hy : 0 < y)
    (hr : 0 < r) (hrho : 0 < rho) :
    Real.log (rho * r / (x * r / y)) = -(Real.log (1 / rho) + Real.log (x / y)) := by
  have harg : rho * r / (x * r / y) = rho * y / x := by
    field_simp [hx.ne', hy.ne', hr.ne', hrho.ne']
  rw [harg, Real.log_div (mul_pos hrho hy).ne' hx.ne',
    Real.log_mul hrho.ne' hy.ne']
  rw [Real.log_div one_ne_zero hrho.ne', Real.log_div hx.ne' hy.ne', Real.log_one]
  ring

/-- Forward stationary activity in the hidden chain:
`π0 k + π1(a+b+e) + π2 g + π3 c + π4 d`. -/
noncomputable def canonicalForwardActivity (π : Fin 5 → ℝ) (k a b c d e g : ℝ) : ℝ :=
  π 0 * k + π 1 * a + π 1 * b + π 3 * c + π 4 * d + π 1 * e + π 2 * g

/-- Reverse (`O(rho)`) stationary flux. -/
noncomputable def canonicalReverseFlux (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) : ℝ :=
  π 1 * (rho * k) + π 4 * (rho * a) + π 3 * (rho * b) + π 4 * (rho * c)
    + π 0 * (rho * d) + π 2 * (rho * e) + π 0 * (rho * g)

/-- The `O(1)` log-ratio part of the hidden entropy production. -/
noncomputable def canonicalForwardLogTerm (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) : ℝ :=
  (π 0 * k - π 1 * (rho * k)) * Real.log (π 0 / π 1)
    + (π 1 * a - π 4 * (rho * a)) * Real.log (π 1 / π 4)
    + (π 1 * b - π 3 * (rho * b)) * Real.log (π 1 / π 3)
    + (π 3 * c - π 4 * (rho * c)) * Real.log (π 3 / π 4)
    + (π 4 * d - π 0 * (rho * d)) * Real.log (π 4 / π 0)
    + (π 1 * e - π 2 * (rho * e)) * Real.log (π 1 / π 2)
    + (π 2 * g - π 0 * (rho * g)) * Real.log (π 2 / π 0)

lemma sigmaCTMC_canonical_decomp {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ) (hπ : ∀ i, 0 < π i) :
    sigmaCTMC π (canonicalHiddenW k a b c d e g rho)
      = (canonicalForwardActivity π k a b c d e g -
            canonicalReverseFlux π k a b c d e g rho) * Real.log (1 / rho)
        + canonicalForwardLogTerm π k a b c d e g rho := by
  unfold sigmaCTMC
  simp (config := {decide := true}) only [Fin.sum_univ_five, reverseW, canonicalHiddenW,
    ite_true, ite_false, mul_zero, zero_mul, add_zero, zero_add]
  rw [log_forward_ratio (hπ 0) (hπ 1) hk hrho,
    log_reverse_ratio (hπ 0) (hπ 1) hk hrho,
    log_forward_ratio (hπ 1) (hπ 4) ha hrho,
    log_reverse_ratio (hπ 1) (hπ 4) ha hrho,
    log_forward_ratio (hπ 1) (hπ 3) hb hrho,
    log_reverse_ratio (hπ 1) (hπ 3) hb hrho,
    log_forward_ratio (hπ 3) (hπ 4) hc hrho,
    log_reverse_ratio (hπ 3) (hπ 4) hc hrho,
    log_forward_ratio (hπ 4) (hπ 0) hd hrho,
    log_reverse_ratio (hπ 4) (hπ 0) hd hrho,
    log_forward_ratio (hπ 1) (hπ 2) he hrho,
    log_reverse_ratio (hπ 1) (hπ 2) he hrho,
    log_forward_ratio (hπ 2) (hπ 0) hg hrho,
    log_reverse_ratio (hπ 2) (hπ 0) hg hrho]
  unfold canonicalForwardActivity canonicalReverseFlux canonicalForwardLogTerm
  ring

lemma canonicalPi0_pos {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (i : Fin 5) :
    0 < canonicalPi0 k a b c d e g i := by
  fin_cases i <;>
    simp [canonicalPi0, BlindL2.bcPi0, BlindL2.bcPi1, BlindL2.bcPi2, BlindL2.bcPi3,
      BlindL2.bcPi4, BlindL2.bcW0, BlindL2.bcW1, BlindL2.bcW2, BlindL2.bcW3, BlindL2.bcW4,
      BlindL2.bcDen]
  all_goals positivity

lemma canonicalForwardActivity_pi0_eq_bcAHidden {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) :
    BlindL2.bcAHidden k a b c d e g
      = canonicalForwardActivity (canonicalPi0 k a b c d e g) k a b c d e g := by
  have hD : BlindL2.bcDen k a b c d e g ≠ 0 :=
    (BlindL2.bc_den_pos hk ha hb hc hd he hg).ne'
  rw [BlindL2.bc_AHidden_eq_flux hD]
  simp (config := {decide := true}) only [canonicalForwardActivity, canonicalPi0,
    BlindL2.bcPi0, BlindL2.bcPi1, BlindL2.bcPi2, BlindL2.bcPi3, BlindL2.bcPi4,
    BlindL2.bcW0, BlindL2.bcW1, BlindL2.bcW2, BlindL2.bcW3, BlindL2.bcW4,
    ite_true, ite_false]
  field_simp [hD]
  ring

lemma sigmaCTMC_canonical_asymptotic {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (π : ℝ → Fin 5 → ℝ)
    (hπpos : ∀ rho : ℝ, 0 < rho → ∀ i, 0 < π rho i)
    (hπsum : ∀ rho : ℝ, 0 < rho → ∑ i : Fin 5, π rho i = 1)
    (hstat : ∀ rho : ℝ, 0 < rho →
      ∀ j : Fin 5, ∑ i : Fin 5, π rho i * canonicalHiddenW k a b c d e g rho i j = 0) :
    Tendsto (fun rho : ℝ => sigmaCTMC (π rho) (canonicalHiddenW k a b c d e g rho) /
        Real.log (1 / rho)) (nhdsWithin (0 : ℝ) (Set.Ioi 0))
      (𝓝 (BlindL2.bcAHidden k a b c d e g)) := by
  let l := nhdsWithin (0 : ℝ) (Set.Ioi 0)
  have hpi : ∀ i : Fin 5, Tendsto (fun rho : ℝ => π rho i) l
      (𝓝 (canonicalPi0 k a b c d e g i)) := fun i =>
    canonicalStationary_tendsto_pi0 hk ha hb hc hd he hg π hπsum hstat i
  have hrho : Tendsto (fun rho : ℝ => rho) l (𝓝 0) :=
    (continuous_id.continuousAt (x := (0 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
  have hL : Tendsto (fun rho : ℝ => Real.log (1 / rho)) l atTop := by
    have h1 : Tendsto (fun rho : ℝ => (rho : ℝ)⁻¹) l atTop := tendsto_inv_nhdsGT_zero
    have h1' : Tendsto (fun rho : ℝ => 1 / rho) l atTop := by simpa [one_div] using h1
    exact Real.tendsto_log_atTop.comp h1'
  have hinvL : Tendsto (fun rho : ℝ => (Real.log (1 / rho))⁻¹) l (𝓝 0) :=
    hL.inv_tendsto_atTop
  have hgt0 : ∀ᶠ rho in l, 0 < rho := self_mem_nhdsWithin
  have hlt1 : ∀ᶠ rho in l, rho < 1 :=
    nhdsWithin_le_nhds (isOpen_Iio.mem_nhds (by norm_num : (0 : ℝ) ∈ Set.Iio (1 : ℝ)))
  have hev : ∀ᶠ rho in l, 0 < rho ∧ rho < 1 := hgt0.and hlt1
  have hterm : ∀ (j : Fin 5) (r : ℝ),
      Tendsto (fun rho : ℝ => π rho j * (rho * r)) l (𝓝 0) := by
    intro j r
    have := (hpi j).mul (hrho.mul_const r)
    simpa using this
  have hF : Tendsto (fun rho : ℝ => canonicalForwardActivity (π rho) k a b c d e g) l
      (𝓝 (canonicalForwardActivity (canonicalPi0 k a b c d e g) k a b c d e g)) := by
    have h := ((((((hpi 0).mul_const k).add ((hpi 1).mul_const a)).add
      ((hpi 1).mul_const b)).add ((hpi 3).mul_const c)).add
      ((hpi 4).mul_const d)).add (((hpi 1).mul_const e).add ((hpi 2).mul_const g))
    simpa [canonicalForwardActivity, add_assoc] using h
  have hR : Tendsto (fun rho : ℝ => canonicalReverseFlux (π rho) k a b c d e g rho) l (𝓝 0) := by
    have h := (((((((hterm 1 k).add (hterm 4 a)).add (hterm 3 b)).add (hterm 4 c)).add
      (hterm 0 d)).add (hterm 2 e)).add (hterm 0 g))
    simpa [canonicalReverseFlux] using h
  have hpi0pos := canonicalPi0_pos (k := k) (a := a) (b := b) (c := c) (d := d)
    (e := e) (g := g) hk ha hb hc hd he hg
  have hlogterm : ∀ (i j : Fin 5) (r : ℝ),
      Tendsto (fun rho : ℝ =>
          (π rho i * r - π rho j * (rho * r)) * Real.log (π rho i / π rho j)) l
        (𝓝 ((canonicalPi0 k a b c d e g i * r) *
          Real.log (canonicalPi0 k a b c d e g i / canonicalPi0 k a b c d e g j))) := by
    intro i j r
    have hcoef : Tendsto (fun rho : ℝ => π rho i * r - π rho j * (rho * r)) l
        (𝓝 (canonicalPi0 k a b c d e g i * r - 0)) :=
      ((hpi i).mul_const r).sub (hterm j r)
    have hratio : Tendsto (fun rho : ℝ => π rho i / π rho j) l
        (𝓝 (canonicalPi0 k a b c d e g i / canonicalPi0 k a b c d e g j)) :=
      (hpi i).div (hpi j) (hpi0pos j).ne'
    have hlog := hratio.log (div_pos (hpi0pos i) (hpi0pos j)).ne'
    have := hcoef.mul hlog
    simpa using this
  have hFlog : Tendsto (fun rho : ℝ => canonicalForwardLogTerm (π rho) k a b c d e g rho) l
      (𝓝 (canonicalForwardLogTerm (canonicalPi0 k a b c d e g) k a b c d e g 0)) := by
    have h := ((((((hlogterm 0 1 k).add (hlogterm 1 4 a)).add (hlogterm 1 3 b)).add
      (hlogterm 3 4 c)).add (hlogterm 4 0 d)).add (hlogterm 1 2 e)).add (hlogterm 2 0 g)
    simpa [canonicalForwardLogTerm, add_assoc] using h
  have hFlog_div : Tendsto (fun rho : ℝ =>
      canonicalForwardLogTerm (π rho) k a b c d e g rho / Real.log (1 / rho)) l (𝓝 0) := by
    have := hFlog.mul hinvL
    simpa [div_eq_mul_inv] using this
  have hev_eq : ∀ᶠ rho in l,
      sigmaCTMC (π rho) (canonicalHiddenW k a b c d e g rho) / Real.log (1 / rho)
        = (canonicalForwardActivity (π rho) k a b c d e g
            - canonicalReverseFlux (π rho) k a b c d e g rho)
          + canonicalForwardLogTerm (π rho) k a b c d e g rho / Real.log (1 / rho) := by
    filter_upwards [hev] with rho hcase
    rcases hcase with ⟨hpos, hlt1⟩
    have hLpos : 0 < Real.log (1 / rho) := by
      apply Real.log_pos
      rw [lt_div_iff₀ hpos]
      linarith
    rw [sigmaCTMC_canonical_decomp hk ha hb hc hd he hg hpos (π rho) (hπpos rho hpos)]
    field_simp [hLpos.ne']
  have hcomb : Tendsto (fun rho : ℝ =>
      (canonicalForwardActivity (π rho) k a b c d e g
          - canonicalReverseFlux (π rho) k a b c d e g rho)
        + canonicalForwardLogTerm (π rho) k a b c d e g rho / Real.log (1 / rho)) l
      (𝓝 (canonicalForwardActivity (canonicalPi0 k a b c d e g) k a b c d e g - 0 + 0)) :=
    (hF.sub hR).add hFlog_div
  have hev_eq' : (fun rho : ℝ =>
        (canonicalForwardActivity (π rho) k a b c d e g
            - canonicalReverseFlux (π rho) k a b c d e g rho)
          + canonicalForwardLogTerm (π rho) k a b c d e g rho / Real.log (1 / rho))
      =ᶠ[l] (fun rho : ℝ => sigmaCTMC (π rho) (canonicalHiddenW k a b c d e g rho) /
        Real.log (1 / rho)) :=
    hev_eq.mono (fun rho h => h.symm)
  have hsig := Filter.Tendsto.congr' hev_eq' hcomb
  rw [canonicalForwardActivity_pi0_eq_bcAHidden hk ha hb hc hd he hg]
  simpa using hsig


end BlindL3
