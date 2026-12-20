module

public import LeanL2.DBlockBounds

/-!
# L3 point 3: asymptotic analysis of the observed rate `R_obs`

This file contains the block-by-block estimates for `canonicalRObs` as
`rho -> 0`, leading to `R_obs / log(1/rho) -> bcAObs` and finally
`R_obs / sigma -> kappa`.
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

lemma canonicalPsi_AD_DA_eq {k a b c d e g rho : ℝ} (t : ℝ) :
    canonicalPsi k a b c d e g rho Edge.AD Edge.DA t
      = canonicalKernelDA a b c d rho t := by
  simp [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi, canonicalPhiD, canonicalKernelDA]

lemma integral_canonicalPsi_AD_DA {k a b c d e g rho : ℝ} :
    (∫ t in Set.Ioi (0 : ℝ), canonicalPsi k a b c d e g rho Edge.AD Edge.DA t)
      = ∫ t in Set.Ioi (0 : ℝ), canonicalKernelDA a b c d rho t := by
  apply MeasureTheory.setIntegral_congr_fun measurableSet_Ioi
  intro t _
  exact canonicalPsi_AD_DA_eq t

lemma integral_canonicalPsi_AD_DB {k a b c d e g rho : ℝ} :
    (∫ t in Set.Ioi (0 : ℝ), canonicalPsi k a b c d e g rho Edge.AD Edge.DB t)
      = ∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t := by
  apply MeasureTheory.setIntegral_congr_fun measurableSet_Ioi
  intro t _
  exact canonicalPsi_AD_DB_eq t

lemma integral_canonicalPsi_AD_DA_add_DB {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) :
    (∫ t in Set.Ioi (0 : ℝ), canonicalPsi k a b c d e g rho Edge.AD Edge.DA t)
      + (∫ t in Set.Ioi (0 : ℝ), canonicalPsi k a b c d e g rho Edge.AD Edge.DB t) = 1 := by
  have hrow := canonicalPsi_row_integral hk ha hb hc hd he hg hrho Edge.AD
  rw [sum_edge_univ] at hrow
  simp only [edgeP] at hrow
  simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
    canonicalPhiD, ite_true, ite_false] at hrow
  simp only [integral_zero, zero_add] at hrow
  rw [integral_canonicalPsi_AD_DA, integral_canonicalPsi_AD_DB]
  exact hrow

lemma integral_canonicalKernelDB_eq_one_sub_DA {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) :
    (∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t)
      = 1 - ∫ t in Set.Ioi (0 : ℝ), canonicalKernelDA a b c d rho t := by
  have h := integral_canonicalPsi_AD_DA_add_DB hk ha hb hc hd he hg hrho
  rw [integral_canonicalPsi_AD_DA, integral_canonicalPsi_AD_DB] at h
  linarith

lemma integral_canonicalPsi_AD_DA_le_flux {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hπ : ∀ i, 0 < π i)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0) :
    (∫ t in Set.Ioi (0 : ℝ), canonicalPsi k a b c d e g rho Edge.AD Edge.DA t)
      ≤ canonicalFlux π k a b c d e g rho Edge.DA
          / canonicalFlux π k a b c d e g rho Edge.AD := by
  have hstatD := edgeFlux_stationary_prevD ha hb hc hd hrho π hstat Edge.DA rfl
  have hterm_nonneg : ∀ u : Edge, 0 ≤ canonicalFlux π k a b c d e g rho u *
      edgeP (canonicalPsi k a b c d e g rho) u Edge.DA := by
    intro u
    apply mul_nonneg
    · exact (canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ u).le
    · unfold edgeP
      apply MeasureTheory.setIntegral_nonneg measurableSet_Ioi
      intro t ht
      exact canonicalPsi_nonneg hk ha hb hc hd he hg hrho u Edge.DA (le_of_lt ht)
  have hsingle := Finset.single_le_sum (s := Finset.univ)
    (f := fun u : Edge => canonicalFlux π k a b c d e g rho u *
      edgeP (canonicalPsi k a b c d e g rho) u Edge.DA)
    (fun u _ => hterm_nonneg u) (Finset.mem_univ Edge.AD)
  rw [hstatD] at hsingle
  have hADpos : 0 < canonicalFlux π k a b c d e g rho Edge.AD :=
    canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ Edge.AD
  have hsingle' : canonicalFlux π k a b c d e g rho Edge.AD *
      (∫ t in Set.Ioi (0 : ℝ), canonicalPsi k a b c d e g rho Edge.AD Edge.DA t)
      ≤ canonicalFlux π k a b c d e g rho Edge.DA := by
    simpa [edgeP] using hsingle
  exact (le_div_iff₀ hADpos).mpr (by simpa [mul_comm] using hsingle')

lemma continuous_canonicalPhaseKernel (a b c d rho : ℝ) (v r : Fin 2 → ℝ) :
    Continuous fun t : ℝ => canonicalPhaseKernel a b c d rho v r t := by
  unfold canonicalPhaseKernel phaseKernel2
  fun_prop

lemma integrableOn_one_add_sq_mul_exp_neg {mu : ℝ} (hmu : 0 < mu) :
    IntegrableOn (fun t : ℝ => (1 + t) ^ 2 * Real.exp (-mu * t)) (Set.Ioi 0) := by
  have h0 : IntegrableOn (fun t : ℝ => Real.exp (-mu * t) * 1) (Set.Ioi 0) :=
    integrableOn_exp_mul_const (-mu) 1 (by linarith)
  have h1 : IntegrableOn (fun t : ℝ => t * (Real.exp (-mu * t) * 1)) (Set.Ioi 0) :=
    integrableOn_time_mul_exp_mul_const (-mu) 1 (by linarith)
  have h2 : IntegrableOn (fun t : ℝ => t ^ 2 * Real.exp (-mu * t)) (Set.Ioi 0) :=
    integrableOn_sq_mul_exp_neg hmu
  have hcomb : IntegrableOn (fun t : ℝ =>
      Real.exp (-mu * t) * 1 + 2 * (t * (Real.exp (-mu * t) * 1))
        + t ^ 2 * Real.exp (-mu * t)) (Set.Ioi 0) :=
    (h0.add (h1.const_mul 2)).add h2
  refine hcomb.congr_fun ?_ measurableSet_Ioi
  intro t _
  ring

noncomputable def dB (a b c d : ℝ) : ℝ := 2 * c + a + b + d
noncomputable def dMu (a b c d : ℝ) : ℝ := c * d / dB a b c d
noncomputable def dLogDB (a b c d : ℝ) : ℝ :=
  max (|Real.log d| + 2 * dB a b c d) (|Real.log (a / (a + b) * d)| + dB a b c d)
noncomputable def dLogBA (a b c d : ℝ) : ℝ :=
  max (|Real.log (a + b)| + 2 * dB a b c d) (|Real.log a| + dB a b c d)
noncomputable def dLogMax (a b c d : ℝ) : ℝ := max (dLogDB a b c d) (dLogBA a b c d)

lemma dB_pos {a b c d : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    0 < dB a b c d := by
  unfold dB; positivity

lemma dMu_pos {a b c d : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    0 < dMu a b c d := by
  unfold dMu
  exact div_pos (mul_pos hc hd) (dB_pos ha hb hc hd)

lemma dLogDB_nonneg {a b c d : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    0 ≤ dLogDB a b c d := by
  have hB := dB_pos ha hb hc hd
  unfold dLogDB
  apply le_trans (by positivity : 0 ≤ |Real.log d| + 2 * dB a b c d) (le_max_left _ _)

lemma dLogBA_nonneg {a b c d : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    0 ≤ dLogBA a b c d := by
  have hB := dB_pos ha hb hc hd
  unfold dLogBA
  apply le_trans (by positivity : 0 ≤ |Real.log (a + b)| + 2 * dB a b c d) (le_max_left _ _)

lemma dLogMax_nonneg {a b c d : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    0 ≤ dLogMax a b c d := by
  unfold dLogMax
  exact le_trans (dLogDB_nonneg ha hb hc hd) (le_max_left _ _)

lemma abs_log_canonicalKernelDB_le' {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) {t : ℝ} (ht : 0 ≤ t) :
    |Real.log (canonicalKernelDB a b c d rho t)| ≤ dLogDB a b c d * (1 + t) := by
  obtain ⟨hlo, hhi⟩ := canonicalKernelDB_bounds ha hb hc hd hrho hrho1 ht
  have hB : 0 ≤ dB a b c d := (dB_pos ha hb hc hd).le
  have hmu : 0 ≤ dMu a b c d := (dMu_pos ha hb hc hd).le
  have hcf : 0 < a / (a + b) * d := by positivity
  have hres := abs_log_le_of_bounds (x := canonicalKernelDB a b c d rho t)
    (c := a / (a + b) * d) (A := d) (B := dB a b c d) (mu := dMu a b c d)
    hcf hd hB hmu ht (by simpa [dB, dMu] using hlo) (by simpa [dB, dMu] using hhi)
  simpa [dLogDB] using hres

lemma abs_log_canonicalPhaseKernelBA_le' {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) {t : ℝ} (ht : 0 ≤ t) :
    |Real.log (canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t)|
      ≤ dLogBA a b c d * (1 + t) := by
  obtain ⟨hlo, hhi⟩ := canonicalPhaseKernelBA_bounds ha hb hc hd hrho hrho1 ht
  have hB : 0 ≤ dB a b c d := (dB_pos ha hb hc hd).le
  have hmu : 0 ≤ dMu a b c d := (dMu_pos ha hb hc hd).le
  have hres := abs_log_le_of_bounds (x := canonicalPhaseKernel a b c d rho canonicalEntryB
      (canonicalExitA a b 1) t)
    (c := a) (A := a + b) (B := dB a b c d) (mu := dMu a b c d)
    ha (by positivity) hB hmu ht (by simpa [dB, dMu] using hlo) (by simpa [dB, dMu] using hhi)
  simpa [dLogBA] using hres

lemma canonicalKernelDB_pos {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) {t : ℝ} (ht : 0 < t) :
    0 < canonicalKernelDB a b c d rho t := by
  have h := (canonicalKernelDB_bounds ha hb hc hd hrho hrho1 (le_of_lt ht)).1
  have hpos : 0 < a / (a + b) * d * Real.exp (-dB a b c d * t) := by
    unfold dB; positivity
  exact lt_of_lt_of_le hpos (by simpa [dB] using h)

lemma canonicalPhaseKernelBA_pos {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) {t : ℝ} (ht : 0 < t) :
    0 < canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t := by
  have h := (canonicalPhaseKernelBA_bounds ha hb hc hd hrho hrho1 (le_of_lt ht)).1
  have hpos : 0 < a * Real.exp (-dB a b c d * t) := by
    unfold dB; positivity
  exact lt_of_lt_of_le hpos (by simpa [dB] using h)

lemma canonicalEKL_AD_DA_eq {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ) (hπ : ∀ i, 0 < π i) :
    canonicalEKL π k a b c d e g rho Edge.AD Edge.DA
      = (∫ t in Set.Ioi (0 : ℝ), canonicalPsi k a b c d e g rho Edge.AD Edge.DA t)
        * Real.log (canonicalFlux π k a b c d e g rho Edge.DA /
            canonicalFlux π k a b c d e g rho Edge.AD) := by
  unfold canonicalEKL edgeKLIntegral
  set ψ := canonicalPsi k a b c d e g rho
  set fl := canonicalFlux π k a b c d e g rho
  have hAD : fl Edge.AD ≠ 0 :=
    (canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ Edge.AD).ne'
  have hDA : fl Edge.DA ≠ 0 :=
    (canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ Edge.DA).ne'
  have hcongr : ∀ t ∈ Set.Ioi (0 : ℝ),
      ψ Edge.AD Edge.DA t * Real.log (ψ Edge.AD Edge.DA t /
        revKernel fl Edge.rev ψ Edge.AD Edge.DA t)
      = ψ Edge.AD Edge.DA t * Real.log (fl Edge.DA / fl Edge.AD) := by
    intro t _
    have hrev : revKernel fl Edge.rev ψ Edge.AD Edge.DA t
        = (fl Edge.AD / fl Edge.DA) * ψ Edge.AD Edge.DA t := by
      simp [revKernel, Edge.rev]
    rw [hrev]
    by_cases hψ : ψ Edge.AD Edge.DA t = 0
    · simp [hψ]
    · have hratio : ψ Edge.AD Edge.DA t /
          ((fl Edge.AD / fl Edge.DA) * ψ Edge.AD Edge.DA t) = fl Edge.DA / fl Edge.AD := by
        field_simp [hψ, hAD, hDA]
      rw [hratio]
  rw [MeasureTheory.setIntegral_congr_fun measurableSet_Ioi hcongr,
    MeasureTheory.integral_mul_const]

lemma canonicalEKL_BD_DB_eq {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ) (hπ : ∀ i, 0 < π i) :
    canonicalEKL π k a b c d e g rho Edge.BD Edge.DB
      = (∫ t in Set.Ioi (0 : ℝ), canonicalPsi k a b c d e g rho Edge.BD Edge.DB t)
        * Real.log (canonicalFlux π k a b c d e g rho Edge.DB /
            canonicalFlux π k a b c d e g rho Edge.BD) := by
  unfold canonicalEKL edgeKLIntegral
  set ψ := canonicalPsi k a b c d e g rho
  set fl := canonicalFlux π k a b c d e g rho
  have hBD : fl Edge.BD ≠ 0 :=
    (canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ Edge.BD).ne'
  have hDB : fl Edge.DB ≠ 0 :=
    (canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ Edge.DB).ne'
  have hcongr : ∀ t ∈ Set.Ioi (0 : ℝ),
      ψ Edge.BD Edge.DB t * Real.log (ψ Edge.BD Edge.DB t /
        revKernel fl Edge.rev ψ Edge.BD Edge.DB t)
      = ψ Edge.BD Edge.DB t * Real.log (fl Edge.DB / fl Edge.BD) := by
    intro t _
    have hrev : revKernel fl Edge.rev ψ Edge.BD Edge.DB t
        = (fl Edge.BD / fl Edge.DB) * ψ Edge.BD Edge.DB t := by
      simp [revKernel, Edge.rev]
    rw [hrev]
    by_cases hψ : ψ Edge.BD Edge.DB t = 0
    · simp [hψ]
    · have hratio : ψ Edge.BD Edge.DB t /
          ((fl Edge.BD / fl Edge.DB) * ψ Edge.BD Edge.DB t) = fl Edge.DB / fl Edge.BD := by
        field_simp [hψ, hBD, hDB]
      rw [hratio]
  rw [MeasureTheory.setIntegral_congr_fun measurableSet_Ioi hcongr,
    MeasureTheory.integral_mul_const]

lemma integral_canonicalPsi_le_one {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (u v : Edge) :
    (∫ t in Set.Ioi (0 : ℝ), canonicalPsi k a b c d e g rho u v t) ≤ 1 := by
  have hrow := canonicalPsi_row_integral hk ha hb hc hd he hg hrho u
  have hnonneg : ∀ f : Edge, 0 ≤ edgeP (canonicalPsi k a b c d e g rho) u f := by
    intro f
    unfold edgeP
    apply MeasureTheory.setIntegral_nonneg measurableSet_Ioi
    intro t ht
    exact canonicalPsi_nonneg hk ha hb hc hd he hg hrho u f (le_of_lt ht)
  have hsingle := Finset.single_le_sum (s := Finset.univ)
    (f := fun f : Edge => edgeP (canonicalPsi k a b c d e g rho) u f)
    (fun f _ => hnonneg f) (Finset.mem_univ v)
  rw [hrow] at hsingle
  simpa [edgeP] using hsingle

lemma abs_kernelDB_mul_log_le {a b c d rho r Cr : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) (hr : 0 < r) (hCr0 : 0 ≤ Cr) (hlogr : |Real.log r| ≤ Cr)
    {t : ℝ} (ht : 0 < t) :
    |canonicalKernelDB a b c d rho t *
      Real.log (canonicalKernelDB a b c d rho t /
        (r * canonicalPhaseKernel a b c d rho canonicalEntryB
          (canonicalExitA a b 1) t))|
      ≤ (d * (1 + 2 * dB a b c d)) * (2 * dLogMax a b c d + Cr) *
          ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t)) := by
  set B := dB a b c d
  set mu := dMu a b c d
  have hBpos := dB_pos ha hb hc hd
  have hmu := dMu_pos ha hb hc hd
  have hClog := dLogMax_nonneg ha hb hc hd
  have ht0 : 0 ≤ t := le_of_lt ht
  have hfpos := canonicalKernelDB_pos ha hb hc hd hrho hrho1 ht
  have hKpos := canonicalPhaseKernelBA_pos ha hb hc hd hrho hrho1 ht
  have hlog_split : Real.log (canonicalKernelDB a b c d rho t /
        (r * canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t))
      = Real.log (canonicalKernelDB a b c d rho t)
        - Real.log (canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t)
        - Real.log r := by
    rw [Real.log_div hfpos.ne' (mul_pos hr hKpos).ne', Real.log_mul hr.ne' hKpos.ne']
    ring
  have h1 := abs_log_canonicalKernelDB_le' ha hb hc hd hrho hrho1 ht0
  have h2 := abs_log_canonicalPhaseKernelBA_le' ha hb hc hd hrho hrho1 ht0
  have hlog_bound : |Real.log (canonicalKernelDB a b c d rho t /
        (r * canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t))|
      ≤ (2 * dLogMax a b c d + Cr) * (1 + t) := by
    rw [hlog_split]
    have htri : |Real.log (canonicalKernelDB a b c d rho t)
          - Real.log (canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t)
          - Real.log r|
        ≤ |Real.log (canonicalKernelDB a b c d rho t)|
          + |Real.log (canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t)|
          + |Real.log r| := by
      have h3 : |Real.log (canonicalKernelDB a b c d rho t)
            - Real.log (canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t)
            - Real.log r|
          = |(Real.log (canonicalKernelDB a b c d rho t)
              - Real.log (canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t))
              + (-Real.log r)| := by ring_nf
      rw [h3]
      calc
        |(Real.log (canonicalKernelDB a b c d rho t)
              - Real.log (canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t))
              + (-Real.log r)|
            ≤ |Real.log (canonicalKernelDB a b c d rho t)
                - Real.log (canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t)|
              + |-Real.log r| := abs_add_le _ _
        _ = |Real.log (canonicalKernelDB a b c d rho t)
                - Real.log (canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t)|
              + |Real.log r| := by rw [abs_neg]
        _ ≤ (|Real.log (canonicalKernelDB a b c d rho t)|
              + |Real.log (canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t)|)
              + |Real.log r| := by
              have := abs_sub (Real.log (canonicalKernelDB a b c d rho t))
                (Real.log (canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t))
              linarith
        _ = |Real.log (canonicalKernelDB a b c d rho t)|
              + |Real.log (canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t)|
              + |Real.log r| := by ring
    have h1' : |Real.log (canonicalKernelDB a b c d rho t)|
        ≤ dLogMax a b c d * (1 + t) :=
      le_trans h1 (mul_le_mul_of_nonneg_right (le_max_left _ _) (by positivity))
    have h2' : |Real.log (canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t)|
        ≤ dLogMax a b c d * (1 + t) :=
      le_trans h2 (mul_le_mul_of_nonneg_right (le_max_right _ _) (by positivity))
    have hsum : |Real.log (canonicalKernelDB a b c d rho t)|
          + |Real.log (canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t)|
          + |Real.log r|
        ≤ dLogMax a b c d * (1 + t) + dLogMax a b c d * (1 + t) + Cr := by
      linarith [h1', h2', hlogr]
    have hCrle : Cr ≤ Cr * (1 + t) := by nlinarith [ht0, hCr0]
    have hpos1t : 0 ≤ 1 + t := by linarith
    nlinarith [hsum, htri, hClog, hpos1t, hCrle]
  have hf_bound : canonicalKernelDB a b c d rho t
      ≤ d * (1 + 2 * B) * (1 + t) * Real.exp (-mu * t) := by
    have hb := (canonicalKernelDB_bounds ha hb hc hd hrho hrho1 ht0).2
    have hb' : canonicalKernelDB a b c d rho t
        ≤ d * ((1 + 2 * B * t) * Real.exp (-mu * t)) := by
      simpa [B, mu, dB, dMu] using hb
    have hBt_le : 1 + 2 * B * t ≤ (1 + 2 * B) * (1 + t) := by
      nlinarith [hBpos, ht0]
    calc
      canonicalKernelDB a b c d rho t
          ≤ d * ((1 + 2 * B * t) * Real.exp (-mu * t)) := hb'
      _ ≤ d * (((1 + 2 * B) * (1 + t)) * Real.exp (-mu * t)) := by
            apply mul_le_mul_of_nonneg_left _ hd.le
            exact mul_le_mul_of_nonneg_right hBt_le (Real.exp_pos _).le
      _ = d * (1 + 2 * B) * (1 + t) * Real.exp (-mu * t) := by ring
  have hnorm : |canonicalKernelDB a b c d rho t *
      Real.log (canonicalKernelDB a b c d rho t /
        (r * canonicalPhaseKernel a b c d rho canonicalEntryB
          (canonicalExitA a b 1) t))|
      = canonicalKernelDB a b c d rho t *
        |Real.log (canonicalKernelDB a b c d rho t /
          (r * canonicalPhaseKernel a b c d rho canonicalEntryB
            (canonicalExitA a b 1) t))| := by
    rw [abs_mul, abs_of_pos hfpos]
  rw [hnorm]
  have hprod := mul_le_mul hf_bound hlog_bound (abs_nonneg _) (by positivity)
  calc
    canonicalKernelDB a b c d rho t *
        |Real.log (canonicalKernelDB a b c d rho t /
          (r * canonicalPhaseKernel a b c d rho canonicalEntryB
            (canonicalExitA a b 1) t))|
        ≤ d * (1 + 2 * B) * (1 + t) * Real.exp (-mu * t)
            * ((2 * dLogMax a b c d + Cr) * (1 + t)) := hprod
    _ = (d * (1 + 2 * dB a b c d)) * (2 * dLogMax a b c d + Cr) *
          ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t)) := by
          simp only [B, mu]
          ring

lemma integrableOn_kernelDB_mul_log {a b c d rho r Cr : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) (hr : 0 < r) (hCr0 : 0 ≤ Cr) (hlogr : |Real.log r| ≤ Cr) :
    IntegrableOn (fun t : ℝ => canonicalKernelDB a b c d rho t *
      Real.log (canonicalKernelDB a b c d rho t /
        (r * canonicalPhaseKernel a b c d rho canonicalEntryB
          (canonicalExitA a b 1) t))) (Set.Ioi 0) := by
  have hpoly := integrableOn_one_add_sq_mul_exp_neg (dMu_pos ha hb hc hd)
  set Cmajor : ℝ := (d * (1 + 2 * dB a b c d)) * (2 * dLogMax a b c d + Cr)
  have hmajor : IntegrableOn (fun t : ℝ => Cmajor * ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t)))
      (Set.Ioi 0) := hpoly.const_mul Cmajor
  have hmeas_f : Measurable (fun t : ℝ => canonicalKernelDB a b c d rho t) :=
    (continuous_canonicalPhaseKernel a b c d rho (canonicalEntryA a b) (canonicalExitB d)).measurable
  have hmeas_K : Measurable (fun t : ℝ =>
      canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t) :=
    (continuous_canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1)).measurable
  have hmeas : AEStronglyMeasurable (fun t : ℝ => canonicalKernelDB a b c d rho t *
      Real.log (canonicalKernelDB a b c d rho t /
        (r * canonicalPhaseKernel a b c d rho canonicalEntryB
          (canonicalExitA a b 1) t))) (volume.restrict (Set.Ioi 0)) := by
    apply Measurable.aestronglyMeasurable
    apply Measurable.mul hmeas_f
    apply Real.measurable_log.comp
    exact hmeas_f.div (measurable_const.mul hmeas_K)
  refine hmajor.mono' hmeas ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
  rw [Real.norm_eq_abs]
  exact abs_kernelDB_mul_log_le ha hb hc hd hrho hrho1 hr hCr0 hlogr ht

lemma abs_integral_kernelDB_mul_log_le {a b c d rho r Cr : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) (hr : 0 < r) (hCr0 : 0 ≤ Cr) (hlogr : |Real.log r| ≤ Cr) :
    |∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t *
      Real.log (canonicalKernelDB a b c d rho t /
        (r * canonicalPhaseKernel a b c d rho canonicalEntryB
          (canonicalExitA a b 1) t))|
      ≤ (d * (1 + 2 * dB a b c d)) * (2 * dLogMax a b c d + Cr) *
          ∫ t in Set.Ioi (0 : ℝ), (1 + t) ^ 2 * Real.exp (-dMu a b c d * t) := by
  have hint := integrableOn_kernelDB_mul_log ha hb hc hd hrho hrho1 hr hCr0 hlogr
  have hpoly := integrableOn_one_add_sq_mul_exp_neg (dMu_pos ha hb hc hd)
  set Cmajor : ℝ := (d * (1 + 2 * dB a b c d)) * (2 * dLogMax a b c d + Cr)
  have hmajor : IntegrableOn (fun t : ℝ => Cmajor * ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t)))
      (Set.Ioi 0) := hpoly.const_mul Cmajor
  have hmono : (∫ t in Set.Ioi (0 : ℝ), |canonicalKernelDB a b c d rho t *
        Real.log (canonicalKernelDB a b c d rho t /
          (r * canonicalPhaseKernel a b c d rho canonicalEntryB
            (canonicalExitA a b 1) t))|)
      ≤ ∫ t in Set.Ioi (0 : ℝ), Cmajor * ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t)) := by
    apply MeasureTheory.integral_mono_ae hint.abs hmajor
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
    exact abs_kernelDB_mul_log_le ha hb hc hd hrho hrho1 hr hCr0 hlogr ht
  have hint_major : (∫ t in Set.Ioi (0 : ℝ),
      Cmajor * ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t)))
      = Cmajor * ∫ t in Set.Ioi (0 : ℝ), (1 + t) ^ 2 * Real.exp (-dMu a b c d * t) := by
    rw [MeasureTheory.integral_const_mul]
  calc
    |∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t *
      Real.log (canonicalKernelDB a b c d rho t /
        (r * canonicalPhaseKernel a b c d rho canonicalEntryB
          (canonicalExitA a b 1) t))|
        ≤ ∫ t in Set.Ioi (0 : ℝ), |canonicalKernelDB a b c d rho t *
          Real.log (canonicalKernelDB a b c d rho t /
            (r * canonicalPhaseKernel a b c d rho canonicalEntryB
              (canonicalExitA a b 1) t))| :=
          MeasureTheory.abs_integral_le_integral_abs
    _ ≤ ∫ t in Set.Ioi (0 : ℝ), Cmajor * ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t)) := hmono
    _ = Cmajor * ∫ t in Set.Ioi (0 : ℝ), (1 + t) ^ 2 * Real.exp (-dMu a b c d * t) := hint_major

lemma canonicalEKL_AD_DB_decomp {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (hrho1 : rho ≤ 1)
    (π : Fin 5 → ℝ) (hπ : ∀ i, 0 < π i)
    (hint : IntegrableOn (fun t : ℝ => canonicalKernelDB a b c d rho t *
      Real.log (canonicalKernelDB a b c d rho t /
        ((canonicalFlux π k a b c d e g rho Edge.BD /
            canonicalFlux π k a b c d e g rho Edge.DA) *
          canonicalPhaseKernel a b c d rho canonicalEntryB
            (canonicalExitA a b 1) t))) (Set.Ioi 0)) :
    canonicalEKL π k a b c d e g rho Edge.AD Edge.DB
      = Real.log (1 / rho)
          * (∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t)
        + ∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t *
            Real.log (canonicalKernelDB a b c d rho t /
              ((canonicalFlux π k a b c d e g rho Edge.BD /
                  canonicalFlux π k a b c d e g rho Edge.DA) *
                canonicalPhaseKernel a b c d rho canonicalEntryB
                  (canonicalExitA a b 1) t)) := by
  set f : ℝ → ℝ := fun t => canonicalKernelDB a b c d rho t
  set K : ℝ → ℝ := fun t => canonicalPhaseKernel a b c d rho canonicalEntryB
    (canonicalExitA a b 1) t
  set r : ℝ := canonicalFlux π k a b c d e g rho Edge.BD /
    canonicalFlux π k a b c d e g rho Edge.DA
  have hBDpos : 0 < canonicalFlux π k a b c d e g rho Edge.BD :=
    canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ Edge.BD
  have hDApos : 0 < canonicalFlux π k a b c d e g rho Edge.DA :=
    canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ Edge.DA
  have hrpos : 0 < r := div_pos hBDpos hDApos
  have hf_int : IntegrableOn f (Set.Ioi 0) :=
    integrableOn_canonicalPhaseKernel ha hb hc hd hrho
      (canonicalEntryA a b) (canonicalExitB d)
  have hrev : ∀ t : ℝ, revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
      (canonicalPsi k a b c d e g rho) Edge.AD Edge.DB t = r * (rho * K t) := by
    intro t
    have h1 : revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
        (canonicalPsi k a b c d e g rho) Edge.AD Edge.DB t
        = (canonicalFlux π k a b c d e g rho Edge.BD /
            canonicalFlux π k a b c d e g rho Edge.DA) *
            canonicalPsi k a b c d e g rho Edge.BD Edge.DA t := by
      simp [revKernel, Edge.rev]
    rw [h1]
    have h2 : canonicalPsi k a b c d e g rho Edge.BD Edge.DA t
        = rho * canonicalPhaseKernel a b c d rho canonicalEntryB
            (canonicalExitA a b 1) t :=
      canonicalPsi_BD_DA_eq ha hb hc hd hrho t
    rw [h2]
  have hcongr : ∀ t ∈ Set.Ioi (0 : ℝ),
      canonicalPsi k a b c d e g rho Edge.AD Edge.DB t *
        Real.log (canonicalPsi k a b c d e g rho Edge.AD Edge.DB t /
          revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
            (canonicalPsi k a b c d e g rho) Edge.AD Edge.DB t)
      = f t * Real.log (1 / rho) + f t * Real.log (f t / (r * K t)) := by
    intro t ht
    have hpsi : canonicalPsi k a b c d e g rho Edge.AD Edge.DB t = f t := by
      simpa [f] using canonicalPsi_AD_DB_eq (k := k) (a := a) (b := b) (c := c)
        (d := d) (e := e) (g := g) (rho := rho) t
    have hfpos := canonicalKernelDB_pos ha hb hc hd hrho hrho1 ht
    have hKpos := canonicalPhaseKernelBA_pos ha hb hc hd hrho hrho1 ht
    rw [hpsi, hrev t]
    have hratio : f t / (r * (rho * K t)) = (1 / rho) * (f t / (r * K t)) := by
      field_simp [hrho.ne', hrpos.ne', (mul_pos hrpos hKpos).ne', hKpos.ne', hfpos.ne']
    rw [hratio, Real.log_mul (by positivity) (by positivity)]
    ring
  unfold canonicalEKL edgeKLIntegral
  rw [MeasureTheory.setIntegral_congr_fun measurableSet_Ioi hcongr]
  rw [MeasureTheory.integral_add (hf_int.mul_const _) hint]
  rw [MeasureTheory.integral_mul_const]
  ring

lemma abs_psi_BD_DA_mul_log_le {k a b c d e g rho Cr : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (hrho1 : rho ≤ 1)
    (π : Fin 5 → ℝ) (hπ : ∀ i, 0 < π i)
    (hCr0 : 0 ≤ Cr)
    (hlogq : |Real.log (canonicalFlux π k a b c d e g rho Edge.AD /
      canonicalFlux π k a b c d e g rho Edge.DB)| ≤ Cr)
    (hL1 : 1 ≤ Real.log (1 / rho)) {t : ℝ} (ht : 0 < t) :
    |canonicalPsi k a b c d e g rho Edge.BD Edge.DA t *
      Real.log (canonicalPsi k a b c d e g rho Edge.BD Edge.DA t /
        revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
          (canonicalPsi k a b c d e g rho) Edge.BD Edge.DA t)|
      ≤ rho * Real.log (1 / rho) *
          ((a + b) * (1 + 2 * dB a b c d) * (1 + 2 * dLogMax a b c d + Cr) *
            ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t))) := by
  set K : ℝ → ℝ := fun t => canonicalPhaseKernel a b c d rho canonicalEntryB
    (canonicalExitA a b 1) t
  set f : ℝ → ℝ := fun t => canonicalKernelDB a b c d rho t
  set q : ℝ := canonicalFlux π k a b c d e g rho Edge.AD /
    canonicalFlux π k a b c d e g rho Edge.DB
  set B := dB a b c d
  set mu := dMu a b c d
  set L := Real.log (1 / rho)
  have hBpos := dB_pos ha hb hc hd
  have hmu := dMu_pos ha hb hc hd
  have hClog := dLogMax_nonneg ha hb hc hd
  have hL0 : 0 ≤ L := by linarith
  have hADpos : 0 < canonicalFlux π k a b c d e g rho Edge.AD :=
    canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ Edge.AD
  have hDBpos : 0 < canonicalFlux π k a b c d e g rho Edge.DB :=
    canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ Edge.DB
  have hqpos : 0 < q := div_pos hADpos hDBpos
  have hfpos := canonicalKernelDB_pos ha hb hc hd hrho hrho1 ht
  have hKpos := canonicalPhaseKernelBA_pos ha hb hc hd hrho hrho1 ht
  have ht0 : 0 ≤ t := le_of_lt ht
  have hpsi : canonicalPsi k a b c d e g rho Edge.BD Edge.DA t = rho * K t := by
    simpa [K] using canonicalPsi_BD_DA_eq (k := k) (a := a) (b := b) (c := c)
      (d := d) (e := e) (g := g) (rho := rho) ha hb hc hd hrho t
  have hrev : revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
      (canonicalPsi k a b c d e g rho) Edge.BD Edge.DA t = q * f t := by
    have h1 : revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
        (canonicalPsi k a b c d e g rho) Edge.BD Edge.DA t
        = (canonicalFlux π k a b c d e g rho Edge.AD /
            canonicalFlux π k a b c d e g rho Edge.DB) *
            canonicalPsi k a b c d e g rho Edge.AD Edge.DB t := by
      simp [revKernel, Edge.rev]
    rw [h1]
    have h2 : canonicalPsi k a b c d e g rho Edge.AD Edge.DB t = f t := by
      simpa [f] using canonicalPsi_AD_DB_eq (k := k) (a := a) (b := b) (c := c)
        (d := d) (e := e) (g := g) (rho := rho) t
    rw [h2]
  set C1 : ℝ := 2 * dLogMax a b c d + Cr
  have hC1_nonneg : 0 ≤ C1 := by
    have := dLogMax_nonneg ha hb hc hd
    unfold C1; linarith
  have hlog_split : Real.log ((rho * K t) / (q * f t))
      = -L + Real.log (K t) - Real.log q - Real.log (f t) := by
    rw [Real.log_div (mul_pos hrho hKpos).ne' (mul_pos hqpos hfpos).ne',
      Real.log_mul hrho.ne' hKpos.ne', Real.log_mul hqpos.ne' hfpos.ne']
    rw [show Real.log rho = -L by
      unfold L
      rw [one_div, Real.log_inv, neg_neg]]
    ring
  have h1 := abs_log_canonicalKernelDB_le' ha hb hc hd hrho hrho1 ht0
  have h2 := abs_log_canonicalPhaseKernelBA_le' ha hb hc hd hrho hrho1 ht0
  have h1' : |Real.log (canonicalKernelDB a b c d rho t)|
      ≤ dLogMax a b c d * (1 + t) :=
    le_trans h1 (mul_le_mul_of_nonneg_right (le_max_left _ _) (by positivity))
  have h2' : |Real.log (canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t)|
      ≤ dLogMax a b c d * (1 + t) :=
    le_trans h2 (mul_le_mul_of_nonneg_right (le_max_right _ _) (by positivity))
  have hlog_bound : |Real.log ((rho * K t) / (q * f t))| ≤ (L + C1) * (1 + t) := by
    rw [hlog_split]
    have htri : |-L + Real.log (K t) - Real.log q - Real.log (f t)|
        ≤ L + |Real.log (K t)| + |Real.log q| + |Real.log (f t)| := by
      have habs1 : |-L + Real.log (K t) - Real.log q - Real.log (f t)|
          = |(-L) + (Real.log (K t) + (-Real.log q) + (-Real.log (f t)))| := by ring_nf
      rw [habs1]
      calc
        |(-L) + (Real.log (K t) + (-Real.log q) + (-Real.log (f t)))|
            ≤ |-L| + |Real.log (K t) + (-Real.log q) + (-Real.log (f t))| := abs_add_le _ _
        _ = L + |Real.log (K t) + (-Real.log q) + (-Real.log (f t))| := by
              rw [abs_neg, abs_of_nonneg hL0]
        _ ≤ L + (|Real.log (K t)| + |-Real.log q| + |-Real.log (f t)|) := by
              have h3 : |Real.log (K t) + (-Real.log q) + (-Real.log (f t))|
                  ≤ |Real.log (K t) + (-Real.log q)| + |-Real.log (f t)| := abs_add_le _ _
              have h4 : |Real.log (K t) + (-Real.log q)|
                  ≤ |Real.log (K t)| + |-Real.log q| := abs_add_le _ _
              linarith
        _ = L + |Real.log (K t)| + |Real.log q| + |Real.log (f t)| := by
              rw [abs_neg, abs_neg]; ring
    have hsum : L + |Real.log (K t)| + |Real.log q| + |Real.log (f t)|
        ≤ L + dLogMax a b c d * (1 + t) + Cr + dLogMax a b c d * (1 + t) := by
      linarith [h1', h2', hlogq]
    have hgoal : L + dLogMax a b c d * (1 + t) + Cr + dLogMax a b c d * (1 + t)
        ≤ (L + C1) * (1 + t) := by
      unfold C1
      have hLle : L ≤ L * (1 + t) := by nlinarith [hL0, ht0]
      have hCrle : Cr ≤ Cr * (1 + t) := by nlinarith [hCr0, ht0]
      nlinarith [hLle, hCrle, ht0, hClog, hL0, hCr0]
    linarith
  have hK_bound : K t ≤ (a + b) * (1 + 2 * B) * (1 + t) * Real.exp (-mu * t) := by
    have hb := (canonicalPhaseKernelBA_bounds ha hb hc hd hrho hrho1 ht0).2
    have hb' : K t ≤ (a + b) * ((1 + 2 * B * t) * Real.exp (-mu * t)) := by
      simpa [K, B, mu, dB, dMu] using hb
    have hBt_le : 1 + 2 * B * t ≤ (1 + 2 * B) * (1 + t) := by nlinarith [hBpos, ht0]
    calc
      K t ≤ (a + b) * ((1 + 2 * B * t) * Real.exp (-mu * t)) := hb'
      _ ≤ (a + b) * (((1 + 2 * B) * (1 + t)) * Real.exp (-mu * t)) := by
            apply mul_le_mul_of_nonneg_left _ (by positivity)
            exact mul_le_mul_of_nonneg_right hBt_le (Real.exp_pos _).le
      _ = (a + b) * (1 + 2 * B) * (1 + t) * Real.exp (-mu * t) := by ring
  have hLC1 : L + C1 ≤ (1 + C1) * L := by nlinarith [hC1_nonneg, hL1]
  have hlog_bound' : |Real.log ((rho * K t) / (q * f t))| ≤ (1 + C1) * L * (1 + t) := by
    have hpos1t : 0 ≤ 1 + t := by linarith
    calc
      |Real.log ((rho * K t) / (q * f t))| ≤ (L + C1) * (1 + t) := hlog_bound
      _ ≤ ((1 + C1) * L) * (1 + t) := mul_le_mul_of_nonneg_right hLC1 hpos1t
      _ = (1 + C1) * L * (1 + t) := by ring
  have hphi : canonicalPsi k a b c d e g rho Edge.BD Edge.DA t = rho * K t := hpsi
  rw [hphi, hrev]
  have habs : |(rho * K t) * Real.log ((rho * K t) / (q * f t))|
      = rho * K t * |Real.log ((rho * K t) / (q * f t))| := by
    rw [abs_mul, abs_of_pos (mul_pos hrho hKpos)]
  rw [habs]
  have hprod := mul_le_mul (mul_le_mul_of_nonneg_left hK_bound hrho.le)
    hlog_bound' (abs_nonneg _) (by positivity)
  calc
    rho * K t * |Real.log ((rho * K t) / (q * f t))|
        ≤ (rho * ((a + b) * (1 + 2 * B) * (1 + t) * Real.exp (-mu * t)))
            * ((1 + C1) * L * (1 + t)) := hprod
    _ = rho * L * ((a + b) * (1 + 2 * dB a b c d) * (1 + 2 * dLogMax a b c d + Cr) *
          ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t))) := by
          simp only [B, mu, C1, L]
          ring

lemma abs_canonicalEKL_BD_DA_le {k a b c d e g rho Cr : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (hrho1 : rho ≤ 1)
    (π : Fin 5 → ℝ) (hπ : ∀ i, 0 < π i)
    (hCr0 : 0 ≤ Cr)
    (hlogq : |Real.log (canonicalFlux π k a b c d e g rho Edge.AD /
      canonicalFlux π k a b c d e g rho Edge.DB)| ≤ Cr)
    (hL1 : 1 ≤ Real.log (1 / rho)) :
    |canonicalEKL π k a b c d e g rho Edge.BD Edge.DA|
      ≤ rho * Real.log (1 / rho) *
          ((a + b) * (1 + 2 * dB a b c d)
            * (1 + 2 * dLogMax a b c d + Cr)
            * ∫ t in Set.Ioi (0 : ℝ), (1 + t) ^ 2 * Real.exp (-dMu a b c d * t)) := by
  set K : ℝ → ℝ := fun t => canonicalPhaseKernel a b c d rho canonicalEntryB
    (canonicalExitA a b 1) t
  set f : ℝ → ℝ := fun t => canonicalKernelDB a b c d rho t
  set L := Real.log (1 / rho)
  have hpoly := integrableOn_one_add_sq_mul_exp_neg (dMu_pos ha hb hc hd)
  set C : ℝ := rho * L * ((a + b) * (1 + 2 * dB a b c d) * (1 + 2 * dLogMax a b c d + Cr))
  have hmajor : IntegrableOn (fun t : ℝ => C * ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t)))
      (Set.Ioi 0) := hpoly.const_mul C
  have hmeas_K : Measurable (fun t : ℝ =>
      canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t) :=
    (continuous_canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1)).measurable
  have hmeas_f : Measurable (fun t : ℝ => canonicalKernelDB a b c d rho t) :=
    (continuous_canonicalPhaseKernel a b c d rho (canonicalEntryA a b) (canonicalExitB d)).measurable
  have hpsi_meas : Measurable (fun t : ℝ =>
      canonicalPsi k a b c d e g rho Edge.BD Edge.DA t) := by
    have : (fun t : ℝ => canonicalPsi k a b c d e g rho Edge.BD Edge.DA t)
        = fun t => rho * K t := by
      funext t
      simpa [K] using canonicalPsi_BD_DA_eq (k := k) (a := a) (b := b) (c := c)
        (d := d) (e := e) (g := g) (rho := rho) ha hb hc hd hrho t
    rw [this]
    exact measurable_const.mul hmeas_K
  have hrev_meas : Measurable (fun t : ℝ =>
      revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
        (canonicalPsi k a b c d e g rho) Edge.BD Edge.DA t) := by
    have : (fun t : ℝ => revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
        (canonicalPsi k a b c d e g rho) Edge.BD Edge.DA t)
        = fun t => (canonicalFlux π k a b c d e g rho Edge.AD /
            canonicalFlux π k a b c d e g rho Edge.DB) * f t := by
      funext t
      have h1 : revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
          (canonicalPsi k a b c d e g rho) Edge.BD Edge.DA t
          = (canonicalFlux π k a b c d e g rho Edge.AD /
              canonicalFlux π k a b c d e g rho Edge.DB) *
              canonicalPsi k a b c d e g rho Edge.AD Edge.DB t := by
        simp [revKernel, Edge.rev]
      rw [h1]
      have h2 : canonicalPsi k a b c d e g rho Edge.AD Edge.DB t = f t := by
        simpa [f] using canonicalPsi_AD_DB_eq (k := k) (a := a) (b := b) (c := c)
          (d := d) (e := e) (g := g) (rho := rho) t
      rw [h2]
    rw [this]
    exact measurable_const.mul hmeas_f
  have hmeas : AEStronglyMeasurable (fun t : ℝ =>
      canonicalPsi k a b c d e g rho Edge.BD Edge.DA t *
        Real.log (canonicalPsi k a b c d e g rho Edge.BD Edge.DA t /
          revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
            (canonicalPsi k a b c d e g rho) Edge.BD Edge.DA t))
      (volume.restrict (Set.Ioi 0)) := by
    apply Measurable.aestronglyMeasurable
    apply Measurable.mul hpsi_meas
    apply Real.measurable_log.comp
    exact hpsi_meas.div hrev_meas
  have hint : IntegrableOn (fun t : ℝ =>
      canonicalPsi k a b c d e g rho Edge.BD Edge.DA t *
        Real.log (canonicalPsi k a b c d e g rho Edge.BD Edge.DA t /
          revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
            (canonicalPsi k a b c d e g rho) Edge.BD Edge.DA t)) (Set.Ioi 0) := by
    refine hmajor.mono' hmeas ?_
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
    rw [Real.norm_eq_abs]
    have h := abs_psi_BD_DA_mul_log_le hk ha hb hc hd he hg hrho hrho1 π hπ hCr0 hlogq hL1 ht
    have hmul : C * ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t))
        = rho * L * ((a + b) * (1 + 2 * dB a b c d) * (1 + 2 * dLogMax a b c d + Cr) *
            ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t))) := by
      simp only [C]
      ring
    rw [hmul]
    exact h
  have hmono : (∫ t in Set.Ioi (0 : ℝ), |canonicalPsi k a b c d e g rho Edge.BD Edge.DA t *
        Real.log (canonicalPsi k a b c d e g rho Edge.BD Edge.DA t /
          revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
            (canonicalPsi k a b c d e g rho) Edge.BD Edge.DA t)|)
      ≤ ∫ t in Set.Ioi (0 : ℝ), C * ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t)) := by
    apply MeasureTheory.integral_mono_ae hint.abs hmajor
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
    have h := abs_psi_BD_DA_mul_log_le hk ha hb hc hd he hg hrho hrho1 π hπ hCr0 hlogq hL1 ht
    have hmul : C * ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t))
        = rho * L * ((a + b) * (1 + 2 * dB a b c d) * (1 + 2 * dLogMax a b c d + Cr) *
            ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t))) := by
      simp only [C]
      ring
    rw [hmul]
    exact h
  have hint_major : (∫ t in Set.Ioi (0 : ℝ), C * ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t)))
      = C * ∫ t in Set.Ioi (0 : ℝ), (1 + t) ^ 2 * Real.exp (-dMu a b c d * t) := by
    rw [MeasureTheory.integral_const_mul]
  unfold canonicalEKL edgeKLIntegral
  calc
    |∫ t in Set.Ioi (0 : ℝ), canonicalPsi k a b c d e g rho Edge.BD Edge.DA t *
      Real.log (canonicalPsi k a b c d e g rho Edge.BD Edge.DA t /
        revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
          (canonicalPsi k a b c d e g rho) Edge.BD Edge.DA t)|
        ≤ ∫ t in Set.Ioi (0 : ℝ), |canonicalPsi k a b c d e g rho Edge.BD Edge.DA t *
          Real.log (canonicalPsi k a b c d e g rho Edge.BD Edge.DA t /
            revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
              (canonicalPsi k a b c d e g rho) Edge.BD Edge.DA t)| :=
          MeasureTheory.abs_integral_le_integral_abs
    _ ≤ ∫ t in Set.Ioi (0 : ℝ), C * ((1 + t) ^ 2 * Real.exp (-dMu a b c d * t)) := hmono
    _ = C * ∫ t in Set.Ioi (0 : ℝ), (1 + t) ^ 2 * Real.exp (-dMu a b c d * t) := hint_major
    _ = rho * Real.log (1 / rho) *
          ((a + b) * (1 + 2 * dB a b c d)
            * (1 + 2 * dLogMax a b c d + Cr)
            * ∫ t in Set.Ioi (0 : ℝ), (1 + t) ^ 2 * Real.exp (-dMu a b c d * t)) := by
          simp only [C]
          ring

lemma tendsto_log_one_div_rho :
    Tendsto (fun rho : ℝ => Real.log (1 / rho)) (nhdsWithin (0 : ℝ) (Set.Ioi 0)) atTop := by
  have h1 : Tendsto (fun rho : ℝ => (rho : ℝ)⁻¹) (nhdsWithin (0 : ℝ) (Set.Ioi 0)) atTop :=
    tendsto_inv_nhdsGT_zero
  have h1' : Tendsto (fun rho : ℝ => 1 / rho) (nhdsWithin (0 : ℝ) (Set.Ioi 0)) atTop := by
    simpa [one_div] using h1
  exact Real.tendsto_log_atTop.comp h1'

lemma tendsto_log_div_inv_rho_div_log {c : ℝ → ℝ} {c0 : ℝ}
    (hc : Tendsto c (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (𝓝 c0)) (hc0 : 0 < c0) :
    Tendsto (fun rho : ℝ => Real.log (c rho / rho) / Real.log (1 / rho))
      (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (𝓝 1) := by
  let l := nhdsWithin (0 : ℝ) (Set.Ioi 0)
  have hL : Tendsto (fun rho : ℝ => Real.log (1 / rho)) l atTop := tendsto_log_one_div_rho
  have hinvL : Tendsto (fun rho : ℝ => (Real.log (1 / rho))⁻¹) l (𝓝 0) :=
    hL.inv_tendsto_atTop
  have hlogc : Tendsto (fun rho : ℝ => Real.log (c rho)) l (𝓝 (Real.log c0)) :=
    hc.log hc0.ne'
  have hdiv : Tendsto (fun rho : ℝ => Real.log (c rho) / Real.log (1 / rho)) l (𝓝 0) := by
    have := hlogc.mul hinvL
    simpa [div_eq_mul_inv] using this
  have hev_c : ∀ᶠ rho in l, 0 < c rho := hc.eventually (Ioi_mem_nhds hc0)
  have hev_rho : ∀ᶠ rho in l, 0 < rho := self_mem_nhdsWithin
  have hev_L : ∀ᶠ rho in l, 0 < Real.log (1 / rho) :=
    hL.eventually (eventually_gt_atTop 0)
  have hlim : Tendsto (fun rho : ℝ => 1 + Real.log (c rho) / Real.log (1 / rho)) l (𝓝 1) := by
    simpa using tendsto_const_nhds.add hdiv
  refine hlim.congr' ?_
  filter_upwards [hev_c, hev_rho, hev_L] with rho hcpos hrhpos hLpos
  have hL_eq : Real.log (1 / rho) = -Real.log rho := by
    rw [one_div, Real.log_inv]
  have hne : -Real.log rho ≠ 0 := by linarith
  have hlr : Real.log rho ≠ 0 := by linarith
  rw [Real.log_div hcpos.ne' hrhpos.ne', hL_eq]
  field_simp [hne, hlr]
  try ring

lemma tendsto_log_mul_rho_div_log {c : ℝ → ℝ} {c0 : ℝ}
    (hc : Tendsto c (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (𝓝 c0)) (hc0 : 0 < c0) :
    Tendsto (fun rho : ℝ => Real.log (rho * c rho) / Real.log (1 / rho))
      (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (𝓝 (-1)) := by
  let l := nhdsWithin (0 : ℝ) (Set.Ioi 0)
  have hL : Tendsto (fun rho : ℝ => Real.log (1 / rho)) l atTop := tendsto_log_one_div_rho
  have hinvL : Tendsto (fun rho : ℝ => (Real.log (1 / rho))⁻¹) l (𝓝 0) :=
    hL.inv_tendsto_atTop
  have hlogc : Tendsto (fun rho : ℝ => Real.log (c rho)) l (𝓝 (Real.log c0)) :=
    hc.log hc0.ne'
  have hdiv : Tendsto (fun rho : ℝ => Real.log (c rho) / Real.log (1 / rho)) l (𝓝 0) := by
    have := hlogc.mul hinvL
    simpa [div_eq_mul_inv] using this
  have hev_c : ∀ᶠ rho in l, 0 < c rho := hc.eventually (Ioi_mem_nhds hc0)
  have hev_rho : ∀ᶠ rho in l, 0 < rho := self_mem_nhdsWithin
  have hev_L : ∀ᶠ rho in l, 0 < Real.log (1 / rho) :=
    hL.eventually (eventually_gt_atTop 0)
  have hlim : Tendsto (fun rho : ℝ => -1 + Real.log (c rho) / Real.log (1 / rho)) l (𝓝 (-1)) := by
    simpa using tendsto_const_nhds.add hdiv
  refine hlim.congr' ?_
  filter_upwards [hev_c, hev_rho, hev_L] with rho hcpos hrhpos hLpos
  rw [Real.log_mul hrhpos.ne' hcpos.ne']
  have hlogrho : Real.log rho = -Real.log (1 / rho) := by
    have hlog : Real.log (1 / rho) = -Real.log rho := by rw [one_div, Real.log_inv]
    linarith
  rw [hlogrho]
  field_simp [hLpos.ne']
  try ring

lemma canonicalSA_expanded {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (he : 0 < e) (hrho : 0 < rho)
    (π : Fin 5 → ℝ) (hπ : ∀ i, 0 < π i) :
    canonicalSA π k a b c d e g rho
      = π 1 * ((rho * k) * Real.log (rho * (π 1 / π 0))
        + e * Real.log ((π 1 / π 2) / rho)
        + (a + b) * Real.log (((a + b) * π 1 / (π 3 * b + π 4 * a)) / rho)) := by
  unfold canonicalSA
  simp only [blockRate, canonicalFlux_BA, canonicalFlux_CA, canonicalFlux_DA]
  have h1 : rho * k * π 1 / (π 0 * k) = rho * (π 1 / π 0) := by
    field_simp [hk.ne', (hπ 0).ne', hrho.ne']
    try ring
  have h2 : e * π 1 / (π 2 * (rho * e)) = (π 1 / π 2) / rho := by
    field_simp [he.ne', (hπ 2).ne', hrho.ne']
    try ring
  have hden : 0 < π 3 * b + π 4 * a := by
    have hπ3 := hπ 3
    have hπ4 := hπ 4
    positivity
  have h3 : (a + b) * π 1 / (π 3 * (rho * b) + π 4 * (rho * a))
      = ((a + b) * π 1 / (π 3 * b + π 4 * a)) / rho := by
    field_simp [hden.ne', hrho.ne']
    try ring
  rw [h1, h2, h3]

lemma canonicalSB_expanded {k a b c d e g rho : ℝ}
    (hk : 0 < k) (hg : 0 < g) (hd : 0 < d) (hrho : 0 < rho)
    (π : Fin 5 → ℝ) (hπ : ∀ i, 0 < π i) :
    canonicalSB π k a b c d e g rho
      = π 0 * (k * Real.log ((π 0 / π 1) / rho)
        + (rho * g) * Real.log (rho * (π 0 / π 2))
        + (rho * d) * Real.log (rho * (π 0 / π 4))) := by
  unfold canonicalSB
  simp only [blockRate, canonicalFlux_AB, canonicalFlux_CB, canonicalFlux_DB]
  have h1 : k * π 0 / (π 1 * (rho * k)) = (π 0 / π 1) / rho := by
    field_simp [hk.ne', (hπ 1).ne', hrho.ne']
    try ring
  have h2 : rho * g * π 0 / (π 2 * g) = rho * (π 0 / π 2) := by
    field_simp [hg.ne', (hπ 2).ne', hrho.ne']
    try ring
  have h3 : rho * d * π 0 / (π 4 * d) = rho * (π 0 / π 4) := by
    field_simp [hd.ne', (hπ 4).ne', hrho.ne']
    try ring
  rw [h1, h2, h3]

lemma canonicalSC_expanded {k a b c d e g rho : ℝ}
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho)
    (π : Fin 5 → ℝ) (hπ : ∀ i, 0 < π i) :
    canonicalSC π k a b c d e g rho
      = π 2 * ((rho * e) * Real.log (rho * (π 2 / π 1))
        + g * Real.log ((π 2 / π 0) / rho)) := by
  unfold canonicalSC
  simp only [blockRate, canonicalFlux_AC, canonicalFlux_BC]
  have h1 : rho * e * π 2 / (π 1 * e) = rho * (π 2 / π 1) := by
    field_simp [he.ne', (hπ 1).ne', hrho.ne']
    try ring
  have h2 : g * π 2 / (π 0 * (rho * g)) = (π 2 / π 0) / rho := by
    field_simp [hg.ne', (hπ 0).ne', hrho.ne']
    try ring
  rw [h1, h2]

lemma tendsto_canonicalSA_div_log {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (π : ℝ → Fin 5 → ℝ)
    (hπpos : ∀ rho : ℝ, 0 < rho → ∀ i, 0 < π rho i)
    (hπsum : ∀ rho : ℝ, 0 < rho → ∑ i : Fin 5, π rho i = 1)
    (hstat : ∀ rho : ℝ, 0 < rho →
      ∀ j : Fin 5, ∑ i : Fin 5, π rho i * canonicalHiddenW k a b c d e g rho i j = 0) :
    Tendsto (fun rho : ℝ => canonicalSA (π rho) k a b c d e g rho /
        Real.log (1 / rho))
      (nhdsWithin (0 : ℝ) (Set.Ioi 0))
      (𝓝 (canonicalPi0 k a b c d e g 1 * (e + (a + b)))) := by
  let l := nhdsWithin (0 : ℝ) (Set.Ioi 0)
  have hpi : ∀ i : Fin 5, Tendsto (fun rho : ℝ => π rho i) l
      (𝓝 (canonicalPi0 k a b c d e g i)) := fun i =>
    canonicalStationary_tendsto_pi0 hk ha hb hc hd he hg π hπsum hstat i
  have hrho : Tendsto (fun rho : ℝ => rho) l (𝓝 0) :=
    (continuous_id.continuousAt (x := (0 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
  have hL : Tendsto (fun rho : ℝ => Real.log (1 / rho)) l atTop := tendsto_log_one_div_rho
  have hev_L : ∀ᶠ rho in l, 0 < Real.log (1 / rho) :=
    hL.eventually (eventually_gt_atTop 0)
  have hπ0pos := canonicalPi0_pos (k := k) (a := a) (b := b) (c := c) (d := d)
    (e := e) (g := g) hk ha hb hc hd he hg
  have hc1 : Tendsto (fun rho : ℝ => π rho 1 / π rho 0) l
      (𝓝 (canonicalPi0 k a b c d e g 1 / canonicalPi0 k a b c d e g 0)) :=
    (hpi 1).div (hpi 0) (hπ0pos 0).ne'
  have hc1pos : 0 < canonicalPi0 k a b c d e g 1 / canonicalPi0 k a b c d e g 0 :=
    div_pos (hπ0pos 1) (hπ0pos 0)
  have hlog1 := tendsto_log_mul_rho_div_log hc1 hc1pos
  have hc2 : Tendsto (fun rho : ℝ => π rho 1 / π rho 2) l
      (𝓝 (canonicalPi0 k a b c d e g 1 / canonicalPi0 k a b c d e g 2)) :=
    (hpi 1).div (hpi 2) (hπ0pos 2).ne'
  have hc2pos : 0 < canonicalPi0 k a b c d e g 1 / canonicalPi0 k a b c d e g 2 :=
    div_pos (hπ0pos 1) (hπ0pos 2)
  have hlog2 := tendsto_log_div_inv_rho_div_log hc2 hc2pos
  have hc3 : Tendsto (fun rho : ℝ =>
        (a + b) * π rho 1 / (π rho 3 * b + π rho 4 * a)) l
      (𝓝 ((a + b) * canonicalPi0 k a b c d e g 1 /
        (canonicalPi0 k a b c d e g 3 * b + canonicalPi0 k a b c d e g 4 * a))) := by
    apply ((tendsto_const_nhds.mul (hpi 1))).div
    · exact ((hpi 3).mul_const b).add ((hpi 4).mul_const a)
    · have h3 := hπ0pos 3
      have h4 := hπ0pos 4
      positivity
  have hc3pos : 0 < (a + b) * canonicalPi0 k a b c d e g 1 /
      (canonicalPi0 k a b c d e g 3 * b + canonicalPi0 k a b c d e g 4 * a) := by
    have h1 := hπ0pos 1; have h3 := hπ0pos 3; have h4 := hπ0pos 4
    positivity
  have hlog3 := tendsto_log_div_inv_rho_div_log hc3 hc3pos
  have ht1 : Tendsto (fun rho : ℝ => π rho 1 * (rho * k) *
      (Real.log (rho * (π rho 1 / π rho 0)) / Real.log (1 / rho))) l (𝓝 0) := by
    have h := ((hpi 1).mul (hrho.mul_const k)).mul hlog1
    simpa using h
  have ht2 : Tendsto (fun rho : ℝ => π rho 1 * e *
      (Real.log ((π rho 1 / π rho 2) / rho) / Real.log (1 / rho))) l
      (𝓝 (canonicalPi0 k a b c d e g 1 * e)) := by
    have h := ((hpi 1).mul_const e).mul hlog2
    simpa using h
  have ht3 : Tendsto (fun rho : ℝ => π rho 1 * (a + b) *
      (Real.log (((a + b) * π rho 1 / (π rho 3 * b + π rho 4 * a)) / rho) /
        Real.log (1 / rho))) l
      (𝓝 (canonicalPi0 k a b c d e g 1 * (a + b))) := by
    have h := ((hpi 1).mul_const (a + b)).mul hlog3
    simpa using h
  have hsum : Tendsto (fun rho : ℝ =>
      π rho 1 * (rho * k) *
          (Real.log (rho * (π rho 1 / π rho 0)) / Real.log (1 / rho))
        + π rho 1 * e *
          (Real.log ((π rho 1 / π rho 2) / rho) / Real.log (1 / rho))
        + π rho 1 * (a + b) *
          (Real.log (((a + b) * π rho 1 / (π rho 3 * b + π rho 4 * a)) / rho) /
            Real.log (1 / rho))) l
      (𝓝 (0 + canonicalPi0 k a b c d e g 1 * e
          + canonicalPi0 k a b c d e g 1 * (a + b))) :=
    (ht1.add ht2).add ht3
  have hsum' : Tendsto (fun rho : ℝ =>
      π rho 1 * (rho * k) *
          (Real.log (rho * (π rho 1 / π rho 0)) / Real.log (1 / rho))
        + π rho 1 * e *
          (Real.log ((π rho 1 / π rho 2) / rho) / Real.log (1 / rho))
        + π rho 1 * (a + b) *
          (Real.log (((a + b) * π rho 1 / (π rho 3 * b + π rho 4 * a)) / rho) /
            Real.log (1 / rho))) l
      (𝓝 (canonicalPi0 k a b c d e g 1 * (e + (a + b)))) := by
    convert hsum using 2
    ring
  refine Filter.Tendsto.congr' ?_ hsum'
  filter_upwards [self_mem_nhdsWithin, hev_L] with rho hρ hLpos
  have hπrho := hπpos rho hρ
  rw [canonicalSA_expanded hk ha hb he hρ (π rho) hπrho]
  field_simp [hLpos.ne']
  try ring

lemma tendsto_canonicalSB_div_log {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (π : ℝ → Fin 5 → ℝ)
    (hπpos : ∀ rho : ℝ, 0 < rho → ∀ i, 0 < π rho i)
    (hπsum : ∀ rho : ℝ, 0 < rho → ∑ i : Fin 5, π rho i = 1)
    (hstat : ∀ rho : ℝ, 0 < rho →
      ∀ j : Fin 5, ∑ i : Fin 5, π rho i * canonicalHiddenW k a b c d e g rho i j = 0) :
    Tendsto (fun rho : ℝ => canonicalSB (π rho) k a b c d e g rho /
        Real.log (1 / rho))
      (nhdsWithin (0 : ℝ) (Set.Ioi 0))
      (𝓝 (canonicalPi0 k a b c d e g 0 * k)) := by
  let l := nhdsWithin (0 : ℝ) (Set.Ioi 0)
  have hpi : ∀ i : Fin 5, Tendsto (fun rho : ℝ => π rho i) l
      (𝓝 (canonicalPi0 k a b c d e g i)) := fun i =>
    canonicalStationary_tendsto_pi0 hk ha hb hc hd he hg π hπsum hstat i
  have hrho : Tendsto (fun rho : ℝ => rho) l (𝓝 0) :=
    (continuous_id.continuousAt (x := (0 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
  have hL : Tendsto (fun rho : ℝ => Real.log (1 / rho)) l atTop := tendsto_log_one_div_rho
  have hev_L : ∀ᶠ rho in l, 0 < Real.log (1 / rho) :=
    hL.eventually (eventually_gt_atTop 0)
  have hπ0pos := canonicalPi0_pos (k := k) (a := a) (b := b) (c := c) (d := d)
    (e := e) (g := g) hk ha hb hc hd he hg
  have hc1 : Tendsto (fun rho : ℝ => π rho 0 / π rho 1) l
      (𝓝 (canonicalPi0 k a b c d e g 0 / canonicalPi0 k a b c d e g 1)) :=
    (hpi 0).div (hpi 1) (hπ0pos 1).ne'
  have hc1pos : 0 < canonicalPi0 k a b c d e g 0 / canonicalPi0 k a b c d e g 1 :=
    div_pos (hπ0pos 0) (hπ0pos 1)
  have hlog1 := tendsto_log_div_inv_rho_div_log hc1 hc1pos
  have hc2 : Tendsto (fun rho : ℝ => π rho 0 / π rho 2) l
      (𝓝 (canonicalPi0 k a b c d e g 0 / canonicalPi0 k a b c d e g 2)) :=
    (hpi 0).div (hpi 2) (hπ0pos 2).ne'
  have hc2pos : 0 < canonicalPi0 k a b c d e g 0 / canonicalPi0 k a b c d e g 2 :=
    div_pos (hπ0pos 0) (hπ0pos 2)
  have hlog2 := tendsto_log_mul_rho_div_log hc2 hc2pos
  have hc3 : Tendsto (fun rho : ℝ => π rho 0 / π rho 4) l
      (𝓝 (canonicalPi0 k a b c d e g 0 / canonicalPi0 k a b c d e g 4)) :=
    (hpi 0).div (hpi 4) (hπ0pos 4).ne'
  have hc3pos : 0 < canonicalPi0 k a b c d e g 0 / canonicalPi0 k a b c d e g 4 :=
    div_pos (hπ0pos 0) (hπ0pos 4)
  have hlog3 := tendsto_log_mul_rho_div_log hc3 hc3pos
  have ht1 : Tendsto (fun rho : ℝ => π rho 0 * k *
      (Real.log ((π rho 0 / π rho 1) / rho) / Real.log (1 / rho))) l
      (𝓝 (canonicalPi0 k a b c d e g 0 * k)) := by
    have h := ((hpi 0).mul_const k).mul hlog1
    simpa using h
  have ht2 : Tendsto (fun rho : ℝ => π rho 0 * (rho * g) *
      (Real.log (rho * (π rho 0 / π rho 2)) / Real.log (1 / rho))) l (𝓝 0) := by
    have h := ((hpi 0).mul (hrho.mul_const g)).mul hlog2
    simpa using h
  have ht3 : Tendsto (fun rho : ℝ => π rho 0 * (rho * d) *
      (Real.log (rho * (π rho 0 / π rho 4)) / Real.log (1 / rho))) l (𝓝 0) := by
    have h := ((hpi 0).mul (hrho.mul_const d)).mul hlog3
    simpa using h
  have hsum : Tendsto (fun rho : ℝ =>
      π rho 0 * k * (Real.log ((π rho 0 / π rho 1) / rho) / Real.log (1 / rho))
        + π rho 0 * (rho * g) *
          (Real.log (rho * (π rho 0 / π rho 2)) / Real.log (1 / rho))
        + π rho 0 * (rho * d) *
          (Real.log (rho * (π rho 0 / π rho 4)) / Real.log (1 / rho))) l
      (𝓝 (canonicalPi0 k a b c d e g 0 * k + 0 + 0)) :=
    (ht1.add ht2).add ht3
  have hsum' : Tendsto (fun rho : ℝ =>
      π rho 0 * k * (Real.log ((π rho 0 / π rho 1) / rho) / Real.log (1 / rho))
        + π rho 0 * (rho * g) *
          (Real.log (rho * (π rho 0 / π rho 2)) / Real.log (1 / rho))
        + π rho 0 * (rho * d) *
          (Real.log (rho * (π rho 0 / π rho 4)) / Real.log (1 / rho))) l
      (𝓝 (canonicalPi0 k a b c d e g 0 * k)) := by
    simpa using hsum
  refine Filter.Tendsto.congr' ?_ hsum'
  filter_upwards [self_mem_nhdsWithin, hev_L] with rho hρ hLpos
  have hπrho := hπpos rho hρ
  rw [canonicalSB_expanded hk hg hd hρ (π rho) hπrho]
  field_simp [hLpos.ne']
  try ring

lemma tendsto_canonicalSC_div_log {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (π : ℝ → Fin 5 → ℝ)
    (hπpos : ∀ rho : ℝ, 0 < rho → ∀ i, 0 < π rho i)
    (hπsum : ∀ rho : ℝ, 0 < rho → ∑ i : Fin 5, π rho i = 1)
    (hstat : ∀ rho : ℝ, 0 < rho →
      ∀ j : Fin 5, ∑ i : Fin 5, π rho i * canonicalHiddenW k a b c d e g rho i j = 0) :
    Tendsto (fun rho : ℝ => canonicalSC (π rho) k a b c d e g rho /
        Real.log (1 / rho))
      (nhdsWithin (0 : ℝ) (Set.Ioi 0))
      (𝓝 (canonicalPi0 k a b c d e g 2 * g)) := by
  let l := nhdsWithin (0 : ℝ) (Set.Ioi 0)
  have hpi : ∀ i : Fin 5, Tendsto (fun rho : ℝ => π rho i) l
      (𝓝 (canonicalPi0 k a b c d e g i)) := fun i =>
    canonicalStationary_tendsto_pi0 hk ha hb hc hd he hg π hπsum hstat i
  have hrho : Tendsto (fun rho : ℝ => rho) l (𝓝 0) :=
    (continuous_id.continuousAt (x := (0 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
  have hL : Tendsto (fun rho : ℝ => Real.log (1 / rho)) l atTop := tendsto_log_one_div_rho
  have hev_L : ∀ᶠ rho in l, 0 < Real.log (1 / rho) :=
    hL.eventually (eventually_gt_atTop 0)
  have hπ0pos := canonicalPi0_pos (k := k) (a := a) (b := b) (c := c) (d := d)
    (e := e) (g := g) hk ha hb hc hd he hg
  have hc1 : Tendsto (fun rho : ℝ => π rho 2 / π rho 1) l
      (𝓝 (canonicalPi0 k a b c d e g 2 / canonicalPi0 k a b c d e g 1)) :=
    (hpi 2).div (hpi 1) (hπ0pos 1).ne'
  have hc1pos : 0 < canonicalPi0 k a b c d e g 2 / canonicalPi0 k a b c d e g 1 :=
    div_pos (hπ0pos 2) (hπ0pos 1)
  have hlog1 := tendsto_log_mul_rho_div_log hc1 hc1pos
  have hc2 : Tendsto (fun rho : ℝ => π rho 2 / π rho 0) l
      (𝓝 (canonicalPi0 k a b c d e g 2 / canonicalPi0 k a b c d e g 0)) :=
    (hpi 2).div (hpi 0) (hπ0pos 0).ne'
  have hc2pos : 0 < canonicalPi0 k a b c d e g 2 / canonicalPi0 k a b c d e g 0 :=
    div_pos (hπ0pos 2) (hπ0pos 0)
  have hlog2 := tendsto_log_div_inv_rho_div_log hc2 hc2pos
  have ht1 : Tendsto (fun rho : ℝ => π rho 2 * (rho * e) *
      (Real.log (rho * (π rho 2 / π rho 1)) / Real.log (1 / rho))) l (𝓝 0) := by
    have h := ((hpi 2).mul (hrho.mul_const e)).mul hlog1
    simpa using h
  have ht2 : Tendsto (fun rho : ℝ => π rho 2 * g *
      (Real.log ((π rho 2 / π rho 0) / rho) / Real.log (1 / rho))) l
      (𝓝 (canonicalPi0 k a b c d e g 2 * g)) := by
    have h := ((hpi 2).mul_const g).mul hlog2
    simpa using h
  have hsum : Tendsto (fun rho : ℝ =>
      π rho 2 * (rho * e) *
          (Real.log (rho * (π rho 2 / π rho 1)) / Real.log (1 / rho))
        + π rho 2 * g *
          (Real.log ((π rho 2 / π rho 0) / rho) / Real.log (1 / rho))) l
      (𝓝 (0 + canonicalPi0 k a b c d e g 2 * g)) :=
    ht1.add ht2
  have hsum' : Tendsto (fun rho : ℝ =>
      π rho 2 * (rho * e) *
          (Real.log (rho * (π rho 2 / π rho 1)) / Real.log (1 / rho))
        + π rho 2 * g *
          (Real.log ((π rho 2 / π rho 0) / rho) / Real.log (1 / rho))) l
      (𝓝 (canonicalPi0 k a b c d e g 2 * g)) := by
    simpa using hsum
  refine Filter.Tendsto.congr' ?_ hsum'
  filter_upwards [self_mem_nhdsWithin, hev_L] with rho hρ hLpos
  have hπrho := hπpos rho hρ
  rw [canonicalSC_expanded he hg hρ (π rho) hπrho]
  field_simp [hLpos.ne']
  try ring

lemma eventually_abs_log_le_of_tendsto_pos {f : ℝ → ℝ} {a : ℝ}
    (hf : Tendsto f (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (𝓝 a)) (ha : 0 < a) :
    ∀ᶠ rho in nhdsWithin (0 : ℝ) (Set.Ioi 0),
      |Real.log (f rho)| ≤ |Real.log a| + Real.log 2 := by
  have hlo : ∀ᶠ rho in nhdsWithin (0 : ℝ) (Set.Ioi 0), a / 2 < f rho :=
    hf.eventually (Ioi_mem_nhds (by linarith))
  have hhi : ∀ᶠ rho in nhdsWithin (0 : ℝ) (Set.Ioi 0), f rho < 2 * a :=
    hf.eventually (Iio_mem_nhds (by linarith))
  filter_upwards [hlo, hhi] with rho hxlo hxhi
  have hxpos : 0 < f rho := lt_trans (by positivity) hxlo
  have h1 : Real.log (f rho) ≤ Real.log (2 * a) :=
    Real.log_le_log hxpos (le_of_lt hxhi)
  have h2 : Real.log (a / 2) ≤ Real.log (f rho) :=
    Real.log_le_log (by positivity) (le_of_lt hxlo)
  rw [Real.log_mul (by norm_num : (2 : ℝ) ≠ 0) ha.ne'] at h1
  rw [Real.log_div ha.ne' (by norm_num : (2 : ℝ) ≠ 0)] at h2
  have hlog2pos : 0 ≤ Real.log 2 := Real.log_nonneg (by norm_num)
  apply abs_le.mpr
  constructor
  · have := neg_abs_le (Real.log a)
    linarith
  · have := le_abs_self (Real.log a)
    linarith

lemma bcAObs_eq_sum {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) :
    BlindL2.bcAObs k a b c d e g
      = canonicalPi0 k a b c d e g 0 * k
        + canonicalPi0 k a b c d e g 1 * (e + (a + b))
        + canonicalPi0 k a b c d e g 2 * g
        + canonicalPi0 k a b c d e g 1 * (a + b) := by
  have hD : BlindL2.bcDen k a b c d e g ≠ 0 :=
    (BlindL2.bc_den_pos hk ha hb hc hd he hg).ne'
  have h1 := BlindL2.bc_AObs_eq hD
  have h2 := BlindL2.bc_AHidden_eq_flux hD
  have h3 := BlindL2.bc_pi_balance_D4 hD
  have hc0 : canonicalPi0 k a b c d e g 0 = BlindL2.bcPi0 k a b c d e g := by
    simp [canonicalPi0]
  have hc1 : canonicalPi0 k a b c d e g 1 = BlindL2.bcPi1 k a b c d e g := by
    simp [canonicalPi0]
  have hc2 : canonicalPi0 k a b c d e g 2 = BlindL2.bcPi2 k a b c d e g := by
    simp [canonicalPi0]
  rw [hc0, hc1, hc2]
  have hsplit : BlindL2.bcPi1 k a b c d e g * (e + (a + b))
      = BlindL2.bcPi1 k a b c d e g * e + BlindL2.bcPi1 k a b c d e g * (a + b) := by ring
  rw [hsplit]
  linarith

lemma tendsto_integral_canonicalKernelDB {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (π : ℝ → Fin 5 → ℝ)
    (hπpos : ∀ rho : ℝ, 0 < rho → ∀ i, 0 < π rho i)
    (hπsum : ∀ rho : ℝ, 0 < rho → ∑ i : Fin 5, π rho i = 1)
    (hstat : ∀ rho : ℝ, 0 < rho →
      ∀ j : Fin 5, ∑ i : Fin 5, π rho i * canonicalHiddenW k a b c d e g rho i j = 0) :
    Tendsto (fun rho : ℝ => ∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t)
      (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (𝓝 1) := by
  let l := nhdsWithin (0 : ℝ) (Set.Ioi 0)
  have hpi : ∀ i : Fin 5, Tendsto (fun rho : ℝ => π rho i) l
      (𝓝 (canonicalPi0 k a b c d e g i)) := fun i =>
    canonicalStationary_tendsto_pi0 hk ha hb hc hd he hg π hπsum hstat i
  have hrho : Tendsto (fun rho : ℝ => rho) l (𝓝 0) :=
    (continuous_id.continuousAt (x := (0 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
  have hπ0pos := canonicalPi0_pos (k := k) (a := a) (b := b) (c := c) (d := d)
    (e := e) (g := g) hk ha hb hc hd he hg
  have hDA_t : Tendsto (fun rho : ℝ => canonicalFlux (π rho) k a b c d e g rho Edge.DA)
      l (𝓝 0) := by
    have h1 : Tendsto (fun rho : ℝ => π rho 3 * (rho * b)) l (𝓝 0) := by
      have := (hpi 3).mul (hrho.mul_const b); simpa using this
    have h2 : Tendsto (fun rho : ℝ => π rho 4 * (rho * a)) l (𝓝 0) := by
      have := (hpi 4).mul (hrho.mul_const a); simpa using this
    have h := h1.add h2
    simpa [canonicalFlux_DA] using h
  have hAD_t : Tendsto (fun rho : ℝ => canonicalFlux (π rho) k a b c d e g rho Edge.AD)
      l (𝓝 (canonicalPi0 k a b c d e g 1 * (a + b))) := by
    have := (hpi 1).mul_const (a + b)
    simpa [canonicalFlux_AD] using this
  have hAD0 : canonicalPi0 k a b c d e g 1 * (a + b) ≠ 0 := by
    have := hπ0pos 1; positivity
  have hquot : Tendsto (fun rho : ℝ =>
      canonicalFlux (π rho) k a b c d e g rho Edge.DA /
        canonicalFlux (π rho) k a b c d e g rho Edge.AD) l (𝓝 0) := by
    have h := hDA_t.div hAD_t hAD0
    have hlim0 : (0 : ℝ) / (canonicalPi0 k a b c d e g 1 * (a + b)) = 0 := by simp
    rw [hlim0] at h
    refine h.congr' ?_
    filter_upwards with rho
    rw [Pi.div_apply]
  have hIlim : Tendsto (fun rho : ℝ =>
      ∫ t in Set.Ioi (0 : ℝ), canonicalPsi k a b c d e g rho Edge.AD Edge.DA t) l (𝓝 0) := by
    apply squeeze_zero'
    · filter_upwards [self_mem_nhdsWithin] with rho hρ
      apply MeasureTheory.setIntegral_nonneg measurableSet_Ioi
      intro t ht
      exact canonicalPsi_nonneg hk ha hb hc hd he hg hρ Edge.AD Edge.DA (le_of_lt ht)
    · filter_upwards [self_mem_nhdsWithin] with rho hρ
      exact integral_canonicalPsi_AD_DA_le_flux hk ha hb hc hd he hg hρ (π rho)
        (hπpos rho hρ) (hstat rho hρ)
    · exact hquot
  have hKlim : Tendsto (fun rho : ℝ =>
      (1 : ℝ) - ∫ t in Set.Ioi (0 : ℝ), canonicalPsi k a b c d e g rho Edge.AD Edge.DA t)
      l (𝓝 (1 - 0)) := tendsto_const_nhds.sub hIlim
  refine Filter.Tendsto.congr' ?_ (by simpa using hKlim)
  filter_upwards [self_mem_nhdsWithin] with rho hρ
  rw [integral_canonicalKernelDB_eq_one_sub_DA hk ha hb hc hd he hg hρ,
    integral_canonicalPsi_AD_DA]

lemma tendsto_zero_of_abs_le {f g : ℝ → ℝ} {l : Filter ℝ}
    (hg : Tendsto g l (𝓝 0)) (h : ∀ᶠ x in l, |f x| ≤ g x) : Tendsto f l (𝓝 0) := by
  have hnonneg : ∀ᶠ x in l, 0 ≤ |f x| := Filter.Eventually.of_forall fun x => abs_nonneg _
  have habs : Tendsto (fun x => |f x|) l (𝓝 0) := squeeze_zero' hnonneg h hg
  rw [tendsto_zero_iff_norm_tendsto_zero]
  simpa [Real.norm_eq_abs] using habs

lemma tendsto_canonicalTDd_div_log {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (π : ℝ → Fin 5 → ℝ)
    (hπpos : ∀ rho : ℝ, 0 < rho → ∀ i, 0 < π rho i)
    (hπsum : ∀ rho : ℝ, 0 < rho → ∑ i : Fin 5, π rho i = 1)
    (hstat : ∀ rho : ℝ, 0 < rho →
      ∀ j : Fin 5, ∑ i : Fin 5, π rho i * canonicalHiddenW k a b c d e g rho i j = 0) :
    Tendsto (fun rho : ℝ => canonicalTDd (π rho) k a b c d e g rho /
        Real.log (1 / rho))
      (nhdsWithin (0 : ℝ) (Set.Ioi 0))
      (𝓝 (canonicalPi0 k a b c d e g 1 * (a + b))) := by
  let l := nhdsWithin (0 : ℝ) (Set.Ioi 0)
  have hpi : ∀ i : Fin 5, Tendsto (fun rho : ℝ => π rho i) l
      (𝓝 (canonicalPi0 k a b c d e g i)) := fun i =>
    canonicalStationary_tendsto_pi0 hk ha hb hc hd he hg π hπsum hstat i
  have hrho : Tendsto (fun rho : ℝ => rho) l (𝓝 0) :=
    (continuous_id.continuousAt (x := (0 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
  have hL : Tendsto (fun rho : ℝ => Real.log (1 / rho)) l atTop := tendsto_log_one_div_rho
  have hinvL : Tendsto (fun rho : ℝ => (Real.log (1 / rho))⁻¹) l (𝓝 0) :=
    hL.inv_tendsto_atTop
  have hev_Lpos : ∀ᶠ rho in l, 0 < Real.log (1 / rho) :=
    hL.eventually (eventually_gt_atTop 0)
  have hev_L1 : ∀ᶠ rho in l, 1 ≤ Real.log (1 / rho) :=
    hL.eventually (eventually_ge_atTop 1)
  have hev_rho1' : ∀ᶠ rho in l, rho ≤ 1 := by
    have hmem : Set.Iio (1 : ℝ) ∈ l :=
      nhdsWithin_le_nhds (isOpen_Iio.mem_nhds (by norm_num : (0 : ℝ) ∈ Set.Iio (1 : ℝ)))
    filter_upwards [hmem] with rho hr
    exact le_of_lt hr
  have hπ0pos := canonicalPi0_pos (k := k) (a := a) (b := b) (c := c) (d := d)
    (e := e) (g := g) hk ha hb hc hd he hg
  have hfluxAD_t : Tendsto (fun rho : ℝ => canonicalFlux (π rho) k a b c d e g rho Edge.AD)
      l (𝓝 (canonicalPi0 k a b c d e g 1 * (a + b))) := by
    have := (hpi 1).mul_const (a + b)
    simpa [canonicalFlux_AD] using this
  have hfluxBD_t : Tendsto (fun rho : ℝ => canonicalFlux (π rho) k a b c d e g rho Edge.BD)
      l (𝓝 0) := by
    have h := (hpi 0).mul (hrho.mul_const d)
    have h' : Tendsto (fun rho : ℝ => π rho 0 * (rho * d)) l (𝓝 (canonicalPi0 k a b c d e g 0 * (0 * d))) := h
    simpa [canonicalFlux_BD] using h'
  have hfluxDA_t : Tendsto (fun rho : ℝ => canonicalFlux (π rho) k a b c d e g rho Edge.DA)
      l (𝓝 0) := by
    have h1 : Tendsto (fun rho : ℝ => π rho 3 * (rho * b)) l (𝓝 0) := by
      have := (hpi 3).mul (hrho.mul_const b); simpa using this
    have h2 : Tendsto (fun rho : ℝ => π rho 4 * (rho * a)) l (𝓝 0) := by
      have := (hpi 4).mul (hrho.mul_const a); simpa using this
    have h := h1.add h2
    simpa [canonicalFlux_DA] using h
  have hfluxDB_t : Tendsto (fun rho : ℝ => canonicalFlux (π rho) k a b c d e g rho Edge.DB)
      l (𝓝 (canonicalPi0 k a b c d e g 4 * d)) := by
    have := (hpi 4).mul_const d
    simpa [canonicalFlux_DB] using this
  have hAD0pos : 0 < canonicalPi0 k a b c d e g 1 * (a + b) := by
    have := hπ0pos 1; positivity
  have hBD0pos : 0 < canonicalPi0 k a b c d e g 4 * d := by
    have := hπ0pos 4; positivity
  have hDBDA0pos : 0 < canonicalPi0 k a b c d e g 0 * d := by
    have := hπ0pos 0; positivity
  have hDAden0pos : 0 < canonicalPi0 k a b c d e g 3 * b + canonicalPi0 k a b c d e g 4 * a := by
    have h3 := hπ0pos 3; have h4 := hπ0pos 4; positivity
  -- D1: flux_AD * EKL(AD,DA)
  have hD1 : Tendsto (fun rho : ℝ =>
      canonicalFlux (π rho) k a b c d e g rho Edge.AD *
        canonicalEKL (π rho) k a b c d e g rho Edge.AD Edge.DA /
          Real.log (1 / rho)) l (𝓝 0) := by
    have hx_t : Tendsto (fun rho : ℝ =>
        canonicalFlux (π rho) k a b c d e g rho Edge.DA /
          canonicalFlux (π rho) k a b c d e g rho Edge.AD) l (𝓝 0) := by
      have h := hfluxDA_t.div hfluxAD_t hAD0pos.ne'
      have h0 : (0 : ℝ) / (canonicalPi0 k a b c d e g 1 * (a + b)) = 0 := by simp
      rw [h0] at h
      refine h.congr' ?_
      filter_upwards with rho
      rw [Pi.div_apply]
    have hz_t : Tendsto (fun rho : ℝ =>
        (π rho 3 * b + π rho 4 * a) / (π rho 1 * (a + b))) l
        (𝓝 ((canonicalPi0 k a b c d e g 3 * b + canonicalPi0 k a b c d e g 4 * a) /
          (canonicalPi0 k a b c d e g 1 * (a + b)))) := by
      apply ((hpi 3).mul_const b |>.add ((hpi 4).mul_const a)).div
        ((hpi 1).mul_const (a + b)) hAD0pos.ne'
    have hz0pos : 0 < (canonicalPi0 k a b c d e g 3 * b + canonicalPi0 k a b c d e g 4 * a) /
        (canonicalPi0 k a b c d e g 1 * (a + b)) := div_pos hDAden0pos hAD0pos
    have hlogz_ev : ∀ᶠ rho in l,
        |Real.log ((π rho 3 * b + π rho 4 * a) / (π rho 1 * (a + b)))|
          ≤ |Real.log ((canonicalPi0 k a b c d e g 3 * b + canonicalPi0 k a b c d e g 4 * a) /
              (canonicalPi0 k a b c d e g 1 * (a + b)))| + Real.log 2 :=
      eventually_abs_log_le_of_tendsto_pos hz_t hz0pos
    have hbound : ∀ᶠ rho in l,
        |canonicalFlux (π rho) k a b c d e g rho Edge.AD *
          canonicalEKL (π rho) k a b c d e g rho Edge.AD Edge.DA /
            Real.log (1 / rho)| ≤
          canonicalFlux (π rho) k a b c d e g rho Edge.DA *
            (1 + |Real.log ((canonicalPi0 k a b c d e g 3 * b + canonicalPi0 k a b c d e g 4 * a) /
              (canonicalPi0 k a b c d e g 1 * (a + b)))| + Real.log 2) := by
      filter_upwards [self_mem_nhdsWithin, hev_L1, hlogz_ev] with rho hρ hL1 hlogz
      have hπrho := hπpos rho hρ
      have hx_eq : canonicalFlux (π rho) k a b c d e g rho Edge.DA /
          canonicalFlux (π rho) k a b c d e g rho Edge.AD
          = rho * ((π rho 3 * b + π rho 4 * a) / (π rho 1 * (a + b))) := by
        rw [canonicalFlux_DA, canonicalFlux_AD]
        field_simp [hρ.ne', (hπrho 1).ne'] ; try ring
      have hxpos : 0 < canonicalFlux (π rho) k a b c d e g rho Edge.DA /
          canonicalFlux (π rho) k a b c d e g rho Edge.AD :=
        div_pos (canonicalFlux_pos hk ha hb hc hd he hg hρ (π rho) hπrho Edge.DA)
          (canonicalFlux_pos hk ha hb hc hd he hg hρ (π rho) hπrho Edge.AD)
      have hI_nonneg : 0 ≤ ∫ t in Set.Ioi (0 : ℝ),
          canonicalPsi k a b c d e g rho Edge.AD Edge.DA t := by
        apply MeasureTheory.setIntegral_nonneg measurableSet_Ioi
        intro t ht
        exact canonicalPsi_nonneg hk ha hb hc hd he hg hρ Edge.AD Edge.DA (le_of_lt ht)
      have hI_le : (∫ t in Set.Ioi (0 : ℝ),
          canonicalPsi k a b c d e g rho Edge.AD Edge.DA t) ≤
          canonicalFlux (π rho) k a b c d e g rho Edge.DA /
            canonicalFlux (π rho) k a b c d e g rho Edge.AD :=
        integral_canonicalPsi_AD_DA_le_flux hk ha hb hc hd he hg hρ (π rho) hπrho (hstat rho hρ)
      have hEKL := canonicalEKL_AD_DA_eq hk ha hb hc hd he hg hρ (π rho) hπrho
      have hEKL_abs : |canonicalEKL (π rho) k a b c d e g rho Edge.AD Edge.DA|
          ≤ (canonicalFlux (π rho) k a b c d e g rho Edge.DA /
              canonicalFlux (π rho) k a b c d e g rho Edge.AD) *
            |Real.log (canonicalFlux (π rho) k a b c d e g rho Edge.DA /
              canonicalFlux (π rho) k a b c d e g rho Edge.AD)| := by
        rw [hEKL, abs_mul, abs_of_nonneg hI_nonneg]
        exact mul_le_mul_of_nonneg_right hI_le (abs_nonneg _)
      have hEq_flux : canonicalFlux (π rho) k a b c d e g rho Edge.AD *
          (canonicalFlux (π rho) k a b c d e g rho Edge.DA /
              canonicalFlux (π rho) k a b c d e g rho Edge.AD)
          = canonicalFlux (π rho) k a b c d e g rho Edge.DA := by
        have hADne : canonicalFlux (π rho) k a b c d e g rho Edge.AD ≠ 0 :=
          (canonicalFlux_pos hk ha hb hc hd he hg hρ (π rho) hπrho Edge.AD).ne'
        field_simp [hADne]
      have hlogbound : |Real.log (rho * ((π rho 3 * b + π rho 4 * a) / (π rho 1 * (a + b))))|
          ≤ (1 + |Real.log ((canonicalPi0 k a b c d e g 3 * b + canonicalPi0 k a b c d e g 4 * a) /
              (canonicalPi0 k a b c d e g 1 * (a + b)))| + Real.log 2) * Real.log (1 / rho) := by
        have hlogeq : Real.log (rho * ((π rho 3 * b + π rho 4 * a) / (π rho 1 * (a + b))))
            = Real.log rho + Real.log ((π rho 3 * b + π rho 4 * a) / (π rho 1 * (a + b))) := by
          apply Real.log_mul hρ.ne'
          have h1 := hπrho 1
          have h3 := hπrho 3
          have h4 := hπrho 4
          positivity
        have hlogrho : Real.log rho = -Real.log (1 / rho) := by
          have := Real.log_inv rho
          rw [one_div] at *
          linarith
        rw [hlogeq, hlogrho]
        have htri := abs_add_le (-Real.log (1 / rho))
          (Real.log ((π rho 3 * b + π rho 4 * a) / (π rho 1 * (a + b))))
        rw [abs_neg, abs_of_pos (show 0 < Real.log (1 / rho) by linarith)] at htri
        have hCs_nn : 0 ≤ |Real.log ((canonicalPi0 k a b c d e g 3 * b + canonicalPi0 k a b c d e g 4 * a) /
            (canonicalPi0 k a b c d e g 1 * (a + b)))| + Real.log 2 := by
          have := abs_nonneg (Real.log ((canonicalPi0 k a b c d e g 3 * b + canonicalPi0 k a b c d e g 4 * a) /
            (canonicalPi0 k a b c d e g 1 * (a + b))))
          have hlog2 := Real.log_nonneg (by norm_num : (1 : ℝ) ≤ 2)
          linarith
        have hCsL := mul_le_mul_of_nonneg_left hL1 hCs_nn
        nlinarith [htri, hlogz, hCsL]
      calc
        |canonicalFlux (π rho) k a b c d e g rho Edge.AD *
          canonicalEKL (π rho) k a b c d e g rho Edge.AD Edge.DA /
            Real.log (1 / rho)|
            = |canonicalFlux (π rho) k a b c d e g rho Edge.AD *
                (canonicalEKL (π rho) k a b c d e g rho Edge.AD Edge.DA /
                  Real.log (1 / rho))| := by
                rw [mul_div_assoc]
        _ = |canonicalFlux (π rho) k a b c d e g rho Edge.AD| *
              |canonicalEKL (π rho) k a b c d e g rho Edge.AD Edge.DA| /
                Real.log (1 / rho) := by
                rw [abs_mul, abs_div, abs_of_pos (show 0 < Real.log (1 / rho) by linarith)]
                ring
        _ ≤ canonicalFlux (π rho) k a b c d e g rho Edge.AD *
              ((canonicalFlux (π rho) k a b c d e g rho Edge.DA /
                canonicalFlux (π rho) k a b c d e g rho Edge.AD) *
                |Real.log (canonicalFlux (π rho) k a b c d e g rho Edge.DA /
                  canonicalFlux (π rho) k a b c d e g rho Edge.AD)|) /
                  Real.log (1 / rho) := by
                have hADnonneg : 0 ≤ canonicalFlux (π rho) k a b c d e g rho Edge.AD :=
                  (canonicalFlux_pos hk ha hb hc hd he hg hρ (π rho) hπrho Edge.AD).le
                have hLpos : 0 < Real.log (1 / rho) := by linarith
                rw [abs_of_nonneg hADnonneg]
                exact div_le_div_of_nonneg_right
                  (mul_le_mul_of_nonneg_left hEKL_abs hADnonneg) hLpos.le
        _ = canonicalFlux (π rho) k a b c d e g rho Edge.DA *
              |Real.log (rho * ((π rho 3 * b + π rho 4 * a) / (π rho 1 * (a + b))))| /
                Real.log (1 / rho) := by
                rw [← hx_eq]
                field_simp [show canonicalFlux (π rho) k a b c d e g rho Edge.AD ≠ 0 from
                  (canonicalFlux_pos hk ha hb hc hd he hg hρ (π rho) hπrho Edge.AD).ne',
                  show Real.log (1 / rho) ≠ 0 from by linarith]
        _ ≤ canonicalFlux (π rho) k a b c d e g rho Edge.DA *
              (1 + |Real.log ((canonicalPi0 k a b c d e g 3 * b + canonicalPi0 k a b c d e g 4 * a) /
                (canonicalPi0 k a b c d e g 1 * (a + b)))| + Real.log 2) := by
                have hDA_nn : 0 ≤ canonicalFlux (π rho) k a b c d e g rho Edge.DA :=
                  (canonicalFlux_pos hk ha hb hc hd he hg hρ (π rho) hπrho Edge.DA).le
                have hLpos : 0 < Real.log (1 / rho) := by linarith
                have hdiv : canonicalFlux (π rho) k a b c d e g rho Edge.DA *
                    |Real.log (rho * ((π rho 3 * b + π rho 4 * a) / (π rho 1 * (a + b))))| /
                      Real.log (1 / rho)
                    ≤ canonicalFlux (π rho) k a b c d e g rho Edge.DA *
                      (1 + |Real.log ((canonicalPi0 k a b c d e g 3 * b + canonicalPi0 k a b c d e g 4 * a) /
                        (canonicalPi0 k a b c d e g 1 * (a + b)))| + Real.log 2) := by
                  rw [mul_div_assoc]
                  apply mul_le_mul_of_nonneg_left _ hDA_nn
                  rw [div_le_iff₀ hLpos]
                  exact hlogbound
                exact hdiv
    have hRHS_t : Tendsto (fun rho : ℝ =>
        canonicalFlux (π rho) k a b c d e g rho Edge.DA *
          (1 + |Real.log ((canonicalPi0 k a b c d e g 3 * b + canonicalPi0 k a b c d e g 4 * a) /
            (canonicalPi0 k a b c d e g 1 * (a + b)))| + Real.log 2))
        l (𝓝 0) := by
      have h := hfluxDA_t.mul_const
        (1 + |Real.log ((canonicalPi0 k a b c d e g 3 * b + canonicalPi0 k a b c d e g 4 * a) /
          (canonicalPi0 k a b c d e g 1 * (a + b)))| + Real.log 2)
      simpa using h
    exact tendsto_zero_of_abs_le hRHS_t hbound
  -- D4
  have hD4 : Tendsto (fun rho : ℝ =>
      canonicalFlux (π rho) k a b c d e g rho Edge.BD *
        canonicalEKL (π rho) k a b c d e g rho Edge.BD Edge.DB /
          Real.log (1 / rho)) l (𝓝 0) := by
    have hs_t : Tendsto (fun rho : ℝ => π rho 4 / π rho 0) l
        (𝓝 (canonicalPi0 k a b c d e g 4 / canonicalPi0 k a b c d e g 0)) :=
      (hpi 4).div (hpi 0) (hπ0pos 0).ne'
    have hs0pos : 0 < canonicalPi0 k a b c d e g 4 / canonicalPi0 k a b c d e g 0 :=
      div_pos (hπ0pos 4) (hπ0pos 0)
    have hlogs_ev : ∀ᶠ rho in l,
        |Real.log (π rho 4 / π rho 0)| ≤
          |Real.log (canonicalPi0 k a b c d e g 4 / canonicalPi0 k a b c d e g 0)| + Real.log 2 :=
      eventually_abs_log_le_of_tendsto_pos hs_t hs0pos
    have hbound : ∀ᶠ rho in l,
        |canonicalFlux (π rho) k a b c d e g rho Edge.BD *
          canonicalEKL (π rho) k a b c d e g rho Edge.BD Edge.DB /
            Real.log (1 / rho)| ≤
          canonicalFlux (π rho) k a b c d e g rho Edge.BD *
            (|Real.log (canonicalPi0 k a b c d e g 4 / canonicalPi0 k a b c d e g 0)| +
              Real.log 2 + 1) := by
      filter_upwards [self_mem_nhdsWithin, hev_L1, hlogs_ev] with rho hρ hL1 hlogs
      have hπrho := hπpos rho hρ
      have hIle : (∫ t in Set.Ioi (0 : ℝ),
          canonicalPsi k a b c d e g rho Edge.BD Edge.DB t) ≤ 1 :=
        integral_canonicalPsi_le_one hk ha hb hc hd he hg hρ Edge.BD Edge.DB
      have hInn : 0 ≤ ∫ t in Set.Ioi (0 : ℝ),
          canonicalPsi k a b c d e g rho Edge.BD Edge.DB t := by
        apply MeasureTheory.setIntegral_nonneg measurableSet_Ioi
        intro t ht
        exact canonicalPsi_nonneg hk ha hb hc hd he hg hρ Edge.BD Edge.DB (le_of_lt ht)
      have hEKL := canonicalEKL_BD_DB_eq hk ha hb hc hd he hg hρ (π rho) hπrho
      have hlogratio : canonicalFlux (π rho) k a b c d e g rho Edge.DB /
          canonicalFlux (π rho) k a b c d e g rho Edge.BD
          = (π rho 4 / π rho 0) * (1 / rho) := by
        rw [canonicalFlux_DB, canonicalFlux_BD]
        field_simp [hρ.ne', (hπrho 0).ne', (hπrho 4).ne', hd.ne']
        try ring
      have hlogbound : |Real.log (canonicalFlux (π rho) k a b c d e g rho Edge.DB /
          canonicalFlux (π rho) k a b c d e g rho Edge.BD)|
          ≤ (|Real.log (canonicalPi0 k a b c d e g 4 / canonicalPi0 k a b c d e g 0)| +
              Real.log 2 + 1) * Real.log (1 / rho) := by
        have hρpos : 0 < rho := hρ
        rw [hlogratio, Real.log_mul (div_pos (hπrho 4) (hπrho 0)).ne'
          (by positivity : (1 / rho : ℝ) ≠ 0), Real.log_div (hπrho 4).ne' (hπrho 0).ne']
        have hlogs' : |Real.log (π rho 4) - Real.log (π rho 0)|
            ≤ |Real.log (canonicalPi0 k a b c d e g 4 / canonicalPi0 k a b c d e g 0)| + Real.log 2 := by
          rwa [Real.log_div (hπrho 4).ne' (hπrho 0).ne'] at hlogs
        have htri := abs_add_le (Real.log (π rho 4) - Real.log (π rho 0)) (Real.log (1 / rho))
        rw [abs_of_nonneg (by linarith : (0 : ℝ) ≤ Real.log (1 / rho))] at htri
        have hCs_nn : 0 ≤ |Real.log (canonicalPi0 k a b c d e g 4 / canonicalPi0 k a b c d e g 0)| +
            Real.log 2 := by
          have := abs_nonneg (Real.log (canonicalPi0 k a b c d e g 4 / canonicalPi0 k a b c d e g 0))
          have hlog2 := Real.log_nonneg (by norm_num : (1 : ℝ) ≤ 2)
          linarith
        have hCsL := mul_le_mul_of_nonneg_left hL1 hCs_nn
        nlinarith [htri, hlogs', hCsL]
      have hEKLabs : |canonicalEKL (π rho) k a b c d e g rho Edge.BD Edge.DB|
          ≤ |Real.log (canonicalFlux (π rho) k a b c d e g rho Edge.DB /
              canonicalFlux (π rho) k a b c d e g rho Edge.BD)| := by
        rw [hEKL, abs_mul, abs_of_nonneg hInn]
        exact mul_le_of_le_one_left (abs_nonneg _) hIle
      have hBDnonneg : 0 ≤ canonicalFlux (π rho) k a b c d e g rho Edge.BD :=
        (canonicalFlux_pos hk ha hb hc hd he hg hρ (π rho) hπrho Edge.BD).le
      have hLpos : 0 < Real.log (1 / rho) := by linarith
      calc
        |canonicalFlux (π rho) k a b c d e g rho Edge.BD *
          canonicalEKL (π rho) k a b c d e g rho Edge.BD Edge.DB /
            Real.log (1 / rho)|
            = canonicalFlux (π rho) k a b c d e g rho Edge.BD *
                |canonicalEKL (π rho) k a b c d e g rho Edge.BD Edge.DB| /
                  Real.log (1 / rho) := by
                rw [abs_div, abs_mul, abs_of_nonneg hBDnonneg,
                  abs_of_pos hLpos]
        _ ≤ canonicalFlux (π rho) k a b c d e g rho Edge.BD *
              |Real.log (canonicalFlux (π rho) k a b c d e g rho Edge.DB /
                canonicalFlux (π rho) k a b c d e g rho Edge.BD)| /
                  Real.log (1 / rho) :=
              div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hEKLabs hBDnonneg) hLpos.le
        _ ≤ canonicalFlux (π rho) k a b c d e g rho Edge.BD *
              (|Real.log (canonicalPi0 k a b c d e g 4 / canonicalPi0 k a b c d e g 0)| +
                Real.log 2 + 1) := by
              rw [mul_div_assoc]
              apply mul_le_mul_of_nonneg_left _ hBDnonneg
              rw [div_le_iff₀ hLpos]
              exact hlogbound
    have hRHS_t : Tendsto (fun rho : ℝ =>
        canonicalFlux (π rho) k a b c d e g rho Edge.BD *
          (|Real.log (canonicalPi0 k a b c d e g 4 / canonicalPi0 k a b c d e g 0)| +
            Real.log 2 + 1)) l (𝓝 0) := by
      have h := hfluxBD_t.mul_const
        (|Real.log (canonicalPi0 k a b c d e g 4 / canonicalPi0 k a b c d e g 0)| +
          Real.log 2 + 1)
      simpa using h
    exact tendsto_zero_of_abs_le hRHS_t hbound
  -- D3
  have hD3 : Tendsto (fun rho : ℝ =>
      canonicalFlux (π rho) k a b c d e g rho Edge.BD *
        canonicalEKL (π rho) k a b c d e g rho Edge.BD Edge.DA /
          Real.log (1 / rho)) l (𝓝 0) := by
    have hq_t : Tendsto (fun rho : ℝ =>
        canonicalFlux (π rho) k a b c d e g rho Edge.AD /
          canonicalFlux (π rho) k a b c d e g rho Edge.DB) l
        (𝓝 (canonicalPi0 k a b c d e g 1 * (a + b) /
          (canonicalPi0 k a b c d e g 4 * d))) := by
      have h := hfluxAD_t.div hfluxDB_t hBD0pos.ne'
      have hdiv : Tendsto ((fun rho : ℝ => canonicalFlux (π rho) k a b c d e g rho Edge.AD) /
          (fun rho : ℝ => canonicalFlux (π rho) k a b c d e g rho Edge.DB)) l
          (𝓝 ((canonicalPi0 k a b c d e g 1 * (a + b)) /
            (canonicalPi0 k a b c d e g 4 * d))) := h
      refine hdiv.congr' ?_
      filter_upwards with rho
      rw [Pi.div_apply]
    have hq0pos : 0 < canonicalPi0 k a b c d e g 1 * (a + b) /
        (canonicalPi0 k a b c d e g 4 * d) := div_pos hAD0pos hBD0pos
    have hlogq_ev : ∀ᶠ rho in l,
        |Real.log (canonicalFlux (π rho) k a b c d e g rho Edge.AD /
          canonicalFlux (π rho) k a b c d e g rho Edge.DB)|
          ≤ |Real.log (canonicalPi0 k a b c d e g 1 * (a + b) /
              (canonicalPi0 k a b c d e g 4 * d))| + Real.log 2 :=
      eventually_abs_log_le_of_tendsto_pos hq_t hq0pos
    have hC3_nn : 0 ≤ (a + b) * (1 + 2 * dB a b c d) *
        (1 + 2 * dLogMax a b c d +
          (|Real.log (canonicalPi0 k a b c d e g 1 * (a + b) /
            (canonicalPi0 k a b c d e g 4 * d))| + Real.log 2)) := by
      have hB := dB_pos ha hb hc hd
      have hM := dLogMax_nonneg ha hb hc hd
      have hlog2 := Real.log_nonneg (by norm_num : (1 : ℝ) ≤ 2)
      positivity
    have hbound : ∀ᶠ rho in l,
        |canonicalFlux (π rho) k a b c d e g rho Edge.BD *
          canonicalEKL (π rho) k a b c d e g rho Edge.BD Edge.DA /
            Real.log (1 / rho)| ≤
          canonicalFlux (π rho) k a b c d e g rho Edge.BD * rho *
            ((a + b) * (1 + 2 * dB a b c d) *
              (1 + 2 * dLogMax a b c d +
                (|Real.log (canonicalPi0 k a b c d e g 1 * (a + b) /
                  (canonicalPi0 k a b c d e g 4 * d))| + Real.log 2)) *
              ∫ t in Set.Ioi (0 : ℝ), (1 + t) ^ 2 * Real.exp (-dMu a b c d * t)) := by
      filter_upwards [self_mem_nhdsWithin, hev_rho1', hev_L1, hev_Lpos, hlogq_ev] with
        rho hρ hρ1 hL1 hLpos hlogq
      have hπrho := hπpos rho hρ
      have hEKL_le := abs_canonicalEKL_BD_DA_le hk ha hb hc hd he hg hρ hρ1 (π rho) hπrho
        (by positivity : 0 ≤ |Real.log (canonicalPi0 k a b c d e g 1 * (a + b) /
          (canonicalPi0 k a b c d e g 4 * d))| + Real.log 2) hlogq hL1
      have hBDnonneg : 0 ≤ canonicalFlux (π rho) k a b c d e g rho Edge.BD :=
        (canonicalFlux_pos hk ha hb hc hd he hg hρ (π rho) hπrho Edge.BD).le
      calc
        |canonicalFlux (π rho) k a b c d e g rho Edge.BD *
          canonicalEKL (π rho) k a b c d e g rho Edge.BD Edge.DA /
            Real.log (1 / rho)|
            = canonicalFlux (π rho) k a b c d e g rho Edge.BD *
                |canonicalEKL (π rho) k a b c d e g rho Edge.BD Edge.DA| /
                  Real.log (1 / rho) := by
                rw [abs_div, abs_mul, abs_of_nonneg hBDnonneg,
                  abs_of_pos hLpos]
        _ ≤ canonicalFlux (π rho) k a b c d e g rho Edge.BD *
              (rho * Real.log (1 / rho) *
                ((a + b) * (1 + 2 * dB a b c d) *
                  (1 + 2 * dLogMax a b c d +
                    (|Real.log (canonicalPi0 k a b c d e g 1 * (a + b) /
                      (canonicalPi0 k a b c d e g 4 * d))| + Real.log 2)) *
                  ∫ t in Set.Ioi (0 : ℝ), (1 + t) ^ 2 * Real.exp (-dMu a b c d * t))) /
                    Real.log (1 / rho) :=
              div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hEKL_le hBDnonneg) hLpos.le
        _ = canonicalFlux (π rho) k a b c d e g rho Edge.BD * rho *
              ((a + b) * (1 + 2 * dB a b c d) *
                (1 + 2 * dLogMax a b c d +
                  (|Real.log (canonicalPi0 k a b c d e g 1 * (a + b) /
                    (canonicalPi0 k a b c d e g 4 * d))| + Real.log 2)) *
                ∫ t in Set.Ioi (0 : ℝ), (1 + t) ^ 2 * Real.exp (-dMu a b c d * t)) := by
              have hLne : Real.log (1 / rho) ≠ 0 := hLpos.ne'
              set C0 : ℝ := (a + b) * (1 + 2 * dB a b c d) *
                (1 + 2 * dLogMax a b c d +
                  (|Real.log (canonicalPi0 k a b c d e g 1 * (a + b) /
                    (canonicalPi0 k a b c d e g 4 * d))| + Real.log 2)) *
                ∫ t in Set.Ioi (0 : ℝ), (1 + t) ^ 2 * Real.exp (-dMu a b c d * t)
              field_simp [hLne]
              try ring
    have hRHS_t : Tendsto (fun rho : ℝ =>
        canonicalFlux (π rho) k a b c d e g rho Edge.BD * rho *
          ((a + b) * (1 + 2 * dB a b c d) *
            (1 + 2 * dLogMax a b c d +
              (|Real.log (canonicalPi0 k a b c d e g 1 * (a + b) /
                (canonicalPi0 k a b c d e g 4 * d))| + Real.log 2)) *
            ∫ t in Set.Ioi (0 : ℝ), (1 + t) ^ 2 * Real.exp (-dMu a b c d * t))) l (𝓝 0) := by
      have h := (hfluxBD_t.mul hrho).mul_const
        ((a + b) * (1 + 2 * dB a b c d) *
          (1 + 2 * dLogMax a b c d +
            (|Real.log (canonicalPi0 k a b c d e g 1 * (a + b) /
              (canonicalPi0 k a b c d e g 4 * d))| + Real.log 2)) *
          ∫ t in Set.Ioi (0 : ℝ), (1 + t) ^ 2 * Real.exp (-dMu a b c d * t))
      simpa using h
    exact tendsto_zero_of_abs_le hRHS_t hbound
  -- D2: main term
  have hD2 : Tendsto (fun rho : ℝ =>
      canonicalFlux (π rho) k a b c d e g rho Edge.AD *
        canonicalEKL (π rho) k a b c d e g rho Edge.AD Edge.DB /
          Real.log (1 / rho)) l
      (𝓝 (canonicalPi0 k a b c d e g 1 * (a + b))) := by
    let rfun : ℝ → ℝ := fun rho =>
      canonicalFlux (π rho) k a b c d e g rho Edge.BD /
        canonicalFlux (π rho) k a b c d e g rho Edge.DA
    let r0 : ℝ := canonicalPi0 k a b c d e g 0 * d /
      (canonicalPi0 k a b c d e g 3 * b + canonicalPi0 k a b c d e g 4 * a)
    have hr0pos : 0 < r0 := div_pos hDBDA0pos hDAden0pos
    have hrred_t : Tendsto (fun rho : ℝ =>
        (π rho 0 * d) / (π rho 3 * b + π rho 4 * a)) l (𝓝 r0) := by
      apply ((hpi 0).mul_const d).div
        (((hpi 3).mul_const b).add ((hpi 4).mul_const a))
      have h3 := hπ0pos 3; have h4 := hπ0pos 4
      positivity
    have hreq : ∀ᶠ rho in l, rfun rho =
        (π rho 0 * d) / (π rho 3 * b + π rho 4 * a) := by
      filter_upwards [self_mem_nhdsWithin] with rho hρ
      simp only [rfun, canonicalFlux_BD, canonicalFlux_DA]
      field_simp [hρ.ne']
      try ring
    have hr_t : Tendsto rfun l (𝓝 r0) := by
      refine hrred_t.congr' ?_
      filter_upwards [hreq] with rho h
      exact h.symm
    have hlogr_ev : ∀ᶠ rho in l, |Real.log (rfun rho)| ≤ |Real.log r0| + Real.log 2 :=
      eventually_abs_log_le_of_tendsto_pos hr_t hr0pos
    let Cr : ℝ := |Real.log r0| + Real.log 2
    have hCr_nn : 0 ≤ Cr := by
      have := abs_nonneg (Real.log r0)
      have hlog2 := Real.log_nonneg (by norm_num : (1 : ℝ) ≤ 2)
      unfold Cr; linarith
    let Ipoly : ℝ := ∫ t in Set.Ioi (0 : ℝ), (1 + t) ^ 2 * Real.exp (-dMu a b c d * t)
    let CR : ℝ := (d * (1 + 2 * dB a b c d)) * (2 * dLogMax a b c d + Cr) * Ipoly
    -- D2 decomposition eventually
    have hint_ev : ∀ᶠ rho in l, IntegrableOn (fun t : ℝ =>
        canonicalKernelDB a b c d rho t *
          Real.log (canonicalKernelDB a b c d rho t /
            (rfun rho * canonicalPhaseKernel a b c d rho canonicalEntryB
              (canonicalExitA a b 1) t))) (Set.Ioi 0) := by
      filter_upwards [self_mem_nhdsWithin, hev_rho1', hlogr_ev] with rho hρ hρ1 hlogr
      have hrpos : 0 < rfun rho := by
        apply div_pos
        · exact canonicalFlux_pos hk ha hb hc hd he hg hρ (π rho) (hπpos rho hρ) Edge.BD
        · exact canonicalFlux_pos hk ha hb hc hd he hg hρ (π rho) (hπpos rho hρ) Edge.DA
      exact integrableOn_kernelDB_mul_log ha hb hc hd hρ hρ1 hrpos hCr_nn hlogr
    have hdecomp_ev : ∀ᶠ rho in l,
        canonicalEKL (π rho) k a b c d e g rho Edge.AD Edge.DB
          = Real.log (1 / rho) *
              (∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t)
            + ∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t *
                Real.log (canonicalKernelDB a b c d rho t /
                  (rfun rho * canonicalPhaseKernel a b c d rho canonicalEntryB
                    (canonicalExitA a b 1) t)) := by
      filter_upwards [self_mem_nhdsWithin, hev_rho1', hint_ev] with rho hρ hρ1 hint
      have h := canonicalEKL_AD_DB_decomp hk ha hb hc hd he hg hρ hρ1 (π rho) (hπpos rho hρ)
        (by simpa [rfun] using hint)
      simpa [rfun] using h
    have hR_bound : ∀ᶠ rho in l,
        |∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t *
            Real.log (canonicalKernelDB a b c d rho t /
              (rfun rho * canonicalPhaseKernel a b c d rho canonicalEntryB
                (canonicalExitA a b 1) t))| ≤ CR := by
      filter_upwards [self_mem_nhdsWithin, hev_rho1', hlogr_ev] with rho hρ hρ1 hlogr
      have hrpos : 0 < rfun rho := by
        apply div_pos
        · exact canonicalFlux_pos hk ha hb hc hd he hg hρ (π rho) (hπpos rho hρ) Edge.BD
        · exact canonicalFlux_pos hk ha hb hc hd he hg hρ (π rho) (hπpos rho hρ) Edge.DA
      have h := abs_integral_kernelDB_mul_log_le ha hb hc hd hρ hρ1 hrpos hCr_nn hlogr
      simpa [CR, Cr, Ipoly] using h
    have hIntF_t := tendsto_integral_canonicalKernelDB hk ha hb hc hd he hg π hπpos hπsum hstat
    have hmain_t : Tendsto (fun rho : ℝ =>
        canonicalFlux (π rho) k a b c d e g rho Edge.AD *
          (∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t)) l
        (𝓝 (canonicalPi0 k a b c d e g 1 * (a + b))) := by
      have h := hfluxAD_t.mul hIntF_t
      simpa using h
    have hflux_ev : ∀ᶠ rho in l,
        |canonicalFlux (π rho) k a b c d e g rho Edge.AD|
          ≤ canonicalPi0 k a b c d e g 1 * (a + b) + 1 := by
      have h := hfluxAD_t.abs
      have hlt : |canonicalPi0 k a b c d e g 1 * (a + b)|
          < canonicalPi0 k a b c d e g 1 * (a + b) + 1 := by
        rw [abs_of_pos hAD0pos]
        linarith
      have hev := h.eventually (Iio_mem_nhds hlt)
      filter_upwards [hev] with rho hr
      exact le_of_lt hr
    have hrem_t : Tendsto (fun rho : ℝ =>
        canonicalFlux (π rho) k a b c d e g rho Edge.AD *
          (∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t *
            Real.log (canonicalKernelDB a b c d rho t /
              (rfun rho * canonicalPhaseKernel a b c d rho canonicalEntryB
                (canonicalExitA a b 1) t))) /
            Real.log (1 / rho)) l (𝓝 0) := by
      have hbound : ∀ᶠ rho in l,
          |canonicalFlux (π rho) k a b c d e g rho Edge.AD *
            (∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t *
              Real.log (canonicalKernelDB a b c d rho t /
                (rfun rho * canonicalPhaseKernel a b c d rho canonicalEntryB
                  (canonicalExitA a b 1) t))) /
              Real.log (1 / rho)|
            ≤ ((canonicalPi0 k a b c d e g 1 * (a + b) + 1) * CR) *
                (Real.log (1 / rho))⁻¹ := by
        filter_upwards [self_mem_nhdsWithin, hev_Lpos, hR_bound, hflux_ev] with
          rho hρ hLpos hR hfl
        have hRint : (∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t *
            Real.log (canonicalKernelDB a b c d rho t /
              (rfun rho * canonicalPhaseKernel a b c d rho canonicalEntryB
                (canonicalExitA a b 1) t))) =
            (∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t *
              Real.log (canonicalKernelDB a b c d rho t /
                (rfun rho * canonicalPhaseKernel a b c d rho canonicalEntryB
                  (canonicalExitA a b 1) t))) := rfl
        calc
          |canonicalFlux (π rho) k a b c d e g rho Edge.AD *
              (∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t *
                Real.log (canonicalKernelDB a b c d rho t /
                  (rfun rho * canonicalPhaseKernel a b c d rho canonicalEntryB
                    (canonicalExitA a b 1) t))) /
                Real.log (1 / rho)|
              = |canonicalFlux (π rho) k a b c d e g rho Edge.AD| *
                  |∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t *
                    Real.log (canonicalKernelDB a b c d rho t /
                      (rfun rho * canonicalPhaseKernel a b c d rho canonicalEntryB
                        (canonicalExitA a b 1) t))| /
                  Real.log (1 / rho) := by
                rw [abs_div, abs_mul, abs_of_pos hLpos]
          _ ≤ (canonicalPi0 k a b c d e g 1 * (a + b) + 1) * CR /
                Real.log (1 / rho) := by
                apply div_le_div_of_nonneg_right
                · exact mul_le_mul hfl hR (abs_nonneg _) (by positivity)
                · exact hLpos.le
          _ = ((canonicalPi0 k a b c d e g 1 * (a + b) + 1) * CR) *
                (Real.log (1 / rho))⁻¹ := by rw [div_eq_mul_inv]
      have hRHS : Tendsto (fun rho : ℝ =>
          ((canonicalPi0 k a b c d e g 1 * (a + b) + 1) * CR) *
            (Real.log (1 / rho))⁻¹) l (𝓝 0) := by
        have h := hinvL.const_mul ((canonicalPi0 k a b c d e g 1 * (a + b) + 1) * CR)
        simpa using h
      exact tendsto_zero_of_abs_le hRHS hbound
    have hcomb : Tendsto (fun rho : ℝ =>
        canonicalFlux (π rho) k a b c d e g rho Edge.AD *
            (∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t) +
          canonicalFlux (π rho) k a b c d e g rho Edge.AD *
            (∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t *
              Real.log (canonicalKernelDB a b c d rho t /
                (rfun rho * canonicalPhaseKernel a b c d rho canonicalEntryB
                  (canonicalExitA a b 1) t))) /
              Real.log (1 / rho)) l
        (𝓝 (canonicalPi0 k a b c d e g 1 * (a + b) + 0)) :=
      hmain_t.add hrem_t
    have hcomb' : Tendsto (fun rho : ℝ =>
        canonicalFlux (π rho) k a b c d e g rho Edge.AD *
            (∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t) +
          canonicalFlux (π rho) k a b c d e g rho Edge.AD *
            (∫ t in Set.Ioi (0 : ℝ), canonicalKernelDB a b c d rho t *
              Real.log (canonicalKernelDB a b c d rho t /
                (rfun rho * canonicalPhaseKernel a b c d rho canonicalEntryB
                  (canonicalExitA a b 1) t))) /
              Real.log (1 / rho)) l
        (𝓝 (canonicalPi0 k a b c d e g 1 * (a + b))) := by
      simpa using hcomb
    refine Filter.Tendsto.congr' ?_ hcomb'
    filter_upwards [self_mem_nhdsWithin, hev_Lpos, hdecomp_ev] with rho hρ hLpos hdec
    rw [hdec]
    field_simp [hLpos.ne']
    try ring
  have hsumD : Tendsto (fun rho : ℝ =>
      canonicalFlux (π rho) k a b c d e g rho Edge.AD *
          canonicalEKL (π rho) k a b c d e g rho Edge.AD Edge.DA /
            Real.log (1 / rho)
        + canonicalFlux (π rho) k a b c d e g rho Edge.AD *
            canonicalEKL (π rho) k a b c d e g rho Edge.AD Edge.DB /
              Real.log (1 / rho)
        + canonicalFlux (π rho) k a b c d e g rho Edge.BD *
            canonicalEKL (π rho) k a b c d e g rho Edge.BD Edge.DB /
              Real.log (1 / rho)
        + canonicalFlux (π rho) k a b c d e g rho Edge.BD *
            canonicalEKL (π rho) k a b c d e g rho Edge.BD Edge.DA /
              Real.log (1 / rho)) l
      (𝓝 (0 + canonicalPi0 k a b c d e g 1 * (a + b) + 0 + 0)) :=
    ((hD1.add hD2).add hD4).add hD3
  have hsumD' : Tendsto (fun rho : ℝ =>
      canonicalFlux (π rho) k a b c d e g rho Edge.AD *
          canonicalEKL (π rho) k a b c d e g rho Edge.AD Edge.DA /
            Real.log (1 / rho)
        + canonicalFlux (π rho) k a b c d e g rho Edge.AD *
            canonicalEKL (π rho) k a b c d e g rho Edge.AD Edge.DB /
              Real.log (1 / rho)
        + canonicalFlux (π rho) k a b c d e g rho Edge.BD *
            canonicalEKL (π rho) k a b c d e g rho Edge.BD Edge.DB /
              Real.log (1 / rho)
        + canonicalFlux (π rho) k a b c d e g rho Edge.BD *
            canonicalEKL (π rho) k a b c d e g rho Edge.BD Edge.DA /
              Real.log (1 / rho)) l
      (𝓝 (canonicalPi0 k a b c d e g 1 * (a + b))) := by
    simpa using hsumD
  refine Filter.Tendsto.congr' ?_ hsumD'
  filter_upwards [hev_Lpos] with rho hLpos
  unfold canonicalTDd
  field_simp [hLpos.ne']
  try ring

theorem canonicalRObs_div_log_tendsto {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (π : ℝ → Fin 5 → ℝ)
    (hπpos : ∀ rho : ℝ, 0 < rho → ∀ i, 0 < π rho i)
    (hπsum : ∀ rho : ℝ, 0 < rho → ∑ i : Fin 5, π rho i = 1)
    (hstat : ∀ rho : ℝ, 0 < rho →
      ∀ j : Fin 5, ∑ i : Fin 5, π rho i * canonicalHiddenW k a b c d e g rho i j = 0) :
    Tendsto (fun rho : ℝ => canonicalRObs (π rho) k a b c d e g rho /
        Real.log (1 / rho))
      (nhdsWithin (0 : ℝ) (Set.Ioi 0))
      (𝓝 (BlindL2.bcAObs k a b c d e g)) := by
  let l := nhdsWithin (0 : ℝ) (Set.Ioi 0)
  have hSA := tendsto_canonicalSA_div_log hk ha hb hc hd he hg π hπpos hπsum hstat
  have hSB := tendsto_canonicalSB_div_log hk ha hb hc hd he hg π hπpos hπsum hstat
  have hSC := tendsto_canonicalSC_div_log hk ha hb hc hd he hg π hπpos hπsum hstat
  have hTD := tendsto_canonicalTDd_div_log hk ha hb hc hd he hg π hπpos hπsum hstat
  have hL := tendsto_log_one_div_rho
  have hev_Lpos : ∀ᶠ rho in l, 0 < Real.log (1 / rho) :=
    hL.eventually (eventually_gt_atTop 0)
  have hsum : Tendsto (fun rho : ℝ =>
      canonicalSA (π rho) k a b c d e g rho / Real.log (1 / rho)
        + canonicalSB (π rho) k a b c d e g rho / Real.log (1 / rho)
        + canonicalSC (π rho) k a b c d e g rho / Real.log (1 / rho)
        + canonicalTDd (π rho) k a b c d e g rho / Real.log (1 / rho)) l
      (𝓝 (canonicalPi0 k a b c d e g 1 * (e + (a + b))
        + canonicalPi0 k a b c d e g 0 * k
        + canonicalPi0 k a b c d e g 2 * g
        + canonicalPi0 k a b c d e g 1 * (a + b))) :=
    ((hSA.add hSB).add hSC).add hTD
  have hsum' : Tendsto (fun rho : ℝ =>
      canonicalSA (π rho) k a b c d e g rho / Real.log (1 / rho)
        + canonicalSB (π rho) k a b c d e g rho / Real.log (1 / rho)
        + canonicalSC (π rho) k a b c d e g rho / Real.log (1 / rho)
        + canonicalTDd (π rho) k a b c d e g rho / Real.log (1 / rho)) l
      (𝓝 (BlindL2.bcAObs k a b c d e g)) := by
    have hbc := bcAObs_eq_sum (k := k) (a := a) (b := b) (c := c) (d := d) (e := e) (g := g)
      hk ha hb hc hd he hg
    have hcomm :
        canonicalPi0 k a b c d e g 1 * (e + (a + b))
          + canonicalPi0 k a b c d e g 0 * k
          + canonicalPi0 k a b c d e g 2 * g
          + canonicalPi0 k a b c d e g 1 * (a + b)
        = BlindL2.bcAObs k a b c d e g := by
      rw [hbc]
      ring
    rw [hcomm] at hsum
    exact hsum
  refine Filter.Tendsto.congr' ?_ hsum'
  filter_upwards [self_mem_nhdsWithin, hev_Lpos] with rho hρ hLpos
  have hπrho := hπpos rho hρ
  rw [canonicalRObs_eq_split hk ha hb hc hd he hg hρ (π rho) hπrho (hstat rho hρ) (hπsum rho hρ)]
  rw [canonicalSAd_eq_SA hk ha hb hc hd he hg hρ (π rho) hπrho (hstat rho hρ)]
  rw [canonicalSBd_eq_SB hk ha hb hc hd he hg hρ (π rho) hπrho (hstat rho hρ)]
  rw [canonicalSCd_eq_SC hk ha hb hc hd he hg hρ (π rho) hπrho (hstat rho hρ)]
  field_simp [hLpos.ne']
  try ring

theorem canonicalRObs_div_sigma_tendsto {k a b c d e g : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (π : ℝ → Fin 5 → ℝ)
    (hπpos : ∀ rho : ℝ, 0 < rho → ∀ i, 0 < π rho i)
    (hπsum : ∀ rho : ℝ, 0 < rho → ∑ i : Fin 5, π rho i = 1)
    (hstat : ∀ rho : ℝ, 0 < rho →
      ∀ j : Fin 5, ∑ i : Fin 5, π rho i * canonicalHiddenW k a b c d e g rho i j = 0) :
    Tendsto (fun rho : ℝ => canonicalRObs (π rho) k a b c d e g rho /
        sigmaCTMC (π rho) (canonicalHiddenW k a b c d e g rho))
      (nhdsWithin (0 : ℝ) (Set.Ioi 0))
      (𝓝 (BlindL2.bcKappa k a b c d e g)) := by
  let l := nhdsWithin (0 : ℝ) (Set.Ioi 0)
  have hR := canonicalRObs_div_log_tendsto hk ha hb hc hd he hg π hπpos hπsum hstat
  have hS := sigmaCTMC_canonical_asymptotic hk ha hb hc hd he hg π hπpos hπsum hstat
  have hD : 0 < BlindL2.bcDen k a b c d e g :=
    BlindL2.bc_den_pos hk ha hb hc hd he hg
  have hAH : 0 < BlindL2.bcAHidden k a b c d e g := by
    unfold BlindL2.bcAHidden
    positivity
  have hquot := hR.div hS hAH.ne'
  have hlim : BlindL2.bcAObs k a b c d e g / BlindL2.bcAHidden k a b c d e g
      = BlindL2.bcKappa k a b c d e g := rfl
  rw [hlim] at hquot
  have hL := tendsto_log_one_div_rho
  have hev_Lpos : ∀ᶠ rho in l, 0 < Real.log (1 / rho) :=
    hL.eventually (eventually_gt_atTop 0)
  have hev_Spos : ∀ᶠ rho in l,
      0 < sigmaCTMC (π rho) (canonicalHiddenW k a b c d e g rho) / Real.log (1 / rho) :=
    hS.eventually (Ioi_mem_nhds hAH)
  refine Filter.Tendsto.congr' ?_ hquot
  filter_upwards [hev_Lpos, hev_Spos] with rho hLpos hSpos
  have hSne : sigmaCTMC (π rho) (canonicalHiddenW k a b c d e g rho) ≠ 0 := by
    intro h0
    rw [h0, zero_div] at hSpos
    exact lt_irrefl 0 hSpos
  rw [Pi.div_apply]
  field_simp [hSne, hLpos.ne']
  try ring

end BlindL3
