module

public import LeanL2.CTMC
public import LeanL2.HMMPath

/-!
# L3: exponential waiting-time integrals and uniformization bound

This file adds the analytic core of the continuous-time layer in Lean+Mathlib:

* `integral_exp_density`: `∫_{t>0} q exp(-q t) dt = 1` for `q > 0`;
* `integral_exp_density_mul_time`: `∫_{t>0} q exp(-q t) t dt = 1/q`;
* `integral_exp_kl`: the exact KL integral between two exponential waiting-time
  densities,
  `∫_{t>0} q exp(-q t) log((q exp(-q t))/(q' exp(-q' t))) dt
      = log(q/q') + q'/q - 1`;
* `observed_skeleton_kl_le_CTMC`: uniformization corollary: for any horizon `N`,
  `λ * KL(observed skeleton path || reversed observed skeleton path)
      ≤ N * sigmaCTMC π W`.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedFintypeInType false
set_option linter.unusedDecidableInType false
set_option linter.unusedSimpArgs false

@[expose] public section

open scoped BigOperators
open MeasureTheory Filter

namespace BlindL3

variable {S : Type*} [Fintype S] [DecidableEq S]

lemma integral_exp_density (q : ℝ) (hq : 0 < q) :
    ∫ t in Set.Ioi (0 : ℝ), q * Real.exp (-q * t) = 1 := by
  have h := integral_exp_mul_Ioi (a := -q) (by linarith) (c := 0)
  have hqint : (∫ t in Set.Ioi (0 : ℝ), Real.exp (-q * t)) = 1 / q := by
    simpa using h
  calc
    ∫ t in Set.Ioi (0 : ℝ), q * Real.exp (-q * t)
        = q * ∫ t in Set.Ioi (0 : ℝ), Real.exp (-q * t) := by
          rw [MeasureTheory.integral_const_mul]
    _ = q * (1 / q) := by rw [hqint]
    _ = 1 := by field_simp

lemma integrableOn_time_mul_exp (q : ℝ) (hq : 0 < q) :
    IntegrableOn (fun t : ℝ => t * Real.exp (-q * t)) (Set.Ioi 0) := by
  have hgamma : IntegrableOn (fun x : ℝ => Real.exp (-x) * x ^ ((2 : ℝ) - 1))
      (Set.Ioi 0) := Real.GammaIntegral_convergent (s := 2) (by norm_num)
  have hcomp : IntegrableOn
      (fun t : ℝ => Real.exp (-(q * t)) * (q * t) ^ ((2 : ℝ) - 1)) (Set.Ioi 0) :=
    (MeasureTheory.integrableOn_Ioi_comp_mul_left_iff
      (fun x : ℝ => Real.exp (-x) * x ^ ((2 : ℝ) - 1)) 0 hq).2 (by simpa using hgamma)
  have hscaled : IntegrableOn
      (fun t : ℝ => q⁻¹ * (Real.exp (-(q * t)) * (q * t) ^ ((2 : ℝ) - 1)))
      (Set.Ioi 0) :=
    (MeasureTheory.Integrable.const_mul (μ := volume.restrict (Set.Ioi (0 : ℝ)))
      hcomp q⁻¹)
  refine hscaled.congr_fun ?_ measurableSet_Ioi
  intro t ht
  dsimp only
  rw [show (2 : ℝ) - 1 = 1 by norm_num, Real.rpow_one]
  field_simp [hq.ne']

lemma integral_time_mul_exp (q : ℝ) (hq : 0 < q) :
    ∫ t in Set.Ioi (0 : ℝ), t * Real.exp (-q * t) = (1 / q) ^ 2 := by
  have h := Real.integral_rpow_mul_exp_neg_mul_Ioi (a := 2) (r := q) (by norm_num) hq
  rw [Real.Gamma_two, mul_one] at h
  have hpow : (1 / q) ^ (2 : ℝ) = (1 / q) ^ (2 : ℕ) := by
    rw [show (2 : ℝ) = ((2 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
  rw [hpow] at h
  have hcongr : (∫ t in Set.Ioi (0 : ℝ), t * Real.exp (-q * t))
      = ∫ t in Set.Ioi (0 : ℝ), t ^ ((2 : ℝ) - 1) * Real.exp (-(q * t)) := by
    apply MeasureTheory.setIntegral_congr_fun measurableSet_Ioi
    intro t ht
    dsimp only
    rw [show (2 : ℝ) - 1 = 1 by norm_num, Real.rpow_one]
    rw [show -q * t = -(q * t) by ring]
  exact hcongr.trans h

lemma integral_exp_density_mul_time (q : ℝ) (hq : 0 < q) :
    ∫ t in Set.Ioi (0 : ℝ), (q * Real.exp (-q * t)) * t = 1 / q := by
  have hbase := integral_time_mul_exp q hq
  calc
    ∫ t in Set.Ioi (0 : ℝ), (q * Real.exp (-q * t)) * t
        = q * ∫ t in Set.Ioi (0 : ℝ), t * Real.exp (-q * t) := by
          rw [← MeasureTheory.integral_const_mul]
          apply MeasureTheory.setIntegral_congr_fun measurableSet_Ioi
          intro t ht
          ring
    _ = q * (1 / q) ^ 2 := by rw [hbase]
    _ = 1 / q := by field_simp

lemma integrableOn_exp_density_mul_time (q : ℝ) (hq : 0 < q) :
    IntegrableOn (fun t : ℝ => (q * Real.exp (-q * t)) * t) (Set.Ioi 0) := by
  have hbase := integrableOn_time_mul_exp q hq
  have h : IntegrableOn (fun t : ℝ => q * (t * Real.exp (-q * t))) (Set.Ioi 0) :=
    (MeasureTheory.Integrable.const_mul
      (μ := volume.restrict (Set.Ioi (0 : ℝ))) hbase q)
  refine MeasureTheory.IntegrableOn.congr_fun h ?_ measurableSet_Ioi
  intro t ht
  dsimp only
  ring

lemma integrableOn_exp_density (q : ℝ) (hq : 0 < q) :
    IntegrableOn (fun t : ℝ => q * Real.exp (-q * t)) (Set.Ioi 0) := by
  have hexp : IntegrableOn (fun t : ℝ => Real.exp (-q * t)) (Set.Ioi 0) := by
    simpa [neg_mul] using integrableOn_exp_mul_Ioi (a := -q) (by linarith) (c := 0)
  exact (MeasureTheory.Integrable.const_mul
    (μ := volume.restrict (Set.Ioi (0 : ℝ))) hexp q)

/-- KL integral between two exponential waiting-time densities with rates
`q, q' > 0`. -/
lemma integral_exp_kl (q q' : ℝ) (hq : 0 < q) (hq' : 0 < q') :
    ∫ t in Set.Ioi (0 : ℝ),
        (q * Real.exp (-q * t)) *
          Real.log ((q * Real.exp (-q * t)) / (q' * Real.exp (-q' * t)))
      = Real.log (q / q') + q' / q - 1 := by
  have hlog : ∀ t : ℝ,
      Real.log ((q * Real.exp (-q * t)) / (q' * Real.exp (-q' * t)))
        = Real.log (q / q') + (q' - q) * t := by
    intro t
    have hnum : q * Real.exp (-q * t) ≠ 0 :=
      (mul_pos hq (Real.exp_pos _)).ne'
    have hden : q' * Real.exp (-q' * t) ≠ 0 :=
      (mul_pos hq' (Real.exp_pos _)).ne'
    rw [Real.log_div hnum hden]
    rw [Real.log_mul hq.ne' (Real.exp_pos _).ne']
    rw [Real.log_mul hq'.ne' (Real.exp_pos _).ne']
    rw [Real.log_exp, Real.log_exp]
    rw [Real.log_div hq.ne' hq'.ne']
    ring
  have hcongr :
      ∫ t in Set.Ioi (0 : ℝ),
          (q * Real.exp (-q * t)) *
            Real.log ((q * Real.exp (-q * t)) / (q' * Real.exp (-q' * t)))
        = ∫ t in Set.Ioi (0 : ℝ),
            (Real.log (q / q') * (q * Real.exp (-q * t)) +
              (q' - q) * ((q * Real.exp (-q * t)) * t)) := by
    apply MeasureTheory.setIntegral_congr_fun measurableSet_Ioi
    intro t ht
    dsimp only
    rw [hlog t]
    ring
  rw [hcongr]
  have hint1 := integrableOn_exp_density q hq
  have hint2 := integrableOn_exp_density_mul_time q hq
  have h1 : IntegrableOn
      (fun t : ℝ => Real.log (q / q') * (q * Real.exp (-q * t))) (Set.Ioi 0) :=
    (MeasureTheory.Integrable.const_mul
      (μ := volume.restrict (Set.Ioi (0 : ℝ))) hint1 (Real.log (q / q')))
  have h2 : IntegrableOn
      (fun t : ℝ => (q' - q) * ((q * Real.exp (-q * t)) * t)) (Set.Ioi 0) :=
    (MeasureTheory.Integrable.const_mul
      (μ := volume.restrict (Set.Ioi (0 : ℝ))) hint2 (q' - q))
  rw [MeasureTheory.integral_add h1 h2]
  rw [MeasureTheory.integral_const_mul (Real.log (q / q'))
      (fun t => q * Real.exp (-q * t))]
  rw [MeasureTheory.integral_const_mul (q' - q)
      (fun t => (q * Real.exp (-q * t)) * t)]
  rw [integral_exp_density q hq, integral_exp_density_mul_time q hq]
  field_simp [hq.ne']
  ring

/-- **L3 uniformization corollary of the finite-horizon observed-KL bound.**
For any horizon `N`, the uniformized skeleton observed-path KL, multiplied by
the uniformization rate `λ`, is bounded by `N * sigmaCTMC π W`. -/
theorem observed_skeleton_kl_le_CTMC {O : Type*} [Fintype O] [DecidableEq O]
    (π : S → ℝ) (W : S → S → ℝ) (lam : ℝ) (g : S → O)
    (hπ : ∀ i, 0 < π i)
    (hπsum : ∑ i, π i = 1)
    (hlam : 0 < lam)
    (hWrow : ∀ i, ∑ j, W i j = 0)
    (hWstat : ∀ j, ∑ i, π i * W i j = 0)
    (hWoff : ∀ i j, i ≠ j → 0 < W i j)
    (hWdiag : ∀ i, -lam < W i i)
    (N : ℕ) :
    lam * BlindL2.klDiv
            (BlindL2.push (BlindL2.pathObs g N) (BlindL2.pathWeight π (uniformP W lam) N))
            (BlindL2.push (BlindL2.pathObs g N)
              (BlindL2.pathWeight π
                (BlindL2.reverseP π (uniformP W lam)) N))
      ≤ (N : ℝ) * sigmaCTMC π W := by
  classical
  have hPpos : ∀ i j, 0 < uniformP W lam i j :=
    uniformP_pos W lam hlam hWoff hWdiag
  have hProw : ∀ i, ∑ j, uniformP W lam i j = 1 :=
    fun i => uniformP_row_sum W lam hWrow hlam.ne' i
  have hPstat : ∀ j, ∑ i, π i * uniformP W lam i j = π j :=
    fun j => uniformP_stationary π W lam hWrow hlam.ne' hWstat j
  have hL2 := BlindL2.observed_path_kl_le_sigma π (uniformP W lam) g
    hπ hπsum hPpos hProw hPstat N
  have hsupp : ∀ i j, i ≠ j → W i j ≠ 0 → W j i ≠ 0 :=
    fun i j hij _ => (hWoff j i (Ne.symm hij)).ne'
  have hsig : sigmaCTMC π W = lam * BlindL2.sigmaDTMC π (uniformP W lam) :=
    sigmaCTMC_uniform π W lam hπ hlam hWrow hWstat hsupp
  calc
    lam * BlindL2.klDiv
            (BlindL2.push (BlindL2.pathObs g N) (BlindL2.pathWeight π (uniformP W lam) N))
            (BlindL2.push (BlindL2.pathObs g N)
              (BlindL2.pathWeight π
                (BlindL2.reverseP π (uniformP W lam)) N))
        ≤ lam * ((N : ℝ) * BlindL2.sigmaDTMC π (uniformP W lam)) :=
          mul_le_mul_of_nonneg_left hL2 hlam.le
    _ = (N : ℝ) * (lam * BlindL2.sigmaDTMC π (uniformP W lam)) := by ring
    _ = (N : ℝ) * sigmaCTMC π W := by rw [← hsig]

/-- **L3 uniformization corollary for sparse symmetric support**:
`λ * KL_obs(skeleton path) ≤ N * sigmaCTMC π W` for nonnegative off-diagonal
`W` with symmetric support (e.g. canonical blind-cycle model for `rho>0`). -/
theorem observed_skeleton_kl_le_CTMC_support {O : Type*} [Fintype O] [DecidableEq O]
    (π : S → ℝ) (W : S → S → ℝ) (lam : ℝ) (g : S → O)
    (hπ : ∀ i, 0 < π i)
    (hπsum : ∑ i, π i = 1)
    (hlam : 0 < lam)
    (hWrow : ∀ i, ∑ j, W i j = 0)
    (hWstat : ∀ j, ∑ i, π i * W i j = 0)
    (hWoff0 : ∀ i j, i ≠ j → 0 ≤ W i j)
    (hWdiag : ∀ i, -lam ≤ W i i)
    (hWsupp : ∀ i j, i ≠ j → W i j ≠ 0 → W j i ≠ 0)
    (N : ℕ) :
    lam * BlindL2.klDiv
            (BlindL2.push (BlindL2.pathObs g N) (BlindL2.pathWeight π (uniformP W lam) N))
            (BlindL2.push (BlindL2.pathObs g N)
              (BlindL2.pathWeight π
                (BlindL2.reverseP π (uniformP W lam)) N))
      ≤ (N : ℝ) * sigmaCTMC π W := by
  classical
  have hP0 : ∀ i j, 0 ≤ uniformP W lam i j :=
    uniformP_nonneg W lam hlam hWoff0 hWdiag
  have hProw : ∀ i, ∑ j, uniformP W lam i j = 1 :=
    fun i => uniformP_row_sum W lam hWrow hlam.ne' i
  have hPstat : ∀ j, ∑ i, π i * uniformP W lam i j = π j :=
    fun j => uniformP_stationary π W lam hWrow hlam.ne' hWstat j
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
  have hL2 := BlindL2.observed_path_kl_le_sigma_support π (uniformP W lam) g
    hπ hπsum hP0 hPsupp hProw hPstat N
  have hsig : sigmaCTMC π W = lam * BlindL2.sigmaDTMC π (uniformP W lam) :=
    sigmaCTMC_uniform π W lam hπ hlam hWrow hWstat hWsupp
  calc
    lam * BlindL2.klDiv
            (BlindL2.push (BlindL2.pathObs g N) (BlindL2.pathWeight π (uniformP W lam) N))
            (BlindL2.push (BlindL2.pathObs g N)
              (BlindL2.pathWeight π
                (BlindL2.reverseP π (uniformP W lam)) N))
        ≤ lam * ((N : ℝ) * BlindL2.sigmaDTMC π (uniformP W lam)) :=
          mul_le_mul_of_nonneg_left hL2 hlam.le
    _ = (N : ℝ) * (lam * BlindL2.sigmaDTMC π (uniformP W lam)) := by ring
    _ = (N : ℝ) * sigmaCTMC π W := by rw [← hsig]

/-- Exponentials waiting-time KL is nonnegative (a special case of Gibbs). -/
lemma integral_exp_kl_nonneg (q q' : ℝ) (hq : 0 < q) (hq' : 0 < q') :
    0 ≤ Real.log (q / q') + q' / q - 1 := by
  have h := Real.log_le_sub_one_of_pos (div_pos hq' hq)
  have hlog : Real.log (q' / q) = - Real.log (q / q') := by
    rw [Real.log_div hq'.ne' hq.ne', Real.log_div hq.ne' hq'.ne']
    ring
  have h' : -Real.log (q / q') ≤ q' / q - 1 := by
    linarith [h, hlog]
  linarith

end BlindL3
