module

public import LeanL2.ProjectADissipation
public import LeanL2.CTMCIntegral

/-!
# Project A: CTMC skeleton residual decomposition

Combines the finite-horizon residual decomposition
`KL_obs = N * sigmaDTMC - residual` with uniformization
`sigmaCTMC = lambda * sigmaDTMC(uniformP W lambda)` to obtain the
uniformized-skeleton version of `sigma_hidden = R_obs + sigma_cond`:

`lambda * KL_obs(skeleton) = N * sigmaCTMC(W) - lambda * residual`.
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

variable {S : Type*} [Fintype S] [DecidableEq S]
variable {O : Type*} [Fintype O] [DecidableEq O]

/-- Uniformized-skeleton exact residual decomposition. -/
theorem observed_skeleton_kl_residual_decomp
    (π : S → ℝ) (W : S → S → ℝ) (lam : ℝ) (g : S → O)
    (hπ : ∀ i, 0 < π i) (hπsum : ∑ i, π i = 1)
    (hlam : 0 < lam)
    (hWrow : ∀ i, ∑ j, W i j = 0)
    (hWstat : ∀ j, ∑ i, π i * W i j = 0)
    (hWoff : ∀ i j, i ≠ j → 0 < W i j)
    (hWdiag : ∀ i, -lam < W i i)
    (N : ℕ) :
    let P : S → S → ℝ := uniformP W lam
    let p : (Fin (N + 1) → S) → ℝ := BlindL2.pathWeight π P N
    let q : (Fin (N + 1) → S) → ℝ :=
      BlindL2.pathWeight π (BlindL2.reverseP π P) N
    lam * BlindL2.klDiv (BlindL2.push (BlindL2.pathObs g N) p)
        (BlindL2.push (BlindL2.pathObs g N) q)
      = (N : ℝ) * sigmaCTMC π W
        - lam * ∑ y : (Fin (N + 1) → O),
            BlindL2.fiberKL (BlindL2.pathObs g N) p q y := by
  intro P p q
  have hPpos : ∀ i j, 0 < P i j :=
    uniformP_pos W lam hlam hWoff hWdiag
  have hProw : ∀ i, ∑ j, P i j = 1 :=
    fun i => uniformP_row_sum W lam hWrow hlam.ne' i
  have hPstat : ∀ j, ∑ i, π i * P i j = π j :=
    fun j => uniformP_stationary π W lam hWrow hlam.ne' hWstat j
  have hdec := BlindL2.observed_path_kl_eq_hidden_minus_residual π P g
    hπ hπsum hPpos hProw hPstat N
  have hsupp : ∀ i j, i ≠ j → W i j ≠ 0 → W j i ≠ 0 :=
    fun i j hij _ => (hWoff j i (Ne.symm hij)).ne'
  have hsig : sigmaCTMC π W = lam * BlindL2.sigmaDTMC π P :=
    sigmaCTMC_uniform π W lam hπ hlam hWrow hWstat hsupp
  have hdec' := congrArg (fun x : ℝ => lam * x) hdec
  calc
    lam * BlindL2.klDiv (BlindL2.push (BlindL2.pathObs g N) p)
        (BlindL2.push (BlindL2.pathObs g N) q)
        = lam * ((N : ℝ) * BlindL2.sigmaDTMC π P
            - ∑ y : (Fin (N + 1) → O),
                BlindL2.fiberKL (BlindL2.pathObs g N) p q y) := hdec'
    _ = (N : ℝ) * (lam * BlindL2.sigmaDTMC π P)
          - lam * ∑ y : (Fin (N + 1) → O),
              BlindL2.fiberKL (BlindL2.pathObs g N) p q y := by ring
    _ = (N : ℝ) * sigmaCTMC π W
          - lam * ∑ y : (Fin (N + 1) → O),
              BlindL2.fiberKL (BlindL2.pathObs g N) p q y := by
          rw [← hsig]

/-- The uniformized-skeleton residual sum is nonnegative. -/
theorem observed_skeleton_residual_nonneg
    (π : S → ℝ) (W : S → S → ℝ) (lam : ℝ) (g : S → O)
    (hπ : ∀ i, 0 < π i) (hπsum : ∑ i, π i = 1)
    (hlam : 0 < lam)
    (hWrow : ∀ i, ∑ j, W i j = 0)
    (hWstat : ∀ j, ∑ i, π i * W i j = 0)
    (hWoff : ∀ i j, i ≠ j → 0 < W i j)
    (hWdiag : ∀ i, -lam < W i i) (N : ℕ) :
    0 ≤ ∑ y : (Fin (N + 1) → O),
      BlindL2.fiberKL (BlindL2.pathObs g N)
        (BlindL2.pathWeight π (uniformP W lam) N)
        (BlindL2.pathWeight π (BlindL2.reverseP π (uniformP W lam)) N) y :=
  BlindL2.observed_path_residual_nonneg π (uniformP W lam) g
    hπ hπsum (uniformP_pos W lam hlam hWoff hWdiag)
    (fun i => uniformP_row_sum W lam hWrow hlam.ne' i)
    (fun j => uniformP_stationary π W lam hWrow hlam.ne' hWstat j) N

/-- Sparse-support uniformized-skeleton residual decomposition. -/
theorem observed_skeleton_kl_residual_decomp_support
    (π : S → ℝ) (W : S → S → ℝ) (lam : ℝ) (g : S → O)
    (hπ : ∀ i, 0 < π i) (hπsum : ∑ i, π i = 1)
    (hlam : 0 < lam)
    (hWrow : ∀ i, ∑ j, W i j = 0)
    (hWstat : ∀ j, ∑ i, π i * W i j = 0)
    (hWoff0 : ∀ i j, i ≠ j → 0 ≤ W i j)
    (hWdiag : ∀ i, -lam ≤ W i i)
    (hWsupp : ∀ i j, i ≠ j → W i j ≠ 0 → W j i ≠ 0)
    (N : ℕ) :
    let P : S → S → ℝ := uniformP W lam
    let p : (Fin (N + 1) → S) → ℝ := BlindL2.pathWeight π P N
    let q : (Fin (N + 1) → S) → ℝ :=
      BlindL2.pathWeight π (BlindL2.reverseP π P) N
    lam * BlindL2.klDiv (BlindL2.push (BlindL2.pathObs g N) p)
        (BlindL2.push (BlindL2.pathObs g N) q)
      = (N : ℝ) * sigmaCTMC π W
        - lam * ∑ y : (Fin (N + 1) → O),
            BlindL2.fiberKL (BlindL2.pathObs g N) p q y := by
  intro P p q
  have hP0 : ∀ i j, 0 ≤ P i j :=
    uniformP_nonneg W lam hlam hWoff0 hWdiag
  have hProw : ∀ i, ∑ j, P i j = 1 :=
    fun i => uniformP_row_sum W lam hWrow hlam.ne' i
  have hPstat : ∀ j, ∑ i, π i * P i j = π j :=
    fun j => uniformP_stationary π W lam hWrow hlam.ne' hWstat j
  have hPsupp : ∀ i j, P i j ≠ 0 → P j i ≠ 0 := by
    intro i j hij
    by_cases hEq : i = j
    · subst j
      exact hij
    · have hji : j ≠ i := fun h => hEq h.symm
      have hWij : W i j ≠ 0 := by
        intro h
        apply hij
        unfold P uniformP
        simp [hEq, h]
      have hWji : W j i ≠ 0 := hWsupp i j hEq hWij
      unfold P uniformP
      simp only [hji, if_false, zero_add]
      exact div_ne_zero hWji hlam.ne'
  have hdec := BlindL2.observed_path_kl_eq_hidden_minus_residual_support π P g
    hπ hπsum hP0 hPsupp hProw hPstat N
  have hsig : sigmaCTMC π W = lam * BlindL2.sigmaDTMC π P :=
    sigmaCTMC_uniform π W lam hπ hlam hWrow hWstat hWsupp
  have hdec' := congrArg (fun x : ℝ => lam * x) hdec
  calc
    lam * BlindL2.klDiv (BlindL2.push (BlindL2.pathObs g N) p)
        (BlindL2.push (BlindL2.pathObs g N) q)
        = lam * ((N : ℝ) * BlindL2.sigmaDTMC π P
            - ∑ y : (Fin (N + 1) → O),
                BlindL2.fiberKL (BlindL2.pathObs g N) p q y) := hdec'
    _ = (N : ℝ) * (lam * BlindL2.sigmaDTMC π P)
          - lam * ∑ y : (Fin (N + 1) → O),
              BlindL2.fiberKL (BlindL2.pathObs g N) p q y := by ring
    _ = (N : ℝ) * sigmaCTMC π W
          - lam * ∑ y : (Fin (N + 1) → O),
              BlindL2.fiberKL (BlindL2.pathObs g N) p q y := by
          rw [← hsig]

/-- Sparse-support skeleton residual nonnegativity. -/
theorem observed_skeleton_residual_nonneg_support
    (π : S → ℝ) (W : S → S → ℝ) (lam : ℝ) (g : S → O)
    (hπ : ∀ i, 0 < π i) (hπsum : ∑ i, π i = 1)
    (hlam : 0 < lam)
    (hWrow : ∀ i, ∑ j, W i j = 0)
    (hWstat : ∀ j, ∑ i, π i * W i j = 0)
    (hWoff0 : ∀ i j, i ≠ j → 0 ≤ W i j)
    (hWdiag : ∀ i, -lam ≤ W i i)
    (hWsupp : ∀ i j, i ≠ j → W i j ≠ 0 → W j i ≠ 0)
    (N : ℕ) :
    0 ≤ ∑ y : (Fin (N + 1) → O),
      BlindL2.fiberKL (BlindL2.pathObs g N)
        (BlindL2.pathWeight π (uniformP W lam) N)
        (BlindL2.pathWeight π (BlindL2.reverseP π (uniformP W lam)) N) y := by
  have hP0 : ∀ i j, 0 ≤ uniformP W lam i j :=
    uniformP_nonneg W lam hlam hWoff0 hWdiag
  have hProw : ∀ i, ∑ j, uniformP W lam i j = 1 :=
    fun i => uniformP_row_sum W lam hWrow hlam.ne' i
  have hPstat : ∀ j, ∑ i, π i * uniformP W lam i j = π j :=
    fun j => uniformP_stationary π W lam hWrow hlam.ne' hWstat j
  have hPsupp : ∀ i j, uniformP W lam i j ≠ 0 → uniformP W lam j i ≠ 0 := by
    intro i j hij
    by_cases hEq : i = j
    · subst j
      exact hij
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
  exact BlindL2.observed_path_residual_nonneg_support π (uniformP W lam) g
    hπ hπsum hP0 hPsupp hProw hPstat N

end BlindL3
