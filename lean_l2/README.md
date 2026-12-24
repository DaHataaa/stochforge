# Lean 4 / Mathlib formalisation L2

Project pinned to Lean `v4.37.1` and Mathlib `v4.37.1` (see `lean-toolchain`,
`lake-manifest.json`). `.lake/` is gitignored; Mathlib oleans are fetched with
`lake exe cache get`.

## What is formally proved

L2 declarations are in namespace `BlindL2`; L3 declarations are in namespace `BlindL3`:

| file | declaration | statement |
|---|---|---|
| `LeanL2/FiniteKL.lean` | `gibbs_finset`, `klDiv_nonneg` | Gibbs inequality for finite sums: nonnegative `p`, strictly positive `q`, equal total mass ⇒ `∑ p log(p/q) ≥ 0` |
| `LeanL2/FiniteKL.lean` | `klDiv_push_le`, `klDiv_push_le_support` | deterministic data-processing inequality, full and sparse support |
| `LeanL2/FiniteKL.lean` | `gibbs_finset_support`, `klDiv_nonneg_support` | Gibbs/KL nonnegativity for sparse nonnegative `q` with support containing support of `p` |
| `LeanL2/HMMStep.lean` | `pairWeight_klDiv_eq_sigma` | one-step hidden pair KL equals `sigmaDTMC π P = ∑ i j, π i P i j log(P i j / P^R i j)` |
| `LeanL2/HMMStep.lean` | `observed_pair_kl_le_sigma` | one-step observed pair KL ≤ `sigmaDTMC π P` |
| `LeanL2/HMMStep.lean` | `sigmaDTMC_nonneg_support` | `0 ≤ sigmaDTMC π P` for `P ≥ 0` with symmetric support |
| `LeanL2/HMMStep.lean` | `reverseP_stationary`, `reverseP_row_sum` | time-reversed transition `P^R i j = π j P j i / π i` is stochastic and has stationary `π` |
| `LeanL2/HMMPath.lean` | `pathWeight_sum`, `pathWeight_reverse_sum` | forward/reverse path weights on `Fin (N+1) → S` sum to 1 |
| `LeanL2/HMMPath.lean` | `pathWeight_last_marginal` | marginal of the final hidden state under the path law is `π` |
| `LeanL2/HMMPath.lean` | `pathWeight_klDiv_eq` | hidden path KL = `N * sigmaDTMC π P` |
| `LeanL2/HMMPath.lean` | **`observed_path_kl_le_sigma`, `observed_path_kl_le_sigma_support`** | **finite-horizon L2 theorem:** for any horizon `N`, `KL(observed path ‖ reversed observed path) ≤ N * sigmaDTMC π P`; full positive support and sparse symmetric support |
| `LeanL2/BlindCycle.lean` | `bc_den_pos`, `bc_pi_sum`, `bc_pi_balance_*` | unidirectional blind-cycle stationary weights: positivity, normalisation, exact flow balances for arbitrary positive real rates |
| `LeanL2/BlindCycle.lean` | `bc_AHidden_eq_flux`, `bc_AObs_eq` | closed-form hidden/observed activities and `A_obs = A_hidden - pi3*c` |
| `LeanL2/BlindCycle.lean` | `bc_kappa_formula`, `bc_kappa_bounds` | `kappa = A_obs/A_hidden = 3(a+b+e)/(3a+4b+3e)` and `3/4 ≤ kappa ≤ 1` for arbitrary positive real rates |
| `LeanL2/CTMC.lean` (L3) | `reverseW`, `reverseW_offdiag_nonneg`, `reverseW_row_sum`, `reverseW_stationary`, `reverseW_involutive`, `uniformP`, `uniformP_row_sum`, `uniformP_pos`, `uniformP_stationary` | time-reversed generator is a valid generator with stationary `π` and is an involution; uniformization skeleton `P = I + W/λ`, its stochasticity/positivity/stationarity |
| `LeanL2/CTMC.lean` (L3) | `reverseP_uniformP`, `sigmaCTMC_uniform`, `sigmaCTMC_nonneg`, `sigmaCTMC_nonneg_support` | time reversal commutes with uniformization; `sigmaCTMC π W = λ * sigmaDTMC π (uniformP W λ)`; continuous-time second law `0 ≤ sigmaCTMC` for full support and for sparse symmetric support (including canonical blind-cycle for `rho>0`) |
| `LeanL2/CTMCIntegral.lean` (L3) | `integral_exp_density`, `integral_exp_density_mul_time`, `integral_exp_kl`, `integral_exp_kl_nonneg` | Mathlib integral calculus: `∫_{t>0} q e^{-qt} dt = 1`, `∫ q e^{-qt} t dt = 1/q`, exponential KL integral `log(q/q') + q'/q - 1 ≥ 0` |
| `LeanL2/CTMCIntegral.lean` (L3) | `observed_skeleton_kl_le_CTMC`, `observed_skeleton_kl_le_CTMC_support` | uniformization corollary: `λ * KL_obs(skeleton path) ≤ N * sigmaCTMC π W` for every horizon `N`; full positive and sparse symmetric support |
| `LeanL2/SemiMarkovFull.lean` (L3) | `expKernel`, `edgeStationary`, `semiMarkovRateFull`, `integral_expKernel`, `kernel_ratio_const`, `semiMarkov_integral_eq`, `sigmaCTMC_eq_sum_erase`, **`semiMarkovRateFull_eq_sigma`** | exact semi-Markov rate for a **fully observed** CTMC via exponential kernels and Mathlib integrals: `R_semiMarkov = sigmaCTMC π W` |
| `LeanL2/PhaseType.lean` (L3) | `phaseKernel2`, `diagonal_exp_bilinear`, `diagonal_phaseType_kernel`, `integral_phaseKernel2`, `phaseKernel2_integral_normalized`, `revKernel`, `revKernel_involutive`, `integral_revKernel`, `revKernel_row_stochastic`, `canonicalQD`, `canonicalEntryA`, `canonicalExitA/B`, `canonicalQD_row_balance` | two-component exponential phase-type kernel (positivity, integral, normalization) and its identity with `v exp(diagonal(λ1,λ2) t) r` via Mathlib matrix exponential, semi-Markov time-reversal kernel involution and row-stochasticity, explicit hidden block `D={3,4}` sub-generator/entry/exit algebra |
| `LeanL2/SemiMarkovHidden.lean` (L3) | `edgeP`, `edgeMean`, `meanJumpTime`, `semiMarkovRateObs`, `edgePathWeight`, `edgePathWeight_rev`, `revKernel_nonneg` | abstract hidden semi-Markov KL rate functional on finite directed edges; exact finite-path reversal identity for stationarity semi-Markov laws |
| `LeanL2/CanonicalSemiMarkov.lean` (L3) | `canonicalHiddenW`, `Block`, `Edge`, `canonicalPhi`, `canonicalPsi`, `canonicalPhiD`, `canonicalPsi_nonneg`, `canonicalPsi_integrableOn`, `canonicalPsi_row_integral`, `integral_canonicalQMat_exp_apply`, `integral_canonicalPhaseKernel_eq_matrix`, `canonicalInFluxD_dot_integral`, `canonicalFlux_stationary`, `canonicalEdgeWeight_stationary`, `canonicalEdgeWeight_sum_one`, `canonicalPsi_revKernel_row_integral`, `canonicalRObs` | canonical 5-state blind-cycle hidden semi-Markov model: explicit edge phase-type kernels, row-stochastic embedded chain, hidden-stationary flux edge weights, stationarity, row-stochastic reversed kernels, and the exact `canonicalRObs` rate |
| `LeanL2/CanonicalPhase.lean` (L3) | `canonicalTrace`, `canonicalDet`, `canonicalDisc`, `canonicalLamPlus/Minus`, `canonicalPPlus/Minus`, `canonicalQD_spectral`, `canonicalPhaseKernel`, `canonicalQMat_exp_spectral`, `canonicalQMat_exp_bilinear`, `canonicalPPlus_nonneg`, `canonicalPhaseKernel_nonneg`, `canonicalPhaseKernel_integral_one_D_block`, `canonicalKernelD_sum`, `integral_canonicalKernelDB_add_DA` | **explicit phase-type kernel of the non-diagonal hidden block `D={3,4}`**: discriminant/eigenvalues/Vieta, spectral projectors `P±`, `Q=λ+P++λ-P-`, diagonalisation of the matrix exponential `exp(t Q_D)=e^{λ+t}P++e^{λ-t}P-` via `Matrix.exp_conj`/`Matrix.exp_diagonal`, identification `v exp(t Q_D) r = canonicalPhaseKernel = c+e^{λ+t}+c-e^{λ-t}`, entrywise nonnegativity of `P+` and of the kernel for `v,r≥0, t≥0`, integrability, closed-form integral and normalisation `∫(K_DB+K_DA)=1` |

| `LeanL2/ProjectB.lean` (Project B, v1.60.0) | `hornForm_nonneg`, `horn_inner_cp_nonneg`, `A5_not_completelyPositive`, `CPn`, `completelyPositive_compress`, `horn_inner_compression_nonneg`, `B4d_horn_AList`, `B4d_horn_APrimeList`, `B4e_rational_gap`, `B4e_clean_bound`, `B4f_beta_positive`, `B4f_M0_remainders_positive`, `B4g_clean_bound`, `B4h_horn_compression`, `B4h_horn_compression_negative`, `B4h_diag_dominance_remainders_positive` | copositivity of the Horn quadratic form on the nonnegative orthant; nonnegativity of the Horn functional on completely positive matrices; non-complete-positivity of the five-port matrix `A` of B4d; the nonnegative-compression lemma `P K P^T`; exact rational certificates for Theorems B4d, B4e, B4f, B4g and B4h |

Assumptions for the hidden-Markov theorem: finite state spaces `S`, `O`;
`π i > 0`, `∑ i, π i = 1`; `P i j > 0`, `∀ i, ∑ j, P i j = 1`;
stationarity `∀ i, ∑ j, π j * P j i = π i`. The observation is deterministic
`g : S → O` and is applied coordinatewise to paths.

No `sorry`/`admit`; `LeanL2/Axioms.lean` prints only the standard axioms
`[propext, Classical.choice, Quot.sound]` for all main theorems.

## Reproduce

```powershell
cd lean_l2
lake exe cache get
lake build
lake build LeanL2.Axioms
```

Lean is provided by the shared elan installation (`ELAN_HOME`, on this machine
`D:\Program Files\elan`, with `%ELAN_HOME%\bin` in `PATH`).

`lake build` takes about 4 seconds once the Mathlib cache is present.

## Scope / honest boundary

L2 formalises: finite Gibbs inequality, deterministic data-processing
inequality, the finite-horizon hidden Markov observed-path KL bound
`KL_obs(path) <= N * sigmaDTMC` for arbitrary horizon `N`, and the general
real-parameter algebra of the canonical blind-cycle unidirectional model
(`pi`, balances, `A_hidden`, `A_obs`, `kappa in [3/4,1]`).

L3 (`CTMC.lean`, `CTMCIntegral.lean`, `SemiMarkovFull.lean`) adds
continuous-time thermodynamics: time-reversed generator, uniformization
`P = I + W/λ`, `sigmaCTMC = λ * sigmaDTMC`, continuous-time second law
`0 ≤ sigmaCTMC` (full and sparse symmetric support), exact exponential
waiting-time integrals, exponential KL integral
`log(q/q') + q'/q - 1`, uniformization corollary
`λ * KL_obs(skeleton path) ≤ N * sigmaCTMC`, and the exact semi-Markov rate
for a fully observed CTMC:
`semiMarkovRateFull_eq_sigma : semiMarkovRateFull π W = sigmaCTMC π W`,
proved via `expKernel W b c t = W b c exp(-q_b t)`, edge stationary weights
and Lebesgue integrals.

`PhaseType.lean` adds the next L3 phase-type layer: two-component exponential
kernel integration/normalization, semi-Markov time-reversal kernel involution,
and explicit algebra of the hidden block `D={3,4}` (`canonicalQD`, entry and
exit vectors, row balance).

`CanonicalPhase.lean` closes point 1 of L3: the non-diagonal sub-generator
`canonicalQD` is diagonalised, the matrix exponential is computed explicitly,
the two-exponential phase kernel is identified with `v exp(t Q_D) r`, and its
nonnegativity, integrability, closed-form integral and normalisation
`∫(K_DB + K_DA) = 1` are proved.

`SemiMarkovHidden.lean` formalises the abstract hidden semi-Markov KL rate
functional on finite directed edges and the exact finite-path reversal
identity. `CanonicalSemiMarkov.lean` instantiates it for the canonical
five-state blind-cycle model: explicit edge phase-type kernels, row
stochasticity of the embedded edge chain, hidden-stationary flux edge weights,
their stationarity, row-stochasticity of the reversed kernels, and the exact
canonical observed rate `canonicalRObs`.

Theorem 2 (`rho -> 0` visibility limit) is now fully formalised in
`VisibilityLimit.lean`, `ObservedLimit.lean`, `DBlockBounds.lean`, and
`ObservedAsymptotics.lean`: `canonicalStationary_tendsto_pi0`,
`sigmaCTMC_canonical_asymptotic`, `canonicalRObs_div_log_tendsto`, and
`canonicalRObs_div_sigma_tendsto : R_obs / sigma -> bcKappa`.
The earlier note follows: L1 (`../lean/BlindCertificate.lean`) covers the rational algebra and
TUR inequalities of the canonical blind-cycle instance.


## L3 point 3 closed

- `VisibilityLimit.lean`: stationary convergence `pi_rho -> bcPi*`, entropy asymptotic `sigmaCTMC ~ bcAHidden * log(1/rho)`.
- `ObservedLimit.lean` + `DBlockBounds.lean`: singleton-block collapse of `canonicalRObs`, explicit D-block phase-type kernel and matrix-exponential bounds.
- `ObservedAsymptotics.lean`: exact decomposition of `R_obs`, `R_obs / log(1/rho) -> bcAObs`, and final `R_obs / sigma -> bcKappa = 3(a+b+e)/(3a+4b+3e)`.
