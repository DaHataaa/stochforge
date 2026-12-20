module

public import LeanL2.HMMPath
public import LeanL2.BlindCycle
public import LeanL2.CTMCIntegral
public import LeanL2.SemiMarkovFull
public import LeanL2.PhaseType

/-! Axiom audit for the main L2/L3 declarations. -/

set_option linter.style.header false

#print axioms BlindL2.gibbs_finset
#print axioms BlindL2.gibbs_finset_support
#print axioms BlindL2.klDiv_nonneg_support
#print axioms BlindL2.sigmaDTMC_nonneg_support
#print axioms BlindL2.klDiv_push_le
#print axioms BlindL2.klDiv_push_le_support
#print axioms BlindL2.pathWeight_klDiv_eq
#print axioms BlindL2.pathWeight_klDiv_eq_support
#print axioms BlindL2.observed_path_kl_le_sigma
#print axioms BlindL2.observed_path_kl_le_sigma_support
#print axioms BlindL2.observed_pair_kl_le_sigma
#print axioms BlindL2.reverseP_stationary
#print axioms BlindL2.bc_pi_sum
#print axioms BlindL2.bc_AObs_eq
#print axioms BlindL2.bc_kappa_formula
#print axioms BlindL2.bc_kappa_bounds
#print axioms BlindL3.reverseW_row_sum
#print axioms BlindL3.reverseW_stationary
#print axioms BlindL3.reverseW_involutive
#print axioms BlindL3.reverseP_uniformP
#print axioms BlindL3.sigmaCTMC_uniform
#print axioms BlindL3.sigmaCTMC_nonneg
#print axioms BlindL3.sigmaCTMC_nonneg_support
#print axioms BlindL3.integral_exp_density
#print axioms BlindL3.integral_exp_density_mul_time
#print axioms BlindL3.integral_exp_kl
#print axioms BlindL3.integral_exp_kl_nonneg
#print axioms BlindL3.observed_skeleton_kl_le_CTMC
#print axioms BlindL3.observed_skeleton_kl_le_CTMC_support
#print axioms BlindL3.integral_expKernel
#print axioms BlindL3.kernel_ratio_const
#print axioms BlindL3.sigmaCTMC_eq_sum_erase
#print axioms BlindL3.semiMarkovRateFull_eq_sigma
#print axioms BlindL3.diagonal_exp_bilinear
#print axioms BlindL3.diagonal_phaseType_kernel
#print axioms BlindL3.integral_phaseKernel2
#print axioms BlindL3.phaseKernel2_integral_normalized
#print axioms BlindL3.revKernel_involutive
#print axioms BlindL3.integral_revKernel
#print axioms BlindL3.revKernel_row_stochastic
#print axioms BlindL3.canonicalEntryA_sum
#print axioms BlindL3.canonicalQD_row_balance
