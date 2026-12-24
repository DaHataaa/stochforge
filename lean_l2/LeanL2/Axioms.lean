module

public import LeanL2.HMMPath
public import LeanL2.BlindCycle
public import LeanL2.CTMCIntegral
public import LeanL2.SemiMarkovFull
public import LeanL2.PhaseType
public import LeanL2.CanonicalPhase
public import LeanL2.SemiMarkovHidden
public import LeanL2.CanonicalSemiMarkov
public import LeanL2.ObservedAsymptotics
public import LeanL2.ObservedReduction
public import LeanL2.ProjectACanonical
public import LeanL2.ProjectATwoBlock
public import LeanL2.ProjectADissipation
public import LeanL2.ProjectASkeleton
public import LeanL2.ProjectAResolvent
public import LeanL2.ProjectAReversible
public import LeanL2.ProjectATiming
public import LeanL2.ProjectATransparent
public import LeanL2.ProjectAStrictGap
public import LeanL2.ProjectATightness
public import LeanL2.ProjectB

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
#print axioms BlindL3.canonicalLam_prod
#print axioms BlindL3.canonicalLamPlus_neg
#print axioms BlindL3.canonicalLamMinus_neg
#print axioms BlindL3.canonicalQD_spectral
#print axioms BlindL3.canonicalPhaseKernel_eq_spectral
#print axioms BlindL3.canonicalPhaseKernel_zero
#print axioms BlindL3.canonicalPhaseKernel_hasDerivAt
#print axioms BlindL3.canonicalQMat_exp_spectral
#print axioms BlindL3.canonicalQMat_exp_bilinear
#print axioms BlindL3.canonicalPPlus_nonneg
#print axioms BlindL3.canonicalPhaseKernel_nonneg
#print axioms BlindL3.canonicalPhaseKernel_integral_one_D_block
#print axioms BlindL3.integrableOn_canonicalPhaseKernel
#print axioms BlindL3.integral_canonicalPhaseKernel
#print axioms BlindL3.canonicalKernelD_sum
#print axioms BlindL3.canonicalKernelDB_nonneg
#print axioms BlindL3.canonicalKernelDA_nonneg
#print axioms BlindL3.integral_canonicalKernelDB_add_DA
#print axioms BlindL3.revKernel_nonneg
#print axioms BlindL3.edgePathWeight_rev
#print axioms BlindL3.canonicalHiddenW_row_sum
#print axioms BlindL3.canonicalPsi_nonneg
#print axioms BlindL3.canonicalPsi_integrableOn
#print axioms BlindL3.canonicalPsi_row_integral
#print axioms BlindL3.integral_canonicalQMat_exp_apply
#print axioms BlindL3.integral_canonicalPhaseKernel_eq_matrix
#print axioms BlindL3.canonicalInFluxD_dot_integral
#print axioms BlindL3.canonicalFlux_stationary
#print axioms BlindL3.canonicalEdgeWeight_stationary
#print axioms BlindL3.canonicalPsi_revKernel_row_integral
#print axioms BlindL3.canonicalEdgeWeight_sum_one
#print axioms BlindL3.canonicalRObs

#print axioms BlindL3.canonicalStationary_tendsto_pi0
#print axioms BlindL3.sigmaCTMC_canonical_asymptotic
#print axioms BlindL3.canonicalSAd_eq_SA
#print axioms BlindL3.canonicalSBd_eq_SB
#print axioms BlindL3.canonicalSCd_eq_SC
#print axioms BlindL3.canonicalRObs_eq_split
#print axioms BlindL3.tendsto_canonicalSA_div_log
#print axioms BlindL3.tendsto_canonicalSB_div_log
#print axioms BlindL3.tendsto_canonicalSC_div_log
#print axioms BlindL3.tendsto_canonicalTDd_div_log
#print axioms BlindL3.canonicalRObs_div_log_tendsto
#print axioms BlindL3.canonicalRObs_div_sigma_tendsto

#print axioms BlindL3.matrix_pow_entry_nonneg_general
#print axioms BlindL3.matrix_pow_entry_le_general
#print axioms BlindL3.matrix_exp_entry_nonneg_general
#print axioms BlindL3.matrix_exp_diag_ge_one_general
#print axioms BlindL3.matrix_exp_shift_general
#print axioms BlindL3.matrix_exp_entry_nonneg_of_shift_general
#print axioms BlindL3.phaseKernelGen_nonneg_of_shift

#print axioms BlindL3.obsEntryFlux_nonneg
#print axioms BlindL3.obsBlockFlux_nonneg
#print axioms BlindL3.obsEntryVec_nonneg
#print axioms BlindL3.obsExitVec_nonneg
#print axioms BlindL3.obsEdgeKernel_nonneg_of_shift

#print axioms BlindL3.canonical_residual_activity
#print axioms BlindL3.canonical_residual_div_log_tendsto

#print axioms BlindL3.edgeKLIntegral_two_eq_zero
#print axioms BlindL3.semiMarkovRateObs_two_eq_zero

#print axioms BlindL2.fiberKL_nonneg
#print axioms BlindL2.sum_fiberKL
#print axioms BlindL2.klDiv_eq_push_add_sum_fiberKL
#print axioms BlindL2.observed_path_kl_residual_decomp
#print axioms BlindL2.observed_path_residual_nonneg
#print axioms BlindL2.observed_path_kl_eq_hidden_minus_residual

#print axioms BlindL3.observed_skeleton_kl_residual_decomp
#print axioms BlindL3.observed_skeleton_residual_nonneg

#print axioms BlindL2.fiberKL_nonneg_support
#print axioms BlindL2.observed_path_residual_nonneg_support
#print axioms BlindL2.observed_path_kl_eq_hidden_minus_residual_support
#print axioms BlindL3.observed_skeleton_kl_residual_decomp_support
#print axioms BlindL3.observed_skeleton_residual_nonneg_support

#print axioms BlindL3.obsFundamental_mul_negQ
#print axioms BlindL3.negQ_mul_obsFundamental
#print axioms BlindL3.sum_obsEntryVec_eq_one
#print axioms BlindL3.obsBlockFlux_mul_entryVec
#print axioms BlindL3.sum_obsExitVec_eq
#print axioms BlindL3.sum_obsEmbeddedP_eq_one
#print axioms BlindL3.sum_obsEntryFlux_eq
#print axioms BlindL3.sum_pi_obsExitVec_eq_blockFlux
#print axioms BlindL3.obsEdgeWeight_stationary
#print axioms BlindL3.sum_obsEdgeWeight_eq_one

#print axioms BlindL2.fiberKL_of_injective
#print axioms BlindL2.sum_fiberKL_eq_zero_of_injective
#print axioms BlindL2.observed_path_kl_eq_hidden_of_injective
#print axioms BlindL3.edgeKLIntegral_eq_zero_of_revKernel_eq
#print axioms BlindL3.semiMarkovRateObs_eq_zero_of_revKernel_eq

#print axioms BlindL3.revTransition_row_sum
#print axioms BlindL3.edgeChainKL_nonneg
#print axioms BlindL3.edgeChainRate_nonneg
#print axioms BlindL3.edgeChainKL_eq_zero_of_detailed_balance
#print axioms BlindL3.edgeChainRate_eq_zero_of_detailed_balance

#print axioms BlindL3.sum_row_pow_of_row_sum
#print axioms BlindL3.sum_row_exp_eq_exp_of_row_sum
#print axioms BlindL3.sum_row_exp_eq_exp_of_row_sum_neg
#print axioms BlindL3.phaseKernelGen_transparent

#print axioms BlindL3.strictGapHAB0_eq
#print axioms BlindL3.strictGapHBA0_eq
#print axioms BlindL3.strictGapHAB1_eq
#print axioms BlindL3.strictGapHBA1_eq
#print axioms BlindL3.strictGap_wronskian_ne_zero
#print axioms BlindL3.strictGap_wronskian_pos

#print axioms BlindL3.prod_shift_mul
#print axioms BlindL3.gamma_terminal_mul_revRateProduct
#print axioms BlindL3.path_weight_ratio_of_detailed_balance


/-! Project B finite certificates -/
#print axioms BlindL3.hornForm_nonneg
#print axioms BlindL3.horn_inner_cp_nonneg
#print axioms BlindL3.A5_not_completelyPositive
#print axioms BlindL3.B4d_horn_AList
#print axioms BlindL3.B4d_horn_APrimeList
#print axioms BlindL3.B4e_rational_gap
#print axioms BlindL3.B4e_clean_bound
#print axioms BlindL3.B4h_horn_compression
#print axioms BlindL3.B4h_horn_compression_negative
#print axioms BlindL3.B4h_diag_dominance_remainders_positive
#print axioms BlindL3.B4f_beta_positive
#print axioms BlindL3.B4f_M0_remainders_positive
#print axioms BlindL3.B4g_clean_bound
#print axioms BlindL3.matMul_nonneg
#print axioms BlindL3.completelyPositive_compress
#print axioms BlindL3.horn_inner_compression_nonneg
#print axioms BlindL3.horn_inner_APrime5
#print axioms BlindL3.APrime5_not_completelyPositive
#print axioms BlindL3.physicalRingGap_gt_1e4
#print axioms BlindL3.cp_of_abs_le
