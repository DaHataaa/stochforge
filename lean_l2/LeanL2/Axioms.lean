module

public import LeanL2.HMMPath
public import LeanL2.BlindCycle

/-! Axiom audit for the main L2 declarations. -/

set_option linter.style.header false

#print axioms BlindL2.gibbs_finset
#print axioms BlindL2.klDiv_push_le
#print axioms BlindL2.pathWeight_klDiv_eq
#print axioms BlindL2.observed_path_kl_le_sigma
#print axioms BlindL2.observed_pair_kl_le_sigma
#print axioms BlindL2.reverseP_stationary
#print axioms BlindL2.bc_pi_sum
#print axioms BlindL2.bc_AObs_eq
#print axioms BlindL2.bc_kappa_formula
#print axioms BlindL2.bc_kappa_bounds
