module

public import LeanL2.ObservedReduction

/-!
# Project A: resolvent form of the general semi-Markov reduction

For a finite hidden CTMC generator `W` with deterministic observation
`obs : S → B`, this file defines the finite phase-type fundamental matrix
`S_b = (-Q_b)⁻¹` of each block, the embedded observed transition matrix
`P[(a,b),(b,c)] = v_{a,b} S_b r_{b,c}`, the flux edge weights
`rho_{a,b} = J_{a,b} / A_obs`, and proves:

* row normalisation: `∑_c P[(a,b),(b,c)] = 1`;
* stationarity of the flux edge weights:
  `∑_a rho_{a,b} P[(a,b),(b,c)] = rho_{b,c}`.

These are the finite-state algebraic normalization/stationarity statements for
the general semi-Markov reduction. (The identification of `S_b` with
`∫_0^∞ exp(t Q_b) dt` is the analytic phase-type layer.)
-/

set_option linter.unusedSectionVars false
set_option linter.unusedFintypeInType false
set_option linter.unusedDecidableInType false
set_option linter.unusedSimpArgs false
set_option linter.unusedVariables false
set_option linter.unusedTactic false
set_option linter.style.header false
set_option linter.style.longLine false
set_option linter.style.numericProjections false

@[expose] public section

open scoped BigOperators Matrix Topology
open MeasureTheory Filter

namespace BlindL3

variable {S B : Type*} [Fintype S] [DecidableEq S] [Fintype B] [DecidableEq B]

/-- Fundamental matrix `S_b = (-Q_b)⁻¹` of a hidden block `b`. -/
noncomputable def obsFundamental (W : Matrix S S ℝ) (obs : S → B) (b : B) :
    Matrix {i : S // obs i = b} {i : S // obs i = b} ℝ :=
  (-obsBlockSubGenerator W obs b)⁻¹

/-- Embedded observed edge transition probability `P[(a,b),(b,c)]`. -/
noncomputable def obsEmbeddedP (W : Matrix S S ℝ) (π : S → ℝ) (obs : S → B)
    (a b c : B) : ℝ :=
  ∑ i : {i : S // obs i = b}, ∑ j : {i : S // obs i = b},
    obsEntryVec W π obs a b i * obsFundamental W obs b i j *
      obsExitVec W obs b c j

/-- Total observed activity `A_obs = ∑_{a,b} J_{a,b}`. -/
noncomputable def obsTotalActivity (W : Matrix S S ℝ) (π : S → ℝ) (obs : S → B) : ℝ :=
  ∑ a : B, ∑ b : B, obsBlockFlux W π obs a b

/-- Stationary flux weight of directed observed edge `(a,b)`. -/
noncomputable def obsEdgeWeight (W : Matrix S S ℝ) (π : S → ℝ) (obs : S → B)
    (a b : B) : ℝ :=
  obsBlockFlux W π obs a b / obsTotalActivity W π obs

/-- Incoming external hidden flux vector into block `b`: sum over source blocks. -/
noncomputable def obsIncomingVec (W : Matrix S S ℝ) (π : S → ℝ) (obs : S → B)
    (b : B) (i : {i : S // obs i = b}) : ℝ :=
  ∑ a : B, obsEntryFlux W π obs a b i

lemma obsFundamental_mul_negQ {W : Matrix S S ℝ} {obs : S → B} {b : B}
    (hdet : (-obsBlockSubGenerator W obs b).det ≠ 0) :
    obsFundamental W obs b * (-obsBlockSubGenerator W obs b) = 1 := by
  unfold obsFundamental
  exact Matrix.nonsing_inv_mul _ (isUnit_iff_ne_zero.mpr hdet)

lemma negQ_mul_obsFundamental {W : Matrix S S ℝ} {obs : S → B} {b : B}
    (hdet : (-obsBlockSubGenerator W obs b).det ≠ 0) :
    (-obsBlockSubGenerator W obs b) * obsFundamental W obs b = 1 := by
  unfold obsFundamental
  exact Matrix.mul_nonsing_inv _ (isUnit_iff_ne_zero.mpr hdet)

lemma sum_obsEntryVec_eq_one {W : Matrix S S ℝ} {π : S → ℝ} {obs : S → B}
    (a b : B) (hJ : obsBlockFlux W π obs a b ≠ 0) :
    (∑ i : {i : S // obs i = b}, obsEntryVec W π obs a b i) = 1 := by
  have hJ' : (∑ i : {i : S // obs i = b}, obsEntryFlux W π obs a b i) ≠ 0 := by
    simpa [obsBlockFlux] using hJ
  unfold obsEntryVec obsBlockFlux
  rw [← Finset.sum_div]
  field_simp [hJ']

lemma obsBlockFlux_mul_entryVec {W : Matrix S S ℝ} {π : S → ℝ} {obs : S → B}
    (hπ : ∀ i, 0 ≤ π i) (hW : ∀ i j, 0 ≤ W i j) (a b : B)
    (i : {i : S // obs i = b}) :
    obsBlockFlux W π obs a b * obsEntryVec W π obs a b i
      = obsEntryFlux W π obs a b i := by
  by_cases hJ : obsBlockFlux W π obs a b = 0
  · have hsum0 : (∑ j : {j : S // obs j = b},
        obsEntryFlux W π obs a b j) = 0 := by
      simpa [obsBlockFlux] using hJ
    have hz := (Finset.sum_eq_zero_iff_of_nonneg
      (fun j _ => obsEntryFlux_nonneg hπ hW a b j)).mp hsum0
    have hzero : obsEntryFlux W π obs a b i = 0 := hz i (Finset.mem_univ i)
    rw [hJ, zero_mul, hzero]
  · unfold obsEntryVec
    field_simp [hJ]

/-- Sum of exit vectors over all target blocks equals minus the row sum of the
block sub-generator. -/
lemma sum_obsExitVec_eq {W : Matrix S S ℝ} {obs : S → B}
    (hWrow : ∀ i, ∑ j : S, W i j = 0) (b : B) (i : {i : S // obs i = b}) :
    (∑ c : B, obsExitVec W obs b c i)
      = - ∑ j : {j : S // obs j = b}, obsBlockSubGenerator W obs b i j := by
  have h1 : (∑ c : B, obsExitVec W obs b c i)
      = ∑ j : S, (if obs j = b then 0 else W i.val j) := by
    calc
      (∑ c : B, obsExitVec W obs b c i)
          = ∑ c : B, (if b = c then 0
              else ∑ j : {j : S // obs j = c}, W i.val j.val) := by
              apply Finset.sum_congr rfl
              intro c _
              rfl
      _ = ∑ c : B, (∑ j : {j : S // obs j = c},
              (if b = c then 0 else W i.val j.val)) := by
              apply Finset.sum_congr rfl
              intro c _
              split_ifs with hbc
              · simp [hbc]
              · simp [hbc]
      _ = ∑ c : B, ∑ j ∈ (Finset.univ.filter (fun j : S => obs j = c)),
              (if b = c then 0 else W i.val j) := by
              apply Finset.sum_congr rfl
              intro c _
              exact (Finset.sum_subtype (Finset.univ.filter (fun j : S => obs j = c))
                (by intro j; simp) (fun j => if b = c then 0 else W i.val j)).symm
      _ = ∑ c : B, ∑ j ∈ (Finset.univ.filter (fun j : S => obs j = c)),
              (if b = obs j then 0 else W i.val j) := by
              apply Finset.sum_congr rfl
              intro c _
              apply Finset.sum_congr rfl
              intro j hj
              have hjc : obs j = c := (Finset.mem_filter.mp hj).2
              rw [← hjc]
      _ = ∑ j : S, (if obs j = b then 0 else W i.val j) := by
              rw [Finset.sum_fiberwise]
              apply Finset.sum_congr rfl
              intro j _
              by_cases h : obs j = b
              · simp [h]
              · have h' : b ≠ obs j := fun hh => h hh.symm
                simp [h, h']
  have hsplit : (∑ j : S, (if obs j = b then 0 else W i.val j))
      = (∑ j : S, W i.val j) - ∑ j : S, (if obs j = b then W i.val j else 0) := by
    rw [← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro j _
    split_ifs <;> simp
  have hfilter : (∑ j : S, (if obs j = b then W i.val j else 0))
      = ∑ j : {j : S // obs j = b}, W i.val j.val := by
    rw [← Finset.sum_filter]
    exact Finset.sum_subtype (Finset.univ.filter (fun j : S => obs j = b))
      (by intro j; simp) (fun j => W i.val j)
  calc
    (∑ c : B, obsExitVec W obs b c i)
        = ∑ j : S, (if obs j = b then 0 else W i.val j) := h1
    _ = (∑ j : S, W i.val j) - ∑ j : S, (if obs j = b then W i.val j else 0) := hsplit
    _ = 0 - ∑ j : {j : S // obs j = b}, W i.val j.val := by
          rw [hWrow i.val, hfilter]
    _ = - ∑ j : {j : S // obs j = b}, obsBlockSubGenerator W obs b i j := by
          simp [obsBlockSubGenerator]

/-- Row normalisation of the embedded observed transition kernel:
`∑_c P[(a,b),(b,c)] = 1`. -/
lemma sum_obsEmbeddedP_eq_one {W : Matrix S S ℝ} {π : S → ℝ} {obs : S → B}
    (hWrow : ∀ i, ∑ j : S, W i j = 0)
    (a b : B) (hJ : obsBlockFlux W π obs a b ≠ 0)
    (hdet : (-obsBlockSubGenerator W obs b).det ≠ 0) :
    (∑ c : B, obsEmbeddedP W π obs a b c) = 1 := by
  let Q := obsBlockSubGenerator W obs b
  let F := obsFundamental W obs b
  let v : {i : S // obs i = b} → ℝ := obsEntryVec W π obs a b
  have hstep : (∑ c : B, obsEmbeddedP W π obs a b c)
      = ∑ i : {i : S // obs i = b}, v i *
          (∑ j : {j : S // obs j = b}, F i j *
            (∑ c : B, obsExitVec W obs b c j)) := by
    unfold obsEmbeddedP
    calc
      (∑ c : B, ∑ i : {i : S // obs i = b}, ∑ j : {j : S // obs j = b},
          v i * F i j * obsExitVec W obs b c j)
          = ∑ i : {i : S // obs i = b}, ∑ c : B, ∑ j : {j : S // obs j = b},
              v i * F i j * obsExitVec W obs b c j := by
              rw [Finset.sum_comm]
      _ = ∑ i : {i : S // obs i = b}, ∑ j : {j : S // obs j = b}, ∑ c : B,
              v i * F i j * obsExitVec W obs b c j := by
              apply Finset.sum_congr rfl
              intro i _
              rw [Finset.sum_comm]
      _ = ∑ i : {i : S // obs i = b}, v i *
            (∑ j : {j : S // obs j = b}, F i j *
              (∑ c : B, obsExitVec W obs b c j)) := by
              apply Finset.sum_congr rfl
              intro i _
              conv_rhs => rw [Finset.mul_sum]
              apply Finset.sum_congr rfl
              intro j _
              conv_rhs => rw [Finset.mul_sum]
              rw [Finset.mul_sum]
              apply Finset.sum_congr rfl
              intro c _
              ring
  have hmatvec : ∀ i : {i : S // obs i = b},
      (∑ j : {j : S // obs j = b}, F i j *
        (∑ c : B, obsExitVec W obs b c j)) = 1 := by
    intro i
    have hexit : ∀ j : {j : S // obs j = b},
        (∑ c : B, obsExitVec W obs b c j) = - ∑ k : {k : S // obs k = b}, Q j k := by
      intro j
      exact sum_obsExitVec_eq hWrow b j
    simp_rw [hexit]
    have hvec : ∀ j : {j : S // obs j = b},
        (- ∑ k : {k : S // obs k = b}, Q j k)
          = ((-Q) *ᵥ (fun _ : {j : S // obs j = b} => (1 : ℝ))) j := by
      intro j
      simp [Matrix.mulVec, dotProduct, Matrix.neg_apply, Finset.sum_neg_distrib]
    simp_rw [hvec]
    have hmul : F *ᵥ ((-Q) *ᵥ (fun _ : {j : S // obs j = b} => (1 : ℝ)))
        = (F * (-Q)) *ᵥ (fun _ : {j : S // obs j = b} => (1 : ℝ)) := by
      rw [Matrix.mulVec_mulVec]
    -- the sum is the i-th entry of F *ᵥ ((-Q) *ᵥ 1)
    have hsum_eq : (∑ j : {j : S // obs j = b}, F i j *
        ((-Q) *ᵥ (fun _ : {j : S // obs j = b} => (1 : ℝ))) j)
        = (F *ᵥ ((-Q) *ᵥ (fun _ : {j : S // obs j = b} => (1 : ℝ)))) i := rfl
    rw [hsum_eq, hmul, obsFundamental_mul_negQ hdet]
    simp [Matrix.one_mulVec]
  calc
    (∑ c : B, obsEmbeddedP W π obs a b c)
        = ∑ i : {i : S // obs i = b}, v i *
            (∑ j : {j : S // obs j = b}, F i j *
              (∑ c : B, obsExitVec W obs b c j)) := hstep
    _ = ∑ i : {i : S // obs i = b}, v i := by
          apply Finset.sum_congr rfl
          intro i _
          rw [hmatvec i, mul_one]
    _ = 1 := sum_obsEntryVec_eq_one a b hJ

/-- Incoming external flux vector equals the block stationary distribution
contracted with `-Q_b`. -/
lemma sum_obsEntryFlux_eq {W : Matrix S S ℝ} {π : S → ℝ} {obs : S → B}
    (hWstat : ∀ j : S, ∑ i : S, π i * W i j = 0)
    (b : B) (i : {i : S // obs i = b}) :
    obsIncomingVec W π obs b i
      = - ∑ k : {k : S // obs k = b}, π k.val * obsBlockSubGenerator W obs b k i := by
  have h1 : obsIncomingVec W π obs b i
      = ∑ a : B, ∑ k : {k : S // obs k = a},
          (if a = b then 0
            else if k.val = i.val then 0 else π k.val * W k.val i.val) := by
    unfold obsIncomingVec obsEntryFlux
    apply Finset.sum_congr rfl
    intro a _
    split_ifs with hab
    · simp
    · simp [hab]
  have h2 : (∑ a : B, ∑ k : {k : S // obs k = a},
        (if a = b then 0
          else if k.val = i.val then 0 else π k.val * W k.val i.val))
      = ∑ a : B, ∑ k ∈ (Finset.univ.filter (fun k : S => obs k = a)),
          (if a = b then 0
            else if k = i.val then 0 else π k * W k i.val) := by
    apply Finset.sum_congr rfl
    intro a _
    exact (Finset.sum_subtype (Finset.univ.filter (fun k : S => obs k = a))
      (by intro k; simp) (fun k => if a = b then 0
        else if k = i.val then 0 else π k * W k i.val)).symm
  have h3 : (∑ a : B, ∑ k ∈ (Finset.univ.filter (fun k : S => obs k = a)),
        (if a = b then 0
          else if k = i.val then 0 else π k * W k i.val))
      = ∑ a : B, ∑ k ∈ (Finset.univ.filter (fun k : S => obs k = a)),
          (if a = b then 0 else π k * W k i.val) := by
    apply Finset.sum_congr rfl
    intro a _
    apply Finset.sum_congr rfl
    intro k hk
    have hka : obs k = a := (Finset.mem_filter.mp hk).2
    by_cases hab : a = b
    · simp [hab]
    · have hki : k ≠ i.val := by
        intro h
        apply hab
        rw [← hka, h]
        exact i.property
      simp [hab, hki]
  have h4 : (∑ a : B, ∑ k ∈ (Finset.univ.filter (fun k : S => obs k = a)),
        (if a = b then 0 else π k * W k i.val))
      = ∑ k : S, (if obs k = b then 0 else π k * W k i.val) := by
    calc
      (∑ a : B, ∑ k ∈ (Finset.univ.filter (fun k : S => obs k = a)),
          (if a = b then 0 else π k * W k i.val))
          = ∑ a : B, ∑ k ∈ (Finset.univ.filter (fun k : S => obs k = a)),
              (if obs k = b then 0 else π k * W k i.val) := by
              apply Finset.sum_congr rfl
              intro a _
              apply Finset.sum_congr rfl
              intro k hk
              have hka : obs k = a := (Finset.mem_filter.mp hk).2
              rw [← hka]
      _ = ∑ k : S, (if obs k = b then 0 else π k * W k i.val) := by
              rw [Finset.sum_fiberwise]
  have hsplit : (∑ k : S, (if obs k = b then 0 else π k * W k i.val))
      = (∑ k : S, π k * W k i.val)
        - ∑ k : S, (if obs k = b then π k * W k i.val else 0) := by
    rw [← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro k _
    split_ifs <;> simp
  have hfilter : (∑ k : S, (if obs k = b then π k * W k i.val else 0))
      = ∑ k : {k : S // obs k = b}, π k.val * W k.val i.val := by
    rw [← Finset.sum_filter]
    exact Finset.sum_subtype (Finset.univ.filter (fun k : S => obs k = b))
      (by intro k; simp) (fun k => π k * W k i.val)
  calc
    obsIncomingVec W π obs b i
        = ∑ a : B, ∑ k : {k : S // obs k = a},
            (if a = b then 0
              else if k.val = i.val then 0 else π k.val * W k.val i.val) := h1
    _ = ∑ a : B, ∑ k ∈ (Finset.univ.filter (fun k : S => obs k = a)),
            (if a = b then 0
              else if k = i.val then 0 else π k * W k i.val) := h2
    _ = ∑ a : B, ∑ k ∈ (Finset.univ.filter (fun k : S => obs k = a)),
            (if a = b then 0 else π k * W k i.val) := h3
    _ = ∑ k : S, (if obs k = b then 0 else π k * W k i.val) := h4
    _ = (∑ k : S, π k * W k i.val)
          - ∑ k : S, (if obs k = b then π k * W k i.val else 0) := hsplit
    _ = 0 - ∑ k : {k : S // obs k = b}, π k.val * W k.val i.val := by
          rw [hWstat i.val, hfilter]
    _ = - ∑ k : {k : S // obs k = b},
          π k.val * obsBlockSubGenerator W obs b k i := by
          simp [obsBlockSubGenerator]

/-- Stationary flux-weighted contraction of exit vectors equals the block flux. -/
lemma sum_pi_obsExitVec_eq_blockFlux (W : Matrix S S ℝ) (π : S → ℝ) (obs : S → B)
    (b c : B) :
    (∑ i : {i : S // obs i = b}, π i.val * obsExitVec W obs b c i)
      = obsBlockFlux W π obs b c := by
  by_cases hbc : b = c
  · subst c
    simp [obsExitVec, obsBlockFlux, obsEntryFlux]
  · unfold obsBlockFlux obsEntryFlux obsExitVec
    simp only [hbc, if_false, Ne.symm hbc]
    -- simplify entryFlux inner conditions and commute finite sums
    have hinner : ∀ (j : {j : S // obs j = c}),
        (∑ k : {k : S // obs k = b},
          (if k.val = j.val then 0 else π k.val * W k.val j.val))
        = ∑ k : {k : S // obs k = b}, π k.val * W k.val j.val := by
      intro j
      apply Finset.sum_congr rfl
      intro k _
      have hkj : k.val ≠ j.val := by
        intro h
        apply hbc
        rw [← k.property, h, j.property]
      simp [hkj]
    simp_rw [hinner]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    rw [Finset.mul_sum]
    try ring_nf

/-- Stationarity of the flux edge weights for the embedded observed transition
kernel `P[(a,b),(b,c)] = v_{a,b} S_b r_{b,c}`. -/
lemma obsEdgeWeight_stationary {W : Matrix S S ℝ} {π : S → ℝ} {obs : S → B}
    (hπ : ∀ i, 0 ≤ π i) (hW : ∀ i j, 0 ≤ W i j)
    (hWrow : ∀ i : S, ∑ j : S, W i j = 0)
    (hWstat : ∀ j : S, ∑ i : S, π i * W i j = 0)
    (hdet : ∀ b : B, (-obsBlockSubGenerator W obs b).det ≠ 0)
    (b c : B) :
    (∑ a : B, obsEdgeWeight W π obs a b * obsEmbeddedP W π obs a b c)
      = obsEdgeWeight W π obs b c := by
  let Q := obsBlockSubGenerator W obs b
  let F := obsFundamental W obs b
  let r : {j : S // obs j = b} → ℝ := obsExitVec W obs b c
  have hsumJ : (∑ a : B, obsBlockFlux W π obs a b * obsEmbeddedP W π obs a b c)
      = obsBlockFlux W π obs b c := by
    calc
      (∑ a : B, obsBlockFlux W π obs a b * obsEmbeddedP W π obs a b c)
          = ∑ i : {i : S // obs i = b}, obsIncomingVec W π obs b i *
              (∑ j : {j : S // obs j = b}, F i j * r j) := by
              have h1 : ∀ a : B, obsBlockFlux W π obs a b *
                  obsEmbeddedP W π obs a b c
                  = ∑ i : {i : S // obs i = b}, ∑ j : {j : S // obs j = b},
                      obsEntryFlux W π obs a b i * F i j * r j := by
                intro a
                unfold obsEmbeddedP
                rw [Finset.mul_sum]
                apply Finset.sum_congr rfl
                intro i _
                rw [Finset.mul_sum]
                apply Finset.sum_congr rfl
                intro j _
                have hv := obsBlockFlux_mul_entryVec hπ hW a b i
                calc
                  obsBlockFlux W π obs a b *
                      (obsEntryVec W π obs a b i * F i j * r j)
                      = (obsBlockFlux W π obs a b * obsEntryVec W π obs a b i)
                          * F i j * r j := by ring
                  _ = obsEntryFlux W π obs a b i * F i j * r j := by rw [hv]
              simp_rw [h1]
              unfold obsIncomingVec
              calc
                (∑ a : B, ∑ i : {i : S // obs i = b},
                    ∑ j : {j : S // obs j = b},
                      obsEntryFlux W π obs a b i * F i j * r j)
                    = ∑ i : {i : S // obs i = b}, ∑ a : B,
                        ∑ j : {j : S // obs j = b},
                          obsEntryFlux W π obs a b i * F i j * r j := by
                        rw [Finset.sum_comm]
                _ = ∑ i : {i : S // obs i = b}, ∑ j : {j : S // obs j = b},
                      ∑ a : B, obsEntryFlux W π obs a b i * F i j * r j := by
                      apply Finset.sum_congr rfl
                      intro i _
                      rw [Finset.sum_comm]
                _ = ∑ i : {i : S // obs i = b},
                      (∑ a : B, obsEntryFlux W π obs a b i) *
                        (∑ j : {j : S // obs j = b}, F i j * r j) := by
                      apply Finset.sum_congr rfl
                      intro i _
                      rw [Finset.sum_comm, Finset.sum_mul]
                      apply Finset.sum_congr rfl
                      intro a _
                      rw [Finset.mul_sum]
                      apply Finset.sum_congr rfl
                      intro j _
                      ring
      _ = ∑ i : {i : S // obs i = b},
            (-∑ k : {k : S // obs k = b}, π k.val * Q k i) *
              (∑ j : {j : S // obs j = b}, F i j * r j) := by
            apply Finset.sum_congr rfl
            intro i _
            rw [sum_obsEntryFlux_eq hWstat b i]
      _ = ∑ k : {k : S // obs k = b}, π k.val * r k := by
            have hsign : ∀ i : {i : S // obs i = b},
                (-∑ k : {k : S // obs k = b}, π k.val * Q k i)
                  = ∑ k : {k : S // obs k = b}, π k.val * (-Q k i) := by
              intro i
              rw [← Finset.sum_neg_distrib]
              apply Finset.sum_congr rfl
              intro k _
              ring
            have hF : ∀ i : {i : S // obs i = b},
                (∑ j : {j : S // obs j = b}, F i j * r j)
                  = (F *ᵥ r) i := by
              intro i
              rfl
            simp_rw [hsign, hF]
            calc
              (∑ i : {i : S // obs i = b},
                  (∑ k : {k : S // obs k = b}, π k.val * (-Q k i)) * (F *ᵥ r) i)
                  = ∑ i : {i : S // obs i = b}, ∑ k : {k : S // obs k = b},
                      π k.val * ((-Q k i) * (F *ᵥ r) i) := by
                      apply Finset.sum_congr rfl
                      intro i _
                      rw [Finset.sum_mul]
                      apply Finset.sum_congr rfl
                      intro k _
                      ring
              _ = ∑ k : {k : S // obs k = b}, ∑ i : {i : S // obs i = b},
                      π k.val * ((-Q k i) * (F *ᵥ r) i) := by
                      rw [Finset.sum_comm]
              _ = ∑ k : {k : S // obs k = b},
                      π k.val * ((-Q) *ᵥ (F *ᵥ r)) k := by
                      apply Finset.sum_congr rfl
                      intro k _
                      simp only [Matrix.mulVec, dotProduct, Finset.mul_sum,
                        Matrix.neg_apply]
              _ = ∑ k : {k : S // obs k = b},
                      π k.val * (((-Q) * F) *ᵥ r) k := by
                      simp_rw [Matrix.mulVec_mulVec]
              _ = ∑ k : {k : S // obs k = b}, π k.val * (1 *ᵥ r) k := by
                      rw [negQ_mul_obsFundamental (hdet b)]
              _ = ∑ k : {k : S // obs k = b}, π k.val * r k := by
                      simp_rw [Matrix.one_mulVec]
      _ = obsBlockFlux W π obs b c := by
            have h := sum_pi_obsExitVec_eq_blockFlux W π obs b c
            simpa [r] using h
  calc
    (∑ a : B, obsEdgeWeight W π obs a b * obsEmbeddedP W π obs a b c)
        = (∑ a : B, obsBlockFlux W π obs a b * obsEmbeddedP W π obs a b c)
            / obsTotalActivity W π obs := by
          unfold obsEdgeWeight
          rw [Finset.sum_div]
          apply Finset.sum_congr rfl
          intro a _
          ring
    _ = obsBlockFlux W π obs b c / obsTotalActivity W π obs := by rw [hsumJ]
    _ = obsEdgeWeight W π obs b c := rfl

/-- Flux edge weights are normalised: `∑_{a,b} rho_{a,b} = 1`. -/
lemma sum_obsEdgeWeight_eq_one (W : Matrix S S ℝ) (π : S → ℝ) (obs : S → B)
    (hA : obsTotalActivity W π obs ≠ 0) :
    (∑ a : B, ∑ b : B, obsEdgeWeight W π obs a b) = 1 := by
  unfold obsEdgeWeight
  have h1 : (∑ a : B, ∑ b : B,
        obsBlockFlux W π obs a b / obsTotalActivity W π obs)
      = (∑ a : B, ∑ b : B, obsBlockFlux W π obs a b)
          / obsTotalActivity W π obs := by
    rw [Finset.sum_div]
    apply Finset.sum_congr rfl
    intro a _
    rw [Finset.sum_div]
  rw [h1]
  exact div_self hA

end BlindL3
