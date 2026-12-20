module

public import LeanL2.SemiMarkovHidden
public import LeanL2.CanonicalPhase

/-!
# L3: canonical blind-cycle hidden semi-Markov model

This file instantiates the abstract hidden semi-Markov layer of
`SemiMarkovHidden.lean` for the canonical five-state blind-cycle model.

Hidden states `0..4` are partitioned into four observed blocks

  `A = {1}`, `B = {0}`, `C = {2}`, `D = {3,4}`   (`mapping = [1,0,2,3,3]`).

We define:

* the hidden generator `canonicalHiddenW k a b c d e g rho`;
* the observed block type `Block` and the ten directed observed edges `Edge`
  (all ordered pairs of distinct blocks except `C ↔ D`);
* the phase-type exit kernels `canonicalPhi` / `canonicalPsi` on edges:
  singleton blocks give exponentials, the two-state hidden block `D={3,4}`
  gives the explicit phase-type kernel `v exp(Q_D t) r = canonicalPhaseKernel`;
* nonnegativity, integrability and row-stochasticity of `canonicalPsi`;
* stationary edge weights from hidden stationary flux
  `edgeWeight π e = J_e / A_obs` and their stationarity for the embedded
  edge chain;
* the exact canonical observed-path relative-entropy rate `canonicalRObs`.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedFintypeInType false
set_option linter.unusedDecidableInType false
set_option linter.unusedSimpArgs false
set_option linter.unusedVariables false
set_option linter.style.header false

@[expose] public section

open scoped BigOperators
open MeasureTheory

namespace BlindL3

/-! ### Hidden generator and observed blocks -/

/-- Observed state of hidden state `0..4`:
`0 ↦ B`, `1 ↦ A`, `2 ↦ C`, `3,4 ↦ D`. -/
inductive Block
  | A | B | C | D
  deriving DecidableEq, Fintype, Repr

/-- Hidden state `0..4` mapped to its observed block. -/
def hiddenBlock : Fin 5 → Block
  | 0 => Block.B
  | 1 => Block.A
  | 2 => Block.C
  | _ => Block.D

/-- Explicit 5×5 generator of the canonical blind-cycle model.

Forward rates: `0→1 (k)`, `1→4 (a)`, `1→3 (b)`, `3→4 (c)`, `4→0 (d)`,
`1→2 (e)`, `2→0 (g)`; every forward edge `i→j` has reverse rate
`rho * rate(i→j)`. -/
noncomputable def canonicalHiddenW (k a b c d e g rho : ℝ) (i j : Fin 5) : ℝ :=
  if i = j then
    if i = 0 then -(k + rho * d + rho * g)
    else if i = 1 then -(rho * k + a + b + e)
    else if i = 2 then -(g + rho * e)
    else if i = 3 then -(c + rho * b)
    else -(d + rho * a + rho * c)
  else if i = 0 ∧ j = 1 then k
  else if i = 1 ∧ j = 0 then rho * k
  else if i = 1 ∧ j = 4 then a
  else if i = 4 ∧ j = 1 then rho * a
  else if i = 1 ∧ j = 3 then b
  else if i = 3 ∧ j = 1 then rho * b
  else if i = 3 ∧ j = 4 then c
  else if i = 4 ∧ j = 3 then rho * c
  else if i = 4 ∧ j = 0 then d
  else if i = 0 ∧ j = 4 then rho * d
  else if i = 1 ∧ j = 2 then e
  else if i = 2 ∧ j = 1 then rho * e
  else if i = 2 ∧ j = 0 then g
  else if i = 0 ∧ j = 2 then rho * g
  else 0

lemma canonicalHiddenW_row_sum (k a b c d e g rho : ℝ) (i : Fin 5) :
    ∑ j : Fin 5, canonicalHiddenW k a b c d e g rho i j = 0 := by
  fin_cases i <;>
    simp [canonicalHiddenW, Fin.sum_univ_five] <;> ring

lemma canonicalHiddenW_offdiag_nonneg {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (i j : Fin 5) (hij : i ≠ j) :
    0 ≤ canonicalHiddenW k a b c d e g rho i j := by
  fin_cases i <;> fin_cases j <;>
    simp_all [canonicalHiddenW] <;> positivity

/-! ### Directed observed edges -/

/-- The ten directed observed edges in the canonical model:
all ordered pairs of distinct blocks except `C ↔ D`. -/
inductive Edge
  | AB | AC | AD | BA | BC | BD | CA | CB | DA | DB
  deriving DecidableEq, Fintype, Repr

namespace Edge

def prev : Edge → Block
  | AB => Block.A | AC => Block.A | AD => Block.A
  | BA => Block.B | BC => Block.B | BD => Block.B
  | CA => Block.C | CB => Block.C
  | DA => Block.D | DB => Block.D

def curr : Edge → Block
  | AB => Block.B | AC => Block.C | AD => Block.D
  | BA => Block.A | BC => Block.C | BD => Block.D
  | CA => Block.A | CB => Block.B
  | DA => Block.A | DB => Block.B

/-- Time reversal of a directed edge: `(a,b)^R = (b,a)`. -/
def rev : Edge → Edge
  | AB => BA | AC => CA | AD => DA
  | BA => AB | BC => CB | BD => DB
  | CA => AC | CB => BC
  | DA => AD | DB => BD

@[simp] lemma rev_rev (e : Edge) : rev (rev e) = e := by cases e <;> rfl

@[simp] lemma prev_rev (e : Edge) : (rev e).prev = e.curr := by cases e <;> rfl

@[simp] lemma curr_rev (e : Edge) : (rev e).curr = e.prev := by cases e <;> rfl

@[simp] lemma rev_prev (e : Edge) : (rev e).prev = curr e := by cases e <;> rfl

@[simp] lemma rev_curr (e : Edge) : (rev e).curr = prev e := by cases e <;> rfl

end Edge

/-- All ten edges as an explicit finset (for finite sums). -/
lemma edge_univ : (Finset.univ : Finset Edge) =
    {Edge.AB, Edge.AC, Edge.AD, Edge.BA, Edge.BC, Edge.BD,
      Edge.CA, Edge.CB, Edge.DA, Edge.DB} := by
  decide

/-- Entry vector into the hidden block `D={3,4}` from block `B={0}`:
only hidden state `4` is reachable directly, so `v_B = (0, 1)`. -/
noncomputable def canonicalEntryB : Fin 2 → ℝ := fun j => if j = 0 then 0 else 1

lemma canonicalEntryB_nonneg (j : Fin 2) : 0 ≤ canonicalEntryB j := by
  fin_cases j <;> simp [canonicalEntryB]

lemma canonicalEntryB_sum : canonicalEntryB 0 + canonicalEntryB 1 = 1 := by
  simp [canonicalEntryB]

/-! ### Block- and edge-level kernels -/

/-- Exponential singleton kernel: `rate * exp(-q t)`. -/
noncomputable def expRateKernel (rate q t : ℝ) : ℝ :=
  rate * Real.exp (-q * t)

/-- Phase-type kernel of the hidden block `D={3,4}` for a previous block
`prevBlock` and a next block `nextBlock`:
`v_{prev→D} exp(Q_D t) r_{D→next} = canonicalPhaseKernel`. -/
noncomputable def canonicalPhiD (a b c d rho : ℝ) (prevBlock nextBlock : Block) (t : ℝ) : ℝ :=
  match prevBlock, nextBlock with
  | Block.A, Block.A =>
      canonicalPhaseKernel a b c d rho (canonicalEntryA a b) (canonicalExitA a b rho) t
  | Block.A, Block.B =>
      canonicalPhaseKernel a b c d rho (canonicalEntryA a b) (canonicalExitB d) t
  | Block.B, Block.A =>
      canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b rho) t
  | Block.B, Block.B =>
      canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitB d) t
  | _, _ => 0

/-- Block-level semi-Markov kernel `φ(prev, curr, next; t)` of the canonical
model: exponential kernels for singleton blocks `A,B,C` and the phase-type
kernel for the two-state block `D={3,4}`. -/
noncomputable def canonicalPhi (k a b c d e g rho : ℝ)
    (prevBlock currBlock nextBlock : Block) (t : ℝ) : ℝ :=
  match currBlock with
  | Block.A =>
      if nextBlock = Block.B then expRateKernel (rho * k) (rho * k + a + b + e) t
      else if nextBlock = Block.C then expRateKernel e (rho * k + a + b + e) t
      else if nextBlock = Block.D then expRateKernel (a + b) (rho * k + a + b + e) t
      else 0
  | Block.B =>
      if nextBlock = Block.A then expRateKernel k (k + rho * d + rho * g) t
      else if nextBlock = Block.C then expRateKernel (rho * g) (k + rho * d + rho * g) t
      else if nextBlock = Block.D then expRateKernel (rho * d) (k + rho * d + rho * g) t
      else 0
  | Block.C =>
      if nextBlock = Block.A then expRateKernel (rho * e) (g + rho * e) t
      else if nextBlock = Block.B then expRateKernel g (g + rho * e) t
      else 0
  | Block.D => canonicalPhiD a b c d rho prevBlock nextBlock t

/-- Edge-level semi-Markov kernel `ψ_{e,f}(t)` for `f = (b,c)`, `e = (a,b)`:
the block kernel if the current block of `e` equals the previous block of `f`,
otherwise `0`. -/
noncomputable def canonicalPsi (k a b c d e g rho : ℝ) (u v : Edge) (t : ℝ) : ℝ :=
  if Edge.curr u = Edge.prev v then
    canonicalPhi k a b c d e g rho (Edge.prev u) (Edge.curr u) (Edge.curr v) t
  else 0

/-! ### Matrix form of the hidden-D phase-type integrals -/

lemma canonicalLam_sum_alphaDelta (a b c d rho : ℝ) :
    canonicalLamPlus a b c d rho + canonicalLamMinus a b c d rho
      = (-canonicalAlpha b c rho) + (-canonicalDelta a c d rho) := by
  rw [canonicalLam_sum]
  unfold canonicalTrace canonicalAlpha canonicalDelta
  ring

lemma canonicalLam_prod_alphaDelta {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    canonicalLamPlus a b c d rho * canonicalLamMinus a b c d rho
      = (-canonicalAlpha b c rho) * (-canonicalDelta a c d rho) - c * (rho * c) := by
  rw [canonicalLam_prod ha hb hc hd hrho]
  unfold canonicalDet
  ring

/-- Generic projector multiplication identity:
`Q * P1 = l1 • P1` for `P1 = (Q - l2 I)/(l1 - l2)`. -/
lemma mat2_mul_proj1 {K : Type*} [Field K] (q00 q01 q10 q11 l1 l2 : K)
    (hΔ : l1 - l2 ≠ 0) (hsum : l1 + l2 = q00 + q11)
    (hprod : l1 * l2 = q00 * q11 - q01 * q10) :
    mat2 q00 q01 q10 q11 *
      (Matrix.of (fun i j =>
        (mat2 q00 q01 q10 q11 i j - if i = j then l2 else 0) / (l1 - l2)))
      = Matrix.of (fun i j =>
        l1 * ((mat2 q00 q01 q10 q11 i j - if i = j then l2 else 0) / (l1 - l2))) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp (config := {decide := true}) only [Matrix.mul_apply, Matrix.of_apply, Fin.sum_univ_two,
      mat2, ite_true, ite_false]
  all_goals field_simp
  all_goals ring_nf
  all_goals try linear_combination -q00 * hsum + hprod
  all_goals try linear_combination -q11 * hsum + hprod
  all_goals try linear_combination -q01 * hsum
  all_goals try linear_combination -q10 * hsum

lemma canonicalQMat_mul_PPlus {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    canonicalQMat a b c d rho * canonicalPPlusMat a b c d rho
      = canonicalLamPlus a b c d rho • canonicalPPlusMat a b c d rho := by
  have hq := canonicalQMat_eq_mat2 a b c d rho
  have hp : canonicalPPlusMat a b c d rho
      = Matrix.of (fun i j =>
          (mat2 (-canonicalAlpha b c rho) c (rho * c) (-canonicalDelta a c d rho) i j -
              if i = j then canonicalLamMinus a b c d rho else 0) /
            (canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho)) := by
    rw [canonicalPPlusMat_eq_of]
    ext i j
    simp only [Matrix.of_apply, canonicalQD_eq_mat2_apply]
  have hΔ : canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho ≠ 0 :=
    sub_ne_zero.mpr (canonicalLam_ne ha hb hc hd hrho)
  rw [hq, hp]
  trans Matrix.of (fun i j =>
      canonicalLamPlus a b c d rho *
        ((mat2 (-canonicalAlpha b c rho) c (rho * c) (-canonicalDelta a c d rho) i j -
            if i = j then canonicalLamMinus a b c d rho else 0) /
          (canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho)))
  · exact mat2_mul_proj1 _ _ _ _ _ _ hΔ
      (canonicalLam_sum_alphaDelta a b c d rho)
      (canonicalLam_prod_alphaDelta ha hb hc hd hrho)
  · ext i j
    simp [Matrix.smul_apply]

lemma canonicalQMat_mul_PMinus {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    canonicalQMat a b c d rho * canonicalPMinusMat a b c d rho
      = canonicalLamMinus a b c d rho • canonicalPMinusMat a b c d rho := by
  have hq := canonicalQMat_eq_mat2 a b c d rho
  have hp : canonicalPMinusMat a b c d rho
      = Matrix.of (fun i j =>
          (mat2 (-canonicalAlpha b c rho) c (rho * c) (-canonicalDelta a c d rho) i j -
              if i = j then canonicalLamPlus a b c d rho else 0) /
            (canonicalLamMinus a b c d rho - canonicalLamPlus a b c d rho)) := by
    rw [canonicalPMinusMat_eq_of]
    ext i j
    simp only [Matrix.of_apply, canonicalQD_eq_mat2_apply]
  have hne := canonicalLam_ne ha hb hc hd hrho
  have hΔ : canonicalLamMinus a b c d rho - canonicalLamPlus a b c d rho ≠ 0 :=
    sub_ne_zero.mpr (Ne.symm hne)
  have hsum : canonicalLamMinus a b c d rho + canonicalLamPlus a b c d rho
      = (-canonicalAlpha b c rho) + (-canonicalDelta a c d rho) := by
    rw [add_comm]; exact canonicalLam_sum_alphaDelta a b c d rho
  have hprod : canonicalLamMinus a b c d rho * canonicalLamPlus a b c d rho
      = (-canonicalAlpha b c rho) * (-canonicalDelta a c d rho) - c * (rho * c) := by
    rw [mul_comm]; exact canonicalLam_prod_alphaDelta ha hb hc hd hrho
  rw [hq, hp]
  trans Matrix.of (fun i j =>
      canonicalLamMinus a b c d rho *
        ((mat2 (-canonicalAlpha b c rho) c (rho * c) (-canonicalDelta a c d rho) i j -
            if i = j then canonicalLamPlus a b c d rho else 0) /
          (canonicalLamMinus a b c d rho - canonicalLamPlus a b c d rho)))
  · exact mat2_mul_proj1 _ _ _ _ _ _ hΔ hsum hprod
  · ext i j
    simp [Matrix.smul_apply]

lemma canonicalPPlusMat_add_PMinusMat {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    canonicalPPlusMat a b c d rho + canonicalPMinusMat a b c d rho = 1 := by
  ext i j
  simp [Matrix.add_apply, canonicalPPlusMat, canonicalPMinusMat, Matrix.one_apply,
    canonicalPPlus_add_PMinus ha hb hc hd hrho i j]

/-- Matrix integral `∫_0^∞ exp(t Q_D) dt = (-1/λ+) P+ + (-1/λ-) P-`. -/
noncomputable def canonicalIntegralMatrix (a b c d rho : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  (-1 / canonicalLamPlus a b c d rho) • canonicalPPlusMat a b c d rho
    + (-1 / canonicalLamMinus a b c d rho) • canonicalPMinusMat a b c d rho

lemma canonicalQMat_mul_integralMatrix {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    canonicalQMat a b c d rho * canonicalIntegralMatrix a b c d rho = -1 := by
  have hlamP : canonicalLamPlus a b c d rho ≠ 0 := (canonicalLamPlus_neg ha hb hc hd hrho).ne
  have hlamM : canonicalLamMinus a b c d rho ≠ 0 := (canonicalLamMinus_neg ha hb hc hd hrho).ne
  unfold canonicalIntegralMatrix
  rw [Matrix.mul_add, Matrix.mul_smul, Matrix.mul_smul,
    canonicalQMat_mul_PPlus ha hb hc hd hrho, canonicalQMat_mul_PMinus ha hb hc hd hrho,
    smul_smul, smul_smul]
  have hcoefP : (-1 / canonicalLamPlus a b c d rho) * canonicalLamPlus a b c d rho = -1 := by
    field_simp [hlamP]
  have hcoefM : (-1 / canonicalLamMinus a b c d rho) * canonicalLamMinus a b c d rho = -1 := by
    field_simp [hlamM]
  rw [hcoefP, hcoefM, neg_smul, neg_smul]
  rw [← neg_add, ← canonicalPPlusMat_add_PMinusMat ha hb hc hd hrho]
  simp

lemma integrableOn_exp_mul_const (lam c : ℝ) (hl : lam < 0) :
    IntegrableOn (fun t : ℝ => Real.exp (lam * t) * c) (Set.Ioi 0) := by
  have h : IntegrableOn (fun t : ℝ => c * Real.exp (lam * t)) (Set.Ioi 0) :=
    MeasureTheory.Integrable.const_mul
      (μ := volume.restrict (Set.Ioi (0 : ℝ))) (integrableOn_exp_mul_Ioi hl 0) c
  refine h.congr_fun ?_ measurableSet_Ioi
  intro t ht
  dsimp only
  ring

lemma integral_exp_mul_const (lam c : ℝ) (hl : lam < 0) :
    (∫ t in Set.Ioi (0 : ℝ), Real.exp (lam * t) * c) = c * (-1 / lam) := by
  rw [MeasureTheory.integral_mul_const, integral_exp_mul_Ioi hl 0, mul_zero, Real.exp_zero]
  ring

lemma integrableOn_canonicalQMat_exp_apply {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (i j : Fin 2) :
    IntegrableOn (fun t : ℝ => (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j)
      (Set.Ioi 0) := by
  have hspec : (fun t : ℝ => (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j)
      = (fun t : ℝ =>
          Real.exp (canonicalLamPlus a b c d rho * t) * canonicalPPlusMat a b c d rho i j +
            Real.exp (canonicalLamMinus a b c d rho * t) *
              canonicalPMinusMat a b c d rho i j) := by
    funext t
    have ht := congrArg (fun M : Matrix (Fin 2) (Fin 2) ℝ => M i j)
      (canonicalQMat_exp_spectral ha hb hc hd hrho t)
    simpa [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul] using ht
  rw [hspec]
  exact (integrableOn_exp_mul_const _ _ (canonicalLamPlus_neg ha hb hc hd hrho)).add
    (integrableOn_exp_mul_const _ _ (canonicalLamMinus_neg ha hb hc hd hrho))

lemma integral_canonicalQMat_exp_apply {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (i j : Fin 2) :
    (∫ t in Set.Ioi (0 : ℝ), (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j)
      = canonicalIntegralMatrix a b c d rho i j := by
  have hspec : (fun t : ℝ => (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j)
      = (fun t : ℝ =>
          Real.exp (canonicalLamPlus a b c d rho * t) * canonicalPPlusMat a b c d rho i j +
            Real.exp (canonicalLamMinus a b c d rho * t) *
              canonicalPMinusMat a b c d rho i j) := by
    funext t
    have ht := congrArg (fun M : Matrix (Fin 2) (Fin 2) ℝ => M i j)
      (canonicalQMat_exp_spectral ha hb hc hd hrho t)
    simpa [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul] using ht
  rw [hspec]
  have h1 : IntegrableOn (fun t : ℝ =>
      Real.exp (canonicalLamPlus a b c d rho * t) * canonicalPPlusMat a b c d rho i j)
      (Set.Ioi 0) :=
    integrableOn_exp_mul_const _ _ (canonicalLamPlus_neg ha hb hc hd hrho)
  have h2 : IntegrableOn (fun t : ℝ =>
      Real.exp (canonicalLamMinus a b c d rho * t) * canonicalPMinusMat a b c d rho i j)
      (Set.Ioi 0) :=
    integrableOn_exp_mul_const _ _ (canonicalLamMinus_neg ha hb hc hd hrho)
  rw [MeasureTheory.integral_add h1 h2,
    integral_exp_mul_const _ _ (canonicalLamPlus_neg ha hb hc hd hrho),
    integral_exp_mul_const _ _ (canonicalLamMinus_neg ha hb hc hd hrho)]
  unfold canonicalIntegralMatrix
  simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul]
  ring

/-- Integral of a phase-type kernel as a bilinear form of the matrix integral. -/
lemma integral_canonicalPhaseKernel_eq_matrix {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (v r : Fin 2 → ℝ) :
    (∫ t in Set.Ioi (0 : ℝ), canonicalPhaseKernel a b c d rho v r t)
      = ∑ i : Fin 2, ∑ j : Fin 2, v i * canonicalIntegralMatrix a b c d rho i j * r j := by
  have hfun : (fun t : ℝ => canonicalPhaseKernel a b c d rho v r t)
      = (fun t : ℝ => ∑ i : Fin 2, ∑ j : Fin 2,
          v i * (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j * r j) := by
    funext t
    exact (canonicalQMat_exp_bilinear ha hb hc hd hrho v r t).symm
  rw [hfun]
  have hint : ∀ i j : Fin 2, IntegrableOn
      (fun t : ℝ => v i * (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j * r j)
      (Set.Ioi 0) := by
    intro i j
    exact MeasureTheory.Integrable.mul_const
      (MeasureTheory.Integrable.const_mul
        (integrableOn_canonicalQMat_exp_apply ha hb hc hd hrho i j) (v i)) (r j)
  rw [MeasureTheory.integral_finsetSum Finset.univ
    (fun i _ => MeasureTheory.integrable_finsetSum Finset.univ (fun j _ => hint i j))]
  apply Finset.sum_congr rfl
  intro i _
  rw [MeasureTheory.integral_finsetSum Finset.univ (fun j _ => hint i j)]
  apply Finset.sum_congr rfl
  intro j _
  rw [MeasureTheory.integral_mul_const, MeasureTheory.integral_const_mul]
  rw [integral_canonicalQMat_exp_apply ha hb hc hd hrho i j]

/-! ### Basic properties of the singleton exponential kernels -/

lemma expRateKernel_nonneg {rate q t : ℝ} (hr : 0 ≤ rate) :
    0 ≤ expRateKernel rate q t :=
  mul_nonneg hr (Real.exp_pos _).le

lemma expRateKernel_pos {rate q t : ℝ} (hr : 0 < rate) :
    0 < expRateKernel rate q t :=
  mul_pos hr (Real.exp_pos _)

lemma integrableOn_expRateKernel {rate q : ℝ} (hq : 0 < q) :
    IntegrableOn (fun t : ℝ => expRateKernel rate q t) (Set.Ioi 0) := by
  unfold expRateKernel
  have hbase : IntegrableOn (fun t : ℝ => Real.exp (-q * t)) (Set.Ioi 0) := by
    simpa [neg_mul] using integrableOn_exp_mul_Ioi (a := -q) (by linarith) (c := 0)
  exact MeasureTheory.Integrable.const_mul
    (μ := volume.restrict (Set.Ioi (0 : ℝ))) hbase rate

lemma integral_expRateKernel {rate q : ℝ} (hq : 0 < q) :
    ∫ t in Set.Ioi (0 : ℝ), expRateKernel rate q t = rate / q := by
  unfold expRateKernel
  calc
    ∫ t in Set.Ioi (0 : ℝ), rate * Real.exp (-q * t)
        = ∫ t in Set.Ioi (0 : ℝ), (rate / q) * (q * Real.exp (-q * t)) := by
          apply MeasureTheory.setIntegral_congr_fun measurableSet_Ioi
          intro t ht
          field_simp [hq.ne']
    _ = (rate / q) * ∫ t in Set.Ioi (0 : ℝ), q * Real.exp (-q * t) := by
          rw [MeasureTheory.integral_const_mul]
    _ = rate / q := by rw [integral_exp_density q hq, mul_one]

/-! ### Nonnegativity and integrability of `canonicalPhi`, `canonicalPsi` -/

lemma canonicalPhiD_nonneg {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (prevBlock nextBlock : Block) {t : ℝ} (ht : 0 ≤ t) :
    0 ≤ canonicalPhiD a b c d rho prevBlock nextBlock t := by
  fin_cases prevBlock <;> fin_cases nextBlock <;>
    simp only [canonicalPhiD]
  all_goals try simp
  · exact canonicalPhaseKernel_nonneg ha hb hc hd hrho
      (canonicalEntryA_nonneg ha hb) (canonicalExitA_nonneg ha hb hrho) ht
  · exact canonicalPhaseKernel_nonneg ha hb hc hd hrho
      (canonicalEntryA_nonneg ha hb) (canonicalExitB_nonneg hd) ht
  · exact canonicalPhaseKernel_nonneg ha hb hc hd hrho
      (canonicalEntryB_nonneg) (canonicalExitA_nonneg ha hb hrho) ht
  · exact canonicalPhaseKernel_nonneg ha hb hc hd hrho
      (canonicalEntryB_nonneg) (canonicalExitB_nonneg hd) ht

lemma canonicalPhiD_integrableOn {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (prevBlock nextBlock : Block) :
    IntegrableOn (fun t : ℝ => canonicalPhiD a b c d rho prevBlock nextBlock t) (Set.Ioi 0) := by
  fin_cases prevBlock <;> fin_cases nextBlock <;>
    simp only [canonicalPhiD]
  all_goals try simp
  · exact integrableOn_canonicalPhaseKernel ha hb hc hd hrho _ _
  · exact integrableOn_canonicalPhaseKernel ha hb hc hd hrho _ _
  · exact integrableOn_canonicalPhaseKernel ha hb hc hd hrho _ _
  · exact integrableOn_canonicalPhaseKernel ha hb hc hd hrho _ _

lemma canonicalPhi_nonneg {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho)
    (prevBlock currBlock nextBlock : Block) {t : ℝ} (ht : 0 ≤ t) :
    0 ≤ canonicalPhi k a b c d e g rho prevBlock currBlock nextBlock t := by
  fin_cases prevBlock <;> fin_cases currBlock <;> fin_cases nextBlock <;>
    simp (config := {decide := true}) only [canonicalPhi]
  all_goals try simp
  all_goals try exact expRateKernel_nonneg (by positivity)
  all_goals exact canonicalPhiD_nonneg ha hb hc hd hrho _ _ ht

lemma canonicalPhi_integrableOn {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho)
    (prevBlock currBlock nextBlock : Block) :
    IntegrableOn (fun t : ℝ => canonicalPhi k a b c d e g rho prevBlock currBlock nextBlock t)
      (Set.Ioi 0) := by
  fin_cases prevBlock <;> fin_cases currBlock <;> fin_cases nextBlock <;>
    simp (config := {decide := true}) only [canonicalPhi]
  all_goals try simp
  all_goals try exact integrableOn_expRateKernel (by positivity)
  all_goals exact canonicalPhiD_integrableOn ha hb hc hd hrho _ _

lemma canonicalPsi_integrableOn {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho)
    (u v : Edge) :
    IntegrableOn (fun t : ℝ => canonicalPsi k a b c d e g rho u v t) (Set.Ioi 0) := by
  unfold canonicalPsi
  split_ifs
  · exact canonicalPhi_integrableOn hk ha hb hc hd he hg hrho _ _ _
  · simpa using (integrableOn_zero (μ := volume.restrict (Set.Ioi (0 : ℝ))))

lemma canonicalPsi_nonneg {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho)
    (u v : Edge) {t : ℝ} (ht : 0 ≤ t) :
    0 ≤ canonicalPsi k a b c d e g rho u v t := by
  unfold canonicalPsi
  split_ifs
  · exact canonicalPhi_nonneg hk ha hb hc hd he hg hrho _ _ _ ht
  · exact le_refl 0

/-! ### General normalisation of the hidden-D exit kernel -/

lemma canonicalCoeffPlus_exitD_of_sum {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (v : Fin 2 → ℝ) :
    canonicalCoeffPlus a b c d rho v (canonicalExitD a b d rho)
      = (-canonicalLamPlus a b c d rho) *
          (∑ i : Fin 2, v i * (∑ j : Fin 2, canonicalPPlus a b c d rho i j)) := by
  unfold canonicalCoeffPlus
  have h : ∀ i : Fin 2,
      (∑ j : Fin 2, v i * canonicalPPlus a b c d rho i j * canonicalExitD a b d rho j)
        = v i * (∑ j : Fin 2, canonicalPPlus a b c d rho i j *
            (-(canonicalQD a b c d rho j 0 + canonicalQD a b c d rho j 1))) := by
    intro i
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro j _
    rw [canonicalExitD_eq_neg_row_sum]
    ring
  simp_rw [h]
  simp_rw [canonicalPPlus_row_action ha hb hc hd hrho]
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  ring

lemma canonicalCoeffMinus_exitD_of_sum {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (v : Fin 2 → ℝ) :
    canonicalCoeffMinus a b c d rho v (canonicalExitD a b d rho)
      = (-canonicalLamMinus a b c d rho) *
          (∑ i : Fin 2, v i * (∑ j : Fin 2, canonicalPMinus a b c d rho i j)) := by
  unfold canonicalCoeffMinus
  have h : ∀ i : Fin 2,
      (∑ j : Fin 2, v i * canonicalPMinus a b c d rho i j * canonicalExitD a b d rho j)
        = v i * (∑ j : Fin 2, canonicalPMinus a b c d rho i j *
            (-(canonicalQD a b c d rho j 0 + canonicalQD a b c d rho j 1))) := by
    intro i
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro j _
    rw [canonicalExitD_eq_neg_row_sum]
    ring
  simp_rw [h]
  simp_rw [canonicalPMinus_row_action ha hb hc hd hrho]
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i _
  ring

lemma integrableOn_time_mul_exp_mul_const (lam c : ℝ) (hl : lam < 0) :
    IntegrableOn (fun t : ℝ => t * (Real.exp (lam * t) * c)) (Set.Ioi 0) := by
  have hq : 0 < -lam := by linarith
  have h : IntegrableOn (fun t : ℝ => t * Real.exp (-(-lam) * t)) (Set.Ioi 0) := by
    simpa using integrableOn_time_mul_exp (-lam) hq
  have hc : IntegrableOn (fun t : ℝ => (t * Real.exp (-(-lam) * t)) * c) (Set.Ioi 0) :=
    MeasureTheory.Integrable.mul_const h c
  refine hc.congr_fun ?_ measurableSet_Ioi
  intro t ht
  dsimp only
  ring

lemma integral_time_mul_exp_mul_const (lam c : ℝ) (hl : lam < 0) :
    (∫ t in Set.Ioi (0 : ℝ), t * (Real.exp (lam * t) * c))
      = c * (1 / (-lam)) ^ 2 := by
  have hq : 0 < -lam := by linarith
  have h : (∫ t in Set.Ioi (0 : ℝ), t * Real.exp (-(-lam) * t)) = (1 / (-lam)) ^ 2 := by
    simpa using integral_time_mul_exp (-lam) hq
  calc
    (∫ t in Set.Ioi (0 : ℝ), t * (Real.exp (lam * t) * c))
        = ∫ t in Set.Ioi (0 : ℝ), (t * Real.exp (-(-lam) * t)) * c := by
          apply MeasureTheory.setIntegral_congr_fun measurableSet_Ioi
          intro t ht
          ring
    _ = (∫ t in Set.Ioi (0 : ℝ), t * Real.exp (-(-lam) * t)) * c := by
          rw [MeasureTheory.integral_mul_const]
    _ = c * (1 / (-lam)) ^ 2 := by rw [h]; ring

lemma integral_time_mul_phaseKernel2 {lam1 lam2 w1 w2 : ℝ}
    (h1 : lam1 < 0) (h2 : lam2 < 0) :
    (∫ t in Set.Ioi (0 : ℝ), t * phaseKernel2 lam1 lam2 w1 w2 t)
      = w1 * (1 / (-lam1)) ^ 2 + w2 * (1 / (-lam2)) ^ 2 := by
  unfold phaseKernel2
  have hp1 : (fun t : ℝ => t * (w1 * Real.exp (lam1 * t)))
      = (fun t : ℝ => t * (Real.exp (lam1 * t) * w1)) := by
    funext t; ring
  have hp2 : (fun t : ℝ => t * (w2 * Real.exp (lam2 * t)))
      = (fun t : ℝ => t * (Real.exp (lam2 * t) * w2)) := by
    funext t; ring
  have hfun : (fun t : ℝ => t * (w1 * Real.exp (lam1 * t) + w2 * Real.exp (lam2 * t)))
      = (fun t : ℝ => t * (Real.exp (lam1 * t) * w1) + t * (Real.exp (lam2 * t) * w2)) := by
    funext t; ring
  rw [show (∫ t in Set.Ioi (0 : ℝ), t * (w1 * Real.exp (lam1 * t) + w2 * Real.exp (lam2 * t)))
      = ∫ t in Set.Ioi (0 : ℝ), (t * (Real.exp (lam1 * t) * w1) + t * (Real.exp (lam2 * t) * w2)) from by
        rw [hfun]]
  rw [MeasureTheory.integral_add (integrableOn_time_mul_exp_mul_const lam1 w1 h1)
    (integrableOn_time_mul_exp_mul_const lam2 w2 h2)]
  rw [integral_time_mul_exp_mul_const lam1 w1 h1, integral_time_mul_exp_mul_const lam2 w2 h2]

/-- First time moment of the total D-block exit kernel:
`∫_0^∞ t * (v exp(t Q_D) exit_D) dt = v S 1`, where
`S = ∫_0^∞ exp(t Q_D) dt = (-1/λ+) P+ + (-1/λ-) P-`. -/
lemma integral_time_mul_canonicalPhaseKernel_exitD {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (v : Fin 2 → ℝ) :
    (∫ t in Set.Ioi (0 : ℝ),
        t * canonicalPhaseKernel a b c d rho v (canonicalExitD a b d rho) t)
      = ∑ i : Fin 2, v i * (∑ j : Fin 2, canonicalIntegralMatrix a b c d rho i j) := by
  have hlamP : canonicalLamPlus a b c d rho < 0 := canonicalLamPlus_neg ha hb hc hd hrho
  have hlamM : canonicalLamMinus a b c d rho < 0 := canonicalLamMinus_neg ha hb hc hd hrho
  have hfun : (fun t : ℝ =>
        t * canonicalPhaseKernel a b c d rho v (canonicalExitD a b d rho) t)
      = (fun t : ℝ => t * phaseKernel2 (canonicalLamPlus a b c d rho)
          (canonicalLamMinus a b c d rho)
          (canonicalCoeffPlus a b c d rho v (canonicalExitD a b d rho))
          (canonicalCoeffMinus a b c d rho v (canonicalExitD a b d rho)) t) := rfl
  rw [hfun, integral_time_mul_phaseKernel2 hlamP hlamM]
  rw [canonicalCoeffPlus_exitD_of_sum ha hb hc hd hrho v,
    canonicalCoeffMinus_exitD_of_sum ha hb hc hd hrho v]
  have hlamP0 : canonicalLamPlus a b c d rho ≠ 0 := hlamP.ne
  have hlamM0 : canonicalLamMinus a b c d rho ≠ 0 := hlamM.ne
  -- identify coefficients `(-λ) * (1/(-λ))^2 = -1/λ`
  have hcoefP : (-canonicalLamPlus a b c d rho) * (1 / (-canonicalLamPlus a b c d rho)) ^ 2
      = -1 / canonicalLamPlus a b c d rho := by
    field_simp [hlamP0]
  have hcoefM : (-canonicalLamMinus a b c d rho) * (1 / (-canonicalLamMinus a b c d rho)) ^ 2
      = -1 / canonicalLamMinus a b c d rho := by
    field_simp [hlamM0]
  -- rewrite the sums as row sums of `S`
  have hS : (-1 / canonicalLamPlus a b c d rho) *
        (∑ i : Fin 2, v i * (∑ j : Fin 2, canonicalPPlus a b c d rho i j))
      + (-1 / canonicalLamMinus a b c d rho) *
        (∑ i : Fin 2, v i * (∑ j : Fin 2, canonicalPMinus a b c d rho i j))
      = ∑ i : Fin 2, v i * (∑ j : Fin 2, canonicalIntegralMatrix a b c d rho i j) := by
    unfold canonicalIntegralMatrix
    simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul, Finset.mul_sum,
      canonicalPPlusMat, canonicalPMinusMat, Matrix.of_apply]
    rw [← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro i _
    rw [← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro j _
    ring
  -- combine
  rw [← hS]
  linear_combination
    (∑ i : Fin 2, v i * (∑ j : Fin 2, canonicalPPlus a b c d rho i j)) * hcoefP
      + (∑ i : Fin 2, v i * (∑ j : Fin 2, canonicalPMinus a b c d rho i j)) * hcoefM

/-- Integral of the total D-block exit kernel for an arbitrary entry vector
`v`: it equals `v 0 + v 1` (the total mass of `v`). -/
lemma integral_canonicalPhaseKernel_exitD {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (v : Fin 2 → ℝ) :
    (∫ t in Set.Ioi (0 : ℝ),
        canonicalPhaseKernel a b c d rho v (canonicalExitD a b d rho) t) = v 0 + v 1 := by
  rw [integral_canonicalPhaseKernel ha hb hc hd hrho,
    canonicalCoeffPlus_exitD_of_sum ha hb hc hd hrho v,
    canonicalCoeffMinus_exitD_of_sum ha hb hc hd hrho v]
  have hlamP : canonicalLamPlus a b c d rho ≠ 0 := (canonicalLamPlus_neg ha hb hc hd hrho).ne
  have hlamM : canonicalLamMinus a b c d rho ≠ 0 := (canonicalLamMinus_neg ha hb hc hd hrho).ne
  have hnegP : -canonicalLamPlus a b c d rho ≠ 0 := neg_ne_zero.mpr hlamP
  have hnegM : -canonicalLamMinus a b c d rho ≠ 0 := neg_ne_zero.mpr hlamM
  rw [mul_div_cancel_left₀ _ hnegP, mul_div_cancel_left₀ _ hnegM]
  have hrow : ∀ i : Fin 2,
      (∑ j : Fin 2, canonicalPPlus a b c d rho i j) +
        (∑ j : Fin 2, canonicalPMinus a b c d rho i j) = 1 := by
    intro i
    rw [← Finset.sum_add_distrib]
    have hterm : ∀ j : Fin 2,
        canonicalPPlus a b c d rho i j + canonicalPMinus a b c d rho i j
          = if i = j then (1 : ℝ) else 0 :=
      fun j => canonicalPPlus_add_PMinus ha hb hc hd hrho i j
    simp_rw [hterm]
    fin_cases i <;> simp [Fin.sum_univ_two]
  have hS : (∑ i : Fin 2, v i * (∑ j : Fin 2, canonicalPPlus a b c d rho i j)) +
      (∑ i : Fin 2, v i * (∑ j : Fin 2, canonicalPMinus a b c d rho i j)) = v 0 + v 1 := by
    rw [← Finset.sum_add_distrib]
    have h1 : ∀ i : Fin 2,
        v i * (∑ j : Fin 2, canonicalPPlus a b c d rho i j) +
          v i * (∑ j : Fin 2, canonicalPMinus a b c d rho i j) = v i := by
      intro i
      rw [← mul_add, hrow i, mul_one]
    simp_rw [h1]
    rw [Fin.sum_univ_two]
  exact hS

lemma canonicalPhaseKernel_integral_one_D_block_of_sum {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    {v : Fin 2 → ℝ} (hv : v 0 + v 1 = 1) :
    (∫ t in Set.Ioi (0 : ℝ),
        canonicalPhaseKernel a b c d rho v (canonicalExitD a b d rho) t) = 1 := by
  rw [integral_canonicalPhaseKernel_exitD ha hb hc hd hrho v, hv]

/-! ### Row stochasticity of the canonical edge kernel -/

/-- Sum over the ten explicit edges. -/
lemma sum_edge_univ (F : Edge → ℝ) :
    ∑ f : Edge, F f =
      F Edge.AB + F Edge.AC + F Edge.AD + F Edge.BA + F Edge.BC + F Edge.BD
      + F Edge.CA + F Edge.CB + F Edge.DA + F Edge.DB := by
  rw [edge_univ]
  simp [Finset.sum_insert, add_assoc]

/-- Sum of the two D-block exit integrals (`D→A` and `D→B`) for an entry
vector `v` equals `v 0 + v 1`. -/
lemma integral_canonicalPhaseKernel_exitA_add_exitB {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (v : Fin 2 → ℝ) :
    (∫ t in Set.Ioi (0 : ℝ),
        canonicalPhaseKernel a b c d rho v (canonicalExitA a b rho) t)
      + (∫ t in Set.Ioi (0 : ℝ),
        canonicalPhaseKernel a b c d rho v (canonicalExitB d) t) = v 0 + v 1 := by
  rw [← MeasureTheory.integral_add
    (integrableOn_canonicalPhaseKernel ha hb hc hd hrho v (canonicalExitA a b rho))
    (integrableOn_canonicalPhaseKernel ha hb hc hd hrho v (canonicalExitB d))]
  have hfun : (fun t : ℝ =>
        canonicalPhaseKernel a b c d rho v (canonicalExitA a b rho) t +
          canonicalPhaseKernel a b c d rho v (canonicalExitB d) t)
      = (fun t : ℝ =>
        canonicalPhaseKernel a b c d rho v
          (fun i => canonicalExitA a b rho i + canonicalExitB d i) t) := by
    funext t
    exact (canonicalPhaseKernel_add_right a b c d rho v
      (canonicalExitA a b rho) (canonicalExitB d) t).symm
  rw [hfun]
  exact integral_canonicalPhaseKernel_exitD ha hb hc hd hrho v

/-- The embedded transition matrix `P[e,f] = ∫ ψ_{e,f}` of the canonical
observed semi-Markov process has unit row sums. -/
lemma canonicalPsi_row_integral {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (u : Edge) :
    ∑ f : Edge, edgeP (canonicalPsi k a b c d e g rho) u f = 1 := by
  fin_cases u
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero]
    rw [integral_expRateKernel (q := k + rho * d + rho * g) (by positivity),
      integral_expRateKernel (q := k + rho * d + rho * g) (by positivity),
      integral_expRateKernel (q := k + rho * d + rho * g) (by positivity)]
    field_simp; ring
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero]
    rw [integral_expRateKernel (q := g + rho * e) (by positivity),
      integral_expRateKernel (q := g + rho * e) (by positivity)]
    field_simp; ring
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      canonicalPhiD, reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero]
    rw [integral_canonicalPhaseKernel_exitA_add_exitB ha hb hc hd hrho (canonicalEntryA a b)]
    exact canonicalEntryA_sum (by positivity)
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero]
    rw [integral_expRateKernel (q := rho * k + a + b + e) (by positivity),
      integral_expRateKernel (q := rho * k + a + b + e) (by positivity),
      integral_expRateKernel (q := rho * k + a + b + e) (by positivity)]
    field_simp; ring
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero]
    rw [integral_expRateKernel (q := g + rho * e) (by positivity),
      integral_expRateKernel (q := g + rho * e) (by positivity)]
    field_simp; ring
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      canonicalPhiD, reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero]
    rw [integral_canonicalPhaseKernel_exitA_add_exitB ha hb hc hd hrho canonicalEntryB]
    exact canonicalEntryB_sum
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero]
    rw [integral_expRateKernel (q := rho * k + a + b + e) (by positivity),
      integral_expRateKernel (q := rho * k + a + b + e) (by positivity),
      integral_expRateKernel (q := rho * k + a + b + e) (by positivity)]
    field_simp; ring
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero]
    rw [integral_expRateKernel (q := k + rho * d + rho * g) (by positivity),
      integral_expRateKernel (q := k + rho * d + rho * g) (by positivity),
      integral_expRateKernel (q := k + rho * d + rho * g) (by positivity)]
    field_simp; ring
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero]
    rw [integral_expRateKernel (q := rho * k + a + b + e) (by positivity),
      integral_expRateKernel (q := rho * k + a + b + e) (by positivity),
      integral_expRateKernel (q := rho * k + a + b + e) (by positivity)]
    field_simp; ring
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero]
    rw [integral_expRateKernel (q := k + rho * d + rho * g) (by positivity),
      integral_expRateKernel (q := k + rho * d + rho * g) (by positivity),
      integral_expRateKernel (q := k + rho * d + rho * g) (by positivity)]
    field_simp; ring

/-! ### Stationary edge weights from hidden stationary flux -/

/-- Hidden flux from observed block `b1` to observed block `b2`:
`∑_{i∈b1, j∈b2} π_i W_{ij}`. -/
noncomputable def blockFlux (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) (b1 b2 : Block) : ℝ :=
  ∑ i : Fin 5, ∑ j : Fin 5,
    if hiddenBlock i = b1 ∧ hiddenBlock j = b2 then
      π i * canonicalHiddenW k a b c d e g rho i j else 0

/-- Stationary flux attached to a directed observed edge `e = (a,b)`. -/
noncomputable def canonicalFlux (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) (u : Edge) : ℝ :=
  blockFlux π k a b c d e g rho (Edge.prev u) (Edge.curr u)

/-- Total observed jump activity: sum of fluxes over all observed edges. -/
noncomputable def canonicalObsActivity (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) : ℝ :=
  ∑ u : Edge, canonicalFlux π k a b c d e g rho u

/-- Stationary weight of a directed observed edge at jump epochs:
flux divided by total observed activity. -/
noncomputable def canonicalEdgeWeight (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) (u : Edge) : ℝ :=
  canonicalFlux π k a b c d e g rho u / canonicalObsActivity π k a b c d e g rho

lemma canonicalFlux_AB (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) :
    canonicalFlux π k a b c d e g rho Edge.AB = π 1 * (rho * k) := by
  simp [canonicalFlux, blockFlux, Edge.prev, Edge.curr, hiddenBlock, canonicalHiddenW,
    Fin.sum_univ_five]

lemma canonicalFlux_AC (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) :
    canonicalFlux π k a b c d e g rho Edge.AC = π 1 * e := by
  simp [canonicalFlux, blockFlux, Edge.prev, Edge.curr, hiddenBlock, canonicalHiddenW,
    Fin.sum_univ_five]

lemma canonicalFlux_AD (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) :
    canonicalFlux π k a b c d e g rho Edge.AD = π 1 * (a + b) := by
  simp [canonicalFlux, blockFlux, Edge.prev, Edge.curr, hiddenBlock, canonicalHiddenW,
    Fin.sum_univ_five]
  ring

lemma canonicalFlux_BA (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) :
    canonicalFlux π k a b c d e g rho Edge.BA = π 0 * k := by
  simp [canonicalFlux, blockFlux, Edge.prev, Edge.curr, hiddenBlock, canonicalHiddenW,
    Fin.sum_univ_five]

lemma canonicalFlux_BC (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) :
    canonicalFlux π k a b c d e g rho Edge.BC = π 0 * (rho * g) := by
  simp [canonicalFlux, blockFlux, Edge.prev, Edge.curr, hiddenBlock, canonicalHiddenW,
    Fin.sum_univ_five]

lemma canonicalFlux_BD (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) :
    canonicalFlux π k a b c d e g rho Edge.BD = π 0 * (rho * d) := by
  simp [canonicalFlux, blockFlux, Edge.prev, Edge.curr, hiddenBlock, canonicalHiddenW,
    Fin.sum_univ_five]

lemma canonicalFlux_CA (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) :
    canonicalFlux π k a b c d e g rho Edge.CA = π 2 * (rho * e) := by
  simp [canonicalFlux, blockFlux, Edge.prev, Edge.curr, hiddenBlock, canonicalHiddenW,
    Fin.sum_univ_five]

lemma canonicalFlux_CB (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) :
    canonicalFlux π k a b c d e g rho Edge.CB = π 2 * g := by
  simp [canonicalFlux, blockFlux, Edge.prev, Edge.curr, hiddenBlock, canonicalHiddenW,
    Fin.sum_univ_five]

lemma canonicalFlux_DA (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) :
    canonicalFlux π k a b c d e g rho Edge.DA = π 3 * (rho * b) + π 4 * (rho * a) := by
  simp [canonicalFlux, blockFlux, Edge.prev, Edge.curr, hiddenBlock, canonicalHiddenW,
    Fin.sum_univ_five]

lemma canonicalFlux_DB (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) :
    canonicalFlux π k a b c d e g rho Edge.DB = π 4 * d := by
  simp [canonicalFlux, blockFlux, Edge.prev, Edge.curr, hiddenBlock, canonicalHiddenW,
    Fin.sum_univ_five]

lemma flux_into_A {k a b c d e g rho : ℝ} (π : Fin 5 → ℝ)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0) :
    canonicalFlux π k a b c d e g rho Edge.BA + canonicalFlux π k a b c d e g rho Edge.CA
      + canonicalFlux π k a b c d e g rho Edge.DA
      = π 1 * (rho * k + a + b + e) := by
  have h := hstat 1
  simp [canonicalHiddenW, Fin.sum_univ_five] at h
  simp only [canonicalFlux_BA, canonicalFlux_CA, canonicalFlux_DA]
  linear_combination h

lemma flux_into_B {k a b c d e g rho : ℝ} (π : Fin 5 → ℝ)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0) :
    canonicalFlux π k a b c d e g rho Edge.AB + canonicalFlux π k a b c d e g rho Edge.CB
      + canonicalFlux π k a b c d e g rho Edge.DB
      = π 0 * (k + rho * d + rho * g) := by
  have h := hstat 0
  simp [canonicalHiddenW, Fin.sum_univ_five] at h
  simp only [canonicalFlux_AB, canonicalFlux_CB, canonicalFlux_DB]
  linear_combination h

lemma flux_into_C {k a b c d e g rho : ℝ} (π : Fin 5 → ℝ)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0) :
    canonicalFlux π k a b c d e g rho Edge.AC + canonicalFlux π k a b c d e g rho Edge.BC
      = π 2 * (g + rho * e) := by
  have h := hstat 2
  simp [canonicalHiddenW, Fin.sum_univ_five] at h
  simp only [canonicalFlux_AC, canonicalFlux_BC]
  linear_combination h

/-- Incoming hidden flux vector into the block `D={3,4}` from outside `D`,
expressed through observed-entry vectors of edges `AD` and `BD`. -/
noncomputable def canonicalInFluxD (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) : Fin 2 → ℝ :=
  fun i => canonicalFlux π k a b c d e g rho Edge.AD * canonicalEntryA a b i
    + canonicalFlux π k a b c d e g rho Edge.BD * canonicalEntryB i

lemma canonicalInFluxD_values {k a b c d e g rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (π : Fin 5 → ℝ)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0) :
    canonicalInFluxD π k a b c d e g rho 0 =
      -(π 3 * canonicalQMat a b c d rho 0 0 + π 4 * canonicalQMat a b c d rho 1 0) ∧
    canonicalInFluxD π k a b c d e g rho 1 =
      -(π 3 * canonicalQMat a b c d rho 0 1 + π 4 * canonicalQMat a b c d rho 1 1) := by
  have h0 := hstat 3
  have h1 := hstat 4
  simp [canonicalHiddenW, Fin.sum_univ_five] at h0 h1
  have hab : a + b ≠ 0 := by positivity
  constructor
  · simp [canonicalInFluxD, canonicalFlux_AD, canonicalFlux_BD, canonicalEntryA, canonicalEntryB,
      canonicalQMat_eq_mat2, mat2, canonicalAlpha, canonicalDelta]
    field_simp [hab]
    linear_combination h0
  · simp [canonicalInFluxD, canonicalFlux_AD, canonicalFlux_BD, canonicalEntryA, canonicalEntryB,
      canonicalQMat_eq_mat2, mat2, canonicalAlpha, canonicalDelta]
    field_simp [hab]
    linear_combination h1

/-- The incoming hidden flux vector into `D` contracted with the matrix
integral `S = ∫_0^∞ exp(t Q_D) dt` equals `π_D · r`. -/
lemma canonicalInFluxD_dot_integral {k a b c d e g rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (π : Fin 5 → ℝ)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0)
    (r : Fin 2 → ℝ) :
    (∑ i : Fin 2, canonicalInFluxD π k a b c d e g rho i *
        (∑ j : Fin 2, canonicalIntegralMatrix a b c d rho i j * r j))
      = π 3 * r 0 + π 4 * r 1 := by
  have hv := canonicalInFluxD_values (k := k) (a := a) (b := b) (c := c) (d := d)
    (e := e) (g := g) (rho := rho) ha hb hc hd hrho π hstat
  rcases hv with ⟨hin0, hin1⟩
  have hmat := canonicalQMat_mul_integralMatrix (a := a) (b := b) (c := c) (d := d)
    (rho := rho) ha hb hc hd hrho
  have hQS00 : ∑ k' : Fin 2, canonicalQMat a b c d rho 0 k' *
      canonicalIntegralMatrix a b c d rho k' 0 = -1 := by
    have h := congrArg (fun M : Matrix (Fin 2) (Fin 2) ℝ => M 0 0) hmat
    simpa [Matrix.mul_apply, Matrix.neg_apply, Matrix.one_apply] using h
  have hQS01 : ∑ k' : Fin 2, canonicalQMat a b c d rho 0 k' *
      canonicalIntegralMatrix a b c d rho k' 1 = 0 := by
    have h := congrArg (fun M : Matrix (Fin 2) (Fin 2) ℝ => M 0 1) hmat
    simpa [Matrix.mul_apply, Matrix.neg_apply, Matrix.one_apply] using h
  have hQS10 : ∑ k' : Fin 2, canonicalQMat a b c d rho 1 k' *
      canonicalIntegralMatrix a b c d rho k' 0 = 0 := by
    have h := congrArg (fun M : Matrix (Fin 2) (Fin 2) ℝ => M 1 0) hmat
    simpa [Matrix.mul_apply, Matrix.neg_apply, Matrix.one_apply] using h
  have hQS11 : ∑ k' : Fin 2, canonicalQMat a b c d rho 1 k' *
      canonicalIntegralMatrix a b c d rho k' 1 = -1 := by
    have h := congrArg (fun M : Matrix (Fin 2) (Fin 2) ℝ => M 1 1) hmat
    simpa [Matrix.mul_apply, Matrix.neg_apply, Matrix.one_apply] using h
  simp only [Fin.sum_univ_two] at hin0 hin1 hQS00 hQS01 hQS10 hQS11 ⊢
  rw [hin0, hin1]
  linear_combination (-(π 3 * r 0)) * hQS00 + (-(π 4 * r 0)) * hQS10
    + (-(π 3 * r 1)) * hQS01 + (-(π 4 * r 1)) * hQS11

/-- Flux-weighted sum of phase-type exit integrals for the entries `A→D`
and `B→D` equals `π_D · r`. -/
lemma canonicalFluxD_dot_integral {k a b c d e g rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (π : Fin 5 → ℝ)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0)
    (r : Fin 2 → ℝ) :
    canonicalFlux π k a b c d e g rho Edge.AD *
        (∑ i : Fin 2, ∑ j : Fin 2,
          canonicalEntryA a b i * canonicalIntegralMatrix a b c d rho i j * r j)
      + canonicalFlux π k a b c d e g rho Edge.BD *
        (∑ i : Fin 2, ∑ j : Fin 2,
          canonicalEntryB i * canonicalIntegralMatrix a b c d rho i j * r j)
      = π 3 * r 0 + π 4 * r 1 := by
  rw [← canonicalInFluxD_dot_integral (k := k) (a := a) (b := b) (c := c) (d := d) (e := e)
    (g := g) (rho := rho) ha hb hc hd hrho π hstat r]
  simp only [canonicalInFluxD, Finset.mul_sum]
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro j _
  ring

lemma edgeFlux_stationary_prevA {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0)
    (v : Edge) (hv : Edge.prev v = Block.A) :
    ∑ u : Edge, canonicalFlux π k a b c d e g rho u *
        edgeP (canonicalPsi k a b c d e g rho) u v = canonicalFlux π k a b c d e g rho v := by
  have hFA := flux_into_A (k := k) (a := a) (b := b) (c := c) (d := d) (e := e) (g := g)
    (rho := rho) π hstat
  have hq : rho * k + a + b + e ≠ 0 := by positivity
  fin_cases v <;> simp_all [Edge.prev]
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero, mul_zero]
    rw [integral_expRateKernel (q := rho * k + a + b + e) (by positivity), canonicalFlux_AB]
    field_simp [hq]
    linear_combination hFA
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero, mul_zero]
    rw [integral_expRateKernel (q := rho * k + a + b + e) (by positivity), canonicalFlux_AC]
    field_simp [hq]
    linear_combination hFA
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero, mul_zero]
    rw [integral_expRateKernel (q := rho * k + a + b + e) (by positivity), canonicalFlux_AD]
    field_simp [hq]
    linear_combination hFA

lemma edgeFlux_stationary_prevB {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0)
    (v : Edge) (hv : Edge.prev v = Block.B) :
    ∑ u : Edge, canonicalFlux π k a b c d e g rho u *
        edgeP (canonicalPsi k a b c d e g rho) u v = canonicalFlux π k a b c d e g rho v := by
  have hFB := flux_into_B (k := k) (a := a) (b := b) (c := c) (d := d) (e := e) (g := g)
    (rho := rho) π hstat
  have hq : k + rho * d + rho * g ≠ 0 := by positivity
  fin_cases v <;> simp_all [Edge.prev]
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero, mul_zero]
    rw [integral_expRateKernel (q := k + rho * d + rho * g) (by positivity), canonicalFlux_BA]
    field_simp [hq]
    linear_combination hFB
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero, mul_zero]
    rw [integral_expRateKernel (q := k + rho * d + rho * g) (by positivity), canonicalFlux_BC]
    field_simp [hq]
    linear_combination hFB
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero, mul_zero]
    rw [integral_expRateKernel (q := k + rho * d + rho * g) (by positivity), canonicalFlux_BD]
    field_simp [hq]
    linear_combination hFB

lemma edgeFlux_stationary_prevC {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0)
    (v : Edge) (hv : Edge.prev v = Block.C) :
    ∑ u : Edge, canonicalFlux π k a b c d e g rho u *
        edgeP (canonicalPsi k a b c d e g rho) u v = canonicalFlux π k a b c d e g rho v := by
  have hFC := flux_into_C (k := k) (a := a) (b := b) (c := c) (d := d) (e := e) (g := g)
    (rho := rho) π hstat
  have hq : g + rho * e ≠ 0 := by positivity
  fin_cases v <;> simp_all [Edge.prev]
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero, mul_zero]
    rw [integral_expRateKernel (q := g + rho * e) (by positivity), canonicalFlux_CA]
    field_simp [hq]
    linear_combination hFC
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero, mul_zero]
    rw [integral_expRateKernel (q := g + rho * e) (by positivity), canonicalFlux_CB]
    field_simp [hq]
    linear_combination hFC

lemma edgeFlux_stationary_prevD {k a b c d e g rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (π : Fin 5 → ℝ)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0)
    (v : Edge) (hv : Edge.prev v = Block.D) :
    ∑ u : Edge, canonicalFlux π k a b c d e g rho u *
        edgeP (canonicalPsi k a b c d e g rho) u v = canonicalFlux π k a b c d e g rho v := by
  fin_cases v <;> simp_all [Edge.prev]
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      canonicalPhiD, reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero, mul_zero]
    rw [integral_canonicalPhaseKernel_eq_matrix ha hb hc hd hrho (canonicalEntryA a b)
        (canonicalExitA a b rho),
      integral_canonicalPhaseKernel_eq_matrix ha hb hc hd hrho canonicalEntryB
        (canonicalExitA a b rho), canonicalFlux_DA]
    simpa [canonicalExitA] using
      canonicalFluxD_dot_integral (k := k) (a := a) (b := b) (c := c) (d := d) (e := e)
        (g := g) (rho := rho) ha hb hc hd hrho π hstat (canonicalExitA a b rho)
  · rw [sum_edge_univ]; simp only [edgeP]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      canonicalPhiD, reduceCtorEq, ite_true, ite_false]
    simp only [integral_zero, zero_add, add_zero, mul_zero]
    rw [integral_canonicalPhaseKernel_eq_matrix ha hb hc hd hrho (canonicalEntryA a b)
        (canonicalExitB d),
      integral_canonicalPhaseKernel_eq_matrix ha hb hc hd hrho canonicalEntryB
        (canonicalExitB d), canonicalFlux_DB]
    simpa [canonicalExitB] using
      canonicalFluxD_dot_integral (k := k) (a := a) (b := b) (c := c) (d := d) (e := e)
        (g := g) (rho := rho) ha hb hc hd hrho π hstat (canonicalExitB d)

/-- Stationarity of hidden-flux edge weights for the embedded observed edge
chain: `∑_u J_u P[u,v] = J_v`. -/
lemma canonicalFlux_stationary {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0)
    (v : Edge) :
    ∑ u : Edge, canonicalFlux π k a b c d e g rho u *
        edgeP (canonicalPsi k a b c d e g rho) u v = canonicalFlux π k a b c d e g rho v := by
  cases h : Edge.prev v
  · exact edgeFlux_stationary_prevA hk ha hb hc hd he hg hrho π hstat v h
  · exact edgeFlux_stationary_prevB hk ha hb hc hd he hg hrho π hstat v h
  · exact edgeFlux_stationary_prevC hk ha hb hc hd he hg hrho π hstat v h
  · exact edgeFlux_stationary_prevD ha hb hc hd hrho π hstat v h

lemma canonicalObsActivity_pos {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hπ : ∀ i, 0 < π i) :
    0 < canonicalObsActivity π k a b c d e g rho := by
  rw [canonicalObsActivity, sum_edge_univ]
  simp only [canonicalFlux_AB, canonicalFlux_AC, canonicalFlux_AD, canonicalFlux_BA,
    canonicalFlux_BC, canonicalFlux_BD, canonicalFlux_CA, canonicalFlux_CB,
    canonicalFlux_DA, canonicalFlux_DB]
  have h0 := hπ 0
  have h1 := hπ 1
  have h2 := hπ 2
  have h3 := hπ 3
  have h4 := hπ 4
  positivity

lemma canonicalFlux_pos {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hπ : ∀ i, 0 < π i) (u : Edge) :
    0 < canonicalFlux π k a b c d e g rho u := by
  fin_cases u <;>
    simp only [canonicalFlux_AB, canonicalFlux_AC, canonicalFlux_AD, canonicalFlux_BA,
      canonicalFlux_BC, canonicalFlux_BD, canonicalFlux_CA, canonicalFlux_CB,
      canonicalFlux_DA, canonicalFlux_DB]
  all_goals have h0 := hπ 0; have h1 := hπ 1; have h2 := hπ 2
  all_goals have h3 := hπ 3; have h4 := hπ 4
  all_goals positivity

lemma canonicalEdgeWeight_pos {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hπ : ∀ i, 0 < π i) (u : Edge) :
    0 < canonicalEdgeWeight π k a b c d e g rho u := by
  unfold canonicalEdgeWeight
  exact div_pos (canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ u)
    (canonicalObsActivity_pos hk ha hb hc hd he hg hrho π hπ)

lemma canonicalEdgeWeight_sum_one {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hπ : ∀ i, 0 < π i) :
    ∑ u : Edge, canonicalEdgeWeight π k a b c d e g rho u = 1 := by
  have hA : canonicalObsActivity π k a b c d e g rho ≠ 0 :=
    (canonicalObsActivity_pos hk ha hb hc hd he hg hrho π hπ).ne'
  unfold canonicalEdgeWeight
  rw [← Finset.sum_div]
  exact div_self hA

lemma canonicalEdgeWeight_stationary {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hπ : ∀ i, 0 < π i)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0)
    (v : Edge) :
    ∑ u : Edge, canonicalEdgeWeight π k a b c d e g rho u *
        edgeP (canonicalPsi k a b c d e g rho) u v
      = canonicalEdgeWeight π k a b c d e g rho v := by
  have hA : canonicalObsActivity π k a b c d e g rho ≠ 0 :=
    (canonicalObsActivity_pos hk ha hb hc hd he hg hrho π hπ).ne'
  calc
    ∑ u : Edge, canonicalEdgeWeight π k a b c d e g rho u *
        edgeP (canonicalPsi k a b c d e g rho) u v
        = (∑ u : Edge, canonicalFlux π k a b c d e g rho u *
            edgeP (canonicalPsi k a b c d e g rho) u v) /
            canonicalObsActivity π k a b c d e g rho := by
          unfold canonicalEdgeWeight
          rw [Finset.sum_div]
          apply Finset.sum_congr rfl
          intro u _
          ring
    _ = canonicalFlux π k a b c d e g rho v /
          canonicalObsActivity π k a b c d e g rho := by
          rw [canonicalFlux_stationary hk ha hb hc hd he hg hrho π hstat v]
    _ = canonicalEdgeWeight π k a b c d e g rho v := rfl

/-- The embedded edge chain of the canonical observed semi-Markov process has
stationary distribution `canonicalEdgeWeight π`. -/
lemma canonicalPsi_stationary_integral {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hπ : ∀ i, 0 < π i)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0)
    (v : Edge) :
    ∑ u : Edge, canonicalEdgeWeight π k a b c d e g rho u *
        (∫ t in Set.Ioi (0 : ℝ), canonicalPsi k a b c d e g rho u v t)
      = canonicalEdgeWeight π k a b c d e g rho v := by
  simpa [edgeP] using
    canonicalEdgeWeight_stationary hk ha hb hc hd he hg hrho π hπ hstat v

/-- Time-reversed semi-Markov kernels of the canonical model are
row-stochastic: for every observed edge `e`,
`∑_f ∫_0^∞ ψ^R_{e,f}(t) dt = 1`. -/
lemma canonicalPsi_revKernel_row_integral {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hπ : ∀ i, 0 < π i)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0)
    (u : Edge) :
    ∑ f : Edge, ∫ t in Set.Ioi (0 : ℝ),
        revKernel (canonicalEdgeWeight π k a b c d e g rho) Edge.rev
          (canonicalPsi k a b c d e g rho) u f t = 1 := by
  exact revKernel_row_stochastic (canonicalEdgeWeight π k a b c d e g rho) Edge.rev
    Edge.rev_rev (fun e => canonicalEdgeWeight_pos hk ha hb hc hd he hg hrho π hπ e)
    (canonicalPsi k a b c d e g rho)
    (canonicalPsi_stationary_integral hk ha hb hc hd he hg hrho π hπ hstat) u

/-- The exact observed-path relative-entropy rate of the canonical blind-cycle
model in semi-Markov form (Markov-renewal formula of Theorem 1). -/
noncomputable def canonicalRObs (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) : ℝ :=
  semiMarkovRateObs (canonicalEdgeWeight π k a b c d e g rho) Edge.rev
    (canonicalPsi k a b c d e g rho)

/-! ### Mean waiting times and flux-weight form of `canonicalRObs` -/

lemma integral_time_mul_exp_neg_mul (q : ℝ) (hq : 0 < q) :
    (∫ t in Set.Ioi (0 : ℝ), t * (q * Real.exp (-q * t))) = 1 / q := by
  have h := integral_time_mul_exp q hq
  calc
    (∫ t in Set.Ioi (0 : ℝ), t * (q * Real.exp (-q * t)))
        = ∫ t in Set.Ioi (0 : ℝ), (t * Real.exp (-q * t)) * q := by
          apply MeasureTheory.setIntegral_congr_fun measurableSet_Ioi
          intro t ht
          ring
    _ = (∫ t in Set.Ioi (0 : ℝ), t * Real.exp (-q * t)) * q := by
          rw [MeasureTheory.integral_mul_const]
    _ = (1 / q) ^ 2 * q := by rw [h]
    _ = 1 / q := by field_simp

lemma sum_canonicalPsi_currA {k a b c d e g rho : ℝ} (u : Edge)
    (hu : Edge.curr u = Block.A) (t : ℝ) :
    ∑ f : Edge, canonicalPsi k a b c d e g rho u f t
      = (rho * k + a + b + e) * Real.exp (-(rho * k + a + b + e) * t) := by
  fin_cases u <;> simp_all [Edge.curr]
  all_goals
    rw [sum_edge_univ]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      expRateKernel, reduceCtorEq, ite_true, ite_false]
    simp only [add_zero]
    ring

lemma sum_canonicalPsi_currB {k a b c d e g rho : ℝ} (u : Edge)
    (hu : Edge.curr u = Block.B) (t : ℝ) :
    ∑ f : Edge, canonicalPsi k a b c d e g rho u f t
      = (k + rho * d + rho * g) * Real.exp (-(k + rho * d + rho * g) * t) := by
  fin_cases u <;> simp_all [Edge.curr]
  all_goals
    rw [sum_edge_univ]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      expRateKernel, reduceCtorEq, ite_true, ite_false]
    simp only [add_zero]
    ring

lemma sum_canonicalPsi_currC {k a b c d e g rho : ℝ} (u : Edge)
    (hu : Edge.curr u = Block.C) (t : ℝ) :
    ∑ f : Edge, canonicalPsi k a b c d e g rho u f t
      = (g + rho * e) * Real.exp (-(g + rho * e) * t) := by
  fin_cases u <;> simp_all [Edge.curr]
  all_goals
    rw [sum_edge_univ]
    simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
      expRateKernel, reduceCtorEq, ite_true, ite_false]
    simp only [add_zero]
    ring

lemma edgeMean_canonicalPsi_currA {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (he : 0 < e) (hrho : 0 < rho) (u : Edge)
    (hu : Edge.curr u = Block.A) :
    edgeMean (canonicalPsi k a b c d e g rho) u = 1 / (rho * k + a + b + e) := by
  have hq : 0 < rho * k + a + b + e := by positivity
  unfold edgeMean
  simp_rw [sum_canonicalPsi_currA u hu]
  exact integral_time_mul_exp_neg_mul _ hq

lemma edgeMean_canonicalPsi_currB {k a b c d e g rho : ℝ}
    (hk : 0 < k) (hd : 0 < d) (hg : 0 < g) (hrho : 0 < rho) (u : Edge)
    (hu : Edge.curr u = Block.B) :
    edgeMean (canonicalPsi k a b c d e g rho) u = 1 / (k + rho * d + rho * g) := by
  have hq : 0 < k + rho * d + rho * g := by positivity
  unfold edgeMean
  simp_rw [sum_canonicalPsi_currB u hu]
  exact integral_time_mul_exp_neg_mul _ hq

lemma edgeMean_canonicalPsi_currC {k a b c d e g rho : ℝ}
    (hg : 0 < g) (he : 0 < e) (hrho : 0 < rho) (u : Edge) (hu : Edge.curr u = Block.C) :
    edgeMean (canonicalPsi k a b c d e g rho) u = 1 / (g + rho * e) := by
  have hq : 0 < g + rho * e := by positivity
  unfold edgeMean
  simp_rw [sum_canonicalPsi_currC u hu]
  exact integral_time_mul_exp_neg_mul _ hq

lemma sum_canonicalPsi_AD {k a b c d e g rho : ℝ} (t : ℝ) :
    ∑ f : Edge, canonicalPsi k a b c d e g rho Edge.AD f t
      = canonicalPhaseKernel a b c d rho (canonicalEntryA a b) (canonicalExitD a b d rho) t := by
  rw [sum_edge_univ]
  simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
    canonicalPhiD, reduceCtorEq, ite_true, ite_false]
  simp only [zero_add, add_zero]
  have hexitD : canonicalExitD a b d rho
      = (fun i => canonicalExitA a b rho i + canonicalExitB d i) := rfl
  rw [hexitD]
  exact (canonicalPhaseKernel_add_right a b c d rho (canonicalEntryA a b)
    (canonicalExitA a b rho) (canonicalExitB d) t).symm

lemma sum_canonicalPsi_BD {k a b c d e g rho : ℝ} (t : ℝ) :
    ∑ f : Edge, canonicalPsi k a b c d e g rho Edge.BD f t
      = canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitD a b d rho) t := by
  rw [sum_edge_univ]
  simp (config := {decide := true}) only [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi,
    canonicalPhiD, reduceCtorEq, ite_true, ite_false]
  simp only [zero_add, add_zero]
  have hexitD : canonicalExitD a b d rho
      = (fun i => canonicalExitA a b rho i + canonicalExitB d i) := rfl
  rw [hexitD]
  exact (canonicalPhaseKernel_add_right a b c d rho canonicalEntryB
    (canonicalExitA a b rho) (canonicalExitB d) t).symm

lemma edgeMean_canonicalPsi_AD {k a b c d e g rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    edgeMean (canonicalPsi k a b c d e g rho) Edge.AD
      = ∑ i : Fin 2, canonicalEntryA a b i *
          (∑ j : Fin 2, canonicalIntegralMatrix a b c d rho i j) := by
  unfold edgeMean
  simp_rw [sum_canonicalPsi_AD]
  exact integral_time_mul_canonicalPhaseKernel_exitD ha hb hc hd hrho (canonicalEntryA a b)

lemma edgeMean_canonicalPsi_BD {k a b c d e g rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) :
    edgeMean (canonicalPsi k a b c d e g rho) Edge.BD
      = ∑ i : Fin 2, canonicalEntryB i *
          (∑ j : Fin 2, canonicalIntegralMatrix a b c d rho i j) := by
  unfold edgeMean
  simp_rw [sum_canonicalPsi_BD]
  exact integral_time_mul_canonicalPhaseKernel_exitD ha hb hc hd hrho canonicalEntryB

/-- Hidden-stationary flux weights times edge mean waiting times sum to `1`. -/
lemma canonicalFlux_edgeMean_sum {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hπ : ∀ i, 0 < π i)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0)
    (hπsum : ∑ i : Fin 5, π i = 1) :
    ∑ u : Edge, canonicalFlux π k a b c d e g rho u *
        edgeMean (canonicalPsi k a b c d e g rho) u = 1 := by
  rw [sum_edge_univ]
  -- group by current block: A edges BA,CA,DA; B edges AB,CB,DB; C edges AC,BC; D edges AD,BD
  have hA : canonicalFlux π k a b c d e g rho Edge.BA +
      canonicalFlux π k a b c d e g rho Edge.CA + canonicalFlux π k a b c d e g rho Edge.DA
      = π 1 * (rho * k + a + b + e) := flux_into_A π hstat
  have hB : canonicalFlux π k a b c d e g rho Edge.AB +
      canonicalFlux π k a b c d e g rho Edge.CB + canonicalFlux π k a b c d e g rho Edge.DB
      = π 0 * (k + rho * d + rho * g) := flux_into_B π hstat
  have hC : canonicalFlux π k a b c d e g rho Edge.AC + canonicalFlux π k a b c d e g rho Edge.BC
      = π 2 * (g + rho * e) := flux_into_C π hstat
  have hAD : canonicalFlux π k a b c d e g rho Edge.AD *
        edgeMean (canonicalPsi k a b c d e g rho) Edge.AD
      = canonicalFlux π k a b c d e g rho Edge.AD *
          (∑ i : Fin 2, canonicalEntryA a b i *
            (∑ j : Fin 2, canonicalIntegralMatrix a b c d rho i j)) := by
    rw [edgeMean_canonicalPsi_AD ha hb hc hd hrho]
  have hBD : canonicalFlux π k a b c d e g rho Edge.BD *
        edgeMean (canonicalPsi k a b c d e g rho) Edge.BD
      = canonicalFlux π k a b c d e g rho Edge.BD *
          (∑ i : Fin 2, canonicalEntryB i *
            (∑ j : Fin 2, canonicalIntegralMatrix a b c d rho i j)) := by
    rw [edgeMean_canonicalPsi_BD ha hb hc hd hrho]
  -- rewrite all edge means
  have hBA := edgeMean_canonicalPsi_currA (c := c) (d := d) (g := g) hk ha hb he hrho Edge.BA rfl
  have hCA := edgeMean_canonicalPsi_currA (c := c) (d := d) (g := g) hk ha hb he hrho Edge.CA rfl
  have hDA := edgeMean_canonicalPsi_currA (c := c) (d := d) (g := g) hk ha hb he hrho Edge.DA rfl
  have hAB := edgeMean_canonicalPsi_currB (a := a) (b := b) (c := c) (e := e) hk hd hg hrho Edge.AB rfl
  have hCB := edgeMean_canonicalPsi_currB (a := a) (b := b) (c := c) (e := e) hk hd hg hrho Edge.CB rfl
  have hDB := edgeMean_canonicalPsi_currB (a := a) (b := b) (c := c) (e := e) hk hd hg hrho Edge.DB rfl
  have hAC := edgeMean_canonicalPsi_currC (a := a) (b := b) (c := c) (d := d) (k := k) hg he hrho Edge.AC rfl
  have hBC := edgeMean_canonicalPsi_currC (a := a) (b := b) (c := c) (d := d) (k := k) hg he hrho Edge.BC rfl
  rw [hBA, hCA, hDA, hAB, hCB, hDB, hAC, hBC, hAD, hBD]
  have hqA : rho * k + a + b + e ≠ 0 := by positivity
  have hqB : k + rho * d + rho * g ≠ 0 := by positivity
  have hqC : g + rho * e ≠ 0 := by positivity
  -- sum is
  -- (flux_BA+flux_CA+flux_DA)/qA + (flux_AB+flux_CB+flux_DB)/qB + (flux_AC+flux_BC)/qC
  -- + D-block contribution
  have hDterm : canonicalFlux π k a b c d e g rho Edge.AD *
        (∑ i : Fin 2, canonicalEntryA a b i *
          (∑ j : Fin 2, canonicalIntegralMatrix a b c d rho i j))
      + canonicalFlux π k a b c d e g rho Edge.BD *
        (∑ i : Fin 2, canonicalEntryB i *
          (∑ j : Fin 2, canonicalIntegralMatrix a b c d rho i j))
      = π 3 + π 4 := by
    have hr := canonicalFluxD_dot_integral (k := k) (a := a) (b := b) (c := c) (d := d)
      (e := e) (g := g) (rho := rho) ha hb hc hd hrho π hstat (fun _ : Fin 2 => (1 : ℝ))
    simpa only [Fin.sum_univ_two, one_mul, mul_one, mul_add, Finset.mul_sum, add_assoc] using hr
  -- rearrange the sum into block sums
  have hdecomp :
      canonicalFlux π k a b c d e g rho Edge.AB * (1 / (k + rho * d + rho * g))
        + canonicalFlux π k a b c d e g rho Edge.AC * (1 / (g + rho * e))
        + canonicalFlux π k a b c d e g rho Edge.AD *
            (∑ i : Fin 2, canonicalEntryA a b i *
              (∑ j : Fin 2, canonicalIntegralMatrix a b c d rho i j))
        + canonicalFlux π k a b c d e g rho Edge.BA * (1 / (rho * k + a + b + e))
        + canonicalFlux π k a b c d e g rho Edge.BC * (1 / (g + rho * e))
        + canonicalFlux π k a b c d e g rho Edge.BD *
            (∑ i : Fin 2, canonicalEntryB i *
              (∑ j : Fin 2, canonicalIntegralMatrix a b c d rho i j))
        + canonicalFlux π k a b c d e g rho Edge.CA * (1 / (rho * k + a + b + e))
        + canonicalFlux π k a b c d e g rho Edge.CB * (1 / (k + rho * d + rho * g))
        + canonicalFlux π k a b c d e g rho Edge.DA * (1 / (rho * k + a + b + e))
        + canonicalFlux π k a b c d e g rho Edge.DB * (1 / (k + rho * d + rho * g))
      = (canonicalFlux π k a b c d e g rho Edge.BA +
            canonicalFlux π k a b c d e g rho Edge.CA +
            canonicalFlux π k a b c d e g rho Edge.DA) * (1 / (rho * k + a + b + e))
        + (canonicalFlux π k a b c d e g rho Edge.AB +
            canonicalFlux π k a b c d e g rho Edge.CB +
            canonicalFlux π k a b c d e g rho Edge.DB) * (1 / (k + rho * d + rho * g))
        + (canonicalFlux π k a b c d e g rho Edge.AC +
            canonicalFlux π k a b c d e g rho Edge.BC) * (1 / (g + rho * e))
        + (canonicalFlux π k a b c d e g rho Edge.AD *
              (∑ i : Fin 2, canonicalEntryA a b i *
                (∑ j : Fin 2, canonicalIntegralMatrix a b c d rho i j))
            + canonicalFlux π k a b c d e g rho Edge.BD *
              (∑ i : Fin 2, canonicalEntryB i *
                (∑ j : Fin 2, canonicalIntegralMatrix a b c d rho i j))) := by
    ring
  rw [hdecomp]
  have hblockA : (canonicalFlux π k a b c d e g rho Edge.BA +
        canonicalFlux π k a b c d e g rho Edge.CA +
        canonicalFlux π k a b c d e g rho Edge.DA) * (1 / (rho * k + a + b + e))
      = π 1 := by
    rw [hA]; field_simp [hqA]
  have hblockB : (canonicalFlux π k a b c d e g rho Edge.AB +
        canonicalFlux π k a b c d e g rho Edge.CB +
        canonicalFlux π k a b c d e g rho Edge.DB) * (1 / (k + rho * d + rho * g))
      = π 0 := by
    rw [hB]; field_simp [hqB]
  have hblockC : (canonicalFlux π k a b c d e g rho Edge.AC +
        canonicalFlux π k a b c d e g rho Edge.BC) * (1 / (g + rho * e))
      = π 2 := by
    rw [hC]; field_simp [hqC]
  rw [hblockA, hblockB, hblockC, hDterm]
  have hπsum' : π 0 + π 1 + π 2 + π 3 + π 4 = 1 := by
    simpa [Fin.sum_univ_five] using hπsum
  linarith

/-- Mean time per observed jump equals `1 / A_obs` for the canonical model. -/
lemma meanJumpTime_canonicalEdgeWeight {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hπ : ∀ i, 0 < π i)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0)
    (hπsum : ∑ i : Fin 5, π i = 1) :
    meanJumpTime (canonicalEdgeWeight π k a b c d e g rho) (canonicalPsi k a b c d e g rho)
      = 1 / canonicalObsActivity π k a b c d e g rho := by
  have hA : canonicalObsActivity π k a b c d e g rho ≠ 0 :=
    (canonicalObsActivity_pos hk ha hb hc hd he hg hrho π hπ).ne'
  unfold meanJumpTime
  have hsplit : (∑ u : Edge, canonicalEdgeWeight π k a b c d e g rho u *
        edgeMean (canonicalPsi k a b c d e g rho) u)
      = (∑ u : Edge, canonicalFlux π k a b c d e g rho u *
          edgeMean (canonicalPsi k a b c d e g rho) u) /
          canonicalObsActivity π k a b c d e g rho := by
    unfold canonicalEdgeWeight
    rw [Finset.sum_div]
    apply Finset.sum_congr rfl
    intro u _
    ring
  rw [hsplit, canonicalFlux_edgeMean_sum hk ha hb hc hd he hg hrho π hπ hstat hπsum, one_div]

lemma revKernel_canonicalEdgeWeight_eq_flux {k a b c d e g rho : ℝ}
    (hA : canonicalObsActivity π k a b c d e g rho ≠ 0) (u v : Edge) (t : ℝ) :
    revKernel (canonicalEdgeWeight π k a b c d e g rho) Edge.rev
        (canonicalPsi k a b c d e g rho) u v t
      = revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
        (canonicalPsi k a b c d e g rho) u v t := by
  unfold revKernel canonicalEdgeWeight
  field_simp [hA]

/-- Flux-weight form of the canonical observed relative-entropy rate:
`R_obs = ∑_e J_e ∑_f ∫ ψ log(ψ / ψ^R) dt`. -/
lemma canonicalRObs_eq_flux {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hπ : ∀ i, 0 < π i)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0)
    (hπsum : ∑ i : Fin 5, π i = 1) :
    canonicalRObs π k a b c d e g rho
      = ∑ u : Edge, canonicalFlux π k a b c d e g rho u *
          ∑ v : Edge, edgeKLIntegral (canonicalFlux π k a b c d e g rho) Edge.rev
            (canonicalPsi k a b c d e g rho) u v := by
  have hA : canonicalObsActivity π k a b c d e g rho ≠ 0 :=
    (canonicalObsActivity_pos hk ha hb hc hd he hg hrho π hπ).ne'
  unfold canonicalRObs semiMarkovRateObs
  rw [meanJumpTime_canonicalEdgeWeight hk ha hb hc hd he hg hrho π hπ hstat hπsum]
  unfold edgeKLIntegral
  simp_rw [revKernel_canonicalEdgeWeight_eq_flux (π := π) (k := k) (a := a) (b := b)
    (c := c) (d := d) (e := e) (g := g) (rho := rho) hA]
  unfold canonicalEdgeWeight
  have hinv : (1 / canonicalObsActivity π k a b c d e g rho)⁻¹
      = canonicalObsActivity π k a b c d e g rho := by field_simp [hA]
  rw [hinv, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro u _
  field_simp [hA]

end BlindL3
