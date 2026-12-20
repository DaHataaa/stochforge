module

public import LeanL2.ObservedLimit

/-!
# L3 point 3: analytic bounds for the phase-type block `D={3,4}`

This file provides uniform bounds for the explicit matrix exponential of the
2x2 sub-generator `Q_D` and the resulting phase-type kernels used in the
high-visibility limit `rho -> 0`.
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

lemma one_sub_exp_le_mul_exp {x : ℝ} (hx : 0 ≤ x) :
    Real.exp x - 1 ≤ x * Real.exp x := by
  have h := Real.one_sub_le_exp_neg x
  have hexp : 0 < Real.exp x := Real.exp_pos x
  have h' : (1 - x) * Real.exp x ≤ Real.exp (-x) * Real.exp x :=
    mul_le_mul_of_nonneg_right h hexp.le
  have hneg : Real.exp (-x) * Real.exp x = 1 := by
    rw [← Real.exp_add]
    have : -x + x = 0 := by ring
    rw [this, Real.exp_zero]
  nlinarith

lemma exp_sub_exp_le_mul_exp {b a t : ℝ} (hba : b ≤ a) (ht : 0 ≤ t) :
    Real.exp (a * t) - Real.exp (b * t) ≤ (a - b) * t * Real.exp (a * t) := by
  have hx : 0 ≤ (a - b) * t := mul_nonneg (sub_nonneg.mpr hba) ht
  have h := one_sub_exp_le_mul_exp hx
  have hexp : 0 < Real.exp (b * t) := Real.exp_pos _
  have hm := mul_le_mul_of_nonneg_left h hexp.le
  have hL : Real.exp (b * t) * (Real.exp ((a - b) * t) - 1)
      = Real.exp (a * t) - Real.exp (b * t) := by
    rw [mul_sub, mul_one, ← Real.exp_add]
    have harg : b * t + (a - b) * t = a * t := by ring
    rw [harg]
  have hR : Real.exp (b * t) * ((a - b) * t * Real.exp ((a - b) * t))
      = (a - b) * t * Real.exp (a * t) := by
    have hcomm : Real.exp (b * t) * ((a - b) * t * Real.exp ((a - b) * t))
        = (a - b) * t * (Real.exp (b * t) * Real.exp ((a - b) * t)) := by ring
    rw [hcomm, ← Real.exp_add]
    congr 1
    ring
  linarith

lemma canonicalQMat_exp_divided_diff {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) (t : ℝ) :
    NormedSpace.exp (t • canonicalQMat a b c d rho)
      = Real.exp (canonicalLamMinus a b c d rho * t) •
            (1 : Matrix (Fin 2) (Fin 2) ℝ)
        + ((Real.exp (canonicalLamPlus a b c d rho * t)
              - Real.exp (canonicalLamMinus a b c d rho * t))
            / (canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho)) •
            (canonicalQMat a b c d rho
              - canonicalLamMinus a b c d rho • (1 : Matrix (Fin 2) (Fin 2) ℝ)) := by
  rw [canonicalQMat_exp_spectral ha hb hc hd hrho t]
  have hne := canonicalLam_ne ha hb hc hd hrho
  have hΔ : canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho ≠ 0 :=
    sub_ne_zero.mpr hne
  ext i j
  simp only [Matrix.add_apply, Matrix.smul_apply, Matrix.sub_apply, Matrix.one_apply,
    canonicalPPlusMat_eq_of, canonicalPMinusMat_eq_of, canonicalQMat, Matrix.of_apply, smul_eq_mul]
  set eP : ℝ := Real.exp (canonicalLamPlus a b c d rho * t)
  set eM : ℝ := Real.exp (canonicalLamMinus a b c d rho * t)
  field_simp [hΔ]
  split_ifs <;> ring

lemma canonicalLamMinus_ge_neg {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) :
    -(2 * c + a + b + d) ≤ canonicalLamMinus a b c d rho := by
  have hrb : rho * b ≤ b := by nlinarith
  have hrc : rho * c ≤ c := by nlinarith
  have hra : rho * a ≤ a := by nlinarith
  have htr : -(2 * c + a + b + d) ≤ canonicalTrace a b c d rho := by
    unfold canonicalTrace canonicalAlpha canonicalDelta
    linarith
  have hsum := canonicalLam_sum a b c d rho
  have hplus := canonicalLamPlus_neg ha hb hc hd hrho
  linarith

lemma canonicalLamPlus_le_neg {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) :
    canonicalLamPlus a b c d rho ≤ -(c * d) / (2 * c + a + b + d) := by
  set B := 2 * c + a + b + d
  have hBpos : 0 < B := by positivity
  have hdet_eq : canonicalDet a b c d rho
      = c * (rho * a + d) + rho * b * (rho * c + rho * a + d) := by
    unfold canonicalDet canonicalAlpha canonicalDelta
    ring
  have hdet_ge : c * d ≤ canonicalDet a b c d rho := by
    rw [hdet_eq]
    have h1 : 0 ≤ c * (rho * a) := by positivity
    have h2 : 0 ≤ rho * b * (rho * c + rho * a + d) := by positivity
    nlinarith
  have hprod := canonicalLam_prod ha hb hc hd hrho
  have hminus := canonicalLamMinus_ge_neg ha hb hc hd hrho hrho1
  have hplusneg := canonicalLamPlus_neg ha hb hc hd hrho
  have hmul : canonicalLamPlus a b c d rho * canonicalLamMinus a b c d rho
      ≤ canonicalLamPlus a b c d rho * (-(B)) := by
    exact mul_le_mul_of_nonpos_left hminus hplusneg.le
  have hmain : c * d ≤ -(B * canonicalLamPlus a b c d rho) := by
    have h1 : c * d ≤ canonicalLamPlus a b c d rho * canonicalLamMinus a b c d rho := by
      linarith
    have h2 : canonicalLamPlus a b c d rho * (-(B))
        = -(B * canonicalLamPlus a b c d rho) := by ring
    linarith
  have hdiv : (c * d) / B ≤ -canonicalLamPlus a b c d rho := by
    rw [div_le_iff₀ hBpos]
    have h2 : -(B * canonicalLamPlus a b c d rho)
        = -canonicalLamPlus a b c d rho * B := by ring
    linarith
  have hgoal : -(c * d) / (2 * c + a + b + d)
      = -(c * d / B) := by
    rw [neg_div]
  rw [hgoal]
  linarith

lemma canonicalQMat_entry_abs_le {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) (i j : Fin 2) :
    |canonicalQMat a b c d rho i j| ≤ 2 * c + a + b + d := by
  have hrb : rho * b ≤ b := by nlinarith
  have hrc : rho * c ≤ c := by nlinarith
  have hra : rho * a ≤ a := by nlinarith
  have hBpos : 0 < 2 * c + a + b + d := by positivity
  simp only [canonicalQMat, Matrix.of_apply, canonicalQD]
  split_ifs <;> rw [abs_le] <;> constructor <;>
    nlinarith [hrb, hrc, hra, ha, hb, hc, hd, hrho]

lemma canonicalQMat_exp_entry_abs_le {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) {t : ℝ} (ht : 0 ≤ t) (i j : Fin 2) :
    |(NormedSpace.exp (t • canonicalQMat a b c d rho)) i j|
      ≤ (1 + 2 * (2 * c + a + b + d) * t)
          * Real.exp (-(c * d / (2 * c + a + b + d)) * t) := by
  set B := 2 * c + a + b + d
  set mu := c * d / B
  have hBpos : 0 < B := by positivity
  have hmu_pos : 0 < mu := by positivity
  have hplus_le := canonicalLamPlus_le_neg ha hb hc hd hrho hrho1
  have hminus_ge := canonicalLamMinus_ge_neg ha hb hc hd hrho hrho1
  have hplus_neg := canonicalLamPlus_neg ha hb hc hd hrho
  have hminus_neg := canonicalLamMinus_neg ha hb hc hd hrho
  have hdisc := canonicalDisc_pos ha hb hc hd hrho
  have hsqrt_pos : 0 < Real.sqrt (canonicalDisc a b c d rho) := Real.sqrt_pos.mpr hdisc
  have hlam_diff : canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho
      = Real.sqrt (canonicalDisc a b c d rho) := by
    unfold canonicalLamPlus canonicalLamMinus
    ring
  have hDelta_pos : 0 < canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho := by
    rw [hlam_diff]; exact hsqrt_pos
  have hDelta : canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho ≠ 0 :=
    hDelta_pos.ne'
  have hlam_le : canonicalLamMinus a b c d rho ≤ canonicalLamPlus a b c d rho := by
    linarith
  have hexpM_le_P : Real.exp (canonicalLamMinus a b c d rho * t)
      ≤ Real.exp (canonicalLamPlus a b c d rho * t) := by
    apply Real.exp_le_exp.mpr
    exact mul_le_mul_of_nonneg_right hlam_le ht
  have hplus_le_mu : canonicalLamPlus a b c d rho ≤ -mu := by
    have hneg : -(c * d) / (2 * c + a + b + d) = -(c * d / B) := by
      rw [neg_div]
    rw [hneg] at hplus_le
    exact hplus_le
  have hexpP_le : Real.exp (canonicalLamPlus a b c d rho * t) ≤ Real.exp (-mu * t) := by
    apply Real.exp_le_exp.mpr
    exact mul_le_mul_of_nonneg_right hplus_le_mu ht
  have hdiff_le := exp_sub_exp_le_mul_exp hlam_le ht
  have hd_nonneg : 0 ≤ (Real.exp (canonicalLamPlus a b c d rho * t)
      - Real.exp (canonicalLamMinus a b c d rho * t))
      / (canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho) := by
    apply div_nonneg _ hDelta_pos.le
    linarith
  have hd_le : (Real.exp (canonicalLamPlus a b c d rho * t)
      - Real.exp (canonicalLamMinus a b c d rho * t))
      / (canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho)
      ≤ t * Real.exp (canonicalLamPlus a b c d rho * t) := by
    rw [div_le_iff₀ hDelta_pos]
    nlinarith [hdiff_le]
  rw [canonicalQMat_exp_divided_diff ha hb hc hd hrho t]
  simp only [Matrix.add_apply, Matrix.smul_apply, Matrix.sub_apply, Matrix.one_apply,
    smul_eq_mul]
  set eM := Real.exp (canonicalLamMinus a b c d rho * t)
  set eP := Real.exp (canonicalLamPlus a b c d rho * t)
  set hdd := (Real.exp (canonicalLamPlus a b c d rho * t)
      - Real.exp (canonicalLamMinus a b c d rho * t))
      / (canonicalLamPlus a b c d rho - canonicalLamMinus a b c d rho)
  have hdd_nonneg : 0 ≤ hdd := hd_nonneg
  have hdd_le : hdd ≤ t * eP := hd_le
  have heMpos : 0 < eM := Real.exp_pos _
  have hePpos : 0 < eP := Real.exp_pos _
  have hite_abs : |(if i = j then (1 : ℝ) else 0)| ≤ 1 := by
    split_ifs <;> simp
  have hQ_abs := canonicalQMat_entry_abs_le ha hb hc hd hrho hrho1 i j
  have hlam_abs : |canonicalLamMinus a b c d rho| ≤ B := by
    rw [abs_of_neg hminus_neg]
    linarith
  have hinner_abs : |canonicalQMat a b c d rho i j
      - canonicalLamMinus a b c d rho * (if i = j then (1 : ℝ) else 0)| ≤ 2 * B := by
    calc
      |canonicalQMat a b c d rho i j
          - canonicalLamMinus a b c d rho * (if i = j then (1 : ℝ) else 0)|
          ≤ |canonicalQMat a b c d rho i j|
            + |canonicalLamMinus a b c d rho * (if i = j then (1 : ℝ) else 0)| :=
              abs_sub _ _
      _ = |canonicalQMat a b c d rho i j|
            + |canonicalLamMinus a b c d rho| * |(if i = j then (1 : ℝ) else 0)| := by
              rw [abs_mul]
      _ ≤ B + B * 1 := by
              apply add_le_add hQ_abs
              exact mul_le_mul hlam_abs hite_abs (abs_nonneg _) hBpos.le
      _ = 2 * B := by ring
  have h1 : |eM * (if i = j then (1 : ℝ) else 0) + hdd *
      (canonicalQMat a b c d rho i j
        - canonicalLamMinus a b c d rho * (if i = j then (1 : ℝ) else 0))|
      ≤ eP + (t * eP) * (2 * B) := by
    calc
      |eM * (if i = j then (1 : ℝ) else 0) + hdd *
          (canonicalQMat a b c d rho i j
            - canonicalLamMinus a b c d rho * (if i = j then (1 : ℝ) else 0))|
          ≤ |eM * (if i = j then (1 : ℝ) else 0)|
            + |hdd * (canonicalQMat a b c d rho i j
              - canonicalLamMinus a b c d rho * (if i = j then (1 : ℝ) else 0))| :=
              abs_add_le _ _
      _ = eM * |(if i = j then (1 : ℝ) else 0)|
            + |hdd| * |canonicalQMat a b c d rho i j
              - canonicalLamMinus a b c d rho * (if i = j then (1 : ℝ) else 0)| := by
              rw [abs_mul, abs_mul, abs_of_pos heMpos]
      _ = eM * |(if i = j then (1 : ℝ) else 0)|
            + hdd * |canonicalQMat a b c d rho i j
              - canonicalLamMinus a b c d rho * (if i = j then (1 : ℝ) else 0)| := by
              rw [abs_of_nonneg hdd_nonneg]
      _ ≤ eP * 1 + (t * eP) * (2 * B) := by
              apply add_le_add
              · exact mul_le_mul hexpM_le_P hite_abs (abs_nonneg _) hePpos.le
              · exact mul_le_mul hdd_le hinner_abs (abs_nonneg _) (by positivity)
      _ = eP + (t * eP) * (2 * B) := by ring
  have hmono : eP ≤ Real.exp (-mu * t) := hexpP_le
  have hfactor_nonneg : 0 ≤ 1 + 2 * B * t := by positivity
  calc
    |eM * (if i = j then (1 : ℝ) else 0) + hdd *
        (canonicalQMat a b c d rho i j
          - canonicalLamMinus a b c d rho * (if i = j then (1 : ℝ) else 0))|
        ≤ eP + (t * eP) * (2 * B) := h1
    _ = (1 + 2 * B * t) * eP := by ring
    _ ≤ (1 + 2 * B * t) * Real.exp (-mu * t) :=
        mul_le_mul_of_nonneg_left hmono (by positivity)

lemma matrix_pow_entry_nonneg {A : Matrix (Fin 2) (Fin 2) ℝ}
    (hA : ∀ i j, 0 ≤ A i j) : ∀ (n : ℕ) (i j : Fin 2), 0 ≤ (A ^ n) i j
  | 0, i, j => by
      simp only [pow_zero, Matrix.one_apply]
      split_ifs <;> norm_num
  | n + 1, i, j => by
      rw [pow_succ, Matrix.mul_apply]
      exact Finset.sum_nonneg fun k _ =>
        mul_nonneg (matrix_pow_entry_nonneg hA n i k) (hA k j)

lemma matrix_pow_entry_le {A : Matrix (Fin 2) (Fin 2) ℝ} {M : ℝ}
    (hA0 : ∀ i j, 0 ≤ A i j) (hAM : ∀ i j, A i j ≤ M) (hM : 0 ≤ M) :
    ∀ (n : ℕ) (i j : Fin 2), (A ^ n) i j ≤ (2 * M) ^ n
  | 0, i, j => by
      rw [pow_zero, Matrix.one_apply]
      split_ifs <;> norm_num
  | n + 1, i, j => by
      rw [pow_succ, Matrix.mul_apply, Fin.sum_univ_two]
      have hpow_nn : 0 ≤ (2 * M) ^ n := pow_nonneg (by positivity) n
      have h1 : (A ^ n) i 0 * A 0 j ≤ (2 * M) ^ n * M :=
        mul_le_mul (matrix_pow_entry_le hA0 hAM hM n i 0) (hAM 0 j) (hA0 0 j) hpow_nn
      have h2 : (A ^ n) i 1 * A 1 j ≤ (2 * M) ^ n * M :=
        mul_le_mul (matrix_pow_entry_le hA0 hAM hM n i 1) (hAM 1 j) (hA0 1 j) hpow_nn
      calc
        (A ^ n) i 0 * A 0 j + (A ^ n) i 1 * A 1 j
            ≤ (2 * M) ^ n * M + (2 * M) ^ n * M := add_le_add h1 h2
        _ = (2 * M) ^ (n + 1) := by rw [pow_succ]; ring

lemma smul_matrix_pow (s : ℝ) (A : Matrix (Fin 2) (Fin 2) ℝ) (n : ℕ) :
    (s • A) ^ n = s ^ n • A ^ n := by
  induction n with
  | zero => simp
  | succ n ih =>
      rw [pow_succ, ih, pow_succ, Matrix.smul_mul, Matrix.mul_smul, smul_smul, pow_succ]

lemma matrix_exp_entry_hasSum {A : Matrix (Fin 2) (Fin 2) ℝ} {M : ℝ}
    (hA0 : ∀ i j, 0 ≤ A i j) (hAM : ∀ i j, A i j ≤ M) (hM : 0 ≤ M)
    {s : ℝ} (hs : 0 ≤ s) (i j : Fin 2) :
    HasSum (fun n : ℕ => (((n.factorial : ℝ)⁻¹) • (s • A) ^ n) i j)
      ((NormedSpace.exp (s • A)) i j) := by
  let g : ℕ → Matrix (Fin 2) (Fin 2) ℝ := fun n => ((n.factorial : ℝ)⁻¹) • (s • A) ^ n
  have hterm : ∀ n : ℕ, ∀ i j : Fin 2, g n i j
      = (n.factorial : ℝ)⁻¹ * (s ^ n * (A ^ n) i j) := by
    intro n i j
    simp only [g, Matrix.smul_apply, smul_matrix_pow, Matrix.smul_apply, smul_eq_mul]
  have hsummable_entry : ∀ i j : Fin 2, Summable (fun n : ℕ => g n i j) := by
    intro i' j'
    have hbound : ∀ n : ℕ, g n i' j' ≤ (2 * M * s) ^ n / (n.factorial : ℝ) := by
      intro n
      rw [hterm n i' j', div_eq_mul_inv, mul_comm]
      apply mul_le_mul_of_nonneg_right _ (by positivity : (0 : ℝ) ≤ (n.factorial : ℝ)⁻¹)
      have hspow : 0 ≤ s ^ n := pow_nonneg hs n
      have hp := matrix_pow_entry_le hA0 hAM hM n i' j'
      have hle := mul_le_mul_of_nonneg_left hp hspow
      calc
        s ^ n * (A ^ n) i' j' ≤ s ^ n * (2 * M) ^ n := hle
        _ = (s * (2 * M)) ^ n := by rw [← mul_pow]
        _ = (2 * M * s) ^ n := by ring_nf
    have hnonneg : ∀ n : ℕ, 0 ≤ g n i' j' := by
      intro n
      rw [hterm n i' j']
      have hspow : 0 ≤ s ^ n := pow_nonneg hs n
      have hp := matrix_pow_entry_nonneg hA0 n i' j'
      positivity
    exact Summable.of_nonneg_of_le hnonneg hbound (Real.summable_pow_div_factorial (2 * M * s))
  have hsummable : Summable g := Matrix.summable_iff.mpr hsummable_entry
  have htsum : (NormedSpace.exp (s • A)) i j = ∑' n, g n i j := by
    have hexp := congrFun (NormedSpace.exp_eq_tsum ℝ) (s • A)
    rw [hexp, Matrix.tsum_apply hsummable i j]
  rw [htsum]
  exact (hsummable_entry i j).hasSum

lemma matrix_exp_entry_nonneg {A : Matrix (Fin 2) (Fin 2) ℝ} {M : ℝ}
    (hA0 : ∀ i j, 0 ≤ A i j) (hAM : ∀ i j, A i j ≤ M) (hM : 0 ≤ M)
    {s : ℝ} (hs : 0 ≤ s) (i j : Fin 2) :
    0 ≤ (NormedSpace.exp (s • A)) i j := by
  have hHS := matrix_exp_entry_hasSum hA0 hAM hM hs i j
  have hterm : ∀ n : ℕ, 0 ≤ (((n.factorial : ℝ)⁻¹) • (s • A) ^ n) i j := by
    intro n
    rw [Matrix.smul_apply, smul_matrix_pow, Matrix.smul_apply, smul_eq_mul]
    have hspow : 0 ≤ s ^ n := pow_nonneg hs n
    have hp := matrix_pow_entry_nonneg hA0 n i j
    exact mul_nonneg (inv_nonneg.mpr (Nat.cast_nonneg _)) (mul_nonneg hspow hp)
  exact HasSum.nonneg hterm hHS

lemma matrix_exp_diag_ge_one {A : Matrix (Fin 2) (Fin 2) ℝ} {M : ℝ}
    (hA0 : ∀ i j, 0 ≤ A i j) (hAM : ∀ i j, A i j ≤ M) (hM : 0 ≤ M)
    {s : ℝ} (hs : 0 ≤ s) :
    1 ≤ (NormedSpace.exp (s • A)) 1 1 := by
  have hHS := matrix_exp_entry_hasSum hA0 hAM hM hs 1 1
  have hterm : ∀ n : ℕ, 0 ≤ (((n.factorial : ℝ)⁻¹) • (s • A) ^ n) 1 1 := by
    intro n
    rw [Matrix.smul_apply, smul_matrix_pow, Matrix.smul_apply, smul_eq_mul]
    have hspow : 0 ≤ s ^ n := pow_nonneg hs n
    have hp := matrix_pow_entry_nonneg hA0 n 1 1
    exact mul_nonneg (inv_nonneg.mpr (Nat.cast_nonneg _)) (mul_nonneg hspow hp)
  have hle := hHS.summable.le_tsum 0 (fun n hn => hterm n)
  have h0 : ((((0 : ℕ).factorial : ℝ)⁻¹) • (s • A) ^ 0) 1 1 = 1 := by
    simp [Matrix.one_apply]
  rw [h0, hHS.tsum_eq] at hle
  exact hle

lemma matrix_exp_smul_one {c : ℝ} :
    NormedSpace.exp (c • (1 : Matrix (Fin 2) (Fin 2) ℝ))
      = Real.exp c • (1 : Matrix (Fin 2) (Fin 2) ℝ) := by
  have hdiag : c • (1 : Matrix (Fin 2) (Fin 2) ℝ)
      = Matrix.diagonal (fun _ : Fin 2 => c) := by
    ext i j
    simp [Matrix.diagonal_apply, Matrix.one_apply, Matrix.smul_apply]
  rw [hdiag, Matrix.exp_diagonal, Pi.exp_def]
  ext i j
  simp only [Matrix.diagonal_apply, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul]
  split_ifs
  · rw [← Real.exp_eq_exp_ℝ]
    ring
  · simp

lemma canonicalQMat_add_shift_nonneg {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) (i j : Fin 2) :
    0 ≤ (canonicalQMat a b c d rho
      + (2 * c + a + b + d) • (1 : Matrix (Fin 2) (Fin 2) ℝ)) i j := by
  have hrb : rho * b ≤ b := by nlinarith
  have hrc : rho * c ≤ c := by nlinarith
  have hra : rho * a ≤ a := by nlinarith
  fin_cases i <;> fin_cases j <;>
    simp [canonicalQMat, canonicalQD, Matrix.one_apply] <;>
    nlinarith [hrb, hrc, hra, ha, hb, hc, hd, hrho]

lemma canonicalQMat_exp_diag_ge {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) {t : ℝ} (ht : 0 ≤ t) :
    Real.exp (-(2 * c + a + b + d) * t)
      ≤ (NormedSpace.exp (t • canonicalQMat a b c d rho)) 1 1 := by
  set B := 2 * c + a + b + d
  have hBpos : 0 < B := by positivity
  let A : Matrix (Fin 2) (Fin 2) ℝ := canonicalQMat a b c d rho + B • 1
  have hrb : rho * b ≤ b := by nlinarith
  have hrc : rho * c ≤ c := by nlinarith
  have hra : rho * a ≤ a := by nlinarith
  have hA_nonneg : ∀ i j, 0 ≤ A i j := by
    intro i j
    exact canonicalQMat_add_shift_nonneg ha hb hc hd hrho hrho1 i j
  have hA_le : ∀ i j, A i j ≤ B := by
    intro i j
    fin_cases i <;> fin_cases j <;>
      simp [A, canonicalQMat, canonicalQD, Matrix.one_apply] <;>
      nlinarith [hrb, hrc, hra, ha, hb, hc, hd, hrho]
  have hA_diag : 1 ≤ (NormedSpace.exp (t • A)) 1 1 :=
    matrix_exp_diag_ge_one hA_nonneg hA_le hBpos.le ht
  have hsplit : t • canonicalQMat a b c d rho
      = t • A + (-(B * t)) • (1 : Matrix (Fin 2) (Fin 2) ℝ) := by
    simp only [A, smul_add, smul_smul]
    rw [add_assoc, ← add_smul]
    have hcoef : t * B + -(B * t) = 0 := by ring
    rw [hcoef, zero_smul, add_zero]
  have hcomm : Commute (t • A) ((-(B * t)) • (1 : Matrix (Fin 2) (Fin 2) ℝ)) := by
    unfold Commute
    calc
      (t • A) * ((-(B * t)) • (1 : Matrix (Fin 2) (Fin 2) ℝ))
          = t • (A * ((-(B * t)) • (1 : Matrix (Fin 2) (Fin 2) ℝ))) :=
              Matrix.smul_mul _ _ _
      _ = t • ((-(B * t)) • (A * (1 : Matrix (Fin 2) (Fin 2) ℝ))) := by
              rw [Matrix.mul_smul]
      _ = t • ((-(B * t)) • A) := by rw [Matrix.mul_one]
      _ = (t * -(B * t)) • A := by rw [smul_smul]
      _ = ((-(B * t)) * t) • A := by rw [mul_comm t]
      _ = (-(B * t)) • (t • A) := by rw [smul_smul]
      _ = (-(B * t)) • ((1 : Matrix (Fin 2) (Fin 2) ℝ) * (t • A)) := by
              rw [Matrix.one_mul]
      _ = ((-(B * t)) • (1 : Matrix (Fin 2) (Fin 2) ℝ)) * (t • A) := by
              rw [Matrix.smul_mul, Matrix.one_mul]
  have hexp_split : NormedSpace.exp (t • canonicalQMat a b c d rho)
      = NormedSpace.exp (t • A)
          * NormedSpace.exp ((-(B * t)) • (1 : Matrix (Fin 2) (Fin 2) ℝ)) := by
    rw [hsplit, Matrix.exp_add_of_commute _ _ hcomm]
  rw [hexp_split, matrix_exp_smul_one]
  have hMs : NormedSpace.exp (t • A) * (Real.exp (-(B * t)) • (1 : Matrix (Fin 2) (Fin 2) ℝ))
      = Real.exp (-(B * t)) • NormedSpace.exp (t • A) := by
    rw [Matrix.mul_smul, Matrix.mul_one]
  rw [hMs, Matrix.smul_apply, smul_eq_mul]
  have hexp_pos : 0 < Real.exp (-(B * t)) := Real.exp_pos _
  have := mul_le_mul_of_nonneg_left hA_diag hexp_pos.le
  simpa using this

lemma commute_smul_one (t c : ℝ) (A : Matrix (Fin 2) (Fin 2) ℝ) :
    Commute (t • A) (c • (1 : Matrix (Fin 2) (Fin 2) ℝ)) := by
  unfold Commute
  calc
    (t • A) * (c • (1 : Matrix (Fin 2) (Fin 2) ℝ))
        = t • (A * (c • (1 : Matrix (Fin 2) (Fin 2) ℝ))) := Matrix.smul_mul _ _ _
    _ = t • (c • (A * (1 : Matrix (Fin 2) (Fin 2) ℝ))) := by rw [Matrix.mul_smul]
    _ = t • (c • A) := by rw [Matrix.mul_one]
    _ = (t * c) • A := by rw [smul_smul]
    _ = (c * t) • A := by rw [mul_comm t]
    _ = c • (t • A) := by rw [smul_smul]
    _ = c • ((1 : Matrix (Fin 2) (Fin 2) ℝ) * (t • A)) := by rw [Matrix.one_mul]
    _ = (c • (1 : Matrix (Fin 2) (Fin 2) ℝ)) * (t • A) := by
        rw [Matrix.smul_mul, Matrix.one_mul]

lemma canonicalQMat_exp_shift {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) (t : ℝ) :
    NormedSpace.exp (t • canonicalQMat a b c d rho)
      = Real.exp (-((2 * c + a + b + d) * t)) •
          NormedSpace.exp (t • (canonicalQMat a b c d rho
            + (2 * c + a + b + d) • (1 : Matrix (Fin 2) (Fin 2) ℝ))) := by
  set B := 2 * c + a + b + d
  let A : Matrix (Fin 2) (Fin 2) ℝ := canonicalQMat a b c d rho + B • 1
  have hsplit : t • canonicalQMat a b c d rho
      = t • A + (-(B * t)) • (1 : Matrix (Fin 2) (Fin 2) ℝ) := by
    simp only [A, smul_add, smul_smul]
    rw [add_assoc, ← add_smul]
    have hcoef : t * B + -(B * t) = 0 := by ring
    rw [hcoef, zero_smul, add_zero]
  have hcomm : Commute (t • A) ((-(B * t)) • (1 : Matrix (Fin 2) (Fin 2) ℝ)) :=
    commute_smul_one t (-(B * t)) A
  rw [hsplit, Matrix.exp_add_of_commute _ _ hcomm, matrix_exp_smul_one]
  have hMs : NormedSpace.exp (t • A) * (Real.exp (-(B * t)) • (1 : Matrix (Fin 2) (Fin 2) ℝ))
      = Real.exp (-(B * t)) • NormedSpace.exp (t • A) := by
    rw [Matrix.mul_smul, Matrix.mul_one]
  rw [hMs]

lemma canonicalQMat_shift_entry_nonneg {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) (i j : Fin 2) :
    0 ≤ (canonicalQMat a b c d rho
      + (2 * c + a + b + d) • (1 : Matrix (Fin 2) (Fin 2) ℝ)) i j :=
  canonicalQMat_add_shift_nonneg ha hb hc hd hrho hrho1 i j

lemma canonicalQMat_shift_entry_le {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) (i j : Fin 2) :
    (canonicalQMat a b c d rho
      + (2 * c + a + b + d) • (1 : Matrix (Fin 2) (Fin 2) ℝ)) i j
      ≤ 2 * c + a + b + d := by
  have hrb : rho * b ≤ b := by nlinarith
  have hrc : rho * c ≤ c := by nlinarith
  have hra : rho * a ≤ a := by nlinarith
  fin_cases i <;> fin_cases j <;>
    simp [canonicalQMat, canonicalQD, Matrix.one_apply] <;>
    nlinarith [hrb, hrc, hra, ha, hb, hc, hd, hrho]

lemma canonicalQMat_exp_entry_nonneg {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) {t : ℝ} (ht : 0 ≤ t) (i j : Fin 2) :
    0 ≤ (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j := by
  set B := 2 * c + a + b + d
  have hBpos : 0 < B := by positivity
  rw [canonicalQMat_exp_shift ha hb hc hd hrho hrho1 t]
  simp only [Matrix.smul_apply, smul_eq_mul]
  apply mul_nonneg (Real.exp_pos _).le
  have hA0 : ∀ i j, 0 ≤ (canonicalQMat a b c d rho + B • (1 : Matrix (Fin 2) (Fin 2) ℝ)) i j :=
    canonicalQMat_shift_entry_nonneg ha hb hc hd hrho hrho1
  have hAle : ∀ i j, (canonicalQMat a b c d rho + B • (1 : Matrix (Fin 2) (Fin 2) ℝ)) i j ≤ B :=
    canonicalQMat_shift_entry_le ha hb hc hd hrho hrho1
  exact matrix_exp_entry_nonneg hA0 hAle hBpos.le ht i j

lemma bilinear_sum_le {E : Fin 2 → Fin 2 → ℝ} {v r : Fin 2 → ℝ} {U : ℝ}
    (hv : ∀ i, 0 ≤ v i) (hr : ∀ j, 0 ≤ r j) (hE : ∀ i j, E i j ≤ U) :
    ∑ i : Fin 2, ∑ j : Fin 2, v i * E i j * r j
      ≤ U * (∑ i : Fin 2, v i) * (∑ j : Fin 2, r j) := by
  have hinner : ∀ i : Fin 2, ∑ j : Fin 2, v i * E i j * r j
      ≤ U * v i * (∑ j : Fin 2, r j) := by
    intro i
    calc
      ∑ j : Fin 2, v i * E i j * r j
          ≤ ∑ j : Fin 2, U * v i * r j := by
              apply Finset.sum_le_sum
              intro j _
              have h1 : v i * E i j ≤ v i * U :=
                mul_le_mul_of_nonneg_left (hE i j) (hv i)
              have h2 : v i * E i j * r j ≤ v i * U * r j :=
                mul_le_mul_of_nonneg_right h1 (hr j)
              linarith
      _ = U * v i * (∑ j : Fin 2, r j) := by rw [Finset.mul_sum]
  calc
    ∑ i : Fin 2, ∑ j : Fin 2, v i * E i j * r j
        ≤ ∑ i : Fin 2, U * v i * (∑ j : Fin 2, r j) := Finset.sum_le_sum fun i _ => hinner i
    _ = U * (∑ i : Fin 2, v i) * (∑ j : Fin 2, r j) := by
          rw [← Finset.sum_mul, ← Finset.mul_sum]

lemma bilinear_ge_term {E : Fin 2 → Fin 2 → ℝ} {v r : Fin 2 → ℝ} {L : ℝ}
    (hL : 0 ≤ L) (hv : ∀ i, 0 ≤ v i) (hr : ∀ j, 0 ≤ r j)
    (hEnn : ∀ i j, 0 ≤ E i j) (i0 j0 : Fin 2) (hE0 : L ≤ E i0 j0) :
    v i0 * L * r j0 ≤ ∑ i : Fin 2, ∑ j : Fin 2, v i * E i j * r j := by
  have hterm_nonneg : ∀ i j : Fin 2, 0 ≤ v i * E i j * r j := by
    intro i j
    exact mul_nonneg (mul_nonneg (hv i) (hEnn i j)) (hr j)
  have hinner : v i0 * L * r j0 ≤ ∑ j : Fin 2, v i0 * E i0 j * r j := by
    have h1 : v i0 * L ≤ v i0 * E i0 j0 := mul_le_mul_of_nonneg_left hE0 (hv i0)
    have h2 : v i0 * L * r j0 ≤ v i0 * E i0 j0 * r j0 :=
      mul_le_mul_of_nonneg_right h1 (hr j0)
    have hsingle := Finset.single_le_sum (s := Finset.univ)
      (f := fun j : Fin 2 => v i0 * E i0 j * r j)
      (fun j _ => hterm_nonneg i0 j) (Finset.mem_univ j0)
    exact le_trans h2 (by simpa using hsingle)
  have hsingle_i := Finset.single_le_sum (s := Finset.univ)
    (f := fun i : Fin 2 => ∑ j : Fin 2, v i * E i j * r j)
    (fun i _ => Finset.sum_nonneg fun j _ => hterm_nonneg i j) (Finset.mem_univ i0)
  exact le_trans hinner (by simpa using hsingle_i)

lemma canonicalPhaseKernel_smul_right {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (c0 : ℝ) (v r : Fin 2 → ℝ) (t : ℝ) :
    canonicalPhaseKernel a b c d rho v (fun i => c0 * r i) t
      = c0 * canonicalPhaseKernel a b c d rho v r t := by
  rw [← canonicalQMat_exp_bilinear ha hb hc hd hrho v (fun i => c0 * r i) t,
    ← canonicalQMat_exp_bilinear ha hb hc hd hrho v r t]
  calc
    ∑ i : Fin 2, ∑ j : Fin 2,
        v i * (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j * (c0 * r j)
        = ∑ i : Fin 2, ∑ j : Fin 2,
            c0 * (v i * (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j * r j) := by
            apply Finset.sum_congr rfl
            intro i _
            apply Finset.sum_congr rfl
            intro j _
            ring
    _ = c0 * ∑ i : Fin 2, ∑ j : Fin 2,
            v i * (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j * r j := by
            rw [Finset.mul_sum]
            apply Finset.sum_congr rfl
            intro i _
            rw [Finset.mul_sum]

lemma canonicalKernelBA_eq {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) (t : ℝ) :
    canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b rho) t
      = rho * canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t := by
  have hexp : canonicalExitA a b rho = fun i => rho * canonicalExitA a b 1 i := by
    funext i
    fin_cases i <;> simp [canonicalExitA]
  rw [hexp]
  exact canonicalPhaseKernel_smul_right ha hb hc hd hrho rho canonicalEntryB (canonicalExitA a b 1) t

lemma canonicalPsi_AD_DB_eq {k a b c d e g rho : ℝ} (t : ℝ) :
    canonicalPsi k a b c d e g rho Edge.AD Edge.DB t
      = canonicalKernelDB a b c d rho t := by
  simp [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi, canonicalPhiD, canonicalKernelDB]

lemma canonicalPsi_BD_DA_eq {k a b c d e g rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho) (t : ℝ) :
    canonicalPsi k a b c d e g rho Edge.BD Edge.DA t
      = rho * canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t := by
  have hpsi : canonicalPsi k a b c d e g rho Edge.BD Edge.DA t
      = canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b rho) t := by
    simp [canonicalPsi, Edge.curr, Edge.prev, canonicalPhi, canonicalPhiD]
  rw [hpsi]
  exact canonicalKernelBA_eq ha hb hc hd hrho t

lemma canonicalKernelDB_bounds {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) {t : ℝ} (ht : 0 ≤ t) :
    (a / (a + b)) * d * Real.exp (-(2 * c + a + b + d) * t)
        ≤ canonicalKernelDB a b c d rho t ∧
      canonicalKernelDB a b c d rho t
        ≤ d * ((1 + 2 * (2 * c + a + b + d) * t)
            * Real.exp (-(c * d / (2 * c + a + b + d)) * t)) := by
  set B := 2 * c + a + b + d
  set mu := c * d / B
  have hBpos : 0 < B := by positivity
  have hmu_pos : 0 < mu := by positivity
  have hE_nn : ∀ i j : Fin 2,
      0 ≤ (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j :=
    canonicalQMat_exp_entry_nonneg ha hb hc hd hrho hrho1 ht
  have hE_le : ∀ i j : Fin 2,
      (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j
        ≤ (1 + 2 * B * t) * Real.exp (-mu * t) := by
    intro i j
    have habs := canonicalQMat_exp_entry_abs_le ha hb hc hd hrho hrho1 ht i j
    have hle_abs : (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j
        ≤ |(NormedSpace.exp (t • canonicalQMat a b c d rho)) i j| := le_abs_self _
    exact le_trans hle_abs habs
  have hE11_ge : Real.exp (-B * t)
      ≤ (NormedSpace.exp (t • canonicalQMat a b c d rho)) 1 1 :=
    canonicalQMat_exp_diag_ge ha hb hc hd hrho hrho1 ht
  have hbilin := canonicalQMat_exp_bilinear ha hb hc hd hrho
    (canonicalEntryA a b) (canonicalExitB d) t
  have hv_nn : ∀ i : Fin 2, 0 ≤ canonicalEntryA a b i := canonicalEntryA_nonneg ha hb
  have hr_nn : ∀ j : Fin 2, 0 ≤ canonicalExitB d j := canonicalExitB_nonneg hd
  have hv_sum : ∑ i : Fin 2, canonicalEntryA a b i = 1 := by
    simpa [Fin.sum_univ_two] using canonicalEntryA_sum (a := a) (b := b) (by positivity)
  have hr_sum : ∑ j : Fin 2, canonicalExitB d j = d := by
    simp [Fin.sum_univ_two, canonicalExitB]
  constructor
  · unfold canonicalKernelDB
    rw [← hbilin]
    have hterm := bilinear_ge_term (E := fun i j =>
        (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j)
      (v := canonicalEntryA a b) (r := canonicalExitB d)
      (Real.exp_pos _).le hv_nn hr_nn hE_nn 1 1 hE11_ge
    have hcoeff : canonicalEntryA a b 1 * Real.exp (-B * t) * canonicalExitB d 1
        = (a / (a + b)) * d * Real.exp (-B * t) := by
      simp [canonicalEntryA, canonicalExitB]
      ring
    rw [hcoeff] at hterm
    exact hterm
  · unfold canonicalKernelDB
    rw [← hbilin]
    have hle := bilinear_sum_le (E := fun i j =>
        (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j)
      (v := canonicalEntryA a b) (r := canonicalExitB d) hv_nn hr_nn hE_le
    rw [hv_sum, hr_sum] at hle
    have hsimp : (1 + 2 * B * t) * Real.exp (-mu * t) * 1 * d
        = d * ((1 + 2 * B * t) * Real.exp (-mu * t)) := by ring
    linarith

lemma canonicalPhaseKernelBA_bounds {a b c d rho : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) (hrho : 0 < rho)
    (hrho1 : rho ≤ 1) {t : ℝ} (ht : 0 ≤ t) :
    a * Real.exp (-(2 * c + a + b + d) * t)
        ≤ canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t ∧
      canonicalPhaseKernel a b c d rho canonicalEntryB (canonicalExitA a b 1) t
        ≤ (a + b) * ((1 + 2 * (2 * c + a + b + d) * t)
            * Real.exp (-(c * d / (2 * c + a + b + d)) * t)) := by
  set B := 2 * c + a + b + d
  set mu := c * d / B
  have hBpos : 0 < B := by positivity
  have hmu_pos : 0 < mu := by positivity
  have hE_nn : ∀ i j : Fin 2,
      0 ≤ (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j :=
    canonicalQMat_exp_entry_nonneg ha hb hc hd hrho hrho1 ht
  have hE_le : ∀ i j : Fin 2,
      (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j
        ≤ (1 + 2 * B * t) * Real.exp (-mu * t) := by
    intro i j
    have habs := canonicalQMat_exp_entry_abs_le ha hb hc hd hrho hrho1 ht i j
    exact le_trans (le_abs_self _) habs
  have hE11_ge : Real.exp (-B * t)
      ≤ (NormedSpace.exp (t • canonicalQMat a b c d rho)) 1 1 :=
    canonicalQMat_exp_diag_ge ha hb hc hd hrho hrho1 ht
  have hbilin := canonicalQMat_exp_bilinear ha hb hc hd hrho
    canonicalEntryB (canonicalExitA a b 1) t
  have hv_nn : ∀ i : Fin 2, 0 ≤ canonicalEntryB i := fun i => by
    fin_cases i <;> simp [canonicalEntryB]
  have hr_nn : ∀ j : Fin 2, 0 ≤ canonicalExitA a b 1 j := by
    intro j
    fin_cases j <;> simp [canonicalExitA] <;> positivity
  have hv_sum : ∑ i : Fin 2, canonicalEntryB i = 1 := by
    simpa [Fin.sum_univ_two] using canonicalEntryB_sum
  have hr_sum : ∑ j : Fin 2, canonicalExitA a b 1 j = a + b := by
    simp [Fin.sum_univ_two, canonicalExitA]
    ring
  constructor
  · rw [← hbilin]
    have hterm := bilinear_ge_term (E := fun i j =>
        (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j)
      (v := canonicalEntryB) (r := canonicalExitA a b 1)
      (Real.exp_pos _).le hv_nn hr_nn hE_nn 1 1 hE11_ge
    have hcoeff : canonicalEntryB 1 * Real.exp (-B * t) * canonicalExitA a b 1 1
        = a * Real.exp (-B * t) := by
      simp [canonicalEntryB, canonicalExitA]
      ring
    rw [hcoeff] at hterm
    exact hterm
  · rw [← hbilin]
    have hle := bilinear_sum_le (E := fun i j =>
        (NormedSpace.exp (t • canonicalQMat a b c d rho)) i j)
      (v := canonicalEntryB) (r := canonicalExitA a b 1) hv_nn hr_nn hE_le
    rw [hv_sum, hr_sum] at hle
    have hsimp : (1 + 2 * B * t) * Real.exp (-mu * t) * 1 * (a + b)
        = (a + b) * ((1 + 2 * B * t) * Real.exp (-mu * t)) := by ring
    linarith

lemma abs_log_le_of_bounds {x c A B mu t : ℝ}
    (hc : 0 < c) (hA : 0 < A) (hB : 0 ≤ B) (hmu : 0 ≤ mu) (ht : 0 ≤ t)
    (hlo : c * Real.exp (-B * t) ≤ x)
    (hhi : x ≤ A * ((1 + 2 * B * t) * Real.exp (-mu * t))) :
    |Real.log x| ≤ (max (|Real.log A| + 2 * B) (|Real.log c| + B)) * (1 + t) := by
  have hxpos : 0 < x := lt_of_lt_of_le (mul_pos hc (Real.exp_pos _)) hlo
  set C := max (|Real.log A| + 2 * B) (|Real.log c| + B)
  have hC_left : |Real.log A| + 2 * B ≤ C := le_max_left _ _
  have hC_right : |Real.log c| + B ≤ C := le_max_right _ _
  have hC_nonneg : 0 ≤ C := le_trans (by positivity) hC_left
  have hC_ge_2B : 2 * B ≤ C := by
    have := abs_nonneg (Real.log A)
    linarith
  have hC_ge_B : B ≤ C := by
    have := abs_nonneg (Real.log c)
    linarith
  have hupper : Real.log x ≤ C * (1 + t) := by
    have hUpos : 0 < A * ((1 + 2 * B * t) * Real.exp (-mu * t)) := by positivity
    have h1 := Real.log_le_log hxpos hhi
    rw [Real.log_mul hA.ne' (mul_pos (by positivity) (Real.exp_pos _)).ne',
      Real.log_mul (by positivity) (Real.exp_pos _).ne', Real.log_exp] at h1
    have hlog1 : Real.log (1 + 2 * B * t) ≤ 2 * B * t := by
      have hpos : 0 < 1 + 2 * B * t := by positivity
      have := Real.log_le_sub_one_of_pos hpos
      linarith
    have hlogA : Real.log A ≤ C := by
      have := le_abs_self (Real.log A)
      linarith [hC_left]
    have hlin : 2 * B * t ≤ C * t := mul_le_mul_of_nonneg_right hC_ge_2B ht
    have hneg : -mu * t ≤ 0 := by nlinarith
    have h1' : Real.log x ≤ Real.log A + Real.log (1 + 2 * B * t) + -mu * t := by
      linarith
    calc
      Real.log x ≤ Real.log A + Real.log (1 + 2 * B * t) + -mu * t := h1'
      _ ≤ C + C * t + 0 := by linarith
      _ = C * (1 + t) := by ring
  have hlower : -(C * (1 + t)) ≤ Real.log x := by
    have hcpos : 0 < c * Real.exp (-B * t) := mul_pos hc (Real.exp_pos _)
    have h1 := Real.log_le_log hcpos hlo
    rw [Real.log_mul hc.ne' (Real.exp_pos _).ne', Real.log_exp] at h1
    have hlogc : -|Real.log c| ≤ Real.log c := neg_abs_le _
    have hBt : B * t ≤ C * t := mul_le_mul_of_nonneg_right hC_ge_B ht
    have hsum : |Real.log c| + B + B * t ≤ C * (1 + t) := by
      have : |Real.log c| + B ≤ C := hC_right
      have hBt' : B * t ≤ C * t := hBt
      nlinarith
    have : -|Real.log c| - B * t ≥ -(C * (1 + t)) := by linarith
    linarith
  exact abs_le.mpr ⟨hlower, hupper⟩

lemma integrableOn_sq_mul_exp_neg {mu : ℝ} (hmu : 0 < mu) :
    IntegrableOn (fun t : ℝ => t ^ 2 * Real.exp (-mu * t)) (Set.Ioi 0) := by
  set M := 2 / (mu * Real.exp 1)
  have hMpos : 0 < M := by positivity
  have hlin : IntegrableOn (fun t : ℝ => t * (Real.exp ((-(mu / 2)) * t) * 1))
      (Set.Ioi 0) :=
    integrableOn_time_mul_exp_mul_const (-(mu / 2)) 1 (by linarith)
  have hmajor : IntegrableOn (fun t : ℝ => M * (t * (Real.exp ((-(mu / 2)) * t) * 1)))
      (Set.Ioi 0) := hlin.const_mul M
  have hcont : Continuous (fun t : ℝ => t ^ 2 * Real.exp (-mu * t)) := by fun_prop
  refine hmajor.mono' hcont.aestronglyMeasurable ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
  have ht0 : 0 ≤ t := le_of_lt ht
  have hX_nonneg : 0 ≤ t * Real.exp (-(mu / 2) * t) :=
    mul_nonneg ht0 (Real.exp_pos _).le
  have hX_le_M : t * Real.exp (-(mu / 2) * t) ≤ M := by
    have h := Real.mul_exp_neg_le_exp_neg_one (mu * t / 2)
    have h2 : t * Real.exp (-(mu / 2) * t)
        = (2 / mu) * ((mu * t / 2) * Real.exp (-(mu * t / 2))) := by
      field_simp [hmu.ne']
    rw [h2]
    have hM : (2 / mu) * Real.exp (-1) = M := by
      unfold M
      rw [Real.exp_neg]
      field_simp [hmu.ne', (Real.exp_pos 1).ne']
    rw [← hM]
    exact mul_le_mul_of_nonneg_left h (by positivity)
  have hsq : t ^ 2 * Real.exp (-mu * t)
      = (t * Real.exp (-(mu / 2) * t)) ^ 2 := by
    rw [mul_pow]
    have hexp : Real.exp (-(mu / 2) * t) ^ 2 = Real.exp (-mu * t) := by
      rw [sq, ← Real.exp_add]
      congr 1
      ring
    rw [hexp]
  have hnorm : ‖t ^ 2 * Real.exp (-mu * t)‖ = t ^ 2 * Real.exp (-mu * t) :=
    Real.norm_of_nonneg (by positivity)
  rw [hnorm, hsq]
  have hmul := mul_le_mul_of_nonneg_left hX_le_M hX_nonneg
  simpa [pow_two, mul_assoc, mul_comm, mul_left_comm] using hmul

end BlindL3
