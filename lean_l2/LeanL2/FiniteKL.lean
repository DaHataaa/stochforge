module

public import Mathlib

/-!
# Finite Kullback-Leibler divergence: Gibbs and deterministic data processing

Self-contained finite-sum development (Mathlib used for real analysis/algebra).
For finite types `α`, `β`, `klDiv p q = ∑ i, p i * log (p i / q i)`.
We prove:

* `gibbs_finset` / `klDiv_nonneg`: Gibbs' inequality for nonnegative `p` and
  strictly positive `q` with equal total mass.
* `push` and `klDiv_push_le`: the data processing inequality for a
  deterministic map `g : α → β`.

These are the finite-information-theoretic core of the observed-path KL bound.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedFintypeInType false
set_option linter.unusedSimpArgs false

@[expose] public section

open scoped BigOperators
open Finset

namespace BlindL2

variable {α β : Type*} [Fintype α] [Fintype β]

/-- Finite Kullback-Leibler divergence (relative entropy) with the convention
`0 * log (0 / q) = 0` coming from Lean's `Real.log 0 = 0`. -/
noncomputable def klDiv (p q : α → ℝ) : ℝ :=
  ∑ i : α, p i * Real.log (p i / q i)

/-- Deterministic pushforward of a mass function along `g : α → β`. -/
noncomputable def push [DecidableEq β] (g : α → β) (p : α → ℝ) (j : β) : ℝ :=
  ∑ i : α, if g i = j then p i else 0

lemma push_apply [DecidableEq β] (g : α → β) (p : α → ℝ) (j : β) :
    push g p j = ∑ i ∈ (Finset.univ.filter (fun i => g i = j)), p i := by
  simp [push, Finset.sum_filter]

lemma push_nonneg [DecidableEq β] (g : α → β) (p : α → ℝ) (hp : ∀ i, 0 ≤ p i) (j : β) :
    0 ≤ push g p j := by
  classical
  rw [push_apply]
  exact Finset.sum_nonneg (fun i _ => hp i)

lemma push_sum [DecidableEq β] (g : α → β) (p : α → ℝ) :
    ∑ j : β, push g p j = ∑ i : α, p i := by
  classical
  rw [show (∑ j : β, push g p j) =
      ∑ j : β, ∑ i ∈ (Finset.univ.filter (fun i => g i = j)), p i by
        apply Finset.sum_congr rfl; intro j _; exact push_apply g p j]
  rw [Finset.sum_fiberwise]

lemma push_pos_of_nonempty [DecidableEq β] (g : α → β) (q : α → ℝ)
    (hq : ∀ i, 0 < q i) (j : β) (hS : (Finset.univ.filter (fun i => g i = j)).Nonempty) :
    0 < push g q j := by
  classical
  rw [push_apply]
  exact Finset.sum_pos (fun k _ => hq k) hS

/-- Gibbs' inequality on an arbitrary finite set: for nonnegative `p`, strictly
positive `q` and equal total mass, `∑ p log (p/q) ≥ 0`. -/
lemma gibbs_finset (S : Finset α) (p q : α → ℝ)
    (hp : ∀ i ∈ S, 0 ≤ p i) (hq : ∀ i ∈ S, 0 < q i)
    (hsum : ∑ i ∈ S, p i = ∑ i ∈ S, q i) :
    0 ≤ ∑ i ∈ S, p i * Real.log (p i / q i) := by
  have hterm : ∀ i ∈ S, p i - q i ≤ p i * Real.log (p i / q i) := by
    intro i hi
    by_cases hp0 : p i = 0
    · have hqpos := hq i hi
      simp [hp0]
      linarith
    · have hp_pos : 0 < p i := lt_of_le_of_ne (hp i hi) (Ne.symm hp0)
      have hq_pos : 0 < q i := hq i hi
      have hlog := Real.log_le_sub_one_of_pos (div_pos hq_pos hp_pos)
      have hratio : p i / q i = (q i / p i)⁻¹ := by
        field_simp [hp0, hq_pos.ne']
      have hqdiv : p i * (q i / p i - 1) = q i - p i := by
        field_simp [hp0, hq_pos.ne']
      have hmul : p i * Real.log (q i / p i) ≤ p i * (q i / p i - 1) :=
        mul_le_mul_of_nonneg_left hlog (le_of_lt hp_pos)
      rw [hqdiv] at hmul
      rw [hratio, Real.log_inv]
      nlinarith
  calc
    0 = ∑ i ∈ S, (p i - q i) := by
      rw [Finset.sum_sub_distrib, hsum, sub_self]
    _ ≤ ∑ i ∈ S, p i * Real.log (p i / q i) := Finset.sum_le_sum hterm

/-- Gibbs' inequality with nonnegative `q`, provided `q i > 0` wherever
`p i ≠ 0` (sparse supports are allowed when `q` has support inside `p`). -/
lemma gibbs_finset_support (S : Finset α) (p q : α → ℝ)
    (hp : ∀ i ∈ S, 0 ≤ p i)
    (hq0 : ∀ i ∈ S, 0 ≤ q i)
    (hqs : ∀ i ∈ S, p i ≠ 0 → 0 < q i)
    (hsum : ∑ i ∈ S, p i = ∑ i ∈ S, q i) :
    0 ≤ ∑ i ∈ S, p i * Real.log (p i / q i) := by
  have hterm : ∀ i ∈ S, p i - q i ≤ p i * Real.log (p i / q i) := by
    intro i hi
    by_cases hp0 : p i = 0
    · have hqi := hq0 i hi
      simp [hp0]
      linarith
    · have hp_pos : 0 < p i := lt_of_le_of_ne (hp i hi) (Ne.symm hp0)
      have hq_pos : 0 < q i := hqs i hi hp0
      have hlog := Real.log_le_sub_one_of_pos (div_pos hq_pos hp_pos)
      have hratio : p i / q i = (q i / p i)⁻¹ := by
        field_simp [hp0, hq_pos.ne']
      have hqdiv : p i * (q i / p i - 1) = q i - p i := by
        field_simp [hp0, hq_pos.ne']
      have hmul : p i * Real.log (q i / p i) ≤ p i * (q i / p i - 1) :=
        mul_le_mul_of_nonneg_left hlog (le_of_lt hp_pos)
      rw [hqdiv] at hmul
      rw [hratio, Real.log_inv]
      nlinarith
  calc
    0 = ∑ i ∈ S, (p i - q i) := by
      rw [Finset.sum_sub_distrib, hsum, sub_self]
    _ ≤ ∑ i ∈ S, p i * Real.log (p i / q i) := Finset.sum_le_sum hterm

/-- Gibbs' inequality for finite distributions of equal total mass. -/
lemma klDiv_nonneg (p q : α → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 < q i)
    (hsum : ∑ i, p i = ∑ i, q i) :
    0 ≤ klDiv p q := by
  simpa [klDiv] using
    gibbs_finset Finset.univ p q (fun i _ => hp i) (fun i _ => hq i) (by simpa using hsum)

/-- Gibbs/KL nonnegativity with sparse support (`q ≥ 0`, positive on support of `p`). -/
lemma klDiv_nonneg_support (p q : α → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq0 : ∀ i, 0 ≤ q i)
    (hqs : ∀ i, p i ≠ 0 → 0 < q i)
    (hsum : ∑ i, p i = ∑ i, q i) :
    0 ≤ klDiv p q := by
  simpa [klDiv] using
    gibbs_finset_support Finset.univ p q (fun i _ => hp i) (fun i _ => hq0 i)
      (fun i _ h => hqs i h) (by simpa using hsum)

/-- Fiberwise logarithmic inequality underlying deterministic data processing. -/
lemma fiber_kl_le [DecidableEq β] (g : α → β) (p q : α → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 < q i) (j : β) :
    push g p j * Real.log (push g p j / push g q j) ≤
      ∑ i ∈ (Finset.univ.filter (fun i => g i = j)), p i * Real.log (p i / q i) := by
  classical
  set S : Finset α := Finset.univ.filter (fun i => g i = j)
  have hP : push g p j = ∑ i ∈ S, p i := push_apply g p j
  have hQ : push g q j = ∑ i ∈ S, q i := push_apply g q j
  rcases S.eq_empty_or_nonempty with hS | hS
  · have hP0 : push g p j = 0 := by simpa [hS] using hP
    have hQ0 : push g q j = 0 := by simpa [hS] using hQ
    simp [hP0, hQ0, hS]
  · have hQpos : 0 < push g q j := by
      rw [hQ]
      exact Finset.sum_pos (fun k _ => hq k) hS
    have hQne : push g q j ≠ 0 := hQpos.ne'
    by_cases hP0 : push g p j = 0
    · have hPsum0 : ∑ i ∈ S, p i = 0 := by rw [← hP]; exact hP0
      have hpzero : ∀ i ∈ S, p i = 0 :=
        (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => hp i)).mp hPsum0
      have hRHS0 : ∑ i ∈ S, p i * Real.log (p i / q i) = 0 := by
        apply Finset.sum_eq_zero
        intro i hi
        simp [hpzero i hi]
      simp [hP0, hRHS0]
    · have hPpos : 0 < push g p j :=
        lt_of_le_of_ne (push_nonneg g p hp j) (Ne.symm hP0)
      have hPne : push g p j ≠ 0 := hPpos.ne'
      -- Conditional distributions on the fiber.
      have hcond_nonneg : ∀ i ∈ S, 0 ≤ p i / push g p j :=
        fun i _ => div_nonneg (hp i) hPpos.le
      have hcond_pos : ∀ i ∈ S, 0 < q i / push g q j :=
        fun i _ => div_pos (hq i) hQpos
      have hcond_sump : ∑ i ∈ S, p i / push g p j = 1 := by
        rw [← Finset.sum_div, ← hP, div_self hPne]
      have hcond_sumq : ∑ i ∈ S, q i / push g q j = 1 := by
        rw [← Finset.sum_div, ← hQ, div_self hQne]
      have hgibbs := gibbs_finset S (fun i => p i / push g p j)
        (fun i => q i / push g q j) hcond_nonneg hcond_pos (by rw [hcond_sump, hcond_sumq])
      -- Rewrite the sum of conditional terms as a nonnegative multiple of the gap.
      have hgap_eq :
          (∑ i ∈ S, p i * Real.log (p i / q i)) -
              push g p j * Real.log (push g p j / push g q j) =
            push g p j * ∑ i ∈ S,
              (p i / push g p j) * Real.log
                ((p i / push g p j) / (q i / push g q j)) := by
        have hsplit : ∀ i ∈ S,
            p i * Real.log (p i / q i) =
              push g p j *
                ((p i / push g p j) * Real.log
                  ((p i / push g p j) / (q i / push g q j))) +
              p i * Real.log (push g p j / push g q j) := by
          intro i hi
          by_cases hpi0 : p i = 0
          · simp [hpi0]
          · have hpi_pos : 0 < p i := lt_of_le_of_ne (hp i) (Ne.symm hpi0)
            have hqi_pos : 0 < q i := hq i
            have hratio_pos : 0 < (p i / push g p j) / (q i / push g q j) :=
              div_pos (div_pos hpi_pos hPpos) (div_pos hqi_pos hQpos)
            have hPQ_pos : 0 < push g p j / push g q j := div_pos hPpos hQpos
            have hmul_eq :
                ((p i / push g p j) / (q i / push g q j)) *
                    (push g p j / push g q j) = p i / q i := by
              field_simp [hPne, hQne, hpi0, hqi_pos.ne']
            have hlog := Real.log_mul hratio_pos.ne' hPQ_pos.ne'
            rw [hmul_eq] at hlog
            -- hlog : log (p_i / q_i) = log (ratio) + log (P / Q)
            have hlog' : Real.log (p i / q i) =
                Real.log ((p i / push g p j) / (q i / push g q j)) +
                  Real.log (push g p j / push g q j) := hlog
            rw [hlog']
            field_simp [hPne, hpi0]
        have hsum_split : ∑ i ∈ S, p i * Real.log (p i / q i) =
            ∑ i ∈ S,
              (push g p j *
                  ((p i / push g p j) * Real.log
                    ((p i / push g p j) / (q i / push g q j))) +
                p i * Real.log (push g p j / push g q j)) :=
          Finset.sum_congr rfl hsplit
        calc
          (∑ i ∈ S, p i * Real.log (p i / q i)) -
              push g p j * Real.log (push g p j / push g q j)
              = (∑ i ∈ S,
                  (push g p j *
                      ((p i / push g p j) * Real.log
                        ((p i / push g p j) / (q i / push g q j))) +
                    p i * Real.log (push g p j / push g q j))) -
                  push g p j * Real.log (push g p j / push g q j) := by
                rw [hsum_split]
          _ = ((∑ i ∈ S, push g p j *
                  ((p i / push g p j) * Real.log
                    ((p i / push g p j) / (q i / push g q j)))) +
                (∑ i ∈ S, p i) * Real.log (push g p j / push g q j)) -
                push g p j * Real.log (push g p j / push g q j) := by
                rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.sum_mul]
          _ = push g p j * (∑ i ∈ S,
                  (p i / push g p j) * Real.log
                    ((p i / push g p j) / (q i / push g q j))) := by
                rw [show (∑ i ∈ S, p i) = push g p j from hP.symm]
                conv_rhs => rw [Finset.mul_sum]
                ring
      have hnonneg_scaled : 0 ≤ push g p j * ∑ i ∈ S,
          (p i / push g p j) * Real.log
            ((p i / push g p j) / (q i / push g q j)) :=
        mul_nonneg (le_of_lt hPpos) hgibbs
      linarith [hgap_eq, hnonneg_scaled]

/-- Deterministic data processing inequality for finite KL divergence. -/
theorem klDiv_push_le [DecidableEq β] (g : α → β) (p q : α → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 < q i)
    (_hsum : ∑ i, p i = ∑ i, q i) :
    klDiv (push g p) (push g q) ≤ klDiv p q := by
  classical
  have hle : ∑ j : β, push g p j * Real.log (push g p j / push g q j) ≤
      ∑ j : β, ∑ i ∈ (Finset.univ.filter (fun i => g i = j)),
        p i * Real.log (p i / q i) :=
    Finset.sum_le_sum (fun j _ => fiber_kl_le g p q hp hq j)
  have hfiber : (∑ j : β, ∑ i ∈ (Finset.univ.filter (fun i => g i = j)),
        p i * Real.log (p i / q i)) = klDiv p q := by
    rw [Finset.sum_fiberwise]
    simp [klDiv]
  simpa [klDiv, hfiber] using hle

/-- Fiberwise logarithmic inequality with sparse support (`q ≥ 0`, positive on
the support of `p`). -/
lemma fiber_kl_le_support [DecidableEq β] (g : α → β) (p q : α → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq0 : ∀ i, 0 ≤ q i)
    (hqs : ∀ i, p i ≠ 0 → 0 < q i) (j : β) :
    push g p j * Real.log (push g p j / push g q j) ≤
      ∑ i ∈ (Finset.univ.filter (fun i => g i = j)), p i * Real.log (p i / q i) := by
  classical
  set S : Finset α := Finset.univ.filter (fun i => g i = j)
  have hP : push g p j = ∑ i ∈ S, p i := push_apply g p j
  have hQ : push g q j = ∑ i ∈ S, q i := push_apply g q j
  rcases S.eq_empty_or_nonempty with hS | hS
  · have hP0 : push g p j = 0 := by simpa [hS] using hP
    have hQ0 : push g q j = 0 := by simpa [hS] using hQ
    simp [hP0, hQ0, hS]
  · by_cases hP0 : push g p j = 0
    · have hPsum0 : ∑ i ∈ S, p i = 0 := by rw [← hP]; exact hP0
      have hpzero : ∀ i ∈ S, p i = 0 :=
        (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => hp i)).mp hPsum0
      have hRHS0 : ∑ i ∈ S, p i * Real.log (p i / q i) = 0 := by
        apply Finset.sum_eq_zero
        intro i hi
        simp [hpzero i hi]
      simp [hP0, hRHS0]
    · have hPpos : 0 < push g p j :=
        lt_of_le_of_ne (push_nonneg g p hp j) (Ne.symm hP0)
      have hPne : push g p j ≠ 0 := hPpos.ne'
      -- Qj > 0 because p is nonzero at some point of the fiber
      have hQpos : 0 < push g q j := by
        have hex : ∃ i ∈ S, 0 < p i := by
          by_contra h
          push_neg at h
          have hsum0 : ∑ i ∈ S, p i = 0 :=
            Finset.sum_eq_zero (fun i hi => le_antisymm (h i hi) (hp i))
          apply hP0
          rw [hP, hsum0]
        obtain ⟨i, hi, hpi⟩ := hex
        rw [hQ]
        exact Finset.sum_pos' (fun k _ => hq0 k) ⟨i, hi, hqs i hpi.ne'⟩
      have hQne : push g q j ≠ 0 := hQpos.ne'
      have hcond_nonneg : ∀ i ∈ S, 0 ≤ p i / push g p j :=
        fun i _ => div_nonneg (hp i) hPpos.le
      have hcond_q_nonneg : ∀ i ∈ S, 0 ≤ q i / push g q j :=
        fun i _ => div_nonneg (hq0 i) hQpos.le
      have hcond_q_pos : ∀ i ∈ S, p i / push g p j ≠ 0 → 0 < q i / push g q j := by
        intro i hi hne
        have hpne : p i ≠ 0 := by
          intro h0; apply hne; simp [h0]
        exact div_pos (hqs i hpne) hQpos
      have hcond_sump : ∑ i ∈ S, p i / push g p j = 1 := by
        rw [← Finset.sum_div, ← hP, div_self hPne]
      have hcond_sumq : ∑ i ∈ S, q i / push g q j = 1 := by
        rw [← Finset.sum_div, ← hQ, div_self hQne]
      have hgibbs := gibbs_finset_support S (fun i => p i / push g p j)
        (fun i => q i / push g q j) hcond_nonneg hcond_q_nonneg hcond_q_pos
        (by rw [hcond_sump, hcond_sumq])
      -- same gap identity as in fiber_kl_le (only positive p_i contribute)
      have hgap_eq :
          (∑ i ∈ S, p i * Real.log (p i / q i)) -
              push g p j * Real.log (push g p j / push g q j) =
            push g p j * ∑ i ∈ S,
              (p i / push g p j) * Real.log
                ((p i / push g p j) / (q i / push g q j)) := by
        have hsplit : ∀ i ∈ S,
            p i * Real.log (p i / q i) =
              push g p j *
                ((p i / push g p j) * Real.log
                  ((p i / push g p j) / (q i / push g q j))) +
              p i * Real.log (push g p j / push g q j) := by
          intro i hi
          by_cases hpi0 : p i = 0
          · simp [hpi0]
          · have hpi_pos : 0 < p i := lt_of_le_of_ne (hp i) (Ne.symm hpi0)
            have hqi_pos : 0 < q i := hqs i hpi0
            have hratio_pos : 0 < (p i / push g p j) / (q i / push g q j) :=
              div_pos (div_pos hpi_pos hPpos) (div_pos hqi_pos hQpos)
            have hPQ_pos : 0 < push g p j / push g q j := div_pos hPpos hQpos
            have hmul_eq :
                ((p i / push g p j) / (q i / push g q j)) *
                    (push g p j / push g q j) = p i / q i := by
              field_simp [hPne, hQne, hpi0, hqi_pos.ne']
            have hlog := Real.log_mul hratio_pos.ne' hPQ_pos.ne'
            rw [hmul_eq] at hlog
            rw [hlog]
            field_simp [hPne, hpi0]
        have hsum_split : ∑ i ∈ S, p i * Real.log (p i / q i) =
            ∑ i ∈ S,
              (push g p j *
                  ((p i / push g p j) * Real.log
                    ((p i / push g p j) / (q i / push g q j))) +
                p i * Real.log (push g p j / push g q j)) :=
          Finset.sum_congr rfl hsplit
        calc
          (∑ i ∈ S, p i * Real.log (p i / q i)) -
              push g p j * Real.log (push g p j / push g q j)
              = (∑ i ∈ S,
                  (push g p j *
                      ((p i / push g p j) * Real.log
                        ((p i / push g p j) / (q i / push g q j))) +
                    p i * Real.log (push g p j / push g q j))) -
                  push g p j * Real.log (push g p j / push g q j) := by
                rw [hsum_split]
          _ = ((∑ i ∈ S, push g p j *
                  ((p i / push g p j) * Real.log
                    ((p i / push g p j) / (q i / push g q j)))) +
                (∑ i ∈ S, p i) * Real.log (push g p j / push g q j)) -
                push g p j * Real.log (push g p j / push g q j) := by
                rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.sum_mul]
          _ = push g p j * (∑ i ∈ S,
                  (p i / push g p j) * Real.log
                    ((p i / push g p j) / (q i / push g q j))) := by
                rw [show (∑ i ∈ S, p i) = push g p j from hP.symm]
                conv_rhs => rw [Finset.mul_sum]
                ring
      have hnonneg_scaled : 0 ≤ push g p j * ∑ i ∈ S,
          (p i / push g p j) * Real.log
            ((p i / push g p j) / (q i / push g q j)) :=
        mul_nonneg (le_of_lt hPpos) hgibbs
      linarith [hgap_eq, hnonneg_scaled]

/-- Deterministic DPI with sparse supports (`q ≥ 0`, positive on support of `p`). -/
theorem klDiv_push_le_support [DecidableEq β] (g : α → β) (p q : α → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq0 : ∀ i, 0 ≤ q i)
    (hqs : ∀ i, p i ≠ 0 → 0 < q i)
    (hsum : ∑ i, p i = ∑ i, q i) :
    klDiv (push g p) (push g q) ≤ klDiv p q := by
  classical
  have hle : ∑ j : β, push g p j * Real.log (push g p j / push g q j) ≤
      ∑ j : β, ∑ i ∈ (Finset.univ.filter (fun i => g i = j)),
        p i * Real.log (p i / q i) :=
    Finset.sum_le_sum (fun j _ => fiber_kl_le_support g p q hp hq0 hqs j)
  have hfiber : (∑ j : β, ∑ i ∈ (Finset.univ.filter (fun i => g i = j)),
        p i * Real.log (p i / q i)) = klDiv p q := by
    rw [Finset.sum_fiberwise]
    simp [klDiv]
  simpa [klDiv, hfiber] using hle

end BlindL2
