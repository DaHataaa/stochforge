module

public import LeanL2.CTMCIntegral

/-!
# L3: exact semi-Markov rate for a fully observed CTMC

For a finite-state CTMC generator `W` with strictly positive stationary `π` and
strictly positive off-diagonal rates, we define the semi-Markov exponential
kernel on directed edges `(a,b) -> (b,c)`:

  `expKernel W b c t = W b c * exp(-q_b * t)`,   `q_b = ∑_{j≠b} W b j`,

the stationary edge weight `edgeStationary π W a b = π_a W_{ab} / A`, and the
semi-Markov relative-entropy rate

  `semiMarkovRateFull π W = A * ∑_{b,a≠b,c≠b} ρ_{a,b}
      ∫_{t>0} ψ_{(a,b),(b,c)}(t)
        log(ψ_{(a,b),(b,c)}(t) / ψ^R_{(a,b),(b,c)}(t)) dt`.

We prove `semiMarkovRateFull_eq_sigma`:
`R_full = sigmaCTMC π W`.  This is the fully observed continuous-time case of
Theorem 1 of the article (exact semi-Markov KL rate), formally verified in
Lean+Mathlib with actual `Real.exp`, `Real.log` and Lebesgue integrals.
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

variable {S : Type*} [Fintype S] [DecidableEq S]

/-- Exit rate from state `i`: sum of off-diagonal rates. -/
def exitRate (W : S → S → ℝ) (i : S) : ℝ :=
  ∑ j ∈ Finset.univ.erase i, W i j

/-- Stationary activity `A = ∑_i π_i q_i`. -/
noncomputable def ctmcActivity (π : S → ℝ) (W : S → S → ℝ) : ℝ :=
  ∑ i : S, π i * exitRate W i

/-- Stationary weight of a directed edge `(a,b)` at jump epochs. -/
noncomputable def edgeStationary (π : S → ℝ) (W : S → S → ℝ) (a b : S) : ℝ :=
  if a = b then 0 else π a * W a b / ctmcActivity π W

/-- Exponential waiting-time / next-jump kernel for a singleton block `b`. -/
noncomputable def expKernel (W : S → S → ℝ) (b c : S) (t : ℝ) : ℝ :=
  W b c * Real.exp (-(exitRate W b) * t)

/-- Fully observed semi-Markov relative-entropy rate. -/
noncomputable def semiMarkovRateFull (π : S → ℝ) (W : S → S → ℝ) : ℝ :=
  ctmcActivity π W *
    ∑ b : S, ∑ a ∈ Finset.univ.erase b, ∑ c ∈ Finset.univ.erase b,
      edgeStationary π W a b *
        ∫ t in Set.Ioi (0 : ℝ),
          expKernel W b c t *
            Real.log (expKernel W b c t /
              ((edgeStationary π W c b / edgeStationary π W b a) *
                expKernel W b a t))

@[simp] lemma exitRate_apply (W : S → S → ℝ) (i : S) :
    exitRate W i = ∑ j ∈ Finset.univ.erase i, W i j := rfl

@[simp] lemma edgeStationary_self (π : S → ℝ) (W : S → S → ℝ) (a : S) :
    edgeStationary π W a a = 0 := by simp [edgeStationary]

lemma edgeStationary_offdiag (π : S → ℝ) (W : S → S → ℝ) {a b : S} (hab : a ≠ b) :
    edgeStationary π W a b = π a * W a b / ctmcActivity π W := by
  simp [edgeStationary, hab]

lemma W_self_eq_neg_exitRate (W : S → S → ℝ) (hrow : ∀ i, ∑ j, W i j = 0) (i : S) :
    W i i = -exitRate W i := by
  have h := Finset.add_sum_erase (s := Finset.univ) (f := fun j => W i j)
    (Finset.mem_univ i)
  have h' : W i i + exitRate W i = 0 := by
    rw [exitRate_apply, h, hrow i]
  linarith

lemma exitRate_pos [Nontrivial S] (W : S → S → ℝ) (hoff : ∀ i j, i ≠ j → 0 < W i j) (i : S) :
    0 < exitRate W i := by
  classical
  obtain ⟨j, hij⟩ := exists_ne i
  exact Finset.sum_pos
    (fun k hk => hoff i k (fun h => (Finset.mem_erase.mp hk).1 h.symm))
    ⟨j, Finset.mem_erase.mpr ⟨hij, Finset.mem_univ j⟩⟩

lemma ctmcActivity_pos [Nontrivial S] (π : S → ℝ) (W : S → S → ℝ)
    (hπ : ∀ i, 0 < π i) (hrows : ∀ i, ∑ j, W i j = 0)
    (hoff : ∀ i j, i ≠ j → 0 < W i j) :
    0 < ctmcActivity π W := by
  classical
  obtain ⟨x, y, hxy⟩ := exists_pair_ne S
  haveI : Nonempty S := ⟨x⟩
  exact Finset.sum_pos (fun i _ => mul_pos (hπ i) (exitRate_pos W hoff i)) Finset.univ_nonempty

lemma edgeStationary_nonneg [Nontrivial S] (π : S → ℝ) (W : S → S → ℝ)
    (hπ : ∀ i, 0 < π i) (hrows : ∀ i, ∑ j, W i j = 0)
    (hoff : ∀ i j, i ≠ j → 0 < W i j) (a b : S) :
    0 ≤ edgeStationary π W a b := by
  classical
  by_cases hab : a = b
  · simp [edgeStationary, hab]
  · rw [edgeStationary_offdiag π W hab]
    exact div_nonneg (mul_pos (hπ a) (hoff a b hab)).le (ctmcActivity_pos π W hπ hrows hoff).le

lemma edgeStationary_pos [Nontrivial S] (π : S → ℝ) (W : S → S → ℝ)
    (hπ : ∀ i, 0 < π i) (hrows : ∀ i, ∑ j, W i j = 0)
    (hoff : ∀ i j, i ≠ j → 0 < W i j) {a b : S} (hab : a ≠ b) :
    0 < edgeStationary π W a b := by
  rw [edgeStationary_offdiag π W hab]
  exact div_pos (mul_pos (hπ a) (hoff a b hab)) (ctmcActivity_pos π W hπ hrows hoff)

lemma expKernel_eq (W : S → S → ℝ) (b c : S) (t : ℝ) :
    expKernel W b c t = W b c * Real.exp (-(exitRate W b) * t) := rfl

lemma integrableOn_expKernel [Nontrivial S] (W : S → S → ℝ)
    (hoff : ∀ i j, i ≠ j → 0 < W i j) (b c : S) :
    IntegrableOn (fun t : ℝ => expKernel W b c t) (Set.Ioi 0) := by
  have hq : 0 < exitRate W b := exitRate_pos W hoff b
  unfold expKernel
  have hbase : IntegrableOn (fun t : ℝ => Real.exp (-(exitRate W b) * t)) (Set.Ioi 0) := by
    simpa [neg_mul] using integrableOn_exp_mul_Ioi (a := -exitRate W b) (by linarith) (c := 0)
  exact (MeasureTheory.Integrable.const_mul
    (μ := volume.restrict (Set.Ioi (0 : ℝ))) hbase (W b c))

lemma integral_expKernel [Nontrivial S] (W : S → S → ℝ)
    (hoff : ∀ i j, i ≠ j → 0 < W i j) (b c : S) :
    ∫ t in Set.Ioi (0 : ℝ), expKernel W b c t = W b c / exitRate W b := by
  have hq : 0 < exitRate W b := exitRate_pos W hoff b
  unfold expKernel
  have hd := integral_exp_density (exitRate W b) hq
  calc
    ∫ t in Set.Ioi (0 : ℝ), W b c * Real.exp (-(exitRate W b) * t)
        = ∫ t in Set.Ioi (0 : ℝ),
            (W b c / exitRate W b) * (exitRate W b * Real.exp (-(exitRate W b) * t)) := by
          apply MeasureTheory.setIntegral_congr_fun measurableSet_Ioi
          intro t ht
          field_simp [hq.ne']
    _ = (W b c / exitRate W b) *
          ∫ t in Set.Ioi (0 : ℝ), exitRate W b * Real.exp (-(exitRate W b) * t) := by
          rw [MeasureTheory.integral_const_mul]
    _ = (W b c / exitRate W b) * 1 := by rw [hd]
    _ = W b c / exitRate W b := by ring

lemma integral_expKernel_mul_const [Nontrivial S] (W : S → S → ℝ)
    (hoff : ∀ i j, i ≠ j → 0 < W i j) (b c : S) (C : ℝ) :
    ∫ t in Set.Ioi (0 : ℝ), expKernel W b c t * C
      = (W b c / exitRate W b) * C := by
  rw [MeasureTheory.integral_mul_const, integral_expKernel W hoff b c]

lemma kernel_ratio_const [Nontrivial S] (π : S → ℝ) (W : S → S → ℝ)
    (hπ : ∀ i, 0 < π i) (hrows : ∀ i, ∑ j, W i j = 0)
    (hoff : ∀ i j, i ≠ j → 0 < W i j)
    {a b c : S} (hab : a ≠ b) (hcb : c ≠ b) (t : ℝ) :
    expKernel W b c t /
        ((edgeStationary π W c b / edgeStationary π W b a) * expKernel W b a t)
      = W b c / reverseW π W b c := by
  classical
  have hA : ctmcActivity π W ≠ 0 := (ctmcActivity_pos π W hπ hrows hoff).ne'
  have hπb : π b ≠ 0 := (hπ b).ne'
  have hπc : π c ≠ 0 := (hπ c).ne'
  have hWab : W a b ≠ 0 := (hoff a b hab).ne'
  have hWba : W b a ≠ 0 := (hoff b a (Ne.symm hab)).ne'
  have hWbc : W b c ≠ 0 := (hoff b c (Ne.symm hcb)).ne'
  have hWcb : W c b ≠ 0 := (hoff c b hcb).ne'
  have hexp : Real.exp (-(exitRate W b) * t) ≠ 0 := (Real.exp_pos _).ne'
  rw [edgeStationary_offdiag π W hcb, edgeStationary_offdiag π W (Ne.symm hab)]
  unfold expKernel
  rw [reverseW_offdiag π W (Ne.symm hcb)]
  field_simp [hA, hπb, hπc, hWab, hWba, hWbc, hWcb, hexp]

lemma semiMarkov_integral_eq [Nontrivial S] (π : S → ℝ) (W : S → S → ℝ)
    (hπ : ∀ i, 0 < π i) (hrows : ∀ i, ∑ j, W i j = 0)
    (hoff : ∀ i j, i ≠ j → 0 < W i j)
    {a b c : S} (hab : a ≠ b) (hcb : c ≠ b) :
    ∫ t in Set.Ioi (0 : ℝ),
        expKernel W b c t *
          Real.log (expKernel W b c t /
            ((edgeStationary π W c b / edgeStationary π W b a) * expKernel W b a t))
      = (W b c / exitRate W b) * Real.log (W b c / reverseW π W b c) := by
  have hcongr : (fun t : ℝ => expKernel W b c t *
      Real.log (expKernel W b c t /
        ((edgeStationary π W c b / edgeStationary π W b a) * expKernel W b a t)))
      = (fun t : ℝ => expKernel W b c t * Real.log (W b c / reverseW π W b c)) := by
    funext t
    rw [kernel_ratio_const π W hπ hrows hoff hab hcb t]
  rw [hcongr]
  exact integral_expKernel_mul_const W hoff b c (Real.log (W b c / reverseW π W b c))

lemma sigmaCTMC_eq_sum_erase (π : S → ℝ) (W : S → S → ℝ) :
    sigmaCTMC π W =
      ∑ i : S, ∑ j ∈ Finset.univ.erase i,
        π i * W i j * Real.log (W i j / reverseW π W i j) := by
  classical
  unfold sigmaCTMC
  apply Finset.sum_congr rfl
  intro i _
  have hsplit := Finset.add_sum_erase (s := Finset.univ)
    (f := fun j => if i = j then (0 : ℝ) else
      π i * W i j * Real.log (W i j / reverseW π W i j)) (Finset.mem_univ i)
  rw [← hsplit]
  rw [if_pos rfl, zero_add]
  apply Finset.sum_congr rfl
  intro j hj
  rw [if_neg (fun h : i = j => (Finset.mem_erase.mp hj).1 h.symm)]

lemma sum_erase_stationary (π : S → ℝ) (W : S → S → ℝ)
    (hrows : ∀ i, ∑ j, W i j = 0)
    (hstat : ∀ j, ∑ i, π i * W i j = 0) (b : S) :
    ∑ a ∈ Finset.univ.erase b, π a * W a b = π b * exitRate W b := by
  classical
  have h := Finset.add_sum_erase (s := Finset.univ)
    (f := fun a => π a * W a b) (Finset.mem_univ b)
  have htot : ∑ a : S, π a * W a b = 0 := hstat b
  have hW : W b b = -exitRate W b := W_self_eq_neg_exitRate W hrows b
  have hzero : π b * W b b + ∑ a ∈ Finset.univ.erase b, π a * W a b = 0 := by
    rw [h]
    exact htot
  rw [hW] at hzero
  linarith

/-- **L3 exact semi-Markov rate for a fully observed CTMC**:
the exponential-kernel semi-Markov relative-entropy rate equals the CTMC
entropy production rate `sigmaCTMC`. -/
theorem semiMarkovRateFull_eq_sigma [Nontrivial S] (π : S → ℝ) (W : S → S → ℝ)
    (hπ : ∀ i, 0 < π i)
    (hrows : ∀ i, ∑ j, W i j = 0)
    (hstat : ∀ j, ∑ i, π i * W i j = 0)
    (hoff : ∀ i j, i ≠ j → 0 < W i j) :
    semiMarkovRateFull π W = sigmaCTMC π W := by
  classical
  have hA : ctmcActivity π W ≠ 0 := (ctmcActivity_pos π W hπ hrows hoff).ne'
  have hq : ∀ b : S, exitRate W b ≠ 0 := fun b => (exitRate_pos W hoff b).ne'
  unfold semiMarkovRateFull
  -- replace every integral by its closed-form value
  have hstep : ∀ b : S, ∀ a ∈ Finset.univ.erase b, ∀ c ∈ Finset.univ.erase b,
      edgeStationary π W a b *
        (∫ t in Set.Ioi (0 : ℝ),
          expKernel W b c t *
            Real.log (expKernel W b c t /
              ((edgeStationary π W c b / edgeStationary π W b a) *
                expKernel W b a t)))
      = edgeStationary π W a b *
          ((W b c / exitRate W b) * Real.log (W b c / reverseW π W b c)) := by
    intro b a ha c hc
    have hab : a ≠ b := fun h => (Finset.mem_erase.mp ha).1 h
    have hcb : c ≠ b := fun h => (Finset.mem_erase.mp hc).1 h
    rw [semiMarkov_integral_eq π W hπ hrows hoff hab hcb]
  rw [Finset.sum_congr rfl (fun b _ => Finset.sum_congr rfl (fun a ha =>
      Finset.sum_congr rfl (fun c hc => hstep b a ha c hc)))]
  -- factor the inner double sum over a and c for each b
  have hfactor : ∀ b : S,
      (∑ a ∈ Finset.univ.erase b, ∑ c ∈ Finset.univ.erase b,
        edgeStationary π W a b *
          ((W b c / exitRate W b) * Real.log (W b c / reverseW π W b c)))
      = (π b * exitRate W b / ctmcActivity π W) *
          ((∑ c ∈ Finset.univ.erase b,
              W b c * Real.log (W b c / reverseW π W b c)) / exitRate W b) := by
    intro b
    let g : S → ℝ := fun c => W b c * Real.log (W b c / reverseW π W b c)
    have hinner : ∀ a ∈ Finset.univ.erase b,
        (∑ c ∈ Finset.univ.erase b,
          edgeStationary π W a b *
            ((W b c / exitRate W b) * Real.log (W b c / reverseW π W b c)))
        = (π a * W a b / ctmcActivity π W) *
            ((∑ c ∈ Finset.univ.erase b, g c) / exitRate W b) := by
      intro a ha
      have hab : a ≠ b := fun h => (Finset.mem_erase.mp ha).1 h
      rw [edgeStationary_offdiag π W hab]
      have hsum_g : (∑ c ∈ Finset.univ.erase b,
          (W b c / exitRate W b) * Real.log (W b c / reverseW π W b c))
          = (∑ c ∈ Finset.univ.erase b, g c) / exitRate W b := by
        rw [Finset.sum_div]
        apply Finset.sum_congr rfl
        intro c hc
        unfold g
        ring
      calc
        ∑ c ∈ Finset.univ.erase b,
            (π a * W a b / ctmcActivity π W) *
              ((W b c / exitRate W b) * Real.log (W b c / reverseW π W b c))
            = (π a * W a b / ctmcActivity π W) *
                ∑ c ∈ Finset.univ.erase b,
                  (W b c / exitRate W b) * Real.log (W b c / reverseW π W b c) := by
                  rw [Finset.mul_sum]
        _ = (π a * W a b / ctmcActivity π W) *
              ((∑ c ∈ Finset.univ.erase b, g c) / exitRate W b) := by rw [hsum_g]
    have hrew : (∑ a ∈ Finset.univ.erase b, ∑ c ∈ Finset.univ.erase b,
        edgeStationary π W a b *
          ((W b c / exitRate W b) * Real.log (W b c / reverseW π W b c)))
        = ∑ a ∈ Finset.univ.erase b,
            (π a * W a b / ctmcActivity π W) *
              ((∑ c ∈ Finset.univ.erase b, g c) / exitRate W b) :=
      Finset.sum_congr rfl (fun a ha => hinner a ha)
    rw [hrew]
    rw [← Finset.sum_mul]
    have hsum_a : (∑ a ∈ Finset.univ.erase b, π a * W a b / ctmcActivity π W)
        = π b * exitRate W b / ctmcActivity π W := by
      rw [← Finset.sum_div]
      congr 1
      exact sum_erase_stationary π W hrows hstat b
    rw [hsum_a]
  simp_rw [hfactor]
  -- multiply by activity A and cancel A, q_b
  have hfinal : ∀ b : S,
      ctmcActivity π W *
        ((π b * exitRate W b / ctmcActivity π W) *
          ((∑ c ∈ Finset.univ.erase b,
              W b c * Real.log (W b c / reverseW π W b c)) / exitRate W b))
      = π b * ∑ c ∈ Finset.univ.erase b,
            W b c * Real.log (W b c / reverseW π W b c) := by
    intro b
    set Ssum : ℝ := ∑ c ∈ Finset.univ.erase b,
      W b c * Real.log (W b c / reverseW π W b c)
    change ctmcActivity π W *
      ((π b * exitRate W b / ctmcActivity π W) * (Ssum / exitRate W b)) = π b * Ssum
    rw [← mul_assoc]
    have hcancel : ctmcActivity π W * (π b * exitRate W b / ctmcActivity π W)
        = π b * exitRate W b := by
      field_simp [hA]
    rw [hcancel]
    rw [div_eq_mul_inv]
    calc
      π b * exitRate W b * (Ssum * (exitRate W b)⁻¹)
          = π b * Ssum * (exitRate W b * (exitRate W b)⁻¹) := by ring
      _ = π b * Ssum := by rw [mul_inv_cancel₀ (hq b), mul_one]
  rw [Finset.mul_sum]
  simp_rw [hfinal]
  rw [sigmaCTMC_eq_sum_erase π W]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro c hc
  ring

end BlindL3
