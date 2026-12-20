module

public import LeanL2.VisibilityLimit

/-!
# L3 point 3: observed semi-Markov rate asymptotics and Theorem 2

This file continues `VisibilityLimit.lean` with the asymptotic analysis of
the observed semi-Markov relative-entropy rate `canonicalRObs` and the final
ratio limit `R_obs / sigma -> kappa`.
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

/-- Transition rate from a singleton observed block `s ∈ {A,B,C}` to a target
block `t`, as a function of the model parameters. -/
noncomputable def blockRate (k a b c d e g rho : ℝ) (s t : Block) : ℝ :=
  match s, t with
  | Block.A, Block.B => rho * k
  | Block.A, Block.C => e
  | Block.A, Block.D => a + b
  | Block.B, Block.A => k
  | Block.B, Block.C => rho * g
  | Block.B, Block.D => rho * d
  | Block.C, Block.A => rho * e
  | Block.C, Block.B => g
  | _, _ => 0

/-- Total exit rate from singleton block `s`: `∑_t blockRate s t`. -/
noncomputable def blockQ (k a b c d e g rho : ℝ) (s : Block) : ℝ :=
  blockRate k a b c d e g rho s Block.A + blockRate k a b c d e g rho s Block.B
    + blockRate k a b c d e g rho s Block.C + blockRate k a b c d e g rho s Block.D

lemma blockQ_A (k a b c d e g rho : ℝ) :
    blockQ k a b c d e g rho Block.A = rho * k + a + b + e := by
  simp [blockQ, blockRate]; ring

lemma blockQ_B (k a b c d e g rho : ℝ) :
    blockQ k a b c d e g rho Block.B = k + rho * d + rho * g := by
  simp [blockQ, blockRate]; ring

lemma blockQ_C (k a b c d e g rho : ℝ) :
    blockQ k a b c d e g rho Block.C = g + rho * e := by
  simp [blockQ, blockRate]; ring

/-- KL integral of two exponential kernels with the same decay rate `q`. -/
lemma integral_expRateKernel_log_ratio {r r' q C : ℝ} (hq : 0 < q) :
    (∫ t in Set.Ioi (0 : ℝ),
        expRateKernel r q t * Real.log (expRateKernel r q t / (C * expRateKernel r' q t)))
      = (r / q) * Real.log (r / (C * r')) := by
  have hcongr : (fun t : ℝ =>
        expRateKernel r q t * Real.log (expRateKernel r q t / (C * expRateKernel r' q t)))
      = (fun t : ℝ => expRateKernel r q t * Real.log (r / (C * r'))) := by
    funext t
    congr 1
    unfold expRateKernel
    field_simp [(Real.exp_pos (-q * t)).ne']
  rw [hcongr, MeasureTheory.integral_mul_const, integral_expRateKernel hq]

lemma canonicalPhi_currA (k a b c d e g rho : ℝ) (prev next : Block) (t : ℝ) :
    canonicalPhi k a b c d e g rho prev Block.A next t
      = expRateKernel (blockRate k a b c d e g rho Block.A next)
          (blockQ k a b c d e g rho Block.A) t := by
  fin_cases next <;> simp [canonicalPhi, blockRate, blockQ_A, expRateKernel]

lemma canonicalPhi_currB (k a b c d e g rho : ℝ) (prev next : Block) (t : ℝ) :
    canonicalPhi k a b c d e g rho prev Block.B next t
      = expRateKernel (blockRate k a b c d e g rho Block.B next)
          (blockQ k a b c d e g rho Block.B) t := by
  fin_cases next <;> simp [canonicalPhi, blockRate, blockQ_B, expRateKernel]

lemma canonicalPhi_currC (k a b c d e g rho : ℝ) (prev next : Block) (t : ℝ) :
    canonicalPhi k a b c d e g rho prev Block.C next t
      = expRateKernel (blockRate k a b c d e g rho Block.C next)
          (blockQ k a b c d e g rho Block.C) t := by
  fin_cases next <;> simp [canonicalPhi, blockRate, blockQ_C, expRateKernel]

lemma canonicalPsi_currA (k a b c d e g rho : ℝ) (u v : Edge)
    (hu : Edge.curr u = Block.A) (hv : Edge.prev v = Block.A) (t : ℝ) :
    canonicalPsi k a b c d e g rho u v t
      = expRateKernel (blockRate k a b c d e g rho Block.A (Edge.curr v))
          (blockQ k a b c d e g rho Block.A) t := by
  unfold canonicalPsi
  rw [if_pos (by rw [hu, hv])]
  rw [hu]
  exact canonicalPhi_currA k a b c d e g rho (Edge.prev u) (Edge.curr v) t

lemma canonicalPsi_currB (k a b c d e g rho : ℝ) (u v : Edge)
    (hu : Edge.curr u = Block.B) (hv : Edge.prev v = Block.B) (t : ℝ) :
    canonicalPsi k a b c d e g rho u v t
      = expRateKernel (blockRate k a b c d e g rho Block.B (Edge.curr v))
          (blockQ k a b c d e g rho Block.B) t := by
  unfold canonicalPsi
  rw [if_pos (by rw [hu, hv])]
  rw [hu]
  exact canonicalPhi_currB k a b c d e g rho (Edge.prev u) (Edge.curr v) t

lemma canonicalPsi_currC (k a b c d e g rho : ℝ) (u v : Edge)
    (hu : Edge.curr u = Block.C) (hv : Edge.prev v = Block.C) (t : ℝ) :
    canonicalPsi k a b c d e g rho u v t
      = expRateKernel (blockRate k a b c d e g rho Block.C (Edge.curr v))
          (blockQ k a b c d e g rho Block.C) t := by
  unfold canonicalPsi
  rw [if_pos (by rw [hu, hv])]
  rw [hu]
  exact canonicalPhi_currC k a b c d e g rho (Edge.prev u) (Edge.curr v) t

/-- KL integral of a compatible edge transition with singleton current block
`s ∈ {A,B,C}`: the log-ratio is constant in time and the integral is
`P_{u,v} * log(ratio)` with `P_{u,v} = rate(s, next)/q_s`. -/
lemma edgeKLIntegral_of_expRate {k a b c d e g rho : ℝ}
    (π : Fin 5 → ℝ) (u v : Edge) (s : Block)
    (hcur : Edge.curr u = s) (hprev : Edge.prev v = s)
    (hu_rev : Edge.curr (Edge.rev v) = s) (hv_rev : Edge.prev (Edge.rev u) = s)
    (hpsi : ∀ t : ℝ, canonicalPsi k a b c d e g rho u v t
      = expRateKernel (blockRate k a b c d e g rho s (Edge.curr v))
          (blockQ k a b c d e g rho s) t)
    (hpsi_rev : ∀ t : ℝ, canonicalPsi k a b c d e g rho (Edge.rev v) (Edge.rev u) t
      = expRateKernel (blockRate k a b c d e g rho s (Edge.prev u))
          (blockQ k a b c d e g rho s) t)
    (hq : 0 < blockQ k a b c d e g rho s)
    (hfu : canonicalFlux π k a b c d e g rho (Edge.rev u) ≠ 0)
    (hfv : canonicalFlux π k a b c d e g rho (Edge.rev v) ≠ 0) :
    edgeKLIntegral (canonicalFlux π k a b c d e g rho) Edge.rev
        (canonicalPsi k a b c d e g rho) u v
      = (blockRate k a b c d e g rho s (Edge.curr v) / blockQ k a b c d e g rho s) *
          Real.log ((blockRate k a b c d e g rho s (Edge.curr v) /
              blockRate k a b c d e g rho s (Edge.prev u)) *
            (canonicalFlux π k a b c d e g rho (Edge.rev u) /
              canonicalFlux π k a b c d e g rho (Edge.rev v))) := by
  unfold edgeKLIntegral
  let r := blockRate k a b c d e g rho s (Edge.curr v)
  let r' := blockRate k a b c d e g rho s (Edge.prev u)
  let q := blockQ k a b c d e g rho s
  let C := canonicalFlux π k a b c d e g rho (Edge.rev v) /
    canonicalFlux π k a b c d e g rho (Edge.rev u)
  have hrev : ∀ t : ℝ, revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
      (canonicalPsi k a b c d e g rho) u v t = C * expRateKernel r' q t := by
    intro t
    unfold revKernel
    rw [hpsi_rev t]
  simp_rw [hpsi, hrev]
  rw [integral_expRateKernel_log_ratio (r := r) (r' := r') (q := q) (C := C) hq]
  change (r / q) * Real.log (r / (C * r')) =
    (r / q) * Real.log ((r / r') *
      (canonicalFlux π k a b c d e g rho (Edge.rev u) /
        canonicalFlux π k a b c d e g rho (Edge.rev v)))
  congr 1
  unfold C
  field_simp [hfu, hfv]

lemma edgeKLIntegral_currA {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ) (hπ : ∀ i, 0 < π i)
    (u v : Edge) (hu : Edge.curr u = Block.A) (hv : Edge.prev v = Block.A) :
    edgeKLIntegral (canonicalFlux π k a b c d e g rho) Edge.rev
        (canonicalPsi k a b c d e g rho) u v
      = (blockRate k a b c d e g rho Block.A (Edge.curr v) /
            blockQ k a b c d e g rho Block.A) *
          Real.log ((blockRate k a b c d e g rho Block.A (Edge.curr v) /
              blockRate k a b c d e g rho Block.A (Edge.prev u)) *
            (canonicalFlux π k a b c d e g rho (Edge.rev u) /
              canonicalFlux π k a b c d e g rho (Edge.rev v))) := by
  have hq : 0 < blockQ k a b c d e g rho Block.A := by
    rw [blockQ_A]; positivity
  have hu_rev : Edge.curr (Edge.rev v) = Block.A := by rw [Edge.curr_rev]; exact hv
  have hv_rev : Edge.prev (Edge.rev u) = Block.A := by rw [Edge.prev_rev]; exact hu
  exact edgeKLIntegral_of_expRate π u v Block.A hu hv hu_rev hv_rev
    (fun t => canonicalPsi_currA k a b c d e g rho u v hu hv t)
    (fun t => by
      simpa only [Edge.curr_rev] using
        canonicalPsi_currA k a b c d e g rho (Edge.rev v) (Edge.rev u) hu_rev hv_rev t)
    hq (canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ (Edge.rev u)).ne'
    (canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ (Edge.rev v)).ne'

lemma edgeKLIntegral_currB {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ) (hπ : ∀ i, 0 < π i)
    (u v : Edge) (hu : Edge.curr u = Block.B) (hv : Edge.prev v = Block.B) :
    edgeKLIntegral (canonicalFlux π k a b c d e g rho) Edge.rev
        (canonicalPsi k a b c d e g rho) u v
      = (blockRate k a b c d e g rho Block.B (Edge.curr v) /
            blockQ k a b c d e g rho Block.B) *
          Real.log ((blockRate k a b c d e g rho Block.B (Edge.curr v) /
              blockRate k a b c d e g rho Block.B (Edge.prev u)) *
            (canonicalFlux π k a b c d e g rho (Edge.rev u) /
              canonicalFlux π k a b c d e g rho (Edge.rev v))) := by
  have hq : 0 < blockQ k a b c d e g rho Block.B := by
    rw [blockQ_B]; positivity
  have hu_rev : Edge.curr (Edge.rev v) = Block.B := by rw [Edge.curr_rev]; exact hv
  have hv_rev : Edge.prev (Edge.rev u) = Block.B := by rw [Edge.prev_rev]; exact hu
  exact edgeKLIntegral_of_expRate π u v Block.B hu hv hu_rev hv_rev
    (fun t => canonicalPsi_currB k a b c d e g rho u v hu hv t)
    (fun t => by
      simpa only [Edge.curr_rev] using
        canonicalPsi_currB k a b c d e g rho (Edge.rev v) (Edge.rev u) hu_rev hv_rev t)
    hq (canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ (Edge.rev u)).ne'
    (canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ (Edge.rev v)).ne'

lemma edgeKLIntegral_currC {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ) (hπ : ∀ i, 0 < π i)
    (u v : Edge) (hu : Edge.curr u = Block.C) (hv : Edge.prev v = Block.C) :
    edgeKLIntegral (canonicalFlux π k a b c d e g rho) Edge.rev
        (canonicalPsi k a b c d e g rho) u v
      = (blockRate k a b c d e g rho Block.C (Edge.curr v) /
            blockQ k a b c d e g rho Block.C) *
          Real.log ((blockRate k a b c d e g rho Block.C (Edge.curr v) /
              blockRate k a b c d e g rho Block.C (Edge.prev u)) *
            (canonicalFlux π k a b c d e g rho (Edge.rev u) /
              canonicalFlux π k a b c d e g rho (Edge.rev v))) := by
  have hq : 0 < blockQ k a b c d e g rho Block.C := by
    rw [blockQ_C]; positivity
  have hu_rev : Edge.curr (Edge.rev v) = Block.C := by rw [Edge.curr_rev]; exact hv
  have hv_rev : Edge.prev (Edge.rev u) = Block.C := by rw [Edge.prev_rev]; exact hu
  exact edgeKLIntegral_of_expRate π u v Block.C hu hv hu_rev hv_rev
    (fun t => canonicalPsi_currC k a b c d e g rho u v hu hv t)
    (fun t => by
      simpa only [Edge.curr_rev] using
        canonicalPsi_currC k a b c d e g rho (Edge.rev v) (Edge.rev u) hu_rev hv_rev t)
    hq (canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ (Edge.rev u)).ne'
    (canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ (Edge.rev v)).ne'

/-! ### Exact decomposition of `canonicalRObs` by current block -/

lemma edgeKLIntegral_eq_zero_of_curr_ne_prev {k a b c d e g rho : ℝ}
    (π : Fin 5 → ℝ) {u v : Edge} (h : Edge.curr u ≠ Edge.prev v) :
    edgeKLIntegral (canonicalFlux π k a b c d e g rho) Edge.rev
        (canonicalPsi k a b c d e g rho) u v = 0 := by
  unfold edgeKLIntegral
  have h0 : ∀ t : ℝ, canonicalPsi k a b c d e g rho u v t = 0 := by
    intro t
    unfold canonicalPsi
    rw [if_neg h]
  simp [h0]

lemma canonical_edgeKLIntegral_def {k a b c d e g rho : ℝ} (π : Fin 5 → ℝ) (u v : Edge) :
    edgeKLIntegral (canonicalFlux π k a b c d e g rho) Edge.rev
        (canonicalPsi k a b c d e g rho) u v
      = ∫ t in Set.Ioi (0 : ℝ), canonicalPsi k a b c d e g rho u v t *
          Real.log (canonicalPsi k a b c d e g rho u v t /
            revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
              (canonicalPsi k a b c d e g rho) u v t) := rfl

lemma edgeKLIntegral_eq_ite {k a b c d e g rho : ℝ} (π : Fin 5 → ℝ) (u v : Edge) :
    edgeKLIntegral (canonicalFlux π k a b c d e g rho) Edge.rev
        (canonicalPsi k a b c d e g rho) u v
      = if Edge.curr u = Edge.prev v then
          ∫ t in Set.Ioi (0 : ℝ), canonicalPsi k a b c d e g rho u v t *
            Real.log (canonicalPsi k a b c d e g rho u v t /
              revKernel (canonicalFlux π k a b c d e g rho) Edge.rev
                (canonicalPsi k a b c d e g rho) u v t)
        else 0 := by
  by_cases h : Edge.curr u = Edge.prev v
  · simp [edgeKLIntegral, h]
  · simp [edgeKLIntegral_eq_zero_of_curr_ne_prev π h, h]

noncomputable def canonicalEKL (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) (u v : Edge) : ℝ :=
  edgeKLIntegral (canonicalFlux π k a b c d e g rho) Edge.rev
    (canonicalPsi k a b c d e g rho) u v

noncomputable def canonicalSAd (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) : ℝ :=
  canonicalFlux π k a b c d e g rho Edge.BA *
      (canonicalEKL π k a b c d e g rho Edge.BA Edge.AB
        + canonicalEKL π k a b c d e g rho Edge.BA Edge.AC
        + canonicalEKL π k a b c d e g rho Edge.BA Edge.AD)
    + canonicalFlux π k a b c d e g rho Edge.CA *
      (canonicalEKL π k a b c d e g rho Edge.CA Edge.AB
        + canonicalEKL π k a b c d e g rho Edge.CA Edge.AC
        + canonicalEKL π k a b c d e g rho Edge.CA Edge.AD)
    + canonicalFlux π k a b c d e g rho Edge.DA *
      (canonicalEKL π k a b c d e g rho Edge.DA Edge.AB
        + canonicalEKL π k a b c d e g rho Edge.DA Edge.AC
        + canonicalEKL π k a b c d e g rho Edge.DA Edge.AD)

noncomputable def canonicalSBd (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) : ℝ :=
  canonicalFlux π k a b c d e g rho Edge.AB *
      (canonicalEKL π k a b c d e g rho Edge.AB Edge.BA
        + canonicalEKL π k a b c d e g rho Edge.AB Edge.BC
        + canonicalEKL π k a b c d e g rho Edge.AB Edge.BD)
    + canonicalFlux π k a b c d e g rho Edge.CB *
      (canonicalEKL π k a b c d e g rho Edge.CB Edge.BA
        + canonicalEKL π k a b c d e g rho Edge.CB Edge.BC
        + canonicalEKL π k a b c d e g rho Edge.CB Edge.BD)
    + canonicalFlux π k a b c d e g rho Edge.DB *
      (canonicalEKL π k a b c d e g rho Edge.DB Edge.BA
        + canonicalEKL π k a b c d e g rho Edge.DB Edge.BC
        + canonicalEKL π k a b c d e g rho Edge.DB Edge.BD)

noncomputable def canonicalSCd (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) : ℝ :=
  canonicalFlux π k a b c d e g rho Edge.AC *
      (canonicalEKL π k a b c d e g rho Edge.AC Edge.CA
        + canonicalEKL π k a b c d e g rho Edge.AC Edge.CB)
    + canonicalFlux π k a b c d e g rho Edge.BC *
      (canonicalEKL π k a b c d e g rho Edge.BC Edge.CA
        + canonicalEKL π k a b c d e g rho Edge.BC Edge.CB)

noncomputable def canonicalTDd (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) : ℝ :=
  canonicalFlux π k a b c d e g rho Edge.AD *
      (canonicalEKL π k a b c d e g rho Edge.AD Edge.DA
        + canonicalEKL π k a b c d e g rho Edge.AD Edge.DB)
    + canonicalFlux π k a b c d e g rho Edge.BD *
      (canonicalEKL π k a b c d e g rho Edge.BD Edge.DA
        + canonicalEKL π k a b c d e g rho Edge.BD Edge.DB)

lemma canonicalRObs_eq_split {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hπ : ∀ i, 0 < π i)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0)
    (hπsum : ∑ i : Fin 5, π i = 1) :
    canonicalRObs π k a b c d e g rho
      = canonicalSAd π k a b c d e g rho + canonicalSBd π k a b c d e g rho
        + canonicalSCd π k a b c d e g rho + canonicalTDd π k a b c d e g rho := by
  rw [canonicalRObs_eq_flux hk ha hb hc hd he hg hrho π hπ hstat hπsum]
  simp_rw [sum_edge_univ]
  simp (config := {decide := true}) only [edgeKLIntegral_eq_ite, Edge.curr, Edge.prev,
    ite_true, ite_false, mul_zero, zero_mul, add_zero, zero_add, mul_add, Finset.sum_const_zero]
  simp only [← canonical_edgeKLIntegral_def]
  unfold canonicalSAd canonicalSBd canonicalSCd canonicalTDd canonicalEKL
  ring

/-- Collapsed singleton-block contribution for block `A`. -/
noncomputable def canonicalSA (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) : ℝ :=
  π 1 * (blockRate k a b c d e g rho Block.A Block.B *
      Real.log (blockRate k a b c d e g rho Block.A Block.B * π 1 /
        canonicalFlux π k a b c d e g rho Edge.BA)
    + blockRate k a b c d e g rho Block.A Block.C *
      Real.log (blockRate k a b c d e g rho Block.A Block.C * π 1 /
        canonicalFlux π k a b c d e g rho Edge.CA)
    + blockRate k a b c d e g rho Block.A Block.D *
      Real.log (blockRate k a b c d e g rho Block.A Block.D * π 1 /
        canonicalFlux π k a b c d e g rho Edge.DA))

/-- Collapsed singleton-block contribution for block `B`. -/
noncomputable def canonicalSB (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) : ℝ :=
  π 0 * (blockRate k a b c d e g rho Block.B Block.A *
      Real.log (blockRate k a b c d e g rho Block.B Block.A * π 0 /
        canonicalFlux π k a b c d e g rho Edge.AB)
    + blockRate k a b c d e g rho Block.B Block.C *
      Real.log (blockRate k a b c d e g rho Block.B Block.C * π 0 /
        canonicalFlux π k a b c d e g rho Edge.CB)
    + blockRate k a b c d e g rho Block.B Block.D *
      Real.log (blockRate k a b c d e g rho Block.B Block.D * π 0 /
        canonicalFlux π k a b c d e g rho Edge.DB))

/-- Collapsed singleton-block contribution for block `C`. -/
noncomputable def canonicalSC (π : Fin 5 → ℝ) (k a b c d e g rho : ℝ) : ℝ :=
  π 2 * (blockRate k a b c d e g rho Block.C Block.A *
      Real.log (blockRate k a b c d e g rho Block.C Block.A * π 2 /
        canonicalFlux π k a b c d e g rho Edge.AC)
    + blockRate k a b c d e g rho Block.C Block.B *
      Real.log (blockRate k a b c d e g rho Block.C Block.B * π 2 /
        canonicalFlux π k a b c d e g rho Edge.BC))

lemma canonicalFlux_of_prevA {k a b c d e g rho : ℝ} (π : Fin 5 → ℝ)
    {w : Edge} (hw : Edge.prev w = Block.A) :
    canonicalFlux π k a b c d e g rho w
      = π 1 * blockRate k a b c d e g rho Block.A (Edge.curr w) := by
  fin_cases w <;> simp_all [Edge.prev]
  all_goals simp [canonicalFlux_AB, canonicalFlux_AC, canonicalFlux_AD, blockRate, Edge.curr]

lemma canonicalFlux_of_prevB {k a b c d e g rho : ℝ} (π : Fin 5 → ℝ)
    {w : Edge} (hw : Edge.prev w = Block.B) :
    canonicalFlux π k a b c d e g rho w
      = π 0 * blockRate k a b c d e g rho Block.B (Edge.curr w) := by
  fin_cases w <;> simp_all [Edge.prev]
  all_goals simp [canonicalFlux_BA, canonicalFlux_BC, canonicalFlux_BD, blockRate, Edge.curr]

lemma canonicalFlux_of_prevC {k a b c d e g rho : ℝ} (π : Fin 5 → ℝ)
    {w : Edge} (hw : Edge.prev w = Block.C) :
    canonicalFlux π k a b c d e g rho w
      = π 2 * blockRate k a b c d e g rho Block.C (Edge.curr w) := by
  fin_cases w <;> simp_all [Edge.prev]
  all_goals simp [canonicalFlux_CA, canonicalFlux_CB, blockRate, Edge.curr]

lemma log_ratio_currA {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ) (hπ : ∀ i, 0 < π i)
    (u v : Edge) (hu : Edge.curr u = Block.A) (hv : Edge.prev v = Block.A) :
    Real.log ((blockRate k a b c d e g rho Block.A (Edge.curr v) /
          blockRate k a b c d e g rho Block.A (Edge.prev u)) *
        (canonicalFlux π k a b c d e g rho (Edge.rev u) /
          canonicalFlux π k a b c d e g rho (Edge.rev v)))
      = Real.log (blockRate k a b c d e g rho Block.A (Edge.curr v) * π 1 /
          canonicalFlux π k a b c d e g rho (Edge.rev v)) := by
  have hra_pos : 0 < blockRate k a b c d e g rho Block.A (Edge.prev u) := by
    fin_cases u <;> simp_all [Edge.curr, Edge.prev, blockRate] <;> positivity
  have hra : blockRate k a b c d e g rho Block.A (Edge.prev u) ≠ 0 := hra_pos.ne'
  have hfu : canonicalFlux π k a b c d e g rho (Edge.rev u) =
      π 1 * blockRate k a b c d e g rho Block.A (Edge.prev u) := by
    have h := canonicalFlux_of_prevA (π := π) (a := a) (b := b) (c := c) (d := d)
      (e := e) (g := g) (k := k) (rho := rho) (w := Edge.rev u) (by rw [Edge.prev_rev]; exact hu)
    simpa only [Edge.curr_rev] using h
  have hfv : canonicalFlux π k a b c d e g rho (Edge.rev v) ≠ 0 :=
    (canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ (Edge.rev v)).ne'
  rw [hfu]
  congr 1
  field_simp [hra, hfv]

lemma log_ratio_currB {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ) (hπ : ∀ i, 0 < π i)
    (u v : Edge) (hu : Edge.curr u = Block.B) (hv : Edge.prev v = Block.B) :
    Real.log ((blockRate k a b c d e g rho Block.B (Edge.curr v) /
          blockRate k a b c d e g rho Block.B (Edge.prev u)) *
        (canonicalFlux π k a b c d e g rho (Edge.rev u) /
          canonicalFlux π k a b c d e g rho (Edge.rev v)))
      = Real.log (blockRate k a b c d e g rho Block.B (Edge.curr v) * π 0 /
          canonicalFlux π k a b c d e g rho (Edge.rev v)) := by
  have hra_pos : 0 < blockRate k a b c d e g rho Block.B (Edge.prev u) := by
    fin_cases u <;> simp_all [Edge.curr, Edge.prev, blockRate] <;> positivity
  have hra : blockRate k a b c d e g rho Block.B (Edge.prev u) ≠ 0 := hra_pos.ne'
  have hfu : canonicalFlux π k a b c d e g rho (Edge.rev u) =
      π 0 * blockRate k a b c d e g rho Block.B (Edge.prev u) := by
    have h := canonicalFlux_of_prevB (π := π) (a := a) (b := b) (c := c) (d := d)
      (e := e) (g := g) (k := k) (rho := rho) (w := Edge.rev u) (by rw [Edge.prev_rev]; exact hu)
    simpa only [Edge.curr_rev] using h
  have hfv : canonicalFlux π k a b c d e g rho (Edge.rev v) ≠ 0 :=
    (canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ (Edge.rev v)).ne'
  rw [hfu]
  congr 1
  field_simp [hra, hfv]

lemma log_ratio_currC {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ) (hπ : ∀ i, 0 < π i)
    (u v : Edge) (hu : Edge.curr u = Block.C) (hv : Edge.prev v = Block.C) :
    Real.log ((blockRate k a b c d e g rho Block.C (Edge.curr v) /
          blockRate k a b c d e g rho Block.C (Edge.prev u)) *
        (canonicalFlux π k a b c d e g rho (Edge.rev u) /
          canonicalFlux π k a b c d e g rho (Edge.rev v)))
      = Real.log (blockRate k a b c d e g rho Block.C (Edge.curr v) * π 2 /
          canonicalFlux π k a b c d e g rho (Edge.rev v)) := by
  have hra_pos : 0 < blockRate k a b c d e g rho Block.C (Edge.prev u) := by
    fin_cases u <;> simp_all [Edge.curr, Edge.prev, blockRate] <;> positivity
  have hra : blockRate k a b c d e g rho Block.C (Edge.prev u) ≠ 0 := hra_pos.ne'
  have hfu : canonicalFlux π k a b c d e g rho (Edge.rev u) =
      π 2 * blockRate k a b c d e g rho Block.C (Edge.prev u) := by
    have h := canonicalFlux_of_prevC (π := π) (a := a) (b := b) (c := c) (d := d)
      (e := e) (g := g) (k := k) (rho := rho) (w := Edge.rev u) (by rw [Edge.prev_rev]; exact hu)
    simpa only [Edge.curr_rev] using h
  have hfv : canonicalFlux π k a b c d e g rho (Edge.rev v) ≠ 0 :=
    (canonicalFlux_pos hk ha hb hc hd he hg hrho π hπ (Edge.rev v)).ne'
  rw [hfu]
  congr 1
  field_simp [hra, hfv]

lemma canonicalSAd_eq_SA {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hπ : ∀ i, 0 < π i)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0) :
    canonicalSAd π k a b c d e g rho = canonicalSA π k a b c d e g rho := by
  unfold canonicalSAd canonicalEKL
  rw [edgeKLIntegral_currA hk ha hb hc hd he hg hrho π hπ Edge.BA Edge.AB rfl rfl,
    edgeKLIntegral_currA hk ha hb hc hd he hg hrho π hπ Edge.BA Edge.AC rfl rfl,
    edgeKLIntegral_currA hk ha hb hc hd he hg hrho π hπ Edge.BA Edge.AD rfl rfl,
    edgeKLIntegral_currA hk ha hb hc hd he hg hrho π hπ Edge.CA Edge.AB rfl rfl,
    edgeKLIntegral_currA hk ha hb hc hd he hg hrho π hπ Edge.CA Edge.AC rfl rfl,
    edgeKLIntegral_currA hk ha hb hc hd he hg hrho π hπ Edge.CA Edge.AD rfl rfl,
    edgeKLIntegral_currA hk ha hb hc hd he hg hrho π hπ Edge.DA Edge.AB rfl rfl,
    edgeKLIntegral_currA hk ha hb hc hd he hg hrho π hπ Edge.DA Edge.AC rfl rfl,
    edgeKLIntegral_currA hk ha hb hc hd he hg hrho π hπ Edge.DA Edge.AD rfl rfl]
  rw [log_ratio_currA hk ha hb hc hd he hg hrho π hπ Edge.BA Edge.AB rfl rfl,
    log_ratio_currA hk ha hb hc hd he hg hrho π hπ Edge.BA Edge.AC rfl rfl,
    log_ratio_currA hk ha hb hc hd he hg hrho π hπ Edge.BA Edge.AD rfl rfl,
    log_ratio_currA hk ha hb hc hd he hg hrho π hπ Edge.CA Edge.AB rfl rfl,
    log_ratio_currA hk ha hb hc hd he hg hrho π hπ Edge.CA Edge.AC rfl rfl,
    log_ratio_currA hk ha hb hc hd he hg hrho π hπ Edge.CA Edge.AD rfl rfl,
    log_ratio_currA hk ha hb hc hd he hg hrho π hπ Edge.DA Edge.AB rfl rfl,
    log_ratio_currA hk ha hb hc hd he hg hrho π hπ Edge.DA Edge.AC rfl rfl,
    log_ratio_currA hk ha hb hc hd he hg hrho π hπ Edge.DA Edge.AD rfl rfl]
  simp only [Edge.curr, Edge.prev, Edge.rev]
  unfold canonicalSA
  set lAB : ℝ := Real.log (blockRate k a b c d e g rho Block.A Block.B * π 1 /
        canonicalFlux π k a b c d e g rho Edge.BA)
  set lAC : ℝ := Real.log (blockRate k a b c d e g rho Block.A Block.C * π 1 /
        canonicalFlux π k a b c d e g rho Edge.CA)
  set lAD : ℝ := Real.log (blockRate k a b c d e g rho Block.A Block.D * π 1 /
        canonicalFlux π k a b c d e g rho Edge.DA)
  have hq : blockQ k a b c d e g rho Block.A ≠ 0 := by
    rw [blockQ_A]; positivity
  have hFA : canonicalFlux π k a b c d e g rho Edge.BA +
      canonicalFlux π k a b c d e g rho Edge.CA +
      canonicalFlux π k a b c d e g rho Edge.DA = π 1 * blockQ k a b c d e g rho Block.A := by
    rw [flux_into_A π hstat, blockQ_A]
  have hrearr :
      canonicalFlux π k a b c d e g rho Edge.BA *
          (blockRate k a b c d e g rho Block.A Block.B / blockQ k a b c d e g rho Block.A * lAB
            + blockRate k a b c d e g rho Block.A Block.C / blockQ k a b c d e g rho Block.A * lAC
            + blockRate k a b c d e g rho Block.A Block.D / blockQ k a b c d e g rho Block.A * lAD)
        + canonicalFlux π k a b c d e g rho Edge.CA *
          (blockRate k a b c d e g rho Block.A Block.B / blockQ k a b c d e g rho Block.A * lAB
            + blockRate k a b c d e g rho Block.A Block.C / blockQ k a b c d e g rho Block.A * lAC
            + blockRate k a b c d e g rho Block.A Block.D / blockQ k a b c d e g rho Block.A * lAD)
        + canonicalFlux π k a b c d e g rho Edge.DA *
          (blockRate k a b c d e g rho Block.A Block.B / blockQ k a b c d e g rho Block.A * lAB
            + blockRate k a b c d e g rho Block.A Block.C / blockQ k a b c d e g rho Block.A * lAC
            + blockRate k a b c d e g rho Block.A Block.D / blockQ k a b c d e g rho Block.A * lAD)
      = (canonicalFlux π k a b c d e g rho Edge.BA
            + canonicalFlux π k a b c d e g rho Edge.CA
            + canonicalFlux π k a b c d e g rho Edge.DA) / blockQ k a b c d e g rho Block.A *
          (blockRate k a b c d e g rho Block.A Block.B * lAB
            + blockRate k a b c d e g rho Block.A Block.C * lAC
            + blockRate k a b c d e g rho Block.A Block.D * lAD) := by
    ring
  rw [hrearr, hFA]
  field_simp [hq]

lemma canonicalSBd_eq_SB {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hπ : ∀ i, 0 < π i)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0) :
    canonicalSBd π k a b c d e g rho = canonicalSB π k a b c d e g rho := by
  unfold canonicalSBd canonicalEKL
  rw [edgeKLIntegral_currB hk ha hb hc hd he hg hrho π hπ Edge.AB Edge.BA rfl rfl,
    edgeKLIntegral_currB hk ha hb hc hd he hg hrho π hπ Edge.AB Edge.BC rfl rfl,
    edgeKLIntegral_currB hk ha hb hc hd he hg hrho π hπ Edge.AB Edge.BD rfl rfl,
    edgeKLIntegral_currB hk ha hb hc hd he hg hrho π hπ Edge.CB Edge.BA rfl rfl,
    edgeKLIntegral_currB hk ha hb hc hd he hg hrho π hπ Edge.CB Edge.BC rfl rfl,
    edgeKLIntegral_currB hk ha hb hc hd he hg hrho π hπ Edge.CB Edge.BD rfl rfl,
    edgeKLIntegral_currB hk ha hb hc hd he hg hrho π hπ Edge.DB Edge.BA rfl rfl,
    edgeKLIntegral_currB hk ha hb hc hd he hg hrho π hπ Edge.DB Edge.BC rfl rfl,
    edgeKLIntegral_currB hk ha hb hc hd he hg hrho π hπ Edge.DB Edge.BD rfl rfl]
  rw [log_ratio_currB hk ha hb hc hd he hg hrho π hπ Edge.AB Edge.BA rfl rfl,
    log_ratio_currB hk ha hb hc hd he hg hrho π hπ Edge.AB Edge.BC rfl rfl,
    log_ratio_currB hk ha hb hc hd he hg hrho π hπ Edge.AB Edge.BD rfl rfl,
    log_ratio_currB hk ha hb hc hd he hg hrho π hπ Edge.CB Edge.BA rfl rfl,
    log_ratio_currB hk ha hb hc hd he hg hrho π hπ Edge.CB Edge.BC rfl rfl,
    log_ratio_currB hk ha hb hc hd he hg hrho π hπ Edge.CB Edge.BD rfl rfl,
    log_ratio_currB hk ha hb hc hd he hg hrho π hπ Edge.DB Edge.BA rfl rfl,
    log_ratio_currB hk ha hb hc hd he hg hrho π hπ Edge.DB Edge.BC rfl rfl,
    log_ratio_currB hk ha hb hc hd he hg hrho π hπ Edge.DB Edge.BD rfl rfl]
  simp only [Edge.curr, Edge.prev, Edge.rev]
  unfold canonicalSB
  set lBA : ℝ := Real.log (blockRate k a b c d e g rho Block.B Block.A * π 0 /
        canonicalFlux π k a b c d e g rho Edge.AB)
  set lBC : ℝ := Real.log (blockRate k a b c d e g rho Block.B Block.C * π 0 /
        canonicalFlux π k a b c d e g rho Edge.CB)
  set lBD : ℝ := Real.log (blockRate k a b c d e g rho Block.B Block.D * π 0 /
        canonicalFlux π k a b c d e g rho Edge.DB)
  have hq : blockQ k a b c d e g rho Block.B ≠ 0 := by
    rw [blockQ_B]; positivity
  have hFB : canonicalFlux π k a b c d e g rho Edge.AB +
      canonicalFlux π k a b c d e g rho Edge.CB +
      canonicalFlux π k a b c d e g rho Edge.DB = π 0 * blockQ k a b c d e g rho Block.B := by
    rw [flux_into_B π hstat, blockQ_B]
  have hrearr :
      canonicalFlux π k a b c d e g rho Edge.AB *
          (blockRate k a b c d e g rho Block.B Block.A / blockQ k a b c d e g rho Block.B * lBA
            + blockRate k a b c d e g rho Block.B Block.C / blockQ k a b c d e g rho Block.B * lBC
            + blockRate k a b c d e g rho Block.B Block.D / blockQ k a b c d e g rho Block.B * lBD)
        + canonicalFlux π k a b c d e g rho Edge.CB *
          (blockRate k a b c d e g rho Block.B Block.A / blockQ k a b c d e g rho Block.B * lBA
            + blockRate k a b c d e g rho Block.B Block.C / blockQ k a b c d e g rho Block.B * lBC
            + blockRate k a b c d e g rho Block.B Block.D / blockQ k a b c d e g rho Block.B * lBD)
        + canonicalFlux π k a b c d e g rho Edge.DB *
          (blockRate k a b c d e g rho Block.B Block.A / blockQ k a b c d e g rho Block.B * lBA
            + blockRate k a b c d e g rho Block.B Block.C / blockQ k a b c d e g rho Block.B * lBC
            + blockRate k a b c d e g rho Block.B Block.D / blockQ k a b c d e g rho Block.B * lBD)
      = (canonicalFlux π k a b c d e g rho Edge.AB
            + canonicalFlux π k a b c d e g rho Edge.CB
            + canonicalFlux π k a b c d e g rho Edge.DB) / blockQ k a b c d e g rho Block.B *
          (blockRate k a b c d e g rho Block.B Block.A * lBA
            + blockRate k a b c d e g rho Block.B Block.C * lBC
            + blockRate k a b c d e g rho Block.B Block.D * lBD) := by
    ring
  rw [hrearr, hFB]
  field_simp [hq]

lemma canonicalSCd_eq_SC {k a b c d e g rho : ℝ}
    (hk : 0 < k) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (he : 0 < e) (hg : 0 < g) (hrho : 0 < rho) (π : Fin 5 → ℝ)
    (hπ : ∀ i, 0 < π i)
    (hstat : ∀ j : Fin 5, ∑ i : Fin 5, π i * canonicalHiddenW k a b c d e g rho i j = 0) :
    canonicalSCd π k a b c d e g rho = canonicalSC π k a b c d e g rho := by
  unfold canonicalSCd canonicalEKL
  rw [edgeKLIntegral_currC hk ha hb hc hd he hg hrho π hπ Edge.AC Edge.CA rfl rfl,
    edgeKLIntegral_currC hk ha hb hc hd he hg hrho π hπ Edge.AC Edge.CB rfl rfl,
    edgeKLIntegral_currC hk ha hb hc hd he hg hrho π hπ Edge.BC Edge.CA rfl rfl,
    edgeKLIntegral_currC hk ha hb hc hd he hg hrho π hπ Edge.BC Edge.CB rfl rfl]
  rw [log_ratio_currC hk ha hb hc hd he hg hrho π hπ Edge.AC Edge.CA rfl rfl,
    log_ratio_currC hk ha hb hc hd he hg hrho π hπ Edge.AC Edge.CB rfl rfl,
    log_ratio_currC hk ha hb hc hd he hg hrho π hπ Edge.BC Edge.CA rfl rfl,
    log_ratio_currC hk ha hb hc hd he hg hrho π hπ Edge.BC Edge.CB rfl rfl]
  simp only [Edge.curr, Edge.prev, Edge.rev]
  unfold canonicalSC
  set lCA : ℝ := Real.log (blockRate k a b c d e g rho Block.C Block.A * π 2 /
        canonicalFlux π k a b c d e g rho Edge.AC)
  set lCB : ℝ := Real.log (blockRate k a b c d e g rho Block.C Block.B * π 2 /
        canonicalFlux π k a b c d e g rho Edge.BC)
  have hq : blockQ k a b c d e g rho Block.C ≠ 0 := by
    rw [blockQ_C]; positivity
  have hFC : canonicalFlux π k a b c d e g rho Edge.AC +
      canonicalFlux π k a b c d e g rho Edge.BC = π 2 * blockQ k a b c d e g rho Block.C := by
    rw [flux_into_C π hstat, blockQ_C]
  have hrearr :
      canonicalFlux π k a b c d e g rho Edge.AC *
          (blockRate k a b c d e g rho Block.C Block.A / blockQ k a b c d e g rho Block.C * lCA
            + blockRate k a b c d e g rho Block.C Block.B / blockQ k a b c d e g rho Block.C * lCB)
        + canonicalFlux π k a b c d e g rho Edge.BC *
          (blockRate k a b c d e g rho Block.C Block.A / blockQ k a b c d e g rho Block.C * lCA
            + blockRate k a b c d e g rho Block.C Block.B / blockQ k a b c d e g rho Block.C * lCB)
      = (canonicalFlux π k a b c d e g rho Edge.AC
            + canonicalFlux π k a b c d e g rho Edge.BC) / blockQ k a b c d e g rho Block.C *
          (blockRate k a b c d e g rho Block.C Block.A * lCA
            + blockRate k a b c d e g rho Block.C Block.B * lCB) := by
    ring
  rw [hrearr, hFC]
  field_simp [hq]

end BlindL3
