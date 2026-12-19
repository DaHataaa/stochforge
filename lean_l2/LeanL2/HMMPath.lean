module

public import LeanL2.HMMStep

/-!
# L2: finite-horizon hidden Markov path observed-KL bound

For a finite-state strictly positive Markov chain `(π, P)` and deterministic
observation `g : S → O`, we define the forward and time-reversed path weights
on `Fin (N+1) → S`:

  pathWeight π P N x = π (x 0) * ∏ k : Fin N, P (x k.castSucc) (x k.succ)

and prove in Lean:

* `pathWeight_sum`: forward path weights sum to 1 (and similarly reverse);
* `pathWeight_last_marginal`: the law of `x N` is `π`;
* `pathWeight_klDiv_eq`: the hidden path KL equals `N * sigmaDTMC π P`;
* `observed_path_kl_le_sigma`: by deterministic data processing,

  KL(observed path law || reversed observed path law) ≤ N * sigmaDTMC π P.

This is the finite-horizon (L2, Mathlib-based) form of the observed-path KL
bound used in the continuous-time project.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedFintypeInType false
set_option linter.unusedDecidableInType false
set_option linter.unusedSimpArgs false
set_option linter.style.header false

@[expose] public section

open scoped BigOperators
open Finset

namespace BlindL2

variable {S O : Type*} [Fintype S] [Fintype O]

/-- Equivalence splitting a path `Fin (N+1) → S` (N edges) into its prefix
`Fin N → S` and its last vertex. -/
def pathEquiv (S : Type*) (N : ℕ) : (Fin (N + 1) → S) ≃ (Fin N → S) × S where
  toFun x := (Fin.init x, x (Fin.last N))
  invFun p := Fin.snoc p.1 p.2
  left_inv x := by
    simp only
    exact Fin.snoc_init_self x
  right_inv p := by
    ext <;> simp [Fin.init_snoc, Fin.snoc_last]

/-- Equivalence `(Fin 1 → S) ≃ S` extracting the unique vertex. -/
def finOneEquiv (S : Type*) : (Fin 1 → S) ≃ S where
  toFun f := f 0
  invFun s := fun _ => s
  left_inv f := by
    funext i
    fin_cases i
    rfl
  right_inv s := rfl

/-- Path weight for `N` transitions (vertices indexed by `Fin (N+1)`).
Recursive in `N`: base `N=0` is `π`, step appends one transition `P`. -/
noncomputable def pathWeight (π : S → ℝ) (P : S → S → ℝ) :
    (N : ℕ) → (Fin (N + 1) → S) → ℝ
  | 0, x => π (x 0)
  | N + 1, x =>
      pathWeight π P N (Fin.init x) *
        P ((Fin.init x) (Fin.last N)) (x (Fin.last (N + 1)))

lemma pathWeight_zero (π : S → ℝ) (P : S → S → ℝ) (x : Fin 1 → S) :
    pathWeight π P 0 x = π (x 0) := rfl

lemma pathWeight_succ (π : S → ℝ) (P : S → S → ℝ) (N : ℕ) (x : Fin (N + 2) → S) :
    pathWeight π P (N + 1) x =
      pathWeight π P N (Fin.init x) *
        P ((Fin.init x) (Fin.last N)) (x (Fin.last (N + 1))) := rfl

lemma pathWeight_nonneg (π : S → ℝ) (P : S → S → ℝ)
    (hπ : ∀ i, 0 ≤ π i) (hP : ∀ i j, 0 ≤ P i j) :
    ∀ (N : ℕ) (x : Fin (N + 1) → S), 0 ≤ pathWeight π P N x
  | 0, x => hπ (x 0)
  | N + 1, x => by
      rw [pathWeight_succ]
      exact mul_nonneg (pathWeight_nonneg π P hπ hP N (Fin.init x)) (hP _ _)

lemma pathWeight_pos (π : S → ℝ) (P : S → S → ℝ)
    (hπ : ∀ i, 0 < π i) (hP : ∀ i j, 0 < P i j) :
    ∀ (N : ℕ) (x : Fin (N + 1) → S), 0 < pathWeight π P N x
  | 0, x => hπ (x 0)
  | N + 1, x => by
      rw [pathWeight_succ]
      exact mul_pos (pathWeight_pos π P hπ hP N (Fin.init x)) (hP _ _)

lemma pathWeight_sum (π : S → ℝ) (P : S → S → ℝ)
    (hProw : ∀ i, ∑ j, P i j = 1)
    (hπsum : ∑ i, π i = 1) :
    ∀ (N : ℕ), ∑ x : Fin (N + 1) → S, pathWeight π P N x = 1
  | 0 => by
      have h := Fintype.sum_equiv (finOneEquiv S)
        (fun x : Fin 1 → S => pathWeight π P 0 x) (fun i : S => π i)
        (by intro x; exact pathWeight_zero π P x)
      rw [show (∑ x : Fin 1 → S, pathWeight π P 0 x) = ∑ i : S, π i from h, hπsum]
  | N + 1 => by
      let e : ((Fin (N + 1) → S) × S) ≃ (Fin (N + 2) → S) := (pathEquiv S (N + 1)).symm
      have h := Fintype.sum_equiv e
        (fun p : (Fin (N + 1) → S) × S =>
          pathWeight π P N p.1 * P (p.1 (Fin.last N)) p.2)
        (fun x : Fin (N + 2) → S => pathWeight π P (N + 1) x)
        (by
          intro p
          simp only [e, pathEquiv, Equiv.symm_symm, Equiv.coe_fn_symm_mk]
          rw [pathWeight_succ]
          simp [Fin.init_snoc, Fin.snoc_last])
      rw [← h]
      rw [Fintype.sum_prod_type]
      have hstep : ∀ y : Fin (N + 1) → S,
          ∑ j : S, pathWeight π P N y * P (y (Fin.last N)) j =
            pathWeight π P N y := by
        intro y
        rw [← Finset.mul_sum, hProw (y (Fin.last N)), mul_one]
      simp_rw [hstep]
      exact pathWeight_sum π P hProw hπsum N

lemma pathWeight_reverse_sum (π : S → ℝ) (P : S → S → ℝ)
    (hπ : ∀ i, 0 < π i)
    (hProw : ∀ i, ∑ j, P i j = 1)
    (hstat : ∀ i, ∑ j, π j * P j i = π i)
    (hπsum : ∑ i, π i = 1) :
    ∀ (N : ℕ), ∑ x : Fin (N + 1) → S,
      pathWeight π (reverseP π P) N x = 1
  | 0 => by
      have h := Fintype.sum_equiv (finOneEquiv S)
        (fun x : Fin 1 → S => pathWeight π (reverseP π P) 0 x) (fun i : S => π i)
        (by intro x; exact pathWeight_zero π (reverseP π P) x)
      rw [show (∑ x : Fin 1 → S, pathWeight π (reverseP π P) 0 x) = ∑ i : S, π i from h, hπsum]
  | N + 1 => by
      have hProw_rev : ∀ i, ∑ j, reverseP π P i j = 1 :=
        fun i => reverseP_row_sum π P hπ hstat i
      let e : ((Fin (N + 1) → S) × S) ≃ (Fin (N + 2) → S) := (pathEquiv S (N + 1)).symm
      have h := Fintype.sum_equiv e
        (fun p : (Fin (N + 1) → S) × S =>
          pathWeight π (reverseP π P) N p.1 * reverseP π P (p.1 (Fin.last N)) p.2)
        (fun x : Fin (N + 2) → S => pathWeight π (reverseP π P) (N + 1) x)
        (by
          intro p
          simp only [e, pathEquiv, Equiv.symm_symm, Equiv.coe_fn_symm_mk]
          rw [pathWeight_succ]
          simp [Fin.init_snoc, Fin.snoc_last])
      rw [← h]
      rw [Fintype.sum_prod_type]
      have hstep : ∀ y : Fin (N + 1) → S,
          ∑ j : S, pathWeight π (reverseP π P) N y * reverseP π P (y (Fin.last N)) j =
            pathWeight π (reverseP π P) N y := by
        intro y
        rw [← Finset.mul_sum, hProw_rev (y (Fin.last N)), mul_one]
      simp_rw [hstep]
      exact pathWeight_reverse_sum π P hπ hProw hstat hπsum N

/-- Marginal of the last vertex under the path law is the stationary `π`. -/
lemma pathWeight_last_marginal [DecidableEq S] (π : S → ℝ) (P : S → S → ℝ)
    (hProw : ∀ i, ∑ j, P i j = 1)
    (hstat : ∀ i, ∑ j, π j * P j i = π i) :
    ∀ (N : ℕ) (i : S),
      ∑ y ∈ (Finset.univ.filter (fun y : Fin (N + 1) → S => y (Fin.last N) = i)),
        pathWeight π P N y = π i
  | 0, i => by
      rw [Finset.sum_filter]
      have h := Fintype.sum_equiv (finOneEquiv S)
        (fun x : Fin 1 → S =>
          if x (Fin.last 0) = i then pathWeight π P 0 x else 0)
        (fun s : S => if s = i then π s else 0)
        (by
          intro x
          simp only [pathWeight_zero, finOneEquiv]
          rfl)
      rw [h]
      rw [Finset.sum_ite_eq']
      simp
  | N + 1, i => by
      let e : ((Fin (N + 1) → S) × S) ≃ (Fin (N + 2) → S) := (pathEquiv S (N + 1)).symm
      have h := Fintype.sum_equiv e
        (fun p : (Fin (N + 1) → S) × S =>
          if p.2 = i then
            pathWeight π P N p.1 * P (p.1 (Fin.last N)) p.2 else 0)
        (fun y : Fin (N + 2) → S =>
          if y (Fin.last (N + 1)) = i then pathWeight π P (N + 1) y else 0)
        (by
          intro p
          simp only [e, pathEquiv, Equiv.symm_symm, Equiv.coe_fn_symm_mk]
          rw [pathWeight_succ]
          by_cases hp : p.2 = i
          · simp [hp, Fin.init_snoc, Fin.snoc_last]
          · simp [hp, Fin.init_snoc, Fin.snoc_last])
      rw [Finset.sum_filter]
      rw [← h]
      rw [Fintype.sum_prod_type]
      simp_rw [Finset.sum_ite_eq']
      simp only [Finset.mem_univ, ite_true]
      -- sum over prefix y of weight * P(last, i)
      have hmarg := pathWeight_last_marginal π P hProw hstat N
      calc
        (∑ y : Fin (N + 1) → S,
            pathWeight π P N y * P (y (Fin.last N)) i)
            = ∑ k : S, (∑ y ∈ (Finset.univ.filter
                  (fun y : Fin (N + 1) → S => y (Fin.last N) = k)),
                  pathWeight π P N y * P k i) := by
              rw [← Finset.sum_fiberwise Finset.univ (fun y : Fin (N + 1) → S => y (Fin.last N))
                (fun y => pathWeight π P N y * P (y (Fin.last N)) i)]
              apply Finset.sum_congr rfl; intro k _
              apply Finset.sum_congr rfl; intro y hy
              rw [(Finset.mem_filter.mp hy).2]
        _ = ∑ k : S, (∑ y ∈ (Finset.univ.filter
                  (fun y : Fin (N + 1) → S => y (Fin.last N) = k)),
                  pathWeight π P N y) * P k i := by
              apply Finset.sum_congr rfl; intro k _
              rw [Finset.sum_mul]
        _ = ∑ k : S, π k * P k i := by
              apply Finset.sum_congr rfl; intro k _
              rw [hmarg k]
        _ = π i := hstat i

lemma reverseP_nonneg (π : S → ℝ) (P : S → S → ℝ)
    (hπ_pos : ∀ i, 0 < π i) (hP0 : ∀ i j, 0 ≤ P i j) (i j : S) :
    0 ≤ reverseP π P i j := by
  unfold reverseP
  exact div_nonneg (mul_nonneg (le_of_lt (hπ_pos j)) (hP0 j i)) (le_of_lt (hπ_pos i))

lemma reverseP_pos_of_ne (π : S → ℝ) (P : S → S → ℝ)
    (hπ_pos : ∀ i, 0 < π i) (hP0 : ∀ i j, 0 ≤ P i j)
    (hP_supp : ∀ i j, P i j ≠ 0 → P j i ≠ 0) {i j : S} (hP : P i j ≠ 0) :
    0 < reverseP π P i j := by
  unfold reverseP
  exact div_pos (mul_pos (hπ_pos j)
    (lt_of_le_of_ne (hP0 j i) (Ne.symm (hP_supp i j hP)))) (hπ_pos i)

lemma pathWeight_reverse_pos_of_ne_zero (π : S → ℝ) (P : S → S → ℝ)
    (hπ_pos : ∀ i, 0 < π i) (hP0 : ∀ i j, 0 ≤ P i j)
    (hP_supp : ∀ i j, P i j ≠ 0 → P j i ≠ 0) :
    ∀ (N : ℕ) (y : Fin (N + 1) → S),
      pathWeight π P N y ≠ 0 → 0 < pathWeight π (reverseP π P) N y
  | 0, y, _hy => by
      simpa [pathWeight_zero] using hπ_pos (y 0)
  | N + 1, y, hy => by
      rw [pathWeight_succ] at hy
      have h1 : pathWeight π P N (Fin.init y) ≠ 0 :=
        fun h => hy (by simp [h])
      have h2 : P ((Fin.init y) (Fin.last N)) (y (Fin.last (N + 1))) ≠ 0 :=
        fun h => hy (by simp [h])
      rw [pathWeight_succ]
      exact mul_pos
        (pathWeight_reverse_pos_of_ne_zero π P hπ_pos hP0 hP_supp N (Fin.init y) h1)
        (reverseP_pos_of_ne π P hπ_pos hP0 hP_supp h2)

/-- Hidden path KL equals `N` times the one-step entropy production `sigmaDTMC`. -/
lemma pathWeight_klDiv_eq [DecidableEq S] (π : S → ℝ) (P : S → S → ℝ)
    (hπ_pos : ∀ i, 0 < π i)
    (hP_pos : ∀ i j, 0 < P i j)
    (hP_row : ∀ i, ∑ j, P i j = 1)
    (hstat : ∀ i, ∑ j, π j * P j i = π i) :
    ∀ (N : ℕ),
      klDiv (pathWeight π P N) (pathWeight π (reverseP π P) N)
        = (N : ℝ) * sigmaDTMC π P
  | 0 => by
      unfold klDiv
      have hzero : ∀ x : Fin 1 → S,
          pathWeight π P 0 x *
            Real.log (pathWeight π P 0 x / pathWeight π (reverseP π P) 0 x) = 0 := by
        intro x
        simp only [pathWeight_zero]
        rw [div_self (hπ_pos (x 0)).ne', Real.log_one, mul_zero]
      simp [hzero]
  | N + 1 => by
      let e : ((Fin (N + 1) → S) × S) ≃ (Fin (N + 2) → S) :=
        (pathEquiv S (N + 1)).symm
      let F : ((Fin (N + 1) → S) × S) → ℝ := fun p =>
        pathWeight π P N p.1 * P (p.1 (Fin.last N)) p.2 *
          Real.log ((pathWeight π P N p.1 * P (p.1 (Fin.last N)) p.2) /
            (pathWeight π (reverseP π P) N p.1 *
              reverseP π P (p.1 (Fin.last N)) p.2))
      let G : (Fin (N + 2) → S) → ℝ := fun x =>
        pathWeight π P (N + 1) x *
          Real.log (pathWeight π P (N + 1) x /
            pathWeight π (reverseP π P) (N + 1) x)
      have hsum := Fintype.sum_equiv e F G (by
        intro p
        simp only [F, G, e, pathEquiv, Equiv.symm_symm, Equiv.coe_fn_symm_mk]
        rw [pathWeight_succ π P N, pathWeight_succ π (reverseP π P) N]
        simp [Fin.init_snoc, Fin.snoc_last])
      have hkl : klDiv (pathWeight π P (N + 1)) (pathWeight π (reverseP π P) (N + 1)) =
          ∑ p : (Fin (N + 1) → S) × S, F p := by
        unfold klDiv
        rw [← hsum]
      rw [hkl]
      rw [Fintype.sum_prod_type]
      -- split the logarithm into prefix and last-step contributions
      have hsplit : ∀ (y : Fin (N + 1) → S) (j : S),
          F (y, j) =
            (pathWeight π P N y * P (y (Fin.last N)) j) *
              (Real.log (pathWeight π P N y / pathWeight π (reverseP π P) N y) +
                Real.log (P (y (Fin.last N)) j /
                  reverseP π P (y (Fin.last N)) j)) := by
        intro y j
        have hw : 0 < pathWeight π P N y :=
          pathWeight_pos π P hπ_pos hP_pos N y
        have hwr : 0 < pathWeight π (reverseP π P) N y :=
          pathWeight_pos π (reverseP π P) hπ_pos
            (fun i j => reverseP_pos π P hπ_pos hP_pos i j) N y
        have hP : 0 < P (y (Fin.last N)) j := hP_pos _ _
        have hPR : 0 < reverseP π P (y (Fin.last N)) j :=
          reverseP_pos π P hπ_pos hP_pos _ _
        have hratio :
            (pathWeight π P N y * P (y (Fin.last N)) j) /
              (pathWeight π (reverseP π P) N y * reverseP π P (y (Fin.last N)) j) =
            (pathWeight π P N y / pathWeight π (reverseP π P) N y) *
              (P (y (Fin.last N)) j / reverseP π P (y (Fin.last N)) j) := by
          field_simp [hw.ne', hwr.ne', hP.ne', hPR.ne']
        have hlog := Real.log_mul (div_pos hw hwr).ne' (div_pos hP hPR).ne'
        simp only [F]
        rw [hratio, hlog]
      simp_rw [hsplit]
      -- sum over last vertex j
      have hinner : ∀ y : Fin (N + 1) → S,
          ∑ j : S,
            (pathWeight π P N y * P (y (Fin.last N)) j) *
              (Real.log (pathWeight π P N y / pathWeight π (reverseP π P) N y) +
                Real.log (P (y (Fin.last N)) j /
                  reverseP π P (y (Fin.last N)) j)) =
          pathWeight π P N y *
              Real.log (pathWeight π P N y / pathWeight π (reverseP π P) N y) +
            pathWeight π P N y *
              ∑ j : S, P (y (Fin.last N)) j *
                Real.log (P (y (Fin.last N)) j / reverseP π P (y (Fin.last N)) j) := by
        intro y
        let A := Real.log (pathWeight π P N y / pathWeight π (reverseP π P) N y)
        let k := y (Fin.last N)
        calc
          ∑ j : S, (pathWeight π P N y * P k j) *
                (A + Real.log (P k j / reverseP π P k j))
              = ∑ j : S,
                  (pathWeight π P N y * A * P k j +
                    pathWeight π P N y *
                      (P k j * Real.log (P k j / reverseP π P k j))) := by
                apply Finset.sum_congr rfl; intro j _; ring
          _ = pathWeight π P N y * A * (∑ j : S, P k j) +
                pathWeight π P N y *
                  ∑ j : S, P k j * Real.log (P k j / reverseP π P k j) := by
                rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
          _ = pathWeight π P N y * A +
                pathWeight π P N y *
                  ∑ j : S, P k j * Real.log (P k j / reverseP π P k j) := by
                rw [hP_row k, mul_one]
      simp_rw [hinner]
      rw [Finset.sum_add_distrib]
      -- first sum is the previous path KL
      have hfirst : (∑ y : Fin (N + 1) → S,
          pathWeight π P N y *
            Real.log (pathWeight π P N y / pathWeight π (reverseP π P) N y)) =
          klDiv (pathWeight π P N) (pathWeight π (reverseP π P) N) := by
        rfl
      -- second sum is sigmaDTMC
      have hsecond : (∑ y : Fin (N + 1) → S,
          pathWeight π P N y *
            ∑ j : S, P (y (Fin.last N)) j *
              Real.log (P (y (Fin.last N)) j / reverseP π P (y (Fin.last N)) j)) =
          sigmaDTMC π P := by
        let Gk : S → ℝ := fun k =>
          ∑ j : S, P k j * Real.log (P k j / reverseP π P k j)
        have hfib := Finset.sum_fiberwise Finset.univ
          (fun y : Fin (N + 1) → S => y (Fin.last N))
          (fun y : Fin (N + 1) → S => pathWeight π P N y * Gk (y (Fin.last N)))
        -- rewrite the left side as a fiber sum over the last state
        calc
          (∑ y : Fin (N + 1) → S,
              pathWeight π P N y *
                ∑ j : S, P (y (Fin.last N)) j *
                  Real.log (P (y (Fin.last N)) j / reverseP π P (y (Fin.last N)) j))
              = ∑ y : Fin (N + 1) → S,
                  pathWeight π P N y * Gk (y (Fin.last N)) := by rfl
          _ = ∑ k : S, (∑ y ∈ (Finset.univ.filter
                (fun y : Fin (N + 1) → S => y (Fin.last N) = k)),
                  pathWeight π P N y * Gk k) := by
                rw [← hfib]
                apply Finset.sum_congr rfl; intro k _
                apply Finset.sum_congr rfl; intro y hy
                rw [(Finset.mem_filter.mp hy).2]
          _ = ∑ k : S, (∑ y ∈ (Finset.univ.filter
                (fun y : Fin (N + 1) → S => y (Fin.last N) = k)),
                  pathWeight π P N y) * Gk k := by
                apply Finset.sum_congr rfl; intro k _
                rw [Finset.sum_mul]
          _ = ∑ k : S, π k * Gk k := by
                apply Finset.sum_congr rfl; intro k _
                rw [pathWeight_last_marginal π P hP_row hstat N k]
          _ = sigmaDTMC π P := by
                unfold sigmaDTMC
                apply Finset.sum_congr rfl; intro k _
                rw [Finset.mul_sum]
                apply Finset.sum_congr rfl; intro j _
                ring
      have hIH := pathWeight_klDiv_eq π P hπ_pos hP_pos hP_row hstat N
      rw [hfirst, hsecond, hIH]
      push_cast
      ring

/-- Deterministic path observation map. -/
def pathObs (g : S → O) (N : ℕ) (x : Fin (N + 1) → S) : Fin (N + 1) → O :=
  fun k => g (x k)

/-- **L2 finite-horizon hidden Markov observed-KL bound.** -/
theorem observed_path_kl_le_sigma [DecidableEq S] [DecidableEq O]
    (π : S → ℝ) (P : S → S → ℝ) (g : S → O)
    (hπ_pos : ∀ i, 0 < π i)
    (hπ_sum : ∑ i, π i = 1)
    (hP_pos : ∀ i j, 0 < P i j)
    (hP_row : ∀ i, ∑ j, P i j = 1)
    (hstat : ∀ i, ∑ j, π j * P j i = π i)
    (N : ℕ) :
    klDiv (push (pathObs g N) (pathWeight π P N))
          (push (pathObs g N) (pathWeight π (reverseP π P) N))
      ≤ (N : ℝ) * sigmaDTMC π P := by
  classical
  have hProw_rev : ∀ i, ∑ j, reverseP π P i j = 1 :=
    fun i => reverseP_row_sum π P hπ_pos hstat i
  have hp_nonneg : ∀ x : Fin (N + 1) → S, 0 ≤ pathWeight π P N x :=
    pathWeight_nonneg π P (fun i => le_of_lt (hπ_pos i))
      (fun i j => le_of_lt (hP_pos i j)) N
  have hq_pos : ∀ x : Fin (N + 1) → S, 0 < pathWeight π (reverseP π P) N x :=
    pathWeight_pos π (reverseP π P) hπ_pos
      (fun i j => reverseP_pos π P hπ_pos hP_pos i j) N
  have hsumP : ∑ x : Fin (N + 1) → S, pathWeight π P N x = 1 :=
    pathWeight_sum π P hP_row hπ_sum N
  have hsumQ : ∑ x : Fin (N + 1) → S, pathWeight π (reverseP π P) N x = 1 :=
    pathWeight_reverse_sum π P hπ_pos hP_row hstat hπ_sum N
  have hdpi := klDiv_push_le (pathObs g N) (pathWeight π P N)
    (pathWeight π (reverseP π P) N) hp_nonneg hq_pos (by rw [hsumP, hsumQ])
  have hkl := pathWeight_klDiv_eq π P hπ_pos hP_pos hP_row hstat N
  rw [hkl] at hdpi
  exact hdpi

/-- Hidden path KL equals `N * sigmaDTMC` for sparse nonnegative `P` with
symmetric support (`P_ij ≠ 0 → P_ji ≠ 0`). -/
lemma pathWeight_klDiv_eq_support [DecidableEq S] (π : S → ℝ) (P : S → S → ℝ)
    (hπ_pos : ∀ i, 0 < π i)
    (hP0 : ∀ i j, 0 ≤ P i j)
    (hP_supp : ∀ i j, P i j ≠ 0 → P j i ≠ 0)
    (hP_row : ∀ i, ∑ j, P i j = 1)
    (hstat : ∀ i, ∑ j, π j * P j i = π i) :
    ∀ (N : ℕ),
      klDiv (pathWeight π P N) (pathWeight π (reverseP π P) N)
        = (N : ℝ) * sigmaDTMC π P
  | 0 => by
      unfold klDiv
      have hzero : ∀ x : Fin 1 → S,
          pathWeight π P 0 x *
            Real.log (pathWeight π P 0 x / pathWeight π (reverseP π P) 0 x) = 0 := by
        intro x
        simp only [pathWeight_zero]
        rw [div_self (hπ_pos (x 0)).ne', Real.log_one, mul_zero]
      simp [hzero]
  | N + 1 => by
      classical
      let e : ((Fin (N + 1) → S) × S) ≃ (Fin (N + 2) → S) :=
        (pathEquiv S (N + 1)).symm
      let F : ((Fin (N + 1) → S) × S) → ℝ := fun p =>
        pathWeight π P N p.1 * P (p.1 (Fin.last N)) p.2 *
          Real.log ((pathWeight π P N p.1 * P (p.1 (Fin.last N)) p.2) /
            (pathWeight π (reverseP π P) N p.1 *
              reverseP π P (p.1 (Fin.last N)) p.2))
      let G : (Fin (N + 2) → S) → ℝ := fun x =>
        pathWeight π P (N + 1) x *
          Real.log (pathWeight π P (N + 1) x /
            pathWeight π (reverseP π P) (N + 1) x)
      have hsum := Fintype.sum_equiv e F G (by
        intro p
        simp only [F, G, e, pathEquiv, Equiv.symm_symm, Equiv.coe_fn_symm_mk]
        rw [pathWeight_succ π P N, pathWeight_succ π (reverseP π P) N]
        simp [Fin.init_snoc, Fin.snoc_last])
      have hkl : klDiv (pathWeight π P (N + 1)) (pathWeight π (reverseP π P) (N + 1)) =
          ∑ p : (Fin (N + 1) → S) × S, F p := by
        unfold klDiv
        rw [← hsum]
      rw [hkl]
      rw [Fintype.sum_prod_type]
      have hsplit : ∀ (y : Fin (N + 1) → S) (j : S),
          F (y, j) =
            (pathWeight π P N y * P (y (Fin.last N)) j) *
              (Real.log (pathWeight π P N y / pathWeight π (reverseP π P) N y) +
                Real.log (P (y (Fin.last N)) j /
                  reverseP π P (y (Fin.last N)) j)) := by
        intro y j
        by_cases hw0 : pathWeight π P N y = 0
        · simp [F, hw0]
        · have hw : 0 < pathWeight π P N y :=
            lt_of_le_of_ne (pathWeight_nonneg π P (fun i => le_of_lt (hπ_pos i)) hP0 N y)
              (Ne.symm hw0)
          have hwr : 0 < pathWeight π (reverseP π P) N y :=
            pathWeight_reverse_pos_of_ne_zero π P hπ_pos hP0 hP_supp N y hw0
          by_cases hP0' : P (y (Fin.last N)) j = 0
          · simp [F, hP0']
          · have hP : 0 < P (y (Fin.last N)) j :=
              lt_of_le_of_ne (hP0 _ _) (Ne.symm hP0')
            have hPR : 0 < reverseP π P (y (Fin.last N)) j :=
              reverseP_pos_of_ne π P hπ_pos hP0 hP_supp hP0'
            have hratio :
                (pathWeight π P N y * P (y (Fin.last N)) j) /
                  (pathWeight π (reverseP π P) N y * reverseP π P (y (Fin.last N)) j) =
                (pathWeight π P N y / pathWeight π (reverseP π P) N y) *
                  (P (y (Fin.last N)) j / reverseP π P (y (Fin.last N)) j) := by
              field_simp [hw.ne', hwr.ne', hP.ne', hPR.ne']
            have hlog := Real.log_mul (div_pos hw hwr).ne' (div_pos hP hPR).ne'
            simp only [F]
            rw [hratio, hlog]
      simp_rw [hsplit]
      have hinner : ∀ y : Fin (N + 1) → S,
          ∑ j : S,
            (pathWeight π P N y * P (y (Fin.last N)) j) *
              (Real.log (pathWeight π P N y / pathWeight π (reverseP π P) N y) +
                Real.log (P (y (Fin.last N)) j /
                  reverseP π P (y (Fin.last N)) j)) =
          pathWeight π P N y *
              Real.log (pathWeight π P N y / pathWeight π (reverseP π P) N y) +
            pathWeight π P N y *
              ∑ j : S, P (y (Fin.last N)) j *
                Real.log (P (y (Fin.last N)) j / reverseP π P (y (Fin.last N)) j) := by
        intro y
        let A := Real.log (pathWeight π P N y / pathWeight π (reverseP π P) N y)
        let k := y (Fin.last N)
        calc
          ∑ j : S, (pathWeight π P N y * P k j) *
                (A + Real.log (P k j / reverseP π P k j))
              = ∑ j : S,
                  (pathWeight π P N y * A * P k j +
                    pathWeight π P N y *
                      (P k j * Real.log (P k j / reverseP π P k j))) := by
                apply Finset.sum_congr rfl; intro j _; ring
          _ = pathWeight π P N y * A * (∑ j : S, P k j) +
                pathWeight π P N y *
                  ∑ j : S, P k j * Real.log (P k j / reverseP π P k j) := by
                rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
          _ = pathWeight π P N y * A +
                pathWeight π P N y *
                  ∑ j : S, P k j * Real.log (P k j / reverseP π P k j) := by
                rw [hP_row k, mul_one]
      simp_rw [hinner]
      rw [Finset.sum_add_distrib]
      have hfirst : (∑ y : Fin (N + 1) → S,
          pathWeight π P N y *
            Real.log (pathWeight π P N y / pathWeight π (reverseP π P) N y)) =
          klDiv (pathWeight π P N) (pathWeight π (reverseP π P) N) := rfl
      have hsecond : (∑ y : Fin (N + 1) → S,
          pathWeight π P N y *
            ∑ j : S, P (y (Fin.last N)) j *
              Real.log (P (y (Fin.last N)) j / reverseP π P (y (Fin.last N)) j)) =
          sigmaDTMC π P := by
        let Gk : S → ℝ := fun k =>
          ∑ j : S, P k j * Real.log (P k j / reverseP π P k j)
        have hfib := Finset.sum_fiberwise Finset.univ
          (fun y : Fin (N + 1) → S => y (Fin.last N))
          (fun y : Fin (N + 1) → S => pathWeight π P N y * Gk (y (Fin.last N)))
        calc
          (∑ y : Fin (N + 1) → S,
              pathWeight π P N y *
                ∑ j : S, P (y (Fin.last N)) j *
                  Real.log (P (y (Fin.last N)) j / reverseP π P (y (Fin.last N)) j))
              = ∑ y : Fin (N + 1) → S,
                  pathWeight π P N y * Gk (y (Fin.last N)) := by rfl
          _ = ∑ k : S, (∑ y ∈ (Finset.univ.filter
                (fun y : Fin (N + 1) → S => y (Fin.last N) = k)),
                  pathWeight π P N y * Gk k) := by
                rw [← hfib]
                apply Finset.sum_congr rfl; intro k _
                apply Finset.sum_congr rfl; intro y hy
                rw [(Finset.mem_filter.mp hy).2]
          _ = ∑ k : S, (∑ y ∈ (Finset.univ.filter
                (fun y : Fin (N + 1) → S => y (Fin.last N) = k)),
                  pathWeight π P N y) * Gk k := by
                apply Finset.sum_congr rfl; intro k _
                rw [Finset.sum_mul]
          _ = ∑ k : S, π k * Gk k := by
                apply Finset.sum_congr rfl; intro k _
                rw [pathWeight_last_marginal π P hP_row hstat N k]
          _ = sigmaDTMC π P := by
                unfold sigmaDTMC
                apply Finset.sum_congr rfl; intro k _
                rw [Finset.mul_sum]
                apply Finset.sum_congr rfl; intro j _
                ring
      have hIH := pathWeight_klDiv_eq_support π P hπ_pos hP0 hP_supp hP_row hstat N
      rw [hfirst, hsecond, hIH]
      push_cast
      ring

/-- L2 finite-horizon hidden-Markov observed-KL bound for sparse nonnegative
`P` with symmetric support. -/
theorem observed_path_kl_le_sigma_support [DecidableEq S] [DecidableEq O]
    (π : S → ℝ) (P : S → S → ℝ) (g : S → O)
    (hπ_pos : ∀ i, 0 < π i)
    (hπ_sum : ∑ i, π i = 1)
    (hP0 : ∀ i j, 0 ≤ P i j)
    (hP_supp : ∀ i j, P i j ≠ 0 → P j i ≠ 0)
    (hP_row : ∀ i, ∑ j, P i j = 1)
    (hstat : ∀ i, ∑ j, π j * P j i = π i)
    (N : ℕ) :
    klDiv (push (pathObs g N) (pathWeight π P N))
          (push (pathObs g N) (pathWeight π (reverseP π P) N))
      ≤ (N : ℝ) * sigmaDTMC π P := by
  classical
  have hp_nonneg : ∀ x : Fin (N + 1) → S, 0 ≤ pathWeight π P N x :=
    pathWeight_nonneg π P (fun i => le_of_lt (hπ_pos i)) hP0 N
  have hq_nonneg : ∀ x : Fin (N + 1) → S,
      0 ≤ pathWeight π (reverseP π P) N x :=
    pathWeight_nonneg π (reverseP π P) (fun i => le_of_lt (hπ_pos i))
      (fun i j => reverseP_nonneg π P hπ_pos hP0 i j) N
  have hq_supp : ∀ x : Fin (N + 1) → S,
      pathWeight π P N x ≠ 0 → 0 < pathWeight π (reverseP π P) N x :=
    fun x hx => pathWeight_reverse_pos_of_ne_zero π P hπ_pos hP0 hP_supp N x hx
  have hsumP : ∑ x : Fin (N + 1) → S, pathWeight π P N x = 1 :=
    pathWeight_sum π P hP_row hπ_sum N
  have hsumQ : ∑ x : Fin (N + 1) → S, pathWeight π (reverseP π P) N x = 1 :=
    pathWeight_reverse_sum π P hπ_pos hP_row hstat hπ_sum N
  have hdpi := klDiv_push_le_support (pathObs g N) (pathWeight π P N)
    (pathWeight π (reverseP π P) N) hp_nonneg hq_nonneg hq_supp
    (by rw [hsumP, hsumQ])
  have hkl := pathWeight_klDiv_eq_support π P hπ_pos hP0 hP_supp hP_row hstat N
  rw [hkl] at hdpi
  exact hdpi

end BlindL2
