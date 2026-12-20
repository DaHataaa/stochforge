# Observed semi-Markov entropy production and hidden dissipation in coarse-grained Markov chains

Draft v0.1 (Project A). This is a working paper blueprint; Lean status is
tracked separately in `docs/PROJECT_A.md` and `lean_l2/README.md`.

## Abstract

We study a finite-state stationary continuous-time Markov chain (CTMC) with a
deterministic partition into observed blocks. Under a checkable renewal /
conditional-entry hypothesis, the observed block process is exactly a
semi-Markov process on directed observed edges with phase-type kernels
`phi_{e,f}(t) = v_{e} exp(t Q_b) r_{f}`. We derive the exact observed-path
relative-entropy rate `R_obs`, prove that it satisfies
`0 <= R_obs <= sigma_hidden`, and identify the deficit
`sigma_cond = sigma_hidden - R_obs` as the conditional hidden entropy production
given the observed path. Equality is characterised by time-reversal symmetry of
the conditional hidden law. The visibility functional
`kappa = R_obs / sigma_hidden` is in `[0,1]`; for the canonical blind-cycle
family it tends to `3(a+b+e)/(3a+4b+3e) in [3/4,1]`, a result already fully
formalised in Lean 4 + Mathlib.

## 1. Setup

Let `S` be finite, `W` a generator (`W_ij >= 0` for `i != j`, `sum_j W_ij = 0`)
with positive stationary distribution `pi`, `sum_i pi_i = 1`, `pi W = 0`.
Let `obs : S -> B` be a deterministic observation to finite blocks `B`. For
block `b`, write `S_b = {i : obs i = b}`, `Q_b = W[S_b, S_b]`, and for `c != b`
let `r_{b,c}(i) = sum_{j in S_c} W_ij`. Define entry fluxes
`mu_{a,b}(i) = sum_{k in S_a} pi_k W_ki`, `J_{a,b} = sum_{i in S_b} mu_{a,b}(i)`,
entry vectors `v_{a,b} = mu_{a,b} / J_{a,b}`, and observed activity
`A_obs = sum_{a != b} J_{a,b}`.

**Renewal hypothesis (rank-one / conditional entry).** For every ordered pair
of distinct blocks `a,b`, and every hidden `k in S_a` with outgoing rates to
`S_b`, the conditional distribution of the entry state in `S_b` given a jump
`a -> b` from `k` is the same vector `v_{a,b}`, independent of `k` and of
earlier history. Equivalently, all nonzero rows of `W[S_a, S_b]` are
proportional. Singleton source blocks satisfy this automatically.

Let `E = {(a,b) : a != b, J_{a,b} > 0}`, `prev(a,b)=a`, `curr(a,b)=b`,
`rev(a,b)=(b,a)`. For compatible `(a,b) -> (b,c)` set
`phi_{(a,b),(b,c)}(t) = v_{a,b} exp(t Q_b) r_{b,c}` and `0` otherwise.

## 2. Main results

### Theorem A1 (Exact semi-Markov reduction)
Under the renewal hypothesis, the stationary observed block process is a
semi-Markov process on edge states `E` with kernels `phi`: waiting times are
phase-type with sub-generator `Q_b`, next observed block is `c` with density
`phi`, and the future depends on the past only through the current directed edge
`(a,b)`.

*Proof sketch.* Apply the strong Markov property at block entry times. The
entry law into `b` from `a` is the fixed vector `v_{a,b}`, and on `S_b` the
hidden chain evolves with sub-generator `Q_b` until absorption into exit block
`c` with rate vector `r_{b,c}`; the semigroup `exp(t Q_b)` gives the kernel.

### Theorem A2 (Normalisation and stationary edge weights)
For every edge `e`, `phi_{e,f} >= 0`, is integrable, and
`sum_f int_0^infty phi_{e,f}(t) dt = 1`. The weights
`rho_e = J_e / A_obs` sum to one and are stationary for the embedded edge chain
`P_{e,f} = int_0^infty phi_{e,f}(t) dt`. The reversed kernel
`psi^R_{e,f}(t) = (rho_{rev f}/rho_{rev e}) phi_{rev f, rev e}(t)` is
row-stochastic.

*Proof sketch.* Nonnegativity follows from positivity of the phase-type
semigroup (or its finite-matrix shift representation); normalisation from
absorption probabilities `v_{a,b} (-Q_b)^{-1} sum_c r_{b,c} = 1`; stationarity
from hidden balance `sum_a J_{a,b} v_{a,b} (-Q_b)^{-1} r_{b,c} = J_{b,c}`.

### Theorem A3 (Exact observed relative-entropy rate)
The exact observed-path KL rate is

```
R_obs = (1/A_obs) sum_{a,b,c} J_{a,b}
          int_0^infty phi_{(a,b),(b,c)}(t)
            log( phi_{(a,b),(b,c)}(t) /
                 ((J_{c,b}/J_{b,a}) phi_{(c,b),(b,a)}(t)) ) dt
```

(compatible triples only). Equivalently `R_obs = semiMarkovRateObs rho rev phi`,
and the finite-path time-reversal identity of the abstract semi-Markov layer
holds exactly.

### Theorem A4 (Data-processing and hidden residual)
For a stationary hidden CTMC satisfying the renewal hypothesis,

```
0 <= R_obs <= sigma_hidden,
sigma_hidden = R_obs + sigma_cond,
```

where `sigma_cond >= 0` is the conditional hidden entropy production given the
observed block path. Equality `R_obs = sigma_hidden` holds iff the conditional
hidden path law given the observed path is invariant under time reversal (no
hidden conditional current).

*Proof.*

1. **Finite-horizon identities.** Fix `T > 0`. Let `P_T` be the law of the
   stationary hidden path `(X_t)_{0<=t<=T}` and `P_T^R` the law of the
   time-reversed path `(X_{T-t})_{0<=t<=T}` (which is a CTMC with generator
   `W^R_{ij} = pi_j W_{ji}/pi_i`). For a CTMC path with jump times
   `0 < t_1 < ... < t_m < T` and states `x_0,...,x_m`, the forward density is
   `pi_{x_0} prod_k W_{x_{k-1},x_k} exp(-q_{x_{k-1}} tau_k)` (times the
   survival factor on the last interval), while the reversed density has the
   same form with `W^R` and `pi`. Their ratio is the product of stationary flux
   ratios along jumps; therefore
   `D(P_T || P_T^R) = T * sigma_hidden` (equivalently, for the Poissonized
   skeleton with `N` uniformization steps, `D = N * sigmaDTMC(P_lambda)` and
   `sigmaCTMC(W) = lambda * sigmaDTMC(P_lambda)`; this identity is already
   formalised in Lean in `CTMC.lean` / `CTMCIntegral.lean`).

2. **Pushforward by observation.** Let `Q_T = obs_* P_T`. Because reversal
   commutes with the deterministic block map, the time-reversed observed path
   law is `Q_T^R = obs_* P_T^R`. By Theorem A1–A3 the reversed observed
   process is again semi-Markov with reversed kernels `psi^R`; hence
   `lim_{T->infty} (1/T) D(Q_T || Q_T^R) = R_obs` (the renewal-reward theorem
   for the finite-state edge chain; boundary terms at `0,T` are `O(1)`).

3. **Data processing.** Deterministic pushforward can only decrease relative
   entropy, and the standard entropy chain rule for regular conditional laws
   gives
   `D(P_T || P_T^R) = D(Q_T || Q_T^R) + E_{Q_T}[D(P_T(.|Q_T) || P_T^R(.|Q_T))]`.
   Equivalently the conditional KL term is nonnegative. Dividing by `T` and
   taking `T -> infty` yields
   `sigma_hidden = R_obs + sigma_cond` with
   `sigma_cond = liminf_{T->infty} (1/T) E[D(P_T(.|Q_T) || P_T^R(.|Q_T))] >= 0`,
   hence `0 <= R_obs <= sigma_hidden`.

4. **Equality.** `R_obs = sigma_hidden` iff the conditional KL term has zero
   rate, i.e. the conditional hidden path law given the observed block path is
   invariant under time reversal (no hidden conditional current). This is
   automatic for singleton observations (fully observed) and for reversible
   hidden chains; it fails for the canonical blind-cycle model, where the
   invisible internal `3 -> 4` transition produces positive residual
   dissipation.

For the canonical blind-cycle model the already formalised Lean asymptotic
theorems give
`R_obs / log(1/rho) -> A_obs`, `sigma_hidden / log(1/rho) -> A_hidden`, and
`A_hidden - A_obs = pi_3^0 c`; therefore
`sigma_cond / log(1/rho) -> pi_3^0 c`, the leading flux of the invisible
internal edge. This refinement is formally proved in Lean in
`LeanL2/ProjectACanonical.lean` (`canonical_residual_div_log_tendsto`).

### Theorem A5 (Visibility functional)
Whenever `sigma_hidden > 0`, define `kappa = R_obs / sigma_hidden`. Then
`0 <= kappa <= 1`. For the canonical blind-cycle family, the already
Lean-verified theorem gives `kappa = 3(a+b+e)/(3a+4b+3e) in [3/4,1]` in the
limit `rho -> 0`.

### Proposition A6 (Two-block shielding)
If the observation has exactly two blocks `A,B`, then every renewal-lumpable
hidden CTMC has `R_obs = 0`, even when `sigma_hidden > 0`. Consequently
`kappa = 0` and the whole hidden dissipation is invisible to observed-path
time reversal.

*Proof sketch.* With two blocks, the observed process alternates
`A,B,A,B,...`; each block has a fixed entry distribution and fixed waiting-time
distribution (by renewality), and successive waiting times are independent.
The stationary alternating renewal process is invariant under time reversal
(reversing a sequence of i.i.d. pairs leaves its law unchanged). Algebraically,
the edge set is `{AB, BA}`, the embedded chain is deterministic alternation,
and hidden flux balance gives `J_{AB} = J_{BA}`; the reversed kernel on each
edge is the same kernel scaled by `J_rev/J`, so the flux formula / KL rate
vanishes identically.

## 3. Examples and numerical validation

The Python module `sttools.semimarkov` implements the general reduction
(`semimarkov_reduction`) and the dissipation report
(`observed_dissipation_report`). Tests cover:

* identity observation: `R_obs = sigma_hidden`, `residual = 0`;
* reversible hidden chains: `R_obs = 0`, `residual = sigma_hidden = 0`, kappa
  reported as undefined (`None`);
* canonical blind-cycle regression `R_obs/sigma = 0.971600...`;
* rank-one multi-state adjacent blocks (blocks of sizes `[2,2]`, `[2,3]`,
  `[3,2]`, `[1,3,2]`): flux weights match the embedded stationary chain,
  `0 <= R_obs <= sigma_hidden`, residual nonnegative;
* two-block models `[1,2]`, `[2,1]`, `[2,2]` exhibit `R_obs approx 0` and
  `residual approx sigma_hidden > 0` (Proposition A6);
* non-renewal partitions raise `SemiMarkovError`.

## 4. Formalisation status

Lean 4 + Mathlib formalises the abstract semi-Markov path reversal layer, the
canonical blind-cycle model and its full `rho -> 0` visibility theorem
(`canonicalRObs_div_sigma_tendsto`), and the general finite matrix-exponential
positivity and phase-type kernel nonnegativity layer
(`LeanL2/ObservedReduction.lean`). The abstract two-edge core of Proposition A6 is also formalised in `LeanL2/ProjectATwoBlock.lean` (`edgeKLIntegral_two_eq_zero`, `semiMarkovRateObs_two_eq_zero`). The exact finite-horizon residual decomposition (fiberwise chain rule,
`observed_path_kl_eq_hidden_minus_residual`, nonnegativity of the residual) is
formalised in `LeanL2/ProjectADissipation.lean`; the continuous-time rate limit
is proved above and will be linked to the skeleton/uniformization layer next.


## 5. Visibility scan (deterministic numerical artefact)

The script `examples/project_a_visibility_scan.py` scans 36 random rank-one
renewal-lumpable models across block-size profiles `[1,2]`, `[2,1]`, `[2,2]`,
`[1,3]`, `[3,1]`, `[1,2,1]`, `[2,1,1]`, `[1,1,2]`, `[2,2,2]` (4 trials each)
and writes `results/project_a/visibility_scan.json`.

Summary:

* 20 two-block records: `max |R_obs| = 0.0` (Proposition A6);
* all records satisfy data processing (`R_obs <= sigma_hidden`) and
  nonnegative residual;
* multi-block (`>= 3` blocks) visibility ranges from `kappa approx 0.00105`
to `kappa approx 0.96894`, showing that visibility can be arbitrarily small
already with three blocks, while the canonical blind-cycle family is confined
to `kappa in [3/4,1]`.
