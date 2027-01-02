# Project A — observed semi-Markov entropy production for general hidden CTMCs

Status (2027-01-02, `stochforge` v1.106.0): Project A preprint v1.8.16 is
arXiv-ready (`paper/arxiv/`, `paper/project_a_arxiv.zip`); Theorems A1–A16,
Proposition A17, Theorem A18 and Theorem A19 are proved. The uniform
strict gap over all finite lifts (A19) is closed via the symmetric tilt
\(\theta=-1/2\), Loewner complete monotonicity of the affinity matrix, and an
exact rational determinant certificate. Lean core covers A1–A16 (148 audited
declarations); A18/A19 are paper-level/computer-assisted exact rational
statements.

## Goal

Replace the single canonical 5-state blind-cycle calculation by a general
theory of dissipation visible through a block partition of a finite-state
stationary hidden CTMC:

1. exact semi-Markov reduction of the observed block process;
2. exact phase-type/flux formula for the observed relative-entropy rate
   `R_obs` (Theorem A3);
3. data-processing / residual decomposition
   `sigma_hidden = R_obs + sigma_cond`, hence `0 <= R_obs <= sigma_hidden`
   (Theorem A4);
4. visibility functional `kappa = R_obs / sigma_hidden`, equality cases and
   examples; the canonical blind cycle is one corollary.

## Setup

* Hidden finite state space `S = Fin n`, generator `W` (off-diagonal >= 0,
  row sums 0), irreducible with stationary `pi > 0`, `sum_i pi_i = 1`,
  `pi W = 0`.
* Finite set of observed blocks `B`, deterministic observation
  `obs : S -> B`. For block `b`, let `S_b = {i : obs i = b}`.
* Block sub-generator `Q_b = W[S_b, S_b]` (diagonal includes exits).
* Exit-rate vector from block `b` to distinct block `c`:
  `r_{b,c}(i) = sum_{j in S_c} W[i,j]`, `i in S_b`.
* Entry flux and entry distribution for `a -> b`:
  `mu_{a,b}(i) = sum_{k in S_a} pi_k W[k,i]`,
  `J_{a,b} = sum_{i in S_b} mu_{a,b}(i)`,
  `v_{a,b}(i) = mu_{a,b}(i) / J_{a,b}` when `J_{a,b} > 0`.
* Observed activity `A_obs = sum_{a != b} J_{a,b}`.
* Directed observed edges `E = {(a,b) : a != b, J_{a,b} > 0}`;
  `prev(a,b)=a`, `curr(a,b)=b`, reversal `rev(a,b)=(b,a)`.

## Renewal / conditional-entry hypothesis

A partition is **rank-one renewal-lumpable** if for every ordered pair of
distinct blocks `a,b` and every `k in S_a` with positive transition rate into
`b`, the conditional distribution of the entry state in `b` given a jump
`a -> b` from hidden state `k` is a fixed vector `v_{a,b}` independent of `k`
(and hence of earlier history). Equivalently, all nonzero rows of the
off-diagonal block matrix `W[S_a, S_b]` are proportional to one vector.

For singleton blocks `S_a = {k}` this is automatic. The canonical blind-cycle
model satisfies it (`A = {1}`, `B = {0}`, `D = {3,4}`; only `A->D` and
`B->D` enter the non-singleton block `D`, and both source blocks are
singletons). More generally this is a checkable sufficient condition; the
Python module `stochforge.semimarkov` verifies it numerically.

Under this hypothesis the observed block process is a time-homogeneous
Markov-renewal process on `E` with phase-type kernels

    phi_{(a,b),(b,c)}(t) = v_{a,b} exp(Q_b t) r_{b,c},   t > 0,

and zero for incompatible pairs `(curr e != prev f)`.

## Theorems targeted by Project A

### A1. Exact semi-Markov reduction
Under the renewal hypothesis, the observed block process is a stationary
semi-Markov process on edge states `E` with kernels `phi` above. (Strong
Markov property at entry times + phase-type semigroup.)

### A2. Kernel and flux algebra
* `phi_{e,f}(t) >= 0`, integrable on `(0,infty)`.
* `sum_f int_0^infty phi_{e,f}(t) dt = 1`.
* Stationary edge weights `rho_e = J_e / A_obs` sum to 1 and are stationary
  for the embedded chain `P_{e,f} = int_0^infty phi_{e,f}(t) dt`.
* The abstract reversed kernel `psi^R` is row-stochastic. (The abstract
  finite-edge layer is already formalised in Lean:
  `SemiMarkovHidden.lean` + `PhaseType.lean`.)

### A3. Exact observed relative-entropy rate
For the stationary semi-Markov edge process,

    R_obs = (1/A_obs) * sum_{a,b,c} J_{a,b} *
      int_0^infty phi_{(a,b),(b,c)}(t) *
        log( phi_{(a,b),(b,c)}(t) /
             ((J_{c,b}/J_{b,a}) * phi_{(c,b),(b,a)}(t)) ) dt

(compatible triples only). Equivalently `R_obs = semiMarkovRateObs rho rev phi`,
and the exact finite-path reversal identity of `SemiMarkovHidden.lean` applies.

### A4. Data-processing inequality and residual decomposition
* `0 <= R_obs <= sigma_hidden`.
* Chain rule:
  `sigma_hidden = R_obs + sigma_cond`,
  where `sigma_cond >= 0` is the hidden conditional entropy production given
  the observed block path.
* Equality `R_obs = sigma_hidden` iff the conditional hidden path law given
  the observed block path is time-reversal symmetric (no hidden conditional
  current). Sufficient examples: singleton observations (fully observed),
  reversible hidden chains, or zero hidden conditional current.
* For the canonical blind-cycle model in `rho -> 0`, the leading residual
  rate is the invisible internal `3 -> 4` flux `pi_3^0 c`, matching
  `A_hidden - A_obs`.

### A5. Visibility functional and examples
* `kappa = R_obs / sigma_hidden in [0,1]` when `sigma_hidden > 0`.
* Canonical blind-cycle corollary:
  `kappa = 3(a+b+e)/(3a+4b+3e)`, `3/4 <= kappa <= 1`, already proved in Lean
  (`ObservedAsymptotics.lean`, `BlindCycle.lean`).
* Further examples: multi-state blocks with singleton neighbours, blocks
  coupled to reversible hidden chains, and networks with small residual
  dissipation.

## Python prototype (M0–M1)

`stochforge/semimarkov.py` already implements the exact reduction and quadrature
of `R_obs`; Project A extends it to expose the structural data:

* `semimarkov_reduction(W, mapping)` returns blocks, edges, survival data,
  entry vectors `v_{a,b}`, exit vectors `r_{b,c}`, sub-generators `Q_b`,
  fluxes `J_e`, edge weights `rho_e`, mean waiting times and diagnostics;
* `observed_kl_rate_semimarkov(W, mapping)` returns `rate`, `sigma_hidden` and
  `residual = sigma_hidden - rate` diagnostics;
* tests validate `0 <= R_obs <= sigma_hidden`, residual >= 0, equality for
  singleton observations and reversible chains, and non-examples raising
  `SemiMarkovError`.

## Lean plan (M2+)

Planned new files:

* `LeanL2/ObservedReduction.lean`: general finite matrix-exponential
  positivity for Metzler generators via shift `Q + B I` and nonnegative series;
  entry/exit vectors, kernel `phi`, nonnegativity/integrability/normalisation,
  flux stationarity for finite block systems.
* `LeanL2/ObservedDissipation.lean`: finite/skeleton data-processing core and
  residual decomposition; continuous-time limit on paper if needed.
* Canonical corollaries remain in `CanonicalSemiMarkov.lean` /
  `ObservedAsymptotics.lean`.

Full verification gate: `python scripts/verify_all.py` (tests, Lean build,
axiom audit standard axioms only, no `sorry`/`admit`).

## Progress log

- M0–M1 (v1.11.0): blueprint, `semimarkov_reduction`, residual diagnostics, tests, README restructure.
- M2a (v1.12.0): `LeanL2/ObservedReduction.lean` — general finite-dimensional matrix exponential shift/positivity/diagonal lower bound and `phaseKernelGen_nonneg_of_shift`; audited in `Axioms.lean`.
- M2b (v1.13.0): general block-observation data in `ObservedReduction.lean` (`obsBlockSubGenerator`, `obsEntryFlux`, `obsEntryVec`, `obsExitVec`, `obsEdgeKernel`) with nonnegativity lemmas and `obsEdgeKernel_nonneg_of_shift`; Lean audit updated.
- M3 (v1.14.0): `observed_dissipation_report` and random rank-one multi-block tests; paper draft `paper/project_a.md` with Theorems A1–A5 and proof sketches.
- M4a (v1.15.0): `ProjectACanonical.lean` proves `canonical_residual_activity` and `canonical_residual_div_log_tendsto : (sigma - R_obs)/log(1/rho) -> pi_3^0 c`; paper A4 proof expanded with finite-horizon chain rule and residual asymptotics; Python test for residual scaling.
- A5/A6 (v1.16.0): two-block shielding proposition (for any renewal-lumpable
  two-block observation R_obs = 0 even with sigma_hidden > 0, hence kappa = 0);
  Python test for sizes [1,2], [2,1], [2,2], [1,3]; paper updated.
- A6 Lean (v1.17.0): `ProjectATwoBlock.lean` proves `edgeKLIntegral_two_eq_zero` and
  `semiMarkovRateObs_two_eq_zero` for a two-edge semi-Markov system with equal weights and
  swapped reversal; abstract core of two-block shielding, audited in `Axioms.lean`.
- M4b (v1.18.0): `ProjectADissipation.lean` formalises the exact finite-horizon
  conditional residual decomposition (`fiberKL`, `klDiv_eq_push_add_sum_fiberKL`,
  `observed_path_kl_residual_decomp`, `observed_path_residual_nonneg`,
  `observed_path_kl_eq_hidden_minus_residual`).
- A5 scan (v1.19.0): deterministic `examples/project_a_visibility_scan.py` and
  `results/project_a/visibility_scan.json`; 36 models, 20 two-block with R_obs=0,
  multi-block kappa range 0.00105..0.96894, all data-processing/residual checks pass.
- M4c (v1.20.0): `ProjectASkeleton.lean` connects finite residual decomposition to
  uniformization: `observed_skeleton_kl_residual_decomp` and
  `observed_skeleton_residual_nonneg`.
- M4d (v1.21.0): sparse-support residual decomposition: `fiberKL_nonneg_support`,
  `observed_path_residual_nonneg_support`, `observed_path_kl_eq_hidden_minus_residual_support`,
  `observed_skeleton_kl_residual_decomp_support`, `observed_skeleton_residual_nonneg_support`.
- M4e (v1.22.0): `ProjectAResolvent.lean` proves general resolvent-form normalisation
  and stationarity: `sum_obsEmbeddedP_eq_one`, `obsEdgeWeight_stationary`,
  `sum_obsEdgeWeight_eq_one`, plus flux/exit sum identities.
- Paper draft v1.0 (v1.23.0): `paper/project_a.md` expanded to a full draft
  (abstract, intro/contributions, full setup, Theorems A1-A6 with proofs,
  canonical blind-cycle section, visibility scan, Lean verification status,
  discussion/limitations, appendices and references).
- A7 (v1.24.0): three-block complete shielding theorem: explicit family with
  blocks A={0}, B={1}, D={2,3}, state-independent exits from D, reversible block
  dynamics and irreversible internal hidden cycle; R_obs=0, sigma_hidden>0, kappa=0.
  Paper updated and Python test `test_three_block_complete_shielding_explicit_family`.
- A8 (v1.25.0): `ProjectAReversible.lean` proves reversible-law zero-rate
  (`edgeKLIntegral_eq_zero_of_revKernel_eq`, `semiMarkovRateObs_eq_zero_of_revKernel_eq`);
  `ProjectADissipation.lean` proves injective-observation equality case
  (`fiberKL_of_injective`, `sum_fiberKL_eq_zero_of_injective`, `observed_path_kl_eq_hidden_of_injective`).
- A9 (v1.26.0): same observed three-block semi-Markov law admits hidden realizations
  with sigma_hidden=0 (reversible lift) and with sigma_hidden arbitrarily large
  (alpha->infty), while R_obs=0 is fixed; universal lower bound sharp, no finite upper bound.
- A10 (v1.27.0): Theorem A10 observed dissipation hierarchy: exact split
  R_obs = R_edge + R_time, 0 <= R_edge <= R_obs <= sigma_hidden; Python API
  `observed_rate_decomposition`, scan timing fields, `ProjectATiming.lean` Lean
  layer (edgeChainKL_nonneg, edgeChainRate_nonneg, zero-rate detailed-balance case).
- A11 (v1.28.0): complete shielding for every block count k>=2; reversible lift with
  sigma_hidden=0 and non-reversible lifts with sigma_hidden->infinity at the same observed
  reversible law; Python test k=2..6. Lean `ProjectATransparent.lean` proves the general
  transparent-block exponential kernel `phaseKernelGen_transparent` and row-sum identities
  for matrix exponentials (`sum_row_exp_eq_exp_of_row_sum`, `sum_row_exp_eq_exp_of_row_sum_neg`).
- A12 (v1.29.0): exact endpoint characterizations: R_obs=0 iff phi^R=phi a.e.;
  R_obs=sigma_hidden iff conditional hidden reversibility; kappa=0/1 equivalences;
  both endpoints attainable for every k>=2. Added deterministic hidden-dissipation
  scan (`examples/project_a_hidden_dissipation_scan.py`, 20 models, k=2..5).
- A13 (v1.30.0): exact logarithmic divergence of hidden entropy production in the
  three-block unbounded family A9: sigma_hidden(alpha) = (13/36) log alpha +
  (9 log 3 - 4 log 2)/36 + o(1); paper proposition and Python asymptotic test.
- Paper draft v1.1 (v1.30.0): paper integrated Theorems A7-A12, Proposition A13,
  hidden-dissipation scan, timing decomposition and updated Lean/status counts; header
  and README synchronised to stochforge v1.30.0.
- A14 (v1.31.0): full visibility spectrum theorem: for fixed irreversible observed
  law (4-cycle with transparent block D), R_obs=(p-q)log(p/q)>0 fixed; hidden lifts
  realize sigma_hidden in [R_obs,+infinity), kappa in (0,1]. Sharp minimum at
  alpha*=beta*v2/v1 with sigma=R_obs; sigma=(p+q)v1/4 log alpha+O(1). Added Python
  test and full-spectrum records in hidden_dissipation_scan.json.
- Manuscript v1.3 / v1.32.0: full proof audit corrections (A2 row-sum index,
  A6 proof wording, A7 current 1/72, A10 edge-chain kernel formula and
  reversibility condition, A11 leaf-rescaling argument, A12 KL grouping); two
  deterministic figures; article built in MD/LaTeX/HTML/DOCX/PDF via Pandoc +
  Word (`paper/build_article.py`); article artefact test added.
- Inverse-probe (v1.33.0): `examples/project_a_inverse_probe.py` -> `results/project_a/inverse_probe.json`. Canonical default: R_obs=6.766329, sigma_orig=6.964110, min in 2-state D similarity family=6.956897 (gap=0.190568); transparent 2-state extensions do not lower below this; scan gaps positive; A14 gap ~1e-16. Artifact test added.
- A15 (v1.34.0): strict gap / non-attainment theorem for canonical observed law:
  for any finite hidden lift with a,b,c,d,rho>0 and rho != 1, sigma_cond > 0 and
  sigma_hidden > R_obs. Conditionally reversible hidden paths would force
  H_AB(t)/H_BA(t) constant; the Wronskian at t=0 equals a*b*c*d*rho*(1-rho)/(a+b)
  != 0. Lean `ProjectAStrictGap.lean` audited; quantitative uniform gap remains open;
  notes in `paper/project_a_strict_gap_notes.md`.
- Manuscript v1.4 (v1.35.0): Theorem A15 integrated into the main article
  (abstract, contributions, proof, numerical probe paragraph, Lean section,
  discussion/open uniform-gap statement); article rebuilt in MD/LaTeX/HTML/DOCX/PDF
  (24-page PDF), validated; counts 213 tests / 145 audited axioms.
- A16 (v1.36.0): characterization of residual-free Markov-renewal lifts: block
  detailed balance + entry/exit factorization; non-Markov tight example with
  residual ~7e-18; Lean ProjectATightness.lean; article v1.5 rebuilt.
- A17 / A18 / Open Problem A19 (v1.37.0): general block normal form for finite
  positive realizations (`BD^pC=0`), exact structure and stochastic weak lumping
  for the `C=0` class, counterexample to entropy monotonicity of weak lumping,
  exact convexity-defect identity for `sigma_cond`; certified outward-rounded
  interval lower bound `sigma_hidden >= R_obs + 0.1799` for the entire two-state
  realization class (`results/project_a/two_state_certificate.json`, 3,983,838
  certified boxes, 0 unresolved); Open Problem A19 states precisely the missing
  uniform positive-realization reduction for arbitrary finite hidden dimension;
  manuscript v1.6 rebuilt in five formats and validated.
- Theorem A19 (v1.38.0): uniform strict gap for all finite Markov-renewal
  lifts proved. Symmetric tilt \(\theta=-1/2\) gives PSD \(Q(-1/2)\); the
  \(2\times2\) affinity matrix \(S(t)\) is Loewner completely monotone; the
  hypothetical limit \(S^*(t)\) with off-diagonal \(\sqrt{H_{AB}H_{BA}}\)
  fails at \(k=4,t=0\) by the exact rational determinant
  \(-19013141023389858065568655756875554259743/45000000000000000000000000000000000000000000000<0\).
  Certificate `examples/project_a_uniform_gap_certificate.py`; manuscript
  v1.7 updated and rebuilt.
- Preprint v1.8 / v1.39.0: arXiv-ready article (`paper/arxiv/main.tex`,
  `paper/arxiv/metadata.txt`, `paper/project_a_arxiv.zip`), author metadata,
  publication-style references and data/code availability section; repository
  caches cleaned and arXiv bundle script `paper/build_arxiv.py` added.
- Preprint v1.8.1 / v1.39.1: reviewer revisions — portable clone instructions
  in Section 6.3, numbered in-text `\cite{...}` references throughout the
  introduction and at the first phase-type mention, embedded LaTeX
  `thebibliography` with 12 keyed entries, and Proposition A13 renamed to
  Corollary A9.1 to restore logical theorem order without renumbering others.
- Preprint v1.8.2 / v1.39.2: author metadata updated to Danila Hatuncev,
  affiliation Ryazan State Radio Engineering University; LICENSE, arXiv
  metadata, article formats and package metadata synchronized.
- Preprint v1.8.3 / v1.47.0: corrected time-normalisation in the flux form of
  Theorem A3 (removed spurious `1/A_obs` factor; using `m A_obs = 1` gives
  the flux weights `J_e`); rebuilt all Project A formats and arXiv bundle;
  synchronized with the Project B release.
- Preprint v1.8.4 / v1.94.0: editorial refactor for narrative clarity:
  at-a-glance result map, staged contributions, grouped theorem subsections
  (3.1-3.7 and 4.3), numerical subsection map (5.1-5.3), and synchronized
  theorem/Lean/artifact cross-references; rebuilt all formats and arXiv bundle.
- Preprint v1.8.5 / v1.95.0: synchronized release tag and code metadata with the
  quantum-computing groundwork release (`stochforge.quantum`,
  `docs/QUANTUM_PLAN.md`); article content unchanged.
- Preprint v1.8.6 / v1.96.0: synchronized release tag with the quantum WP1
  pilot, CP-divisibility/BLP diagnostics, five-qubit syndrome extraction and
  `docs/QUANTUM_RESULTS.md`; article content unchanged.
- Preprint v1.8.7 / v1.97.0: synchronized release tag with the WP2 logical
  channel tomography atlas, exact distance-3 rotated surface-code certificate
  and Qiskit cross-validation bank; article content unchanged.
- Preprint v1.8.8 / v1.98.0: synchronized release tag with the WP3 quantum
  thermodynamic entropy budgets, coherence residual and detailed-balance
  diagnostics; article content unchanged.
- Preprint v1.8.9 / v1.99.0: synchronized release tag with WP4 CPTP projection
  and finite-shot tomography robustness, WP2 non-Markovian telegraph QEC
  revivals, and WP6 local-lab quantum API/UI integration; article content
  unchanged.
- Preprint v1.8.10 / v1.100.0: synchronized release tag with the WP2
  circuit-level surface-code memory benchmark and dimension-generic CPTP
  projection check; article content unchanged.
- Preprint v1.8.11 / v1.101.0: synchronized release tag with the WP1
  extended projected-kernel scan, WP2 collective telegraph QEC benchmark and
  WP3 coherent two-bath thermal bridge; article content unchanged.
- Preprint v1.8.12 / v1.102.0: synchronized release tag with the WP1
  vectorized big-bank witness scan and lab summary update; article content
  unchanged.
- Preprint v1.8.13 / v1.103.0: synchronized release tag with the WP1
  derivative-free optimized searches (3-level and dim-2 families, negative
  result) and lab summary update; article content unchanged.
- Preprint v1.8.14 / v1.104.0: synchronized release tag with the WP4
  general-dimension (qutrit) process tomography benchmark and lab summary
  update; article content unchanged.
- Preprint v1.8.15 / v1.105.0: synchronized release tag with the WP2
  circuit-level idle-noise surface-code benchmark and lab summary update;
  article content unchanged.
- Preprint v1.8.16 / v1.106.0: synchronized release tag with the formal
  quantum theorem ledger (`docs/QUANTUM_THEOREMS.md`), exact closed-form and
  leading-order certificates; article content unchanged.
