# Project B - symmetric-tilt Loewner obstructions for general semi-Markov laws

Status (2027-01-02, `stochforge` v1.106.0): Project B preprint v1.60 is
arXiv-ready (`paper/arxiv_b/`, `paper/project_b_arxiv.zip`, 47 pages).
Infrastructure for exact symmetric-tilt derivative/block-Hankel certificates
is implemented in `stochforge/symmetric_tilt.py`; probe artifact is
`results/project_b/symmetric_tilt_probe.json`. Project B is a second paper,
separate from Project A.

## Goal

Turn the symmetric-tilt argument of Theorem A19 from a canonical blind-cycle
proof into a general obstruction theory for finite Markov-renewal lifts of
observed semi-Markov laws.

Given a block `D` with finite phase-type realization
\(H_{ac}(t)=v_a e^{tQ}r_c\), \(a,c\in I_D\), define the limiting
symmetric-tilt matrix
\[
M_{aa}(t)=H_{aa}(t),\qquad
M_{ac}(t)=\sqrt{H_{ac}(t)H_{ca}(t)}\quad(a\ne c).
\]
If finite lifts of the observed law can approach the data-processing bound,
\(\sigma_{\mathrm{cond}}\to0\), then \(M(t)\) must be completely monotone in
Loewner order. Equivalently, for every \(k\ge0\)
\[
(-1)^k M^{(k)}(t)\succeq0,
\]
and every block Hankel matrix of derivatives at \(0\) must be positive
semidefinite. Failure of either test gives an exact/rational certificate of
a uniform positive gap above \(R_{\mathrm{obs}}\).

## Theorem targets

1. **General block obstruction.** Prove the necessary Loewner complete
   monotonicity of \(M\) for an arbitrary finite observed block with arbitrary
   finite incident port set, under Hypothesis R and the residual decomposition
   of Project A. This includes the boundary-support version (Theorem B1b) for
   kernels that vanish at \(t=0\) but are positive on \((0,\infty)\).
2. **Finite certificates.** Derive the derivative and block-Hankel tests as
   explicit finite algebraic obstructions; formulate the scalar diagonal
   corollary: if any observed diagonal kernel \(H_{aa}(t)\) is not completely
   monotone, then the observed law has a uniform gap.
3. **Openness/robustness.** Show that a strict negative certificate persists
   under small perturbations of the observed kernels; on compact parameter
   boxes separated from degeneracies, the gap is uniform over the box.
4. **New examples.** Produce certified uniform gaps for non-canonical laws
   (multi-port blocks, other cycles, parameter families), beyond the Wronskian
   mechanism of Theorem A15.

## Already observed (v1.45.0 probe)

The general certificate reproduces the original A19 determinant at order 4.
It also detects a strictly earlier scalar obstruction for the canonical block:
\[
H_{AA}(0)H_{AA}''(0)-H_{AA}'(0)^2
=-\frac{25066932883}{312500000000000000000}<0.
\]
Thus `H_AA` itself is not completely monotone, and the canonical uniform-gap
conclusion already follows from the scalar diagonal corollary (Corollary B3)
at Hankel order 1.  This scalar certificate and the original matrix
certificate are both included in preprint v1.0.

The scalar route is not universal: symbolic computation shows the diagonal
Hankel minor has a sign-changing factor.  At
\((a,b,c,d,\rho)=(1,1,1,2,1/4)\) both diagonal order-1 Hankel minors are
positive, and all matrix derivative PSD tests through order 6 pass, yet the
full matrix block-Hankel test fails at order 1 with exact minor \(-9/1024\).
Thus the off-diagonal/matrix block-Hankel criterion is genuinely needed.

The rational probe certifies six additional points of the canonical parameter
family (including \(\rho=1/4\), \(\rho=1/8\), \(\rho=4\), and a non-square
initial radical case) with exact negative principal minors, and a 15-point
rational neighborhood of the default (`a in {4/5,17/20,9/10,19/20,24/25}`,
`b=1-a`, `c in {1/2,1,3/2}`, `d=1`, `rho=1/10000`) is also certified exactly.

A genuinely non-canonical three-port example is certified as well: all three
diagonal kernels are completely monotone, but the ports-(1,2) minor of
\(M(0)\) equals \(-1/512<0\).  The block embeds in a concrete five-state hidden
CTMC with `R_obs ~ 0.04806`, `sigma_hidden ~ 0.11866`, residual `~ 0.07060`.
This confirms that the matrix test is strictly stronger than diagonal tests.

## Tools implemented

* `stochforge/symmetric_tilt.py`
  - `observed_kernel_derivatives`: exact \(H^{(k)}(0)=VQ^kR\);
  - `symmetric_tilt_derivatives`: exact/symbolic derivatives of \(M(t)\);
  - `principal_minor_psd_check`: exact PSD test via all principal minors;
  - `block_hankel_matrix`, `scalar_hankel_matrix`: Hankel obstructions;
  - `build_symmetric_tilt_certificate`: JSON-serializable certificate.
* `examples/project_b_symmetric_tilt_probe.py` ->
  `results/project_b/symmetric_tilt_probe.json`.
* `examples/project_b_canonical_box_certificate.py` ->
  `results/project_b/canonical_box_certificate.json`: exact rational box
  certificate `a in [4/5,1]`, `b in [1/10,1/5]`, `c in [1,3/2]`,
  `d in [9/10,1]`, `rho in [1/10000,1/1000]`, proving `F1 >= 27597/50000 > 0`
  and `F2 <= -1/125 < 0`, hence uniform scalar Hankel obstruction throughout
  the box.
* `examples/project_b_canonical_family_theorem.py` ->
  `results/project_b/canonical_family_certificate.json`: symbolic proof that
  the universal order-1 block-Hankel minor equals
  `- b^2 c^2 d rho^2 (a^2+b^2)(rho-1)^2 / (4(a+b)^2) < 0` for all positive
  `a,b,c,d` and `rho != 1`; this proves Theorem B7 for the entire canonical
  family.
* `examples/project_b_explicit_gap_certificate.py` ->
  `results/project_b/explicit_gap_certificate.json`: exact Taylor/convolution
  moment certificate proving the explicit dimension-free bound
  `sigma_cond >= 1.4621356741e-8 > 1.4e-8` for every finite lift of the
  default canonical model.
* `examples/project_b_multiport_explicit_certificate.py` ->
  `results/project_b/multiport_explicit_certificate.json`: matrix-valued
  moment certificate proving `sigma_cond >= 8.7243e-5 > 8e-5` at the
  non-default two-port point `(1,1,1,2,1/4,1,1,1)`.
* `examples/project_b_converse_counterexample.py` ->
  `results/project_b/converse_counterexample.json`: exact five-port
  counterexample to the full converse; verifies `A=VV^T >= 0`, row sums,
  Horn inner product `-3`, and the block realization `Q=-I_5`.
* `tests/test_project_b_symmetric_tilt.py`.

## Roadmap

### Phase 0 - infrastructure (done, v1.45.0)
- exact derivative/Hankel certificate module;
- canonical reproduction and rational parameter probe;
- 15-point exact rational neighborhood grid;
- explicit exact parameter-box theorem (`canonical_box_certificate.json`):
  `F1 >= 27597/50000 > 0`, `F2 <= -1/125 < 0` on
  `[4/5,1] x [1/10,1/5] x [1,3/2] x [9/10,1] x [10^-4,10^-3]`;
- **Theorem B7 (entire canonical family):** universal symbolic order-1
  block-Hankel minor
  `-b^2 c^2 d rho^2 (a^2+b^2)(rho-1)^2/(4(a+b)^2) < 0` for all
  `a,b,c,d>0, rho != 1`; upgrades A19 from default parameters to the whole
  canonical family (`canonical_family_certificate.json`);
- **Theorem B8 (general quantitative moment obstruction):** a negative
  eigenvalue of the positive-time moment matrix yields an explicit lower bound
  on `sigma_cond` in terms of the observed flux `J_{a,D}` and convolution
  sup-norms;
- **Theorem B9 (explicit dimension-free bound):** positive-time convolution
  moment certificate for the default canonical model gives
  `sigma_cond >= 1.4621356741e-8 > 1.4e-8` for every finite lift
  (`explicit_gap_certificate.json`);
- **Theorem B10 (matrix-valued quantitative moment obstruction):**
  block-matrix version for multi-port blocks;
- **Theorem B11 (explicit non-default two-port bound):** at
  `(a,b,c,d,rho,k,e,g)=(1,1,1,2,1/4,1,1,1)` the matrix criterion gives
  `sigma_cond >= 8.7243e-5 > 8e-5` for every finite lift
  (`multiport_explicit_certificate.json`), although diagonal scalar tests
  pass;
- **Theorem B4b (multi-port sharpness for diagonal hidden blocks):** exact
  characterization of arbitrary-port diagonal-rate blocks via
  `H_ac(t)=c_a sum_k w_a(k)w_c(k) exp(-lambda_k t)`, extending Proposition B4
  from one port to arbitrary finite port sets;
- **Proposition B4c (non-diagonal tight example):** explicit tight lift with
  symmetric non-diagonal `Q=[[-2,1],[1,-2]]` and `H_AB'(0)=1>0`, proving the
  diagonal-rate class is strictly smaller than the exact tight class;
- **Theorem B4d (failure of the full converse for five ports):** explicit
  five-port kernels `H_ac(t)=c_a A_ac exp(-t)` with Loewner completely
  monotone `M(t)=D_c^{1/2}A D_c^{1/2}exp(-t)` but no tight sequence, because
  `A` is PSD entrywise nonnegative and not completely positive
  (`<Horn, A> = -3 < 0`);
- **Theorem B4e (explicit five-port gap):** using the Horn functional on the
  single-test-function moment matrix yields the explicit bound
  `sigma_cond >= 23987/12028500 > 19/10000 = 0.0019` for every finite lift
  of the five-port observed law;
- **Theorem B4f (all-time complete-positivity counterexample):** explicit
  ten-hidden-state five-port lift with `M(0)` completely positive (indeed
  strictly diagonally dominant) and `M(t)` Loewner completely monotone, yet
  `M(t)` fails complete positivity for `t > log(16590/59)`; Corollary B1f
  rules out any tight sequence;
- **Theorem B4g (explicit all-time gap):** single test function `1_[3,4]`
  yields the explicit bound `sigma_cond >= 2e-6` (exact interval certificate
  gives about `2.4784e-6`) for every finite lift of the B4f observed law;
- **Theorem B4h (multi-time CP beyond all-time pointwise CP):** explicit
  ten-hidden-state five-port lift with `M(t)` Loewner completely monotone and
  completely positive for every `t>=0`, yet two atomic test measures give a
  `10x10` moment matrix `K` with `P K P^T` violating the Horn inequality:
  `<Horn, P K P^T> = -4476/15625 < 0`; hence no tight sequence by Theorem
  B1e and the obstruction hierarchy B4d < B4f < B4h is strict;
- **Theorem B4i (quantitative complete-positivity moment obstruction):** for
  any symmetric copositive witness `C`, nonnegative test functions `phi_i` and
  constants `r_ab>0` with `M_ab <= r_ab H_ab`, every finite lift satisfies
  `sigma_cond >= max(0, -<C,K(M)>)/Gamma(C,phi)`, where `Gamma(C,phi)` is the
  explicit convolution sup-norm; it generalises the bounds of B4e and B4g;
- **Theorem B4j (stability of the CP moment bound):** under kernel
  perturbations `|M_tilde - M| <= eta`, the certified gap decreases linearly,
  `sigma_cond >= (Delta - Lambda(C,phi) eta)/Gamma_tilde`, with explicit
  `Lambda(C,phi) = sum |C_...| ||phi_i||_1 ||phi_j||_1`;
- **Corollary B4k (hidden dissipation at zero observed entropy production):**
  if `R_obs = 0` and `<C,K(M)> < 0`, then
  `sigma_hidden >= -<C,K(M)>/Gamma(C,phi) > 0` for every finite lift, even
  though all observed currents and the observed path KL rate vanish;
- **Corollary B4l (failure for every port count r>=5):** direct sum with
  r-5 trivial scalar ports extends B4d/B4f/B4h to every r>=5; hence the
  converse fails for all r>=5 and the open threshold lies in {2,3,4} vs 5;
- **Proposition B4m (two rank-one spectral atoms):** if
  `M(t)=e^{-lambda1 t} u u^T + e^{-lambda2 t} v v^T` with `u>=0` and `M`
  entrywise nonnegative, then `u_a u_b + v_a v_b >=0`, the opposite-sign
  ratios satisfy `(u_a/v_a)(u_b/|v_b|) >= 1`, and every multi-time moment
  matrix is explicitly CP by the two-dimensional cone-angle argument; in the
  special case `|v_a| <= u_a` the simpler `p±q >= 0` factorization applies;
  this rules out the simplest two-mode mechanism at every port count, so an
  `r=4` counterexample would require at least three modes or non-rank-one
  signed atoms;
- **Proposition B4n (Diananda reduction for four ports):** for a copositive
  witness `C` on `4(m+1)` indices, the moment pairing reduces to
  `int tr(D_C(a(lambda)) Sigma(d lambda))`, where `D_C(a)` is a `4x4`
  copositive matrix; Diananda's theorem splits it into PSD + entrywise
  nonnegative parts, and the PSD part integrates nonnegatively;
- **Conjecture B4o (Diananda positivity):** the remaining nonnegative-part
  integral is nonnegative for all completely monotone test vectors and
  PSD measures with entrywise-nonnegative Laplace transform; equivalently
  the minimal port threshold is 5;
- **Theorem B1b (boundary-support version):** if `H_ac(t)>0` only for `t>0`
  (zeros allowed at `t=0`), tight sequences still force Loewner complete
  monotonicity of `M` on `(0,infty)` and positive-time derivative/Hankel
  obstructions give a uniform gap;
- **Theorem B1c (support-general version):** arbitrary nonnegative kernels
  with symmetric observed channel support (`H_ac == 0` iff `H_ca == 0`) also
  force Loewner complete monotonicity of the active submatrix on `(0,infty)`;
  this covers identically zero cross channels and reducible hidden support;
- **Theorem B1d (complete-positivity obstruction):** under the tight-sequence
  hypothesis the active matrix `M(0)` must be completely positive; this is
  automatic for at most 4 ports and a new obstruction for 5 or more ports;
- **Theorem B1e (completely positive moment obstruction):** for any nonnegative
  compactly supported test functions the multi-time block moment matrix
  `K_{(i,a),(j,b)} = int int phi_i(s) phi_j(t) M_ab(s+t)` must be completely
  positive, strengthening the PSD moment criterion to complete positivity;
- **Corollary B1f (pointwise complete positivity at all times):** any tight
  sequence forces `M(t)` to be completely positive for every `t>0` (and at
  `t=0` when continuous); automatic for `r<=4`, genuinely stronger than
  Theorem B1d for `r>=5`;
- three-port non-canonical example with diagonal-complete-monotone kernels and
  a negative \(M(0)\) principal minor, embedded in a concrete five-state CTMC;
- proof skeleton, tests and this plan.

### Phase 1 - paper-level general theorem (done, preprint v1.0)
- general proof, scalar diagonal corollary, one-port sharpness proposition,
  parameter-robustness theorem, entire-canonical-family theorem B7 and explicit
  scalar box B6 written in `paper/project_b.md`;
- boundary-support remark added in Section 3; full boundary classification
  remains an optional research extension;
- proof audit notes in `paper/project_b_notes.md`.

### Phase 2 - openness and parameter families (done)
- Theorem B5 proves persistence of a strict negative certificate on a
  parameter neighborhood;
- Proposition B6 gives an exact rational parameter box;
- Theorem B7 gives a universal symbolic certificate for the whole canonical
  family (`a,b,c,d>0, rho != 1`).

### Phase 3 - genuinely new examples (done)
- non-canonical three-port block with all diagonal kernels completely monotone
  and negative `det M_{1,2}(0) = -1/512`;
- embedded in a concrete five-state CTMC with verified numerical `R_obs`,
  `sigma_hidden`, residual;
- derivative-vs-block-Hankel hierarchy example at `(1,1,1,2,1/4)`.

### Phase 4 - paper B (done, v1.91.0)
- preprint `paper/project_b.md` v1.60 built into `project_b.tex/.html/.docx/.pdf`
  and arXiv bundle `paper/arxiv_b/` + `paper/project_b_arxiv.zip`;
- **Lean 4 formalisation (`LeanL2/ProjectB.lean`, v1.91.0):** copositivity of
  the Horn form (`hornForm_nonneg`), nonnegativity of the Horn functional on
  completely positive matrices (`horn_inner_cp_nonneg`),
  non-complete-positivity of the B4d matrix (`A5_not_completelyPositive`),
  the nonnegative compression lemma (`horn_inner_compression_nonneg`), and
  exact rational certificates for B4d/B4e/B4f/B4g/B4h; audited in
  `LeanL2/Axioms.lean` with standard axioms only;
- **Physical interpretation and inference section (v1.91.0):** Section 8
  translates the tests into an observable thermodynamic protocol, explains
  static/dynamic/multi-window physical meanings of the three CP layers, and
  gives a finite-affinity five-site ring benchmark (`examples/project_b_physical_ring.py`,
  `results/project_b/physical_ring.json`): true `sigma_hidden≈0.64765`,
  `R_obs≈0.004046`, B4i certified extra gap `>=3.30e-4`, improving the
  guaranteed hidden lower bound over `R_obs` by about 8.2%; Theorem B4j gives
  explicit robustness to kernel perturbations and Corollary B4k certifies
  hidden dissipation at `R_obs=0`; reusable diagnostics live in
  `stochforge/project_b_inference.py`; a rigorous rational interval certificate
  (`examples/project_b_physical_ring_certificate.py`,
  `results/project_b/physical_ring_certificate.json`) proves
  `sigma_cond >= 1.1448e-4 > 1e-4` for the same ring, and the final rational
  inequality is Lean-verified as `physicalRingGap_gt_1e4`;
- remaining optional research extensions: boundary supports, partial converse
  in multi-port classes, and deeper positive-realization connections.

### Phase 5 - StochForge (done, v1.91.0)

- interactive local environment `stochforge/lab/`:
  - `models.py`: presets `physical_ring`, `b4h`, `b4f`, `canonical_default`,
    `three_port`;
  - `diagnostics.py`: kernel evaluation, exact Loewner certificate summary,
    Horn witness, B4i quantitative bound, r=4 threshold scan;
  - `server.py`: local JSON API and static UI on `python -m stochforge.lab serve`;
  - `theorems.py`: theorem ledger with proved/open statuses (B1–B11, B4o);
  - `artifacts.py`: local run saving/listing under `results/lab/runs/`;
  - `updater.py`: local-first update checker with local/GitHub manifest,
    preferences, SHA-256 verification and staged downloads under
    `results/lab/updates/downloads/`;
  - `data/`: embedded copies of Project B JSON artifacts so the lab also works
    from an installed wheel or portable bundle;
  - `web/index.html`: dashboard, kernel plots, certificates panel, physical ring
    epsilon sweep, theorem ledger, custom `Q,V,R` model editor, local Lean
    audit card, run save/download, open-problem r=4 multi-mode scan, update
    banner and **Updates** tab with release notes/assets/settings;
- tests: `tests/test_project_b_lab.py` (API, evaluator, sweep, custom model,
  theorem ledger, Lean status, artifacts, multi-mode scan, updater local
  manifest/download/HTTP, embedded data, HTTP smoke);
- release tooling: `scripts/build_lab_release.py` builds `stochforge-lab-*.zip`,
  wheel, `update_manifest.json`, `SHA256SUMS.txt` and `RELEASE_NOTES.md`;
  `python -m stochforge.lab update ...` exposes status/check/download/config CLI.

### Phase 6 - Universal stochastic-thermodynamics platform (done, v1.91.0)

- new `stochforge/lab/platform.py` with a system catalog and unified diagnostics:
  - CTMC networks: two-state equilibrium switch, driven three-/four-state rings;
  - hidden Markov / Project A: blind-cycle model with observed KL and bounds;
  - Fokker-Planck: overdamped double well on a lattice;
  - many-body: Ising/Glauber spin chain with local Mpemba diagnostics;
  - arbitrary custom CTMC generator evaluation;
- diagnostics include EPR, activity, stationary distribution, spectral gap,
  edge currents, MTUR/current bounds, semi-Markov observed KL, lumpability,
  observation bounds, relaxation curves and Mpemba crossing;
- one-parameter sweeps (`sweep_system`) and JSON API:
  `/api/platform/systems`, `/api/platform/evaluate`,
  `/api/platform/evaluate_custom`, `/api/platform/sweep`;
- UI opens on the universal **Platform** tab with parameter inputs, Plotly
  relaxation/stationary plots, sweep plots, custom CTMC editor and a method
  toolbox; Project B tabs remain a separate module;
- tests: platform catalog, all preset evaluations, sweep, custom CTMC and
  HTTP endpoints in `tests/test_project_b_lab.py`.

### Phase 7 - Desktop application and Experiment Studio (done, v1.91.0)

- `stochforge/lab/desktop.py`: loopback server + dedicated Chrome/Edge app window
  with isolated local profile; system-browser fallback; `python -m stochforge.lab
  desktop`; root launchers `StochForge.cmd` and `.pyw`;
- `stochforge/lab/studio.py`: named workspaces, multi-step experiment pipelines
  (platform evaluate/sweep, custom CTMC, network builder, compare, Project B
  evaluate/r4 scan, ring sweep), 8 templates, run persistence, script export,
  network construction from directed rates or reversible energies;
- UI: **Experiment Studio** tab with workspace manager, template loader,
  network builder, JSON pipeline editor, run results and Python export;
  **Platform** tab remains universal ST workspace; Project B tabs remain;
- API: `/api/platform/build_network`, `/api/platform/compare`,
  `/api/studio/templates`, `/api/studio/run`,
  `/api/studio/workspaces/{save,load,delete}`, `/api/studio/export`;
- release launchers updated to start desktop mode; portable zip includes
  desktop shell and studio modules;
- tests: desktop launcher args/mocked session, studio pipelines, network
  builder, workspaces, comparison, export and HTTP endpoints.

### Phase 8 - Observables Lab: currents, first passage, DTMC (done, v1.91.0)

- `stochforge/lab/observables.py`:
  - arbitrary current increment matrices on presets or custom CTMC;
  - long/finite-time cumulants, TUR bound/ratio, SCGF and rate function;
  - first-passage stats, absorption probabilities and distributions;
  - DTMC stationary state, EPR, cumulants, TUR, SCGF, rate function, gap;
- UI tab **Currents & DTMC** with current editor, SCGF/rate plots,
  first-passage panel and DTMC editor;
- studio step types `current_fluctuations`, `first_passage`, `dtmc_evaluate`
  and templates `current_fluctuations_probe`, `dtmc_probe`;
- API: `/api/observables/{currents,first_passage,dtmc}`;
- tests cover observables, DTMC, first passage, HTTP endpoints and templates.

### Phase 9 - Open r=4 problem: partial results and workbench (done, v1.91.0)

- new paper propositions:
  - **B4p**: single arbitrary-rank spectral atom gives
    `K=(a a^T)⊗Σ`; `Σ` is 4×4 DNN hence CP, so K is CP;
  - **B4q**: any decomposition into entrywise nonnegative PSD atoms gives a
    sum of Kronecker products of CP matrices, hence K is CP;
  - combined with B4m: any r=4 counterexample needs >=3 atoms and at least
    one sign-indefinite atom; low rank/DNN alone is insufficient (explicit
    rank-3 DNN 5×5 C5 Horn-nonpositive example);
- new `stochforge/lab/r4_lab.py`: Horn principal-minor analysis, spectral
  model evaluation with dense `M(t)>=0` checks, structured 3+-mode scan;
- API `/api/r4/analyze`, `/api/r4/scan_spectral`; UI workbench in Open
  problem r=4 tab; theorem ledger updated with B4p/B4q;
- tests: known non-CP C5 block, valid single-atom model, structured scan,
  HTTP endpoints.

### Phase 10 - Decomposition dependence and corrected B4o (done, v1.91.0)

- **Proposition B4r**: the decomposition-independent B4o statement
  "nonnegative integral for every Diananda decomposition" is false;
  explicit exact rational counterexample:
  - copositive `C8 = J8 - 2 A(C8)` (8-cycle bipartite proof);
  - `D1,D2` with rational `P_i,N_i`, all principal minors of `P_i`
    nonnegative, `tr(N1 S1)+tr(N2 S2) = 127/500 - 421/250 = -143/100 < 0`;
  - `K` is CP by Proposition B4m, so only decomposition independence fails;
- **Conjecture B4o corrected** to the decomposition-free condition
  `int tr(D_C(a) Sigma(dlambda)) >= 0`;
- script/artifact:
  `examples/project_b_b4o_decomposition_counterexample.py`,
  `results/project_b/b4o_decomposition_counterexample.json`;
- theorem ledger: B4o updated, B4r added; tests verify artifact values.

### Phase 11 - Block-Diananda criterion and C8 decomposition (done, v1.91.0)

- new **Proposition B4s**: any decomposition `C=P+N` with `N>=0` and
  `D_P(a)` PSD for all `a>=0` implies the corrected B4o integral is
  nonnegative (Bernstein + convolution of CM functions);
- new **Corollary B4s.1**: explicit good block-Diananda decomposition for
  `C8`; `P(a)` eigenvalues proven nonnegative; corresponding `P` is not an
  8x8 PSD matrix, so block condition is strictly weaker than PSD+NN;
- new **Conjecture B4t**: every copositive `C` of order `4(m+1)` admits a
  block-Diananda decomposition; implies corrected B4o / threshold 5;
- `r4_lab.py` extended with cycle copositive witnesses `C_n=J_n-2A(C_n)`
  and `copositive_witness_analysis`; theorem ledger updated.

### Phase 12 - Conjecture B4t refuted by exact dual certificate (done, v1.91.0)

- **Proposition B4t**: block-Diananda decomposition fails in general.
  - `C0 =` zero-padded 5x5 Horn matrix (copositive order 8).
  - Rational `X = sum_{k=0}^2 (a_k⊗z_k)(a_k⊗z_k)^T ∈ K* ∩ NN_8` with
    `min entry X = 4047/12500000 > 0`.
  - Exact `<C0,X> = -4814275623986347/1250000000000000 < 0`.
  - If `C0=P+N` with `P` block-PSD and `N>=0`, then `<C0,X>>=0`;
    contradiction.
  - This refutes B4t, not corrected B4o (X is not a valid CM/Laplace
    spectral moment).
- script/artifact: `examples/project_b_b4t_counterexample.py`,
  `results/project_b/b4t_counterexample.json`;
- theorem ledger B4t changed from open conjecture to proved proposition;
- test verifies exact rational values.

### Phase 13 - CM log-convexity filter for r=4 candidates (done, v1.91.0)

- `cm_log_convexity_check`: necessary log-convexity test for scalar completely
  monotone value sequences at distinct decay rates;
- `evaluate_spectral_values`: explicit atoms plus explicit test-value matrix,
  checking CM log-convexity, dense `M(t)>=0`, asymptotic tail and copositive
  witnesses;
- API `/api/r4/evaluate_values`; UI/API remains fully local;
- documented that unconstrained `K* ∩ NN_8` candidates can violate CM
  log-convexity; CM-constrained 3-atom search and earlier m=2 scan converged
  to the Horn boundary with no feasible negative certificate.

### Phase 14 - B4o refuted; four-port phase-type counterexample (done, v1.91.0)

- exact rational `S1,S2` with `M(t)=e^{-t}S1+e^{-2t}S2` Loewner CM and
  entrywise nonnegative; test measures `delta_0`, `delta_{ln(4/3)}`;
- `K=[[M0,M(s)],[M(s),M(2s)]]` exact rational, `C0` zero-padded Horn,
  `<C0,K> = -93/2000 < 0`: B4o is false;
- valid 8-hidden-state phase-type realization built with
  `Q=[[-I4,B],[0,-2I4]]`, `V`, `R`, normalized rows `V'`, valid kernels
  `H'`; symmetric tilt `M'=D_s M D_s`, moment matrix `K'` non-CP with
  copositive witness `C0'`;
- thus full converse fails at r=4; minimal port threshold is at most 4
  (open lower options r=2,3; r=1 automatic);
- script/artifact: `examples/project_b_b4o_r4_counterexample.py`,
  `results/project_b/b4o_r4_counterexample.json`;
- theorem ledger: B4o marked refuted, B4u added; paper/preprint updated.

### Phase 15 - Lower-port SDP evidence and B4u certificate API (done, v1.91.0)

- optional SDP scan `examples/project_b_low_port_sdp_search.py` using
  cvxpy/CLARABEL, expanded to all 217 labeled maximal triangle-free graphs on
  6 vertices plus Horn pads, for `r=3,m=1`, `r=2,m=2`, `r=2,m=3`, `r=2,m=4`,
  `r=2,m=5`, `r=3,m=2`, `r=3,m=3`; all optima positive
  (`best_overall ≈ 1.01e-4`), no lower-port counterexample found;
- Corollary B4u.1: four-port counterexample is minimal in atoms (2), test
  measures (2), and requires a sign-indefinite atom;
- artifact `results/project_b/low_port_sdp_search.json`;
- `r4_lab.verify_r4_counterexample()` exact rational verification of B4u
  certificate (K, Horn value, Q1+R1=0, V-normalized row sums);
- `GET /api/r4/counterexample`; UI button in Open problem r=4;
- embedded certificate `stochforge/lab/data/b4o_r4_counterexample.json`.

### Phase 16 - Three-port counterexample; threshold in {2,3} (done, v1.91.0)

- exact rational `S1,S2` (3x3), `M(t)=e^{-t}S1+e^{-2t}S2`, three test
  measures with `q=(1,1/2,1/10)`, `K_{ij}=S1+q_iq_jS2` (9x9), Horn witness on
  indices (0,1,4,5,6), exact `<C0,K>=-7/250<0`;
- valid 6-hidden-state phase-type realization `Q=[[-I3,B],[0,-2I3]]`,
  `V`, `R`, normalized `V'`; non-CP `K'` with copositive `C0'` and same
  negative inner product;
- full converse fails at r=3; minimal port threshold lies in {2,3}, only
  r=2 remains open; r=2 SDP scans with triangle-free/Horn witnesses positive;
- script/artifact: `examples/project_b_b4o_r3_counterexample.py`,
  `results/project_b/b4o_r3_counterexample.json`;
- embedded artifact in `stochforge/lab/data/`, verification
  `verify_r3_counterexample()` and API `GET /api/r4/counterexample_r3`; theorem
  ledger adds B4v.

### Phase 17 - Two-port automaticity conjecture B4w and nontrivial r=2 scan (done, v1.91.0)

- Conjecture B4w states r=2 always satisfies multi-time CP; implies minimal
  port threshold exactly 3;
- corrected `examples/project_b_low_port_sdp_search.py` to discard PSD
  complete-bipartite witnesses (trivial for PSD K) and keep only nontrivial
  copositive witnesses; scans for r=2 up to six test measures have
  `best_overall ≈ 6.63e-3`, all positive; no counterexample found;
- theorem ledger adds B4w; paper/data availability updated;
- `r4_lab.threshold_status()` and `GET /api/r4/status` summarize threshold
  range, open port r=2, certificates for r=3/4 and B4w evidence;
- random-CM SDP scan `examples/project_b_r2_random_cm_search.py` (5 atoms,
  4 random finite positive test measures, 45 nontrivial witnesses, 12
  profiles) remains positive; corrected to allow sign-indefinite atoms
  (only global `M(t)>=0`, no per-atom `S_k>=0`) with
  `best_overall = 5.4395e-5`, artifact
  `results/project_b/b4w_random_cm_search.json`.

### Phase 18 - Two arbitrary PSD atoms at two ports: Proposition B4x (done, v1.91.0)

- **Proposition B4x**: for `r=2`, any Loewner CM `M(t)` with at most two
  spectral rates (two arbitrary-rank PSD atoms `S,T`) and entrywise
  nonnegative values has CP multi-time moment matrix for every test family;
- proof via `K=W M0 W^T`, where `M0=Delta^{-2}(S⊗J2+T⊗rho rho^T)` is 4x4
  doubly nonnegative, hence CP by Diananda; `W>=0`;
- hence any r=2 counterexample to B4w needs at least three distinct rates;
- corrected random-CM SDP scan now allows sign-indefinite atoms and stays
  positive (`best_overall = 5.4395e-5`);
- theorem ledger adds B4x; paper/notes/tests updated.

### Phase 19 - Rate-ordered sign principle: Proposition B4y (done, v1.92.0)

- **Proposition B4y**: for `r=2`, if every sign-indefinite spectral atom
  (`gamma_k<0`) has rate at least every strictly positive-offdiag atom
  (`gamma_j>0`), then the moment matrix is CP for every test family;
- proof by allocating positive offdiag mass to negative demand, splitting
  atoms into two-rate pairs each covered by B4x, with CP leftovers;
- hence any r=2 counterexample to B4w must have interleaved rates; the
  minimal unresolved pattern is positive slow - negative intermediate -
  positive fast;
- direct nonlinear searches for that pattern (N=3 and N=5 atoms,
  CM-parametrized test values, M(t)>=0) approached zero from above
  (best ~1e-11 for N=3, ~1.6e-7 for N=5) without finding a counterexample;
- theorem ledger adds B4y; paper/notes/tests updated.

### Phase 20 - Conjecture B4w refuted by exact two-port counterexample B4z (done, v1.93.0)

- dense rate-grid SDP over four test times (0,1,2,3) with fixed copositive
  triangle-free witness found an interleaved three-atom model;
- exact rational certificate: `w0=(3710,160), w1=(3098,-1456), w2=(2317,3787)`,
  `S_k=w_k w_k^T`, `M(t)=e^{-t}S0+e^{-2t}S1+e^{-3t}S2`, off-diagonal
  discriminant `-487816704256 < 0`;
- four test measures at `s_i=i ln(3/2)`; `8x8 K` has min entry
  `159939584/19683 > 0`, and copositive `C_D` gives
  `<C_D,K>=-3627109816/59049 < 0` (normalized
  `-11898733751388/11629986405964309 < 0`);
- hence K is not CP and Conjecture B4w is false; minimal port count for the
  automatic multi-time CP moment property is exactly 2;
- script/artifact: `examples/project_b_b4w_r2_counterexample.py`,
  `results/project_b/b4w_r2_counterexample.json`; exact verifier
  `verify_r2_counterexample()` and API `GET /api/r4/counterexample_r2`;
- theorem ledger: B4w marked refuted by B4z; B4x/B4y remain valid partial
  results; paper/notes/tests updated.

### Phase 21 - Narrative refactor of the article (done, v1.94.0)

- Project B preprint v1.48: abstract split into three logical blocks; added
  an "At a glance" port-threshold table and obstruction-hierarchy table;
- Section 3 regrouped into 3.1-3.3 (Loewner chain, CP/moment obstructions,
  quantitative/scalar tests);
- Section 4 reordered by port count: 4.1 one-port/diagonal sharpness,
  4.2 five-port hierarchy, 4.3 spectral atoms and four-port reduction,
  4.4 four-port B4u/B4u.1, 4.5 three-port B4v, 4.6 two-port B4x/B4y/B4w/B4z;
- Section 6 regrouped into 6.1-6.3; theorem headings demoted to `####` under
  subsection headings for a consistent typographic hierarchy;
- Project A preprint v1.8.4 refactored in parallel (staged contributions,
  3.1-3.7 theorem map, 5.1-5.3 numerical map, 4.3 canonical limit);
- all formats and arXiv bundles rebuilt; `verify_all.py` 262 passed.

### Phase 22 - Quantum WP1 pilot and non-Markovianity/QEC diagnostics (done, v1.96.0)

- WP1 projected quantum-kernel scan (`examples/quantum_wp1_scan.py`,
  `results/quantum/process_moment_scan.json`): 1000 random Lindblad models
  (dimensions 2-4, two orthogonal ports), positive test times, 120 copositive
  witnesses including B4z `C_shift`; 465 DN moment matrices, 0 negative
  witnesses, best normalized witness `+0.0056715842`; H1a not found in this
  finite pilot;
- CP-divisibility and BLP trace-distance diagnostics implemented; benchmark
  separates Markovian amplitude-damping path from non-Markovian
  `I -> phase_damping(0.5) -> I` backflow;
- five-qubit syndrome-extraction circuit and exact stabilizer logical Pauli
  benchmark added; code syndrome deterministic and `p=0.01` depolarizing
  logical error `5.5318e-4`;
- results ledger `docs/QUANTUM_RESULTS.md`; README quantum section records
  first completed steps and remaining plan.

### Phase 23 - WP2 logical channel tomography, exact distance-3 surface patch and Qiskit cross-validation (done, v1.97.0)

- Five-qubit logical channel tomography and three-qubit repetition tomography
  implemented (`stochforge/quantum/qec.py`, `qec_noise_atlas`,
  `examples/quantum_qec_benchmarks.py`, `results/quantum/qec_benchmarks.json`);
- `depolarizing p=0.01` five-qubit `F_e = 0.999446818862503`, matching the
  exact Pauli logical-error table; all 15 Pauli rows consistent, all 8
  repetition rows consistent;
- distance-3 rotated surface-code patch on 9 data qubits with exact algebraic
  certificate (`rank 8`, `code dimension 1`, no weight-1/2 logical, distance 3)
  and exact code-capacity logical error over all `4^9 = 262144` Pauli errors
  (`depolarizing p=0.01`: `7.35925935e-4`; `bit_flip p=0.01`:
  `1.73098923e-3`);
- deterministic Qiskit/Qiskit-Aer cross-validation bank
  (`stochforge/quantum/validation.py`, `results/quantum/qiskit_crosscheck.json`):
  5 statevector circuits + 3 noisy channels, all `ok`;
- `docs/QUANTUM_RESULTS.md` and `docs/QUANTUM_PLAN.md` updated; 276 tests.

### Phase 24 - WP3 quantum thermodynamic budgets, coherence residual and detailed balance (done, v1.98.0)

- New module `stochforge/quantum/thermo.py` and `thermal_chain_model` in
  `lindblad.py`: energy-basis pinching, observed/hidden entropy budgets in
  nats, visibility `kappa`, relative entropy of coherence, population and GNS
  detailed-balance diagnostics;
- analytic Proposition Q1 (incoherent pinching budget): for diagonal Gibbs
  stationary state and `P L = L P`, `D(rho_t||sigma) = D(P rho_t||sigma) +
  C_rel(rho_t)` and the residual budget equals `C_rel(rho_0) - C_rel(rho_T) >= 0`,
  so `0 <= kappa <= 1` (proved analytically, not Lean-audited);
- benchmark artifact `results/quantum/thermo_benchmarks.json`
  (`examples/quantum_thermo_benchmarks.py`): thermal qubit and 3-level
  thermal chain; diagonal initial states give `kappa = 1`, coherent states
  give `0 < kappa < 1` (qubit `beta=1`: `kappa(2)=0.005258`; chain:
  `kappa(2)=0.016814`); chain Gibbs fidelity rises to `0.961473` at `t=4`;
- population detailed balance holds for thermal qubit/chain; GNS defect is
  nonzero for the coherent thermal generators (`1.557917` for the qubit) and
  zero for pure dephasing;
- all benchmark checks true; 278 tests.

### Phase 25 - WP4 tomography robustness/CPTP projection, WP2 non-Markovian QEC revivals and WP6 quantum lab API (done, v1.99.0)

- `stochforge/quantum/tomography.py`: Smolin-Gambetta-Smith CPTP projection,
  exact PTM/Choi inversion, coherent information, finite-shot qubit process
  tomography with linear inversion and CPTP projection;
- artifact `results/quantum/tomography_robustness.json`:
  depolarizing `p=0.05` process fidelity `0.9546 -> 0.9980` for
  `50 -> 10000` shots; raw Choi non-CP at low shots and projected CPTP in all
  trials; exact PTM roundtrip error `< 4.5e-16`;
- `stochforge/quantum/nonmarkov.py` + artifact
  `results/quantum/nonmarkov_qec.json`: exact telegraph dephasing channels,
  non-CP-divisible path, BLP `0.731944`, five-qubit logical fidelity revival
  `0.013922 (t=3) -> 0.383952 (t=6)`;
- WP6: `stochforge/lab/quantum.py`, `/api/quantum/summary`,
  `/api/quantum/artifact/<name>`, and a Quantum tab in `lab/web/index.html`;
- docs updated; 281 tests.

### Phase 26 - WP2 circuit-level surface-code memory benchmark and dimension-generic CPTP projection (done, v1.100.0)

- `stochforge/quantum/circuit_noise.py`: Pauli-frame simulator for the
  distance-3 rotated surface-code memory-Z experiment (9 data + 8 ancilla,
  3 rounds, 24 detectors, 144 operations), circuit-level depolarizing noise
  without idle errors, 1248 elementary faults and weighted single/pair lookup
  decoder;
- artifact `results/quantum/circuit_level_surface_code.json`: single-fault
  `O(p)` logical-failure coefficient `0.0`, zero zero-syndrome logical
  single faults, zero misdecoded single faults; logical error rate
  `0.0004` (p=0.001), `0.0069` (p=0.005), `0.0315` (p=0.01), `0.0980`
  (p=0.02) at 10000 shots;
- CPTP projection verified on a corrupted qutrit channel (`dim=3`);
- lab quantum summary now exposes 8 artifacts / 24 checks; 282 tests.

### Phase 27 - WP1 extended scan, WP2 collective telegraph QEC and WP3 coherent thermal bridge (done, v1.101.0)

- WP1 extended projected-kernel scan (`examples/quantum_wp1_scan_large.py`,
  `results/quantum/process_moment_scan_large.json`): 3000 trials, dims 2-5,
  1207 DN, 1793 not PSD, 0 negative witnesses, best `+0.00808172295675`;
- WP2 collective telegraph dephasing (`results/quantum/correlated_nonmarkov_qec.json`):
  PSD factor matrix, repetition fidelity revival `0.513508 -> 0.550641`
  (t=4 -> 6), 5-qubit fidelity `0.989393 (t=2) -> 0.643245 (t=8)`;
- WP3 coherent two-bath thermal bridge (`results/quantum/thermal_bridge.json`):
  zero current/coherence at zero drive; at `Omega=0.6` cold current
  `-0.020650`, entropy production `0.030975`, coherence `l1=0.29123`;
- WP6 lab summary extended to 11 artifacts / 34 checks; 285 tests.

### Phase 28 - WP1 vectorized big-bank witness scan (done, v1.102.0)

- `scan_witnesses_batch`/`witness_tensor` in `stochforge/quantum/process.py`:
  vectorized einsum witness scoring over a batch of moment matrices;
- artifact `results/quantum/process_moment_scan_bigbank.json`:
  `examples/quantum_wp1_scan_bigbank.py`, 1000 trials, 3057 witnesses
  (56 Horn pads + 3000 random triangle-free + B4z), 465 DN, 0 negative
  witnesses, best `+0.00567155539107` at trial 777 (`randTF1340`);
- vectorized scorer agrees with the scalar scan; across three WP1 scans:
  5000 trials, 0 negative witnesses;
- WP6 summary extended to 12 artifacts / 35 checks; 286 tests.

### Phase 29 - WP1 derivative-free optimized searches (negative result, v1.103.0)

- `stochforge/quantum/optimize.py`: 3-level structured Gell-Mann/Kossakowski
  family with 10 differential-evolution restarts (137 witnesses, DN penalty
  200): no feasible DN candidate, best infeasible witness `+0.060878`;
- dim-2 refinement around pilot trial 777 (`examples/quantum_wp1_optimize_dim2.py`):
  6 DE restarts, 13 parameters, 177 witnesses; base `+0.00567158423623`,
  best feasible DN `+0.004563384393688` (`Horn(0,2,3,5,7)`), verified against
  two independent 3057-witness banks (still positive, 0 negative witnesses);
- artifacts `results/quantum/process_moment_optimize.json` and
  `results/quantum/process_moment_optimize_dim2.json`;
- WP6 lab summary extended to 14 artifacts / 37 checks; 287 tests.

### Phase 30 - WP4 general-dimension (qutrit) process tomography (done, v1.104.0)

- `orthonormal_hermitian_basis`, `tomography_probe_states`,
  `estimate_ptm_linear_inversion_general`, `process_tomography` in
  `stochforge/quantum/tomography.py`: generalized Gell-Mann basis and d^2
  probe states, exact and finite-shot linear inversion, CPTP projection;
- artifact `results/quantum/qutrit_tomography.json`
  (`examples/quantum_qutrit_tomography.py`): exact fidelity `1.0`; finite-shot
  identity `0.937673 -> 0.987852`, depolarizing `p=0.2` `0.866555 -> 0.970909`
  for `100 -> 2000` shots; raw Choi non-CP at low shots, all projected CPTP;
- WP6 lab summary extended to 15 artifacts / 41 checks; 288 tests.

### Phase 31 - WP2 circuit-level per-layer idle-noise benchmark (done, v1.105.0)

- `build_layered_memory_circuit` and `MemoryFaultModel(..., idle_noise=True)`:
  8 nominal layers per round (24 total), per-layer independent single-qubit
  depolarizing noise on idle qubits; 630 additional idle Pauli faults, 1878
  elementary faults total, decoder tables 297 single / 23580 pair syndromes;
- idle single-fault certificate: 276 logical-effect faults, 0 zero-syndrome,
  0 misdecoded, leading `O(p)` coefficient `0.0`;
- artifact `results/quantum/circuit_level_idle.json`
  (`examples/quantum_circuit_level_idle.py`): at `p=0.01` (5000 shots)
  no-idle logical error `0.0284`, idle `0.2166`; idle noise worsens error at
  every sampled `p`; all five checks true;
- WP6 lab summary extended to 16 artifacts / 46 checks; 289 tests.

### Phase 32 - Formal quantum theorem ledger and exact leading-order certificates (done, v1.106.0)

- New `docs/QUANTUM_THEOREMS.md`: formal statements with proofs:
  Theorem 1 (exact code-capacity failure polynomial: bit/phase-flip weight
  enumerator `(0,0,18,56,57,69,28,18,9,1)`, leading `18 p^2`; canonical
  depolarizing enumerator with leading `33/4 p^2`), Theorem 2 (exact
  quadratic circuit-level law: `c1 = 0`, `c2 = 43867/225` base and
  `529292/225` with idle noise, via exact fault-pair summation), Proposition 3
  (general `d^2` probe-state spanning and exact linear-inversion tomography),
  Theorem 4 (collective telegraph dephasing CPTP proof and repetition-code
  fidelity `(1+|C_t(g sum alpha)|^2)/2`), Proposition 5 (incoherent pinching
  entropy budget);
- exact certificate functions `surface_code_d3_closed_form_failure_rate`,
  `surface_code_d3_failure_counts`, `exact_leading_failure_coefficient`;
  artifacts updated with closed-form checks and exact rational coefficients;
- 290 tests.

## Risk register

* **Low risk:** exact algebra, canonical reproduction, parameter probes,
  scalar diagonal corollary.
* **Medium risk:** arbitrary multi-port index bookkeeping and nonzero-boundary
  cases; openness statements.
* **High risk (avoid as first target):** converse (sufficiency of the
  obstruction), exact value of the gap, explicit dimension-free constant.

## Acceptance criteria for Phase 1

1. A precise theorem statement for arbitrary finite block `D` and port set
   `I_D`, with all positivity/support assumptions stated.
2. A complete proof reducing a hypothetical \(\sigma_{\mathrm{cond}}\to0\)
   sequence to Loewner complete monotonicity of \(M\).
3. Exact finite principal-minor criterion and a proof that any negative minor
   implies a uniform positive gap.
4. A fully audited scalar diagonal corollary, with the canonical model as a
   worked consequence.
