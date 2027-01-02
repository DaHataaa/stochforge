# Quantum Computing Results Ledger

Status: 2 January 2027, `stochforge` v1.106.0. This ledger records completed
toolkit items, exact certificates, and finite numerical evidence. It is not a
claim of quantum advantage. See `docs/QUANTUM_PLAN.md` for the full research
roadmap. Formal statements with proofs are collected separately in
[`docs/QUANTUM_THEOREMS.md`](QUANTUM_THEOREMS.md): Theorem 1 (exact
code-capacity failure polynomials for the distance-3 patch), Theorem 2 (exact
quadratic circuit-level failure law with rational coefficients), Proposition 3
(general probe-state spanning and exact linear-inversion tomography),
Theorem 4 (collective telegraph dephasing CPTP and repetition-code fidelity
formula), Proposition 5 (incoherent pinching entropy budget).

## 1. Deterministic foundation (proved / exact)

- Project A: Theorems A1-A19, canonical limit B1, certified two-state lower
  bound A18, uniform gap A19; Lean-audited core.
- Project B: Theorems/Propositions B1-B4z; exact rational B4z two-port
  counterexample refuting B4w:
  `offdiag_discriminant = -487816704256`,
  `K_min_entry = 159939584/19683 > 0`,
  `<C_D,K> = -3627109816/59049 < 0`,
  normalized `<C_D,K>/tr(K) = -11898733751388/11629986405964309 < 0`.
- Exact verifier: `stochforge.lab.r4_lab.verify_r2_counterexample()` returns
  `verified = True`; `threshold_status()` returns `minimal_port_threshold_range
  = [2, 2]`, `B4w_status = "refuted by B4z"`.

## 2. WP0 - local quantum toolkit (done)

- Package `stochforge.quantum`: dense statevector/density-matrix simulator,
  Kraus/Choi channels, CPTP/CP-divisibility/BLP diagnostics, Lindblad
  semigroup + Spohn entropy production, QEC utilities, Project-B moment
  diagnostics, Qiskit/Qiskit-Aer adapter.
- Optional local extras: Qiskit 2.6.3, Qiskit-Aer 0.18.4.
- Benchmark artifact: `results/quantum/quantum_benchmark.json`.
- Tests: `tests/test_quantum.py` (11 tests).
- CLI: `python -m stochforge.quantum info|bench|demo`.

Representative deterministic checks:

- Bell state negativity `0.5`, reduced entropy `1.0`, fidelity under
  depolarizing `p=0.05` equals `0.9625`;
- thermal qubit steady-state fidelity to Gibbs `> 1 - 1e-15`;
- amplitude-damping semigroup path is CP-divisible with zero BLP backflow;
- `identity -> phase_damping(0.5) -> identity` is not CP-divisible and has
  BLP backflow measure `0.2928932188`;
- five-qubit code syndrome extraction: codewords yield syndrome `0000`, all
  single-qubit Pauli errors yield deterministic non-zero syndromes; logical
  depolarizing error at `p=0.01` is `5.5318e-4`.

## 3. WP1 - projected quantum-kernel moment scan (pilot, finite evidence)

Implementation: `stochforge/quantum/process.py`,
`examples/quantum_wp1_scan.py`; artifact
`results/quantum/process_moment_scan.json`.

- 1000 random Lindblad generators on dimensions 2, 3, 4 with two orthogonal
  rank-1 ports (and non-orthogonal two-outcome POVMs in half of the trials);
- strictly positive test times `(0.5, 1.5, 2.5, 3.5)` (boundary-support B1b
  setting);
- `120` copositive witnesses: Horn pads on all 5-subsets, random maximal
  triangle-free `J-2A` graphs, and the exact B4z witness `C_shift`;
- outcome: `465` doubly nonnegative moment matrices, `535` failed PSD,
  `0` negative copositive witnesses; best normalized witness
  `+0.0056715842` (trial 777, dim 2, witness `randTF127`, Horn normalized
  `0.20278`);
- hypothesis H1a (negative projected quantum moment witness in this family)
  was **not** found; H1b (structural no-go for commuting/classical-quantum
  families) remains to be formulated and tested.

This is finite numerical evidence, not a theorem. It sharpens the immediate
WP1 target: search optimized/non-random quantum generators, larger witness
banks, and regularized positive-time test windows; or prove a no-go theorem
for the random family.

**Extended scan (v1.101.0).** `examples/quantum_wp1_scan_large.py` ->
`results/quantum/process_moment_scan_large.json`: 3000 random Lindblad models
on dimensions `(2, 3, 4, 5)`, positive test times `(0.25, 1.0, 2.25, 4.0)`,
`200` copositive witnesses (Horn pads, random triangle-free graphs, B4z
`C_shift`).  Outcome: `1207` doubly-nonnegative moment matrices, `1793`
failed PSD, `0` negative witnesses; best normalized witness
`+0.00808172295675` (trial 1524, dim 3, `randTF245`, trace `7.2214`, minimum
entry `0.004053`, Horn normalized `0.19269`).  H1a remains **not found** in
this extended random family; this is again finite numerical evidence, not a
no-go theorem.

**Big-bank scan (v1.102.0).** `examples/quantum_wp1_scan_bigbank.py` ->
`results/quantum/process_moment_scan_bigbank.json`: the original 1000-trial
dimensions/time grid `(2,3,4)`, `(0.5,1.5,2.5,3.5)`, seed 2027, but with a
vectorized witness bank of **3057** copositive witnesses (56 Horn pads,
3000 random maximal triangle-free `J-2A` graphs and B4z `C_shift`).  Batch
evaluation is an `einsum` over all `465` DN moment matrices and all
witnesses; the vectorized minimum agrees with the scalar scan.  Outcome:
`465` DN, `535` failed PSD, `0` negative witnesses; best normalized value
`+0.00567155539107` at trial 777 (dim 2, `randTF1340`), essentially the same
kernel as the pilot best.  The larger witness bank did not reveal a negative
witness, so witness coverage was not the limiting factor in this random
family.  Across pilot + extended + big-bank scans: 5000 trials, 0 negative
witnesses; still finite evidence, not a theorem.

**Derivative-free optimized search (v1.103.0).** `stochforge/quantum/optimize.py`,
`examples/quantum_wp1_optimize.py`, `examples/quantum_wp1_optimize_dim2.py`;
artifacts `results/quantum/process_moment_optimize.json` and
`results/quantum/process_moment_optimize_dim2.json`.

- **3-level structured family:** 8 Gell-Mann Hamiltonian parameters + 6
  lower-triangular Kossakowski Gram parameters + 2 random orthogonal rank-1
  ports per restart; `differential_evolution` with 10 restarts
  (`popsize=8`, `maxiter=50`, 137 witnesses, DN penalty `200`).  No feasible
  doubly-nonnegative candidate was found (`best_feasible = null`); the best
  overall point had witness `+0.060878` (`Horn(1,3,4,6,7)`) with minimum
  eigenvalue `-3.21e-5` (infeasible).  `found_negative_feasible_witness =
  False`.
- **2-level refinement around pilot trial 777:** 13-parameter family (3
  Hamiltonian + 8 complex jump + 2 port-Bloch parameters), 6
  `differential_evolution` restarts (`popsize=10`, `maxiter=45`, 177
  witnesses, DN penalty `500`, local radius 1).  The base point reproduces the
  pilot best `+0.00567158423623` (`randTF127`); the optimized feasible best is
  `+0.004563384393688` with `Horn(0,2,3,5,7)`, minimum eigenvalue
  `-4.49e-12` (numerical zero), minimum entry `2.11e-5` — a 19.5% reduction
  of the best witness value, still strictly positive.  The optimized kernel
  was re-screened against two independent 3057-witness banks (seeds 2028 and
  9999): best value remains `+0.004563384393688` and negative count is `0`.
  `found_negative_feasible_witness = False`.
- Thus derivative-free optimization did not produce a negative feasible
  witness in these families; it lowered the best strictly-DN value from
  `+0.00567` to `+0.00456`.  This remains finite numerical evidence; a no-go
  theorem or a non-random construction is still open.

## 4. WP2 - logical channel tomography and distance-3 surface patch (done, v1.97.0)

Implementation: `stochforge/quantum/qec.py`,
`stochforge/quantum/benchmarks.py` (`qec_noise_atlas`),
`examples/quantum_qec_benchmarks.py`; artifact
`results/quantum/qec_benchmarks.json`.

### 4.1 Logical channel tomography

For a single-qubit channel `E`, the physical map is `E^{tensor n}` followed by an
ideal syndrome/error-space recovery. The logical entanglement fidelity is
computed from the four code-space matrix elements
`<a_L| R(E^{tensor n}(|b_L><c_L|)) |d_L>` with dense density matrices and
compared with exact Pauli tables.

- Five-qubit code, 12 noise rows (`depolarizing`, `bit_flip`, `phase_flip`,
  `amplitude_damping`, `phase_damping`):
  - `depolarizing p=0.01`: `F_e = 0.999446818862503`, matching
    `1 - 5.53181137e-4` from the exact Pauli table to `< 1e-9`;
  - `depolarizing p=0.05`: `F_e = 0.9870745703`;
  - `bit_flip p=0.01`: `F_e = 0.9990198504`; `phase_flip p=0.01` equal;
  - `amplitude_damping p=0.1`: `F_e = 0.9771391382`;
  - `phase_damping p=0.1`: `F_e = 0.9937478774`;
  - all Pauli rows (`depolarizing`, `bit_flip`, `phase_flip`) match the exact
    logical-error table; leakage probability is `0` up to `1e-14`.
- Three-qubit repetition code, 8 noise rows: `bit_flip p=0.05` gives
  `F_e = 0.99275`, matching the analytic `1 - (3p^2 - 2p^3)` to `< 1e-9`;
  amplitude damping and depolarizing rows are recorded as well.
- `all_pauli_rows_consistent = True`, `all_repetition_rows_consistent = True`.

### 4.2 Distance-3 rotated surface code (9 data qubits)

`surface_code_d3_*` implements a CSS distance-3 rotated-surface-code patch on
a 3x3 data grid with four X checks and four Z checks (two weight-4 plaquettes
and two weight-2 boundary checks per type):

- X checks: `XXIXXIIII`, `IIIIXXIXX`, `IIIXIIXII`, `IIXIIXIII`;
- Z checks: `IZZIZZIII`, `IIIZZIZZI`, `ZZIIIIIII`, `IIIIIIIZZ`;
- logical X: `XXXIIIIII` (weight 3); logical Z: `ZIIZIIZII` (weight 3).

Exact algebraic certificate (`surface_code_d3_summary`):

- all X and Z checks commute; stabilizer rank `8`; code dimension `1`;
- stabilizer group size `256`, normalizer size `1024`;
- no weight-1 or weight-2 normalizer element outside the stabilizer group
  (`low_weight_logical_count = 0`), and a weight-3 logical exists, so distance
  is exactly `3`.

Exact code-capacity benchmark (`surface_code_d3_code_capacity`): all `4^9 =
262144` Pauli errors are enumerated; the decoder is optimal given the
syndrome (largest total probability over the four logical cosets); no Monte
Carlo:

| noise | p=0.001 | p=0.01 | p=0.05 |
|---|---|---|---|
| depolarizing | `7.48587998e-6` | `7.35925935e-4` | `1.70191060e-2` |
| bit-flip | `1.79300990e-5` | `1.73098923e-3` | `3.68644319e-2` |
| phase-flip | `1.79300990e-5` | `1.73098923e-3` | `3.68644319e-2` |

Bit-flip and phase-flip rates coincide by self-duality. For bit-flip noise the
leading order is `18 p^2` (18 pairs along the three logical rows/columns); at
`p=0.001` the ratio is `17.9301`.

## 5. WP4 cross-validation - Qiskit/Aer deterministic bank (done, v1.97.0)

Implementation: `stochforge/quantum/validation.py`,
`examples/quantum_qiskit_crosscheck.py`; artifact
`results/quantum/qiskit_crosscheck.json`.

- 5 statevector circuits (Bell, GHZ-3, mixed Clifford/rotations, U3/phase,
  Toffoli+Sdg/Tdg): all overlap `|1 - <psi|phi>|` below `1e-10`; maximum
  probability difference `< 2.3e-16`;
- 3 single-qubit noisy channels (amplitude damping `0.2`, phase damping `0.25`,
  depolarizing `0.1`) applied to qubit 0 of a Bell pair: maximum density-matrix
  difference `< 4e-17` against Qiskit `DensityMatrix.evolve(Kraus(...))`;
- `available = True`, `all_ok = True` with Qiskit 2.6.3; if the optional
  dependency is absent the check reports an explicit unavailable record.

## 6. WP3 - quantum thermodynamic budgets, coherence residual and detailed balance (done, v1.98.0)

Implementation: `stochforge/quantum/thermo.py`, `thermal_chain_model` in
`stochforge/quantum/lindblad.py`, `quantum_thermo_benchmark` in
`stochforge/quantum/benchmarks.py`, `examples/quantum_thermo_benchmarks.py`;
artifact `results/quantum/thermo_benchmarks.json`. All entropies and rates in
this module are in nats.

### 6.1 Analytic proposition (proved here, not Lean-audited)

**Proposition Q1 (incoherent pinching budget).** Let `rho_t = exp(tL)(rho_0)`
be a Lindblad semigroup with stationary state `sigma` and let `P` be the
CPTP pinching onto an orthonormal basis. Suppose `sigma` is diagonal in this
basis and `P` commutes with the semigroup (`P L = L P`). Then for every `t`:

- `D(rho_t || sigma) = D(P rho_t || sigma) + C_rel(rho_t)`, where
  `C_rel(rho) = D(rho || P rho) = S(P rho) - S(rho) >= 0` is the relative
  entropy of coherence;
- the semigroup maps incoherent (basis-diagonal) states to incoherent states,
  hence is an incoherent CPTP semigroup and `C_rel(rho_t)` is nonincreasing;
- for the finite-time budgets
  `R_tot(T) = D(rho_0||sigma) - D(rho_T||sigma)` and
  `R_obs(T) = D(P rho_0||sigma) - D(P rho_T||sigma)` one has
  `R_obs(T) <= R_tot(T)` and the residual budget equals
  `R_tot(T) - R_obs(T) = C_rel(rho_0) - C_rel(rho_T) >= 0`;
- whenever `R_tot(T) > 0`, the visibility
  `kappa(T) = R_obs(T) / R_tot(T)` lies in `[0, 1]`, with `kappa = 1` iff
  `C_rel(rho_0) = C_rel(rho_T)` (in particular for every incoherent initial
  state).

The proof is: diagonal `sigma` gives the decomposition; `P L = L P` implies
`P exp(tL) = exp(tL) P`, so the semigroup is incoherent; monotonicity of the
relative entropy of coherence under incoherent CPTP maps gives
`C_rel(rho_T) <= C_rel(rho_0)`; rearranging yields the budget inequality.
This is an analytic proposition; unlike the Project A/B core it has not been
formalized in Lean.

### 6.2 Numerical benchmarks (exact dense propagation, finite evidence)

- **Thermal qubit** `omega=1, beta=1, gamma=0.3`:
  - diagonal excited initial state: `C_rel = 0` and `kappa = 1` to `< 1e-9`
    at `t = 0.5, 1, 2, 4`;
  - coherent initial state (Bloch `(0.6, 0, 0.5)`): `C_rel(0) = 0.216893`,
    `kappa(0.5) = 0.006745`, `kappa(2) = 0.005258`, `kappa(4) = 0.004535`;
    residual budget at `T=2` equals `0.162371` nats `= 0.216893 - 0.054521`;
    `total_entropy_production_rate` is positive along the trajectory.
- **Three-level thermal chain** (`energies=(0,1,2), beta=1, gamma=0.2`):
  - stationary state equals Gibbs to `1.1e-16`;
  - from a pure coherent initial state the Gibbs fidelity grows
    `0.504339 -> 0.728322 -> 0.806068 -> 0.891121 -> 0.961473` at
    `t = 0, 0.5, 1, 2, 4`; `kappa(0.5) = 0.039690`,
    `kappa(2) = 0.016814`; residual budgets are nonnegative;
  - diagonal initial state gives `kappa = 1` and zero residual.
- **Low-temperature qubit** `beta=3`: coherent initial state has
  `kappa(0.5..4) in [0.611, 0.660]`, residual coherence budget positive.
- All checks in `results/quantum/thermo_benchmarks.json` are `True`.

### 6.3 Detailed-balance diagnostics (including a negative result)

- `population_detailed_balance` checks `p_i Q_{ji} = p_j Q_{ij}` for the
  energy-basis population generator. It holds for the thermal qubit and the
  thermal chain (defects `0` and `3.5e-18`), with zero off-diagonal
  generation leak.
- `gns_detailed_balance_defect` checks self-adjointness of the Heisenberg
  generator in the GNS inner product `<A,B>_sigma = Tr(sigma A^dagger B)`.
  Pure dephasing has defect `0`; the coherent thermal qubit and thermal-chain
  generators have nonzero defects (`1.557917` for the qubit). Thus population
  detailed balance does **not** imply GNS detailed balance for these models;
  the diagnostic separates the two notions.
- Pointwise rate comparison is reported only as a diagnostic, not as an
  inequality: for the chain pure-coherent state at `t=0`, the observed
  population rate `0.008865` nats exceeds the Spohn rate `0.004668` nats
  (coherence residual is not monotone at the rate level). The proved
  finite-time statement is the budget inequality of Proposition Q1.

### 6.4 Two-bath coherent thermal bridge (v1.101.0)

Implementation: `two_bath_chain_model` (`lindblad.py`), `heat_currents`
(`thermo.py`), `thermal_bridge_benchmark`,
`examples/quantum_thermal_bridge.py`; artifact
`results/quantum/thermal_bridge.json`.

Three-level ladder `energies=(0,1,2)` with bath 0 (`beta=2.0`) on transition
`0-1`, bath 1 (`beta=0.5`) on transition `1-2`, `gamma=0.2`, and coherent
drive `0<->2` with matrix element `Omega`:

| drive Omega | `J_cold` into system | `J_hot` into system | entropy production | coherence `l1` |
|---|---|---|---|---|
| 0.0 | `~0` | `~0` | `~0` | `0` |
| 0.1 | `-0.000870` | `+0.000870` | `0.001305` | `0.07362` |
| 0.3 | `-0.007003` | `+0.007003` | `0.010505` | `0.19753` |
| 0.6 | `-0.020650` | `+0.020650` | `0.030975` | `0.29123` |

In every row: steady state is stationary, the two currents sum to zero
(energy conservation to `< 1e-16`), entropy production `-sum_k beta_k J_k`
is nonnegative, and the driven steady state has nonzero coherence.  Without
drive (`Omega=0`) there is no current and no coherence.  This is a coherent
thermal-bridge benchmark; we do not claim a heat-engine efficiency or
cooling COP from it.  All five checks are `True`.

## 7. WP4 - CPTP projection, coherent information and finite-shot tomography (done, v1.99.0)

Implementation: `stochforge/quantum/tomography.py`,
`tomography_robustness_benchmark`, `examples/quantum_tomography_robustness.py`;
artifact `results/quantum/tomography_robustness.json`.

- `project_choi_to_cptp` implements Smolin-Gambetta-Smith alternating
  projections onto the PSD cone and the trace-preserving affine subspace in
  the package Choi convention (`J = sum |K>><<K|`, TP marginal
  `sum_a J[i*d+a, j*d+a] = I`).  On random corrupted Choi matrices the
  projection converges to a CPTP point with final CP error `< 1e-9` and TP
  error `< 1e-12`.
- `pauli_transfer_matrix_from_channel` / `channel_from_pauli_transfer_matrix`
  and the raw `choi_from_pauli_transfer_matrix` are exact inverses: round-trip
  action error `< 4.5e-16` for identity, amplitude damping, depolarizing,
  phase damping and bit-flip channels.
- `coherent_information(channel, rho)` computes
  `S(E(rho)) - S((I x E)(|psi><psi|))` (bits); examples on `I/2`:
  identity `1.0`, depolarizing `p=0.1` `0.496816`, amplitude damping
  `gamma=0.2` `0.501955`, phase damping `gamma=0.1` `0.827872`,
  bit-flip `p=0.05` `0.709854`; pure inputs give zero.
- Finite-shot qubit process tomography: four input states
  (`|0>, |1>, |+>, |+i>`), three Pauli measurement axes, linear inversion in
  the Pauli basis, then CPTP projection.  12 trials per channel/shot count:
  - identity: mean process fidelity `0.9538` (50 shots), `0.9901` (1000),
    `0.9962` (10000); raw linear-inversion Choi is non-CP in all trials
    (`raw_cp_fraction = 0`), mean raw minimum eigenvalue `-0.2058` at 50 shots
    and `-0.0127` at 10000; projected matrices are CPTP in every trial;
  - depolarizing `p=0.05`: `0.9546 -> 0.9672 -> 0.9819 -> 0.9980`
    for `50 -> 200 -> 1000 -> 10000` shots; mean normalized Choi trace
    distance `0.1026 -> 0.0600 -> 0.0337 -> 0.0109`;
  - amplitude damping `0.2`: `0.9535 -> 0.9725 -> 0.9922 -> 0.9970`;
  - phase damping `0.1`: `0.9580 -> 0.9759 -> 0.9880 -> 0.9965`;
  - bit-flip `0.05`: `0.9533 -> 0.9718 -> 0.9834 -> 0.9971`.
- All checks in the artifact are `True`: exact PTM roundtrip, all projected
  channels CPTP, high-shot identity fidelity `> 0.995`, and fidelity growth
  with shots.
- CPTP projection is dimension-generic and also verified on a corrupted
  qutrit depolarizing channel (`dim=3`, `p=0.2`): the projected Choi matrix
  satisfies CP/TP with TP error `< 1e-9` and process fidelity `0.9700`.

### 7.1 General-dimension process tomography (qutrit benchmark, v1.104.0)

Implementation: `orthonormal_hermitian_basis`,
`tomography_probe_states`, `estimate_ptm_linear_inversion_general`,
`process_tomography` in `stochforge/quantum/tomography.py`;
`qutrit_tomography_benchmark`, `examples/quantum_qutrit_tomography.py`;
artifact `results/quantum/qutrit_tomography.json`.

- `orthonormal_hermitian_basis(d)` builds the generalized Gell-Mann basis
  (`I/sqrt(d)` plus normalized symmetric, antisymmetric and diagonal
  generators); orthonormality holds to `< 2.3e-16` for `d=2,3`.
- `tomography_probe_states(d)` returns `d^2` pure states (computational plus
  `+`/`+i` superpositions); the linear-inversion matrix has full rank
  (`d^2`) and condition numbers `3.23` (`d=2`) and `4.74` (`d=3`).
- Exact (`shots=None`) reconstruction of qutrit identity, depolarizing
  `p=0.2`, qutrit dephasing `gamma=0.15` and a random qutrit unitary gives
  raw Choi CP/TP and process fidelity `1.0` (to `< 1e-10`).
- Finite-shot qutrit benchmark (`n_trials=8` per point):
  - identity: mean process fidelity `0.937673` (100 shots) → `0.974550`
    (500) → `0.987852` (2000);
  - depolarizing `p=0.2` (`dim=3`): `0.866555` → `0.921293` → `0.970909`;
    mean normalized Choi trace distance `0.171928` → `0.099529` → `0.059630`;
  - raw linear-inversion Choi is non-CP in all 8 trials at 100 and 500 shots
    (`raw_cp_fraction = 0`) and in 5/8 at 2000 shots (`0.625`), while every
    projected channel is CPTP (`100%`).
- All four checks in the artifact are `True`.

The general spanning/inversion statement behind this construction is
Proposition 3 in `docs/QUANTUM_THEOREMS.md`.

## 8. WP2 - non-Markovian telegraph dephasing and logical revivals (done, v1.99.0)

Implementation: `stochforge/quantum/nonmarkov.py`,
`nonmarkovian_telegraph_qec_benchmark`, `examples/quantum_nonmarkov_qec.py`;
artifact `results/quantum/nonmarkov_qec.json`.

A symmetric classical telegraph process `s(tau) in {+1,-1}` with switching
rate `lambda` and coupling `g` produces an exact qubit dephasing channel with
coherence factor
`C(t) = [1,1] exp(t M) [1/2,1/2]^T`,
`M = [[-lambda + i g, lambda], [lambda, -lambda - i g]]`.
Every sampled channel is CPTP (`|C(t)| <= 1`), and the short-time expansion is
`C(t) = 1 - g^2 t^2/2 + O(t^3)`.

With `lambda = 0.2`, `g = 1.0`, sampling `t = 0, 0.25, ..., 6`:
- the channel path is **not CP-divisible**; the BLP measure for `|+>, |->`
  is `0.7319444515`, with positive trace-distance increments at 10 of 24
  sampled steps; coherence revives from `C(3) = -0.515132` to
  `C(6) = +0.252707`;
- five-qubit code logical entanglement fidelity revives from
  `0.013922` at `t=3` to `0.033800` at `t=4` and `0.383952` at `t=6`;
  the 3-qubit repetition code revives from `0.431652` (t=3) to `0.508069`
  (t=6);
- a weak-coupling Markov reference `exp(-g^2 t/(2 lambda))` decays to
  `3.06e-7` at `t=6`, while the telegraph coherence remains `0.2527`.
- All five benchmark checks are `True`.

### 8.1 Correlated multi-qubit collective telegraph noise (v1.101.0)

Implementation: collective factors in `stochforge/quantum/nonmarkov.py`,
`correlated_telegraph_qec_benchmark`,
`examples/quantum_correlated_nonmarkov_qec.py`; artifact
`results/quantum/correlated_nonmarkov_qec.json`.

One telegraph environment with Hamiltonian coupling
`(g/2) s(t) sum_q Z_q` (all couplings equal to 1; `lambda=0.2, g=0.2`) gives
the 32x32 collective dephasing channel with factors
`C((g/2)(z_m - z_k), t)`.  The 32x32 factor matrix is PSD at every sampled
time (minimum eigenvalue `-5.0e-15`, numerical zero), confirming complete
positivity of the sampled channel.

- 3-qubit repetition code: `c_L(t)=C(3g,t)`, logical fidelity
  `(1+c_L^2)/2` dips to `0.513508` at `t=4` and revives to `0.550641` at
  `t=6` (coherence factor `-0.164364 -> -0.318248`, modulus revives).
- 5-qubit code with ideal syndrome recovery: logical fidelity `1.0` at `t=0`,
  `0.989393` at `t=2`, `0.904652` at `t=4`, `0.760303` at `t=6`,
  `0.643245` at `t=8` (no revival inside the sampled window).
- All four checks in the artifact are `True`.  The CPTP proof and exact
  repetition-code fidelity formula are Theorem 4 in `docs/QUANTUM_THEOREMS.md`.

## 9. WP6 - local desktop lab integration (done, v1.99.0)

- New module `stochforge/lab/quantum.py`: reads committed artifacts under
  `results/quantum/`, exposes `quantum_summary()` and `quantum_artifact(name)`;
  missing artifacts are reported explicitly and no network is used.
- Local HTTP API: `GET /api/quantum/summary` and
  `GET /api/quantum/artifact/<name>`; unknown names return HTTP 404.
- Desktop web UI (`stochforge/lab/web/index.html`) gains a **Quantum** tab
  that loads the summary, renders artifact cards with check status and
  highlights, and shows the raw summary JSON.
- The summary exposes 16 artifacts and 46 check flags (all true by default),
  including all three WP1 scans and both optimization artifacts, both
  circuit-level surface-code benchmarks (with and without idle noise), the
  correlated telegraph QEC artifact, the two-bath thermal bridge and the
  qutrit tomography benchmark; the endpoints and tab are covered by tests.

## 10. WP2 - circuit-level surface-code memory experiment (done, v1.100.0)

Implementation: `stochforge/quantum/circuit_noise.py`,
`circuit_level_surface_code_benchmark`,
`examples/quantum_circuit_level_surface_code.py`; artifact
`results/quantum/circuit_level_surface_code.json`.

**Circuit.** Distance-3 rotated surface-code patch (`surface_code_d3_*`):
9 data qubits, 4 X-check ancillas and 4 Z-check ancillas (17 qubits total),
3 syndrome-extraction rounds (144 operations), memory-Z experiment.  There
are 24 detectors: 4 first-round Z checks (deterministic for the initial
`|0...0>` state), 16 consecutive-round syndrome differences and 4 final
data-vs-last-round Z-check parities.  CNOT orders for the two weight-4 X
checks are chosen with vertical last-two targets so that a weight-2 hook
error is not a horizontal (logical-direction) pair.

**Noise model.** Circuit-level depolarizing without idle errors: single-qubit
depolarizing with probability `p` after every H/reset; two-qubit depolarizing
with probability `p` after every CX (15 non-identity pairs each `p/15`);
measurement outcome flip with probability `p`.  The memory experiment is
simulated exactly in the Pauli frame (classical bitmasks, no statevector
approximation) and decoded by a weighted minimum-order lookup over all
elementary faults and pairs of faults at distinct operation slots.

**Fault model.** 1248 elementary faults: 72 reset Paulis, 72 H-gate Paulis,
1080 CX Pauli pairs, 24 measurement flips; decoder tables cover 229 single
syndromes and 13738 pair syndromes.  Single-fault certificate:

- 168 elementary faults have a logical effect, but **0** have zero syndrome;
- **0** single faults are misdecoded by the weighted lookup;
- the leading-order `O(p)` logical-failure coefficient is exactly `0.0`.

**Monte Carlo results** (10000 shots per point, seed 2027):

| p | logical errors / shots | logical error rate | undecoded syndrome fraction |
|---|---|---|---|
| 0.0005 | 0 / 10000 | `0.0` | `0.0` |
| 0.001 | 4 / 10000 | `0.0004` | `0.0001` |
| 0.002 | 14 / 10000 | `0.0014` | `0.0009` |
| 0.005 | 69 / 10000 | `0.0069` | `0.0129` |
| 0.01 | 315 / 10000 | `0.0315` | `0.0703` |
| 0.02 | 980 / 10000 | `0.0980` | `0.2764` |

Noiseless shots give zero logical errors and zero detector weight.  All five
checks in the artifact are `True`.  Limitations are explicit: the decoder is
not MWPM/ML and leaves syndromes outside its single/pair tables uncorrected;
the noise model omits idle errors; results are Monte Carlo evidence, not an
exact threshold theorem.

**Exact quadratic law (Theorem 2 in `docs/QUANTUM_THEOREMS.md`).**  For the
base circuit/decoder/noise model the failure probability has exact expansion
`P_fail(p) = c2 p^2 + O(p^3)` with `c1 = 0` and
`c2 = 43867/225` (`194.9644...`), obtained by integer summation over 42207
failing pairs out of 770424 distinct-slot pairs; stored as
`exact_leading_order` in `results/quantum/circuit_level_surface_code.json`.

### 10.1 Per-layer idle-noise extension (v1.105.0)

Implementation: `build_layered_memory_circuit`,
`MemoryFaultModel(..., idle_noise=True)`,
`circuit_level_idle_surface_code_benchmark`,
`examples/quantum_circuit_level_idle.py`; artifact
`results/quantum/circuit_level_idle.json`.

The layered schedule has 8 nominal layers per round (24 layers total):
ancilla reset, X-check Hadamards, four CNOT steps, X-check Hadamards, ancilla
measurement.  Qubits not touched in a layer receive independent single-qubit
depolarizing noise with probability `p` (X,Y,Z each `p/3`); gate, reset,
measurement and CNOT noise are the same as in the base model.  CNOTs within a
layer follow `CHECK_CNOT_ORDER`; this is a nominal layered schedule, not a
calibrated hardware timing model.

- 630 additional idle Pauli elementary faults: 1878 elementary faults in
  total; decoder tables cover 297 single and 23580 pair syndromes.
- Single-fault certificate for the idle model: 276 single faults have a
  logical effect, 0 have zero syndrome, 0 are misdecoded, and the leading
  `O(p)` failure coefficient is `0.0`.
- Monte Carlo comparison (5000 shots per point, seed 2027):

| p | no-idle logical error | idle logical error | idle undecoded fraction |
|---|---|---|---|
| 0.0005 | `0.0` | `0.0006` | `0.0002` |
| 0.001 | `0.0002` | `0.0030` | `0.0012` |
| 0.002 | `0.0004` | `0.0148` | `0.0118` |
| 0.005 | `0.0068` | `0.0678` | `0.1098` |
| 0.01 | `0.0284` | `0.2166` | `0.4042` |

Idle noise worsens the logical error rate at every sampled `p`, as expected;
all five checks in the artifact are `True`.  Limitations: the decoder is
still the single/pair lookup (not MWPM/ML), and high-`p` undecoded fractions
are large, so these are finite Monte Carlo comparisons, not a threshold
theorem.

**Exact quadratic law (Theorem 2).**  For the idle-noise model the exact
expansion is `P_fail(p) = c2 p^2 + O(p^3)` with `c1 = 0` and
`c2 = 529292/225` (`2352.4088...`), from 92916 failing pairs out of 1754169
distinct-slot pairs; stored as `single_fault_stats.idle.exact_leading_order`
in `results/quantum/circuit_level_idle.json`.  The no-idle entry reproduces
`43867/225`.

## 11. What is open

- WP1: no quantum non-CP moment counterexample found yet (three random scans,
  5000 trials total plus 10 three-level and 6 dim-2 differential-evolution
  restarts, no negative feasible witness; best feasible value lowered to
  `+0.00456`); need a different non-random construction or a no-go theorem.
- WP2: MWPM/ML decoding for circuit-level surface-code thresholds (idle noise
  and correlated collective dephasing are now recorded); threshold extraction
  needs a larger-distance patch and a stronger decoder.
- WP3: finite-time thermodynamic uncertainty relations and genuine
  heat-engine/refrigerator COP benchmarks beyond the coherent thermal bridge.
- WP4: SDP-based CPTP projection and tomography with finite-sample
  measurement-basis calibration; general-dimension linear-inversion
  tomography is now implemented and benchmarked on qutrit channels.
- B4z phase-type realization at r=2 remains a separate open realization step
  for the full phase-type converse at two ports.
