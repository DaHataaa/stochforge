# Quantum Computing Results Ledger

Status: 2 January 2027, `stochforge` v1.98.0. This ledger records completed
toolkit items, exact certificates, and finite numerical evidence. It is not a
claim of quantum advantage. See `docs/QUANTUM_PLAN.md` for the full research
roadmap.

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

## 7. What is open

- WP1: no quantum non-CP moment counterexample found yet; need optimized
  search or a no-go theorem.
- WP2: logical channel tomography under non-Markovian noise beyond the Pauli
  stabilizer benchmark; circuit-level (hook-error) surface-code noise.
- WP3: finite-time thermodynamic uncertainty relations and driven
  thermal-machine workloads beyond the passive Gibbs-sampler benchmarks.
- WP4: tomography-error robustness study and CPTP projection.
- B4z phase-type realization at r=2 remains a separate open realization step
  for the full phase-type converse at two ports.
