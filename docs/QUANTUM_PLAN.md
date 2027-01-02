# Quantum Computing Research Plan: Proven Foundation, Local Toolkit, and Roadmap

Status: 2 January 2027, `stochforge` v1.106.0. This document is deliberately
separated into **what is already proved** and **what is planned**. The plan is
a research agenda, not a claim of achieved quantum advantage.

## 1. Proven foundation (reusable results)

The quantum programme is built on proved results from Project A and Project B.
All statements below are backed by the papers, exact rational artifacts, Python
tests and the Lean 4 audit (`lean_l2/LeanL2`, 168 audited declarations, axioms
only `[propext, Classical.choice, Quot.sound]`).

### 1.1 Project A: observed semi-Markov thermodynamics and visibility

- Exact semi-Markov reduction of deterministic coarse-grainings under the
  renewal / conditional-entry hypothesis, phase-type normalization and
  stationary flux weights (Theorems A1-A2).
- Exact observed relative-entropy rate and finite-horizon residual identity
  `KL_hidden = KL_observed + residual`, `residual >= 0`, hence
  `0 <= R_obs <= sigma_hidden` and `kappa = R_obs / sigma_hidden in [0, 1]`
  (Theorems A3-A5).
- Two-block shielding, three-block complete hiding and universal complete
  shielding for every number of observed blocks (Theorems A6, A7, A11).
- Exact edge/timing decomposition
  `R_obs = R_edge + R_time` with `R_edge >= 0`, `R_time >= 0`
  (Theorem A10).
- Endpoint characterizations of `kappa = 0` and `kappa = 1` (Theorem A12);
  fixed-law full visibility spectrum `kappa in (0, 1]` (Theorem A14);
  strict non-attainment and residual-free Markov-renewal lift characterization
  (Theorems A15-A16).
- Canonical blind-cycle family: exact finite-`rho` reduction, Lean-verified
  limit `kappa = 3(a+b+e)/(3a+4b+3e) in [3/4, 1]` (Theorem B1), block normal
  form and convexity defects (Proposition A17), certified two-state lower
  bound (Theorem A18), and uniform positive gap over all finite hidden
  dimensions (Theorem A19).

### 1.2 Project B: symmetric-tilt Loewner and complete-positivity obstructions

- Tight lifts force the symmetrized observed kernel `M(t)` to be completely
  monotone in Loewner order (Theorem B1), including boundary-support and
  support-general versions (Theorems B1b, B1c).
- Complete positivity of `M(0)` (Theorem B1d), of every multi-time moment
  matrix with nonnegative tests (Theorem B1e), and of `M(t)` at every time
  (Corollary B1f) are strictly stronger necessary conditions.
- Quantitative gap bounds from negative derivative/Hankel minors and moment
  eigenvalues (Corollary B2, Corollary B3, Theorem B4i), stable under kernel
  perturbations (Theorem B4j).
- Strict obstruction hierarchy proved by exact rational five-port
  counterexamples (Theorems B4d-B4h, Corollary B4l).
- Four-port reduction to copositive matrices (Proposition B4n); exact rational
  four-port counterexample B4u, minimality B4u.1, and three-port counterexample
  B4v (valid phase-type realizations included).
- Two-port structure: two arbitrary-rank PSD atoms at two rates always pass
  (B4x); rate-ordered sign principle (B4y). Conjecture B4w is **refuted** by
  the exact rational two-port counterexample B4z:
  `w0=(3710,160)`, `w1=(3098,-1456)`, `w2=(2317,3787)`,
  `M(t)=e^{-t}S0+e^{-2t}S1+e^{-3t}S2`, four point-mass tests at
  `s_i = i ln(3/2)`, `8x8` moment matrix with
  `<C_D, K> = -3627109816/59049 < 0`.
  Thus the minimal port count for automatic multi-time CP moment positivity is
  exactly 2. The matrix-level counterexample is exact; constructing a finite
  phase-type observed law with the same two-port obstruction remains a
  separate realization question.
- Exact rational certificates and Lean-checked core identities are in
  `results/project_b/` and `examples/project_b_*.py`.

### 1.3 What this means for quantum computing

The Project B chain is a general **hidden-memory detector**: if a measured or
modelled block kernel fails complete positivity of its multi-time moment
matrix, no tight finite-dimensional Markovian dilation with positive hidden
pathways can reproduce the observed statistics. In quantum processors, the
environment, leakage levels, control crosstalk and two-level-system defects are
natural hidden sectors. The same mathematics therefore gives:

1. a principled way to separate Markovian noise from hidden-memory /
   non-Markovian noise in reconstructed process kernels;
2. exact copositive witnesses (not only PSD tests) for certifying that a
   candidate noise model is not a CP-divisible hidden Markov model;
3. thermodynamic lower-bound machinery (visibility, residual, symmetric tilt)
   for noisy quantum gates, quantum error correction and open-system
   benchmarks.

## 2. Local quantum toolkit (already implemented)

Package: `stochforge.quantum` (pure NumPy/SciPy dense simulation; optional
Qiskit and Qiskit-Aer interoperability detected locally).

| Module | Main capabilities |
|---|---|
| `stochforge.quantum.linalg` | Pauli/Clifford matrices, Kronecker products, partial trace, density-matrix validation, purity, von Neumann entropy, Umegaki relative entropy, fidelity, trace distance, negativity, coherence, Bloch vectors, random states/unitaries |
| `stochforge.quantum.circuits` | `QuantumCircuit` with `h,x,y,z,s,t,sdg,tdg,rx,ry,rz,u3,p,cx,cz,cy,swap,ccx`, exact statevector/density matrix, expectation values, sampling, Kraus noise model, Qiskit export/import |
| `stochforge.quantum.channels` | Kraus channels, Choi matrices, CP/TP/unital checks, Kraus rank, channel composition and tensor products, Pauli transfer matrix, entanglement/process fidelity, depolarizing/amplitude/phase damping/bit/phase/Pauli noise |
| `stochforge.quantum.lindblad` | Lindblad master equation, Liouvillian superoperator, propagation, steady states, Gibbs states, Spohn entropy production, thermal qubit model, relative-entropy decay |
| `stochforge.quantum.qec` | Three-qubit repetition-code bit/phase-flip benchmarks, ideal recovery map, stabilizer projectors, five-qubit code summary, syndrome extraction and logical channel tomography, exact distance-3 rotated surface-code certificate and code-capacity benchmark |
| `stochforge.quantum.obstructions` | Project-B moment-matrix bridge, kernel sampling at sums of test times, CP screen, Horn principal witnesses, exact artifact screening |
| `stochforge.quantum.benchmarks` | Reproducible Bell/GHZ/noise/thermal/QEC benchmark suite -> `results/quantum/quantum_benchmark.json`; WP2 logical channel atlas -> `results/quantum/qec_benchmarks.json` |
| `stochforge.quantum.process` | WP1 projected quantum kernels, symmetrized active kernels, witness bank, vectorized batch scoring and projected-kernel scans -> `results/quantum/process_moment_scan*.json` |
| `stochforge.quantum.optimize` | WP1 differential-evolution search over 3-level and 2-level Lindblad families with DN penalties -> `results/quantum/process_moment_optimize*.json` |
| `stochforge.quantum.thermo` | WP3 observed/hidden entropy budgets with pinching, visibility `kappa`, coherence residual, population and GNS detailed-balance diagnostics -> `results/quantum/thermo_benchmarks.json` |
| `stochforge.quantum.tomography` | WP4 CPTP projection (Smolin-Gambetta-Smith), PTM/Choi inversion, coherent information, finite-shot qubit and general-dimension (qutrit) process tomography -> `results/quantum/tomography_robustness.json`, `results/quantum/qutrit_tomography.json` |
| `stochforge.quantum.nonmarkov` | WP2 exact classical-telegraph dephasing channels, BLP backflow and coded logical revivals -> `results/quantum/nonmarkov_qec.json` |
| `stochforge.quantum.circuit_noise` | WP2 circuit-level Pauli-frame memory-Z simulator for the distance-3 surface code, optional per-layer idle noise, weighted single/pair lookup decoder -> `results/quantum/circuit_level_surface_code.json`, `results/quantum/circuit_level_idle.json` |
| `stochforge.quantum.thermo` | WP3 also includes `two_bath_chain_model`/`heat_currents` coherent thermal-bridge benchmark -> `results/quantum/thermal_bridge.json` |
| `stochforge.lab.quantum` | WP6 local-lab summary/artifact reader and `/api/quantum/*` endpoints, Quantum tab in the local desktop UI |
| `docs/QUANTUM_THEOREMS.md` | Formal theorem/proposition ledger with proofs and exact finite certificates (Theorems 1-2, Propositions 3 & 5, Theorem 4) |
| `stochforge.quantum.validation` | Deterministic Qiskit/Qiskit-Aer cross-validation bank -> `results/quantum/qiskit_crosscheck.json` |
| `stochforge.quantum.__main__` | `python -m stochforge.quantum info|bench|demo` |

Optional extras: `pip install -e .[quantum]` installs `qiskit` and
`qiskit-aer`. The local toolkit never requires network access at runtime.

Quick commands:

```powershell
python -m stochforge.quantum info
python -m stochforge.quantum demo
python -m stochforge.quantum bench
python examples\quantum_benchmark.py
python -m pytest tests\test_quantum.py -q
```

## 3. Research plan: from certified obstructions to quantum-computing tools

The plan is organized into work packages (WP0-WP6), ordered by feasibility and
by the chance of producing a defensible result rather than a benchmark claim.

### WP0 - Foundation and reproducibility (done)

- Local simulator, channel/Lindblad/QEC libraries, optional Qiskit bridge.
- Benchmark artifact and regression tests.
- Exact links to Project B artifacts (`b4w_r2_counterexample.json`, B4u/B4v).

### WP1 - Quantum process-moment diagnostics (first breakthrough target)

**Question.** When does a reduced quantum noise process admit a tight finite
Markovian dilation, and when does a multi-time moment witness certify hidden
non-Markovian memory?

Concrete tasks:

1. Define projected quantum block kernels from a Lindblad semigroup and a POVM
   readout, `H_ab(t) = Tr[P_b exp(tL)(P_a / Tr P_a)]`, and construct the
   symmetrized active kernel `M_ab = sqrt(H_ab H_ba)`.
2. Sample `M` at finite test times (or finite test windows) and evaluate the
   Theorem B1e moment matrix and copositive witnesses (Horn pads, B4z-style
   copositive matrices, exact rational candidates).
3. Search structured quantum models (3-4 level systems, two observed
   subspaces, coherent drives, amplitude/phase damping) for certified negative
   moment witnesses; classify the smallest quantum example.
4. Compare the quantum witness with standard non-Markovianity measures (CP
   divisibility, trace-distance revival, BLP measure) and with the classical
   B4z obstruction.
5. Deliverable: `results/quantum/process_moment_scan.json` and a paper-ready
   theorem/proposition with exact rational certificate if a non-CP quantum
   kernel is found.

**Falsifiable hypotheses.**

- H1a: there exists a 2-port observed quantum block with a finite-dimensional
  Lindblad generator and a negative multi-time CP moment witness, despite
  `M(t)` being Loewner completely monotone and entrywise nonnegative.
- H1b: for a broad class of unital quantum channels the multi-time sym
  moment matrix stays CP; identify the structural condition (e.g. commuting
  Hamiltonian and jump operators, or classical-quantum split).

### WP2 - Noise-aware quantum error correction

- Extend the current three-qubit repetition and five-qubit code utilities to
  full syndrome extraction, logical channel tomography and small surface-code
  patches via stabilized/density-matrix simulation.
- Benchmarks: logical error rate and logical channel fidelity under
  depolarizing, amplitude damping, biased Pauli and correlated/non-Markovian
  noise; compare with CP moment witnesses as a design constraint.
- Apply exact rational / interval certificates of Project A/B to certify
  non-Markovian noise budgets.
- Deliverable: `results/quantum/qec_benchmarks.json` and a code/noise atlas.

### WP3 - Quantum thermodynamics and Gibbs samplers

- Use the Lindblad solver and Spohn entropy production to benchmark quantum
  thermalization, quantum detailed balance and finite-time thermodynamic
  uncertainty relations.
- Map Project A's visibility `kappa` and residual identity to open quantum
  systems with observed subspaces; quantify hidden entropy production in
  quantum reset, cooling and Gibbs-sampling primitives.
- Deliverable: thermodynamic diagnostics for qubit/oscillator Lindblad models
  and a certified lower-bound workflow for quantum thermal machines.

### WP4 - Channel geometry, CP-divisibility and noise learning

- Implement CPTP projection / channel reconstruction from process tomography,
  Choi-rank and Kraus-rank diagnostics, CP-divisibility tests for channel
  paths, coherent information and entanglement fidelity benchmarks for small
  channels.
- Use Qiskit/Aer as an independent simulator for cross-checks; keep the local
  NumPy toolkit as the reproducibility baseline.
- Deliverable: channel benchmark suite and tomography-error robustness study.

### WP5 - Near-term computational targets and honest advantage criteria

Candidate projects with clear success criteria:

1. **Certified non-Markovian witness for a synthetic quantum device**: exact
   moment witness + explicit Lindblad/process-tensor construction + robustness
   under perturbations.
2. **CP-aware noise-mitigation compiler**: enforce CPTP constraints on learned
   noise models; benchmark logical fidelity on small codes.
3. **Thermodynamic quantum algorithm diagnostics**: estimate hidden entropy
   production and irreversibility in dissipative quantum circuits.
4. **Benchmark standard**: publish open local benchmark scripts, exact
   certificates and negative results.

We explicitly distinguish (i) proved theorems, (ii) exact rational/computational
certificates, (iii) numerical evidence, and (iv) speculative advantage claims.

### WP6 - Software, data and community integration

- Keep all quantum functionality local and reproducible; optional Qiskit/Aer
  only for interoperability.
- Add quantum APIs to the StochForge lab server/desktop in a later release;
  expose benchmark artifacts and theorem-status tables.
- Version all exact certificates and release assets with the main repository.

## 4. Immediate 30-day checklist

- [x] Implement WP1 projected-kernel search over a structured family of 3-4
  level Lindblad generators; save exact/numerical scan
  (`examples/quantum_wp1_scan.py`, `results/quantum/process_moment_scan.json`:
  1000 trials, 465 DN, 0 negative witnesses; H1a not found in the random pilot).
- [x] Implement CP-divisibility and BLP non-Markovianity diagnostics in
  `channels.py` / `benchmarks.py`.
- [x] Add five-qubit syndrome-extraction circuit and logical channel benchmark
  (`qec_noise_atlas`, `results/quantum/qec_benchmarks.json`), plus
  three-qubit repetition tomography and the exact distance-3 rotated
  surface-code code-capacity benchmark.
- [x] Add `docs/QUANTUM_RESULTS.md` with theorem/certificate ledger as results
  arrive.
- [x] Cross-validate all statevector/density-matrix outputs against Qiskit/Aer
  on a deterministic test bank (`stochforge/quantum/validation.py`,
  `results/quantum/qiskit_crosscheck.json`: 5 circuits + 3 noisy channels,
  all consistent with Qiskit 2.6.3).

Completed beyond the initial checklist (v1.98.0): WP3 base layer -
`stochforge/quantum/thermo.py`, `thermal_chain_model`, and
`results/quantum/thermo_benchmarks.json`: analytic Proposition Q1 for
incoherent pinching budgets, observed/hidden entropy budgets and visibility
`kappa` for thermal qubit and 3-level Gibbs-sampler trajectories (diagonal
states `kappa=1`, coherent states `0<kappa<1`), plus population and GNS
detailed-balance diagnostics (population DB holds; GNS defect is nonzero for
the coherent thermal generators and zero for pure dephasing).

Completed in v1.99.0:
- WP4 tomography-error robustness and CPTP projection: Smolin-Gambetta-Smith
  projection, exact PTM/Choi inversion, coherent information, finite-shot
  qubit process tomography atlas (`results/quantum/tomography_robustness.json`);
- WP2 non-Markovian QEC noise: exact telegraph dephasing channels, BLP
  backflow `0.731944` and five-qubit logical fidelity revival
  `0.013922 (t=3) -> 0.383952 (t=6)` (`results/quantum/nonmarkov_qec.json`);
- WP6 lab integration: `/api/quantum/summary`,
  `/api/quantum/artifact/<name>` and the local Quantum UI tab.

Completed in v1.100.0:
- WP2 circuit-level surface-code memory experiment: Pauli-frame simulator with
  3 rounds, 24 detectors, 1248 elementary faults, single-fault `O(p)`
  coefficient `0.0`; logical error rate `0.0004` (p=0.001), `0.0069` (p=0.005),
  `0.0315` (p=0.01) at 10000 shots (`results/quantum/circuit_level_surface_code.json`);
- WP4 dimension-generic CPTP projection verified on a corrupted qutrit channel;
- WP6 lab summary extended to 8 artifacts / 24 checks.

Completed in v1.101.0:
- WP1 extended projected-kernel scan: 3000 trials on dims `(2,3,4,5)`, new
  time grid, 200 witnesses; 1207 DN, 1793 not PSD, 0 negative witnesses, best
  normalized witness `+0.00808172295675`
  (`results/quantum/process_moment_scan_large.json`);
- WP2 correlated collective telegraph dephasing: PSD factor matrix,
  repetition-code fidelity revival `0.513508 (t=4) -> 0.550641 (t=6)`,
  5-qubit logical fidelity `0.989393 (t=2) -> 0.643245 (t=8)`
  (`results/quantum/correlated_nonmarkov_qec.json`);
- WP3 coherent two-bath thermal bridge: stationary states, zero current at
  zero drive, entropy production `0.030975` and coherence `l1=0.29123` at
  `Omega=0.6` (`results/quantum/thermal_bridge.json`);
- WP6 lab summary extended to 11 artifacts / 34 checks.

Completed in v1.102.0:
- WP1 big-bank vectorized witness scan: 1000 trials, 3057 copositive
  witnesses, 465 DN, 0 negative witnesses, best `+0.00567155539107`
  (trial 777); vectorized batch scorer validated against scalar scan
  (`results/quantum/process_moment_scan_bigbank.json`);
- WP6 lab summary extended to 12 artifacts / 35 checks.

Completed in v1.103.0:
- WP1 derivative-free optimized searches (`stochforge/quantum/optimize.py`):
  3-level structured family (10 DE restarts, no feasible DN candidate,
  best infeasible witness `+0.060878`) and dim-2 refinement around pilot
  trial 777 (6 DE restarts, best feasible DN witness `+0.004563384393688`,
  verified against two 3057-witness banks, still positive); no negative
  feasible witness found (`results/quantum/process_moment_optimize.json`,
  `results/quantum/process_moment_optimize_dim2.json`);
- WP6 lab summary extended to 14 artifacts / 37 checks.

Completed in v1.104.0:
- WP4 general-dimension process tomography: generalized Gell-Mann
  orthonormal basis, `d^2` probe states, exact and finite-shot qutrit
  tomography with CPTP projection (`results/quantum/qutrit_tomography.json`):
  identity process fidelity `0.937673 -> 0.987852` and depolarizing `p=0.2`
  `0.866555 -> 0.970909` for `100 -> 2000` shots; all projected channels
  CPTP; exact reconstruction fidelity `1.0`;
- WP6 lab summary extended to 15 artifacts / 41 checks.

Completed in v1.105.0:
- WP2 circuit-level per-layer idle-noise extension (`MemoryFaultModel(...,
  idle_noise=True)`, `build_layered_memory_circuit`): 630 idle Pauli faults,
  1878 elementary faults total, single-fault `O(p)` coefficient `0.0`;
  idle noise worsens logical error (`0.0284 -> 0.2166` at `p=0.01`, 5000
  shots) (`results/quantum/circuit_level_idle.json`);
- WP6 lab summary extended to 16 artifacts / 46 checks.

Completed in v1.106.0 (formal statements and proofs collected in
`docs/QUANTUM_THEOREMS.md`):
- Theorem 1: exact closed-form code-capacity failure polynomials for the
  distance-3 patch under bit/phase-flip noise (`18 p^2(1-p)^7 + ... + p^9`,
  leading `18 p^2`) and canonical depolarizing decoder (`33/4 p^2` leading);
- Theorem 2: exact quadratic circuit-level failure law
  `P_fail(p) = c2 p^2 + O(p^3)` with rational `c2 = 43867/225` (base) and
  `c2 = 529292/225` (idle noise), proved by finite fault expansion and
  exhaustive integer pair summation;
- Proposition 3: general `d >= 2` probe-state spanning and exact
  linear-inversion tomography;
- Theorem 4: CPTP proof for collective telegraph dephasing and exact
  repetition-code logical fidelity `(1 + |C_t(g sum alpha_q)|^2)/2`;
- Proposition 5: incoherent pinching entropy budget and visibility
  `kappa in [0,1]`.

Next targets (not yet completed): WP1 different non-random construction or
no-go theorem; WP2 MWPM/ML decoding and larger-distance thresholds; WP3
finite-time thermodynamic uncertainty relations and heat-engine/COP
benchmarks; WP4 SDP-based CPTP projection.

## 5. Risks and limitations

- Dense simulation is limited to small systems (roughly `n <= 10` qubits for
  statevectors, `n <= 6` for dense density matrices/Lindblad superoperators).
  Tensor-network or stabilizer backends are future work.
- The B4z counterexample is a matrix-level obstruction; a finite phase-type
  quantum/classical realization at `r=2` is an open realization step unless
  explicitly constructed.
- Numerical SDP/Lindblad scans are evidence, not proof; only exact rational
  certificates and Lean-checked core identities are treated as formal.
- No cloud quantum backend is required or used; optional Qiskit/Aer runs are
  local and reproducible.
