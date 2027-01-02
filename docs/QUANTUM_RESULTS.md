# Quantum Computing Results Ledger

Status: 2 January 2027, `stochforge` v1.96.0. This ledger records completed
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

## 4. What is open

- WP1: no quantum non-CP moment counterexample found yet; need optimized
  search or a no-go theorem.
- WP2: logical channel tomography under non-Markovian noise beyond the Pauli
  stabilizer benchmark.
- WP3: certified thermodynamic bounds for quantum Gibbs samplers.
- B4z phase-type realization at r=2 remains a separate open realization step
  for the full phase-type converse at two ports.
