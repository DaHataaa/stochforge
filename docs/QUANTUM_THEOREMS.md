# Quantum Computing: Formal Theorems and Proofs

Status: 2 January 2027, `stochforge` v1.106.0. This document collects **formal
statements with proofs** obtained in the quantum-computing programme. It is
separate from the results ledger (`docs/QUANTUM_RESULTS.md`): numerical scans,
benchmarks and negative searches are recorded there, while here every claim is
a theorem, proposition or exact finite certificate with an explicit argument.

Labels used below:

- **Theorem / Proposition** - analytic proof given here (not Lean-audited
  unless explicitly stated);
- **Exact certificate** - finite statement verified by exhaustive integer or
  rational computation in the repository and covered by tests;
- **Numerical evidence** - Monte Carlo or optimization output, never used as a
  proof of a general statement.

## 1. Theorem 1 (exact code-capacity failure law for the distance-3 patch)

Let the 9-data-qubit rotated surface-code patch be the one defined in
`stochforge/quantum/qec.py` (`surface_code_d3_stabilizers`), with logical
`X_L = XXXIIIIII`, logical `Z_L = ZIIZIIZII`.  Let `P_can(p)` be the logical
failure probability of a fixed canonical minimum-weight coset decoder (for
each syndrome choose a minimum-weight Pauli representative and correct it),
under i.i.d. bit-flip noise with error probability `p`.

**Theorem 1.** For every `p in [0, 1]`,

```
P_can(p) = sum_{k=0}^9 n_k p^k (1-p)^(9-k),
n = (0, 0, 18, 56, 57, 69, 28, 18, 9, 1).
```

The same polynomial holds for phase-flip noise.  For the optimal (MAP over the
four logical cosets) decoder, `P_opt(p) = P_can(p)` for `0 <= p <= 1/2`, and
`P_opt(p) = P_can(1-p)` for `1/2 <= p <= 1` (complement symmetry of the
bit-flip channel: flipping all nine bits maps probability `p` to `1-p`).
In particular `P_opt(p) = 18 p^2 + O(p^3)` as `p -> 0`.

**Proof.** A bit-flip error is completely specified by the subset
`S subset {0,...,8}` of flipped qubits: it has probability
`p^|S| (1-p)^(9-|S|)`.  Whether the decoder fails depends only on `S` (the
logical class of `S` modulo the stabilizer group and the canonical coset
representative of its syndrome).  Exhaustive enumeration of all `2^9 = 512`
subsets (implemented through the `4^9` Pauli table in
`_surface_code_d3_error_table` and tested in
`test_formal_theorems_exact_closed_forms_and_leading_coefficients`) gives
exactly `n_k` failing subsets of weight `k`; grouping by `|S|` gives the
displayed polynomial.  The `k=2`
coefficient is `18` because a two-qubit X error on any horizontal pair of the
three logical rows has the same Z-check syndrome as the third qubit of that
row, so the canonical correction leaves a weight-3 logical X (there are
`3 rows x 3 pairs = 9` horizontal pairs, and `9` vertical pairs giving the
same count by self-duality).  Phase-flip noise is exchanged with bit-flip
noise by the code's X/Z duality and has the same weight enumerator.  The MAP
complement statement follows from the symmetry of the binomial weights
`p^k (1-p)^(9-k) <-> p^(9-k)(1-p)^k` under `p <-> 1-p`; for `p <= 1/2` the
minimum-weight coset representative is the maximum-likelihood one, as checked
exhaustively over all 256 syndromes (and used in the artifact
`qec_benchmarks.json`).  QED.

**Exact certificate.** `results/quantum/qec_benchmarks.json` stores the two
failure weight enumerators

```
bit_flip_or_phase_flip:       [0, 0, 18, 56, 57, 69, 28, 18, 9, 1]
canonical_depolarizing:        [0, 0, 132, 1592, 7692, 23424, 46716, 58104, 43380, 15568]
```

and compares the closed form `surface_code_d3_closed_form_failure_rate(p,
"bit_flip" / "phase_flip")` against exhaustive enumeration at
`p = 0.001, 0.005, 0.01, 0.02, 0.05` (all differences `< 1e-14`).

For depolarizing noise with the canonical minimum-weight decoder the exact
polynomial is

```
P_can^depol(p) = sum_{k=0}^9 m_k (1 - 3p/4)^(9-k) (p/4)^k,
m = (0, 0, 132, 1592, 7692, 23424, 46716, 58104, 43380, 15568),
```

with leading term `(132/16) p^2 = (33/4) p^2`.  The optimal p-dependent
depolarizing decoder is slightly better than the canonical one; its rate is
computed by exhaustive coset-mass maximization in
`surface_code_d3_code_capacity` (not a single closed-form polynomial because
the maximizing coset depends on `p`).  This optimal depolarizing benchmark is
exact finite enumeration, not a Monte Carlo estimate.

## 2. Theorem 2 (exact quadratic law for the circuit-level memory experiment)

Consider the 3-round distance-3 rotated surface-code memory-Z circuit of
`stochforge/quantum/circuit_noise.py`, with circuit-level depolarizing noise
as specified there (single-qubit depolarizing `p` after H/reset, two-qubit
depolarizing `p` after CX, measurement flip `p`; optionally per-layer idle
depolarizing `p` on qubits not touched in each of the 24 nominal layers) and
the weighted single/pair lookup decoder.  Let `P_fail(p)` be its logical
failure probability.

**Theorem 2.** For both the base model and the idle-noise model,

```
P_fail(p) = c2 p^2 + O(p^3)     (p -> 0),
```

i.e. the first-order coefficient vanishes, with exact rational coefficients

- base circuit (1248 elementary faults):
  `c2 = 43867 / 225`, 42207 failing pairs out of 770424 distinct-slot pairs;
- idle-noise circuit (1878 elementary faults, 630 idle Pauli faults):
  `c2 = 529292 / 225`, 92916 failing pairs out of 1754169 distinct-slot pairs.

**Proof.** The noise model is a product over noise slots, each slot either
inactive (probability `1-p`) or in one elementary fault state of probability
`p * w_f / 15`, where `w_f in {5, 1, 15}` for single-qubit depolarizing
(X/Y/Z each `p/3 = 5p/15`), a CNOT Pauli pair (`p/15`), or a measurement flip
(`p = 15p/15`).  A CNOT pair is treated as one elementary fault at its slot;
two faults at the same slot are mutually exclusive.  Pauli-frame propagation
and syndrome extraction are linear over `F_2`, so the residual logical class
of a fault set is the XOR of its logical bits and the decoder's correction
for the XOR of its syndrome bits.  Since the fault signatures and the decoder
tables are finite, the failure probability is a polynomial in `p` (summing
over all subsets of slots).  The coefficient of `p` is
`sum_f w_f/15 * [l_f XOR decode(s_f)]`; exhaustive evaluation gives zero for
both models (every single fault is corrected).  The coefficient of `p^2` is
`sum_{f<g, slot(f) != slot(g)} (w_f w_g / 225) * [l_f XOR l_g XOR
decode(s_f XOR s_g)]`; integer summation over all distinct-slot pairs gives
the stated numerators.  Terms with three or more faults, and the expansion of
the inactive-slot factors `(1-p)^(...)`, contribute only to `O(p^3)`.  QED.

**Exact certificate.** `exact_leading_failure_coefficient` in
`circuit_noise.py` computes the coefficients with integer arithmetic and
returns reduced rational strings; the values are stored in
`results/quantum/circuit_level_surface_code.json` and
`results/quantum/circuit_level_idle.json`.  Monte Carlo estimates at small
`p` are consistent with `c2 p^2` but are not used in the proof.

**Scope.** This is a statement about the specified circuit, decoder and noise
model.  It is not a threshold theorem; the lookup decoder is not MWPM/ML and
the idle schedule is nominal.

## 3. Proposition 3 (general probe-state spanning and exact tomography)

Let `d >= 2`.  Define `d` computational projectors `E_kk = |k><k|`, and for
each pair `0 <= j < k < d` the two pure states

```
rho^+_{jk}  = |+_{jk}><+_{jk}|,    |+_{jk}>  = (|j> + |k>)/sqrt(2),
rho^{+i}_{jk} = |+i_{jk}><+i_{jk}|, |+i_{jk}> = (|j> + i|k>)/sqrt(2).
```

**Proposition 3.** The `d + 2 * d(d-1)/2 = d^2` density matrices above span
the real vector space of Hermitian `d x d` matrices.  Consequently the
linear-inversion process tomography of `stochforge/quantum/tomography.py`
(`estimate_ptm_linear_inversion_general` with `shots=None`) reconstructs every
finite-dimensional quantum channel exactly from its action on these states
and the orthonormal Hermitian basis `orthonormal_hermitian_basis(d)`.

**Proof.** For `j < k`,

```
rho^+_{jk} = (E_jj + E_kk + E_jk + E_kj)/2,
rho^{+i}_{jk} = (E_jj + E_kk + i(E_jk - E_kj))/2.
```

Subtracting the known diagonal terms `(E_jj + E_kk)/2` yields the Hermitian
combinations `E_jk + E_kj` and `i(E_jk - E_kj)`; these are linearly independent
for `j < k` and determine `{E_jk, E_kj}`.  Together with the diagonal matrix
units `E_kk`, all `d^2` matrix units are in the span, hence all Hermitian
operators are.  Since the Hermitian basis `B_a` is orthonormal
(`Tr(B_a B_b) = delta_ab`), the coefficient matrix `R_{a,i} = Tr(B_a rho_i)`
is invertible.  The transfer matrix `T = S R^{-1}` satisfies
`T_{a j} = Tr(B_a E(B_j))`, and the reconstructed superoperator
`sum_{a,j} Tr(B_a E_ik) T_{a j} B_j` equals the true one for every matrix
unit `E_ik`; hence the channel is recovered exactly.  QED.

For `d=2` the basis reduces to `{I,X,Y,Z}/sqrt(2)` and the four states to
`|0>,|1>,|+>,|+i>`; for `d=3` the basis is the normalized generalized
Gell-Mann basis, and the condition numbers of `R` are `3.23` (`d=2`) and
`4.74` (`d=3`) (numerical rank confirmation and finite-shot qutrit tests in
`tests/test_quantum.py`).  For finite `shots` the estimate is noisy and is
projected onto the CPTP set by the Smolin-Gambetta-Smith algorithm; the
proposition guarantees exact identifiability in the noiseless limit, not
statistical optimality.

## 4. Theorem 4 (collective telegraph dephasing is CPTP and code fidelity)

Let `s(tau) in {+1,-1}` be a symmetric two-state Markov (telegraph) process
with switching rate `lambda > 0`, and let `g` be a real coupling.  Define the
random phase `Theta_t = g integral_0^t s(tau) dtau` and the characteristic
function

```
C_t(u) = E[ exp(i u integral_0^t s(tau) dtau) ]
       = [1, 1] exp( t [[-lambda + i u, lambda], [lambda, -lambda - i u]] ) [1/2, 1/2]^T.
```

Let `alpha_1, ..., alpha_n` be real couplings and consider the random
collective unitary

```
U_t = exp( -(i g/2) Theta_t * sum_q alpha_q Z_q )
```

(equivalently a collective Z rotation with random angle).  Define the averaged
channel `E_t(rho) = E[ U_t rho U_t^dagger ]`.

**Theorem 4.**
1. In the computational basis `|m>`, `m in {0,1}^n`, the channel is the Schur
   multiplier `E_t(rho)_{mk} = F_{mk}(t) rho_{mk}` with
   `F_{mk}(t) = C_t((g/2)(z_m - z_k))`, where
   `z_m = sum_q alpha_q (1 - 2 m_q)`.  The matrix `F(t)` is positive
   semidefinite, hence `E_t` is completely positive and trace preserving.
2. For the 3-qubit repetition code `|0_L> = |000>`, `|1_L> = |111>`, the
   logical channel is pure dephasing with coherence factor
   `c_L(t) = C_t(g sum_q alpha_q)`; its logical entanglement fidelity is

```
F_e(t) = (1 + |c_L(t)|^2) / 2.
```

**Proof.** (1) Write `I_t = integral_0^t s(tau) dtau`, so
`C_t(u) = E[exp(i u I_t)]` and `Theta_t = g I_t` in the definition above.
On a basis vector `|m>`, `sum_q alpha_q Z_q |m> = z_m |m>`, hence

```
U_t |m> = exp(-(i g/2) z_m I_t) |m>.
```

The phase difference in matrix element `(m,k)` is
`exp(-(i g/2)(z_m - z_k) I_t)`, whose expectation is
`C_t(-(g/2)(z_m-z_k)) = C_t((g/2)(z_m-z_k))` because the symmetric telegraph
characteristic function is real and even.  This is exactly
`E_t(rho)_{mk} = F_{mk}(t) rho_{mk}`.  Let `omega = I_t` and define the random
vector `v(omega)_m = exp(i (g/2) z_m omega)`.  Then

```
F_{mk} = E[ exp(i (g/2)(z_m - z_k) I_t) ]
       = E[ v(omega)_m conj(v(omega)_k) ],
```

which is an average of rank-one Hermitian PSD matrices
`v(omega) v(omega)^dagger`; hence `F` is PSD.  A Schur multiplier by a PSD
matrix is CP (it is the average of unitary conjugation channels by diagonal
unitaries), and its diagonal is `F_{mm}=C_t(0)=1`, so it is TP.  (2) On the
repetition code, `|000>` and `|111>` are eigenstates of
`sum_q alpha_q Z_q` with eigenvalues `+sum alpha_q` and `-sum alpha_q`.
Averaging the random collective Z rotation gives a pure dephasing channel on
the logical qubit with coherence factor
`C_t((g/2)(2 sum alpha_q)) = C_t(g sum alpha_q)` and populations unchanged.
For a qubit pure-dephasing channel with real coherence factor `c`, the Choi
state is `(1/2)(|00> + c |11>)(... )`-type with one eigenvalue `1 - c^2` and
Choi rank at most 2; direct evaluation of the entanglement fidelity gives
`F_e = <Phi| (I x E)(|Phi><Phi|) |Phi>` = `(1 + c^2)/2` (the same follows
from averaging over the two random phases).  QED.

**Certificates.** `collective_telegraph_factor_matrix` computes `F(t)`; its
minimum eigenvalue is `>= -5.0e-15` at all sampled times in
`results/quantum/correlated_nonmarkov_qec.json`.  For
`lambda=0.2, g=0.2`, equal couplings `alpha_q=1`, the theorem gives the
repetition-code revival `c_L(4)=-0.164364 -> c_L(6)=-0.318248` and
`F_e(4)=0.513508 -> F_e(6)=0.550641`.  The 5-qubit code is handled by dense
Pauli-frame/channel simulation after the same CP map; its fidelity curve is
in the same artifact (numerical evidence beyond the analytic theorem).

## 5. Proposition 5 (incoherent pinching entropy budget)

Let `rho_t = exp(t L)(rho_0)` be a Lindblad semigroup with stationary state
`sigma` on a finite-dimensional Hilbert space, and let `P` be the CPTP
pinching onto an orthonormal basis.  Suppose `sigma` is diagonal in this basis
and `P L = L P`.  Define for `T >= 0`

```
R_tot(T) = D(rho_0 || sigma) - D(rho_T || sigma),
R_obs(T) = D(P rho_0 || P sigma) - D(P rho_T || P sigma).
```

**Proposition 5.** For every `T >= 0` and every initial state `rho_0`:

1. `D(rho_t || sigma) = D(P rho_t || sigma) + C_rel(rho_t)`, where
   `C_rel(rho) = D(rho || P rho) = S(P rho) - S(rho) >= 0` is the relative
   entropy of coherence in the chosen basis;
2. `R_tot(T) - R_obs(T) = C_rel(rho_0) - C_rel(rho_T) >= 0`, hence
   `0 <= R_obs(T) <= R_tot(T)`;
3. whenever `R_tot(T) > 0`, the visibility `kappa(T) = R_obs(T)/R_tot(T)`
   lies in `[0,1]`, with `kappa(T) = 1` iff
   `C_rel(rho_0) = C_rel(rho_T)`.

**Proof.** Since `sigma` is diagonal in the basis and `P` is the diagonal
pinching, `P sigma = sigma`, and `Tr(rho log sigma) = Tr(P rho log sigma)`.
Therefore

```
D(rho||sigma) = Tr(rho log rho) - Tr(rho log sigma)
             = -S(rho) - Tr(P rho log sigma)
             = [S(P rho) - S(rho)] + D(P rho || sigma),
```

which is (1).  From `P L = L P` we get `P exp(tL) = exp(tL) P`; hence if `rho_0`
is incoherent (`P rho_0 = rho_0`), then `rho_t = exp(tL)(P rho_0) =
P exp(tL)(rho_0)` is incoherent.  Thus `exp(tL)` is an incoherent CPTP map:
it maps incoherent states to incoherent states and commutes with `P`.  The
relative entropy of coherence is monotone under incoherent CPTP maps:
`C_rel(exp(tL) rho) <= C_rel(rho)` (because `C_rel(rho) = min_{delta
incoherent} D(rho||delta)` and for incoherent CPTP `Phi` the state
`Phi(P rho)` is incoherent; data processing gives
`C_rel(Phi rho) <= D(Phi rho || Phi P rho) <= D(rho || P rho) = C_rel(rho)`).
Hence `C_rel(rho_T) <= C_rel(rho_0)`.  Combining with (1) at `t=0` and `t=T`
gives `R_tot - R_obs = C_rel(rho_0) - C_rel(rho_T) >= 0` and (3).  QED.

This proposition is the quantum analogue of the observed/hidden entropy
splitting used in the WP3 benchmarks; the thermal qubit and 3-level thermal
chain satisfy `P L = L P` and stationary diagonal `sigma` exactly (checked in
`results/quantum/thermo_benchmarks.json`).  It is an analytic proposition and
has not been formalized in Lean.

## 6. What is not claimed

- No theorem here proves or refutes the existence of a **quantum** two-port
  projected kernel with a negative multi-time moment witness (WP1 H1a).  All
  WP1 scans and derivative-free optimizations are recorded as finite negative
  numerical evidence in `results/quantum/process_moment_scan*.json` and
  `process_moment_optimize*.json`; a non-random construction or a no-go
  theorem remains open.
- Theorem 2 is not a circuit-level threshold theorem.  The lookup decoder is
  not MWPM/ML and the nominal idle schedule is not a calibrated hardware
  schedule.
- Proposition 5 is an analytic proof in this document, not a Lean-audited
  theorem; the Lean-audited core remains the Project A/B declaration set
  (168 declarations, standard axioms only).
