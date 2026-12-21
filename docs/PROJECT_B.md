# Project B - symmetric-tilt Loewner obstructions for general semi-Markov laws

Status (2026-12-21, `sttools` v1.40.0): research program opened. Infrastructure
for exact symmetric-tilt derivative/block-Hankel certificates is implemented
in `sttools/symmetric_tilt.py`; first probe artifact is
`results/project_b/symmetric_tilt_probe.json`. Project B is intended as a
second paper, separate from Project A.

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
   of Project A.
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

## Already observed (v1.40.0 probe)

The general certificate reproduces the original A19 determinant at order 4.
It also detects a strictly earlier scalar obstruction for the canonical block:
\[
H_{AA}(0)H_{AA}''(0)-H_{AA}'(0)^2
=-\frac{25066932883}{312500000000000000000}<0.
\]
Thus `H_AA` itself is not completely monotone, and the canonical uniform-gap
conclusion already follows from the scalar diagonal corollary at Hankel
order 1. This simplification must be audited in a paper-level proof; it is
not yet a formalized theorem.

The rational probe also certifies six additional points of the canonical
parameter family (including \(\rho=1/4\), \(\rho=1/8\), \(\rho=4\), and a
non-square initial radical case) with exact negative principal minors.

## Tools implemented

* `sttools/symmetric_tilt.py`
  - `observed_kernel_derivatives`: exact \(H^{(k)}(0)=VQ^kR\);
  - `symmetric_tilt_derivatives`: exact/symbolic derivatives of \(M(t)\);
  - `principal_minor_psd_check`: exact PSD test via all principal minors;
  - `block_hankel_matrix`, `scalar_hankel_matrix`: Hankel obstructions;
  - `build_symmetric_tilt_certificate`: JSON-serializable certificate.
* `examples/project_b_symmetric_tilt_probe.py` ->
  `results/project_b/symmetric_tilt_probe.json`.
* `tests/test_project_b_symmetric_tilt.py`.

## Roadmap

### Phase 0 - infrastructure (done, v1.40.0)
- exact derivative/Hankel certificate module;
- canonical reproduction and rational parameter probe;
- tests and this plan.

### Phase 1 - paper-level general theorem
- write the full proof for arbitrary finite block and arbitrary incident ports;
- check measure-theoretic details (conditional residual weights, Hellinger
  convergence, Helly selection);
- formulate scalar diagonal corollary and audit the canonical simplification.

### Phase 2 - openness and parameter families
- prove persistence of negative certificates under kernel perturbations;
- symbolic or interval certification over parameter boxes;
- decide whether the canonical family is globally covered by a finite set of
  scalar/matrix certificates.

### Phase 3 - genuinely new examples
- construct at least one non-canonical observed law with certified uniform gap;
- construct a multi-port example where all diagonal kernels pass simple tests
  but an off-diagonal \(2\times2\) or block-Hankel witness fails;
- compare with Wronskian/Theorem A15 and document what is genuinely new.

### Phase 4 - paper B
- draft `paper/project_b.md` around: general obstruction theorem, finite
  certificates, openness, examples, and relation to A19;
- build separate arXiv-ready manuscript and reproducibility bundle.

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
