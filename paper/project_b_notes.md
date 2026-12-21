# Project B - symmetric-tilt obstruction notes

Status: research notes / proof skeleton for the second paper. Infrastructure
is implemented in `sttools/symmetric_tilt.py`; exact probe artifact is
`results/project_b/symmetric_tilt_probe.json`. Nothing below is a final
manuscript claim until the proof audit is complete.

Date: 2026-12-21
Package: `sttools` v1.40.0

---

## 1. Setup

Let a finite observed block \(D\) have incident observed blocks indexed by a
finite set \(I_D\).  For \(a,c\in I_D\), let
\[
H_{ac}(t)=v_a e^{tQ}r_c,\qquad t\ge0,
\]
be the observed phase-type kernel through \(D\), where \(Q\) is the
\(m\times m\) D-block sub-generator, \(v_a\) is the entry distribution from
block \(a\), and \(r_c\) is the exit-rate vector from \(D\) to block \(c\).
The diagonal of \(Q\) includes all exits from \(D\).

The central limit object of Project B is the symmetric matrix
\[
M_{aa}(t)=H_{aa}(t),\qquad
M_{ac}(t)=\sqrt{H_{ac}(t)H_{ca}(t)}\quad(a\ne c).
\tag{B.1}
\]

## 2. Project B theorem target (draft)

Assume Hypothesis R, positive stationary flux weights for the incident
channels, and \(H_{ac}(t)>0\) for \(t>0\) on the relevant support.  If there
exists a sequence of finite Markov-renewal lifts with
\[
\sigma_{\mathrm{cond}}(W_n)\longrightarrow0,
\]
then \(M(t)\) is completely monotone in Loewner order:
\[
(-1)^k M^{(k)}(t)\succeq0
\qquad\forall k\ge0,\ t\ge0,
\tag{B.2}
\]
and every block Hankel matrix
\[
\bigl((-1)^{i+j}M^{(i+j)}(0)\bigr)_{i,j=0}^{N}\succeq0
\qquad\forall N\ge0.
\tag{B.3}
\]
Consequently, if any derivative matrix fails (B.2), or any block Hankel
matrix fails (B.3), then
\[
\inf_{W'}\bigl(\sigma_{\mathrm{hidden}}(W')-R_{\mathrm{obs}}\bigr)>0
\tag{B.4}
\]
for lifts of the observed law.

The proof should follow the A19 template with a general block:

1. **Conditional KL vanishes.**  The residual decomposition expresses
   \(\sigma_{\mathrm{cond}}\) as a nonnegative weighted average of channel KL
   divergences
   \[
   \mathrm{KL}\bigl(P_{ac,t}^{(n)}\,\|\,P_{ca,t}^{(n),R}\bigr),
   \]
   with fixed positive observed weights on channels with fixed
   \(H_{ac}(t)>0\).  Hence \(\sigma_{\mathrm{cond}}(W_n)\to0\) gives
   convergence to zero for a.e. \(t>0\) after a subsequence, for all relevant
   channels \((a,c)\).

2. **Hellinger limit.**  With
   \[
   Q_n(-1/2)_{ij}=\sqrt{Q_n(i,j)Q_n(j,i)}\quad(i\ne j),\qquad
   Q_n(-1/2)_{ii}=Q_n(i,i)=-q_{n,i},
   \]
   and \(u_{n,a}(i)=\sqrt{v_{n,a}(i)r_{n,a}(i)}\), the quadratic form is
   \[
   x^TQ_n(-1/2)x
   =-\sum_{i<j}\bigl(\sqrt{Q_n(i,j)}x_i-\sqrt{Q_n(j,i)}x_j\bigr)^2
    -\sum_i\Bigl(\sum_{b\in I_D}r_{n,b}(i)\Bigr)x_i^2\le0.
   \tag{B.5}
   \]
   Thus \(S_n(t)_{ac}=u_{n,a}^Te^{tQ_n(-1/2)}u_{n,c}\) is the Hellinger
   affinity of forward and reversed channel path laws times
   \(\sqrt{H_{ac}(t)H_{ca}(t)}\) for \(a\ne c\), and equals the analogous
   self-pairing for \(a=c\).  Letting KL tend to zero yields
   \[
   S_n(t)_{ac}\longrightarrow M_{ac}(t)
   \quad\text{for a.e. }t>0.
   \tag{B.6}
   \]

3. **Helly/Bernstein.**  For every fixed \(z\in\mathbb R^{|I_D|}\),
   \(z^TS_n(t)z=w_n^Te^{tQ_n(-1/2)}w_n\) is a Laplace transform of a positive
   finite measure with uniformly bounded total mass.  Helly selection plus
   continuity shows \(z^TM(t)z\) is completely monotone for every \(z\), i.e.
   \(M\) is Loewner completely monotone.  This gives (B.2)-(B.3).

4. **Contradiction -> uniform gap.**  If a finite test fails, no sequence with
   \(\sigma_{\mathrm{cond}}\to0\) can exist.  Since \(\sigma_{\mathrm{cond}}\ge0\),
   the infimum is strictly positive.

## 3. Scalar diagonal corollary and the canonical simplification

Taking \(z=e_a\) in the Loewner condition shows that every diagonal kernel
\(H_{aa}(t)=M_{aa}(t)\) must itself be completely monotone.  In particular,
for every \(N\ge0\),
\[
\bigl((-1)^{i+j}H_{aa}^{(i+j)}(0)\bigr)_{i,j=0}^{N}\succeq0.
\tag{B.7}
\]
At \(N=1\) this necessary condition is
\[
H_{aa}(0)H_{aa}''(0)-\bigl(H_{aa}'(0)\bigr)^2\ge0.
\tag{B.8}
\]

For the canonical blind-cycle \(D\)-block at default parameters, exact rational
arithmetic gives
\[
H_{AA}(0)=\frac{41}{500000},\qquad
H_{AA}'(0)=-\frac{146029}{2000000000},\qquad
H_{AA}''(0)=\frac{320177013721}{5000000000000000},
\]
and
\[
H_{AA}(0)H_{AA}''(0)-\bigl(H_{AA}'(0)\bigr)^2
=-\frac{25066932883}{312500000000000000000}<0.
\tag{B.9}
\]
Therefore \(H_{AA}\) is not completely monotone, so the canonical A19
conclusion already follows from the scalar diagonal corollary at Hankel order
1, without the \(2\times2\) fourth-derivative determinant.  The original
matrix witness remains a valid independent certificate:
\[
\det\bigl((-1)^4 M^{(4)}(0)\bigr)
=-\frac{19013141023389858065568655756875554259743}
        {45000000000000000000000000000000000000000000000}<0.
\tag{B.10}
\]

**Audit item:** verify the exact derivative values above and write the scalar
proof so that no assumption specific to the two-port canonical model is used
beyond the residual decomposition and positivity of the channel weights.

## 4. Finite algebraic tests

Complete monotonicity implies:

* derivative PSD: \(D_k:=(-1)^kM^{(k)}(0)\succeq0\) for all \(k\);
* scalar Hankel: for each port \(a\) and \(N\ge0\),
  \(\bigl((-1)^{i+j}H_{aa}^{(i+j)}(0)\bigr)_{i,j=0}^N\succeq0\);
* block Hankel: \(\bigl((-1)^{i+j}M^{(i+j)}(0)\bigr)_{i,j=0}^N\succeq0\).

For a finite symmetric rational matrix, PSD is equivalent to nonnegativity of
all principal minors.  A strictly negative principal minor is therefore an
exact certificate of failure.  This is what
`sttools.symmetric_tilt.build_symmetric_tilt_certificate` checks.

## 5. First computational observations (v1.40.0 probe)

* The generic API reproduces the A19 fourth-derivative determinant exactly
  (`matches_A19_certificate: true`).
* For the canonical default block, the earliest reported exact witness is the
  scalar diagonal Hankel minor (B.9), which is negative at Hankel order 1.
* Seven rational parameter cases are certified in
  `results/project_b/symmetric_tilt_probe.json`, including:
  - default `(a,b,c,d,rho)=(9/10,1/10,1,1,1/10000)`;
  - `rho=1/4` and `rho=1/8` boxes;
  - `rho=4`;
  - a non-square-radical case where the chosen principal minor still simplifies
    to an exact rational negative number.
* For the default case the witness list contains both the original
  fourth-derivative matrix witness and the earlier block-Hankel witness.

## 6. Open issues / pitfalls

1. **Boundary zeros.**  `sqrt(H_{ac}(t)H_{ca}(t))` at \(t=0\) may be zero or
   non-differentiable.  The first module version raises on zero initial
   geometric means; the paper proof must handle boundary support separately
   or restrict to strictly positive cross kernels.
2. **Conditional residual weights.**  Need to state precisely the support and
   positivity conditions under which each channel KL is forced to zero.
3. **Zero-incidence blocks.**  Blocks with only one incident observed
   neighbour give only diagonal kernels; the scalar corollary may be the
   strongest available test.
4. **Converse.**  Failure of the Loewner/Hankel condition is sufficient for a
   gap, not necessary for all gaps.  Do not claim a full classification unless
   a converse is proved.
5. **Explicit gap size.**  The certificate proves strict positivity of the
   gap in appropriate classes, not a numerical lower bound unless combined
   with compactness/interval estimates.
