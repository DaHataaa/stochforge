# Project B - symmetric-tilt obstruction notes

Status: historical research notes and proof-development record for Project B.
The final audited manuscript is preprint v1.2 in `paper/project_b.md`
(arXiv-ready bundle in `paper/arxiv_b/`). Statements below document the
derivations, examples, limitations, and open extensions; the boundary-support
extension and multi-port converse remain open research questions.

Date: 2027-01-02
Package: `stochforge` v1.93.0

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

**Important limitation (found in the parameter probe).**  The scalar diagonal
test is not universal.  Symbolic computation gives
\[
H_{AA}(0)H_{AA}''(0)-H_{AA}'(0)^2
=\frac{\rho^2 F_1 F_2}{(a+b)^2},
\]
where
\[
\begin{aligned}
F_1&=a^2b\rho+a^2c-ab^2\rho+abc\rho-abc+abd-b^2c\rho,\\
F_2&=a^2b\rho+a^2c\rho-ab^2\rho+abc\rho-abc+abd-b^2c.
\end{aligned}
\]
For the probe point \((a,b,c,d,\rho)=(1,1,1,2,1/4)\), this minor is positive
(\(=1/64\)), and the second diagonal minor is
\(H_{BB}(0)H_{BB}''(0)-(H_{BB}'(0))^2=c^2d^2\rho=1>0\).  Moreover all matrix
derivative PSD checks through order 6 pass, while the block-Hankel test at
order 1 fails with exact minor \(-9/1024\).  Hence the off-diagonal/matrix
Hankel part of the criterion is genuinely needed and is strictly stronger
than termwise derivative positivity; the scalar corollary is only a
convenient shortcut in favorable cases.

**Audit item (done algebraically, still to be written into paper proof):**
the exact derivative values above and the factorized formula for the scalar
Hankel minor should be derived directly from \(Q_D,v_A,r_A\) in the paper and
checked to match the script artifact.

## 4. Finite algebraic tests

Complete monotonicity implies:

* derivative PSD: \(D_k:=(-1)^kM^{(k)}(0)\succeq0\) for all \(k\);
* scalar Hankel: for each port \(a\) and \(N\ge0\),
  \(\bigl((-1)^{i+j}H_{aa}^{(i+j)}(0)\bigr)_{i,j=0}^N\succeq0\);
* block Hankel: \(\bigl((-1)^{i+j}M^{(i+j)}(0)\bigr)_{i,j=0}^N\succeq0\).

For a finite symmetric rational matrix, PSD is equivalent to nonnegativity of
all principal minors.  A strictly negative principal minor is therefore an
exact certificate of failure.  This is what
`stochforge.symmetric_tilt.build_symmetric_tilt_certificate` checks.

## 4.1 Openness and parameter robustness (draft)

Let \(\Theta\ni\theta_0\) be a parameter domain and \(H_\theta\) a family of
observed block kernels whose entries and derivatives through the order used by
a chosen principal minor depend continuously on \(\theta\).  Suppose at
\(\theta_0\) a finite derivative or block-Hankel principal minor of
\(M_\theta\) is strictly negative.  Then there is a neighborhood \(U\) of
\(\theta_0\) and \(\delta>0\) such that the same principal minor is
\(\le-\delta\) on \(U\), and there exists \(\Delta(U)>0\) such that every
finite Markov-renewal lift of every \(H_\theta\) with \(\theta\in U\) obeys
\[
\sigma_{\mathrm{cond}}(W')\ge\Delta(U)>0.
\tag{B.11}
\]
Proof sketch by contradiction: if \(W_n'\) are lifts over \(\theta_n\in U\)
with \(\sigma_{\mathrm{cond}}(W_n')\to0\), pass to \(\theta_n\to\theta_*\)
in the compact closure of \(U\).  The same residual/KL and Hellinger
arguments give \(S_n(t)\to M_{\theta_*}(t)\) for a.e. \(t>0\); Helly selection
shows \(M_{\theta_*}\) is Loewner completely monotone.  But the chosen
principal minor at \(\theta_*\) is still strictly negative, contradiction.

This statement is stronger than pointwise openness: it gives a single
positive constant on a whole parameter box.  It needs a careful choice of
kernel topology and support assumptions; write it in the manuscript only
after the finite-dimensional derivative convergence is stated explicitly.

### 4.2 Sharpness in the one-port case (draft)

Suppose a block \(D\) has a single incident observed neighbour \(a\) and its
observed kernel is a finite positive exponential mixture
\[
H_{aa}(t)=\sum_{k=1}^{m} c_k e^{-\lambda_k t},
\qquad c_k>0,\ \lambda_k>0,\ \sum_{k=1}^{m}\frac{c_k}{\lambda_k}=1.
\tag{B.12}
\]
Then \(H_{aa}\) is completely monotone.  Conversely, (B.12) admits a tight
Markov-renewal realization: take diagonal \(Q=\operatorname{diag}(-\lambda_k)\),
entry distribution \(v_k=c_k/\lambda_k\) (which sums to one), exit vector
\(r_k=\lambda_k\), and \(\gamma_k=v_k/r_k=c_k/\lambda_k^2>0\).  Detailed
balance holds trivially and
\[
v_k=\gamma_k r_k,
\]
so the residual-free criterion of Theorem A16 applies.  In this one-port
class complete monotonicity is therefore also sufficient for a residual-free
finite realization. The diagonal-rate multi-port class is also completely
characterized in the manuscript (Theorem B4b): a residual-free diagonal
\(Q_b=\operatorname{diag}(-\lambda_k)\) exists iff the observed kernels admit
a decomposition
\(H_{ac}(t)=c_a\sum_k w_a(k)w_c(k)e^{-\lambda_kt}\) with
\(w_a(k)>0\), \(c_a^{-1}=\sum_k S_kw_a(k)/\lambda_k\), \(S_k=\sum_bw_b(k)\).
For non-diagonal multi-port blocks a converse is expected to require
additional positive-realization compatibility conditions. Proposition B4c
gives an explicit non-diagonal tight example
`H_AA=H_BB=(e^-t+e^-3t)/2`, `H_AB=H_BA=(e^-t-e^-3t)/2` with symmetric
`Q=[[-2,1],[1,-2]]`, which cannot have any diagonal residual-free lift
because `H_AB'(0)=1>0`; thus the diagonal class is strictly smaller than the
exact tight class.

### 4.3 Explicit canonical parameter box (draft)

The factorized scalar minor of Section 3 also yields an explicit compact box
where the scalar certificate is uniform.  For
\[
a\in[4/5,1],\quad b\in[1/10,1/5],\quad c\in[1,3/2],\quad
d\in[9/10,1],\quad \rho\in[10^{-4},10^{-3}],
\]
one has the exact bounds
\[
F_1\ge\frac{27597}{50000}>0,\qquad
F_2\le-\frac1{125}<0,
\]
using the regroupings
\[
F_1=ac(a-b)+abd+\rho\bigl(ab(a-b+c)-b^2c\bigr),
\]
\[
F_2=ab(d-c)+\rho\bigl(a^2c+ab(a-b+c)\bigr)-b^2c.
\]
Since \(H_{AA}(0)H_{AA}''(0)-(H_{AA}'(0))^2=\rho^2F_1F_2/(a+b)^2\), the diagonal
Hankel minor is strictly negative throughout the box.  By Corollary B3 every
finite lift of every canonical observed law with these \(D\)-block parameters
(and arbitrary positive \(e,g,k\)) has a uniform positive gap.  The exact
arithmetic certificate is `canonical_box_certificate.json`.

### 4.4 Universal canonical-family certificate (main new theorem B7)

For arbitrary positive \(a,b,c,d\) and \(\rho\ne1\), direct symbolic
differentiation gives for the order-1 block Hankel principal submatrix on
indices \((0,A),(0,B),(1,A)\):
\[
\det\begin{pmatrix}
H_{AA}(0)&M_{AB}(0)&-H_{AA}'(0)\\
M_{AB}(0)&H_{BB}(0)&-M_{AB}'(0)\\
-H_{AA}'(0)&-M_{AB}'(0)&H_{AA}''(0)
\end{pmatrix}
=-\frac{b^2c^2d\,\rho^2(a^2+b^2)(\rho-1)^2}{4(a+b)^2}<0.
\tag{B.14}
\]
Thus the general obstruction proves a uniform positive gap for every fixed
canonical parameter point with \(\rho\ne1\), and for arbitrary positive
remaining rates \(e,g,k\). This strictly upgrades Theorem A19 of Project A
(which treated the numerical default point) to the full canonical family.
The exact symbolic identity and rational sample checks are stored in
`results/project_b/canonical_family_certificate.json`.

This does not contradict the fact that the scalar diagonal Hankel minor is
not universally signed: the universal witness is the \(3\times3\) block
Hankel minor (B.14), which reduces at the default point to
\(-4099180041/200000000000000000000\), while the scalar \(H_{AA}\) minor gives
the simpler separate certificate (B.9).

### 4.5 Quantitative moment obstruction and explicit dimension-free bound

Theorem B8 in the manuscript is the general quantitative form: a negative
eigenvalue of a positive-time moment matrix yields an explicit lower bound on
`sigma_cond` in terms of `J_{a,D}` and convolution sup-norms. Its default
canonical instance (Theorem B9) uses \(\phi_0=\mathbf 1_{[0,1]}\),
\(\phi_1=\mathbf 1_{[1,2]}\); the moment matrix
\(G_{ij}=\int\int\phi_i(s)\phi_j(t)H_{AA}(s+t)\,ds\,dt\) has negative
determinant, and exact Taylor integration at order \(N=80\) with rational
remainder bound \(2\cdot9^{81}/81!\) gives rigorously
\[
\int_0^\infty H_{AA}(t)\,\mathrm{KL}_{AA}(t)\,dt
\ge 5.9952197871\cdot10^{-8}.
\]
Multiplying by the exact observed flux \(J_{A,D}\approx0.2438835816\) yields
\[
\sigma_{\mathrm{cond}}(W')\ge1.4621356741\cdot10^{-8}>1.4\cdot10^{-8}
\]
for every finite lift of the default observed law. The exact rational
certificate is produced by `examples/project_b_explicit_gap_certificate.py`
and stored in `results/project_b/explicit_gap_certificate.json`. This is much
smaller than the two-state bound \(0.1799\) of Project A, but it is
dimension-free.

### 4.6 Matrix-valued quantitative theorem and non-default bound

Theorem B10 in the manuscript gives the matrix-valued version: for test
functions \(\phi_i\), form the block moment matrix
\(\mathcal G_{(i,a),(j,b)}=\int\int\phi_i(s)\phi_j(t)M_{ab}(s+t)\); if its
smallest eigenvalue is \(-\mu\), then
\[
\sigma_{\mathrm{cond}}(W')\ge
\frac{J_{\min}\mu}{(m+1)c_{\max}\max(1,\sqrt2 K_{\max})}.
\]
At the non-default canonical point
\((a,b,c,d,\rho,k,e,g)=(1,1,1,2,1/4,1,1,1)\), both diagonal scalar kernels
pass the order-1 Hankel test and all derivative PSD tests through order 6
pass, but the matrix moment criterion yields (Theorem B11)
\[
\sigma_{\mathrm{cond}}(W')\ge 8.7242995\cdot10^{-5}>8\cdot10^{-5}
\]
for every finite lift. The certificate uses \(\phi_0=\mathbf 1_{[0,1/2]}\),
\(\phi_1=\mathbf 1_{[1/2,1]}\), rational vector
\(v=(543,119,-326,-765)/1000\), \(\mu\ge0.0005182364\), \(K_{AB}<0.5038\),
\(J_{\min}\approx0.16834593\), and exact Taylor enclosures at order 50
(`examples/project_b_multiport_explicit_certificate.py`).

### 4.7 Boundary-support version (Theorem B1b)

The strict positivity assumption at \(t=0\) can be dropped: assume only
\(H_{ac}(t)>0\) for all \(t>0\). If a tight sequence exists, then the Helly
argument yields Loewner complete monotonicity of \(M\) on \((0,\infty)\);
derivatives and block Hankel matrices at any \(t_0>0\) are PSD, and a
negative principal minor there implies a uniform gap. If some \(H_{aa}(0)=0\),
the mass bound gives \(S_{n,aa}\equiv0\), already contradicting
\(H_{aa}(t)>0\); otherwise the proof is the same as Theorem B1 without taking
the limit \(t\downarrow0\). Theorem B1c further removes all positivity
assumptions: for arbitrary nonnegative kernels with symmetric observed
channel support, \(H_{ac}\equiv0\iff H_{ca}\equiv0\), every active port has
\(H_{aa}(0)>0\), and the active submatrix \(M^\circ\) is Loewner completely
monotone on \((0,\infty)\). This covers identically zero cross channels and
reducible hidden support.

### 4.8 Complete-positivity obstruction and converse counterexample

Theorem B1d shows that a tight sequence forces \(M(0)\) to be completely
positive. Theorem B1e strengthens this to every multi-time block moment
matrix with nonnegative test functions: the big matrix
\(K_{(i,a),(j,b)}=\int\int\phi_i(s)\phi_j(t)M_{ab}(s+t)\) must be completely
positive. For \(|I_D|\le4\) pointwise CP at \(t=0\) is automatic, but already
with two test functions the block matrix has size `2|I_D|` and can exceed 4,
so complete-positivity moment constraints remain nontrivial even for small
port counts. Then Theorem B4d uses the doubly nonnegative non-CP matrix
\(A=VV^T\) above with Horn inner product \(-3\),
`c=(1/18,1/16,1/7,1/22,1/22)`, and the block lift `Q=-I_5`,
`v_a(k)=c_a A_ak`, `r_c(k)=delta_ck`; the limit `M(t)=M0 exp(-t)` is
completely monotone while `M0` is not completely positive, so by B1e (with a
single nonnegative test function) no tight sequence exists. This disproves the
full converse. Evaluating the Horn functional on that moment matrix gives
`sigma_cond >= (1-e^{-1})^2 delta / 33`, with `delta >= 83/500` and
`(1-e^{-1})^2 > 289/729`, hence
`sigma_cond >= 23987/12028500 > 19/10000 = 0.0019` (Theorem B4e).

## 5. First computational observations (v1.40.0-v1.93.0 probe)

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
* The 15-point rational neighborhood grid around the default is certified
  exactly in the artifact (`robustness_grid`), giving computational evidence
  for the openness statement (B.11).
* **New genuinely non-canonical three-port example.**  Take
  \[
  Q=\begin{pmatrix}-1&1/4\\1/4&-1\end{pmatrix},\quad
  V=\begin{pmatrix}1/2&1/2\\1/8&7/8\\1/4&3/4\end{pmatrix},\quad
  R=\begin{pmatrix}1/4&1/4&1/4\\1/16&5/16&3/8\end{pmatrix}.
  \]
  All entries of \(V,R\) are positive, row sums of \(V\) are one, and
  \(Q\mathbf 1+R\mathbf 1=0\).  Since \(Q\) is symmetric with eigenbasis
  \((1,1),(1,-1)\), each diagonal kernel \(H_{aa}\) is a positive mixture of
  \(e^{-(1+1/4)t}\) and \(e^{-(1-1/4)t}\): the relevant spectral coefficients
  are \(c_+=(r_0+r_1)/2>0\) and \(c_-=(v_0-v_1)(r_0-r_1)/2\ge0\) for all
  three ports.  Thus every diagonal kernel is completely monotone.  However
  \[
  \det M_{\{1,2\}}(0)
  =\det\begin{pmatrix}H_{11}(0)&\sqrt{H_{12}(0)H_{21}(0)}\\
  \sqrt{H_{21}(0)H_{12}(0)}&H_{22}(0)\end{pmatrix}
  =-\frac{1}{512}<0.
  \]
  Hence \(M(0)\) is not PSD and the observed law has a uniform gap even though
  all diagonal kernels pass complete-monotonicity tests.  The block embeds in
  the concrete five-state hidden CTMC recorded in the probe artifact; numeric
  evaluation gives \(R_{\mathrm{obs}}\approx0.04806\),
  \(\sigma_{\mathrm{hidden}}\approx0.11866\), residual \(\approx0.07060\).

## 6. Low-port threshold investigation (v1.93.0)

Several strategies were tried to lower the five-port counterexample of
Theorem B4d:

* Random search over 2-port phase-type blocks (`Q` 2x2, random `V,R`): no
  Loewner completely monotone `M` that failed the tightness Wronskian test was
  found in 20,000 trials.
* Random PSD-valued spectral measures with realizable Laplace test functions:
  direct nonlinear CP-factorization residuals occasionally suggested non-CP
  matrices, but the apparent violations were local-minimum artifacts. After
  solving the associated 4x4 doubly nonnegative feasibility problem
  `R S R^T = diag(|w|)` (CP = DNN in size 4) the tested moment matrices were
  completely positive.
* An explicit rational 2-port matrix-exponential candidate
  `M(t) = V exp(tQ) R` with symmetric PSD Loewner completely monotone `M` was
  constructed, but (i) all tested multi-time moment matrices were CP, and
  (ii) the realization did not satisfy the sub-generator diagonal
  compatibility `-Q_ii = sum_{j!=i} Q_ij + sum_c r_c(i)`. It is therefore not
  a valid phase-type counterexample and is recorded only as a pitfall.
* A valid two-port tight lift with a non-diagonal symmetric hidden generator
  already exists in Proposition B4c.

### 6.1 All-time complete positivity and the all-time counterexample (v1.93.0)

Corollary B1f upgrades Theorem B1d from `M(0)` to `M(t)` for every time: the
finite-lift matrices `S_n(t)=X_n(t)^T X_n(t)` with `X_n(t)>=0` are completely
positive at every `t>=0`, and the CP cone is closed. For `r<=4` this is
automatic because every doubly nonnegative matrix of size at most four is CP;
for `r>=5` it is genuinely stronger.

Theorem B4f gives a ten-hidden-state five-port lift with

```
A' = A + J/100,  r'_a = r_a + 1/20,  beta_a = 1 - r'_a/100,
H_ac(t) = (A'_ac/100) e^{-t} + 2 beta_a delta_ac e^{-2t},
M(t) = (A'/100) e^{-t} + diag(2 beta_a) e^{-2t}.
```

Here `M(0)` is strictly diagonally dominant, hence CP, and `M` is Loewner
completely monotone; but

```
<Horn, M(t)> = exp(-t) (-59/2000 + (1659/200) exp(-t)) < 0
```

for `t > log(16590/59)`. Thus no tight sequence exists by Corollary B1f,
even though the time-zero test B1d passes and all derivatives/Hankel tests
pass. Theorem B4g uses the test function `1_[3,4]` and the stationary flux
`J_{a,D}=800/6341` to obtain the explicit bound `sigma_cond >= 2e-6`
(exact rational interval certificate: about `2.4784e-6`).

### 6.2 Multi-time CP beyond all-time pointwise CP (v1.93.0)

Theorem B4h completes the strict hierarchy. With `A'=A+J/100`, `alpha=4/25`,
`beta_a=1-r'_a/6250` and

```
H_ac(t) = beta_a delta_ac e^{-t} + alpha A'_ac e^{-1000 t},
```

the observed law has a valid ten-hidden-state lift, `M(t)=H(t)` is Loewner
completely monotone, and both `diag(beta)` and `diag(beta)+alpha A'` are CP
(the latter by strict diagonal dominance with positive remainders
`[84039,44079,104259,163959,3959]/125000`). By convexity of the CP cone,
`M(t)` is completely positive for every `t>=0`.

Nevertheless, the two atomic measures `phi_1=e^{T_1} delta_{T_1}` and
`phi_2=e^{T_2} delta_{T_2}` with `T_1=log(10/9)/999`, `T_2=log(10)/999` have
moments `(1,1)` at `lambda=1` and `(9/10,1/10)` at `lambda=1000`. Their
`10x10` moment matrix `K` is not CP: for the sparse 0/1 compression `P` with
rows `[4,8],[3],[2],[1,5,7],[0,6,9]` one obtains exactly
`<Horn, P K P^T> = -4476/15625 < 0`. Thus Theorem B1e (in its finite-measure
form) rules out a tight sequence even though Corollary B1f holds at every
time.

### 6.3 Lean formalisation (v1.93.0)

`lean_l2/LeanL2/ProjectB.lean` formalises the finite certificate core of
Project B: copositivity of the Horn form (`hornForm_nonneg`), nonnegativity of
the Horn functional on completely positive matrices (`horn_inner_cp_nonneg`),
non-complete-positivity of the B4d matrix (`A5_not_completelyPositive`), the
nonnegative compression lemma (`horn_inner_compression_nonneg`), and exact
rational certificates for B4d, B4e, B4f, B4g and B4h (`B4d_horn_AList`,
`B4d_horn_APrimeList`, `B4e_rational_gap`, `B4e_clean_bound`,
`B4f_beta_positive`, `B4f_M0_remainders_positive`, `B4g_clean_bound`,
`B4h_horn_compression`, `B4h_horn_compression_negative`,
`B4h_diag_dominance_remainders_positive`). The audit reports 168 declarations,
all with the standard axioms `[propext, Classical.choice, Quot.sound]`.

### 6.4 General quantitative CP moment theorem (v1.93.0)

Theorem B4i converts Theorem B1e into a general explicit estimate: for any
symmetric copositive witness `C`, nonnegative compactly supported test
functions `phi_0,...,phi_m`, and constants `r_ab>0` with `M_ab <= r_ab H_ab`,
every finite lift satisfies
`sigma_cond >= max(0, -<C,K(M)>) / Gamma(C,phi)`, where
`Gamma(C,phi)=max_a sup_{u>=0} J_{a,D}^{-1} sum_{b,i,j} |C_{(i,a),(j,b)}| r_ab (phi_i*phi_j)(u)`.
The single-test-function bounds B4e and B4g are special cases. The same
statement holds for finite compactly supported test measures.

### 6.5 Physical inference workflow and finite-affinity benchmark (v1.93.0)

Section 8 of the paper turns the obstruction hierarchy into an observable
thermodynamic inference protocol: estimate `H_ac(t)` and `J_{a,D}`, test
Loewner complete monotonicity, CP at fixed times, and multi-time CP moments,
then convert any witness into `sigma_hidden >= R_obs + Delta/Gamma` via B4i.
The physical reading is static pathway frustration (B4d), time-dependent mode
inversion (B4f), and multi-window correlation frustration (B4h).

The finite-affinity regularisation of the five-port ring (reverse rate
`epsilon=0.05` on every active edge) is evaluated in
`examples/project_b_physical_ring.py` and `results/project_b/physical_ring.json`:
`sigma_hidden≈0.64765`, `R_obs≈0.004046`, true gap `≈0.64360`; the B4i
certificate with `1_[0,1]` gives `Delta≈0.03069`, `Gamma≈93.06` and
`sigma_cond >= 3.30e-4`, improving the guaranteed hidden lower bound over
`R_obs` by about 8.2% without hidden-model assumptions. The numbers are a
numerical illustration; rigorous interval bounds follow by the Taylor/rational
method of B4e/B4g.

### 6.6 Robustness, zero observed entropy production, reusable diagnostics (v1.93.0)

Theorem B4j bounds the loss of the B4i certified gap under kernel errors
`|M_tilde - M| <= eta`: the margin drops linearly by `Lambda(C,phi) eta`,
with explicit `Lambda = sum |C_...| ||phi_i||_1 ||phi_j||_1`. Corollary B4k
handles time-reversal-symmetric observed laws with `R_obs=0`: a negative
copositive moment `<C,K(M)><0` directly certifies
`sigma_hidden >= -<C,K(M)>/Gamma(C,phi) > 0` even though all observed
currents and observed path KL vanish. The numerical protocol is packaged as
`stochforge/project_b_inference.py` (`horn_functional`,
`gauss_legendre_pair_integral`, `b4i_single_window_bound`) and tested; the
physical-ring benchmark now calls this reusable module.

### 6.7 All port counts r>=5 and extra Lean certificate (v1.93.0)

Corollary B4l extends the five-port counterexamples to every `r>=5` by a
direct sum with `r-5` trivial scalar ports (`H_aa=e^{-t}`, zero cross
channels): the five-port block remains a non-CP principal submatrix of `M(0)`
(and of the multi-time moment matrix for B4h), so no tight sequence exists for
any `r>=5`. Searches for an `r=4` counterexample (random signed PSD atoms,
two/three test windows, nonnegative Horn compressions) found no negative
witness; the threshold remains in `{2,3,4}` vs `5`. Lean
`LeanL2/ProjectB.lean` also proves `APrime5_not_completelyPositive` (the
positive perturbation `A'=A+J/100` of B4f/B4h is not CP because
`<Horn,A'>=-59/20`).

### 6.8 Rigorous physical ring certificate and Lean final inequality (v1.93.0)

`examples/project_b_physical_ring_certificate.py` turns the finite-affinity
ring benchmark into a fully rigorous rational interval proof. Because the
hidden block has only two eigenvalues (`q=23/20` and `q=6/5`), every kernel is
a sum of two exponentials. Alternating Taylor bounds, rational sqrt intervals
and a monotone Riemann enclosure of the triangle integral give
`sigma_cond >= 1.1448e-4 > 1e-4` (exact rational lower bound stored in
`results/project_b/physical_ring_certificate.json`). The final rational
inequality is formalized in Lean as `BlindL3.physicalRingGap_gt_1e4`, bringing
the axiom audit to 168 declarations (standard axioms only).

### 6.9 Attack on the r=4 threshold question (v1.93.0)

Targeted searches for an `r=4` multi-time CP counterexample were negative:
300 random two-atom PSD measures with `m=2` (CP residual ~1e-13), 80 random
three-window cases (residual ~1e-14), 250 three-mode cases (residual ~1e-13),
and all structured `J, 4I-J` cases were completely positive.

A rigorous partial result is Proposition B4m: for
`M(t)=e^{-lambda1 t} u u^T + e^{-lambda2 t} v v^T` with `lambda1<lambda2`,
`u>=0` and `M` entrywise nonnegative, one gets `u_a u_b + v_a v_b >=0`, so
for opposite signs `(u_a/v_a)(u_b/|v_b|) >=1`. Writing
`K=p p^T+q q^T` with `p=a(1)⊗u`, `q=a(2)⊗v`, the nonnegative vectors in
`span{p,q}` have slope interval `[-s_*, m_*]` with
`m_* s_* = min_{v>0}(u/v) min_{v<0}(u/|v|) / r_max^2 >=1`, hence the cone
contains an orthonormal pair and `K` is CP. In the special case
`|v_a|<=u_a` the elementary `p±q` factorization suffices. Thus two rank-one
spectral modes can never produce a multi-time CP violation at any port count.
An `r=4` counterexample, if it exists, must use at least three modes or
genuinely non-rank-one signed spectral atoms. The threshold remains in
`{2,3,4}` vs `5`.

### 6.10 Lean formalisation of the two-atom core (v1.93.0)

The elementary special case of Proposition B4m is formalised in Lean as
`BlindL3.cp_of_abs_le`: for any `p q : Fin n -> Real` with `|q_i| <= p_i`,
the matrix `p p^T + q q^T` is `CPn` via the explicit nonnegative factorization
`((p+q)/sqrt 2, (p-q)/sqrt 2)`. The general two-atom proof uses the
two-dimensional cone-angle argument (opposite-sign pairs and the slope
product `m_* s_* >= 1`); the Lean statement covers the elementary sufficient
case. The audit has 168 declarations, all with standard axioms only. The
threshold question remains open between `{2,3,4}` and `5`.

### 6.11 Diananda reduction and the four-port conjecture (v1.93.0)

Proposition B4n makes the four-port threshold question a statement about
the `4x4` copositive cone. For a copositive witness `C` of order `4(m+1)`
and CM test vector `a(lambda)`, define
`D_C(a)_{ab} = sum_{ij} a_i a_j C_{ia,jb}`. Then `D_C(a)` is `4x4`
copositive and
`<C,K(M)> = int tr(D_C(a(lambda)) Sigma(d lambda))`.
Diananda writes `D_C(a)=P_C(a)+N_C(a)` with `P>=0` PSD and `N>=0`
entrywise. The PSD part integrates nonnegatively; the remaining target is
Conjecture B4o: the `N_C` integral is negative-free for all CM test vectors
and PSD measures whose Laplace transform is entrywise nonnegative. This is
the clean proof target for the `r=4` threshold.

### 6.11b Further partial results and r=4 spectral workbench (v1.93.0)

Two additional partial cases of the four-port conjecture are now proved:

- **Proposition B4p.** For a single arbitrary-rank spectral atom
  `M(t)=exp(-lambda t) Sigma` with `Sigma >= 0` PSD and entrywise nonnegative,
  `K=(a a^T) ⊗ Sigma`. For `r<=4`, Diananda gives `Sigma` CP, and a Kronecker
  product of CP matrices is CP. Thus one atom of arbitrary rank cannot give an
  `r=4` obstruction.
- **Proposition B4q.** If every spectral atom is doubly nonnegative
  (`Sigma_k >= 0` PSD and entrywise nonnegative), then
  `K = sum_k (a(lambda_k) a(lambda_k)^T) ⊗ Sigma_k` is a sum of CP matrices
  and hence CP, for any number of atoms and `r<=4`.
- Combining B4m, B4p and B4q: an `r=4` counterexample needs at least three
  atoms and at least one sign-indefinite atom.
- Caution: rank alone is insufficient. The `5x5` circulant matrix with diagonal
  `phi=(1+sqrt(5))/2`, entries `1` on a 5-cycle and `0` otherwise is DNN of
  rank `3` but has Horn functional `5 phi - 10 < 0`, so it is not CP.

Software workbench `stochforge/lab/r4_lab.py` (API `/api/r4/analyze`,
`/api/r4/scan_spectral`; UI panel in **Open problem r=4**) evaluates explicit
spectral models, verifies `M(t)>=0` on dense time grids, and checks all
principal `5x5` Horn functionals. Structured searches over 3- and 4-mode
models with dense positivity penalties found no feasible counterexample;
optimization always drifted to models violating `M(t)>=0` or to the
Horn boundary. The threshold remains open between `{2,3,4}` and `5`.

### 6.11c Decomposition dependence and correction of B4o (v1.93.0)

A concrete exact rational counterexample refutes the decomposition-independent
strengthening of Conjecture B4o:

- `C8 = J8 - 2 A(C8)` is copositive because the 8-cycle is bipartite:
  `x^T C8 x = (E+O)^2 - 4 sum_{i~j} x_i x_j >= (E-O)^2 >= 0`.
- Test measures `delta_0`, `delta_1`, rates `lambda1=ln(4/3)`,
  `lambda2=ln(8/3)`, so `a(lambda1)=(1,3/4)`, `a(lambda2)=(1,3/8)`.
- Atoms `S1=u u^T`, `u=(1,1,1,1)`, and `S2=v v^T`, `v=(1,1,-1,-1)`. Then
  `M(t)=(4/3)^(-t) S1 + (8/3)^(-t) S2` is PSD and entrywise nonnegative, and
  `K` is CP by Proposition B4m (two rank-one atoms).
- For the resulting `4x4` blocks `D1,D2`, explicit rational Diananda
  decompositions `D_i=P_i+N_i` are given in Proposition B4r and verified by
  exact principal minors. Their nonnegative-part integral is
  `tr(N1 S1)+tr(N2 S2) = 127/500 - 421/250 = -143/100 < 0`.

Thus B4o must be stated in decomposition-free form:
`int tr(D_C(a) Sigma(dlambda)) >= 0`. The earlier wording "any Diananda
decomposition" is false. The threshold question remains open. No counterexample
to the decomposition-free statement or to CP of K was found.

### 6.11d Block-Diananda criterion and C8 good decomposition (v1.93.0)

**Proposition B4s (block-Diananda sufficient condition).** If a copositive
matrix `C` of order `4(m+1)` admits `C=P+N` with `N>=0` entrywise and
`D_P(a)>=0` PSD for every `a in R_+^{m+1}`, then corrected B4o holds for this
`C`. The proof uses Bernstein's theorem: entries of `D_N(a(lambda))` are
nonnegative linear combinations of products of CM functions, hence CM
nonnegative; writing them as Laplace transforms of positive measures gives
nonnegative integrals against `Sigma` because `M_ab(t)>=0`. The `D_P` term is
nonnegative by PSD-ness.

**Corollary B4s.1.** For the `C8` witness, an explicit block-Diananda
decomposition is obtained with
`N(a)_{03}=N(a)_{30}=2(x^2+y^2)`,
`N(a)_{01}=N(a)_{10}=N(a)_{02}=N(a)_{20}
 =N(a)_{13}=N(a)_{31}=N(a)_{23}=N(a)_{32}=2xy`.
For `P(a)=D_C8(a)-N(a)` the eigenvalues are
`4xy`, `0`, and
`2(x^2+xy+y^2 +- sqrt(x^4+3x^2y^2+y^4))`;
the smaller one is nonnegative because
`(x^2+xy+y^2)^2-(x^4+3x^2y^2+y^4)=2xy(x^2+y^2)>=0`.
This yields a nonnegative N-integral for this decomposition, in contrast to
the bad decomposition of Proposition B4r. The corresponding 8x8 `P` matrix is
not PSD; thus the block condition is strictly weaker than `P>=0`.

**Conjecture B4t.** Every copositive `C` order `4(m+1)` admits such a
block-Diananda decomposition. If true, corrected B4o and threshold 5 follow.

Software: `r4_lab.py` now also includes cycle copositive witnesses
`C_n=J_n-2A(C_n)` (n=5..8) and `copositive_witness_analysis`.

### 6.11e B4t is false (v1.93.0)

The block-Diananda decomposition conjecture B4t is refuted at order 8
(`m=1,r=4`) by an exact rational dual certificate:

- Take `C0 = zero-padded 5x5 Horn matrix` on indices 0..4; `C0` is copositive.
- Choose `z0,z1,z2` and `r0=1.1438, r1=0, r2=0.1341` as in Proposition B4t,
  `a_k=(1,r_k)`, `w_k=a_k⊗z_k`, `X=sum_k w_k w_k^T`.
- Then `X` is entrywise positive (`min X = 4047/12500000`) and lies in the
  dual cone `K*` of block-PSD matrices, but
  `<C0, X> = -4814275623986347/1250000000000000 < 0`.
- If `C0=P+N` with `N>=0` and `D_P(a)>=0` for all `a>=0`, then
  `<P,X>=sum_k z_k^T D_P(a_k) z_k>=0` and `<N,X>>=0`, contradiction.

Hence B4t fails. This does **not** refute corrected B4o: `X` is in the larger
cone `K* ∩ NN_8`, not necessarily a CM/Laplace spectral moment. The
sufficient criterion B4s remains valid for individual matrices such as C8.

Artifact: `examples/project_b_b4t_counterexample.py`,
`results/project_b/b4t_counterexample.json`.

### 6.11f CM-log-convexity filter for candidate counterexamples (v1.93.0)

The unconstrained dual cone `K* ∩ NN_8` contains non-CP matrices (this refutes
B4t), but a valid r=4 counterexample must also come from completely monotone
test values and an entrywise-nonnegative `M(t)`. A scalar CM value sequence
`v(lambda)` must satisfy log-convexity:
`(log v_{k+1}-log v_k)/(lambda_{k+1}-lambda_k)` nondecreasing.

Unconstrained optimization found a `K* ∩ NN_8` point with Horn value
`-0.213` and nearly nonnegative `M(t)`, but its test values
`r ≈ (1.25, 1.1e-4, 0)` at nearly equal rates `lambda_2 ≈ lambda_3`
violated log-convexity; after enforcing log-convexity and dense `M(t)>=0`,
the optimizer converged to the Horn boundary (`~5e-8 > 0`) with no feasible
negative certificate. The earlier `m=2` scan likewise ended at
`~9.1e-7 > 0`. Software now includes:
`cm_log_convexity_check`, `evaluate_spectral_values` and API
`/api/r4/evaluate_values`.

### 6.11g Four-port counterexample: B4o is false and threshold <= 4 (v1.93.0)

The main open claim B4o is false. Exact rational SDP construction:

- `S1 = 1/1000 [[253,1,3,87],[1,62,115,61],[3,115,218,116],[87,61,116,92]]`,
- `S2 = 1/1000 [[208,151,-2,-86],[151,115,4,-60],[-2,4,11,6],[-86,-60,6,40]]`.
- `S1`, `S2`, `S1+S2` are PSD; `S1` and `S1+S2` are entrywise nonnegative
  (min `S1+S2 = 1/1000`); so `M(t)=exp(-t) S1 + exp(-2t) S2` is Loewner
  completely monotone and entrywise nonnegative for all `t>=0`.
- Test measures `delta_0`, `delta_{ln(4/3)}` give
  `a(1)=(1,3/4)`, `a(2)=(1,9/16)`.
- For `K=[[M0,M(s)],[M(s),M(2s)]]` and `C0` the zero-padded Horn matrix on
  indices 0..4, exact `<C0,K> = -93/2000 < 0`, so `K` is not CP. This refutes
  B4o (even decomposition-free corrected form).

Valid four-port phase-type realization:

- `alpha=1/1000`, `P1=alpha M0`, `P2=(1-alpha)M0`, `D=S1-P1 >= 0`,
  `c_i=(P1 1)_i + (1/2)(D 1)_i`, `B_ij=D_ij/(2 c_i)`;
- `Q=[[-I4,B],[0,-2I4]]`, `V=[diag(c), P2/2]`, `R=[diag(c)^(-1)P1; 2I4]`;
  `Q` is a valid sub-generator (`Q1+R1=0`, offdiag nonnegative) and
  `V exp(tQ) R = M(t)`;
- normalizing rows of `V` by `s_a` gives valid kernels `H'_{ac}(t)=M_ac(t)/s_a`,
  symmetric tilt `M'=D_s M D_s` with `D_s=diag(s_a^-1/2)`, and
  `K'=(I_2⊗D_s) K (I_2⊗D_s)`;
- `C0'=(I_2⊗D_s)^(-1) C0 (I_2⊗D_s)^(-1)` is copositive and
  `<C0',K'>=<C0,K>=-93/2000<0`; so `K'` is not CP and Theorem B1e rules out
  tight lifts for this observed four-port phase-type law.

Consequences: minimal port threshold <= 4; one port automatic; threshold is
in `{2,3,4}`, with `r=2,3` still open. Artifact/script:
`examples/project_b_b4o_r4_counterexample.py`,
`results/project_b/b4o_r4_counterexample.json`.

### 6.11h Lower-port SDP scans and certificate API (v1.93.0)

Optional cvxpy/CLARABEL SDP scans for lower ports `r=2,3` used two PSD atoms
`S1,S2` of size `r x r`, rational test times, and copositive witnesses from
cycle/triangle-free graph forms `C=J-2A` and zero-padded Horn matrices.
The expanded v1.93.0 scan includes all 217 labeled maximal triangle-free
graphs on 6 vertices plus Horn pads, and tests:
- `r=3, m=1` (`q=0.3,0.5,0.75,0.9`), order 6, 217 witnesses;
- `r=2, m=2` (`q=0.3,0.5,0.75,0.9`), order 6, 217 witnesses;
- `r=2, m=3` (`q=0.5,0.75,0.9`), order 8, 120 witnesses;
- `r=3, m=2` (`q=0.75`), order 9, 80 witnesses.
All optima stayed strictly positive (`best_overall ≈ 1.36e-4`), so no
lower-port counterexample was found in these witness families. The search is
reproducible via `examples/project_b_low_port_sdp_search.py` and stored at
`results/project_b/low_port_sdp_search.json`.

StochForge now exposes the exact Proposition B4u certificate:
- `r4_lab.verify_r4_counterexample()` recomputes exact rational
  `K`, `<C0,K>=-93/2000`, `Q1+R1=0`, and normalized row sums;
- `GET /api/r4/counterexample`;
- UI button **Verify B4u four-port exact certificate** in Open problem r=4.
The embedded certificate JSON is also included in `stochforge/lab/data/`.

### 6.11i Sharpness of B4u and extended r=2,3 scans (v1.93.0)

Corollary B4u.1 records minimality at r=4: one test measure gives a 4x4
DNN K hence CP; one arbitrary-rank atom is CP by B4p; two rank-one atoms are
CP by B4m; two entrywise-nonnegative atoms are CP by B4q. The B4u
counterexample uses exactly two test measures and two PSD atoms, with S2
sign-indefinite. Thus the minimal number of atoms and minimal number of
test measures are both exactly two.

Lower-port SDP scans were further expanded to r=2 with 5 and 6 test measures
(order 10 and 12) and r=3 with 4 test measures (order 12), using maximal
triangle-free graph witnesses plus Horn pads; all minima remained positive
(best overall ≈ 1.01e-4 at r=2 with 6 test measures, q=0.98), so no
lower-port counterexample was found.

### 6.11j Three-port counterexample: threshold <= 3 (v1.93.0)

A second exact rational construction lowers the full-converse failure to
`r=3`:

- `S1 = 1/1000 [[306,1,56],[1,454,83],[56,83,26]]`,
- `S2 = 1/1000 [[45,66,-55],[66,100,-82],[-55,-82,69]]`;
  `S1,S2,S1+S2` PSD, `S1>=0`, `S1+S2>=0`, so
  `M(t)=exp(-t)S1+exp(-2t)S2` is Loewner CM and entrywise nonnegative.
- Three test measures with `a_i(1)=1`, `a_i(2)=q_i`,
  `q=(1,1/2,1/10)`: possible choices are
  `phi0=delta_0`,
  `phi1=(1/3)delta_0+(8/3)delta_{ln4}`,
  `phi2=(1/19)delta_0+(360/19)delta_{ln20}`.
- `K_{ij}=S1+q_i q_j S2` (9x9), min entry `1/1000`; with the Horn 5x5
  embedded on indices `(0,1,4,5,6)`, exact `<C0,K>=-7/250<0`, so `K` is not CP.
- Same phase-type realization construction with `alpha=1/1000`,
  `Q=[[-I3,B],[0,-2I3]]` (6 hidden states), `V`, `R`, normalized `V'`
  gives valid 3-port kernels `H'`, symmetric tilt `M'=D_s M D_s`, and
  non-CP `K'` with copositive witness `C0'`, same value `-7/250`.
- Therefore full converse fails at `r=3`; minimal port threshold lies in
  `{2,3}`; only `r=2` remains open. r=2 SDP scans with maximal
  triangle-free/Horn witnesses remained positive (best ~1e-4 to 1e-6), with
  no counterexample found.
Artifacts: `examples/project_b_b4o_r3_counterexample.py`,
`results/project_b/b4o_r3_counterexample.json`.

### 6.11k Two-port automaticity conjecture B4w (v1.93.0)

The only remaining port case is r=2. Conjecture B4w states that every 2x2
Loewner CM entrywise-nonnegative M satisfies the multi-time CP condition for
all test families; if true, minimal threshold is exactly 3. The case of
spectral measures supported on at most two rates is now a theorem (Proposition
B4x below, arbitrary-rank PSD atoms), so the two-atom SDP scans in
`examples/project_b_low_port_sdp_search.py` are explained by that result
rather than providing independent evidence beyond it. The low-port script was
also corrected to filter out PSD trivial complete-bipartite witnesses; its
refined r=2 scan (186 nontrivial witnesses for order 6, up to 100 for order 8,
60 for orders 10/12) has `best_overall ≈ 6.63e-3` and remains strictly
positive. Additional checks found non-CP points in the larger dual cone
`K*∩NN` for r=2,m=3, but they violate the CM log-convexity/order and `M(t)>=0`
requirements; optimizing over 4-atom monotone CM profiles stayed positive
(best ~1.6e-7). No r=2 counterexample was found.

A separate random-CM SDP scan `examples/project_b_r2_random_cm_search.py`
uses 5 spectral atoms (rates 1..5), 4 random finite positive test measures
(automatic CM), and 45 nontrivial witnesses. The first version of this scan
accidentally imposed `S_k >= 0` entrywise for every atom; that makes each atom
completely positive and every K trivially CP, so it tested nothing. The
corrected scan imposes only `S_k >= 0` PSD per atom and global `M(t) >= 0`
entrywise on a dense time grid. With sign-indefinite atoms allowed, 12
profiles all stayed positive with `best_overall = 5.4395e-5 > 0`. Artifact:
`results/project_b/b4w_random_cm_search.json`. API `GET /api/r4/status`
summarizes the current threshold status and certificate locations.

### 6.11l Two arbitrary PSD atoms at two ports: Proposition B4x (v1.93.0)

Proposition B4x proves the two-rate case of B4w for arbitrary-rank PSD atoms,
not only rank-one atoms as in B4m. Let
`M(t)=exp(-lambda1 t) S + exp(-lambda2 t) T`, `lambda1<lambda2`, with `S,T`
2x2 PSD and `M(t)>=0` entrywise for all `t>=0`. Then `S>=0` and `S+T>=0`
entrywise. For test values `a_i(λ1)>=b_i(λ2)>=0`, set `r_i=b_i/a_i`,
`r_-=min r_i`, `r_+=max r_i`, `Delta=r_+-r_->0`, `u_+=r_+a-b>=0`,
`u_-=b-r_-a>=0`, and
`W=[u_+⊗e1, u_-⊗e1, u_+⊗e2, u_-⊗e2]>=0`. Direct substitution gives
`K=W M0 W^T` with
`M0=Delta^{-2}(S⊗J2 + T⊗rho rho^T)`, `rho=(r_-,r_+)`.
`M0` is PSD and entrywise nonnegative: for `alpha!=beta`, its entries are
`Delta^{-2}(s_{alpha beta}+t_{alpha beta} rho_i rho_j)`; if `t_{alpha beta}<0`
then `s_{alpha beta}>=-t_{alpha beta}` and `rho_i rho_j∈[0,1]`, so the entry
is at least `|t_{alpha beta}|(1-rho_i rho_j)/Delta^2>=0`. Hence `M0` is a
4x4 doubly nonnegative matrix, so `M0=C C^T` with `C>=0` by Diananda's
theorem, and `K=(W C)(W C)^T` is CP. If `r_-=r_+=r`, then
`K=aa^T⊗(S+r^2 T)` and `S+r^2 T=(1-r^2)S+r^2(S+T)` is 2x2 doubly nonnegative
hence CP. Thus any r=2 counterexample to B4w needs at least three distinct
decay rates. A numerical algebraic-identity check is in
`tests/test_project_b_lab.py::test_b4x_two_atom_formula_algebraic_identity`.

### 6.11m Rate-ordered sign principle: Proposition B4y (v1.93.0)

For a finite r=2 spectral sum `M(t)=sum_k exp(-lambda_k t) S_k`, write
`S_k=[[alpha_k,gamma_k],[gamma_k,beta_k]]`. Atoms with `gamma_k>=0` are 2x2
doubly nonnegative hence CP. If every atom with `gamma_k<0` has rate at least
every atom with `gamma_j>0`, then K is CP. Proof by allocation: let
`p_j=gamma_j>0`, `n_k=-gamma_k>0`. From `M(0)>=0`, total `p_j` is at least
total `n_k`; choose nonnegative `x_{k,j}` with row sums `n_k` and column sums
at most `p_j`. Set `t_{k,j}=x_{k,j}/n_k`, `c_{k,j}=x_{k,j}/p_j`, and split
each positive atom `S_j` into pieces `c_{k,j}S_j` and a leftover, and each
negative atom `S_k` into pieces `t_{k,j}S_k`. Then
`M_{j,k}(t)=c_{k,j}e^{-lambda_j t}S_j+t_{k,j}e^{-lambda_k t}S_k` has offdiag
entry `x_{k,j}(e^{-lambda_j t}-e^{-lambda_k t})>=0`, nonnegative diagonals,
and is PSD; each pair is covered by B4x (or by the equal-rate 2x2 DN case).
The leftovers are entrywise-nonnegative PSD atoms, hence CP. Summing gives
CP of K.

Consequently an r=2 counterexample to B4w must interleave rates: it needs a
positive atom slower than a negative one (forced by `t->infinity`) and, by
B4y, a positive atom faster than some negative one. The minimal unresolved
pattern is `positive slow - negative intermediate - positive fast`.
Direct nonlinear searches for that pattern (3 and 5 atoms, CM-parametrized
test values, M(t)>=0) drove the smallest copositive functional toward 0 from
above (N=3 soft-min best ~1e-11, N=5 best ~1.6e-7) without reaching a
negative value; no counterexample was found.

### 6.11n Two-port counterexample: B4w refuted by B4z (v1.93.0)

The remaining interleaved pattern is realizable and refutes B4w. An SDP over
a dense grid of rates for four test times (0,1,2,3) with a fixed copositive
triangle-free witness found a three-atom model with one positive slow atom,
one sign-indefinite intermediate atom, and one positive fast atom. After
rounding to small integer rank-one vectors and making the scalar off-diagonal
quadratic strictly positive, the exact certificate is:

- `w0=(3710,160)`, `w1=(3098,-1456)`, `w2=(2317,3787)`, `S_k=w_k w_k^T`;
- `M(t)=e^{-t}S0+e^{-2t}S1+e^{-3t}S2`;
- off-diagonal coefficients `y=(593600,-4510688,8774479)` with discriminant
  `y1^2-4 y0 y2 = -487816704256 < 0`, so `M(t)` is entrywise positive for all
  `t>=0` and Loewner CM;
- four test measures `phi_i=delta_{i ln(3/2)}`, `i=0,1,2,3`; at rates 1,2,3
  their test values are `(1,r,r^2,r^3)`, `(1,r^2,r^4,r^6)`,
  `(1,r^3,r^6,r^9)` with `r=2/3`;
- `K` is an 8x8 rational matrix with minimum entry `159939584/19683 > 0`,
  trace `23259972811928618/387420489 > 0`;
- `G` has edges `01,02,04,13,15,17,23,25,26,34,45,46,67` and is triangle-free;
  `C=J8-2A(G)` is copositive;
- with `D=diag(1,1,r,r,r^2,r^2,r^3,r^3)` and `C_D=D^{-1} C D^{-1}`,
  exact arithmetic gives
  `<C_D,K> = -3627109816/59049 < 0` and normalized
  `-11898733751388/11629986405964309 < 0`.

Thus K is not completely positive and B4w is false. Since r=1 is automatic,
the automatic multi-time CP moment threshold is exactly 2. The arithmetic is
reproduced by `examples/project_b_b4w_r2_counterexample.py` and
`results/project_b/b4w_r2_counterexample.json`; API
`GET /api/r4/counterexample_r2` verifies the exact invariants. The earlier
N=3/N=5 direct searches missed the counterexample because they used only
three test times (6x6 K); four test times give an 8x8 moment matrix and the
triangle-free witness C above.

### 6.12 StochForge (v1.93.0)

Added an interactive local environment under `stochforge/lab/`:

- `models.py`: rational presets `physical_ring`, `b4h`, `b4f`,
  `canonical_default`, `three_port`;
- `diagnostics.py`: `KernelEvaluator`, `evaluate_model`,
  `scan_r4_threshold`; exact Loewner certificate summary, Horn witness,
  B4i bound and r=4 two-mode scan;
- `server.py`: standard-library HTTP server with JSON API
  (`/api/models`, `/api/evaluate`, `/api/evaluate_custom`,
  `/api/search_r4`, `/api/sweep_ring`, `/api/theorems`, `/api/lean_status`,
  `/api/runs`, `/api/save_run`, `/api/update/status`, `/api/update/check`,
  `/api/update/preferences`, `/api/update/download`, `/api/history`);
- `theorems.py`: theorem ledger with proved/open statuses including
  Conjecture B4o;
- `web/index.html`: dark dashboard with Plotly kernel plots, threshold
  curves, certificate panels, physical-ring epsilon sweep, theorem ledger,
  custom `Q,V,R` JSON editor, local Lean audit card, run save/download,
  open-problem r=4 multi-mode scan, update banner and **Updates** tab with
  release notes/assets/settings; fully local (Plotly JS served from the
  installed Python package, no external CDN);
- `artifacts.py`: local run persistence (`results/lab/runs/`);
- `updater.py`: local-first update checker supporting GitHub Releases API or
  local/file manifest, configurable auto-check/auto-download, SHA-256
  verification and staged downloads in `results/lab/updates/downloads/`;
- `data/`: embedded Project B artifacts for portable/wheel installs;
- `scripts/build_lab_release.py`: local release builder for portable zip,
  wheel, `update_manifest.json`, `SHA256SUMS.txt` and release notes.

Run with `python -m stochforge.lab serve --port 8765`; the updater is available
as `python -m stochforge.lab update status|check|download|config`. Tested in
`tests/test_project_b_lab.py` (including HTTP smoke and updater tests). The
software develops in parallel with the theoretical open-question work.

### 6.13 Universal stochastic-thermodynamics platform (v1.93.0)

The lab is now a general stochastic-thermodynamics workspace with Project B
as one module. The new `stochforge/lab/platform.py` and `/api/platform/*`
endpoints expose:

- preset systems: two-state reversible switch, driven three- and four-state
  rings, Project A blind-cycle hidden Markov model, overdamped Fokker-Planck
  double well and Ising/Glauber spin chain;
- unified diagnostics: entropy production, activity, stationary state,
  spectral gap, edge currents, MTUR/current bounds, exact semi-Markov observed
  KL, observation/lumpability checks, relaxation curves and Mpemba crossing;
- one-parameter sweeps and arbitrary custom CTMC generator evaluation;
- a method-toolbox catalog linking the `stochforge` modules (Markov/networks,
  counting/large deviations, TUR/MTUR/WTD, hidden/semi-Markov, Mpemba/
  Fokker-Planck/spins, discrete/first-passage/simulation, trajectory
  inference, Project B certificates).

The UI now opens on the **Platform** tab, while all Project B tabs (kernels,
exact certificates, ring sweep, custom `Q,V,R`, theorem ledger, Lean audit,
r=4 multi-mode scan) remain available separately.

### 6.14 Desktop application and Experiment Studio (v1.93.0)

The full lab is now packaged as a local desktop application:

- `stochforge/lab/desktop.py`: starts the loopback-only local server on a free
  port and opens a dedicated Chrome/Edge `--app` window with an isolated local
  profile; closing the window stops the server. Falls back to the system
  browser when no Chromium browser is available. Launch via
  `python -m stochforge.lab desktop`, `StochForge.cmd`, or
  `StochForge.pyw`.
- `stochforge/lab/studio.py`: creative experiment workbench:
  - named workspaces under `results/lab/workspaces/` (save/load/delete);
  - multi-step experiment pipelines with step types `platform_evaluate`,
    `platform_sweep`, `custom_ctmc`, `network_build`, `compare_systems`,
    `project_b_evaluate`, `project_b_r4_scan`, `ring_sweep`;
  - eight templates (`affinity_sweep`, `blind_cycle_probe`, `fokker_mpemba`,
    `ising_mpemba`, `project_b_r4`, `custom_ctmc_probe`,
    `compare_presets`, `network_energy_builder`);
  - persistent run records under `results/lab/experiments/`;
  - standalone Python-script export of any experiment;
  - network builder from directed rates (`edges_text`) or reversible
    energies (`beta`, `metropolis`), feeding the universal CTMC engine;
  - system comparison endpoint.
- UI: **Platform** tab with parameter inputs, relaxation/stationary plots,
  parameter sweeps, custom CTMC editor and method toolbox; **Experiment
  Studio** tab with workspace controls, template loader, network builder,
  JSON pipeline editor, run summaries and script export; Project B tabs
  preserved.
- Tests cover desktop launcher arguments (mocked process), studio pipelines,
  network builder, workspaces, comparison, export and HTTP endpoints.

### 6.15 Observables Lab and discrete-time chains (v1.93.0)

`stochforge/lab/observables.py` and the **Currents & DTMC** tab add:

- arbitrary current increment matrices (single oriented edge, weighted edge
  list, or full matrix) for any platform preset or custom CTMC generator;
- long-time mean/variance rates, finite-time current moments, TUR bound and
  ratio, SCGF curve `psi(chi)` and large-deviation rate function `I(j)`;
- first-passage statistics, absorption probabilities and time-resolved
  first-passage distribution;
- discrete-time Markov chain evaluation: stationary state, EPR per step,
  current cumulants, DTMC TUR bound, SCGF, rate function and spectral gap;
- studio step types `current_fluctuations`, `first_passage`, `dtmc_evaluate`
  and templates `current_fluctuations_probe`, `dtmc_probe`;
- API: `/api/observables/currents`, `/api/observables/first_passage`,
  `/api/observables/dtmc`.

Conclusion: the minimal port threshold remains open between four and five;
five ports remain the first proven failure. Any lower-port counterexample must
use a multi-time CP obstruction or a positive-realization obstruction not
visible in the single-time matrix `M(0)`.

## 7. Open issues / pitfalls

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
