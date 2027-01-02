# A symmetric-tilt Loewner obstruction to tight Markovian coarse-grainings

Ryazan State Radio Engineering University  
Email: `hata2019nc@gmail.com`

**Preprint v1.56** - 2 January 2027  
Code and certificates: `stochforge` v1.102.0  
Repository: `https://github.com/DaHataaa/stochforge` (tag `v1.102.0`)

---

## Abstract

For a finite-state stationary continuous-time Markov chain observed through a
deterministic block partition, the observed semi-Markov path relative entropy
rate \(R_{\mathrm{obs}}\) is bounded above by the hidden entropy production
\(\sigma_{\mathrm{hidden}}\), with nonnegative conditional residual
\(\sigma_{\mathrm{cond}}=\sigma_{\mathrm{hidden}}-R_{\mathrm{obs}}\). We give
a general algebraic obstruction to approaching the data-processing bound by
finite Markov-renewal lifts of an arbitrary observed block. If
\[
H_{ac}(t)=v_a e^{tQ}r_c,\qquad a,c\in I_D,
\]
are the phase-type kernels of a finite hidden block \(D\) with incident
observed blocks \(I_D\), define the symmetric limiting matrix
\(M_{aa}(t)=H_{aa}(t)\) and
\(M_{ac}(t)=\sqrt{H_{ac}(t)H_{ca}(t)}\) for \(a\ne c\). We prove that any
sequence of finite lifts with \(\sigma_{\mathrm{cond}}\to0\) forces \(M(t)\) to
be completely monotone in Loewner order. Consequently, a single strictly
negative principal minor of a derivative matrix \((-1)^kM^{(k)}(0)\) or of a
block Hankel matrix of derivatives certifies a uniform positive gap above
\(R_{\mathrm{obs}}\). A quantitative moment version turns a negative
eigenvalue of a positive-time moment matrix into an explicit lower bound on
\(\sigma_{\mathrm{cond}}\). The obstruction is stable under small perturbations of
the observed kernels, extends to boundary-support kernels with zeros at the
initial time via positive-time tests (Theorem B1b) and to arbitrary
nonnegative supports with symmetric observed channel support (Theorem B1c),
and is sharp in the one-port class and for arbitrary-port blocks with diagonal
hidden rates; a non-diagonal symmetric two-state example shows that the
diagonal-rate class is strictly smaller than the exact tight class. The full
converse is false: a five-port example with Loewner completely monotone
\(M(t)\) but non-completely-positive \(M(0)\) admits no tight sequence,
revealing a complete-positivity obstruction beyond derivative and Hankel
tests; the same certificate yields the explicit five-port bound
\(\sigma_{\mathrm{cond}}\ge1.9\cdot10^{-3}\) for every finite lift.

More
generally, every multi-time block moment matrix with nonnegative test
functions must be completely positive, and \(M(t)\) itself must be completely
positive at every time (Corollary B1f). A second five-port counterexample
shows that even complete positivity of \(M(0)\) is not sufficient: here
\(M(0)\) is completely positive and diagonally dominant, yet \(M(t)\) ceases
to be completely positive at large time and every lift satisfies the explicit
bound \(\sigma_{\mathrm{cond}}\ge2\cdot10^{-6}\). A third five-port example
has \(M(t)\) completely positive for every \(t\ge0\) and Loewner completely
monotone, but violates the multi-time complete-positivity moment condition of
Theorem B1e, so the three obstructions form a strict hierarchy; the failure of
the converse extends to every port count \(r\ge5\) by a direct-sum
construction, while two rank-one spectral modes always satisfy the
multi-time CP moment condition (Proposition B4m). For four ports Proposition
B4n reduces the question to \(4\times4\) copositive matrices; the proposed
Diananda positivity conjecture B4o is false, Proposition B4u gives an
explicit rational four-port counterexample, and Proposition B4v strengthens it
to a valid three-port phase-type counterexample using two arbitrary-rank PSD
spectral atoms (with a six-state realization). Two-port automaticity
(Conjecture B4w) is also false: Proposition B4z gives an exact rational
two-port counterexample with three rank-one spectral atoms and four test
measures, on the interleaved rate pattern left open by Propositions B4x and
B4y. Since one port is automatic, the minimal port count at which the
automatic multi-time CP moment condition fails is exactly \(2\).

The single-test-function bounds are special cases of a general quantitative
complete-positivity moment theorem (Theorem B4i), which is stable under
kernel perturbations (Theorem B4j) and certifies hidden dissipation even when
the observed entropy production vanishes (Corollary B4k). For the
canonical
blind-cycle model the criterion yields a scalar Hankel obstruction at order 1
for the default parameters and an explicit block-Hankel minor that is
strictly negative for the entire canonical family \(a,b,c,d>0\),
\(\rho\ne1\), upgrading Theorem A19 of \cite{project_a} from one parameter point to the
full family. Positive-time moment matrices yield explicit dimension-free
bounds: \(\sigma_{\mathrm{cond}}\ge1.4\cdot10^{-8}\) at the default
parameters and \(\sigma_{\mathrm{cond}}\ge8\cdot10^{-5}\) at a non-default
two-port point where both scalar diagonal tests pass and only the matrix
criterion detects the gap.

A concrete three-port example shows that diagonal
complete-monotonicity tests are not sufficient and that the full matrix
criterion is genuinely stronger. The finite rational certificates, the
copositivity of the Horn form, the resulting non-complete-positivity theorem
for the five-port matrix \(A\), and the nonnegative-compression lemma used in
Theorem B4h are formally verified in Lean 4 with only the standard axioms. The
tests are organised into an observable thermodynamic inference protocol and
illustrated on a finite-affinity five-site ring, where \(R_{\mathrm{obs}}\)
captures less than one percent of the true hidden dissipation while the
protocol certifies a positive gap beyond \(R_{\mathrm{obs}}\).

**Keywords:** stochastic thermodynamics, coarse-graining, semi-Markov
process, phase-type distribution, complete monotonicity, Loewner order,
positive realization.

### At a glance

| Ports | Answer | Key result |
|---:|---|---|
| \(r=1\) | Always automatic | scalar completely monotone kernel has a positive representing measure |
| \(r=2\) | Automaticity fails | exact rational counterexample B4z: three rank-one atoms, four test measures, \(\langle C_D,K\rangle=-3627109816/59049<0\) |
| \(r=3\) | Full converse fails for phase-type laws | exact rational phase-type counterexample B4v: \(\langle C_0,K\rangle=-7/250<0\) |
| \(r=4\) | Full converse fails | exact rational counterexample B4u and minimality B4u.1 |
| \(r\ge5\) | Full converse fails | five-port hierarchy B4d-B4h and direct sums B4l |

**Two complementary hierarchies organize the paper.**

| Level | Necessary condition for a tight lift | Strictly stronger counterexample |
|---|---|---|
| 1 | Loewner complete monotonicity of \(M(t)\) (Theorem B1) | \(M(t)\) Loewner CM but \(M(0)\) not CP (B4d) |
| 2 | \(M(0)\) completely positive (Theorem B1d) | \(M(t)\) ceases to be CP at large time (B4f) |
| 3 | \(M(t)\) completely positive for every \(t\ge0\) (Corollary B1f) | all-time CP but some multi-time moment matrix is not CP (B4h) |
| 4 | all multi-time CP moment matrices (Theorem B1e) | no tight lift: \(r=2\) automaticity fails (B4z); for phase-type laws B4u/B4v |

The logical reading order is: obstruction machinery (Section 3), port-by-port
classification (Section 4), stability (Section 5), canonical applications
(Section 6), a three-port example (Section 7), and the observable inference
protocol (Section 8).

---

## 1. Introduction

The data-processing inequality for coarse-grained Markov dynamics
\cite{esposito2012} bounds the entropy production visible in a coarse-grained
or partially observed Markov process \cite{seifert2012,gallavotti1995,hatano2001}
by the full hidden entropy production. The deficit is the conditional hidden
entropy production given the observed path. Lower bounds from observed
currents and waiting times, fluctuation relations for partially observed
systems, and semi-Markov descriptions of renewal observables have been studied
in \cite{gomez2008,rahav2007,hartich2021,vankampen2007,cox1962}. It is
therefore natural to ask when this deficit can approach zero over the class of
finite hidden lifts of a fixed observed law, and when a positive gap is
unavoidable.

For the canonical blind-cycle law, the companion Project A manuscript \cite{project_a}
proved that the gap is strictly positive for every finite hidden lift (with an
explicit certified two-state lower bound) and, more recently, that the gap is
uniform over all finite hidden dimensions via the symmetric tilt
\(\theta=-1/2\) and an exact rational fourth-derivative determinant
certificate.

The present note isolates the mechanism behind that proof and turns it into a
general obstruction for arbitrary finite observed blocks. The main objects are
the phase-type block kernels \(H_{ac}(t)\) and the matrix \(M(t)\) whose
diagonal agrees with \(H_{aa}(t)\) and whose off-diagonal entries are the
geometric means \(\sqrt{H_{ac}H_{ca}}\). The main result is that any tight
sequence of finite lifts forces \(M\) to be completely monotone in Loewner
order. This gives finite exact tests: a negative principal minor of a
derivative or block Hankel matrix proves a uniform gap without any dimension
bound or rate bound on the hidden realizations. For the default canonical
model, positive-time convolution moments of the scalar kernel \(H_{AA}\) turn
the obstruction into an explicit dimension-free bound
\(\sigma_{\mathrm{cond}}\ge 1.4\cdot10^{-8}\) for every finite lift.

The paper is organized as follows. Section 2 recalls the semi-Markov setup and
the residual weights. Section 3 builds the general obstruction chain: tightness
forces Loewner complete monotonicity, complete positivity of \(M(0)\), all-time
complete positivity, and every multi-time CP moment matrix, together with
quantitative gap bounds. Section 4 classifies sharpness and counterexamples in
increasing port number: one port, the diagonal-rate class, five-port
counterexamples and their obstruction hierarchy, the spectral-atom reduction
for four ports, exact four-port and three-port counterexamples, and finally the
two-port answer (B4x, B4y, and the exact counterexample B4z refuting B4w).
Section 5 proves stability under parameter perturbations. Sections 6 and 7
present canonical applications and a three-port example beyond the blind
cycle. Section 8 translates the criteria into a thermodynamic inference
protocol and illustrates them on a finite-affinity five-site ring; Section 9
discusses limitations and open problems.

---

## 2. Setup and residual weights

Consider a stationary hidden CTMC with finite state space and a deterministic
partition into observed blocks satisfying Hypothesis R and the Markov-renewal
reduction of \cite{project_a}, with semi-Markov renewal descriptions as in
\cite{vankampen2007,cox1962} and phase-type kernels \cite{neuts1981,asmussen2003}.
Fix a block \(D\) and let \(I_D\) be the finite set of
observed blocks incident to \(D\). For \(a,c\in I_D\), let
\[
H_{ac}(t)=v_a e^{tQ}r_c,\qquad t\ge 0,
\tag{2.1}
\]
be the observed phase-type kernel from block \(a\) through \(D\) to block
\(c\), where \(Q\) is the hidden sub-generator on \(D\) (including exits in
its diagonal), \(v_a\) is the entry distribution into \(D\) from \(a\), and
\(r_c\) is the exit-rate vector from \(D\) to \(c\). We assume in the first
form that all \(H_{ac}(t)>0\) for \(t>0\) and \(H_{aa}(0)>0\),
\(H_{ac}(0)H_{ca}(0)>0\) for \(a\ne c\).

For a finite lift \(W'\) of the observed law, the conditional residual
decomposes into nonnegative channel contributions. With \(J_{a,D}>0\) denoting
the stationary observed flux per unit time into \(D\) from \(a\), and using
\(1/m=A_{\mathrm{obs}}\) in the time-normalised residual decomposition,
\[
\sigma_{\mathrm{cond}}(W')\ge
\sum_{a,c\in I_D}J_{a,D}
\int_0^\infty H_{ac}(t)\,
\mathrm{KL}\bigl(P_{ac,t}\,\|\,P_{ca,t}^{R}\bigr)\,dt ,
\tag{2.2}
\]
where \(P_{ac,t}\) is the conditional law of a hidden bridge through \(D\)
entering from \(a\), exiting to \(c\) and lasting time \(t\), and
\(P_{ca,t}^{R}\) is the reversed bridge law for the reversed channel. This is
the blockwise form of the residual identity of \cite{project_a}.

---

## 3. General symmetric-tilt obstruction

This section builds one chain of necessary conditions for a tight sequence of
finite lifts:
\[
\text{tight }(\sigma_{\mathrm{cond}}\to0)
\Longrightarrow
\text{Loewner CM }M
\Longrightarrow
M(0)\text{ CP}
\Longrightarrow
M(t)\text{ CP for all }t
\Longrightarrow
\text{all multi-time moment matrices CP}.
\]
Each implication is proved sharp in Section 4.

| Step | Result | Statement in one line |
|---|---|---|
| 1 | Theorem B1 | tightness forces \(M(t)\) to be completely monotone in Loewner order |
| 2 | Theorems B1b, B1c | boundary-support and support-general versions with positive-time tests |
| 3 | Theorems B1d, B1e, B1f | complete positivity at \(t=0\), at every time, and of every multi-time moment matrix |
| 4 | Corollaries B2, B3 | finite derivative/Hankel certificates and the scalar diagonal test |

### 3.1 From tightness to Loewner complete monotonicity

The first three results extract the analytic regularity of the active matrix
from a hypothetical tight sequence. The boundary-support and support-general
versions show that the same conclusion survives zeros at the initial time or
in individual channels.

Define the symmetric matrix \(M(t)\) of size \(|I_D|\times|I_D|\) by
\[
M_{aa}(t)=H_{aa}(t),\qquad
M_{ac}(t)=\sqrt{H_{ac}(t)H_{ca}(t)}\quad(a\ne c).
\tag{3.1}
\]

#### Theorem B1 (General symmetric-tilt obstruction)

Assume the setup of Section 2, with positive observed weights for all channels
in \(I_D\). If there exists a sequence of finite Markov-renewal lifts
\(W_n'\) of the same observed semi-Markov law such that
\[
\sigma_{\mathrm{cond}}(W_n')\longrightarrow0,
\tag{3.2}
\]
then \(M(t)\) is completely monotone in Loewner order:
\[
(-1)^kM^{(k)}(t)\succeq0
\qquad\forall k\ge0,\ t\ge0.
\tag{3.3}
\]
In particular, every derivative matrix and every block Hankel matrix
\[
\mathcal H_N(M):=\bigl((-1)^{i+j}M^{(i+j)}(0)\bigr)_{i,j=0}^{N}
\tag{3.4}
\]
is positive semidefinite.

**Proof.** By (2.2), nonnegativity of every channel KL implies, after passing
to a subsequence, that
\[
\mathrm{KL}\bigl(P_{ac,t}^{(n)}\,\|\,P_{ca,t}^{(n),R}\bigr)
\longrightarrow0
\qquad\text{for a.e. }t>0,\ \text{for all }a,c\in I_D.
\tag{3.5}
\]
Let \(Q_n\) be the hidden sub-generator on \(D\) for \(W_n'\), and define the
symmetric tilt
\[
Q_n(-1/2)_{ij}=\sqrt{Q_n(i,j)Q_n(j,i)}\quad(i\ne j),\qquad
Q_n(-1/2)_{ii}=Q_n(i,i)=-q_{n,i}.
\]
Because \(q_{n,i}=\sum_{j\ne i}Q_n(i,j)+\sum_{c\in I_D}r_{n,c}(i)\), the same
completion-of-squares identity as in \cite{project_a} gives, for every \(x\),
\[
x^TQ_n(-1/2)x
=-\sum_{i<j}\bigl(\sqrt{Q_n(i,j)}x_i-\sqrt{Q_n(j,i)}x_j\bigr)^2
 -\sum_i\Bigl(\sum_{c\in I_D}r_{n,c}(i)\Bigr)x_i^2\le0.
\tag{3.6}
\]
Put \(u_{n,a}(i)=\sqrt{v_{n,a}(i)r_{n,a}(i)}\) and
\[
S_n(t)_{ac}=u_{n,a}^Te^{tQ_n(-1/2)}u_{n,c}.
\tag{3.7}
\]
Expanding the matrix exponential into hidden paths gives
\[
S_n(t)_{aa}=H_{aa}(t)\,
\mathrm{BC}\bigl(P_{aa,t}^{(n)},P_{aa,t}^{(n),R}\bigr)
\tag{3.8}
\]
and, for \(a\ne c\),
\[
S_n(t)_{ac}=\sqrt{H_{ac}(t)H_{ca}(t)}\,
\mathrm{BC}\bigl(P_{ac,t}^{(n)},P_{ca,t}^{(n),R}\bigr),
\tag{3.9}
\]
where \(\mathrm{BC}\) is the Bhattacharyya-Hellinger affinity. Using
\(1-\mathrm{BC}\le\mathrm{KL}\) and (3.5), we obtain entrywise
\[
S_n(t)\longrightarrow M(t)\qquad\text{for a.e. }t>0.
\tag{3.10}
\]
For fixed \(z\in\mathbb R^{|I_D|}\), set
\(w_n=\sum_a z_au_{n,a}\). By (3.6) and the spectral theorem,
\[
z^TS_n(t)z
=w_n^Te^{tQ_n(-1/2)}w_n
=\int_{[0,\infty)}e^{-t\lambda}\,d\nu_{n,z}(\lambda)
\tag{3.11}
\]
for a positive finite measure \(\nu_{n,z}\) with total mass
\[
\nu_{n,z}([0,\infty))=w_n^Tw_n
\le \sum_{a,c}|z_az_c|\sqrt{H_{aa}(0)H_{cc}(0)},
\]
uniformly bounded in \(n\) by Cauchy-Schwarz. Helly's selection theorem
\cite{widder1941} provides a weakly convergent subsequence with limit measure
\(\nu_z\). Its Laplace transform is continuous on \(t>0\) and equals
\(z^TM(t)z\) by (3.10) for a.e. \(t>0\); hence it equals \(z^TM(t)z\) for all
\(t>0\). Therefore \(z^TM(t)z\) is completely monotone for every \(z\), which
is (3.3). Applying polarization to the finite scalar measures \(\nu_z\) and
using uniqueness of Laplace transforms of finite signed measures yields a
positive semidefinite matrix-valued measure \(\Sigma\) with
\(M(t)=\int e^{-t\lambda}\,d\Sigma(\lambda)\). The derivative moments of
\(\Sigma\) give the block Hankel positivity (3.4). Continuity of \(M\) at
\(0\) extends the derivative inequalities to \(t=0\). ∎

#### Theorem B1b (Boundary-support version)

Assume only that \(H_{ac}(t)>0\) for all \(t>0\) and all \(a,c\in I_D\), with
no positivity assumption at \(t=0\). If there exists a sequence of finite
Markov-renewal lifts with \(\sigma_{\mathrm{cond}}(W_n')\to0\), then \(M(t)\)
is completely monotone in Loewner order on \((0,\infty)\): for every
\(t_0>0\) and \(k\ge0\),
\[
(-1)^kM^{(k)}(t_0)\succeq0
\]
and every block Hankel matrix of derivatives at \(t_0\) is positive
semidefinite. Consequently, a strictly negative principal minor of any such
matrix at any \(t_0>0\) implies the uniform gap (3.12). In particular, every
diagonal kernel \(H_{aa}\) is completely monotone on \((0,\infty)\), so
\[
H_{aa}(t_0)H_{aa}''(t_0)-\bigl(H_{aa}'(t_0)\bigr)^2\ge0
\qquad\forall t_0>0.
\]

**Proof.** The proof of Theorem B1 up to the construction of the measures
\(\nu_{n,z}\) uses only \(t>0\). Its total-mass bound
\[
\nu_{n,z}([0,\infty))
\le\Bigl(\sum_a|z_a|\sqrt{H_{aa}(0)}\Bigr)^2
\]
immediately settles the case \(H_{aa}(0)=0\): then for \(z=e_a\) the mass
vanishes, so \(S_{n,aa}\equiv0\), contradicting (3.10) and
\(H_{aa}(t)>0\). Thus any hypothetical tight sequence has \(H_{aa}(0)>0\),
and Helly selection yields a positive measure \(\nu_z\) for every \(z\) as in
Theorem B1. Its Laplace transform is continuous on \((0,\infty)\) and equals
\(z^TM(t)z\) for all \(t>0\), so \(z^TM(t)z\) is completely monotone on
\((0,\infty)\). Since every \(H_{ac}\) is analytic and positive on
\((0,\infty)\), the same holds for \(M\), and taking derivatives at
\(t_0>0\) gives the derivative inequalities and block Hankel positivity. ∎

#### Theorem B1c (Support-general version)

Assume Hypothesis R, finite observed rate \(R_{\mathrm{obs}}\), and arbitrary
nonnegative phase-type kernels \(H_{ac}\). Let \(I_D^\circ\subseteq I_D\) be
the set of active ports (those with at least one positive kernel). Suppose
the observed channel support is symmetric:
\[
H_{ac}\equiv0\quad\Longleftrightarrow\quad H_{ca}\equiv0
\qquad(a,c\in I_D^\circ).
\]
This is automatic for a finite stationary observed law with finite
\(R_{\mathrm{obs}}\), where the reversed channels appear in the KL formula.
For a nonzero entry, \(H_{ac}(t)>0\) for all \(t>0\). If a tight sequence
\(\sigma_{\mathrm{cond}}(W_n')\to0\) exists, then:

1. every active port satisfies \(H_{aa}(0)>0\);
2. the active submatrix \(M^\circ\) defined by
   \[
   M^\circ_{aa}=H_{aa},\qquad
   M^\circ_{ac}=\sqrt{H_{ac}H_{ca}}
   \]
   is Loewner completely monotone on \((0,\infty)\) for every \(t>0\);
3. every derivative matrix \((-1)^k(M^\circ)^{(k)}(t_0)\) and every block
   Hankel matrix of derivatives at \(t_0>0\) is positive semidefinite.

Consequently, any strictly negative principal minor of these matrices at any
\(t_0>0\) certifies the uniform gap (3.12), including blocks with identically
zero cross channels and reducible hidden support.

**Proof.** If \(a\in I_D^\circ\) had \(H_{aa}(0)=0\), then
\(\|u_{n,a}\|^2=H_{aa}(0)=0\), so \(u_{n,a}=0\) and
\(S_{n,ab}\equiv0\) for every \(b\). By definition of \(I_D^\circ\) and
the support-symmetry assumption, there is \(b\) with
\(H_{ab},H_{ba}>0\) for all \(t>0\). The
channel \((a,b)\) has positive observed weight, so its conditional KL tends
to zero for a.e. \(t>0\); Hellinger gives
\(S_{n,ab}(t)\to\sqrt{H_{ab}(t)H_{ba}(t)}>0\), a contradiction. Thus
\(H_{aa}(0)>0\) for all active \(a\).

For a nontrivial pair \(a,b\) with \(H_{ab},H_{ba}>0\), both ordered residual
channels have positive weights, so their KLs tend to zero and
\(S_{n,ab}\to M^\circ_{ab}\) a.e. by the Hellinger bound. If
\(H_{ab}\equiv H_{ba}\equiv0\), then every hidden path weight in either
channel vanishes identically, hence \(S_{n,ab}\equiv0=M^\circ_{ab}\). The
diagonal convergence \(S_{n,aa}\to H_{aa}\) follows as in Theorem B1 since
\(H_{aa}(0)>0\). Thus \(S_n(t)\to M^\circ(t)\) entrywise for a.e. \(t>0\).
The Helly argument of Theorem B1, whose mass bound now uses the strictly
positive numbers \(H_{aa}(0)\), yields Loewner complete monotonicity of
\(M^\circ\) on \((0,\infty)\). Passing to derivatives at any \(t_0>0\)
gives the derivative and block-Hankel tests. ∎

The canonical and three-port examples below satisfy strict positivity at
\(t=0\), so their displayed finite certificates are evaluated directly at
\(t=0\); Theorems B1b and B1c cover boundary zeros and identically zero cross
channels respectively.

### 3.2 Complete positivity at a fixed time, at all times, and for all moment matrices

Derivative and Hankel tests are not the end of the story. Complete positivity of
the active kernel and of its multi-time moment matrices gives additional
obstructions that are invisible to all principal-minor tests of \(M(t)\) alone.

#### Theorem B1d (Complete-positivity obstruction at \(t=0\))

Under the assumptions of Theorem B1c, if a tight sequence
\(\sigma_{\mathrm{cond}}(W_n')\to0\) exists, then the active matrix \(M^\circ(0)\)
is **completely positive**:
\[
M^\circ(0)=BB^T
\qquad\text{for some entrywise nonnegative matrix }B\ge0.
\tag{3.14}
\]
For at most four active ports every symmetric entrywise nonnegative positive
semidefinite matrix is completely positive, so this adds no condition beyond
Loewner positivity. For five or more active ports it is a strictly stronger
obstruction to the existence of a tight sequence.

**Proof.** For every active port \(a\), the scalar measures
\(\nu_{n,e_a}\) have fixed total mass
\[
\nu_{n,e_a}([0,\infty))=S_{n,aa}(0)=u_{n,a}^Tu_{n,a}=H_{aa}(0)>0
\]
and their Laplace transforms converge to \(H_{aa}(t)\) for all \(t>0\); since
\(H_{aa}\) is continuous at \(0\) with value \(H_{aa}(0)\), the limit measure
has the same total mass and the sequence \(\nu_{n,e_a}\) is uniformly tight.
For \(z=e_a\pm e_b\), positivity of the measures and the polarization
identity
\[
\nu_{n,e_a+e_b}+\nu_{n,e_a-e_b}
=2\nu_{n,e_a}+2\nu_{n,e_b}
\]
imply that both \(\nu_{n,e_a\pm e_b}\) are uniformly tight. Their weak
limits have Laplace transforms \(z^TM^\circ(t)z\), continuous at \(0\) with
value \(z^TM^\circ(0)z\); hence their masses converge to
\(z^TM^\circ(0)z\). Therefore
\[
z^TS_n(0)z\longrightarrow z^TM^\circ(0)z
\qquad\forall z,
\]
so \(S_n(0)\to M^\circ(0)\) entrywise. But
\[
S_n(0)_{ab}=u_{n,a}^Tu_{n,b}
\]
is the Gram matrix of the entrywise nonnegative vectors \(u_{n,a}\ge0\);
each \(S_n(0)\) is completely positive. The completely positive cone is
closed \cite{berman2003}, so the limit \(M^\circ(0)\) is completely positive. ∎

#### Theorem B1e (Completely positive moment obstruction)

Let \(\phi_0,\dots,\phi_m\) be nonnegative compactly supported functions in
\(L^1(0,\infty)\). Under the assumptions of Theorem B1 or B1c, any tight
sequence implies that the block matrix of size \((m+1)|I_D|\) with blocks
\[
\mathcal K_{ij,ab}
=\int_0^\infty\!\!\int_0^\infty
\phi_i(s)\phi_j(t)M^\circ_{ab}(s+t)\,ds\,dt
\]
is **completely positive**:
\[
\mathcal K_{(i,a),(j,b)}
=\sum_{k=1}^{N}w_{i,a}(k)w_{j,b}(k),
\qquad w_{i,a}(k)\ge0.
\]
This strengthens the PSD moment condition of Theorem B8 to complete
positivity and is a non-perturbative obstruction for blocks with five or
more ports; for smaller blocks it imposes nontrivial constraints on
multi-time moment matrices (for two ports the first non-automatic size
is three test functions).

**Proof.** For a finite lift \(W'\), put
\[
S_n(t)=U_n^Te^{tQ_n(-1/2)}U_n,
\qquad U_n=[u_{n,1},\dots,u_{n,r}],
\]
where \(Q_n(-1/2)\) is symmetric Metzler and \(U_n\ge0\). Since
\(e^{tQ_n(-1/2)}=e^{(t/2)Q_n(-1/2)}e^{(t/2)Q_n(-1/2)}\) and the
exponential of a Metzler matrix is entrywise nonnegative,
\[
W_{n,i}:=\int_0^\infty\phi_i(s)e^{sQ_n(-1/2)}U_n\,ds\ge0.
\]
Because \(Q_n(-1/2)\) is symmetric,
\[
W_{n,i}^TW_{n,j}
=\int_0^\infty\!\!\int_0^\infty
\phi_i(s)\phi_j(t)S_n(s+t)\,ds\,dt.
\]
Thus the block matrix \(\mathcal K^{(n)}\) built from \(S_n\) is a Gram matrix
of entrywise nonnegative vectors, hence completely positive. The Hellinger
convergence \(S_n(t)\to M^\circ(t)\) for a.e. \(t>0\), compact support of
\(\phi_i\), and dominated convergence give
\(\mathcal K^{(n)}\to\mathcal K\). The completely positive cone is closed
\cite{berman2003}, so \(\mathcal K\) is completely positive. ∎

Consequently the five-port counterexample of Theorem B4d is already detected
by a single nonnegative test function \(\phi_0=\mathbf 1_{[0,1]}\), which
turns \(\mathcal K\) into a positive scalar multiple of \(M_0(0)\).

The statement of Theorem B1e extends to finite nonnegative Borel measures
\(\phi_i\) with compact support: approximate each measure by nonnegative
\(L^1\) bumps, pass to the limit in the moment matrix, and use closedness of
the completely positive cone. This measure form is used in Theorem B4h.

#### Corollary B1f (Pointwise complete positivity at all times)

Under the assumptions of Theorem B1 or B1c, any tight sequence forces the
active matrix \(M^\circ(t)\) to be completely positive for every \(t>0\)
(and also at \(t=0\) when \(M^\circ\) is continuous there). For at most four
active ports this adds no condition beyond positive semidefiniteness and
entrywise nonnegativity, while for five or more active ports it is a
time-dependent obstruction strictly stronger than Theorem B1d.

**Proof.** For a finite lift \(W'\), write
\[
S_n(t)=U_n^Te^{tQ_n(-1/2)}U_n.
\]
Since \(Q_n(-1/2)\) is symmetric Metzler,
\(e^{(t/2)Q_n(-1/2)}\) is entrywise nonnegative, and hence
\[
S_n(t)=X_n(t)^TX_n(t),\qquad
X_n(t):=e^{(t/2)Q_n(-1/2)}U_n\ge0.
\]
Thus \(S_n(t)\) is completely positive for every \(t\ge0\). By (3.10),
\(S_n(t)\to M^\circ(t)\) entrywise for a.e. \(t>0\). The completely positive
cone is closed \cite{berman2003}, so \(M^\circ(t)\) is completely positive for
a.e. \(t>0\). Since \(M^\circ\) is analytic on \((0,\infty)\), for any
\(t_0>0\) we can choose \(t_k\to t_0\) with \(M^\circ(t_k)\) completely
positive; closedness gives complete positivity of \(M^\circ(t_0)\). The
statement at \(t_0=0\) follows by continuity. ∎

### 3.3 Quantitative gaps, finite certificates, and the scalar test

The obstructions become explicit lower bounds once a negative minor or a
negative moment eigenvalue is known. The next two statements turn the
qualitative contradiction into quantitative gap certificates.

#### Corollary B2 (Uniform gap from a finite certificate)

If for some \(t_0>0\) (or \(t_0=0\) under the positivity assumptions of
Theorem B1) a matrix \((-1)^kM^{(k)}(t_0)\) or a block Hankel matrix
\(\mathcal H_N(M)\) evaluated at \(t_0\) has a strictly negative principal
minor, then
\[
\inf_{W'}\bigl(\sigma_{\mathrm{hidden}}(W')-R_{\mathrm{obs}}\bigr)
=\inf_{W'}\sigma_{\mathrm{cond}}(W')>0
\tag{3.12}
\]
over all finite Markov-renewal lifts of the observed law.

**Proof.** A negative principal minor contradicts (3.3)-(3.4) under the
assumptions of Theorem B1, or the positive-time version of Theorem B1b when
only positivity on \((0,\infty)\) is assumed. Hence no sequence with
\(\sigma_{\mathrm{cond}}\to0\) exists. Since \(\sigma_{\mathrm{cond}}\ge0\),
the infimum is strictly positive. ∎

#### Corollary B3 (Scalar diagonal test)

For every port \(a\in I_D\), the diagonal kernel \(H_{aa}(t)\) must be
completely monotone; in particular, under the assumptions of Theorem B1,
\[
H_{aa}(0)H_{aa}''(0)-\bigl(H_{aa}'(0)\bigr)^2\ge0.
\tag{3.13}
\]
If (3.13) fails for some \(a\), the uniform gap (3.12) holds. In the
boundary-support case of Theorem B1b, the same test applies at any
\(t_0>0\):
\[
H_{aa}(t_0)H_{aa}''(t_0)-\bigl(H_{aa}'(t_0)\bigr)^2\ge0.
\]

This is immediate from \(M_{aa}=H_{aa}\) in (3.3). We note that (3.13) is a
convenient sufficient certificate but not a replacement for the full matrix
criterion; Section 7 gives a three-port example with all diagonal kernels
completely monotone and a negative two-port minor of \(M(0)\).

---

## 4. Finite algebraic certificates and the port threshold

Every test in Theorem B1 is a finite exact inequality in the coefficients of
\(Q,V,R\) when these are rational. Concretely, for a symmetric matrix over an
ordered field, positive semidefiniteness is equivalent to nonnegativity of all
principal minors \cite{bhatia2007}. A negative principal minor is an exact
rational certificate; positive-realization constraints in the converse
direction are discussed in \cite{benvenuti2004}. The artifact
`results/project_b/symmetric_tilt_probe.json` records such certificates for
the canonical and non-canonical examples.

The logical order of this section is by **port count** and by **obstruction
strength**, not by theorem number:

| Subsection | Ports / objects | Results | Question answered |
|---|---|---|---|
| 4.1 | one port; diagonal-rate blocks | B4, B4b, B4c | Where is the general Loewner/Hankel test sharp? |
| 4.2 | five ports | B4d-B4l | How do the three complete-positivity obstructions form a strict hierarchy? |
| 4.3 | spectral atoms; four-port reduction | B4m, B4n, B4o-B4t | Which atomic and copositive mechanisms can produce a counterexample? |
| 4.4 | four ports | B4u, B4u.1 | Exact rational four-port counterexample and its minimality |
| 4.5 | three ports | B4v | Exact three-port phase-type counterexample |
| 4.6 | two ports | B4x, B4y, B4w, B4z | Structured positive results, the refuted automaticity conjecture, and the exact two-port counterexample |

### 4.1 One-port and diagonal-rate sharpness

We first record where the general obstruction is sharp. One-port observed laws are always tight; for diagonal-rate blocks the elementary Hankel tests are complete, while a non-diagonal symmetric two-state example lies strictly outside that class.

#### Proposition B4 (One-port sharpness)

Suppose a block \(D\) has a single incident observed neighbour \(a\) and its
observed kernel is a finite positive exponential mixture
\[
H_{aa}(t)=\sum_{k=1}^{m}c_ke^{-\lambda_kt},
\qquad c_k>0,\ \lambda_k>0,\ \sum_{k=1}^{m}\frac{c_k}{\lambda_k}=1.
\tag{4.1}
\]
Then \(H_{aa}\) admits a residual-free finite Markov-renewal realization:
choose diagonal \(Q=\operatorname{diag}(-\lambda_k)\), entry distribution
\(v_k=c_k/\lambda_k\), exit vector \(r_k=\lambda_k\), and
\(\gamma_k=c_k/\lambda_k^2\). Then \(v_k=\gamma_kr_k\), detailed balance
holds trivially, and Theorem A16 of \cite{project_a} gives \(\sigma_{\mathrm{cond}}=0\).

Thus in the one-port class complete monotonicity is both necessary (Corollary
B3) and sufficient for a tight finite realization of a finite exponential
mixture. For general non-diagonal multi-port blocks simultaneous
entry/exit factorizations impose additional compatibility constraints and no
general converse is claimed; the diagonal-rate multi-port class is settled
completely by the following theorem.

#### Theorem B4b (Multi-port sharpness for diagonal hidden blocks)

Let \(I_D\) be an arbitrary finite port set, let \(\lambda_1,\dots,\lambda_m>0\),
and let \(w_a(k)>0\) for \(a\in I_D\), \(k=1,\dots,m\). Put
\(S_k=\sum_{b\in I_D}w_b(k)\) and
\[
c_a:=\left(\sum_{k=1}^{m}\frac{S_kw_a(k)}{\lambda_k}\right)^{-1}.
\tag{4.2}
\]
Then the kernels
\[
H_{ac}(t)=c_a\sum_{k=1}^{m}w_a(k)w_c(k)e^{-\lambda_kt}
\tag{4.3}
\]
admit a residual-free finite Markov-renewal lift with diagonal sub-generator
\[
Q_b=\operatorname{diag}(-\lambda_1,\dots,-\lambda_m),
\]
entry distributions
\[
v_a(k)=\frac{c_aS_kw_a(k)}{\lambda_k},
\]
and exit vectors
\[
r_a(k)=\frac{\lambda_kw_a(k)}{S_k}.
\tag{4.4}
\]
Conversely, every residual-free finite lift whose hidden block has a
diagonal sub-generator with positive entries and exits has the form
(4.2)-(4.4). In particular, Proposition B4 is the one-port special case.

**Proof.** For (4.2)-(4.4), each row of \(v_a\) sums to one by definition of
\(c_a\), and \(\sum_{a}r_a(k)=\lambda_k\), so \(Q_b\) together with the exits
is a valid block sub-generator. Moreover
\[
v_a(k)=c_a\frac{S_k^2}{\lambda_k^2}\,r_a(k)
 =c_a\gamma_k r_a(k),\qquad
\gamma_k:=\frac{S_k^2}{\lambda_k^2}>0,
\]
and detailed balance is trivial for a diagonal \(Q_b\). Theorem A16 of
\cite{project_a} therefore gives \(\sigma_{\mathrm{cond}}=0\). The observed
kernels are
\[
\sum_k v_a(k)r_c(k)e^{-\lambda_kt}
=\sum_k\frac{c_aS_kw_a(k)}{\lambda_k}
       \frac{\lambda_kw_c(k)}{S_k}e^{-\lambda_kt}
=c_a\sum_k w_a(k)w_c(k)e^{-\lambda_kt}.
\]
Conversely, if a residual-free lift has diagonal
\(Q_b=\operatorname{diag}(-\lambda_k)\) and positive entries/exits, Theorem
A16 gives \(\gamma_k>0\) and \(c_a>0\) with
\(v_a(k)=c_a\gamma_kr_a(k)\). Set \(w_a(k)=\sqrt{\gamma_k}r_a(k)\) and
\(S_k=\sqrt{\gamma_k}\,\lambda_k\). Then
\(r_a(k)=\lambda_kw_a(k)/S_k\), and summing
\(v_a(k)=c_a\sqrt{\gamma_k}w_a(k)\) over \(k\) yields (4.2); the observed
kernels become (4.3). ∎

Theorem B4b shows that the obstruction theory is sharp in an arbitrary-port
class: complete monotonicity/factorization obstructions are the only
obstructions when the hidden block can be taken with diagonal rates. The
non-diagonal class is strictly larger, as the following exact example shows.

#### Proposition B4c (Non-diagonal tight lift beyond the diagonal class)

Consider two ports and the observed block kernels
\[
H_{AA}(t)=H_{BB}(t)=\frac{e^{-t}+e^{-3t}}{2},\qquad
H_{AB}(t)=H_{BA}(t)=\frac{e^{-t}-e^{-3t}}{2}.
\tag{4.5}
\]
Then:

1. \(H_{AB}(t)>0\) for \(t>0\), \(H_{AB}(0)=0\), and the kernels admit a
   residual-free finite lift, so \(\sigma_{\mathrm{cond}}=0\);
2. no residual-free lift of this law has a diagonal hidden sub-generator.

**Proof.** For (1), take two hidden states, symmetric sub-generator
\[
Q=\begin{pmatrix}-2&1\\1&-2\end{pmatrix},
\]
entries \(v_A=(1,0)\), \(v_B=(0,1)\), and exits
\(r_A=(1,0)^T\), \(r_B=(0,1)^T\) (with \(c_A=c_B=1\), \(\gamma=(1,1)\)).
The row sums of \(Q\) equal \(-1\), and the total exits from each hidden
state equal \(1\), so this is a valid block sub-generator; Theorem A16 gives
\(\sigma_{\mathrm{cond}}=0\). Direct exponentiation gives
\[
e^{tQ}=\frac12\begin{pmatrix}
e^{-t}+e^{-3t}&e^{-t}-e^{-3t}\\
e^{-t}-e^{-3t}&e^{-t}+e^{-3t}
\end{pmatrix},
\]
which yields (4.5).

For (2), any residual-free lift with diagonal
\(Q=\operatorname{diag}(-\lambda_1,\dots,-\lambda_m)\) has, by Theorem A16,
positive weights and \(v_a(k)=c_a\gamma_k r_a(k)\), so
\[
H_{AB}(t)=c_A\sum_{k=1}^{m}\gamma_k r_A(k)r_B(k)e^{-\lambda_k t}.
\]
All coefficients are nonnegative, hence \(H_{AB}\) would be nonincreasing;
but \(H'_{AB}(0)=\frac12(-1+3)=1>0\). Contradiction. ∎

Thus diagonal hidden rates do not exhaust even the exact tight lifts with
non-diagonal symmetric generators; a general converse must genuinely involve
positive realization theory.

### 4.2 Failure of the full converse from five ports

The five-port examples separate three levels of obstruction: complete positivity of \(M(0)\), complete positivity of \(M(t)\) at all times, and the multi-time moment condition. Each counterexample comes with an explicit quantitative gap bound, and direct sums extend the failure to every larger port count.

#### Theorem B4d (Failure of the full converse for five ports)

Let
\[
A=\begin{pmatrix}
8&6&0&0&4\\
6&6&2&0&2\\
0&2&3&2&0\\
0&0&2&12&8\\
4&2&0&8&8
\end{pmatrix},
\qquad
c=\left(\frac1{18},\frac1{16},\frac17,\frac1{22},\frac1{22}\right).
\tag{4.6}
\]
Consider the five-port observed block kernels
\[
H_{ac}(t)=c_aA_{ac}e^{-t},\qquad a,c\in\{1,\dots,5\}.
\tag{4.7}
\]
Then:

1. these kernels are generated by a valid finite block lift with
   \(Q=-I_5\), \(v_a(k)=c_aA_{ak}\), \(r_c(k)=\delta_{ck}\);
2. \(M(t)=D_c^{1/2}AD_c^{1/2}e^{-t}\) is Loewner completely monotone for
   all \(t\ge0\), so every derivative and block-Hankel test passes;
3. nevertheless no tight sequence of finite lifts exists: the infimum of
   \(\sigma_{\mathrm{cond}}\) is strictly positive.

Consequently, the converse of Theorem B1c is false in general, already for
five ports.

**Proof.** The row sums of \(A\) are \((18,16,7,22,22)\), so each row of
\(v_a(k)=c_aA_{ak}\) sums to one, and
\(\sum_c r_c(k)=1=-Q_{kk}\). Thus the displayed block data define a valid
lift and (4.7) follows directly.

For (2), \(A=VV^T\) with
\[
V=\begin{pmatrix}
-2&2&0\\-2&1&-1\\-1&-1&-1\\-2&-2&2\\-2&0&2
\end{pmatrix},
\]
so \(A\succeq0\) and \(A\) is entrywise nonnegative. Hence
\(M_0:=D_c^{1/2}AD_c^{1/2}\succeq0\) and \(M(t)=M_0e^{-t}\) is the Laplace
transform of the positive matrix measure \(M_0\delta_1\), i.e. Loewner
completely monotone.

For (3), let \(C_{\mathrm{Horn}}\) be the standard Horn copositive matrix
\[
C_{\mathrm{Horn}}=\begin{pmatrix}
1&-1&1&1&-1\\
-1&1&-1&1&1\\
1&-1&1&-1&1\\
1&1&-1&1&-1\\
-1&1&1&-1&1
\end{pmatrix}.
\]
It is copositive \cite{berman2003}, so
\(\langle C_{\mathrm{Horn}},BB^T\rangle\ge0\) for every entrywise
nonnegative \(B\ge0\). On the other hand,
\[
\langle C_{\mathrm{Horn}},A\rangle
=\sum_{i,j}(C_{\mathrm{Horn}})_{ij}A_{ij}=-3<0.
\]
Therefore \(A\) is not completely positive. Since positive diagonal
congruence preserves complete positivity, \(M_0\) is not completely
positive either. By Theorem B1d any tight sequence would force \(M_0\)
to be completely positive, contradiction. Hence a uniform positive gap
persists even though all Loewner/Hankel obstructions vanish. ∎

Thus the obstruction of Theorems B1-B1d is sharp in several classes, but
Loewner/Hankel positivity alone is not sufficient for a tight sequence.

#### Theorem B4e (Explicit gap in the five-port counterexample)

Embed the five-port block of Theorem B4d into the finite irreducible CTMC
with singleton port states \(1,\dots,5\) and hidden block \(D\) carrying the
five hidden states; from port \(a\) the chain enters hidden state \(k\) with
rate \(v_a(k)=c_aA_{ak}\), and hidden state \(k\) exits to port \(k\) with
rate \(1\). Then every finite Markov-renewal lift \(W'\) of the resulting
observed law satisfies
\[
\sigma_{\mathrm{cond}}(W')\ge\frac{19}{10000}=0.0019.
\tag{4.8}
\]
More precisely, the exact rational certificate gives
\(\sigma_{\mathrm{cond}}(W')\ge23987/12028500\approx0.001994\).

**Proof.** The stationary distribution of the embedded hidden CTMC is
\[
\pi_{\text{port }a}=\pi_{\text{hidden }a}=\frac{r_a}{170},\qquad
r=(18,16,7,22,22),
\]
so the observed flux from port \(a\) into \(D\) is \(J_{a,D}=r_a/170\).
Let \(\mathcal K(M)\) be the moment matrix of Theorem B1e with the single
nonnegative test function \(\phi_0=\mathbf 1_{[0,1]}\). Then
\[
\mathcal K(M)
=\left(\int_0^1 e^{-s}\,ds\right)^2M_0
=(1-e^{-1})^2M_0.
\]
By Theorem B1e, \(\mathcal K(S_n)\) is completely positive, so
\(\langle C_{\mathrm{Horn}},\mathcal K(S_n)\rangle\ge0\). On the other hand,
exact rational interval bounds on the five square roots in
\(\langle C_{\mathrm{Horn}},M_0\rangle\) give
\[
\langle C_{\mathrm{Horn}},M_0\rangle\le-\frac{83}{500}<0.
\]
For the error \(E=\mathcal K(M)-\mathcal K(S_n)\), the channel bounds
\(0\le H_{aa}-S_{n,aa}\le H_{aa}\mathrm{KL}_{aa}\) and, for \(A_{ab}>0\),
\(|M_{ab}-S_{n,ab}|\le\sqrt{r_a/r_b}\,H_{ab}\mathrm{KL}_{ab}\) (choosing
whichever orientation is convenient) imply, using the residual weights
\(J_{a,D}=r_a/170\),
\[
\bigl|\langle C_{\mathrm{Horn}},E\rangle\bigr|
\le33\,\sigma_{\mathrm{cond}}(W').
\]
Indeed, the diagonal coefficients are bounded by
\(170/r_a\le170/7<33\), and the off-diagonal coefficients by
\(340/\sqrt{r_ar_b}\le340/\sqrt{7\cdot16}<33\). Since
\(\langle C_{\mathrm{Horn}},\mathcal K(S_n)\rangle\ge0\), it follows that
\[
\sigma_{\mathrm{cond}}(W')\ge
\frac{(1-e^{-1})^2\cdot(83/500)}{33}.
\]
Using \(e>27/10\) gives \((1-e^{-1})^2>(17/27)^2=289/729\), so
\[
\sigma_{\mathrm{cond}}(W')\ge
\frac{289}{729}\cdot\frac{83}{500}\cdot\frac1{33}
=\frac{23987}{12028500}>\frac{19}{10000}.
\]
∎

#### Theorem B4f (Five-port counterexample with completely positive \(M(0)\))

Let \(A\) be the matrix in (4.6), let \(J\) be the \(5\times5\) all-ones
matrix, and put
\[
A':=A+\frac1{100}J,\qquad
r'_a:=\sum_{c=1}^{5}A'_{ac}=r_a+\frac1{20},\qquad
\beta_a:=1-\frac{r'_a}{100}.
\]
Define the five-port observed kernels
\[
H_{ac}(t)=\frac{A'_{ac}}{100}e^{-t}
+2\beta_a\delta_{ac}e^{-2t},
\qquad a,c\in\{1,\dots,5\}.
\]
Then:

1. the kernels are generated by a valid finite lift with ten hidden states,
   \(Q=\operatorname{diag}(-1,\dots,-1,-2,\dots,-2)\), entry vectors
   \[
   v_a(k)=\frac{A'_{ak}}{100}\quad(k=1,\dots,5),\qquad
   v_a(5+k)=\beta_a\delta_{ak}\quad(k=1,\dots,5),
   \]
   and exit vectors \(r_c(k)=\delta_{kc}\) for \(k=1,\dots,5\),
   \(r_c(5+k)=2\delta_{kc}\);
2. \(M(t)=H(t)\) is Loewner completely monotone:
   \[
   M(t)=\frac1{100}A'e^{-t}+\operatorname{diag}(2\beta_a)e^{-2t},
   \]
   and \(M(0)\) is completely positive (indeed strictly diagonally
   dominant);
3. nevertheless no tight sequence of finite lifts exists, although all
   derivative and block-Hankel tests on \(M\) pass.

**Proof.** For (1), each row of \(v_a\) sums to
\(r'_a/100+\beta_a=1\), each row of the exit matrix sums to
\(-Q_{kk}\in\{1,2\}\), and direct exponentiation gives the displayed
kernels.

For (2), \(A'=V_AV_A^T+\frac1{100}J\) is positive semidefinite and entrywise
positive, and every \(\beta_a>0\). Hence \(M(t)\) is the Laplace transform
of the positive matrix measure
\(\frac1{100}A'\delta_1+\operatorname{diag}(2\beta_a)\delta_2\), so it is
Loewner completely monotone. Since \(A\) and \(A'\) are symmetric, the
off-diagonal geometric means satisfy
\(M_{ac}=\sqrt{H_{ac}H_{ca}}=H_{ac}\), and \(M_{aa}=H_{aa}\), i.e. \(M=H\).
At \(t=0\),
\[
M(0)=\operatorname{diag}(\delta_a)
+\frac1{100}\sum_{a<c}A'_{ac}(e_a+e_c)(e_a+e_c)^T,
\]
where
\[
\delta_a=2\beta_a+\frac{2A'_{aa}-r'_a}{100}
=2-\frac{3r'_a-2A'_{aa}}{100}>0.
\]
Indeed \(\max_a(3r'_a-2A'_{aa})=50.13<200\), so \(\delta_a>1.49\). This is
an explicit nonnegative factorization, hence \(M(0)\) is completely
positive.

For (3), let \(C_{\mathrm{Horn}}\) be the Horn copositive matrix. Since
\(\langle C_{\mathrm{Horn}},A\rangle=-3\) and
\(\langle C_{\mathrm{Horn}},J\rangle=5\), we have
\(\langle C_{\mathrm{Horn}},A'\rangle=-59/20\). The diagonal of
\(C_{\mathrm{Horn}}\) is all ones, so
\[
\langle C_{\mathrm{Horn}},M(t)\rangle
=e^{-t}\Bigl(-\frac{59}{2000}+\frac{1659}{200}e^{-t}\Bigr).
\]
This is negative for every \(t>\log(16590/59)\). Thus \(M(t)\) is not
completely positive for large \(t\). Corollary B1f says that a tight
sequence would force \(M(t)\) to be completely positive at every time,
contradiction. ∎

Theorem B4f shows that Theorem B1d at \(t=0\) is strictly weaker than
complete positivity at all times: here \(M(0)\) is even diagonally dominant
and completely positive, Loewner complete monotonicity holds, and all
Hankel tests pass, yet the single-time obstruction at large time rules out a
tight sequence.

#### Theorem B4g (Explicit gap for the all-time counterexample)

For the observed law of Theorem B4f, every finite Markov-renewal lift \(W'\)
satisfies
\[
\sigma_{\mathrm{cond}}(W')\ge 2\cdot10^{-6}.
\]
The exact rational interval certificate in the accompanying artifact gives
\(\sigma_{\mathrm{cond}}(W')\ge2.4784\cdot10^{-6}\).

**Proof.** Use the single test function \(\phi_0=\mathbf 1_{[3,4]}\) in
Theorem B1e. Since \(M=H\), we have \(M_{ab}(t)=H_{ab}(t)\) and the channel
bounds give \(|M_{ab}-S_{n,ab}|\le H_{ab}\mathrm{KL}_{ab}\). With
\(a:=e^{-1}\) and \(K=K(M)\), we obtain
\[
\langle C_{\mathrm{Horn}},K\rangle
=-\frac{59}{2000}c_1+\frac{1659}{200}c_2,
\]
where
\[
c_1=\Bigl(\int_3^4e^{-s}\,ds\Bigr)^2=a^6(1-a)^2,\qquad
c_2=\Bigl(\int_3^4e^{-2s}\,ds\Bigr)^2=\frac14a^{12}(1-a^2)^2.
\]
The embedding lift of Theorem B4f has stationary port distribution
\(\pi_{\mathrm{port}\,a}=800/6341\) for all \(a\), so
\(J_{a,D}=800/6341\). Using
\[
\frac{1839}{5000}<e^{-1}<\frac{3679}{10000},
\]
we get the rigorous rational bounds
\[
c_1\ge
\Bigl(\frac{1839}{5000}\Bigr)^6
\Bigl(1-\frac{3679}{10000}\Bigr)^2,
\]
\[
c_2\le
\frac14\Bigl(\frac{3679}{10000}\Bigr)^{12}
\Bigl(1-\Bigl(\frac{1839}{5000}\Bigr)^2\Bigr)^2,
\]
and hence
\[
-\langle C_{\mathrm{Horn}},K\rangle
\ge1.9644722\cdot10^{-5}.
\]
The convolution \(\phi_0*\phi_0\) is bounded by \(1\), and
\(|(C_{\mathrm{Horn}})_{ab}|=1\), so the same error estimate as in
Theorem B4e yields
\[
\sigma_{\mathrm{cond}}(W')
\ge\frac{800}{6341}\cdot1.9644722\cdot10^{-5}
>2\cdot10^{-6}.
\]
∎

#### Theorem B4h (Multi-time CP obstruction beyond all-time pointwise CP)

Let \(A'=A+J/100\) with \(A,J\) as in Theorem B4f, let
\(r'_a=\sum_cA'_{ac}=r_a+1/20\), \(\alpha=4/25\), and
\[
\beta_a:=1-\frac{r'_a}{6250},\qquad
H_{ac}(t)=\beta_a\delta_{ac}e^{-t}
+\alpha A'_{ac}e^{-1000t},
\qquad a,c\in\{1,\dots,5\}.
\]
Then:

1. the kernels \(H_{ac}\) are generated by a valid finite lift with ten hidden
   states, \(Q=\operatorname{diag}(-1,\dots,-1,-1000,\dots,-1000)\), entry
   vectors
   \[
   v_a(k)=\beta_a\delta_{ak}\quad(k=1,\dots,5),\qquad
   v_a(5+k)=\frac{\alpha A'_{ak}}{1000}\quad(k=1,\dots,5),
   \]
   and exits \(r_c(k)=\delta_{kc}\), \(r_c(5+k)=1000\delta_{kc}\);
2. \(M(t)=H(t)=\operatorname{diag}(\beta_a)e^{-t}
   +\alpha A'e^{-1000t}\) is Loewner completely monotone and is
   completely positive for every \(t\ge0\);
3. nevertheless, there exist two nonnegative finite atomic test measures
   \(\phi_1,\phi_2\) for which the moment matrix \(\mathcal K(M)\) of
   Theorem B1e is not completely positive, so no tight sequence exists.

**Proof.** For (1), each row of \(v_a\) sums to
\(\beta_a+\alpha r'_a/1000=1-r'_a/6250+r'_a/6250=1\), and the exit rows sum
to \(-Q_{kk}\in\{1,1000\}\). Direct exponentiation gives the displayed
kernels. Since \(A'\) is symmetric, \(H\) is symmetric, so
\(M=H\); its spectral measure is
\(\operatorname{diag}(\beta_a)\delta_1+\alpha A'\delta_{1000}\), which is
positive semidefinite. Thus \(M\) is Loewner completely monotone.

For (2), write
\[
M(t)=e^{-t}\Bigl(\operatorname{diag}(\beta_a)
+\varepsilon\,\alpha A'\Bigr),\qquad \varepsilon=e^{-999t}\in[0,1].
\]
The diagonal matrix \(\operatorname{diag}(\beta_a)\) is completely positive.
The endpoint \(M(0)=\operatorname{diag}(\beta_a)+\alpha A'\) is strictly
diagonally dominant because its diagonal entry minus its off-diagonal row
sum equals
\[
\beta_a+\alpha(2A'_{aa}-r'_a)
\in\Bigl\{\frac{84039}{125000},\frac{44079}{125000},
\frac{104259}{125000},\frac{163959}{125000},
\frac{3959}{125000}\Bigr\},
\]
all positive. Hence \(M(0)\) is completely positive by the decomposition
\[
M(0)=\operatorname{diag}(\delta_a)
+\sum_{a<c}\alpha A'_{ac}(e_a+e_c)(e_a+e_c)^T,\qquad
\delta_a=\beta_a+\alpha(2A'_{aa}-r'_a)>0.
\]
The CP cone is convex, so every convex combination
\(\operatorname{diag}(\beta_a)+\varepsilon\alpha A'\), \(0\le\varepsilon\le1\),
is completely positive. Hence \(M(t)\) is completely positive for all
\(t\ge0\).

For (3), set
\[
T_1=\frac{\log(10/9)}{999},\qquad
T_2=\frac{\log 10}{999},\qquad
\phi_1=e^{T_1}\delta_{T_1},\qquad
\phi_2=e^{T_2}\delta_{T_2}.
\]
These are nonnegative compactly supported atomic measures, and
\[
\int e^{-s}\,d\phi_i(s)=1,\qquad
\int e^{-1000s}\,d\phi_1(s)=\frac9{10},\qquad
\int e^{-1000s}\,d\phi_2(s)=\frac1{10}.
\]
Thus, with \(u=(1,1)^T\) and \(v=(9/10,1/10)^T\),
\[
\mathcal K(M)=u u^T\otimes\operatorname{diag}(\beta_a)
+v v^T\otimes\alpha A'.
\]
Let \(P\) be the nonnegative \(5\times10\) matrix with ones in columns
\((4,8)\), \((3)\), \((2)\), \((1,5,7)\), \((0,6,9)\) of its five rows,
respectively, and zeros elsewhere (indices \(0,\dots,4\) correspond to
\(\phi_1\) and ports \(1,\dots,5\), while indices \(5,\dots,9\) correspond
to \(\phi_2\) and ports \(1,\dots,5\)). Direct exact arithmetic gives
\[
\bigl\langle C_{\mathrm{Horn}},\,P\,\mathcal K(M)\,P^T\bigr\rangle
=-\frac{4476}{15625}<0.
\]
If \(\mathcal K(M)\) were completely positive, then so would be
\(P\mathcal K(M)P^T\), contradicting copositivity of the Horn matrix. Hence
\(\mathcal K(M)\) is not completely positive, and Theorem B1e (in its finite
measure form) rules out any tight sequence. ∎

The three five-port examples now separate the obstruction hierarchy strictly:
Loewner complete monotonicity does not imply complete positivity of \(M(0)\)
(Theorem B4d); complete positivity of \(M(0)\) does not imply complete
positivity of \(M(t)\) at all times (Theorem B4f); and all-time pointwise
complete positivity does not imply the multi-time complete-positivity moment
condition of Theorem B1e (Theorem B4h).

#### Theorem B4i (Quantitative complete-positivity moment obstruction)

Let \(\phi_0,\dots,\phi_m\) be nonnegative compactly supported functions in
\(L^1(0,\infty)\), and let \(C\) be a symmetric copositive matrix of order
\((m+1)|I_D|\). Assume the phase-type kernels are positive on \((0,\infty)\)
and there exist constants \(r_{ab}>0\) such that
\[
M_{ab}(t)\le r_{ab}H_{ab}(t)
\qquad(a,b\in I_D,\ t>0),
\]
with \(r_{aa}=1\) (which is an identity). Define the convolutions
\[
W_{ij}(u):=(\phi_i*\phi_j)(u)
=\int_0^u\phi_i(s)\phi_j(u-s)\,ds
\]
and
\[
\Gamma(C,\phi):=
\max_{a\in I_D}\sup_{u\ge0}
\frac{1}{J_{a,D}}
\sum_{b\in I_D}\sum_{i,j=0}^m
\bigl|C_{(i,a),(j,b)}\bigr|\,r_{ab}\,W_{ij}(u).
\]
Then every finite Markov-renewal lift \(W'\) satisfies
\[
\sigma_{\mathrm{cond}}(W')\ge
\frac{\max\{0,-\langle C,\mathcal K(M)\rangle\}}{\Gamma(C,\phi)}.
\]
In particular, if \(\langle C,\mathcal K(M)\rangle<0\), then
\[
\sigma_{\mathrm{cond}}(W')\ge
\frac{-\langle C,\mathcal K(M)\rangle}{\Gamma(C,\phi)}>0.
\]
If the kernels are symmetric, \(H_{ac}=H_{ca}\), then \(M=H\) and one may take
\(r_{ab}=1\). The same statement holds for finite nonnegative compactly
supported test measures, with \(W_{ij}\) the convolution measure.

**Proof.** Put \(E=\mathcal K(M)-\mathcal K(S_n)\). From (3.8)-(3.9) and
\(1-\mathrm{BC}\le\mathrm{KL}\) we have, for all \(a,b\),
\[
0\le M_{ab}(t)-S_{n,ab}(t)\le M_{ab}(t)\mathrm{KL}_{ab}(t).
\]
Therefore
\[
\bigl|\langle C,E\rangle\bigr|
\le\sum_{i,j}\sum_{a,b}|C_{(i,a),(j,b)}|
\int_0^\infty\!\!\int_0^\infty
\phi_i(s)\phi_j(t)M_{ab}(s+t)\mathrm{KL}_{ab}(s+t)\,ds\,dt.
\]
Changing variables \(u=s+t\) and using \(M_{ab}\le r_{ab}H_{ab}\) and the
residual bound (2.2), we obtain
\[
\bigl|\langle C,E\rangle\bigr|
\le\sum_{a\in I_D}J_{a,D}
\int_0^\infty\!\!\sum_{b\in I_D}
H_{ab}(u)\mathrm{KL}_{ab}(u)
\left(\frac{1}{J_{a,D}}
\sum_{i,j}|C_{(i,a),(j,b)}|r_{ab}W_{ij}(u)\right)du
\le\Gamma(C,\phi)\,\sigma_{\mathrm{cond}}(W').
\]
Since \(\mathcal K(S_n)\) is completely positive, copositivity of \(C\) gives
\(0\le\langle C,\mathcal K(S_n)\rangle\). Writing
\(\Delta:=-\langle C,\mathcal K(M)\rangle>0\) and
\(\mathcal K(S_n)=\mathcal K(M)-E\), we get
\[
0\le-\Delta+\bigl|\langle C,E\rangle\bigr|
\le-\Delta+\Gamma(C,\phi)\sigma_{\mathrm{cond}}(W'),
\]
which proves the claim. The measure version follows by approximating the
measures with nonnegative \(L^1\) bumps and using closedness of the
completely positive cone. ∎

The single-test-function bounds of Theorems B4e and B4g are instances of
Theorem B4i with \(C=C_{\mathrm{Horn}}\) and
\(W_{00}=\phi_0*\phi_0\).

#### Theorem B4j (Stability of the CP moment bound under kernel perturbations)

In the setting of Theorem B4i, let \(\widetilde H,\widetilde M,\widetilde J\)
be perturbed observed data satisfying the same positivity assumptions, with
the same test functions and the same copositive witness \(C\). Assume
\[
|\widetilde M_{ab}(t)-M_{ab}(t)|\le\eta
\qquad(a,b\in I_D,\ t\ge0)
\]
on the supports of the convolutions \(W_{ij}\), and put
\[
\Lambda(C,\phi):=
\sum_{i,j=0}^m\sum_{a,b\in I_D}
\bigl|C_{(i,a),(j,b)}\bigr|
\left(\int_0^\infty\phi_i(s)\,ds\right)
\left(\int_0^\infty\phi_j(t)\,dt\right).
\]
Let \(\widetilde\Gamma\) be the constant of Theorem B4i computed from the
perturbed data. If
\[
\Delta:=-\langle C,\mathcal K(M)\rangle>\Lambda(C,\phi)\eta,
\]
then every finite Markov-renewal lift \(\widetilde W'\) of the perturbed
observed law satisfies
\[
\widetilde\sigma_{\mathrm{cond}}(\widetilde W')\ge
\frac{\Delta-\Lambda(C,\phi)\eta}{\widetilde\Gamma}>0.
\]

**Proof.** The elementary estimate
\[
\bigl|\langle C,\mathcal K(\widetilde M)-\mathcal K(M)\rangle\bigr|
\le\eta\Lambda(C,\phi)
\]
shows that
\[
-\langle C,\mathcal K(\widetilde M)\rangle
\ge\Delta-\Lambda(C,\phi)\eta>0.
\]
Applying Theorem B4i to the perturbed data gives the claim. ∎

#### Corollary B4k (Hidden dissipation with zero observed entropy production)

Under the assumptions of Theorem B4i, suppose that the observed process is
time-reversal symmetric, so that \(R_{\mathrm{obs}}=0\). If
\(\langle C,\mathcal K(M)\rangle<0\), then every finite lift satisfies
\[
\sigma_{\mathrm{hidden}}(W')
=\sigma_{\mathrm{cond}}(W')\ge
\frac{-\langle C,\mathcal K(M)\rangle}{\Gamma(C,\phi)}>0.
\]
Thus a time-reversal-symmetric observed semi-Markov law can still certify
strictly positive hidden entropy production from observed transition-time
statistics alone, even though all observed currents and the observed path KL
rate vanish.

#### Corollary B4l (Failure of the converse for every port count \(r\ge5\))

For every integer \(r\ge5\) there exists an \(r\)-port observed block
satisfying the support-symmetric assumptions of Theorem B1c for which
\(M(t)\) is Loewner completely monotone but no tight sequence exists. The same
direct-sum construction preserves the strict hierarchy of Theorems B4d, B4f
and B4h for every \(r\ge5\).

**Proof.** Take the five-port observed block of Theorem B4d on ports
\(1,\dots,5\) and add \(r-5\) trivial ports \(a=6,\dots,r\) with kernels
\(H_{aa}(t)=e^{-t}\) and \(H_{ac}\equiv0\) for \(c\ne a\). This is realized by
the block-diagonal hidden sub-generator consisting of the five hidden states
of Theorem B4d plus \(r-5\) diagonal states \(-1\), with unit entry and exit
rates on the additional ports. The resulting \(M(t)\) is block diagonal with
the five-port \(M_0e^{-t}\) in the first block. Since complete positivity is
inherited by principal submatrices, \(M(0)\) is not completely positive;
Theorem B1c/B1d rules out any tight sequence. Adding the already completely
positive scalar blocks does not repair the negative Horn witness, and the
same principal-submatrix argument applies to the multi-time moment matrix of
Theorem B4h. ∎

### 4.3 Spectral atoms and the four-port reduction

This subsection isolates what a counterexample must contain at the level of spectral atoms. Two rank-one atoms and entrywise-nonnegative atoms are harmless; for four ports the question reduces to \(4\times4\) copositive matrices. The proposed Diananda positivity route B4o motivates the partial atomic cases B4p-B4q, the decomposition analysis B4r-B4t, and is finally refuted by the explicit counterexample B4u in the next subsection.

#### Proposition B4m (Two rank-one spectral atoms always pass the CP moment tests)

Let
\[
M(t)=e^{-\lambda_1 t}u u^T+e^{-\lambda_2 t}v v^T,
\qquad \lambda_1<\lambda_2,\quad u_a\ge0,
\]
and assume \(M(t)\) is entrywise nonnegative for all \(t\ge0\). Then for every
finite family of nonnegative compactly supported test measures
\(\phi_0,\dots,\phi_m\), the multi-time moment matrix \(\mathcal K(M)\) of
Theorem B1e is completely positive. In particular, a multi-time CP obstruction
cannot be produced by two rank-one spectral modes, for any number of ports.

**Proof.** For each test index \(i\) set
\[
a_i^{(k)}:=\int_0^\infty e^{-\lambda_k s}\,d\phi_i(s)\ge0.
\]
Since \(\lambda_1<\lambda_2\) and the test measures are nonnegative,
\(a_i^{(1)}\ge a_i^{(2)}\ge0\). Define the vectors
\[
p_{i,a}:=a_i^{(1)}u_a\ge0,\qquad q_{i,a}:=a_i^{(2)}v_a,
\]
so that \(\mathcal K(M)=p\,p^T+q\,q^T=P P^T\), where \(P\) has columns
\(p,q\). If \(q\) is a scalar multiple of \(p\), the matrix is a positive
multiple of \(pp^T\) and hence CP. If all \(v_a\ge0\) or all \(v_a\le0\),
then \(q\ge0\) or \(-q\ge0\), and the decomposition is already a sum of two
nonnegative rank-one matrices.

It remains to consider the case where \(v\) has both signs. For \(a\) with
\(v_a>0\) and \(b\) with \(v_b<0\), entrywise nonnegativity of \(M(0)\)
gives \(u_au_b\ge v_a|v_b|>0\), hence \(u_a,u_b>0\). Put
\[
r_i:=\frac{a_i^{(2)}}{a_i^{(1)}}\in[0,1]
\quad(a_i^{(1)}>0),\qquad
r_{\max}:=\max_i r_i\le1
\]
(if \(r_{\max}=0\), then \(q=0\) and the claim is trivial). The nonnegative
vectors in \(S=\operatorname{span}\{p,q\}\) are those \( \alpha p+\beta q\)
for which, for every \(i,a\),
\[
\alpha u_a+\beta r_i v_a\ge0.
\]
For \(\alpha=1\), this restricts the slope \(\beta\) to an interval
\[
-s_*\le\beta\le m_*,
\]
where
\[
m_*:=\frac{\min_{v_a<0}u_a/|v_a|}{r_{\max}},\qquad
s_*:=\frac{\min_{v_a>0}u_a/v_a}{r_{\max}}.
\]
These are positive finite numbers because \(v\) has both signs. For any
\(a\) with \(v_a>0\) and \(b\) with \(v_b<0\), the inequality
\(u_au_b+v_av_b\ge0\) gives
\[
\frac{u_a}{v_a}\,\frac{u_b}{|v_b|}\ge1.
\]
Taking minima over positive and negative ports yields
\[
m_*s_*=\frac{\min_{v>0}(u_a/v_a)\min_{v<0}(u_b/|v_b|)}{r_{\max}^2}
\ge\frac1{r_{\max}^2}\ge1.
\]
Therefore the two boundary rays \((1,m_*)\) and \((1,-s_*)\) of the cone
\(S\cap\mathbb R_+^{(m+1)r}\) satisfy
\[
(1,m_*)\cdot(1,-s_*)=1-m_*s_*\le0.
\]
A convex cone in a two-dimensional real space whose two boundary rays make an
angle at least \(90^\circ\) contains an orthonormal pair of unit vectors
\(c_1,c_2\), both nonnegative in the basis \(p,q\). Let \(O\) have columns
\(c_1,c_2\). Then \(O\) is orthogonal and \(P O\ge0\), so
\[
\mathcal K(M)=P P^T=P O O^T P^T=(P O)(P O)^T
\]
is completely positive. ∎

The same conclusion holds in the special case \(|v_a|\le u_a\), where the
more elementary two-column factorization
\[
p\,p^T+q\,q^T
=\frac12\bigl[(p+q)(p+q)^T+(p-q)(p-q)^T\bigr]
\]
applies. In general one only has \(u_au_b+v_av_b\ge0\) for opposite signs,
and the cone-angle argument above is needed.

Proposition B4m shows that the simplest possible spectral mechanism for a
multi-time CP violation is already impossible at any port count. In
particular, for \(r=4\) a counterexample, if it exists, must involve at least
three spectral modes or genuinely non-rank-one signed spectral atoms.

#### Proposition B4n (Diananda reduction for four ports)

Assume \(r=4\) and let \(M(t)=\int_{(0,\infty)}e^{-\lambda t}\Sigma(d\lambda)\)
be a Loewner completely monotone matrix with \(\Sigma(d\lambda)\succeq0\).
For nonnegative test measures \(\phi_0,\dots,\phi_m\), put
\[
a_i(\lambda):=\int_0^\infty e^{-\lambda s}\,d\phi_i(s)\ge0,
\qquad i=0,\dots,m.
\]
For a symmetric copositive matrix \(C\) of order \(4(m+1)\), define the
\(4\times4\) matrix
\[
D_C(a)_{ab}:=\sum_{i,j=0}^m a_i a_j\,C_{(i,a),(j,b)}.
\]
Then
\[
\langle C,\mathcal K(M)\rangle
=\int_{(0,\infty)}\operatorname{tr}\!\bigl(D_C(a(\lambda))\Sigma(d\lambda)\bigr),
\]
and for every nonnegative \(z\in\mathbb R_+^4\),
\[
z^T D_C(a)z=(a\otimes z)^T C(a\otimes z)\ge0.
\]
Thus \(D_C(a)\) is a \(4\times4\) copositive matrix, and by Diananda's theorem
it decomposes as
\[
D_C(a)=P_C(a)+N_C(a),
\qquad P_C(a)\succeq0,\quad N_C(a)\ge0\ \text{entrywise}.
\]
The PSD part has nonnegative integral against the positive matrix measure
\(\Sigma\):
\[
\int\operatorname{tr}\!\bigl(P_C(a(\lambda))\Sigma(d\lambda)\bigr)\ge0.
\]
Consequently, the multi-time CP moment condition at \(r=4\) is equivalent to
the nonnegativity of the remaining nonnegative-part integral
\[
\int\operatorname{tr}\!\bigl(N_C(a(\lambda))\Sigma(d\lambda)\bigr)\ge0
\quad\text{for all copositive }C\text{ and all CM vectors }a.
\]
This is an exact reduction of the four-port CP question to the cone of
\(4\times4\) copositive matrices and its Diananda decomposition.

**Proof.** The identity is a rearrangement of the definition of
\(\mathcal K(M)\) and \(\Sigma\). For fixed \(a\) and \(z\ge0\),
\[
z^TD_C(a)z
=\sum_{i,j,a,b}a_i z_a\,C_{(i,a),(j,b)}\,a_j z_b
=(a\otimes z)^T C(a\otimes z)\ge0.
\]
Thus \(D_C(a)\) is \(4\times4\) copositive. By Diananda's theorem every
\(4\times4\) copositive matrix is a sum of a positive semidefinite and an
entrywise nonnegative matrix. The PSD term gives a nonnegative trace against
each positive semidefinite matrix \(\Sigma(d\lambda)\). ∎

The positivity of the \(N_C\)-term motivated Conjecture B4o. Both the
decomposition-independent strengthening below and the decomposition-free
form are false: Proposition B4u gives an explicit rational four-port
counterexample to the corrected decomposition-free form, and also supplies a
valid phase-type realization.

#### Conjecture B4o (Diananda positivity; refuted by Proposition B4u)

The proposed statement was: for every \(m\ge1\), every symmetric copositive
matrix \(C\) of order \(4(m+1)\), every vector \(a(\lambda)\in\mathbb R_+^{m+1}\)
of completely monotone functions, and every PSD matrix measure \(\Sigma\) on
\((0,\infty)\) whose Laplace transform \(M(t)\) is entrywise nonnegative,
\[
\int_{(0,\infty)}
\operatorname{tr}\!\bigl(D_C(a(\lambda))\Sigma(d\lambda)\bigr)\ge0,
\]
where \(D_C(a)_{ab}=\sum_{i,j=0}^m a_i(\lambda)a_j(\lambda)C_{(i,a),(j,b)}\).
The claim that this would make the multi-time CP moment condition automatic
for \(r\le4\) and force the minimal port threshold to be \(5\) is **false**
(Proposition B4u). A decomposition-independent strengthening, namely
\(\int\operatorname{tr}(N_C(a(\lambda))\Sigma(d\lambda))\ge0\) for every
Diananda decomposition, is also false (Proposition B4r below).

#### Proposition B4p (One arbitrary-rank spectral atom)

Let \(r\le4\) and suppose
\[
M(t)=e^{-\lambda_0 t}\Sigma,\qquad \lambda_0>0,\quad \Sigma\succeq0,
\]
is entrywise nonnegative for all \(t\ge0\) (equivalently \(\Sigma_{ab}\ge0\)).
Then for every finite family of nonnegative compactly supported test functions
(or finite nonnegative Borel test measures) the moment matrix \(\mathcal K(M)\)
of Theorem B1e is completely positive.

**Proof.** Put \(a_i:=\int_0^\infty e^{-\lambda_0 s}\phi_i(s)\,ds\ge0\). Then
\[
\mathcal K_{(i,a),(j,b)}
=a_i a_j\Sigma_{ab},
\qquad\text{i.e.}\qquad
\mathcal K=(aa^T)\otimes\Sigma .
\]
The matrix \(aa^T\) is completely positive (one nonnegative rank-one term).
The \(4\times4\) matrix \(\Sigma\) is doubly nonnegative: it is PSD and
entrywise nonnegative. By Diananda's theorem every doubly nonnegative
matrix of order \(4\) is completely positive, so \(\Sigma=\sum_\ell b_\ell b_\ell^T\)
with \(b_\ell\ge0\). Hence
\[
\mathcal K=\sum_\ell (a\otimes b_\ell)(a\otimes b_\ell)^T
\]
is a sum of nonnegative rank-one matrices, hence completely positive. ∎

#### Proposition B4q (Entrywise nonnegative atomic decompositions)

Let \(r\le4\) and let
\[
M(t)=\sum_{k=1}^{N}e^{-\lambda_k t}\Sigma_k,
\qquad \lambda_k>0,\quad \Sigma_k\succeq0,\quad \Sigma_k\ge0
\ \text{entrywise},
\]
be a finite sum of doubly nonnegative spectral atoms. Then
\(\mathcal K(M)\) is completely positive for every finite family of
nonnegative test functions or measures.

**Proof.** With \(a_i(\lambda_k):=\int_0^\infty e^{-\lambda_k s}\phi_i(s)\,ds\ge0\),
\[
\mathcal K(M)=\sum_{k=1}^{N}
\bigl(a(\lambda_k)a(\lambda_k)^T\bigr)\otimes\Sigma_k .
\]
For each \(k\), the matrix \(a(\lambda_k)a(\lambda_k)^T\) is completely positive,
and \(\Sigma_k\) is a \(4\times4\) doubly nonnegative matrix, hence completely
positive by Diananda's theorem. A Kronecker product of completely positive
matrices is completely positive by the tensor-product factorization above,
and the sum of completely positive matrices is completely positive. ∎

Combining Propositions B4m, B4p and B4q, an \(r=4\) counterexample must use
at least three spectral atoms and at least one sign-indefinite spectral atom
(one with a negative off-diagonal entry). Rank alone cannot replace this
spectral structure: the circulant \(5\times5\) matrix with diagonal
\(\varphi=(1+\sqrt5)/2\), entries \(1\) on a \(5\)-cycle and \(0\) otherwise
is doubly nonnegative of rank \(3\), yet its Horn functional equals
\(5\varphi-10<0\), so it is not completely positive. A proof of Conjecture B4o
therefore has to exploit the completely monotone/Laplace structure, not merely
double nonnegativity or low rank.

#### Proposition B4r (Diananda decomposition dependence)

The statement
\[
\int\operatorname{tr}\!\bigl(N_C(a(\lambda))\Sigma(d\lambda)\bigr)\ge0
\quad\text{for every choice of Diananda decomposition}
\]
is false, even though \(\mathcal K(M)\) is completely positive in the
counterexample below.

**Proof and explicit certificate.** Let \(C_8:=J_8-2A(C_8)\), where \(J_8\) is
the all-ones matrix and \(A(C_8)\) is the adjacency matrix of the \(8\)-cycle:
diagonal entries \(1\), entries \(-1\) on cycle edges, entries \(+1\) on all
other off-diagonal positions. With \(E=\sum_{i\text{ even}}x_i\) and
\(O=\sum_{i\text{ odd}}x_i\), for \(x\ge0\),
\[
x^TC_8x=(E+O)^2-4\sum_{i\sim j}x_ix_j
\ge (E+O)^2-4EO=(E-O)^2\ge0,
\]
because the cycle is bipartite. Thus \(C_8\) is copositive.

Take \(m=1\), test measures \(\phi_0=\delta_0\), \(\phi_1=\delta_1\), and
\(\lambda_1=\ln(4/3)\), \(\lambda_2=\ln(8/3)\). Then
\[
a(\lambda_1)=(1,3/4),\qquad a(\lambda_2)=(1,3/8).
\]
Let \(u=(1,1,1,1)^T\), \(v=(1,1,-1,-1)^T\), \(S_1=uu^T\), \(S_2=vv^T\), and
\[
\Sigma=\delta_{\lambda_1}S_1+\delta_{\lambda_2}S_2,\qquad
M(t)=(4/3)^{-t}S_1+(8/3)^{-t}S_2 .
\]
Every entry of \(M(t)\) is nonnegative for \(t\ge0\): diagonal and same-sign
entries are positive, while cross entries equal
\((4/3)^{-t}-(8/3)^{-t}\ge0\). Clearly \(M(t)\succeq0\). Moreover \(M\) is a
sum of two rank-one atoms with one nonnegative vector \(u\ge0\), so
Proposition B4m gives that \(\mathcal K(M)\) is completely positive.

For the two values of \(a\), the \(4\times4\) matrices
\(D_i:=D_{C_8}(a(\lambda_i))\) are
\[
D_1=\begin{pmatrix}
49/16&-1/16&49/16&1/16\\
-1/16&49/16&-1/16&49/16\\
49/16&-1/16&49/16&-1/16\\
1/16&49/16&-1/16&49/16
\end{pmatrix},\quad
D_2=\begin{pmatrix}
121/64&-25/64&121/64&25/64\\
-25/64&121/64&-25/64&121/64\\
121/64&-25/64&121/64&-25/64\\
25/64&121/64&-25/64&121/64
\end{pmatrix}.
\]
Set
\[
N_1=\frac1{1000}\begin{pmatrix}
0&0&32&32\\0&0&31&32\\32&31&0&0\\32&32&0&0
\end{pmatrix},\quad
N_2=\frac1{1000}\begin{pmatrix}
0&0&209&248\\0&0&176&209\\209&176&0&0\\248&209&0&0
\end{pmatrix},
\]
and \(P_i:=D_i-N_i\). Entrywise \(N_i\ge0\). Moreover all principal minors of
\(P_1\) and \(P_2\) are nonnegative (the smallest are
\(876499899/10^{12}\) and \(8636968337/(8\cdot10^{12})\), respectively;
verified in exact rational arithmetic), so \(P_1,P_2\succeq0\). Hence
\(D_i=P_i+N_i\) are valid Diananda decompositions. Yet
\[
\operatorname{tr}(N_1S_1)=\frac{127}{500},\qquad
\operatorname{tr}(N_2S_2)=-\frac{421}{250},
\]
and therefore
\[
\int\operatorname{tr}\!\bigl(N_C(a(\lambda))\Sigma(d\lambda)\bigr)
=\operatorname{tr}(N_1S_1)+\operatorname{tr}(N_2S_2)
=-\frac{143}{100}<0.
\]
The PSD parts compensate this negative contribution, so
\(\langle C_8,\mathcal K(M)\rangle=\int\operatorname{tr}(D_i\Sigma)\ge0\),
consistent with complete positivity of \(\mathcal K(M)\). Thus only the
decomposition-independent strengthening fails in this example; the
decomposition-free Conjecture B4o was still open at this point and is later
refuted by Proposition B4u. ∎

#### Proposition B4s (Block-Diananda sufficient condition)

Let \(C\) be a symmetric matrix of order \(4(m+1)\) and suppose there exist
symmetric matrices \(P,N\) of the same order such that
\[
C=P+N,\qquad N\ge0\ \text{entrywise},\qquad
D_P(a):=\sum_{i,j=0}^m a_i a_j P^{(ij)}\succeq0
\quad\text{for all }a\in\mathbb R_+^{m+1},
\]
where \(P^{(ij)}\) are the \(4\times4\) blocks of \(P\). Then for every CM
vector \(a(\lambda)\) and every PSD matrix measure \(\Sigma\) with entrywise
nonnegative \(M(t)\),
\[
\int_{(0,\infty)}\operatorname{tr}\!\bigl(D_C(a(\lambda))\Sigma(d\lambda)\bigr)\ge0.
\]
In particular, the decomposition-free Conjecture B4o holds for this \(C\).

**Proof.** Write \(D_C=D_P+D_N\). The entries of \(D_N(a)\) are
\[
D_N(a)_{ab}=\sum_{i,j=0}^m a_i(\lambda)a_j(\lambda)N_{(i,a),(j,b)},
\]
with all coefficients \(N_{(i,a),(j,b)}\ge0\). Products of nonnegative
completely monotone functions are completely monotone (they are Laplace
transforms of convolutions of nonnegative measures). Hence every function
\(\lambda\mapsto D_N(a(\lambda))_{ab}\) is nonnegative and completely
monotone. By Bernstein's theorem it has a representation
\[
D_N(a(\lambda))_{ab}=\int_0^\infty e^{-\lambda s}\,\mu_{ab}(ds),
\qquad \mu_{ab}\ge0.
\]
Therefore, using the definition \(M_{ab}(s)=\int e^{-\lambda s}\Sigma_{ab}(d\lambda)\),
\[
\int\operatorname{tr}\!\bigl(D_N(a(\lambda))\Sigma(d\lambda)\bigr)
=\sum_{a,b}\int_0^\infty M_{ab}(s)\,\mu_{ab}(ds)\ge0.
\]
The \(D_P\) term is nonnegative because \(D_P(a(\lambda))\succeq0\),
\(\Sigma(d\lambda)\succeq0\), and the trace of a product of PSD matrices is
nonnegative. Summing proves the claim. ∎

#### Corollary B4s.1 (The \(C_8\) witness satisfies the decomposition-free positivity)

For \(C_8\) of Proposition B4r there is a block-Diananda decomposition
satisfying Proposition B4s. With \(a=(x,y)\in\mathbb R_+^2\), define \(N(a)\)
by
\[
N(a)_{03}=N(a)_{30}=2(x^2+y^2),
\]
\[
N(a)_{01}=N(a)_{10}=N(a)_{02}=N(a)_{20}
=N(a)_{13}=N(a)_{31}=N(a)_{23}=N(a)_{32}=2xy,
\]
and all other entries zero. These entries are nonnegative quadratic polynomials
with nonnegative coefficients. For \(P(a):=D_{C_8}(a)-N(a)\), its eigenvalues
are
\[
4xy,\quad 0,\quad
2\bigl(x^2+xy+y^2\pm\sqrt{x^4+3x^2y^2+y^4}\bigr).
\]
The smaller of the last two is nonnegative because
\[
(x^2+xy+y^2)^2-(x^4+3x^2y^2+y^4)=2xy(x^2+y^2)\ge0.
\]
Thus \(P(a)\succeq0\) for all \(x,y\ge0\). The corresponding coefficient
matrix \(P\) is not PSD as an \(8\times8\) matrix; the block condition is
strictly weaker than \(P\succeq0\). By Proposition B4s, the \(N\)-integral for
this chosen decomposition is nonnegative for every admissible \(\Sigma\),
even though other Diananda decompositions can have negative \(N\)-integral as
shown in Proposition B4r.

#### Proposition B4t (Block-Diananda decomposition fails in general)

The block-Diananda decomposition of Proposition B4s does **not** exist for
every copositive matrix. In particular, for \(m=1,r=4\) there is a copositive
\(8\times8\) matrix \(C_0\) which admits no decomposition \(C_0=P+N\) with
\(N\ge0\) and \(D_P(a)\succeq0\) for all \(a\in\mathbb R_+^2\).

**Proof.** Let \(C_0\) be the \(5\times5\) Horn matrix padded by zeros to
order \(8\) (indices \(0,\dots,4\)). Since the Horn matrix is copositive and
principal embedding preserves copositivity, \(C_0\) is copositive. Define
\[
z_0=(-1.5815,-0.0557,-0.0700,-0.8483),\quad r_0=1.1438,
\]
\[
z_1=(1.3163,1.7341,0.6172,-0.5636),\quad r_1=0,
\]
\[
z_2=(0.4802,-0.7463,-1.9187,-1.2467),\quad r_2=0.1341,
\]
and set \(a_k=(1,r_k)\in\mathbb R_+^2\),
\[
w_k:=a_k\otimes z_k=(z_k,r_kz_k)^T\in\mathbb R^8,\qquad
X:=\sum_{k=0}^2 w_kw_k^T .
\]
Thus \(X\in K^*\cap\mathrm{NN}_8\): it is in the dual cone of block-PSD
matrices and it is entrywise nonnegative. Exact rational arithmetic (all
entries have denominator a power of \(10\)) gives
\[
X_{ij}\ge \frac{4047}{12500000}>0,
\qquad
\langle C_0,X\rangle
=-\frac{4814275623986347}{1250000000000000}<0.
\]
If \(C_0=P+N\) with \(N\ge0\) and \(D_P(a)\succeq0\) for all \(a\ge0\), then
\[
\langle P,X\rangle
=\sum_{k=0}^2(a_k\otimes z_k)^TP(a_k\otimes z_k)
=\sum_{k=0}^2 z_k^TD_P(a_k)z_k\ge0,
\]
and \(\langle N,X\rangle\ge0\) because both \(N,X\) are entrywise
nonnegative. Hence \(\langle C_0,X\rangle=\langle P,X\rangle+\langle N,X\rangle\ge0\),
contradicting the negative exact value above. Therefore \(C_0\) has no such
block-Diananda decomposition. ∎

This refutes the universal block-Diananda route B4t. Proposition B4s remains a
valid sufficient criterion for individual matrices such as \(C_8\), but it is
not necessary: Proposition B4u below gives a valid CM/Laplace moment matrix
with negative Horn functional and no block-Diananda witness.

### 4.4 Four-port counterexample and sharpness

With the atomic and copositive preparation in place, a minimal exact rational four-port counterexample is obtained with two PSD atoms and two test measures; the corollary records that both numbers and the presence of a sign-indefinite atom are necessary.

#### Proposition B4u (Exact rational counterexample at four ports)

Both the decomposition-free Conjecture B4o and the claim that the full
converse holds for \(r\le4\) are false. There is a valid four-port
phase-type block with a non-completely-positive multi-time moment matrix.

**Explicit rational matrix certificate.** Set
\[
S_1=\frac1{1000}\begin{pmatrix}
253&1&3&87\\ 1&62&115&61\\ 3&115&218&116\\ 87&61&116&92
\end{pmatrix},\quad
S_2=\frac1{1000}\begin{pmatrix}
208&151&-2&-86\\ 151&115&4&-60\\ -2&4&11&6\\ -86&-60&6&40
\end{pmatrix}.
\]
Exact rational arithmetic verifies that \(S_1,S_2\succeq0\),
\(S_1\ge0\) entrywise, and \(M_0:=S_1+S_2\ge0\) entrywise with
\(\min_{i,j}(S_1+S_2)_{ij}=1/1000\). Let
\[
M(t)=e^{-t}S_1+e^{-2t}S_2 .
\]
Then \(M(t)\succeq0\) and \(M(t)\ge0\) entrywise for all \(t\ge0\): this is
equivalent to \(S_1\ge0\) and \(S_1+S_2\ge0\) entrywise because every entry
of \(M(t)\) is an affine function of \(q=e^{-t}\in(0,1]\). Thus \(M\) is
Loewner completely monotone with PSD measure
\(\Sigma=\delta_{1}S_1+\delta_{2}S_2\) and is entrywise nonnegative.

Take test measures \(\phi_0=\delta_0\) and \(\phi_1=\delta_s\) with
\(s=\ln(4/3)\). Then
\[
a(\lambda_1)=(1,3/4),\qquad a(\lambda_2)=(1,9/16),
\]
so the multi-time moment matrix is
\[
K=\begin{pmatrix}
M(0)&M(s)\\ M(s)&M(2s)
\end{pmatrix},\qquad
M(s)=\frac34S_1+\frac9{16}S_2,\quad
M(2s)=\frac9{16}S_1+\frac{81}{256}S_2 .
\]
Every entry of \(K\) is positive and \(\min K_{ij}=1/1000\). Let \(C_0\) be
the \(5\times5\) Horn matrix padded by zeros to order \(8\). Exact rational
arithmetic gives
\[
\langle C_0,K\rangle=-\frac{93}{2000}<0,
\]
so \(K\) is not completely positive. This already refutes Conjecture B4o.

**Valid four-port phase-type realization.** Let \(\alpha=1/1000\),
\(P_1=\alpha M_0\), \(P_2=(1-\alpha)M_0\), \(D=S_1-P_1\ge0\), and
\[
c_i:=(P_1\mathbf1)_i+\frac12(D\mathbf1)_i>0,\qquad
B_{ij}:=\frac{D_{ij}}{2c_i}\ge0 .
\]
Define
\[
Q=\begin{pmatrix}-I_4&B\\0&-2I_4\end{pmatrix},\quad
V=\begin{pmatrix}\operatorname{diag}(c)&\frac12P_2\end{pmatrix},\quad
R=\begin{pmatrix}\operatorname{diag}(c)^{-1}P_1\\2I_4\end{pmatrix}.
\]
Direct computation gives \(V e^{tQ}R=e^{-t}S_1+e^{-2t}S_2=M(t)\), all
entries of \(V,R\) are nonnegative, \(Q\) has nonnegative off-diagonal
entries, and \(Q\mathbf1+R\mathbf1=0\) by the definition of \(c_i\).
Let \(s_a=(V\mathbf1)_a>0\) and \(V'_{a\cdot}=V_{a\cdot}/s_a\), so the
entry vectors \(v'_a\) sum to one. Then the valid phase-type kernels
\(H'_{ac}(t)=v'_a e^{tQ}r_c=M_{ac}(t)/s_a\) satisfy
\(H'_{ac}(t)>0\) for \(t>0\), \(H'_{aa}(0)>0\) and
\(H'_{ac}(0)H'_{ca}(0)>0\). Their symmetric tilt is
\[
M'(t)=D_sM(t)D_s,\qquad D_s=\operatorname{diag}(s_a^{-1/2}),
\]
and the moment matrix for the same two test measures is
\[
K'=(I_2\otimes D_s)\,K\,(I_2\otimes D_s).
\]
For the positive diagonal matrix \(D_{\mathrm{tot}}:=I_2\otimes D_s\), the
matrix \(C_0':=D_{\mathrm{tot}}^{-1}C_0D_{\mathrm{tot}}^{-1}\) is copositive
(positive diagonal congruence preserves copositivity) and
\[
\langle C_0',K'\rangle
=\langle C_0,K\rangle=-\frac{93}{2000}<0.
\]
Hence \(K'\) is not completely positive. By Theorem B1e no tight sequence of
finite lifts exists for this observed four-port semi-Markov law. Thus the full
converse fails already at \(r=4\), and the minimal port threshold is at most
\(4\). ∎

Consequently the open threshold question is now between two and three ports:
failure is proved for \(r\ge3\) by Proposition B4v below, while the case
\(r=2\) remains open.

#### Corollary B4u.1 (Sharpness of the four-port counterexample)

At \(r=4\) the counterexample of Proposition B4u is minimal in several
independent senses:

1. with one test measure (\(m=0\)), \(\mathcal K=M(0)\) is a \(4\times4\)
   doubly nonnegative matrix, hence completely positive by Diananda's
   theorem; thus at least two test measures are needed, and B4u uses exactly
   two;
2. with one arbitrary-rank spectral atom, \(\mathcal K\) is completely
   positive by Proposition B4p; thus at least two atoms are needed, and B4u
   uses exactly two;
3. with two rank-one atoms, \(\mathcal K\) is completely positive by
   Proposition B4m; with two entrywise-nonnegative PSD atoms it is completely
   positive by Proposition B4q. Hence at least one atom in B4u must be
   sign-indefinite (indeed \(S_2\) has negative off-diagonal entries).

Thus the minimal number of spectral atoms and the minimal number of test
measures for an \(r=4\) counterexample are both exactly two.

### 4.5 Three-port counterexample

A separate rational construction lowers the phase-type failure of the full converse to three ports.

#### Proposition B4v (Exact rational three-port counterexample)

The full converse fails already for three ports. There exist rational PSD
matrices
\[
S_1=\frac1{1000}\begin{pmatrix}
306&1&56\\1&454&83\\56&83&26
\end{pmatrix},\qquad
S_2=\frac1{1000}\begin{pmatrix}
45&66&-55\\66&100&-82\\-55&-82&69
\end{pmatrix},
\]
with \(S_1\ge0\) and \(S_1+S_2\ge0\) entrywise, such that
\(M(t)=e^{-t}S_1+e^{-2t}S_2\) is Loewner completely monotone and entrywise
nonnegative for all \(t\ge0\). Take three nonnegative test measures with
Laplace values at \(\lambda_1=1,\lambda_2=2\):
\[
a_i(1)=1,\qquad a_i(2)=q_i,\qquad q=(1,1/2,1/10).
\]
For example, take
\[
\phi_0=\delta_0,\qquad
\phi_1=\tfrac13\delta_0+\tfrac83\delta_{\ln4},\qquad
\phi_2=\tfrac1{19}\delta_0+\tfrac{360}{19}\delta_{\ln20}.
\]
Then \(K_{ij}=S_1+q_iq_jS_2\) for \(i,j=0,1,2\) has order \(9\), all entries
positive and \(\min K_{rs}=1/1000\). For \(C_0\) equal to the \(5\times5\)
Horn matrix embedded on the five index positions \((0,1,4,5,6)\) of \(K\)
(and zero elsewhere), exact rational arithmetic gives
\[
\langle C_0,K\rangle=-\frac7{250}<0,
\]
so \(K\) is not completely positive.

**Valid three-port phase-type realization.** Set \(\alpha=1/1000\),
\(P_1=\alpha(S_1+S_2)\), \(P_2=(1-\alpha)(S_1+S_2)\), \(D=S_1-P_1\ge0\),
\[
c_i=(P_1\mathbf1)_i+\frac12(D\mathbf1)_i>0,\qquad
B_{ij}=\frac{D_{ij}}{2c_i},
\]
and define the \(6\times6\) sub-generator, \(3\times6\) entry matrix and
\(6\times3\) exit matrix
\[
Q=\begin{pmatrix}-I_3&B\\0&-2I_3\end{pmatrix},\quad
V=\begin{pmatrix}\operatorname{diag}(c)&\frac12P_2\end{pmatrix},\quad
R=\begin{pmatrix}\operatorname{diag}(c)^{-1}P_1\\2I_3\end{pmatrix}.
\]
Then \(Q\mathbf1+R\mathbf1=0\), \(Q\) has nonnegative off-diagonal entries,
and \(Ve^{tQ}R=M(t)\). Normalizing rows of \(V\) by \(s_a=(V\mathbf1)_a>0\)
gives valid phase-type kernels \(H'_{ac}(t)=M_{ac}(t)/s_a\), a three-port
observed law, and a symmetric tilt \(M'=D_sMD_s\) with
\(D_s=\operatorname{diag}(s_a^{-1/2})\). The corresponding moment matrix
\[
K'=(I_3\otimes D_s)\,K\,(I_3\otimes D_s)
\]
is non-completely-positive: for the copositive positive-diagonal congruence
\(C_0'=(I_3\otimes D_s)^{-1}C_0(I_3\otimes D_s)^{-1}\) one has
\[
\langle C_0',K'\rangle=\langle C_0,K\rangle=-\frac7{250}<0.
\]
By Theorem B1e no tight sequence exists for this three-port law. Hence the
full converse for phase-type observed laws fails at \(r=3\), so its minimal
port threshold is at most \(3\). Proposition B4z below gives an exact
two-port matrix counterexample refuting the automatic CP moment condition at
\(r=2\), while the existence of a finite positive realization of that
two-port obstruction is a separate realization question. ∎

### 4.6 Two-port case: structured positive results and the exact answer

At two ports the obstruction is not automatic. The first two propositions identify two large classes that still pass (at most two rates, and the rate-ordered case). The proposed automaticity statement B4w is then refuted by an exact rational counterexample B4z on the interleaved three-atom pattern left open by B4y.

#### Proposition B4x (Two arbitrary PSD spectral atoms at two ports)

Let \(r=2\), \(\lambda_1<\lambda_2\), and let \(S,T\in\mathbb R^{2\times2}\)
be symmetric positive semidefinite. Suppose
\[
M(t)=e^{-\lambda_1t}S+e^{-\lambda_2t}T
\]
is entrywise nonnegative for all \(t\ge0\). Then for every finite family of
nonnegative compactly supported test measures (or functions), the multi-time
moment matrix \(\mathcal K(M)\) of Theorem B1e is completely positive.

**Proof.** Write \(M(t)=e^{-\lambda_1t}[S+xT]\) with
\(x=e^{-(\lambda_2-\lambda_1)t}\in(0,1]\). Entrywise positivity for all
\(t\ge0\) is therefore equivalent to
\[
S\ge0,\qquad S+T\ge0 \quad\text{entrywise},
\]
because \(x\) sweeps \((0,1]\), the value at \(x=1\) is \(M(0)\), and
\(S+xT=(1-x)S+x(S+T)\) for \(0\le x\le1\).

Let \(\phi_0,\dots,\phi_m\) be the test measures and put
\[
a_i:=\int_0^\infty e^{-\lambda_1s}\,d\phi_i(s)\ge
b_i:=\int_0^\infty e^{-\lambda_2s}\,d\phi_i(s)\ge0.
\]
Then
\[
\mathcal K(M)=aa^T\otimes S+bb^T\otimes T.
\]
Discarding indices \(i\) with \(a_i=0\) (for which \(b_i=0\) and the
corresponding rows and columns of \(\mathcal K\) vanish), assume \(a_i>0\)
and set
\[
r_i:=\frac{b_i}{a_i}\in[0,1],\qquad
r_-:=\min_i r_i,\qquad r_+:=\max_i r_i.
\]
If \(r_-=r_+=:r\), then \(b=ra\) and
\[
\mathcal K(M)=aa^T\otimes(S+r^2T).
\]
The \(2\times2\) matrix \(S+r^2T=(1-r^2)S+r^2(S+T)\) is PSD and entrywise
nonnegative, hence completely positive; since \(aa^T\) is completely
positive, so is \(\mathcal K(M)\).

Now assume \(\Delta:=r_+-r_->0\). Define the nonnegative vectors
\[
u_+:=r_+a-b\ge0,\qquad u_-:=b-r_-a\ge0,
\]
and \(W:=[u_+\otimes e_1,\ u_-\otimes e_1,\ u_+\otimes e_2,\ u_-\otimes e_2]
\in\mathbb R^{2(m+1)\times4}\), where \(e_1=(1,0)^T\), \(e_2=(0,1)^T\).
Let \(J_2:=\mathbf1_2\mathbf1_2^T\), \(\rho:=(r_-,r_+)^T\), and
\[
M_0:=\frac1{\Delta^2}\bigl(S\otimes J_2+T\otimes\rho\rho^T\bigr)
\in\mathbb R^{4\times4}.
\]
Using \(a=(u_++u_-)/\Delta\) and
\(b=(r_-u_++r_+u_-)/\Delta\), direct substitution gives
\[
\mathcal K(M)=W M_0 W^T.
\]
The matrix \(M_0\) is PSD as a sum of Kronecker products of PSD matrices. It
is also entrywise nonnegative. Indeed, its \((\alpha,\beta)\) block
\((\alpha,\beta\in\{1,2\})\) equals
\[
\frac1{\Delta^2}\bigl(s_{\alpha\beta}J_2+t_{\alpha\beta}\rho\rho^T\bigr).
\]
For \(\alpha=\beta\) both \(s_{\alpha\alpha}\) and \(t_{\alpha\alpha}\) are
nonnegative. For \(\alpha\ne\beta\) and \(t_{\alpha\beta}\ge0\) all entries
are nonnegative because \(s_{\alpha\beta}\ge0\). If \(t_{\alpha\beta}<0\),
then \(s_{\alpha\beta}\ge -t_{\alpha\beta}\) from \(S+T\ge0\), while every
entry of \(\rho\rho^T\) lies in \([0,1]\); hence every entry of the block is
at least
\[
\frac1{\Delta^2}\bigl(s_{\alpha\beta}+t_{\alpha\beta}\rho_i\rho_j\bigr)
\ge\frac{|t_{\alpha\beta}|}{\Delta^2}\bigl(1-\rho_i\rho_j\bigr)\ge0.
\]
Thus \(M_0\) is a \(4\times4\) doubly nonnegative matrix. By Diananda's
theorem \(M_0=CC^T\) for some entrywise nonnegative \(C\). Therefore
\[
\mathcal K(M)=(WC)(WC)^T
\]
with \(WC\ge0\), so \(\mathcal K(M)\) is completely positive. \(\square\)

Proposition B4x strengthens Proposition B4m at \(r=2\) from two rank-one
atoms to two atoms of arbitrary rank. It removes all two-rate spectral
counterexamples to two-port automaticity; any \(r=2\) counterexample to
Conjecture B4w must therefore use at least three distinct decay rates.

#### Proposition B4y (Rate-ordered sign principle at two ports)

Let \(r=2\) and let
\[
M(t)=\sum_{k=1}^N e^{-\lambda_k t}S_k,\qquad
S_k=\begin{pmatrix}\alpha_k&\gamma_k\\ \gamma_k&\beta_k\end{pmatrix}\succeq0,
\]
be a finite spectral sum with \(M(t)\) entrywise nonnegative for all
\(t\ge0\). Suppose that
\[
\lambda_j\le\lambda_k
\qquad\text{whenever }\gamma_j>0\text{ and }\gamma_k<0.
\]
Then \(\mathcal K(M)\) is completely positive for every finite family of
nonnegative test measures.

**Proof.** An atom with \(\gamma_k\ge0\) is a \(2\times2\) doubly nonnegative
matrix and therefore completely positive; its contribution to
\(\mathcal K(M)\) is completely positive by Proposition B4q. If there are no
atoms with \(\gamma_k<0\), the claim follows. Otherwise put
\[
p_j:=\gamma_j>0\ (j\in J_+),\qquad n_k:=-\gamma_k>0\ (k\in J_-).
\]
The \((1,2)\) entry of \(M(0)\) is nonnegative, so
\(\sum_{j\in J_+}p_j\ge\sum_{k\in J_-}n_k\). Choose \(x_{k,j}\ge0\) with
\[
\sum_{j\in J_+}x_{k,j}=n_k,\qquad
\sum_{k\in J_-}x_{k,j}\le p_j,
\]
and set
\[
t_{k,j}:=\frac{x_{k,j}}{n_k},\qquad
c_{k,j}:=\frac{x_{k,j}}{p_j}.
\]
Then \(\sum_j t_{k,j}=1\) and \(\sum_k c_{k,j}\le1\). Decompose
\[
M(t)=\sum_{j\in J_+}\Bigl(1-\sum_k c_{k,j}\Bigr)e^{-\lambda_jt}S_j
+\sum_{\gamma_k=0}e^{-\lambda_kt}S_k
+\sum_{j\in J_+,\ k\in J_-}M_{j,k}(t),
\]
where
\[
M_{j,k}(t):=c_{k,j}e^{-\lambda_jt}S_j+t_{k,j}e^{-\lambda_kt}S_k.
\]
Each \(M_{j,k}(t)\) is PSD, and its \((1,2)\) entry equals
\[
c_{k,j}p_je^{-\lambda_jt}-t_{k,j}n_ke^{-\lambda_kt}
=x_{k,j}\bigl(e^{-\lambda_jt}-e^{-\lambda_kt}\bigr)\ge0
\]
because \(\lambda_j\le\lambda_k\); its diagonal entries are nonnegative.
Hence \(M_{j,k}(t)\) is entrywise nonnegative. If \(\lambda_j<\lambda_k\),
Proposition B4x gives that \(\mathcal K(M_{j,k})\) is completely positive.
If \(\lambda_j=\lambda_k\), then
\(M_{j,k}(t)=e^{-\lambda_k t}(c_{k,j}S_j+t_{k,j}S_k)\) and the matrix in
parentheses is \(2\times2\) doubly nonnegative, hence completely positive;
its moment matrix is therefore completely positive as well. The remaining
terms in the displayed decomposition are completely positive by
Proposition B4q. Since the completely positive cone is convex and all
\(M_{j,k}\) are sums of PSD rank-one spectral atoms at no more than two
rates, the sum of their moment matrices is completely positive. \(\square\)

Proposition B4y shows that in any \(r=2\) counterexample to Conjecture B4w the
rates and signs must interleave: besides the slowest positive atom required
by the \(t\to\infty\) asymptotics, there must be at least one
entrywise-nonnegative atom faster than some sign-indefinite atom. Together
with Proposition B4x, this leaves the configuration ``positive slower,
negative intermediate, positive faster'' as the minimal unresolved pattern.

#### Conjecture B4w (Two-port automaticity; refuted by Proposition B4z)

The proposed statement was: for \(r=2\), every \(2\times2\) Loewner completely
monotone matrix \(M(t)\) with entrywise nonnegative values satisfies the
multi-time CP moment condition of Theorem B1e for every finite family of
nonnegative test functions/measures. If true, the minimal port threshold
would be exactly \(3\). Proposition B4z below gives an exact rational
counterexample, so the conjecture is false.

Before the counterexample was found, the conjecture was proved in two
structured cases (Propositions B4x and B4y) and supported by convex SDP
scans. A single test function is automatic for \(r=2\) since \(M(0)\) is
\(2\times2\) doubly nonnegative; for two test functions \(K\) is
\(4\times4\) doubly nonnegative hence completely positive for every
\(r\le4\). The counterexample uses three spectral atoms and four test
measures, in the interleaved pattern left open by Proposition B4y.

#### Proposition B4z (Exact rational two-port counterexample; B4w refuted)

The automatic multi-time CP moment property is false already at two ports.
Let
\[
w_0=(3710,160),\qquad w_1=(3098,-1456),\qquad w_2=(2317,3787),
\]
\[
S_k=w_kw_k^T\succeq0,\qquad
M(t)=e^{-t}S_0+e^{-2t}S_1+e^{-3t}S_2 .
\]
Then \(M\) is Loewner completely monotone and entrywise positive for all
\(t\ge0\), but for the four point-mass test measures
\[
\phi_i=\delta_{s_i},\qquad s_i:=i\ln(3/2),\qquad i=0,1,2,3,
\]
the \(8\times8\) multi-time moment matrix \(\mathcal K(M)\) is not completely
positive.

**Exact certificate.** The off-diagonal entries of the three atoms are
\[
(y_0,y_1,y_2)=(593600,-4510688,8774479),
\]
and
\[
y_1^2-4y_0y_2=-487816704256<0,\qquad y_2>0.
\]
Hence \(M_{12}(t)=y_0e^{-t}+y_1e^{-2t}+y_2e^{-3t}=e^{-t}P(e^{-t})\) with
\(P(x)=y_0+y_1x+y_2x^2>0\) for all \(x\in\mathbb R\); the diagonal entries are
nonnegative sums of decaying squares, so \(M(t)\ge0\) entrywise (and
\(M(t)\succeq0\)) for all \(t\ge0\). Put \(r:=2/3\). At the rates
\(\lambda=1,2,3\) the test-value vectors of the measures \(\phi_i\) are
\[
a^{(0)}=(1,r,r^2,r^3),\qquad
a^{(1)}=(1,r^2,r^4,r^6),\qquad
a^{(2)}=(1,r^3,r^6,r^9),
\]
and
\[
\mathcal K(M)=\sum_{k=0}^2 \bigl(a^{(k)}(a^{(k)})^T\bigr)\otimes S_k .
\]
Every entry of \(\mathcal K(M)\) is positive; its minimum entry equals
\(159939584/19683>0\).

Let \(G\) be the graph on \(\{0,\dots,7\}\) with edge set
\[
\{01,02,04,13,15,17,23,25,26,34,45,46,67\},
\]
and let \(C:=J_8-2A(G)\). The graph \(G\) is triangle-free, so \(C\) is
copositive. With
\[
D:=\operatorname{diag}(1,1,r,r,r^2,r^2,r^3,r^3)
\]
and \(C_D:=D^{-1}CD^{-1}\) (copositive by positive diagonal congruence),
exact rational arithmetic gives
\[
\langle C_D,\mathcal K(M)\rangle
=-\frac{3627109816}{59049}<0,
\]
while
\[
\operatorname{tr}\mathcal K(M)
=\frac{23259972811928618}{387420489}>0,
\qquad
\frac{\langle C_D,\mathcal K(M)\rangle}
{\operatorname{tr}\mathcal K(M)}
=-\frac{11898733751388}{11629986405964309}<0.
\]
Thus \(\mathcal K(M)\) is not completely positive. This refutes Conjecture
B4w. Since \(r=1\) is automatic, the minimal port count at which the
automatic multi-time CP moment property fails is exactly \(2\). \(\square\)

The arithmetic of Proposition B4z is reproduced by
`examples/project_b_b4w_r2_counterexample.py`
(`results/project_b/b4w_r2_counterexample.json`). The counterexample has the
minimal interleaved rate pattern predicted by Proposition B4y: a positive
slow atom (rate \(1\)), a sign-indefinite intermediate atom (rate \(2\)), and
a positive fast atom (rate \(3\)). It uses four test measures; three test
measures produce a \(6\times6\) moment matrix, where all extensive SDP scans
remained positive. The SDP search that located the certificate used the
necessary matrix-Hausdorff moment conditions and the copositive witness
\(C\) above; the rational certificate is independent of the numerical search.

## 5. Stability under perturbations

Let \(\Theta\ni\theta_0\) be a parameter domain and \(H_\theta\) a family of
observed semi-Markov laws with block kernels whose entries and derivatives
through the order used by a chosen principal minor depend continuously on
\(\theta\), and whose observed flux weights \(J_{a,D}(\theta)\) are positive
and continuous.

### Theorem B5 (Uniform gap on a parameter neighborhood)

Suppose that at \(\theta_0\) a derivative or block-Hankel principal minor of
\(M_{\theta_0}\) is strictly negative. Then there exist a neighborhood \(U\)
of \(\theta_0\) and a constant \(\Delta(U)>0\) such that every finite
Markov-renewal lift of every observed law with kernels \(H_\theta\),
\(\theta\in U\), satisfies
\[
\sigma_{\mathrm{cond}}(W')\ge\Delta(U).
\tag{5.1}
\]

**Proof.** Choose a compact neighbourhood \(\bar U\) on which the same
principal minor remains \(\le-\delta\) for some \(\delta>0\), by continuity.
Assume for contradiction that there are \(\theta_n\in U\) and lifts \(W_n'\)
with \(\sigma_{\mathrm{cond}}(W_n')\to0\). Passing to a subsequence,
\(\theta_n\to\theta_*\in\bar U\). The residual weights \(J_{a,D}(\theta_n)\)
and kernels stay positive and converge to their values at \(\theta_*\); the
proof of Theorem B1 applies uniformly along the sequence. In detail, (2.2)
gives vanishing channel KLs for a.e. \(t>0\) along a further subsequence;
Hellinger yields
\[
S_n(t)_{ac}\longrightarrow M_{\theta_*,ac}(t)
\qquad\text{for a.e. }t>0,
\]
and Helly selection with uniformly bounded masses gives Loewner complete
monotonicity of \(M_{\theta_*}\). This contradicts the negative principal
minor at \(\theta_*\). ∎

---

## 6. Application to the canonical blind-cycle block

For general canonical parameters \(a,b,c,d>0\), \(\rho>0\), \(\rho\ne1\), the
\(D\)-block has
\[
Q_D=\begin{pmatrix}-(c+\rho b)&c\\ \rho c&-(\rho c+\rho a+d)\end{pmatrix},\quad
v_A=\frac{(b,a)}{a+b},\quad v_B=(0,1),
\]
\[
r_A=(\rho b,\rho a),\qquad r_B=(0,d).
\]
Let \(M_{AB}(t)=\sqrt{H_{AB}(t)H_{BA}(t)}\) and consider the principal
submatrix of the order-1 block Hankel matrix on indices \((0,A),(0,B),(1,A)\).

### 6.1 Uniform gap for the whole canonical family

#### Theorem B7 (Uniform gap for the entire canonical family)

For every \(a,b,c,d>0\) and \(\rho>0\), \(\rho\ne1\), and for arbitrary
positive remaining canonical rates \(e,g,k\), every finite Markov-renewal
lift of the canonical observed law has a positive uniform gap:
\[
\inf_{W'}\bigl(\sigma_{\mathrm{hidden}}(W')-R_{\mathrm{obs}}\bigr)>0.
\tag{6.1}
\]
In particular, the default-parameter Theorem A19 of \cite{project_a} is a special case.

**Proof.** Direct differentiation of the displayed \(2\times2\) block gives
\[
\det\begin{pmatrix}
H_{AA}(0)&M_{AB}(0)&-H_{AA}'(0)\\
M_{AB}(0)&H_{BB}(0)&-M_{AB}'(0)\\
-H_{AA}'(0)&-M_{AB}'(0)&H_{AA}''(0)
\end{pmatrix}
=-\frac{b^2c^2d\,\rho^2(a^2+b^2)(\rho-1)^2}{4(a+b)^2}.
\tag{6.2}
\]
The right-hand side is strictly negative under the stated assumptions
because all factors are positive except for \((\rho-1)^2>0\) and the overall
minus sign. By Corollary B2, no sequence of finite lifts with
\(\sigma_{\mathrm{cond}}\to0\) exists, proving (6.1). ∎

The symbolic identity (6.2) and exact sample checks are recorded in
`results/project_b/canonical_family_certificate.json`; this subsumes the
original fourth-derivative determinant at the default point.

For the default parameters
\[
k=1,\ a=\tfrac{9}{10},\ b=\tfrac{1}{10},\ c=d=1,\ e=g=2\cdot10^{-4},\
\rho=10^{-4},
\]
one also has the simpler scalar certificate described next.
\[
H_{AA}(0)=\frac{41}{500000},\qquad
H_{AA}'(0)=-\frac{146029}{2000000000},\qquad
H_{AA}''(0)=\frac{320177013721}{5000000000000000}.
\]
Therefore the scalar diagonal Hankel minor is
\[
H_{AA}(0)H_{AA}''(0)-\bigl(H_{AA}'(0)\bigr)^2
=-\frac{25066932883}{312500000000000000000}<0.
\tag{6.3}
\]
By Corollary B3, the canonical observed law has a uniform positive gap for
all finite lifts. This gives a simpler scalar certificate than the original
matrix determinant of \cite{project_a}, which is still reproduced by the general matrix
API:
\[
\det\bigl((-1)^4M^{(4)}(0)\bigr)
=-\frac{19013141023389858065568655756875554259743}
{45000000000000000000000000000000000000000000000}<0.
\tag{6.4}
\]

### 6.2 Explicit canonical parameter box

#### Proposition B6 (Explicit canonical parameter box)

Let
\[
a\in[4/5,1],\quad b\in[1/10,1/5],\quad c\in[1,3/2],\quad
d\in[9/10,1],\quad \rho\in[10^{-4},10^{-3}],
\]
with arbitrary positive remaining canonical rates \(e,g,k\). Then
\(H_{AA}(0)H_{AA}''(0)-(H_{AA}'(0))^2<0\) everywhere on this box, and every
finite Markov-renewal lift of the corresponding canonical observed law has a
uniform positive gap above \(R_{\mathrm{obs}}\).

**Proof.** Write
\[
F_1=ac(a-b)+abd+\rho\bigl(ab(a-b+c)-b^2c\bigr),
\]
\[
F_2=ab(d-c)+\rho\bigl(a^2c+ab(a-b+c)\bigr)-b^2c.
\]
On the box, \(a-b\ge 3/5\), \(d-c\le0\), and
\[
F_1\ge \frac45\cdot1\cdot\frac35
+\frac45\cdot\frac1{10}\cdot\frac9{10}
-\frac1{1000}\Bigl(\frac15\Bigr)^2\frac32
=\frac{27597}{50000}>0,
\]
\[
F_2\le 0+\frac1{1000}\left(1^2\cdot\frac32
+1\cdot\frac15\left(1+\frac32\right)\right)
-\Bigl(\frac1{10}\Bigr)^2\cdot1
=-\frac1{125}<0.
\]
Since \(\rho^2/(a+b)^2>0\) and the scalar Hankel minor equals
\(\rho^2F_1F_2/(a+b)^2\), it is strictly negative. Corollary B3 applies. ∎

The exact bounds are reproduced in
`results/project_b/canonical_box_certificate.json`.

The scalar test is not universal. Symbolic differentiation gives
\[
H_{AA}(0)H_{AA}''(0)-\bigl(H_{AA}'(0)\bigr)^2
=\frac{\rho^2F_1F_2}{(a+b)^2},
\]
with
\[
F_1=a^2b\rho+a^2c-ab^2\rho+abc\rho-abc+abd-b^2c\rho,
\]
\[
F_2=a^2b\rho+a^2c\rho-ab^2\rho+abc\rho-abc+abd-b^2c.
\]
At \((a,b,c,d,\rho)=(1,1,1,2,\tfrac14)\) this minor is positive
(\(=1/64\)), and the second diagonal minor is
\(H_{BB}(0)H_{BB}''(0)-(H_{BB}'(0))^2=c^2d^2\rho=1>0\). In fact all matrix
derivative PSD tests \((-1)^kM^{(k)}(0)\succeq0\) pass through \(k=6\), yet
the block Hankel test at order 1 fails with exact principal minor
\(-9/1024\). Hence the full matrix block-Hankel criterion is essential and
is strictly stronger than termwise derivative positivity.

### 6.3 Quantitative moment bounds and matrix criteria

#### Theorem B8 (General quantitative moment obstruction)

Let \(a\in I_D\), let \(\phi_0,\dots,\phi_m\) be real compactly supported
functions in \(L^1(0,\infty)\), and define
\[
G_{ij}=\int_0^\infty\!\!\int_0^\infty
\phi_i(s)\phi_j(t)\,H_{aa}(s+t)\,ds\,dt,
\]
\[
M_{ij}=\sup_{u\ge0}\int_0^u
|\phi_i(s)\phi_j(u-s)|\,ds.
\]
If \(G\) has a negative eigenvalue \(-\mu<0\) (i.e.
\(\mu=-\lambda_{\min}(G)>0\)), then every finite Markov-renewal lift \(W'\)
satisfies
\[
\sigma_{\mathrm{cond}}(W')\ge
\frac{J_{a,D}\,\mu}
{\sqrt{\sum_{i,j=0}^{m}M_{ij}^{2}}}.
\tag{6.5}
\]

**Proof.** Define \(G^{(n)}\) by replacing \(H_{aa}\) by \(S_{n,aa}\) in the
definition of \(G\). Since
\(S_{n,aa}(t)=u_{n,a}^{T}e^{tQ_n(-1/2)}u_{n,a}\) is a Laplace transform of a
positive measure by (3.6)-(3.7), for every vector \(c\in\mathbb R^{m+1}\)
\[
\sum_{i,j}c_ic_jG^{(n)}_{ij}
=\int_{[0,\infty)}
\Bigl(\sum_i c_i\int_0^\infty\phi_i(s)e^{-\lambda s}ds\Bigr)^2
\,d\nu_{n,a}(\lambda)\ge0,
\]
so \(G^{(n)}\succeq0\). By (3.8) and the Hellinger bound,
\(0\le H_{aa}(t)-S_{n,aa}(t)\le
H_{aa}(t)\,\mathrm{KL}_{aa}(t)\). Hence, with
\(E_{ij}=G_{ij}-G^{(n)}_{ij}\),
\[
|E_{ij}|\le M_{ij}R,\qquad
R:=\int_0^\infty H_{aa}(t)\,\mathrm{KL}_{aa}(t)\,dt.
\]
Therefore \(\|E\|_2\le\|E\|_F\le
R\sqrt{\sum_{i,j}M_{ij}^2}\). If \(G^{(n)}\succeq0\), then
\[
0\le\lambda_{\min}(G^{(n)})
\le\lambda_{\min}(G)+\|E\|_2
=-\mu+\|E\|_2,
\]
so \(R\ge\mu/\sqrt{\sum_{i,j}M_{ij}^{2}}\). Applying (2.2) to the channel
\(a\to D\to a\) gives \(\sigma_{\mathrm{cond}}(W')\ge J_{a,D}R\), which is
(6.5). ∎

#### Theorem B9 (Explicit dimension-free lower bound for the default model)

At the default canonical parameters, every finite Markov-renewal lift
\(W'\) satisfies the explicit dimension-free bound
\[
\sigma_{\mathrm{hidden}}(W')-R_{\mathrm{obs}}
=\sigma_{\mathrm{cond}}(W')\ge 1.4\cdot 10^{-8}.
\tag{6.6}
\]
More precisely, the exact rational certificate gives
\(\sigma_{\mathrm{cond}}(W')\ge 1.46213\cdot 10^{-8}\).

**Proof.** Let \(f(t)=H_{AA}(t)\) and let
\(\mathrm{KL}_{AA}(t)=\mathrm{KL}(P_{AA,t}\|P_{AA,t}^{R})\). From (3.8),
the Hellinger bound \(1-\mathrm{BC}\le\mathrm{KL}\), and
\(\mathrm{BC}\le1\),
\[
0\le f(t)-S_{n,AA}(t)\le f(t)\,\mathrm{KL}_{AA}(t),
\qquad t>0.
\tag{6.7}
\]
Let \(\phi_0=\mathbf 1_{[0,1]}\) and \(\phi_1=\mathbf 1_{[1,2]}\), and define
\[
G_{ij}=\int_0^\infty\int_0^\infty
\phi_i(s)\phi_j(t)\,f(s+t)\,ds\,dt,\qquad i,j\in\{0,1\}.
\tag{6.8}
\]
Because \(S_{n,AA}(t)=\int e^{-t\lambda}\,d\nu_{n,A}(\lambda)\) is a Laplace
transform of a positive measure, the analogous matrix \(G_n\) built from
\(S_{n,AA}\) is positive semidefinite. Put
\(R=\int_0^\infty f(t)\mathrm{KL}_{AA}(t)\,dt\). Since
\(\sup_u(\phi_i*\phi_j)(u)=1\) and (6.7) holds,
\[
0\le (G-G_n)_{ij}\le R\qquad(i,j\in\{0,1\}).
\tag{6.9}
\]
Write \(G=\begin{pmatrix}a&b\\b&c\end{pmatrix}\) and
\(G_n=G-E\). Exact Taylor integration of
\(f(t)=\sum_{k=0}^{N} h_k t^k/k!\) with \(N=80\), using
\(\|Q_D\|_\infty=200001/100000\), \(4\|Q_D\|_\infty<9\),
\(e^9<3^9<20000\) and \(\|r_A\|_1=10^{-4}\), gives rational intervals
\[
a\in[a_{\mathrm{lo}},a_{\mathrm{hi}}],\quad
b\in[b_{\mathrm{lo}},b_{\mathrm{hi}}],\quad
c\in[c_{\mathrm{lo}},c_{\mathrm{hi}}],
\]
with remainder at most
\(\varepsilon=2\cdot 9^{81}/81!\approx6.78\cdot10^{-44}\).
If \(G_n\succeq0\), then \(\det G_n\ge0\); for \(R<b_{\mathrm{lo}}\) this
implies
\[
0\le\det G_n
=(a-E_{00})(c-E_{11})-(b-E_{01})^2
\le a_{\mathrm{hi}}c_{\mathrm{hi}}
-(b_{\mathrm{lo}}-R)^2.
\tag{6.10}
\]
Taking a rational upper bound \(s\ge\sqrt{a_{\mathrm{hi}}c_{\mathrm{hi}}}\)
therefore yields \(R\ge
b_{\mathrm{lo}}-s\approx5.99522\cdot10^{-8}\); the case
\(R\ge b_{\mathrm{lo}}\) is even larger. Finally, the residual
decomposition (2.2) applied to the canonical \(D\)-block gives
\[
\sigma_{\mathrm{cond}}(W')\ge J_{A,D}R,
\tag{6.11}
\]
where \(J_{A,D}\approx0.24388358\) is the exact stationary flux from block
\(A\) into \(D\). Hence
\(\sigma_{\mathrm{cond}}(W')\ge1.46213\cdot10^{-8}>1.4\cdot10^{-8}\). ∎

The exact rational bounds and all intermediate intervals are recorded in
`results/project_b/explicit_gap_certificate.json`.

#### Theorem B10 (Matrix-valued quantitative moment obstruction)

Let \(\phi_0,\dots,\phi_m\) be real compactly supported functions in
\(L^1(0,\infty)\), and form the block matrix \(\mathcal G\) of size
\((m+1)|I_D|\) with entries
\[
\mathcal G_{(i,a),(j,b)}
=\int_0^\infty\!\!\int_0^\infty
\phi_i(s)\phi_j(t)M_{ab}(s+t)\,ds\,dt .
\]
Let
\[
c_{ij}=\sup_{u\ge0}\int_0^u|\phi_i(s)\phi_j(u-s)|\,ds,\qquad
c_{\max}=\max_{i,j}c_{ij}.
\]
For each unordered port pair \(\{a,b\}\) choose an orientation \(a<b\) and
let \(K_{ab}\) be an upper bound for \(M_{ab}(t)/H_{ab}(t)\) on the time
support of the test functions; put \(K_{\max}=\max_{a<b}K_{ab}\) (with
\(K_{\max}=0\) for one port) and
\(J_{\min}=\min_{a\in I_D}J_{a,D}\). If \(\mathcal G\) has a negative
eigenvalue \(-\mu<0\), then every finite Markov-renewal lift \(W'\) satisfies
\[
\sigma_{\mathrm{cond}}(W')\ge
\frac{J_{\min}\,\mu}
{(m+1)c_{\max}\max(1,\sqrt2\,K_{\max})}.
\tag{6.12}
\]

**Proof.** Let \(\mathcal G^{(n)}\) be obtained from \(\mathcal G\) by
replacing \(M\) by \(S_n\). Since \(S_n(t)=\int e^{-t\lambda}\,d\Sigma_n(\lambda)\)
for a positive semidefinite matrix measure \(\Sigma_n\), the block matrix
\(\mathcal G^{(n)}\) is positive semidefinite. Set
\(E=\mathcal G-\mathcal G^{(n)}\). For diagonal ports \(a=a\),
\(|E_{(i,a),(j,a)}|\le c_{ij}R_{aa}\) with
\(R_{aa}=\int_0^\infty H_{aa}\mathrm{KL}_{aa}\,dt\). For an unordered pair
\(a<b\), both ordered big-matrix entries are bounded by
\(c_{ij}K_{ab}R_{ab}\) with \(R_{ab}=\int_0^\infty H_{ab}\mathrm{KL}_{ab}\,dt\),
because \(M_{ab}-S_{n,ab}\le M_{ab}\mathrm{KL}_{ab}\). Hence
\[
\|E\|_F^2\le
\sum_{i,j}c_{ij}^2
\Bigl(\sum_a R_{aa}^2+2\sum_{a<b}K_{ab}^2R_{ab}^2\Bigr).
\]
Using \(c_{ij}\le c_{\max}\) and
\(\bigl(\sum_a R_{aa}^2+2\sum_{a<b}K_{ab}^2R_{ab}^2\bigr)^{1/2}
\le\max(1,\sqrt2 K_{\max})\sum_{a\le b}R_{ab}\), we get
\[
\|E\|_2\le\|E\|_F\le
(m+1)c_{\max}\max(1,\sqrt2 K_{\max})\sum_{a\le b}R_{ab}.
\]
The residual decomposition (2.2) gives
\(\sigma_{\mathrm{cond}}(W')\ge J_{\min}\sum_{a\le b}R_{ab}\) because all
remaining channels contribute nonnegatively. If \(\mathcal G^{(n)}\succeq0\),
then
\(0\le\lambda_{\min}(\mathcal G^{(n)})\le-\mu+\|E\|_2\), which yields
(6.12). ∎

#### Theorem B11 (Explicit non-default two-port bound via the matrix criterion)

Consider the canonical parameters
\[
(a,b,c,d,\rho,k,e,g)=\left(1,1,1,2,\tfrac14,1,1,1\right).
\tag{6.13}
\]
At this point both diagonal scalar kernels pass the order-1 Hankel test and
all matrix derivative PSD tests through order \(6\) pass, but the matrix
moment criterion detects a gap:
\[
\sigma_{\mathrm{cond}}(W')\ge 8.72429\cdot10^{-5}>8\cdot10^{-5}
\tag{6.14}
\]
for every finite Markov-renewal lift \(W'\).

**Proof.** Apply Theorem B10 with \(m=1\),
\(\phi_0=\mathbf 1_{[0,1/2]}\), \(\phi_1=\mathbf 1_{[1/2,1]}\), so
\(c_{\max}=1/2\). Exact rational Taylor enclosures at order \(N=50\) give
\(K_{AB}\le0.50377542<1\) (hence \(\max(1,\sqrt2K)=1\)), a negative
Rayleigh quotient for the rational test vector
\[
v=(543,119,-326,-765)/1000
\]
with \(\mu\ge0.0005182364\), and positive observed fluxes
\(J_{A,D},J_{B,D}\) with
\(J_{\min}\approx0.16834593\). Substituting these bounds into (6.12) gives
\(\sigma_{\mathrm{cond}}(W')\ge 8.7242995\cdot10^{-5}\). ∎

The exact rational certificate is produced by
`examples/project_b_multiport_explicit_certificate.py` and stored in
`results/project_b/multiport_explicit_certificate.json`.

---

## 7. A three-port example beyond the blind cycle

Take a hidden block with two states and three observed ports, with
\[
Q=\begin{pmatrix}-1&1/4\\ 1/4&-1\end{pmatrix},\quad
V=\begin{pmatrix}1/2&1/2\\ 1/8&7/8\\ 1/4&3/4\end{pmatrix},\quad
R=\begin{pmatrix}1/4&1/4&1/4\\ 1/16&5/16&3/8\end{pmatrix}.
\tag{7.1}
\]
All entries of \(V,R\) are positive, \(V\mathbf 1=\mathbf 1\), and
\(Q\mathbf 1+R\mathbf 1=0\). Since \(Q\) is symmetric with eigenvectors
\((1,1)\) and \((1,-1)\), every diagonal kernel is a positive mixture of
\(e^{-(1+1/4)t}\) and \(e^{-(1-1/4)t}\): for each port with entry
\(v=(v_0,v_1)\) and exit \(r=(r_0,r_1)\), the spectral coefficients are
\[
c_+=\frac{r_0+r_1}{2}>0,\qquad
c_-=\frac{(v_0-v_1)(r_0-r_1)}{2}\ge0.
\]
Thus all three diagonal kernels are completely monotone. Nevertheless the
ports-(1,2) principal minor of \(M(0)\) equals
\[
\det M_{\{1,2\}}(0)=-\frac{1}{512}<0.
\tag{7.2}
\]
By Corollary B2 the observed law has a uniform positive gap above
\(R_{\mathrm{obs}}\).

The block embeds in the concrete five-state hidden generator
\[
W=\begin{pmatrix}
-3&1&1&1/2&1/2\\
1&-3&1&1/8&7/8\\
1&1&-3&1/4&3/4\\
1/4&1/4&1/4&-1&1/4\\
1/16&5/16&3/8&1/4&-1
\end{pmatrix}
\tag{7.3}
\]
with observed partition \(\{\{1\},\{2\},\{3\},\{4,5\}\}\). Numeric evaluation
gives \(R_{\mathrm{obs}}\approx0.0480553\),
\(\sigma_{\mathrm{hidden}}\approx0.1186565\), residual
\(\approx0.0706012\). This example is not a perturbation of the canonical
two-port block and shows that the obstruction genuinely applies to broader
observed semi-Markov laws.

---

## 8. Physical interpretation and thermodynamic inference workflow

### 8.1 Thermodynamic meaning of the tests

The identity \(\sigma_{\mathrm{hidden}}=R_{\mathrm{obs}}+\sigma_{\mathrm{cond}}\)
splits dissipation into the part visible in observed semi-Markov path
statistics and the part hidden inside blocks. The matrix
\[
M_{ac}(t)=\sqrt{H_{ac}(t)H_{ca}(t)}
\]
is the geometric mean of the forward and reverse channel kernels; it measures
the maximal time-reversal overlap of the hidden bridge laws. Loewner complete
monotonicity of \(M\) is the matrix Hausdorff--Bernstein--Widder condition:
the hidden relaxation dynamics must be a positive superposition of
exponential modes. A violation means that the observed dwell-time and
transition-time statistics require a negative spectral weight and therefore
cannot be produced by any finite Markov-renewal lift with
\(\sigma_{\mathrm{cond}}\to0\).

Complete positivity is the next physical layer: each spectral coefficient of
\(M\) must be a Gram matrix of nonnegative hidden pathway weights, not merely
a positive semidefinite matrix. The three five-port examples admit a direct
physical reading:

- Theorem B4d is **static pathway frustration**: instantaneous channel
  correlations cannot be decomposed into nonnegative hidden pathways.
- Theorem B4f is **time-dependent mode inversion**: the instantaneous matrix
  is completely positive at short times but loses this property at long
  times as a faster hidden mode changes the balance.
- Theorem B4h is **multi-window correlation frustration**: every time slice is
  completely positive, but comparing two different waiting-time windows
  exposes incompatible hidden pathway weights.

Thus the hierarchy
\[
\text{Loewner CM}\supsetneq \text{all-time CP}\supsetneq
\text{multi-time CP moment}
\]
is a hierarchy of physically distinct observable signatures of hidden
dissipation, not only a sequence of algebraic strengthenings. In particular,
the observed currents alone can vanish while the obstruction still certifies
hidden entropy production beyond \(R_{\mathrm{obs}}\).

### 8.2 Observable inference protocol

The tests use only the stationary observed semi-Markov law: the transition-time
kernels \(H_{ac}(t)\) between incident observed blocks and the stationary
fluxes \(J_{a,D}\). No hidden dimension, hidden rates, or hidden steady state
are assumed.

1. **Estimate the observed block kernels.** From a stationary trajectory (or
   from a fitted semi-Markov model), estimate \(H_{ac}(t)\) for all incident
   channels and the fluxes \(J_{a,D}\). In practice one fits phase-type or
   exponential mixtures on a finite time grid.

2. **Test Loewner complete monotonicity.** Form \(M(t)\) from the estimated
   kernels and check derivative matrices \((-1)^kM^{(k)}(t_0)\) and block
   Hankel matrices of derivatives. A negative principal minor, with a margin
   exceeding the statistical uncertainty, rejects saturation. The stability
   Theorem B5 gives the required perturbation margin.

3. **Test complete positivity at a fixed time.** Apply a copositive witness
   (for example the Horn matrix on the five active ports) to \(M(0)\) or to
   \(M(t)\) at a selected time. This detects static frustration and is the
   cheapest test beyond Loewner positivity.

4. **Test the multi-time moment condition.** Choose a small number of
   experimentally accessible nonnegative test windows \(\phi_0,\dots,\phi_m\)
   and form the block moment matrix
   \(\mathcal K(M)\) of Theorem B1e. A copositive witness with
   \(\langle C,\mathcal K(M)\rangle<0\) certifies that the observed dynamics
   cannot be a tight renewal limit even if every time slice passes step 3.

5. **Convert the witness into a physical bound.** Apply Theorem B4i (or
   Theorem B10 for a PSD witness) with the observed fluxes to obtain
   \[
   \sigma_{\mathrm{hidden}}(W')\ge R_{\mathrm{obs}}
   +\frac{-\langle C,\mathcal K(M)\rangle}{\Gamma(C,\phi)}.
   \]
   The bound is dimension-free and model-independent.

If all tests pass, one cannot conclude that a tight realization exists: the
converse fails (Theorem B4d) and positive-realization constraints may still
obstruct saturation. Passing the tests is therefore a necessary condition,
not a certificate of hidden Markovianity.

### 8.3 Finite-affinity five-site ring benchmark

To illustrate the protocol beyond the infinite-affinity counterexamples, we
regularize the five-port block of Theorem B4d by assigning a positive reverse
rate \(\varepsilon=0.05\) to every nonzero edge that previously had no
reverse. The resulting ten-state hidden CTMC (five observed ports and five
hidden mediator states) has finite affinity and finite entropy production,
and the observed partition consists of the five singleton port states and the
five-state hidden block \(D\).

Exact evaluation of the embedded CTMC gives:
\[
\sigma_{\mathrm{hidden}}\approx0.64765,\qquad
R_{\mathrm{obs}}\approx0.004046,\qquad
\sigma_{\mathrm{cond}}\approx0.64360.
\]
Thus the observed semi-Markov rate captures less than \(1\%\) of the true
hidden dissipation. The diagnostic already detects a strong incompatibility:
\[
M(0)\text{ has a negative eigenvalue }\approx-0.00207,
\qquad
\langle C_{\mathrm{Horn}},M(0)\rangle\approx-0.09015.
\]
Applying the quantitative CP-moment bound of Theorem B4i with the single
window \(\phi_0=\mathbf 1_{[0,1]}\) gives
\[
\Delta=-\langle C_{\mathrm{Horn}},\mathcal K(M)\rangle\approx0.03069,
\qquad
\Gamma(C_{\mathrm{Horn}},\phi_0)\approx93.06,
\]
and hence
\[
\sigma_{\mathrm{cond}}(W')\ge3.30\cdot10^{-4},\qquad
\sigma_{\mathrm{hidden}}(W')\ge
R_{\mathrm{obs}}+3.30\cdot10^{-4}\approx0.004375.
\]
The obstruction therefore improves the guaranteed hidden lower bound over
\(R_{\mathrm{obs}}\) by about \(8.2\%\) without any hidden-model assumption.
The numbers above are a numerical evaluation of the protocol (Gaussian
quadrature and a dense ratio grid); the script is
`examples/project_b_physical_ring.py` and the data are stored in
`results/project_b/physical_ring.json`.

A fully rigorous rational interval certificate for the same window is produced
by `examples/project_b_physical_ring_certificate.py` and stored in
`results/project_b/physical_ring_certificate.json`. Using alternating Taylor
enclosures of the two exponentials, rational square-root intervals for
\(M_{ab}\), and a monotone Riemann enclosure of the triangle integral, it
proves
\[
\sigma_{\mathrm{cond}}(W')\ge1.1448\cdot10^{-4}>10^{-4},
\qquad
\sigma_{\mathrm{hidden}}(W')\ge R_{\mathrm{obs}}+10^{-4}.
\]
The final rational inequality is also formalized in Lean 4 as
`BlindL3.physicalRingGap_gt_1e4` (audited in `LeanL2/Axioms.lean`).

### 8.4 Practical limitations

Finite-sample estimation of continuous-time kernels introduces noise that can
mimic a small negative minor; a violation should therefore be compared with
null-model/bootstrap fluctuations and to the stability margin of Theorem B5.
A detected violation falsifies saturation of the observed semi-Markov law by
any finite Markov-renewal lift, but does not by itself identify the microscopic
mechanism. Conversely, passing all finite tests does not prove existence of a
tight lift. Finally, bounds are expressed in the physical time units of the
observed fluxes and should be quoted together with \(R_{\mathrm{obs}}\), or as
dimensionless fractions \(\sigma_{\mathrm{cond}}/\sigma_{\mathrm{hidden}}\).

---

## 9. Discussion and limitations

The obstruction theorem is necessary, not a full classification: passing all
finite Hankel tests does not by itself guarantee the existence of a tight
sequence, and positive-realization constraints may introduce further
obstructions \cite{benvenuti2004}. Zeros of the observed kernels at the
initial time are covered by Theorem B1b, and identically zero cross channels
or reducible hidden support are covered by Theorem B1c under the natural
symmetric observed-support condition. The theorem proves strict
positivity of the gap on certified compact parameter sets. For the default canonical model, the convolution-moment
argument of Theorem B9 yields the explicit dimension-free bound
\(\sigma_{\mathrm{cond}}\ge1.4\cdot10^{-8}\); it is much smaller than the
two-state bound \(0.1799\) of the companion Project A manuscript, but unlike
that bound it applies to all finite hidden dimensions. The matrix-valued
bound of Theorem B11 gives \(\sigma_{\mathrm{cond}}\ge8\cdot10^{-5}\) at the
non-default two-port point \((a,b,c,d,\rho)=(1,1,1,2,1/4)\), where both
diagonal kernels are completely monotone to first order and the full matrix
criterion is indispensable. The diagonal hidden-rate class is completely
characterized by Theorem B4b, showing that the obstruction tests are sharp
there. The non-diagonal tight example of Proposition B4c shows that diagonal
rates do not exhaust even the exact tight lifts.

The full converse is false already for four ports by Proposition B4u, where
\(M(t)\) is Loewner completely monotone and entrywise nonnegative for all
\(t\ge0\), and a multi-time moment matrix is not completely positive; a valid
eight-state phase-type realization is included. The simpler five-port
counterexample of Theorem B4d gives a five-port phase-type
block for which \(M(t)\) is Loewner completely monotone for all \(t\ge0\)
and every derivative/block-Hankel test passes, yet no tight sequence exists.
The additional obstruction is complete positivity of \(M(0)\) (Theorem
B1d): the matrix \(M(0)\) in the counterexample is positive semidefinite and
entrywise nonnegative but not completely positive. Moreover, the Horn
functional applied to a single positive test function gives the explicit
bound \(\sigma_{\mathrm{cond}}\ge1.9\cdot10^{-3}\) in Theorem B4e. Corollary
B1f sharpens Theorem B1d to complete positivity of \(M(t)\) at every time:
for \(r\le4\) this is automatic for entrywise nonnegative positive
semidefinite matrices, while for \(r\ge5\) it is a genuinely time-dependent
condition. Theorem B4f shows that the difference is strict: its \(M(0)\) is
completely positive (in fact strictly diagonally dominant), all Loewner and
Hankel tests pass, yet \(M(t)\) fails complete positivity for
\(t>\log(16590/59)\); Theorem B4g gives the explicit bound
\(\sigma_{\mathrm{cond}}\ge2\cdot10^{-6}\). The hierarchy is completed by
Theorem B4h: its \(M(t)\) is completely positive for every \(t\ge0\) and
Loewner completely monotone, yet two atomic test measures produce a moment
matrix \(\mathcal K(M)\) that is not completely positive
(\(\langle C_{\mathrm{Horn}},P\mathcal K(M)P^T\rangle=-4476/15625<0\)).
Thus Theorem B1e is strictly stronger than Corollary B1f, which in turn is
strictly stronger than Theorem B1d. Theorem B4i turns Theorem B1e into a
general quantitative gap bound for any copositive witness \(C\), arbitrary
nonnegative test functions, and constants \(M_{ab}\le r_{ab}H_{ab}\); the
explicit bounds of Theorems B4e and B4g are its single-test-function
instances. Theorem B4j gives an explicit linear loss of the certified gap
under kernel perturbations of size \(\eta\), with loss constant
\(\Lambda(C,\phi)=O(\|\phi\|_1^2)\), making the workflow robust to estimation
error; Corollary B4k shows that when \(R_{\mathrm{obs}}=0\) the same witness
directly certifies strictly positive hidden entropy production even though
all observed currents vanish. An
observable characterization of tight sequences must combine Loewner complete
monotonicity with complete-positivity and positive-realization constraints;
this remains the natural open classification problem beyond the
counterexample.

The automatic multi-time CP moment condition is false already at two ports:
Proposition B4z gives an exact rational Loewner completely monotone
entrywise-positive \(2\times2\) kernel whose \(8\times8\) moment matrix for
four point-mass test measures is not completely positive. This refutes
Conjecture B4w, so the minimal port count at which the CP moment condition
ceases to be automatic is exactly \(2\) (one port is always automatic). The
counterexample uses the interleaved pattern of three rank-one spectral atoms:
a positive slow atom, a sign-indefinite intermediate atom, and a positive fast
atom. Propositions B4x and B4y explain the structured cases that pass:
spectral measures supported on at most two rates, and the rate-ordered case
where every sign-indefinite atom is faster than every entrywise-nonnegative
atom.

For the full converse phrased for phase-type observed laws, Proposition B4v
gives a valid three-port phase-type block whose multi-time moment matrix is
not completely positive, Proposition B4u gives a minimal four-port phase-type
counterexample, and Theorem B4d and Corollary B4l give failure for every
\(r\ge5\). The matrix counterexample of Proposition B4z is the exact
two-port obstruction to automaticity; constructing a finite positive
realization with the same moment obstruction is a separate realization
question and does not affect the refutation of Conjecture B4w.

---

## Data and code availability

All exact-arithmetic certificates, the Python package `stochforge`, and the
manuscript sources are available at `https://github.com/DaHataaa/stochforge`
under tag `v1.102.0`. The exact symmetric-tilt derivative and block-Hankel
certificates are implemented in `stochforge/symmetric_tilt.py`; the canonical
parameter probe is produced by `examples/project_b_symmetric_tilt_probe.py`;
the explicit scalar parameter-box certificate by
`examples/project_b_canonical_box_certificate.py`; the universal
canonical-family symbolic certificate by
`examples/project_b_canonical_family_theorem.py`; the explicit
dimension-free gap certificate of Theorem B9 by
`examples/project_b_explicit_gap_certificate.py`; and the matrix-valued
non-default bound of Theorem B11 by
`examples/project_b_multiport_explicit_certificate.py`; and the five-port
converse counterexample of Theorem B4d (and the explicit five-port gap bound
of Theorem B4e) by `examples/project_b_converse_counterexample.py`; the
all-time complete-positivity counterexample of Theorem B4f and its explicit
gap bound of Theorem B4g by `examples/project_b_alltime_counterexample.py`;
the multi-time CP counterexample of Theorem B4h by
`examples/project_b_multitime_cp_counterexample.py`; the exact rational
decomposition-dependence counterexample of Proposition B4r by
`examples/project_b_b4o_decomposition_counterexample.py`
(`results/project_b/b4o_decomposition_counterexample.json`); the exact rational
refutation of block-Diananda universality (Proposition B4t) by
`examples/project_b_b4t_counterexample.py`
(`results/project_b/b4t_counterexample.json`); the four-port rational
counterexample and phase-type realization of Proposition B4u by
`examples/project_b_b4o_r4_counterexample.py`
(`results/project_b/b4o_r4_counterexample.json`); the three-port rational
counterexample and phase-type realization of Proposition B4v by
`examples/project_b_b4o_r3_counterexample.py`
(`results/project_b/b4o_r3_counterexample.json`); the exact rational
two-port counterexample of Proposition B4z refuting Conjecture B4w by
`examples/project_b_b4w_r2_counterexample.py`
(`results/project_b/b4w_r2_counterexample.json`); the earlier
sign-indefinite-atom random-CM SDP scan for \(r=2\) by
`examples/project_b_r2_random_cm_search.py`
(`results/project_b/b4w_random_cm_search.json`); the finite-affinity
physical ring benchmark by `examples/project_b_physical_ring.py`, with its
rigorous rational interval certificate produced by
`examples/project_b_physical_ring_certificate.py`. Their
outputs are stored in `results/project_b/`. The reusable numerical diagnostic
routines of Section 8 are implemented in `stochforge/project_b_inference.py`.
An interactive local **desktop** stochastic-thermodynamics research platform
with model presets (CTMC rings, hidden Markov / blind cycle, Fokker-Planck,
spin chains), project B plots, exact certificates, Lean status, the r=4 scan,
a local-first update checker, an Experiment Studio for workspaces, custom
networks and reproducible pipelines, and an Observables Lab for arbitrary
currents, first-passage statistics and discrete-time chains is provided by
`python -m stochforge.lab desktop` (package `stochforge/lab/`, universal
engine in `stochforge/lab/platform.py`, observables in
`stochforge/lab/observables.py`, studio in `stochforge/lab/studio.py`); the CLI
`python -m stochforge.lab update` offers local/GitHub release checks and
checksum-verified staged downloads. The manuscript source and arXiv LaTeX bundle
(`paper/arxiv_b/main.tex`) are included in the same repository.

The finite certificates of Theorems B4d, B4e, B4f, B4g and B4h are additionally
formalised in Lean 4/Mathlib in `lean_l2/LeanL2/ProjectB.lean` and audited in
`lean_l2/LeanL2/Axioms.lean`. This includes `hornForm_nonneg` (copositivity of
the Horn form), `horn_inner_cp_nonneg`, `A5_not_completelyPositive` (the
five-port matrix \(A\) is not completely positive), the nonnegative
compression lemma `horn_inner_compression_nonneg`, and the exact rational
identities `B4d_horn_AList`, `B4d_horn_APrimeList`, `B4e_rational_gap`,
`B4e_clean_bound`, `B4g_clean_bound`, `B4h_horn_compression` and
`B4h_horn_compression_negative`, and the special-case factorization
`cp_of_abs_le` (for \(|q_i|\le p_i\)) used in the elementary part of
Proposition B4m. The axiom audit reports only the standard
axioms `[propext, Classical.choice, Quot.sound]`.

---

## References

1. <!-- ref:project_a --> D. Hatuncev, *Observed semi-Markov entropy production and hidden
   dissipation in coarse-grained Markov chains*, preprint v1.8.12 (2027),
   `https://github.com/DaHataaa/stochforge`.
2. <!-- ref:seifert2012 --> U. Seifert, *Stochastic thermodynamics, fluctuation theorems and molecular
   machines*, Rep. Prog. Phys. **75**, 126001 (2012).
3. <!-- ref:esposito2012 --> M. Esposito, *Stochastic thermodynamics under coarse graining*, Phys. Rev. E
   **85**, 041125 (2012).
4. <!-- ref:gallavotti1995 --> G. Gallavotti, E. G. D. Cohen, *Dynamical ensembles in stationary states*,
   J. Stat. Phys. **80**, 931 (1995).
5. <!-- ref:hatano2001 --> T. Hatano, S.-i. Sasa, *Steady-state thermodynamics of Langevin systems*,
   Phys. Rev. Lett. **86**, 3463 (2001).
6. <!-- ref:gomez2008 --> A. Gomez-Marin, J. M. R. Parrondo, C. Van den Broeck, *Lower bounds on
   dissipation upon coarse graining*, Phys. Rev. E **78**, 011107 (2008).
7. <!-- ref:rahav2007 --> S. Rahav, C. Jarzynski, *Fluctuation relations and coarse-graining*, Phys.
   Rev. E **76**, 021112 (2007).
8. <!-- ref:hartich2021 --> D. Hartich, A. Godec, *Thermodynamic inference in partially observable
   Markov networks*, PRX **11**, 041047 (2021).
9. <!-- ref:vankampen2007 --> N. G. van Kampen, *Stochastic Processes in Physics and Chemistry*
   (North-Holland, 2007).
10. <!-- ref:cox1962 --> D. R. Cox, *Renewal Theory* (Methuen, 1962).
11. <!-- ref:neuts1981 --> M. F. Neuts, *Matrix-Geometric Solutions in Stochastic Models* (Johns
    Hopkins University Press, 1981).
12. <!-- ref:asmussen2003 --> S. Asmussen, *Applied Probability and Queues*, 2nd ed. (Springer, 2003).
13. <!-- ref:benvenuti2004 --> L. Benvenuti, L. Farina, *A tutorial on the positive realization problem*,
    IEEE Trans. Autom. Control **49**, 651-664 (2004).
14. <!-- ref:widder1941 --> D. V. Widder, *The Laplace Transform* (Princeton University Press, 1941).
15. <!-- ref:bhatia2007 --> R. Bhatia, *Positive Definite Matrices* (Princeton University Press, 2007).
16. <!-- ref:berman2003 --> A. Berman, N. Shaked-Monderer, *Completely Positive Matrices* (World Scientific, 2003).
