# Observed semi-Markov entropy production and hidden dissipation in coarse-grained Markov chains

Ryazan State Radio Engineering University  
Email: `hata2019nc@gmail.com`

**Preprint v1.8.16** — 2 January 2027  
Code, data and Lean artefacts: `stochforge` v1.106.0  
Repository: `https://github.com/DaHataaa/stochforge` (tag `v1.106.0`)

---

## Abstract

We study dissipation visible through a deterministic coarse-graining of a
finite-state stationary continuous-time Markov chain (CTMC). For a block
partition satisfying a checkable renewal / conditional-entry hypothesis, the
observed block process is exactly a finite-state semi-Markov process on
directed observed edges with phase-type kernels
\[
\psi_{(a,b),(b,c)}(t)=v_{a,b}\,e^{tQ_b}\,r_{b,c}.
\]
We develop the general finite-state theory of this reduction, give an explicit
flux formula for the exact observed relative-entropy rate \(R_{\mathrm{obs}}\), and
prove a finite-horizon conditional residual decomposition
\[
\mathrm{KL}_{\mathrm{hidden}}=\mathrm{KL}_{\mathrm{observed}}+\mathrm{residual},
\qquad \mathrm{residual}\ge 0,
\]
which yields the data-processing inequality
\(0\le R_{\mathrm{obs}}\le \sigma_{\mathrm{hidden}}\) in the long-time limit and identifies
the deficit as conditional hidden entropy production. We define the visibility
functional \(\kappa=R_{\mathrm{obs}}/\sigma_{\mathrm{hidden}}\in[0,1]\), characterise
the equality cases, and prove two shielding results: with exactly two observed
blocks the observed process is reversible, so \(R_{\mathrm{obs}}=0\) even when
\(\sigma_{\mathrm{hidden}}>0\) (\(\kappa=0\)); moreover complete shielding
(\(\kappa=0\) with positive hidden dissipation) persists with three observed
blocks when an invisible internal hidden cycle coexists with state-independent
exits and a reversible block-level dynamics (Theorem A7).

The canonical five-state
blind-cycle model is analysed as the main example, recovering the closed-form
limit \(\kappa=3(a+b+e)/(3a+4b+3e)\in[3/4,1]\), whose proof is complete in
Lean 4 + Mathlib. The finite-state reduction, normalization/stationarity of the
general semi-Markov kernels, finite-horizon residual decomposition and its
CTMC-skeleton version are formally verified; the same observed semi-Markov law can even admit hidden realizations with zero
and arbitrarily large hidden entropy production (Theorem A9).

We also decompose the observed rate exactly into an embedded jump-chain (topological)
part and a waiting-time (timing) part, \(R_{\mathrm{obs}}=R_{\mathrm{edge}}+R_{\mathrm{time}}\),
giving the hierarchy \(0\le R_{\mathrm{edge}}\le R_{\mathrm{obs}}\le\sigma_{\mathrm{hidden}}\)
(Theorem A10); complete shielding with zero observed rate despite positive or
even unbounded hidden dissipation is possible for every number of observed
blocks \(k\ge2\) (Theorem A11); the endpoints \(\kappa=0\) and \(\kappa=1\)
admit exact reversibility characterizations (Theorem A12); and for a fixed
irreversible observed law we construct hidden lifts whose entropy production
fills the entire interval \([R_{\mathrm{obs}},+\infty)\), so the visibility
functional attains every value in \((0,1]\) (Theorem A14).

For the canonical blind-cycle law we further prove a strict non-attainment theorem: every finite
Markov-renewal hidden lift satisfies \(\sigma_{\mathrm{hidden}}>R_{\mathrm{obs}}\)
strictly when \(a,b,c,d,\rho>0\) and \(\rho\ne1\) (Theorem A15). We also
characterise residual-free Markov-renewal lifts: detailed balance of each block
sub-generator combined with entry/exit factorization (Theorem A16), and give an
explicit non-Markov semi-Markov law that attains the bound. Finally, we prove a
general block normal form for arbitrary finite positive realizations of the
canonical \(D\)-block transfer matrix and an exact convexity-defect identity
for the conditional residual (Proposition A17), and we give a
computer-assisted outward-rounded interval proof that every two-state
realization of the canonical \(D\)-block satisfies
\(\sigma_{\mathrm{hidden}}\ge R_{\mathrm{obs}}+0.1799\)
(Theorem A18). Most importantly, we prove that the strict gap is uniform over
all finite hidden dimensions: there exists \(\Delta_0>0\) such that every finite
Markov-renewal lift of the canonical observed law satisfies
\(\sigma_{\mathrm{hidden}}\ge R_{\mathrm{obs}}+\Delta_0\)
(Theorem A19). The proof passes to the symmetric tilt \(\theta=-1/2\), where
the tilted generator is symmetric negative semidefinite, and uses a
matrix-valued complete-monotonicity obstruction; the final sign check is an
exact rational certificate. An audited Lean build and reproducible numerical
and interval-arithmetic scans accompany the paper.

**Keywords:** stochastic thermodynamics, entropy production, hidden Markov
process, semi-Markov process, coarse-graining, phase-type distribution,
formal verification, Lean 4.

### At a glance

| Layer | Main results | Question answered |
|---|---|---|
| Exact reduction | Theorems A1-A4 | When is a deterministic coarse-graining exactly semi-Markov, and how does hidden KL split into observed KL plus a residual? |
| Visibility and shielding | Theorems A5-A12 | When is dissipation invisible, how large can the visibility \(\kappa\) be, and how do edge and timing irreversibility combine? |
| Fixed observed law | Theorems A9, A14-A16 | Can the same observed law have zero, finite, or unbounded hidden dissipation, and when is the data-processing bound attained? |
| Canonical blind cycle | Section 4, Proposition A17, Theorems A18-A19 | What is the exact visibility limit, and why is the gap above \(R_{\mathrm{obs}}\) uniform over all finite lifts? |

The logical flow is: reduction and entropy bookkeeping (Section 2 and Theorems A1-A4), visibility and shielding (Theorems A5-A12), fixed-law constructions and the strict-gap criterion (Theorems A9 and A14-A19), and finally the canonical model and Lean audit (Sections 4-6).

---

## 1. Introduction

Entropy production is defined unambiguously for a fully observed Markov
process and underlies the fluctuation theorems of nonequilibrium statistical
mechanics \cite{gallavotti1995,hatano2001,seifert2012}, but realistic
measurements resolve only a coarse or partially hidden state. A central
question is how much of the hidden dissipation remains observable in the
statistics of the coarse path. The data-processing inequality for
coarse-grained dynamics \cite{esposito2012} implies that the relative entropy
between the observed forward and time-reversed path laws cannot exceed the
hidden entropy production. The deficit is the information lost by conditioning
on the observed path. Quantifying this deficit, and identifying when it
vanishes or saturates, is important for thermodynamic inference from partial
observations.

Existing coarse-graining approaches include lower bounds on hidden entropy
production from observed currents and waiting times
\cite{gomez2008,hartich2021}, fluctuation relations for partially observed
systems \cite{rahav2007}, and semi-Markov descriptions of renewal observables
\cite{vankampen2007,cox1962}. The present work combines three ingredients in a
single exact framework:

1. a sharp structural condition (the renewal / conditional-entry hypothesis)
   under which the observed block process is *exactly* a semi-Markov process
   on directed edges;
2. the phase-type/resolvent algebra \cite{neuts1981,asmussen2003} of the block
   kernels, proved formally in Lean, including row normalisation and
   stationarity of hidden flux weights;
3. a finite-horizon chain-rule decomposition of hidden KL into observed KL and
   a nonnegative conditional residual, which gives the rate inequality and the
   visibility functional \(\kappa\).

A distinctive feature is that the core algebraic, positive-kernel and
finite-horizon residual statements are formalised in Lean 4 + Mathlib
\cite{mathlib2020} and audited to depend only on the standard axioms
`[propext, Classical.choice, Quot.sound]`. The canonical blind-cycle model
serves as an exactly solvable example with a nontrivial \(\rho\to0\)
asymptotic theorem. Beyond the basic
inequality, we establish a sharp picture of complete shielding: for every
number \(k\ge2\) of observed blocks there are hidden CTMCs whose observed
semi-Markov law is reversible (\(R_{\mathrm{obs}}=0\)) while the hidden entropy
production ranges from \(0\) to \(+\infty\); and the observed rate itself
splits exactly into an embedded jump-chain part and a nonnegative
waiting-time (timing) part, giving the hierarchy \(0\le R_{\mathrm{edge}}\le
R_{\mathrm{obs}}\le\sigma_{\mathrm{hidden}}\).

### 1.1 Contributions

The paper answers four groups of questions.

**Exact reduction and entropy balance (Theorems A1-A4).** We characterize the
renewal / conditional-entry class in which the observed block process is
exactly a semi-Markov process on directed observed edges, prove normalization
and stationarity of the phase-type kernels and flux weights, derive the exact
observed relative-entropy rate as a flux average, and prove the finite-horizon
identity
\[
\mathrm{KL}_{\mathrm{hidden}}=\mathrm{KL}_{\mathrm{observed}}+\mathrm{residual},
\qquad \mathrm{residual}\ge0,
\]
which yields \(0\le R_{\mathrm{obs}}\le\sigma_{\mathrm{hidden}}\) and the
definition \(\kappa=R_{\mathrm{obs}}/\sigma_{\mathrm{hidden}}\in[0,1]\).

**Visibility, shielding and the observed hierarchy (Theorems A5-A12).** We
prove two-block shielding (\(R_{\mathrm{obs}}=0\) with positive hidden
dissipation), a three-block complete-hiding construction, exact endpoint
characterizations of \(\kappa=0\) and \(\kappa=1\), and complete shielding for
every number \(k\ge2\) of observed blocks. We also decompose the observed rate
exactly into an embedded jump-chain part and a waiting-time part,
\[
R_{\mathrm{obs}}=R_{\mathrm{edge}}+R_{\mathrm{time}},
\qquad 0\le R_{\mathrm{edge}}\le R_{\mathrm{obs}}\le\sigma_{\mathrm{hidden}},
\]
and show that timing alone can generate observed irreversibility.

**Fixed observed law and strict gaps (Theorems A9, A14-A16).** For one fixed
observed law we construct hidden lifts whose hidden entropy production ranges
from a finite value to \(+\infty\), give the exact logarithmic divergence
family of Corollary A9.1, and show that for a fixed irreversible observed law
the entire visibility interval \((0,1]\) is attained (Theorem A14). For the
canonical blind-cycle law we prove that every finite Markov-renewal lift with
\(a,b,c,d,\rho>0\) and \(\rho\ne1\) satisfies \(\sigma_{\mathrm{hidden}}>R_{\mathrm{obs}}\)
strictly (Theorem A15), and characterize residual-free lifts by detailed
balance plus an entry/exit factorization (Theorem A16).

**Canonical blind cycle, normal forms and uniform gap (Section 4,
Proposition A17, Theorems A18-A19).** The canonical five-state model has the
exact finite-\(\rho\) reduction and the Lean-verified limit
\[
\kappa=\frac{3(a+b+e)}{3a+4b+3e}\in[3/4,1]
\]
(Theorem B1). For arbitrary finite positive realizations of its \(D\)-block we
prove a block normal form and a convexity-defect identity for the conditional
residual (Proposition A17). A computer-assisted outward-rounded interval proof
gives \(\sigma_{\mathrm{hidden}}\ge R_{\mathrm{obs}}+0.1799\) for every
two-state realization (Theorem A18), while the symmetric-tilt
complete-monotonicity argument proves a uniform positive gap over all finite
hidden dimensions (Theorem A19).

**Reproducibility and formal verification.** The Python package `stochforge`
contains exact rational reduction, dissipation diagnostics, numerical scans and
certified interval artefacts. The core finite-state, phase-type, residual and
canonical statements are formalized in Lean 4 + Mathlib and audited to depend
only on the standard axioms `[propext, Classical.choice, Quot.sound]`; see
Section 6 for the declaration map and reproducibility commands.

### 1.2 How to read the paper

- **Section 2** fixes the setup, the renewal/conditional-entry hypothesis and
  the canonical blind-cycle family.
- **Section 3** contains the main theorem chain: exact reduction and entropy
  balance (Theorems A1-A4), visibility, shielding and the edge/timing split
  (Theorems A5-A12), then the fixed-law spectrum and strict-gap characterizations
  (Theorems A9 and A14-A19). The theorem map at the start of Section 3 is a
  compact overview of dependencies.
- **Section 4** specializes to the exactly solvable canonical model and proves
  the visibility limit.
- **Sections 5-6** document the numerical scans and the Lean 4 formalization.
- **Section 7** collects limitations and open directions.

All theorem statements are self-contained; the proofs follow immediately
after the statements, and proof-status information is summarized in the
tables of Sections 3 and 6.

---

## 2. Setup and the renewal hypothesis

### 2.1 Hidden chain and observation

Let \(S\) be a finite set of hidden states and \(W=(W_{ij})_{i,j\in S}\) a
generator: \(W_{ij}\ge0\) for \(i\ne j\) and \(\sum_j W_{ij}=0\). Assume
irreducibility and let \(\pi\) be the unique positive stationary distribution,
\[
\sum_i \pi_i W_{ij}=0\quad\forall j,\qquad
\sum_i\pi_i=1,\qquad \pi_i>0.
\]
Let \(B\) be a finite set of observed blocks and \(\mathrm{obs}:S\to B\) a
deterministic observation. For \(b\in B\), write
\[
S_b=\{i\in S:\mathrm{obs}(i)=b\},\qquad
Q_b = W[S_b,S_b]
\]
for the block sub-generator (its diagonal retains the total exit rate from the
hidden state). For distinct blocks \(b\ne c\) define the exit-rate vector
\[
r_{b,c}(i)=\sum_{j\in S_c} W_{ij},\qquad i\in S_b.
\]

Define the hidden stationary entry flux from block \(a\) into hidden state
\(i\in S_b\) and total block flux:
\[
\mu_{a,b}(i)=\sum_{k\in S_a}\pi_k W_{k,i},\qquad
J_{a,b}=\sum_{i\in S_b}\mu_{a,b}(i)\quad(a\ne b),
\]
with \(J_{b,b}:=0\), and the entry distribution
\[
v_{a,b}(i)=\frac{\mu_{a,b}(i)}{J_{a,b}}\quad(J_{a,b}>0)
\]
(set to \(0\) when \(J_{a,b}=0\)). The total observed activity is
\[
A_{\mathrm{obs}}=\sum_{a,b} J_{a,b}>0.
\]
The directed observed edge set is
\[
E=\{(a,b):a\ne b,\;J_{a,b}>0\}
\]
with \(\mathrm{prev}(a,b)=a\), \(\mathrm{curr}(a,b)=b\), and reversal
\((a,b)^R=(b,a)\).

### 2.2 Renewal / conditional-entry hypothesis

**Hypothesis R (rank-one / conditional entry).** For every ordered pair of
distinct blocks \(a,b\) and every hidden state \(k\in S_a\) with positive
total rate into \(S_b\), the conditional distribution of the hidden entry
state in \(S_b\) given a jump \(a\to b\) from \(k\) is a fixed vector
\(v_{a,b}\), independent of \(k\) and of earlier history. Equivalently, all
nonzero rows of the off-diagonal block \(W[S_a,S_b]\) are proportional.

The hypothesis is automatic when the source block \(S_a\) is a singleton. It
is satisfied by the canonical blind-cycle partition below. When it fails, the
observed block process retains hidden memory beyond the last observed edge and
is not Markov-renewal in general.

For compatible edges \((a,b)\to(b,c)\) (\(b\ne c\)) define
\[
\phi_{(a,b),(b,c)}(t)=v_{a,b}\,e^{tQ_b}\,r_{b,c},\qquad t>0,
\]
and \(\phi_{(a,b),(b,c)}\equiv0\) if \(\mathrm{curr}(a,b)\ne
\mathrm{prev}(b,c)\).

### 2.3 The canonical blind-cycle family

The canonical model has hidden states \(0,\dots,4\) and observed blocks
\[
A=\{1\},\qquad B=\{0\},\qquad C=\{2\},\qquad D=\{3,4\}.
\]
Forward transitions (rates) are
\[
0\xrightarrow{k}1,\quad 1\xrightarrow{a}4,\quad 1\xrightarrow{b}3,\quad
3\xrightarrow{c}4,\quad 4\xrightarrow{d}0,\quad
1\xrightarrow{e}2,\quad 2\xrightarrow{g}0,
\]
and every forward edge has reverse rate \(\rho\) times the forward rate
(\(\rho>0\)). The hidden transition \(3\to4\) is invisible inside block
\(D\). Hypothesis R holds because the only transitions into \(D\) come from
singleton blocks \(A\) and \(B\): \(A\to D\) has normalized entry vector
\((b,a)/(a+b)\) in hidden states \((3,4)\), and \(B\to D\) enters state \(4\)
deterministically (rate \(d\)). The block sub-generator \(Q_D\) is explicitly
diagonalisable (a \(2\times2\) matrix with positive discriminant), giving the
explicit two-exponential phase-type kernel used in the Lean formalisation.

---

## 3. Main results

This section is the theorem spine of the paper. It is organized in three
layers: first the exact semi-Markov reduction and entropy balance
(Theorems A1-A4); second visibility, shielding and the edge/timing
decomposition (Theorems A5-A12); third fixed-law constructions, strict gaps
and uniform bounds (Theorems A9 and A14-A19).

| Group | Results | Role in the argument |
|---|---|---|
| 3.1 Exact reduction | A1, A2, A3, A4 | Define the semi-Markov process, its stationary weights, and the exact residual identity. |
| 3.2 Visibility and shielding | A5, A6, A7, A8 | Introduce \(\kappa\), prove two-block and three-block hiding, and characterize equality/reversibility. |
| 3.3 Fixed-law spectrum | A9, A9.1, A14 | Show that one observed law can hide unbounded dissipation and attain every \(\kappa\in(0,1]\). |
| 3.4 Edge/timing split | A10 | Decompose \(R_{\mathrm{obs}}=R_{\mathrm{edge}}+R_{\mathrm{time}}\) and separate topological from timing irreversibility. |
| 3.5 Universal shielding and endpoints | A11, A12 | Extend complete shielding to every \(k\ge2\) and characterize \(\kappa=0,1\). |
| 3.6 Strictness and tight lifts | A15, A16 | Prove the canonical strict gap and characterize residual-free lifts. |
| 3.7 Normal forms and uniform bound | A17, A18, A19 | Block normal form, certified two-state gap, and the all-dimension uniform gap. |

### 3.1 Exact reduction, normalization and entropy balance

The first four results justify the word "exact" in the title: under the
renewal hypothesis the observed process is exactly semi-Markov, the edge
weights are the stationary flux weights, and the entropy rate splits without
remainder beyond the nonnegative conditional residual.

#### Theorem A1 (Exact semi-Markov reduction)

Assume Hypothesis R. Then the stationary observed block process is a
time-homogeneous semi-Markov process on the directed edge set \(E\) with
kernels \(\phi\): conditional on the current edge \(e=(a,b)\), the waiting
time in block \(b\) and the next edge \(f=(b,c)\) have joint density
\(\phi_{e,f}(t)\); successive sojourns are conditionally independent given the
edge chain.

**Proof.** Let \(\tau_0<\tau_1<\cdots\) be the entry times into observed
blocks and \(Y_n=(\mathrm{obs}(X_{\tau_n}),\mathrm{obs}(X_{\tau_{n+1}}))\in E\)
the successive directed edges. By Hypothesis R, conditional on
\(Y_n=(a,b)\), the hidden state at entry \(\tau_n\) is distributed as
\(v_{a,b}\), independently of the earlier path. During the sojourn in block
\(b\) the hidden state evolves as a killed Markov chain with sub-generator
\(Q_b\), and exits to block \(c\) with rate vector \(r_{b,c}\). By the strong
Markov property and the semigroup property of the phase-type chain, the
conditional density of the sojourn time \(t\) and next block \(c\) is
\(v_{a,b}e^{tQ_b}r_{b,c}\). Integrating over \(t\) gives the embedded
transition probability \(P_{e,f}=\int_0^\infty\phi_{e,f}(t)\,dt\); the wait
and next block depend on the past only through \(e\). ∎

#### Theorem A2 (Normalisation and stationarity)

Assume Hypothesis R and suppose \(S_b=(-Q_b)^{-1}\) exists for every block
\(b\) (equivalently, no block is closed/absorbing without exit). Then:

1. for every \(e=(a,b)\in E\) and every \(c\ne b\),
   \(\phi_{e,(b,c)}(t)\ge0\) and is integrable in \(t>0\);
2. the embedded kernel \(P_{(a,b),(b,c)}=v_{a,b}S_b r_{b,c}\) satisfies row
   normalisation
   \[
   \sum_{c:\,(b,c)\in E}P_{(a,b),(b,c)}=1;
   \]
3. the flux weights \(\rho_{a,b}=J_{a,b}/A_{\mathrm{obs}}\) are normalised,
   \(\sum_{e\in E}\rho_e=1\), and stationary for the embedded edge chain,
   \[
   \sum_{a:\,(a,b)\in E}\rho_{a,b}P_{(a,b),(b,c)}=\rho_{b,c}
   \qquad\forall (b,c)\in E;
   \]
4. the time-reversed kernel
   \(\phi^R_{e,f}(t)=(\rho_{f^R}/\rho_{e^R})\phi_{f^R,e^R}(t)\)
   is row-stochastic.

**Proof.** Nonnegativity follows from the nonnegative phase-type semigroup
(proved in Lean for general finite matrices by a shift-series argument).
For row normalisation, sum the exit vectors over target blocks. Using
\(\sum_j W_{ij}=0\) and the fact that \(Q_b\) contains internal transitions,
one obtains
\[
\sum_c r_{b,c}(i)=-\sum_{k\in S_b}Q_b(i,k)
\]
for every \(i\in S_b\); in vector form, with
\(S_b=(-Q_b)^{-1}\),
\[
\sum_c S_b r_{b,c}=S_b(-Q_b)\mathbf 1=\mathbf 1.
\]
Multiplying by the entry distribution \(v_{a,b}\) (which sums to \(1\) for
\(J_{a,b}>0\)) yields \(\sum_c P_{(a,b),(b,c)}=1\); if \(J_{a,b}=0\) the edge
is absent and the row is irrelevant.

For stationarity, multiply \(P_{(a,b),(b,c)}\) by \(J_{a,b}\) and sum over
source blocks \(a\). Instead of normalised \(v_{a,b}\) one obtains the
entry-flux vector \(\mu_{a,b}\). Summing over \(a\ne b\) gives the external
incoming flux into each hidden state \(i\in S_b\):
\[
\sum_{a\ne b}\mu_{a,b}(i)=\sum_{k\notin S_b}\pi_k W_{ki}
  =-\sum_{k\in S_b}\pi_k W_{ki},
\]
where the last equality uses the hidden column stationarity
\(\sum_k\pi_k W_{ki}=0\). The right-hand side is the \(i\)-th component of
the row vector \(\pi_b(-Q_b)\), where \(\pi_b=(\pi_i)_{i\in S_b}\).
Consequently
\[
\sum_{a}J_{a,b}P_{(a,b),(b,c)}
 = \pi_b(-Q_b)S_b r_{b,c}
 = \pi_b r_{b,c}
 = \sum_{i\in S_b}\pi_i\sum_{j\in S_c}W_{ij}
 = J_{b,c}.
\]
Dividing by \(A_{\mathrm{obs}}\) gives stationarity of \(\rho\). Summing the flux
identity over all edges gives normalisation. Row-stochasticity of the
reversed kernel is the abstract involution identity for finite semi-Markov
kernels. ∎

*Lean status.* The finite-state algebra of Theorem A2, including row
normalisation (`sum_obsEmbeddedP_eq_one`), stationary flux weights
(`obsEdgeWeight_stationary`) and normalisation (`sum_obsEdgeWeight_eq_one`),
is formalised in `LeanL2/ProjectAResolvent.lean`. The path-space
interpretation with time integrals is developed in Theorem A3 and the
phase-type layer.

#### Theorem A3 (Exact observed relative-entropy rate)

Under the assumptions of Theorem A2, define the observed semi-Markov rate
\[
R_{\mathrm{obs}}
 = \frac{1}{m}\sum_{e\in E}\rho_e\sum_{f\in E}
   \int_0^\infty \phi_{e,f}(t)\log\frac{\phi_{e,f}(t)}{\phi^R_{e,f}(t)}\,dt,
 \qquad
 m=\sum_{e}\rho_e\int_0^\infty t\sum_f\phi_{e,f}(t)\,dt .
\]
Then \(R_{\mathrm{obs}}\) equals the exact long-time relative-entropy rate between
the observed block path law and its time reversal, and can be written in the
flux form
\[
R_{\mathrm{obs}}=\sum_{e=(a,b)}J_{a,b}
  \sum_{f=(b,c)}\int_0^\infty \phi_{e,f}(t)
   \log\!\left(
     \frac{\phi_{e,f}(t)}
          {(J_{c,b}/J_{b,a})\,\phi_{(c,b),(b,a)}(t)}
   \right)dt,
\]
with compatible triples only. Here the factor \(1/(m A_{\mathrm{obs}})\)
cancels because \(m=1/A_{\mathrm{obs}}\) is the mean time per observed jump.
Moreover, the exact finite-path reversal identity holds for every finite edge
path and waiting-time vector:
\[
\mathrm{weight}(\mathrm{revPath}(e),\mathrm{revTimes}(\tau);\rho^R,\phi^R)
 = \mathrm{weight}(e,\tau;\rho,\phi).
\]

**Proof.** The finite-path identity follows from the telescoping product
\(\prod_{k=0}^{N-1}x_k/x_{k+1}=x_0/x_N\) for the edge weights and the kernel
definition of \(\phi^R\). The one-sojourn relative-entropy contribution of an
edge \(e\) is the integral of \(\phi_{e,f}\log(\phi_{e,f}/\phi^R_{e,f})\).
Averaging over the stationary edge chain at jump epochs and normalising by
the mean sojourn time \(m\) yields the first formula (renewal-reward theorem
for finite-state edge chains). Substituting
\(\rho_e=J_e/A_{\mathrm{obs}}\), \(\phi^R_{e,f}=(\rho_{f^R}/\rho_{e^R})
\phi_{f^R,e^R}\) and using \(m A_{\mathrm{obs}}=1\) gives the flux form. ∎

*Lean status.* The abstract rate functional `semiMarkovRateObs`, its
finite-path reversal identity and the flux form for the canonical model are
formalised in `SemiMarkovHidden.lean` and `CanonicalSemiMarkov.lean`.

#### Theorem A4 (Hidden residual decomposition and data processing)

Apply Theorem A1–A3 to a stationary hidden CTMC with renewal partition and a
finite observation horizon. For the hidden path law \(P_N\) and its time
reversal \(P_N^R\), and observed pushforwards \(Q_N=\mathrm{obs}_*P_N\) and
\(Q_N^R=\mathrm{obs}_*P_N^R\), one has the exact finite-horizon identity
\[
\mathrm{KL}(P_N\|P_N^R)
 = \mathrm{KL}(Q_N\|Q_N^R)
   + \sum_y \mathrm{fiberKL}(y),
\]
where
\[
\mathrm{fiberKL}(y)
 = \sum_{x:g(x)=y} p(x)\log\frac{p(x)}{q(x)}
   - (g_*p)(y)\log\frac{(g_*p)(y)}{(g_*q)(y)}
\]
for any two finite distributions \(p,q\) and deterministic map \(g\). Each
\(\mathrm{fiberKL}(y)\) is nonnegative, so the residual
\[
\mathcal R_N:=\sum_y \mathrm{fiberKL}(y)\ge0
\]
and
\[
\mathrm{KL}(Q_N\|Q_N^R)
 = N\,\sigma_{\mathrm{DTMC}} - \mathcal R_N.
\]
In the continuous-time long-time limit
\[
\sigma_{\mathrm{hidden}}=R_{\mathrm{obs}}+\sigma_{\mathrm{cond}},
\qquad
\sigma_{\mathrm{cond}}=\liminf_{T\to\infty}\frac1T
\mathbb E\!\left[
  \mathrm{KL}\big(P_T(\cdot\mid Q_T)\,\|\,P_T^R(\cdot\mid Q_T)\big)
\right]\ge0,
\]
hence
\[
0\le R_{\mathrm{obs}}\le \sigma_{\mathrm{hidden}}.
\]
Equality \(R_{\mathrm{obs}}=\sigma_{\mathrm{hidden}}\) holds iff the conditional hidden
path law given the observed block path is invariant under time reversal (no
hidden conditional current). For the canonical blind-cycle model the residual
rate satisfies
\[
\frac{\sigma_{\mathrm{hidden}}-R_{\mathrm{obs}}}{\log(1/\rho)}
 \longrightarrow A_{\mathrm{hidden}}-A_{\mathrm{obs}}=\pi_3^0 c,
\]
the invisible internal \(3\to4\) flux.

**Proof.** For finite path spaces, expand each fiber: subtracting the
observed KL contribution from the hidden KL contribution and applying the
chain rule gives the exact identity; nonnegativity of each fiber term is
Gibbs' inequality on the conditional distributions (Lean:
`fiber_kl_le`, `fiberKL_nonneg`). Passing to continuous time can be done
either by Poissonization/uniformization at rate \(\lambda\):
\(\sigma_{\mathrm{CTMC}}(W)=\lambda\sigma_{\mathrm{DTMC}}(P_\lambda)\), with the
observed skeleton KL multiplied by \(\lambda\), and then sending the horizon
to infinity; the skeleton identity is formalised in
`ProjectASkeleton.lean` (`observed_skeleton_kl_residual_decomp` and the
sparse-support version). The continuous-time limit and equality
characterisation are the paper-level thermodynamic statement; the finite
horizon and skeleton identities are Lean-verified. ∎

*Lean status.* The exact finite-horizon decomposition, nonnegativity and
skeleton form are formalised in `ProjectADissipation.lean` and
`ProjectASkeleton.lean`, including sparse-support versions applicable to the
canonical blind-cycle generator. The canonical residual asymptotic
\((\sigma_{\mathrm{hidden}}-R_{\mathrm{obs}})/\log(1/\rho)\to\pi_3^0 c\) is formalised
in `ProjectACanonical.lean`.

### 3.2 Visibility and elementary shielding

With the exact entropy balance in place, we now measure how much of the
hidden dissipation is visible through the observed law and identify the first
structural shielding mechanisms.

#### Theorem A5 (Visibility functional)

Whenever \(\sigma_{\mathrm{hidden}}>0\) define
\[
\kappa=\frac{R_{\mathrm{obs}}}{\sigma_{\mathrm{hidden}}}\in[0,1].
\]
Then \(\kappa\) is the fraction of hidden dissipation visible in the
relative entropy of the observed path. In the canonical blind-cycle model
(Theorem B1 below)
\[
\kappa=\frac{3(a+b+e)}{3a+4b+3e}\in[3/4,1]
\]
in the limit \(\rho\to0\).

#### Theorem A6 (Two-block shielding)

If the observation has exactly two blocks \(A,B\), then under Hypothesis R
the observed process is a stationary alternating renewal process and is
invariant under time reversal. Consequently
\[
R_{\mathrm{obs}}=0,\qquad \kappa=0,
\]
even when \(\sigma_{\mathrm{hidden}}>0\).

**Proof.** With two observed blocks, the observed edge chain alternates
\(AB,BA,AB,BA,\ldots\). By Hypothesis R the sojourn law in block \(A\) is a
fixed density \(f_A\) and that in block \(B\) is a fixed density \(f_B\);
successive sojourns are independent. Reversing a stationary alternating
sequence preserves the sequence of \(A\)-sojourns and \(B\)-sojourns (each
duration keeps its block type), hence \(Q_T=Q_T^R\) for every horizon and
\(R_{\mathrm{obs}}=0\). Algebraically, the embedded kernel is deterministic
alternation; hidden column balance gives \(J_{AB}=J_{BA}\), so
\(\rho_{AB}=\rho_{BA}=1/2\). For \(e=(A,B)\), \(f=(B,A)\) one has
\(f^R=e\), \(e^R=f\), and
\[
\phi^R_{e,f}(t)=\frac{\rho_{f^R}}{\rho_{e^R}}\phi_{f^R,e^R}(t)
=\phi_{e,f}(t),
\]
so every edge KL integral vanishes. The abstract two-edge core is formalised
in Lean (`edgeKLIntegral_two_eq_zero`, `semiMarkovRateObs_two_eq_zero`). ∎

#### Theorem A7 (Complete hiding with three observed blocks)

Complete shielding is not confined to two blocks. Take three observed
blocks \(A=\{0\}\), \(B=\{1\}\), \(D=\{2,3\}\). Let the generator have:
- transitions \(A\leftrightarrow B\) at rates \(p,q\);
- entries \(A\to D\) at rates \(k_i\) into hidden \(i=2,3\), with
  \(k=k_2+k_3\); entries \(B\to D\) at rates \(l_i\), \(l=l_2+l_3\);
- exits from both hidden states of \(D\) to \(A\) and \(B\) at
  state-independent rates \(r_A,r_B>0\), \(s=r_A+r_B\);
- internal hidden transitions \(2\to3\) at rate \(\alpha>0\) and \(3\to2\)
  at rate \(\beta>0\).

Assume the block-level detailed-balance condition
\[
p\,l\,r_A = q\,k\,r_B
\]
(with all rates positive), and choose normalized block weights
\(w_A,w_B,w_D>0\) with \(w_A+w_B+w_D=1\) satisfying \(w_Ap=w_Bq\),
\(w_Ak=w_Dr_A\), \(w_Bl=w_Dr_B\) (the third follows from the first two and
the constraint). Then:

1. the hidden stationary distribution has block marginals
   \((\pi_0,\pi_1,\pi_2+\pi_3)=(w_A,w_B,w_D)\) and
   \[
   \pi_2=\frac{w_Ak_2+w_Bl_2+\beta w_D}{\alpha+\beta+s},\qquad
   \pi_3=\frac{w_Ak_3+w_Bl_3+\alpha w_D}{\alpha+\beta+s}>0;
   \]
2. the internal hidden current is
   \[
   j_{2\to3}=\alpha\pi_2-\beta\pi_3
     =\frac{\alpha(w_Ak_2+w_Bl_2)-\beta(w_Ak_3+w_Bl_3)}
            {\alpha+\beta+s};
   \]
   whenever \(j_{2\to3}\ne0\) the hidden chain is not detailed-balanced and
   \(\sigma_{\mathrm{hidden}}>0\);
3. on \(D\), the sub-generator satisfies \(Q_D\mathbf 1=-s\mathbf 1\) and the
   exit vectors are \(r_{D,A}=r_A\mathbf 1\), \(r_{D,B}=r_B\mathbf 1\).
   Hence
   \[
   v\,e^{tQ_D}r_{D,A}=r_Ae^{-st},\qquad
   v\,e^{tQ_D}r_{D,B}=r_Be^{-st}
   \]
   for every entry distribution \(v\) (the general finite-dimensional version
   is Lean-verified as `phaseKernelGen_transparent`); the observed block
   process is a three-state CTMC on \(\{A,B,D\}\) with rates
   \(p,k,q,l,r_A,r_B\);
4. that three-state block CTMC is reversible by the detailed-balance
   condition, so its path law is time-reversal invariant and
   \[
   R_{\mathrm{obs}}=0,\qquad \kappa=0,
   \]
   even though \(\sigma_{\mathrm{hidden}}>0\).

**Proof.** Stationarity at hidden states \(2,3\) gives the two linear
equations whose sum is the block balance and whose solution is the stated
\(\pi_2,\pi_3\); states \(0,1\) follow from block detailed balance. The
identity \(Q_D\mathbf 1=-s\mathbf 1\) implies
\(e^{tQ_D}\mathbf 1=e^{-st}\mathbf 1\) (differentiate in \(t\)), hence the
exit densities are \(r_Ae^{-st}\), \(r_Be^{-st}\) independent of entry.
The observed block generator is therefore time-homogeneous with those rates
and is reversible by construction; reversibility implies every observed
path has the same weight as its reversal and hence \(R_{\mathrm{obs}}=0\). ∎

A rational example:
\[
p=q=k=l=r_A=r_B=1,\quad (k_2,k_3)=\left(\tfrac13,\tfrac23\right),\quad
(l_2,l_3)=\left(\tfrac34,\tfrac14\right),\quad
\alpha=\beta=1,
\]
gives \(j_{2\to3}=1/72\ne0\), \(\sigma_{\mathrm{hidden}}\approx0.12724347>0\),
and the exact numerical reduction yields \(R_{\mathrm{obs}}=0\)
(\(\kappa=0\)). Several one-parameter choices are covered by the test
`test_three_block_complete_shielding_explicit_family`.

#### Proposition A8 (Reversible laws and equality cases)

If a finite-edge semi-Markov law satisfies the pointwise detailed-balance
identity
\[
\psi^R_{e,f}(t)=\psi_{e,f}(t)\qquad\forall e,f,t,
\]
then every edge KL integrand vanishes and
\[
R_{\mathrm{obs}}=0.
\]
This is the abstract mechanism behind Theorems A6 and A7 and applies, under
the exact reduction, to any reversible observed block CTMC (and to a
reversible hidden chain pushed forward deterministically). At the other
extreme, if the observation map \(g:S\to O\) is injective (fully observed
case, all blocks singletons), then every observation fiber has one point, so
\[
\mathrm{fiberKL}(g,p,q,j)=0\quad\forall j,
\qquad
\mathrm{KL}_{\mathrm{obs}}=\mathrm{KL}_{\mathrm{hidden}}.
\]
Thus for a fully observed stationary CTMC the residual vanishes identically
and \(R_{\mathrm{obs}}=\sigma_{\mathrm{hidden}}\) (\(\kappa=1\)).

*Lean status.* The reversible-law zero-rate statement is formalised in
`LeanL2/ProjectAReversible.lean` (`edgeKLIntegral_eq_zero_of_revKernel_eq`,
`semiMarkovRateObs_eq_zero_of_revKernel_eq`). The injective-observation
equality case is formalised in `LeanL2/ProjectADissipation.lean`
(`fiberKL_of_injective`, `sum_fiberKL_eq_zero_of_injective`,
`observed_path_kl_eq_hidden_of_injective`).

### 3.3 Same observed law, unbounded hidden dissipation

The observed law does not determine the hidden dissipation. We first show an
exact logarithmic divergence family, then use it as a building block for the
full visibility spectrum and the strict-gap questions.

#### Theorem A9 (Same observed law, unbounded hidden dissipation)

Consider the three-block family of Theorem A7 with fixed block-level rates
\[
p=q=k=l=r_A=r_B=1,\qquad k_2+k_3=1,\qquad l_2+l_3=1,
\]
and arbitrary positive internal rates \(\alpha,\beta\) and entry splits
\(k_2,k_3,l_2,l_3\). Because the exits from \(D\) are state-independent and
the total rates \(k,l\) are fixed, the *observed* semi-Markov law (embedded
matrix \(P\), edge flux weights and waiting-time kernels) depends only on the
six fixed block rates and is completely independent of
\((k_2,k_3,l_2,l_3,\alpha,\beta)\). In particular \(R_{\mathrm{obs}}=0\) for every
choice.

1. **Zero hidden dissipation is achievable.** With
   \(k_2=l_2=\tfrac13\), \(k_3=l_3=\tfrac23\), \(\alpha=2\), \(\beta=1\),
   the hidden stationary distribution
   \((\pi_0,\pi_1,\pi_2,\pi_3)=\tfrac19(3,3,1,2)\) satisfies detailed balance
   on every hidden pair, so \(\sigma_{\mathrm{hidden}}=0\).
2. **Hidden dissipation is unbounded at the same observed law.** Take
   \(k_2=\tfrac13,k_3=\tfrac23,l_2=\tfrac34,l_3=\tfrac14\), \(\beta=1\) and
   send \(\alpha\to\infty\). The hidden stationary probabilities are
   \[
   \pi_0=\pi_1=\frac13,\qquad
   \pi_2=\frac{25}{36(\alpha+3)},\qquad
   \pi_3=\frac{11+12\alpha}{36(\alpha+3)}.
   \]
   The hidden flux \(J_{0,2}=\pi_0k_2=\tfrac19\) is constant, while
   \(J_{2,0}=\pi_2r_A\to0\). The corresponding pair contribution to the
   hidden entropy production is
   \[
   (J_{0,2}-J_{2,0})\log\frac{J_{0,2}}{J_{2,0}}\longrightarrow+\infty,
   \]
   and all other pair contributions are nonnegative; hence
   \(\sigma_{\mathrm{hidden}}\to+\infty\).

Consequently the observed semi-Markov law provides **no finite upper bound**
on hidden entropy production, even with only three observed blocks. The
universal lower bound of Theorem A4 is still sharp: in this family
\(R_{\mathrm{obs}}=0\) and the reversible lift attains \(\sigma_{\mathrm{hidden}}=0\).
The numerical test `test_same_observed_law_admits_zero_and_unbounded_hidden_sigma`
verifies the identical observed reduction and the growth of
\(\sigma_{\mathrm{hidden}}\) with \(\alpha\).

#### Corollary A9.1 (Exact logarithmic divergence in the A9 family)

In the three-block unbounded family of Theorem A9 with
\(k_2=\tfrac13,k_3=\tfrac23,l_2=\tfrac34,l_3=\tfrac14,\beta=1\), the hidden
entropy production satisfies
\[
\sigma_{\mathrm{hidden}}(\alpha)
 = \frac{13}{36}\log\alpha
   + \frac{9\log 3-4\log 2}{36} + o(1)
 \qquad(\alpha\to\infty).
\]
In particular \(\sigma_{\mathrm{hidden}}(\alpha)\to+\infty\) at rate
\(\frac{13}{36}\log\alpha\).

**Proof.** Insert the stationary probabilities
\(\pi_0=\pi_1=\frac13\), \(\pi_2=\frac{25}{36(\alpha+3)}\),
\(\pi_3=\frac{11+12\alpha}{36(\alpha+3)}\) into the pair-sum formula
\[
\sigma_{\mathrm{hidden}}
 = \sum_{i<j}(J_{ij}-J_{ji})\log\frac{J_{ij}}{J_{ji}},
 \qquad J_{ij}=\pi_i W_{ij}.
\]
Only pairs \((0,2)\) and \((1,2)\) have ratios growing like \(\alpha\):
\(J_{02}=1/9\), \(J_{20}=\pi_2\), \(J_{12}=1/4\), \(J_{21}=\pi_2\), giving
the logarithmic coefficient \(1/9+1/4=13/36\). The remaining pairs have
finite limits of their contributions minus their logarithmic parts; summing
the exact limits gives
\(\log(4/25)/9 + \log(3/5)/2 + (\log 3-\log 2)/9 + \log 2/2
 + 13\log(25/12)/36 = (9\log 3-4\log 2)/36\). ∎

Numerically, at \(\alpha=10^3\) the exact value is \(2.68225776\) versus
\(2.69210390\) from the two-term asymptotic; at \(\alpha=10^4\) the values are
\(3.52228599\) and \(3.52359296\) (the test
`test_three_block_unbounded_hidden_sigma_asymptotic` checks this convergence).

### 3.4 The observed rate splits into edge and timing parts

Waiting-time statistics can carry observed irreversibility even when the
embedded jump chain is reversible. The next result separates these two
contributions exactly.

#### Theorem A10 (Dissipation hierarchy and timing irreversibility)

Under the assumptions of Theorem A2, let \(P_{e,f}=\int_0^\infty
\phi_{e,f}(t)\,dt\), \(P^R_{e,f}=\int_0^\infty \phi^R_{e,f}(t)\,dt\),
\(\rho_e=J_e/A_{\mathrm{obs}}\), \(m=\sum_e\rho_e\bar\tau_e\) with
\(\bar\tau_e=\int_0^\infty t\sum_f\phi_{e,f}(t)\,dt\), and note that
\[
P^R_{e,f}=\frac{\rho_{f^R}}{\rho_{e^R}}P_{f^R,e^R}.
\]
Define the **embedded jump-chain rate**
\[
R_{\mathrm{edge}}
 = \frac1m\sum_{e\in E}\rho_e\sum_{f\in E}
   P_{e,f}\log\frac{P_{e,f}}{P^R_{e,f}}
 = \frac1m\sum_{e\in E}\rho_e\sum_{f\in E}
   P_{e,f}\log\frac{\rho_{e^R} P_{e,f}}{\rho_{f^R}P_{f^R,e^R}},
\]
where terms with \(P_{e,f}=0\) are omitted, and the **timing contribution**
\[
R_{\mathrm{time}}
 = \frac1m\sum_{e,f\in E}\rho_e
   \int_0^\infty \phi_{e,f}(t)
   \log\frac{\phi_{e,f}(t)/P_{e,f}}
              {\phi^R_{e,f}(t)/P^R_{e,f}}\,dt .
\]
Then:

1. exact decomposition
   \[
   R_{\mathrm{obs}}=R_{\mathrm{edge}}+R_{\mathrm{time}};
   \]
2. both parts are nonnegative and obey the hierarchy
   \[
   0\le R_{\mathrm{edge}}\le R_{\mathrm{obs}}\le\sigma_{\mathrm{hidden}};
   \]
3. \(R_{\mathrm{edge}}\) is the relative-entropy rate per unit time of the
   embedded directed-edge Markov chain against its time reversal, while
   \(R_{\mathrm{time}}\ge0\) is the average conditional KL divergence between the
   forward and reversed waiting-time densities given the adjacent edge pair
   \((e,f)\);
4. for an all-singleton (fully observed) partition \(R_{\mathrm{time}}=0\) and
   \(R_{\mathrm{edge}}=R_{\mathrm{obs}}=\sigma_{\mathrm{hidden}}\);
5. if the embedded edge chain is reversible under the edge involution
   \((\rho_{e^R} P_{e,f}=\rho_{f^R}P_{f^R,e^R})\), then \(R_{\mathrm{edge}}=0\),
   but \(R_{\mathrm{time}}\) (and hence \(R_{\mathrm{obs}}\)) may still be positive:
   observed irreversibility can be **purely timing-driven**.

**Proof.** For each pair \((e,f)\) with \(P_{e,f}>0\), write
\(\phi_{e,f}(t)=P_{e,f}p_{e,f}(t)\) and \(\phi^R_{e,f}(t)=P^R_{e,f}
p^R_{e,f}(t)\), where \(p_{e,f}\) and \(p^R_{e,f}\) are probability
densities on \(t>0\) (the reversed row is stochastic by Theorem A2). Then
\[
\int_0^\infty \phi_{e,f}(t)\log\frac{\phi_{e,f}(t)}{\phi^R_{e,f}(t)}\,dt
 = P_{e,f}\log\frac{P_{e,f}}{P^R_{e,f}}
   + P_{e,f}\int_0^\infty p_{e,f}(t)\log\frac{p_{e,f}(t)}{p^R_{e,f}(t)}\,dt .
\]
Multiplying by \(\rho_e/m\) and summing over \(e,f\) yields item 1. The second
term is a nonnegative weighted sum of KL divergences between probability
densities (Gibbs/Jensen), proving \(R_{\mathrm{time}}\ge0\); \(R_{\mathrm{edge}}\ge0\)
is the finite Gibbs inequality on each row or, equivalently, the
nonnegativity of entropy production of the finite Markov chain \(P\).
Combining with Theorem A4 gives the hierarchy in item 2. Item 3 is the
definition of the relative-entropy rate of a finite Markov chain (per jump)
divided by the mean inter-jump time \(m\), and the conditional-density reading
of the second term. Item 4: with singleton blocks the sojourn in block \(b\)
is exponential with the single exit rate \(\lambda_b\) of that hidden state,
so both \(p_{e,f}\) and \(p^R_{e,f}\) equal \(\lambda_b e^{-\lambda_b t}\);
hence \(R_{\mathrm{time}}=0\). Item 5: reversibility makes \(P^R_{e,f}=P_{e,f}\)
for every pair, so each jump-chain logarithm vanishes while the conditional
waiting-time laws may still differ. ∎

*Numerical illustration.* For the default canonical blind-cycle model,
\[
R_{\mathrm{obs}}=6.7663290801,\qquad
R_{\mathrm{edge}}=6.7651771778,\qquad
R_{\mathrm{time}}=0.0011519023,
\]
so almost all of the observed irreversibility is topological (edge-chain) and
only a fraction \(1.7\times10^{-4}\) comes from waiting-time asymmetry. In
contrast, the 36-model deterministic rank-one scan has timing fractions
ranging up to \(0.405\), and in additional random rank-one multi-block models
the timing fraction exceeds \(0.5\); thus timing can carry the dominant share
of observed dissipation even when the embedded edge chain is nearly
reversible. The Python API exposes this split through
`observed_rate_decomposition` and the fields `edge_kl_rate`,
`timing_kl_rate`, `timing_fraction`.

*Lean status.* The finite jump-chain layer is formalised in
`LeanL2/ProjectATiming.lean`: `revTransition_row_sum`,
`edgeChainKL_nonneg`, `edgeChainRate_nonneg`, and the zero-rate equality case
`edgeChainKL_eq_zero_of_detailed_balance` /
`edgeChainRate_eq_zero_of_detailed_balance`. The continuous-time
decomposition and its density-level nonnegativity are proved in the paper and
checked numerically.

### 3.5 Universal shielding and endpoint characterizations

Two-block and three-block hiding are not accidents: complete shielding
persists for every number of observed blocks, and the two endpoints of the
visibility interval admit exact characterizations.

#### Theorem A11 (Complete shielding for every number of observed blocks)

For every integer \(k\ge2\) there exists a family of hidden CTMCs with exactly
\(k\) observed blocks such that:

1. all members of the family satisfy Hypothesis R and induce the *same*
   observed semi-Markov law, whose embedded block process is reversible and
   has \(R_{\mathrm{obs}}=0\);
2. the family contains a reversible lift with \(\sigma_{\mathrm{hidden}}=0\);
3. the family contains lifts with \(\sigma_{\mathrm{hidden}}\) arbitrarily large
   (in particular \(\kappa=0\) with \(\sigma_{\mathrm{hidden}}>0\)).

Thus no fixed number of observed blocks forces positive visible dissipation,
and the sharpness/unboundedness phenomenon of Theorems A7–A9 is universal in
the block count.

**Proof.** For \(k=2\) take blocks \(A=\{0\}\), \(B=\{1,2\}\) with generator
rates
\[
0\to1:\tfrac13,\quad 0\to2:\tfrac23,\quad
1\to0:1,\quad 2\to0:1,\quad
1\to2:\alpha,\quad 2\to1:\beta,
\]
and \(\beta=1\). Exits from \(B\) to \(A\) have rate \(1\) from both hidden
states, so by the transparent-block argument (Theorem A7) the waiting time in
\(B\) is exponential with rate \(1\) independent of entry and of
\((\alpha,\beta)\); the waiting time in \(A\) is exponential with rate \(1\).
Hence the observed law is a two-block alternating renewal process and
\(R_{\mathrm{obs}}=0\). For the symmetric split \(k_1=k_2=\tfrac12\) and
\(\alpha=\beta=1\), detailed balance holds and \(\sigma_{\mathrm{hidden}}=0\).
For the asymmetric split \((1/3,2/3)\), the internal current is nonzero and
\(\sigma_{\mathrm{hidden}}\to\infty\) as \(\alpha\to\infty\) (the flux
\(J_{01}=\pi_0/3\) stays bounded away from zero while
\(J_{10}=\pi_1=O(1/\alpha)\to0\)). This proves the \(k=2\) case.

For \(k=3\), use the family of Theorem A9. For \(k\ge4\), start from the
three-block construction of Theorem A9 and attach \(k-3\) additional
singleton blocks \(E_m=\{\ast_m\}\) to block \(A=\{0\}\) with rates
\[
0\to \ast_m:1,\qquad \ast_m\to0:1 .
\]
At stationarity every new state satisfies \(\pi_{\ast_m}=\pi_0\); the
original balance equations for the four hidden states are preserved because
each new reversible pair contributes equal incoming and outgoing flux at
\(0\). Hence the hidden stationary vector on the original four states is
simply rescaled by \(3/k\) (so that, with
\(\pi_0=\pi_1=1/k\) and \(\pi_{\ast_m}=1/k\), the total mass is one), the
internal current in \(D=\{2,3\}\) remains nonzero, and the new edges
contribute zero entropy production. The hidden entropy production is
therefore \((3/k)\) times that of the three-block model (up to the
zero-contribution leaves), so it is positive for the non-reversible choice
and diverges as \(\alpha\to\infty\). The observed block process is the
previous reversible three-block process with extra reversible singleton
branches (all block weights equal to \(1/k\)), hence is a reversible CTMC on
\(k\) blocks with \(R_{\mathrm{obs}}=0\). Taking the reversible choice on
\((A,B,D)\) gives \(\sigma_{\mathrm{hidden}}=0\), while the choice with
\(\alpha\to\infty\) gives \(\sigma_{\mathrm{hidden}}\to\infty\). ∎

The construction is checked for \(k=2,\dots,6\) in
`test_complete_shielding_all_block_counts_two_to_six`, and the deterministic
scan `examples/project_a_hidden_dissipation_scan.py` records 20 models for
\(k=2,\dots,5\) with identical observed reduction (maximum observed-law
difference \(1.1\times10^{-16}\)), reversible lifts with
\(\sigma_{\mathrm{hidden}}\le8.2\times10^{-32}\), and non-reversible lifts with
\(\sigma_{\mathrm{hidden}}\in[0.0385,2.6823]\) while \(R_{\mathrm{obs}}\le
2.8\times10^{-32}\). The general
transparent-block algebraic step—that a finite-dimensional sub-generator with
constant row sum \(-s\) and state-independent exit vector \(r_0\mathbf 1\)
produces the single-exponential kernel \(r_0e^{-st}\) for every entry
distribution \(v\) with \(\sum_i v_i=1\)—is formalised in Lean as
`phaseKernelGen_transparent` (`LeanL2/ProjectATransparent.lean`).

#### Theorem A12 (Exact endpoint characterizations of visibility)

Under the assumptions of Theorem A2, suppose the observed kernels are
absolutely continuous and the forward/reverse supports are compatible.

1. \(R_{\mathrm{obs}}=0\) iff \(\phi^R_{e,f}(t)=\phi_{e,f}(t)\) for Lebesgue-a.e.
   \(t>0\) and every compatible pair \(e,f\). Equivalently, the observed block
   process is time-reversal invariant.
2. \(R_{\mathrm{obs}}=\sigma_{\mathrm{hidden}}\) iff \(\sigma_{\mathrm{cond}}=0\) iff the
   conditional hidden path law given the observed block path is
   time-reversal invariant (in the long-time rate sense of Theorem A4).
3. Whenever \(\sigma_{\mathrm{hidden}}>0\),
   \[
   \kappa=0\iff R_{\mathrm{obs}}=0\iff\text{observed reversibility},
   \qquad
   \kappa=1\iff \sigma_{\mathrm{cond}}=0.
   \]
4. Both endpoints are attainable for every \(k\ge2\): injective observation
   gives \(\kappa=1\), while Theorem A11 gives \(\kappa=0\) together with
   \(\sigma_{\mathrm{hidden}}>0\) for every \(k\ge2\).

**Proof.** By Theorem A3,
\[
R_{\mathrm{obs}}
 = \frac{1}{m}\sum_{e\in E}\rho_e\sum_{f\in E}
   \int_0^\infty \phi_{e,f}(t)\log
     \frac{\phi_{e,f}(t)}{\phi^R_{e,f}(t)}\,dt .
\]
For each fixed \(e\), the sum over \(f\) and integral over \(t\) is a
nonnegative weighted KL divergence between the joint forward and reversed
laws of the next edge and waiting time given \(e\) (Gibbs' inequality);
summing over \(e\) with positive weights \(\rho_e\) gives \(R_{\mathrm{obs}}=0\)
iff every such \(e\)-term vanishes. For absolutely continuous densities with
compatible supports this is equivalent to
\(\phi^R_{e,f}=\phi_{e,f}\) a.e. for every \(f\) (standard KL equality
case). Item 2 is
the equality case of the residual decomposition
\(\sigma_{\mathrm{hidden}}=R_{\mathrm{obs}}+\sigma_{\mathrm{cond}}\) with
\(\sigma_{\mathrm{cond}}\ge0\) established in Theorem A4; item 3 restates items 1–2
in terms of \(\kappa=R_{\mathrm{obs}}/\sigma_{\mathrm{hidden}}\). Item 4 combines
Theorem A8 (injective observation) with Theorem A11 (complete shielding).
The Lean formalisation covers the forward zero-rate direction
(`ProjectAReversible.lean`), the injective equality case
(`ProjectADissipation.lean`) and the reversible jump-chain layer
(`ProjectATiming.lean`); the almost-everywhere converse is proved here at the
measure-theoretic level. ∎

### 3.6 Full visibility spectrum, strict non-attainment and tight lifts

We now fix an irreversible observed law and ask which values of hidden
dissipation and \(\kappa\) are realizable, then turn to the canonical strict
gap and to the residual-free (tight) lifts.

#### Theorem A14 (Full visibility spectrum at a fixed irreversible observed law)

Fix \(p>q>0\), \(v_1\in(0,1)\), \(v_2=1-v_1\), and \(\beta>0\). Consider four
observed blocks \(A=\{a\}\), \(B=\{b\}\), \(C=\{c\}\), \(D=\{d_1,d_2\}\) and
the hidden CTMC with rates
\[
\begin{aligned}
&A\to B,\;B\to C: p, && B\to A,\;C\to B: q,\\
&C\to d_i: p v_i,\quad d_i\to A: p, && A\to d_i: q v_i,\quad d_i\to C: q,\\
&d_1\to d_2:\alpha,\qquad d_2\to d_1:\beta ,
\end{aligned}
\]
with all other off-diagonal rates zero and \(\alpha>0\), \(i=1,2\). Then:

1. Hypothesis R holds. For every \(\alpha>0\) the observed block process is the
   *same* four-state CTMC with clockwise rate \(p\) and counter-clockwise rate
   \(q\), independent of \(\alpha,\beta,v_1\); its observed entropy-production
   rate is
   \[
   R_{\mathrm{obs}}=(p-q)\log\frac pq>0.
   \]
2. The hidden stationary distribution is
   \[
   \pi_A=\pi_B=\pi_C=\frac14,\qquad
   \pi_{d_1}=\frac{(p+q)v_1+\beta}{4(p+q+\alpha+\beta)},\qquad
   \pi_{d_2}=\frac{(p+q)v_2+\alpha}{4(p+q+\alpha+\beta)}.
   \]
3. At
   \[
   \alpha_*:=\frac{\beta v_2}{v_1}
   \]
   one has \(\pi_{d_1}=v_1/4\), \(\pi_{d_2}=v_2/4\), the internal current
   between \(d_1,d_2\) vanishes, and
   \[
   \sigma_{\mathrm{hidden}}(\alpha_*)=R_{\mathrm{obs}},\qquad \kappa(\alpha_*)=1.
   \]
4. As \(\alpha\to\infty\),
   \[
   \sigma_{\mathrm{hidden}}(\alpha)
   =\frac{(p+q)v_1}{4}\log\alpha+O(1)\longrightarrow+\infty .
   \]
5. The map \(\alpha\mapsto\sigma_{\mathrm{hidden}}(\alpha)\) is continuous on
   \((0,\infty)\), and its image is exactly \([R_{\mathrm{obs}},\infty)\).
   Consequently, for the *same* irreversible observed semi-Markov law, the
   visibility functional attains every value
   \[
   \{\kappa(\alpha):\alpha>0\}=(0,1],
   \]
   with \(\kappa=1\) attained at \(\alpha=\alpha_*\) and \(\kappa\to0^+\) as
   \(\alpha\to\infty\).

**Proof.** The block \(D\) is transparent: its sub-generator has constant row
sum \(-(p+q)\), and both hidden states exit to \(A\) with rate \(p\) and to
\(C\) with rate \(q\). By the transparent-block calculation (Theorem A7 and,
in general finite dimension, `phaseKernelGen_transparent`),
\[
v\,e^{tQ_D}r_{D,A}=p\,e^{-(p+q)t},\qquad
v\,e^{tQ_D}r_{D,C}=q\,e^{-(p+q)t}
\]
for any entry distribution \(v\); all singleton blocks have exponential
sojourns of the same total rate \(p+q\). Therefore the observed block process
is the four-state CTMC with clockwise rate \(p\) and counter-clockwise rate
\(q\), independent of \(\alpha,\beta,v\). Its uniform stationary distribution
gives the observed activity and entropy production
\[
R_{\mathrm{obs}}
 = 4\cdot\frac{(p-q)}{4}\log\frac pq
 =(p-q)\log\frac pq>0.
\]

Stationarity of the hidden chain at the singleton states is immediate from
\(\pi_A=\pi_B=\pi_C=1/4\) and \(\pi_{d_1}+\pi_{d_2}=1/4\); at \(d_1\) the
balance is
\[
(p+q+\alpha)\pi_{d_1}
 = \frac{(p+q)v_1}{4}+\beta\pi_{d_2},
\]
which gives the stated \(\pi_{d_1}\) and \(\pi_{d_2}\).

At \(\alpha=\alpha_*=\beta v_2/v_1\) these become
\(\pi_{d_1}=v_1/4,\ \pi_{d_2}=v_2/4\), and
\(\alpha_*\pi_{d_1}=\beta\pi_{d_2}\), so the pair \((d_1,d_2)\) contributes
zero to \(\sigma_{\mathrm{hidden}}\). The remaining non-zero hidden pair
contributions at \(\alpha_*\) are:
- \(A\leftrightarrow B\) and \(B\leftrightarrow C\), each equal to
  \(\frac{p-q}{4}\log(p/q)\);
- \(A\leftrightarrow d_i\) and \(C\leftrightarrow d_i\), each equal to
  \(\frac{(p-q)v_i}{4}\log(p/q)\); summed over \(i=1,2\) this gives another
  \(\frac{p-q}{4}\log(p/q)\) for each of the two block adjacencies.

Their sum is \((p-q)\log(p/q)=R_{\mathrm{obs}}\). By Theorem A4,
\(\sigma_{\mathrm{hidden}}\ge R_{\mathrm{obs}}\) always; thus
\(\sigma_{\mathrm{hidden}}(\alpha_*)=R_{\mathrm{obs}}\) is the sharp minimum.

For large \(\alpha\), the explicit formula for \(\pi_{d_1}\) gives
\(\pi_{d_1}=O(1/\alpha)\) and \(\pi_{d_2}\to1/4\). Consider the hidden pairs
\((A,d_1)\) and \((C,d_1)\). Their forward fluxes are the positive constants
\[
J_{A,d_1}=\frac{q v_1}{4},\qquad J_{C,d_1}=\frac{p v_1}{4},
\]
while their reverse fluxes are \(\pi_{d_1}p=O(1/\alpha)\) and
\(\pi_{d_1}q=O(1/\alpha)\), respectively. Hence these two nonnegative pair
contributions alone yield
\[
\sigma_{\mathrm{hidden}}(\alpha)\ge
 \frac{(p+q)v_1}{8}\log\alpha-O(1)\to+\infty.
\]
All remaining pair contributions are \(O(1)\), while the two pairs above
have exact leading terms \(\frac{qv_1}{4}\log\alpha\) and
\(\frac{pv_1}{4}\log\alpha\); hence
\(\sigma_{\mathrm{hidden}}(\alpha)=\frac{(p+q)v_1}{4}\log\alpha+O(1)\).
Finally, \(\sigma_{\mathrm{hidden}}(\alpha)\) is a finite sum of continuous
functions of \(\alpha>0\) (rational stationary weights times logarithms of
positive flux ratios); since it equals \(R_{\mathrm{obs}}\) at \(\alpha_*\) and
tends to \(+\infty\), the intermediate value theorem gives every value in
\([R_{\mathrm{obs}},\infty)\). Dividing by the fixed \(R_{\mathrm{obs}}>0\) yields
\((0,1]\) for \(\kappa\). ∎

*Numerical check.* For \(p=2\), \(q=1\), \(v_1=0.7\), \(\beta=1\) one has
\(R_{\mathrm{obs}}=\log 2\approx0.693147\) and \(\alpha_*=3/7\). The deterministic
scan records identical observed \(P\), flux weights and mean waiting time up
to \(1.7\times10^{-16}\), \(\sigma_{\mathrm{hidden}}(\alpha_*)=\log 2\) to machine
precision (\(\kappa=1\)), and \(\sigma_{\mathrm{hidden}}\) increasing for
\(\alpha\ge\alpha_*\) up to \(4.7466\) at \(\alpha=10^3\), where
\(\kappa=0.1460\); the test
`test_full_visibility_spectrum_fixed_irreversible_observed_law` checks these
identities and the explicit stationary distribution.

*Lean status.* The observed-law independence uses the finite-dimensional
transparent-block theorem `phaseKernelGen_transparent`
(`ProjectATransparent.lean`); the explicit stationary-distribution algebra,
entropy-production limits and intermediate-value spectrum are proved in the
paper and checked numerically.

#### Theorem A15 (Strict non-attainment of the data-processing bound for the canonical law)

Assume \(a,b,c,d>0\), \(\rho>0\) and \(\rho\ne1\). Let \(W'\) be any finite-state
hidden CTMC with deterministic block partition satisfying Hypothesis R and
inducing the same observed semi-Markov law as the canonical blind-cycle model,
and assume \(\sigma_{\mathrm{hidden}}<\infty\). Then
\[
\sigma_{\mathrm{cond}}>0,\qquad
\sigma_{\mathrm{hidden}}>R_{\mathrm{obs}}.
\]
Thus no finite Markov-renewal hidden lift of the canonical observed law
attains the data-processing bound \(\sigma_{\mathrm{hidden}}=R_{\mathrm{obs}}\).

**Proof.** In block \(D\), write the hidden state space as \(I\), the block
sub-generator as \(Q=(Q_{ij})\), the entry distributions from blocks
\(A,B\) as \(v_A,v_B\), and the exit-rate vectors to \(A,B\) as
\(r_A,r_B\). The four observed D-block kernels are
\[
H_{ac}(t)=v_a e^{tQ}r_c,\qquad a,c\in\{A,B\}.
\]
The conditional residual rate is a nonnegative weighted average of the
conditional KL divergences between the forward hidden path law and its time
reversal inside the \(D\)-sojourns (given the observed block path). If
\(\sigma_{\mathrm{cond}}=0\), then for almost every observed D-sojourn with
endpoints \(a,c\) and duration \(t\), the conditional hidden path densities
satisfy
\[
\frac{w_{ac}(\gamma)}{H_{ac}(t)}
 =\frac{w_{ca}(\gamma^R)}{H_{ca}(t)}
\]
for almost every hidden path \(\gamma\) of duration \(t\), where
\(w_{ac}(\gamma)\) is the forward path weight through hidden states of \(D\)
and \(\gamma^R\) denotes the reversed path. The holding-time exponential
factors cancel between \(\gamma\) and \(\gamma^R\), and the product of
rates and boundary weights does not depend on the holding times. Hence
\[
\frac{w_{ac}(\gamma)}{w_{ca}(\gamma^R)}
 =\frac{H_{ac}(t)}{H_{ca}(t)}
\]
has a left-hand side independent of \(t\). Integrating over hidden paths of
duration \(t\), or simply letting \(t\) vary with the same jump sequence,
forces
\[
\frac{H_{ac}(t)}{H_{ca}(t)}=\lambda_{ac}
\]
for a constant \(\lambda_{ac}\) independent of \(t\). Differentiating at
\(t=0\) yields the necessary condition
\[
H'_{ac}(0)H_{ca}(0)-H_{ac}(0)H'_{ca}(0)=0.
\]
For the canonical block \(D\), with \(Q_D,v_A,v_B,r_A,r_B\) as in
Section 2.3, direct differentiation of \(e^{tQ_D}\) at \(t=0\) gives
\[
H_{AB}(0)=\frac{ad}{a+b},\qquad H_{BA}(0)=a\rho,
\]
\[
H'_{AB}(0)=-\frac{d(a^2\rho+ac\rho+ad-bc)}{a+b},\qquad
H'_{BA}(0)=-\rho(a^2\rho+ac\rho+ad-bc\rho),
\]
and therefore
\[
H'_{AB}(0)H_{BA}(0)-H_{AB}(0)H'_{BA}(0)
 =\frac{abcd\,\rho(1-\rho)}{a+b}.
\]
For \(a,b,c,d,\rho>0\) and \(\rho\ne1\) this is nonzero, a contradiction.
Hence \(\sigma_{\mathrm{cond}}>0\), and
\(\sigma_{\mathrm{hidden}}=R_{\mathrm{obs}}+\sigma_{\mathrm{cond}}>
R_{\mathrm{obs}}\). ∎

*Remarks.* (i) The argument is independent of the hidden dimension inside
blocks and applies to arbitrary finite Markov-renewal realizations, including
non-minimal positive realizations. (ii) More generally it shows that
conditional reversibility forces every channel-kernel ratio
\(H_{ac}(t)/H_{ca}(t)\) to be constant in \(t\); Theorem A14's transparent
block has this property (all channels decay as \(e^{-st}\)), whereas the
canonical block has a nonzero Wronskian. (iii) The theorem establishes
pointwise strict inequality for every finite lift; the stronger uniform
statement \(\inf(\sigma_{\mathrm{hidden}}-R_{\mathrm{obs}})>0\) over all
lifts is proved in Theorem A19 below (with a non-explicit positive constant;
the explicit two-state constant \(0.1799\) is Theorem A18).

*Lean status.* The exact algebraic obstruction is formalized in
`LeanL2/ProjectAStrictGap.lean`:
`strictGap_wronskian_ne_zero` and `strictGap_wronskian_pos` prove
\[
H'_{AB}(0)H_{BA}(0)-H_{AB}(0)H'_{BA}(0)
 =\frac{abcd\,\rho(1-\rho)}{a+b}\ne0
\]
under the stated positivity and \(\rho\ne1\) (or \(0<\rho<1\)). The passage
from \(\sigma_{\mathrm{cond}}=0\) to path-weight constancy is proved in the
paper at the measure-theoretic level.

#### Theorem A16 (Characterisation of residual-free Markov-renewal lifts)

Consider a finite hidden Markov-renewal lift satisfying Hypothesis R. For a
block \(b\), let \(I_b\) be its hidden state set, \(Q_b\) the sub-generator,
\(v_{a,b}(i)\) the entry distribution into \(D\) from an incident block \(a\),
and \(r_{b,a}(i)\) the exit rate from \(i\) to \(a\). Assume that all entries,
exits and off-diagonal transitions under consideration are strictly positive
on the communicating support of each block. Then \(\sigma_{\mathrm{cond}}=0\)
if and only if for every block \(b\) there exist positive weights
\(\gamma_b:I_b\to(0,\infty)\) and constants \(c_{a,b}>0\) (one per incident
block \(a\)) such that
\[
\gamma_b(i)Q_b(i,j)=\gamma_b(j)Q_b(j,i)
\qquad\forall i,j\in I_b,
\]
and
\[
v_{a,b}(i)=c_{a,b}\,\gamma_b(i)\,r_{b,a}(i)
\qquad\forall i\in I_b,\ \forall a\sim b .
\]
In that case every conditional hidden bridge inside a block is invariant under
time reversal and \(\sigma_{\mathrm{hidden}}=R_{\mathrm{obs}}\). Conversely,
\(\sigma_{\mathrm{cond}}=0\) forces these identities.

**Proof.** Under Hypothesis R, conditional hidden paths in different block
sojourns are conditionally independent given the observed block path, so
\(\sigma_{\mathrm{cond}}=0\) iff for every block \(b\) and almost every
observed transition \(a\to b\to c\) and duration \(t\) the hidden bridge law
is time-reversal invariant. Fix \(b,a,c\) and write \(Q=Q_b\). Comparing a
zero-jump hidden path that stays in hidden state \(i\in I_b\) with its
reversed observed transition \(c\to b\to a\) gives
\[
v_{a,b}(i)r_{b,c}(i)=\lambda_{ac}v_{c,b}(i)r_{b,a}(i)
\]
for a constant \(\lambda_{ac}\) depending only on the channel pair. Comparing
a one-jump path \(i\to j\) with \(Q_{ij}>0\) and its reverse gives
\[
v_{a,b}(i)Q_{ij}r_{b,c}(j)
 =\lambda_{ac}v_{c,b}(j)Q_{ji}r_{b,a}(i).
\]
For positive support, the zero-jump equations imply that, for each \(i\),
the ratios \(v_{a,b}(i)/r_{b,a}(i)\) over incident blocks \(a\) differ only
by constants independent of \(i\); hence there are \(\gamma_b(i)>0\) and
\(c_{a,b}>0\) with \(v_{a,b}(i)=c_{a,b}\gamma_b(i)r_{b,a}(i)\). Substituting
into the one-jump equation and cancelling the positive boundary factors gives
\[
\gamma_b(i)Q_b(i,j)=\gamma_b(j)Q_b(j,i).
\]
Conversely, assume the two displayed identities. For a hidden path
\(x_0,\dots,x_n\) inside \(b\), the forward weight
\(v_{a,b}(x_0)\prod_k Q_b(x_k,x_{k+1})r_{b,c}(x_n)\) and the reverse-channel
weight \(v_{c,b}(x_n)\prod_k Q_b(x_{k+1},x_k)r_{b,a}(x_0)\) satisfy
\[
c_{c,b}\,W_{a\to c}(x)
 =c_{a,b}\,W_{c\to a}(x^R),
\]
because the product of \(\gamma_b\)-factors telescopes using detailed balance
(the finite-product identity is formalised in
`LeanL2/ProjectATightness.lean`, `path_weight_ratio_of_detailed_balance`).
The proportionality constant depends only on \(a,c\), not on the path or
duration, so every conditional hidden bridge is time-reversal invariant. If
this holds in every block, summing the block contributions gives
\(\sigma_{\mathrm{cond}}=0\). ∎

*Non-Markov tight example.* The criterion is not restricted to Markov
observed processes. Take blocks \(A=\{0\}\), \(B=\{1\}\), \(D=\{2,3\}\) and
hidden rates
\[
Q_D=\begin{pmatrix}-1.9&1.2\\0.8&-1.5\end{pmatrix}
\]
(including exits in the diagonal; row sums equal \(-0.7\)), exits from \(D\)
\[
r_{D,A}=(0.6,0.2),\qquad r_{D,B}=(0.1,0.5),
\]
weights \(\gamma=(0.4,0.6)\), and entry distributions
\[
v_{A,D}=\frac{\gamma\odot r_{D,A}}{\sum_i\gamma_i r_{D,A}(i)},
\qquad
v_{B,D}=\frac{\gamma\odot r_{D,B}}{\sum_i\gamma_i r_{D,B}(i)},
\]
with inter-block rates \(A\leftrightarrow B\) equal to \(0.7,1.1\) and total
entry rates \(A\to D\), \(B\to D\) equal to \(1.3,0.9\). Here
\(\gamma_1(1.2)=\gamma_2(0.8)=0.48\), and the entry/exit factorization holds
by construction. The observed \(D\)-waiting law is a genuine two-exponential
non-Markov kernel (\(Q_D\) has distinct eigenvalues), yet numerical evaluation
gives
\[
R_{\mathrm{obs}}=\sigma_{\mathrm{hidden}}\approx0.0356410502,\qquad
\mathrm{residual}\approx7\times10^{-18},\qquad \kappa=1.
\]
Thus Theorem A16 describes a strictly larger tight class than Markov observed
laws; the canonical blind-cycle block violates precisely the entry/exit
factorization (for \(\rho\ne1\)), which is the structural origin of
Theorem A15. The example is recorded in
`results/project_a/inverse_probe.json` (`tight_non_markov_example`).

### 3.7 Block normal form, certified two-state bound, and uniform gap

The final group of results concerns all finite positive realizations of the
canonical observed law: a normal form, an explicit two-state lower bound, and
a dimension-free uniform gap.

#### Proposition A17 (General block normal form, weak lumping and convexity defects)

Let \(H(t)=H(0)e^{tA_0}\) be the canonical four-channel \(D\)-block transfer
matrix, with \(A_0=R_0^{-1}Q_DR_0\). Let \((Q,V,R)\) be any finite positive
realization of \(H(t)\) (dimension \(m\), \(V\in\mathbb{R}^{2\times m}\),
\(R\in\mathbb{R}^{m\times2}\), \(Q\) Metzler, \(VR=H(0)\), and the Markov row-sum
relation \(Q\mathbf 1=-R\mathbf 1_2\)).

1. **Adapted block form.** Since \(VR=H(0)\) has rank \(2\), choose a basis
   whose first two vectors are the columns of \(R\) and whose remaining vectors
   span \(\ker V\). In this basis
   \[
   R'=\binom{I_2}{0},\qquad V'=(H(0)\;0),\qquad
   Q'=\begin{pmatrix}A_0&B\\ C&D\end{pmatrix},
   \]
   and
   \[
   BD^pC=0\qquad\text{for every }p\ge0.
   \]
   Indeed, the top-left block \(X(t)\) of \(e^{tQ'}\) satisfies
   \(X'=A_0X+BY\), \(Y'=CX+DY\), \(Y(0)=0\); the identities
   \(H(t)=H(0)X(t)=H(0)e^{tA_0}\) force \(BY(t)=0\) for all \(t\), and
   differentiating at \(t=0\) gives \(BD^pCA_0^q=0\) for all \(p,q\ge0\).
   Since \(A_0\) has two distinct eigenvalues, its powers span a unital
   two-dimensional algebra, so \(BD^pC=0\) for all \(p\).

2. **The invariant case \(C=0\).** If \(C=0\), then \(\operatorname{im}R\) is
   \(Q\)-invariant. Writing \(\mathbf 1'=S^{-1}\mathbf 1=(a;c)\) one has
   \(A_0a=-\mathbf 1_2\), \(Bc=0\) and \(Dc=0\). If \(c\ne0\), a vector in
   \(\ker V\) is annihilated by \(Q'\) (because \(C=0\) and \(Dc=Bc=0\)),
   producing a closed class inside \(D\) with zero exit flux, which contradicts
   irreducibility of the full hidden chain. Hence \(c=0\), i.e.
   \(\mathbf 1=Ra\in\operatorname{im}R\). With
   \(a=(\alpha,-\beta)\), \(\alpha=1/(\rho b)\),
   \(\beta=(a-b)/(bd)\), the rows of \(R\) satisfy
   \[
   r_B(i)=s\,r_A(i)-c_0,\qquad s=\alpha/\beta,\quad c_0=1/\beta.
   \]
   Let \(x_i=r_A(i)\) and \(h_i=(x_i-x_{\min})/(x_{\max}-x_{\min})\in[0,1]\).
   Then \(h\) and \(\mathbf 1-h\) span \(\operatorname{im}R\), and
   \[
   L=\binom{h}{\mathbf 1-h},\qquad
   Q_2=(LL^T)^{-1}LQL^T
   \]
   satisfies \(QL^T=L^TQ_2\), \(R=L^TR_2\) with \(R_2\ge0\) (the rows of
   \(R_2\) are the affine exit vectors evaluated at \(x_{\min},x_{\max}\)),
   and \(Q_2\) is Metzler: evaluating \(Q(\mathbf 1-h)\) at a state with
   \(h_i=0\), respectively \(Qh\) at a state with \(h_i=1\), gives a sum of
   nonnegative off-diagonal terms. Thus every \(C=0\) lift admits a stochastic
   weak lumping to a two-state positive realization of the same \(H(t)\).
   This weak lumping is **not** entropy-production monotone: for a four-state
   \(C=0\) lift with
   \(x=(1.02589433,2.12264414,4.38520181,9.04517865)\cdot10^{-5}\),
   one finds
   \[
   \sigma_{\mathrm{hidden}}\approx6.9766496
   <6.9860799\approx\sigma_{\mathrm{lumped}}.
   \]
   Hence pathwise data-processing (which requires deterministic strong
   lumping) cannot be applied directly to this stochastic aggregation.

3. **Convexity-defect identity.** Let
   \[
   \phi(u,v)=(u-v)\log\frac{u}{v},\qquad
   S_{\mathrm{blk}}=\sum_{\{X,Y\}\subset\{A,B,C,D\}}\phi(J_{XY},J_{YX}),
   \]
   where \(J_{XY}=\sum_{i\in X,j\in Y}\pi_iW_{ij}\). Writing
   \(K_{Ai}=J_{AD}v_A(i)\), \(E_{iA}=\pi_ir_A(i)\), and similarly for \(B\),
   convexity and homogeneity of \(\phi\) give
   \[
   \sigma_{\mathrm{hidden}}-S_{\mathrm{blk}}
    =\sum_{\{i,j\}\subset D}\phi(J_{ij},J_{ji})
     +\sum_{i\in D}\bigl[\phi(K_{Ai},E_{iA})-\phi(K_A,E_A)\bigr]
     +\sum_{i\in D}\bigl[\phi(K_{Bi},E_{iB})-\phi(K_B,E_B)\bigr]\ge0.
   \]
   The observed timing defect \(T_{\mathrm{blk}}=R_{\mathrm{obs}}-S_{\mathrm{blk}}\)
   is fixed by the observed law (\(T_{\mathrm{blk}}\approx0.0038462\) at default
   parameters), and therefore
   \[
   \sigma_{\mathrm{cond}}=\sigma_{\mathrm{hidden}}-R_{\mathrm{obs}}
   =\text{(the convexity defect sum above)}-T_{\mathrm{blk}}.
   \]
   For the canonical two-state lift the defect sum is \(\approx0.201627\);
   the certified two-state minimum corresponds to \(\approx0.194414\).

General lifts with \(B\ne0\) and \(C\ne0\) already exist at \(m=4\): choosing
rows of \(R\) on the exit line and solving for \(V\) with \(VR=H(0)\), the
\(K,L\) block parameters
\((\gamma_1,\gamma_2,b_0,b_1,d_{KL},d_L)
\approx(-1.565\cdot10^{-6},5.893\cdot10^3,-0.530,-1.172,0.182,-1.055)\)
give a Metzler generator with strictly positive off-diagonals, exact transfer
\(H(t)\), and \(\sigma_{\mathrm{hidden}}\approx7.084\). Hence neither the
three-state \(BC=0\) dichotomy nor the case \(C=0\) covers all lifts. ∎

#### Theorem A18 (Certified lower bound over all two-state realizations)

For every two-state positive realization \((Q_2,V_2,R_2)\) of the canonical
\(D\)-block transfer matrix \(H(t)\) at the default canonical parameters,
\[
\sigma_{\mathrm{hidden}}\ge R_{\mathrm{obs}}+0.1799
=6.946229080078659.
\]

**Proof.** Every two-state realization with \(V_2R_2=H(0)\) and the same
\(H'(0)\) is parameterized by an invertible similarity matrix
\[
T=\begin{pmatrix}u&1-u\\ v&1-v\end{pmatrix},\qquad
Q_2=T^{-1}Q_DT,\quad V_2=V_0T,\quad R_2=T^{-1}R_0,
\]
subject to the entrywise positivity constraints on
\(V_2,R_2,Q_2\)'s off-diagonal rates. The feasible set consists of two
components exchanged by swapping the hidden states; on the component \(u>v\)
it is the wedge
\[
0\le v\le v_{\mathrm{top}},\qquad L(v)\le u\le 10-9v,
\]
where \(L(v)=\max(1,r_0v)\),
\[
r_0=\frac{9+\sqrt{1000081}}{10},\qquad v_{\mathrm{top}}=\frac{10}{r_0+9},
\]
and the other component is its mirror image under \((u,v)\mapsto(1-u,1-v)\).

The proof is a vectorized interval branch-and-bound with outward rounding
(`nextafter`) on every arithmetic operation. For each box in \((u,v)\) we
enclose the transformed rates, the stationary masses of the two hidden \(D\)
states, and every pair contribution
\[
\phi(J_f,J_r)=(J_f-J_r)\log\frac{J_f}{J_r}
\]
in rigorous interval arithmetic. Since \(\phi\ge0\) and is monotone away from
the diagonal, an interval enclosure of \(J_f,J_r\) yields a rigorous lower
bound; boxes violating the nonnegativity constraints are discarded, and boxes
whose lower bound exceeds \(R_{\mathrm{obs}}+0.1799\) are certified. The run
certifies \(3{,}983{,}838\) boxes, discards \(178{,}076\) infeasible boxes,
terminates in \(29\) iterations with zero unresolved boxes and is recorded in
`results/project_a/two_state_certificate.json` (`proved: true`). ∎

*Remark.* The numerical global minimum in the two-state similarity class is
\(\sigma_{\min,D_2}\approx6.9568972457\), with
\(\sigma_{\min,D_2}-R_{\mathrm{obs}}\approx0.1905681656\); the interval
certificate proves the slightly weaker explicit bound \(0.1799\), with a
comfortable box margin.

#### Theorem A19 (Uniform strict gap for all finite Markov-renewal lifts)

Let the canonical blind-cycle model have default positive parameters
\(k=1,a=9/10,b=1/10,c=d=1,e=g=2\cdot10^{-4},\rho=10^{-4}\). Then there exists
a constant \(\Delta_0>0\) such that every finite Markov-renewal hidden lift
\(W'\) of the canonical observed law satisfies
\[
\sigma_{\mathrm{hidden}}(W')\ge R_{\mathrm{obs}}+\Delta_0.
\]
Together with Theorem A15 (strict inequality for each lift) and Theorem A18
(explicit lower bound \(0.1799\) in the two-state class), this proves that
\(\inf_{W'}(\sigma_{\mathrm{hidden}}(W')-R_{\mathrm{obs}})>0\) over all
finite hidden dimensions.

**Proof.** Assume for contradiction that there is a sequence of finite lifts
\(W^{(n)}\) with \(\sigma_{\mathrm{cond}}(W^{(n)})\to0\). Let \(Q_n\) be the
\(D\)-block sub-generator of \(W^{(n)}\), and let \(v_{n,a}\) and \(r_{n,a}\)
(\(a\in\{A,B\}\)) be its entry distributions into \(D\) and exit-rate vectors
from \(D\). The four observed \(D\)-kernels
\[
H_{ac}(t)=v_{n,a}e^{tQ_n}r_{n,c}\qquad(a,c\in\{A,B\})
\]
are fixed and strictly positive for \(t>0\) (at \(t=0\) all four are
nonnegative and \(H_{AB}(0),H_{BB}(0)>0\)).

By the conditional residual decomposition of Theorem A4, the \(D\)-block
contributes to \(\sigma_{\mathrm{cond}}\) a positive weighted sum of the
conditional relative entropies of hidden bridges,
\[
\mathrm{KL}\bigl(P^{(n)}_{ac,t}\,\|\,P^{(n),R}_{ca,t}\bigr)\ge0,
\qquad a,c\in\{A,B\},\ t>0,
\]
with weights \(J_{a,D}H_{ac}(t)\) where the stationary flux weights
\(J_{A,D},J_{B,D}>0\) are fixed by the observed law (all other blocks
contribute nonnegative terms). Hence, after passing to a subsequence,
\[
\mathrm{KL}\bigl(P^{(n)}_{ac,t}\,\|\,P^{(n),R}_{ca,t}\bigr)\longrightarrow0
\quad\text{for a.e. }t>0,\quad\text{for all }a,c\in\{A,B\}.
\tag{A19.1}
\]

Introduce the symmetric tilt at \(\theta=-1/2\):
\[
Q_n(-1/2)_{ij}=\sqrt{Q_n(i,j)Q_n(j,i)}\quad(i\ne j),\qquad
Q_n(-1/2)_{ii}=Q_n(i,i)=-q_{n,i},
\]
and \(u_{n,a}(i)=\sqrt{v_{n,a}(i)r_{n,a}(i)}\ge0\). For every
\(x\in\mathbb R^{I_n}\), using
\(q_{n,i}=\sum_{j\ne i}Q_n(i,j)+r_{n,A}(i)+r_{n,B}(i)\),
\[
x^TQ_n(-1/2)x
=-\sum_{i<j}\bigl(\sqrt{Q_n(i,j)}x_i-\sqrt{Q_n(j,i)}x_j\bigr)^2
 -\sum_i\bigl(r_{n,A}(i)+r_{n,B}(i)\bigr)x_i^2\le0.
\tag{A19.2}
\]
Thus \(A_n:=-Q_n(-1/2)\) is symmetric positive semidefinite. Define the
\(2\times2\) matrix
\[
S_n(t)_{ac}
 :=u_{n,a}^Te^{tQ_n(-1/2)}u_{n,c}
 =\sum_\gamma\sqrt{w_{ac}^{(n)}(\gamma,t)\,
 w_{ca}^{(n)}(\gamma^R,t)}
\qquad(a,c\in\{A,B\}),
\tag{A19.3}
\]
where the last equality follows by expanding the matrix exponential into
hidden paths (the factors \((\sqrt{Q_{ij}Q_{ji}})^2\) and
\(\sqrt{v_ar_a\,v_cr_c}\) reproduce the geometric mean of the forward and
reversed path weights). By Cauchy-Schwarz and the Hellinger bound
\(1-\mathrm{BC}\le\mathrm{KL}\),
\[
\frac{S_n(t)_{ac}}{\sqrt{H_{ac}(t)H_{ca}(t)}}
=\mathrm{BC}\bigl(P^{(n)}_{ac,t},P^{(n),R}_{ca,t}\bigr)
\ge1-\mathrm{KL}\bigl(P^{(n)}_{ac,t}\,\|\,P^{(n),R}_{ca,t}\bigr).
\]
Together with (A19.1), this gives entrywise convergence for a.e. \(t>0\) to
\[
S^*(t)=\begin{pmatrix}
H_{AA}(t) & \sqrt{H_{AB}(t)H_{BA}(t)}\\
\sqrt{H_{AB}(t)H_{BA}(t)} & H_{BB}(t)
\end{pmatrix}.
\tag{A19.4}
\]

For every fixed \(z\in\mathbb R^2\), put \(w_n=\sum_a z_a u_{n,a}\). By
(A19.2) and the spectral theorem,
\[
z^TS_n(t)z=w_n^Te^{tQ_n(-1/2)}w_n
 =\int_{[0,\infty)}e^{-t\mu}\,d\nu_{n,z}(\mu)
\]
is completely monotone in \(t\); its total mass
\(z^TS_n(0)z\le\sum_{a,c}|z_a z_c|\sqrt{H_{aa}(0)H_{cc}(0)}\) is uniformly
bounded in \(n\). Passing to a weakly convergent subsequence of the positive
measures \(\nu_{n,z}\) (Helly's selection theorem) shows that the a.e. limit
\(t\mapsto z^TS^*(t)z\) is continuous and equals a Laplace transform of a
positive measure for all \(t>0\). Hence \(z^TS^*(t)z\) is completely
monotone for every \(z\in\mathbb R^2\), i.e. \(S^*(t)\) is completely
monotone in Loewner order:
\[
(-1)^k S^{*(k)}(t)\succeq0
\qquad\forall k\ge0,\ t>0,
\tag{A19.5}
\]
and by continuity of \(S^*\) at \(t=0\) the same holds at \(t=0\).

At \(k=4,t=0\), however, the exact rational computation (Appendix C and
`examples/project_a_uniform_gap_certificate.py`) gives
\[
\det\bigl(S^{*(4)}(0)\bigr)
=-\frac{19013141023389858065568655756875554259743}
        {45000000000000000000000000000000000000000000000}
\approx-4.22514\cdot10^{-7}<0,
\]
contradicting (A19.5). Therefore no sequence of finite lifts with
\(\sigma_{\mathrm{cond}}\to0\) exists. Since \(\sigma_{\mathrm{cond}}\ge0\)
for every lift, this is equivalent to
\(\inf_{W'}\sigma_{\mathrm{cond}}(W')>0\). ∎

*Remark.* The proof is dimension-free and does not require a positive
realization reduction or a rate bound on hidden states. The constant
\(\Delta_0>0\) above is non-explicit (it is positive by contradiction); the
explicit two-state lower bound \(0.1799\) is supplied by Theorem A18. The
rational determinant certificate is exact and requires no floating-point
arithmetic; it is formalizable as a finite rational inequality.

---

## 4. Canonical blind-cycle model

### 4.1 Exact finite-\(\rho\) reduction

For the five-state generator \(W_\rho\) of Section 2.3, Hypothesis R holds and
the observed edge set has ten directed edges (all ordered pairs of distinct
blocks except \(C\leftrightarrow D\)). The singleton blocks have exponential
kernels; the two-state block \(D=\{3,4\}\) has the explicit spectral kernel
\[
\phi_{AD,DB}(t)
 = v_A e^{tQ_D} r_{D,B},\qquad
\phi_{AD,DA}(t)
 = v_A e^{tQ_D} r_{D,A},
\]
with \(Q_D=\begin{pmatrix}-(c+\rho b)&c\\ \rho c&-(\rho c+\rho a+d)\end{pmatrix}\)
and eigenvalues \(\lambda_\pm\) explicitly given by
\((\operatorname{tr}Q_D\pm\sqrt{\operatorname{disc}})/2\), \(\lambda_-<0\),
\(\lambda_+<0\), \(\lambda_+\ne\lambda_-\). Every entry of \(e^{tQ_D}\) is a
linear combination of \(e^{\lambda_+t},e^{\lambda_-t}\) (or
\(e^{\lambda t},te^{\lambda t}\) in the degenerate case), yielding a
two-exponential phase-type density.

### 4.2 Asymptotics of hidden and observed activity

In the unidirectional limit \(\rho=0\) the stationary hidden distribution is
\(\pi^0_i=\mathrm{bcPi}_i/\mathrm{bcDen}\) with
\[
\mathrm{bcDen}=cdg(a+b+e)+cdgk+cdek+bdgk+cgk(a+b).
\]
The hidden forward activity is
\[
A_{\mathrm{hidden}}
 = c d g k\,\frac{3a+4b+3e}{\mathrm{bcDen}},
\]
while the observed block-jump activity is
\[
A_{\mathrm{obs}}
 = 3 c d g k\,\frac{a+b+e}{\mathrm{bcDen}}.
\]
Their difference is the invisible internal flux
\[
A_{\mathrm{hidden}}-A_{\mathrm{obs}}
 = \pi_3^0 c
 = \frac{b d g k c}{\mathrm{bcDen}}.
\]

### 4.3 Visibility limit for the canonical blind-cycle model

#### Theorem B1 (Visibility limit — Lean-verified)

Let \(\pi_\rho\) be any stationary distribution of \(W_\rho\) (positive and
summing to one; in the irreducible positive model it is unique). Then as
\(\rho\to0^+\),
\[
\pi_\rho\to\pi^0,\qquad
\frac{\sigma_{\mathrm{hidden}}(\pi_\rho,W_\rho)}{\log(1/\rho)}
  \longrightarrow A_{\mathrm{hidden}},
\]
\[
\frac{R_{\mathrm{obs}}(\pi_\rho,W_\rho)}{\log(1/\rho)}
  \longrightarrow A_{\mathrm{obs}},
\qquad
\frac{R_{\mathrm{obs}}(\pi_\rho,W_\rho)}
     {\sigma_{\mathrm{hidden}}(\pi_\rho,W_\rho)}
 \longrightarrow \kappa
 = \frac{3(a+b+e)}{3a+4b+3e},
\]
and \(3/4\le\kappa\le1\). Moreover
\[
\frac{\sigma_{\mathrm{hidden}}-R_{\mathrm{obs}}}{\log(1/\rho)}
 \longrightarrow \pi_3^0 c.
\]

**Proof outline.** Stationary convergence follows by solving the `5 x 5`
stationary linear system with Cramer/adjugate continuity at \(\rho=0\), where
the limit matrix is invertible by the exact stationary balance. The entropy
production decomposes exactly into forward activity times
\(\log(1/\rho)\) plus the sum of forward flux times log-stationary ratios
(the reverse flux is \(O(\rho)\)). For \(R_{\mathrm{obs}}\), the exact
flux-form decomposition separates singleton-current contributions
(\(A,B,C\) blocks, whose block kernels are exponential) from the D-block
phase-type terms; the persistent D transition \(AD\to DB\) contributes
\(\pi_1^0(a+b)\) in the limit, while the remaining terms are \(O(\rho)\) or
bounded relative to \(\log(1/\rho)\). The total leading coefficient is
\(A_{\mathrm{obs}}=A_{\mathrm{hidden}}-\pi_3^0 c\), yielding the quotient limit and the
bounds. All steps, including the matrix-exponential estimates for the
\(2\times2\) block, are formalised in Lean (`VisibilityLimit.lean`,
`ObservedLimit.lean`, `DBlockBounds.lean`, `ObservedAsymptotics.lean`). ∎

---

## 5. Numerical validation and visibility scan

This section records the deterministic numerical checks that complement the
theorems: the visibility/timing scan, the hidden-dissipation families at a
fixed observed law, and the strict-gap probe.

### 5.1 Visibility and timing scan

The Python module `stochforge.semimarkov` implements the general reduction and
the exact quadrature of \(R_{\mathrm{obs}}\); the report function
`observed_dissipation_report` returns `sigma_hidden`, `R_obs`, `residual` and
`visibility_kappa` with data-processing diagnostics. Tests in
`tests/test_semimarkov.py` cover identity observation, reversible chains,
the canonical regression value
\(R_{\mathrm{obs}}/\sigma_{\mathrm{hidden}}=0.9716000275452624\) at default parameters,
and random rank-one multi-block models of sizes `[2,2]`, `[2,3]`, `[3,2]`,
`[1,3,2]`.

A deterministic scan (`examples/project_a_visibility_scan.py`,
artefact `results/project_a/visibility_scan.json`) evaluates 36 random
rank-one renewal-lumpable models across block-size profiles `[1,2]`, `[2,1]`,
`[2,2]`, `[1,3]`, `[3,1]`, `[1,2,1]`, `[2,1,1]`, `[1,1,2]`, `[2,2,2]`
(4 trials each). Summary:

| quantity | value |
|---|---:|
| records | 36 |
| two-block records | 20 |
| two-block \(\max |R_{\mathrm{obs}}|\) | 0.0 |
| all `data_processing_ok` | true |
| all `residual_nonnegative` | true |
| multi-block (`>=3` blocks) \(\kappa_{\min}\) | 0.001047 |
| multi-block (`>=3` blocks) \(\kappa_{\max}\) | 0.968940 |
| multi-block timing fraction \(R_{\mathrm{time}}/R_{\mathrm{obs}}\) min | \(7.94\times10^{-7}\) |
| multi-block timing fraction \(R_{\mathrm{time}}/R_{\mathrm{obs}}\) max | 0.405387 |
| all hierarchy \(R_{\mathrm{edge}}\le R_{\mathrm{obs}}\) | true |

Thus two-block shielding is exact numerically as proved in Theorem A6, while
already three observed blocks permit very small visibility
\(\kappa\approx10^{-3}\), far below the canonical blind-cycle interval
\([3/4,1]\). This suggests that the canonical model is a *bounded-visibility*
regime rather than a universal upper bound for coarse-grained inference.
### 5.2 Hidden-dissipation scan at fixed observed laws

The dedicated hidden-dissipation scan
(`examples/project_a_hidden_dissipation_scan.py`,
`results/project_a/hidden_dissipation_scan.json`) complements this picture:
for \(k=2,\dots,5\), 20 models share the same observed reduction up to
\(10^{-16}\), include reversible lifts with \(\sigma_{\mathrm{hidden}}\approx0\),
and include non-reversible lifts with \(\sigma_{\mathrm{hidden}}\) up to
\(2.68\) while \(R_{\mathrm{obs}}=0\), confirming Theorem A11 and the absence of a
finite upper bound. Its fixed-irreversible-law block confirms Theorem A14:
for \(p=2,q=1,v_1=0.7,\beta=1\) the observed rate is exactly \(\log
2\approx0.693147\) across all \(\alpha\), the observed reduction agrees to
\(1.7\times10^{-16}\), \(\sigma_{\mathrm{hidden}}(\alpha_*)=\log 2\) with
\(\kappa=1\), and at \(\alpha=10^3\) one has \(\sigma_{\mathrm{hidden}}=4.7466\)
and \(\kappa=0.1460\). The canonical default decomposition gives
\(R_{\mathrm{edge}}=6.7651771778\), \(R_{\mathrm{time}}=0.0011519023\), whereas the
36-model scan attains \(R_{\mathrm{time}}/R_{\mathrm{obs}}=0.405\) and additional
random models exceed \(0.5\).

### 5.3 Strict-gap probe and computer-assisted certificates

The strict-gap probe (`examples/project_a_inverse_probe.py`,
`results/project_a/inverse_probe.json`) quantifies the canonical obstruction
of Theorem A15. For the default parameters,
\[
R_{\mathrm{obs}}=6.7663290801,\qquad
\sigma_{\mathrm{original}}=6.9641096009.
\]
Over the two-state similarity family of block-D realizations the global
minimum is
\[
\sigma_{\min,D_2}=6.9568972457,\qquad
\sigma_{\min,D_2}-R_{\mathrm{obs}}=0.1905681656>0,\qquad
\kappa_{\max}=0.9726073048<1,
\]
with the observed rate preserved to \(3\times10^{-15}\). Transparent
two-state extensions of \(A,B,C\) and lumpable splittings of \(D\) do not
lower this minimum; an exploratory random search over 3-state positive
realizations found no lower exact fit (all fits found were lumpable
refinements or had larger \(\sigma\)). Three further canonical parameter
sets also gave positive two-state gaps. The numerical minimization is
upgraded to a rigorous statement for the entire two-state class by the
outward-rounded interval certificate of Theorem A18
(`examples/project_a_two_state_certificate.py`, artefact
`results/project_a/two_state_certificate.json`): \(3{,}983{,}838\) boxes
certified, \(178{,}076\) infeasible boxes discarded, \(29\) iterations, zero
unresolved boxes, and
\[
\sigma_{\mathrm{hidden}}(u,v)\ge R_{\mathrm{obs}}+0.1799
=6.946229080078659
\]
for every feasible \((u,v)\), including the boundary. This is not merely a
numerical minimum; it is a computer-assisted interval proof over the
two-dimensional positive-realization class. Lifts with three or more hidden
states inside \(D\) are covered by the dimension-free complete-monotonicity
argument of Theorem A19; the latter proves existence of a positive uniform
constant without making it explicit, while Theorem A18 supplies the explicit
two-state value \(0.1799\). The exact rational fourth-derivative determinant
certificate for Theorem A19 is in
`examples/project_a_uniform_gap_certificate.py` and
`results/project_a/uniform_gap_certificate.json`.
The same artefact also records the non-Markov tight example of Theorem A16,
with
\[
R_{\mathrm{obs}}=0.0356410502,\qquad
\sigma_{\mathrm{hidden}}-R_{\mathrm{obs}}\approx7\times10^{-18},
\]
while the hidden \(D\)-block has distinct eigenvalues \(-0.7,-2.7\), so its
observed waiting law is non-exponential.

![](figures/project_a_visibility_scan.png)

**Figure 1.** Deterministic rank-one visibility scan. (a) Two-block models
(blue) have \(\kappa=0\), while multi-block models (red) span roughly
\(10^{-3}\) to \(0.97\); the dashed line is the canonical lower bound
\(3/4\). (b) The timing fraction \(R_{\mathrm{time}}/R_{\mathrm{obs}}\) for models with
at least three blocks, showing purely topological as well as strongly
timing-dominated observed irreversibility.

![](figures/project_a_full_spectrum.png)

**Figure 2.** Hidden-dissipation ranges at fixed observed laws. (a) For
\(k=2,\dots,5\) the non-reversible lifts share the observed reduction with
\(R_{\mathrm{obs}}=0\) (numerically at \(10^{-32}\)) while \(\sigma_{\mathrm{hidden}}\)
grows with \(\alpha\); reversible lifts give \(\sigma_{\mathrm{hidden}}=0\).
(b) The fixed irreversible four-block law of Theorem A14:
\(\sigma_{\mathrm{hidden}}(\alpha)\) (left axis, blue) attains the sharp lower
bound \(R_{\mathrm{obs}}=\log2\) (dashed) at \(\alpha_*=3/7\), while
\(\kappa(\alpha)\in(0,1]\) (right axis, purple) covers the full interval.

---

## 6. Formal verification in Lean 4 + Mathlib

The Lean development is in `lean_l2/LeanL2/`. All files and declarations
listed below are compiled by `lake build LeanL2.Axioms` (which imports the
library); the axiom audit reports only
`[propext, Classical.choice, Quot.sound]` for all audited declarations, with
no `sorry`/`admit` in the source.

### 6.1 Finite-state semi-Markov and canonical layers (L2/L3)

- `FiniteKL.lean` — finite Gibbs inequality and deterministic data-processing
  (`gibbs_finset`, `klDiv_nonneg`, `klDiv_push_le`).
- `HMMPath.lean` — finite-horizon hidden and observed path KL
  (`pathWeight_klDiv_eq`, `observed_path_kl_le_sigma`).
- `CTMC.lean`, `CTMCIntegral.lean` — time-reversed generator, uniformization,
  \(\sigma_{\mathrm{CTMC}}=\lambda\sigma_{\mathrm{DTMC}}\), skeleton bound.
- `SemiMarkovHidden.lean`, `PhaseType.lean` — abstract semi-Markov rate,
  finite-path reversal, reversed kernel row-stochasticity.
- `CanonicalPhase.lean`, `CanonicalSemiMarkov.lean` — canonical blind-cycle
  model, explicit D-block phase-type kernel, exact `canonicalRObs`.
- `VisibilityLimit.lean`, `ObservedLimit.lean`, `DBlockBounds.lean`,
  `ObservedAsymptotics.lean` — complete proof of Theorem B1 for the canonical
  model (`canonicalRObs_div_sigma_tendsto`).

### 6.2 Project A general core

- `ObservedReduction.lean` — general finite matrix-exponential shift/positivity
  layer (`matrix_exp_shift_general`, `matrix_exp_entry_nonneg_of_shift_general`,
  `phaseKernelGen_nonneg_of_shift`), general block reduction data
  (`obsBlockSubGenerator`, `obsEntryFlux`, `obsEntryVec`, `obsExitVec`,
  `obsEdgeKernel`) and nonnegativity of observed edge kernels.
- `ProjectAResolvent.lean` — resolvent fundamental matrix
  (`obsFundamental`), embedded kernel (`obsEmbeddedP`), flux weights
  (`obsEdgeWeight`), row normalisation (`sum_obsEmbeddedP_eq_one`), flux
  stationarity (`obsEdgeWeight_stationary`), normalisation
  (`sum_obsEdgeWeight_eq_one`), and flux/exit sum identities.
- `ProjectADissipation.lean` — finite-horizon conditional residual
  decomposition (`fiberKL`, `klDiv_eq_push_add_sum_fiberKL`,
  `observed_path_kl_residual_decomp`, `observed_path_residual_nonneg`,
  `observed_path_kl_eq_hidden_minus_residual`), sparse-support versions, and
  the injective-observation equality case (`fiberKL_of_injective`,
  `sum_fiberKL_eq_zero_of_injective`,
  `observed_path_kl_eq_hidden_of_injective`).
- `ProjectASkeleton.lean` — uniformized-skeleton residual decomposition
  (`observed_skeleton_kl_residual_decomp`, `observed_skeleton_residual_nonneg`)
  including sparse-support versions.
- `ProjectACanonical.lean` — canonical residual activity identity
  (`canonical_residual_activity`) and asymptotic
  (`canonical_residual_div_log_tendsto`).
- `ProjectATwoBlock.lean` — abstract two-edge shielding
  (`edgeKLIntegral_two_eq_zero`, `semiMarkovRateObs_two_eq_zero`).
- `ProjectAReversible.lean` — general reversible-law zero-rate theorem
  (`edgeKLIntegral_eq_zero_of_revKernel_eq`,
  `semiMarkovRateObs_eq_zero_of_revKernel_eq`).
- `ProjectATiming.lean` — embedded jump-chain dissipation layer of
  Theorem A10 (`revTransition_row_sum`, `edgeChainKL_nonneg`,
  `edgeChainRate_nonneg`, `edgeChainKL_eq_zero_of_detailed_balance`,
  `edgeChainRate_eq_zero_of_detailed_balance`).
- `ProjectATransparent.lean` - transparent-block exponential kernel behind
  Theorems A7, A9 and A11 (`sum_row_pow_of_row_sum`,
  `sum_row_exp_eq_exp_of_row_sum`, `sum_row_exp_eq_exp_of_row_sum_neg`,
  `phaseKernelGen_transparent`).
- `ProjectAStrictGap.lean` - algebraic strict-gap certificate of
  Theorem A15 (`strictGapQD`, `strictGapVA`, `strictGapVB`,
  `strictGapRA`, `strictGapRB`, `strictGapHAB0_eq`, `strictGapHBA0_eq`,
  `strictGapHAB1_eq`, `strictGapHBA1_eq`, `strictGap_wronskian_ne_zero`,
  `strictGap_wronskian_pos`).
- `ProjectATightness.lean` - finite-path algebraic core of Theorem A16
  (`pathRateProduct`, `revPathRateProduct`, `prod_shift_mul`,
  `gamma_terminal_mul_revRateProduct`,
  `path_weight_ratio_of_detailed_balance`).

### 6.3 Reproducibility

```powershell
git clone https://github.com/DaHataaa/stochforge.git
cd stochforge
python -m pip install -e .
python -m pytest -q
python scripts\verify_all.py
```

At the time of writing `verify_all.py` reports 217 passing Python tests,
successful Lean L1/L2/L3 build, 148 audited declarations with standard axioms
only, and no `sorry`/`admit`. The new results A17–A19 are paper-level and
computer-assisted exact/interval statements: A17 is paper-level, A18 uses a
Python outward-rounded interval proof, and A19 combines the matrix-valued
complete-monotonicity/Helly argument with an exact rational determinant
certificate (`examples/project_a_uniform_gap_certificate.py`). The existing
Lean status A1–A16 is unchanged; formalizing the A19 analytic layer is left as
future work.

---

## 7. Discussion, limitations and outlook

The framework separates three logically distinct layers:

1. **Exact structural reduction** (Hypothesis R leading to a finite
   semi-Markov edge process). The condition is checkable and automatic for
   singleton source
   blocks; it excludes hidden-memory partitions with adjacent multi-state
   blocks whose entry distribution depends on the hidden state inside the
   source block. Extending the reduction to those models requires augmenting
   the edge state by hidden memory or working with hidden Markov renewal
   kernels.
2. **Finite-dimensional phase-type/resolvent algebra** (Theorem A2). This
   layer is formalised in Lean in resolvent form; connecting the resolvent to
   the time integral \(\int_0^\infty e^{tQ_b}\,dt\) for general block sizes
   is the remaining analytic formalisation step. The transparent-block
   exponential kernel used in the shielding constructions is formalised in
   `ProjectATransparent.lean` for arbitrary finite dimension.
3. **Thermodynamic long-time limit and observed-rate decomposition**
   (Theorems A4 and A10). The finite-horizon chain rule and residual are exact
   and Lean-verified, as is the uniformized skeleton identity; passing to the
   continuous-time rate limit is a standard uniformization/renewal-reward
   argument written out in the paper. The embedded jump-chain part
   \(R_{\mathrm{edge}}\) of the observed rate is also Lean-verified as a finite
   Markov-chain entropy production, while the density-level timing term
   \(R_{\mathrm{time}}\) is proved in the paper and checked numerically.

The shielding, endpoint and spectrum results suggest several directions.
First, on the class of observed laws admitting a reversible lift
(equivalently, by Theorem A12, \(R_{\mathrm{obs}}=0\)), the
hidden-entropy-production range over all lifts is \([0,\infty]\) already for
every \(k\ge2\); Theorem A14 establishes the other extreme for a fixed
irreversible observed law, with full range \([R_{\mathrm{obs}},\infty)\) and
visibility spectrum \((0,1]\). Theorem A15 shows that the canonical observed
law is not in that tight class: every finite Markov-renewal lift satisfies
\(\sigma_{\mathrm{hidden}}>R_{\mathrm{obs}}\). Theorem A16 identifies the
tight class structurally: detailed balance of each block sub-generator plus
entry/exit factorization; this class contains genuinely non-Markov observed
semi-Markov laws, but not the canonical block for \(\rho\ne1\). The
quantitative situation is now as follows. Proposition A17 gives the general
block normal form \(BD^pC=0\), the structure of the \(C=0\) class, and the
exact convexity-defect identity; it also shows why the natural stochastic weak
lumping cannot be used for an entropy-monotonicity argument. Theorem A18
proves rigorously, by outward-rounded interval arithmetic, that every
two-state realization satisfies
\(\sigma_{\mathrm{hidden}}\ge R_{\mathrm{obs}}+0.1799\), with
\(\sigma_{\min,D_2}\approx6.956897\). Theorem A19 now proves the uniform gap
for all finite hidden dimensions: passing to the symmetric tilt
\(\theta=-1/2\) yields a Loewner completely monotone \(2\times2\) affinity
matrix, whose required limiting kernel fails at the fourth derivative at
\(t=0\) by an exact rational determinant. Thus the canonical uniform-gap
program is closed (with a non-explicit positive constant in arbitrary
dimension and the explicit two-state constant \(0.1799\)). More generally,
it remains an open inverse problem to classify the range of
\(\sigma_{\mathrm{hidden}}\) over all lifts for an arbitrary observed
semi-Markov law with \(R_{\mathrm{obs}}>0\), and to relate the width of this
interval to the observed timing asymmetry \(R_{\mathrm{time}}\). Second, the exact
split \(R_{\mathrm{obs}}=R_{\mathrm{edge}}+R_{\mathrm{time}}\) invites a classification of
purely timing-driven observed irreversibility and sharp thermodynamic
uncertainty relations using observed waiting-time statistics. Third, while
complete shielding is universal in block count, the canonical blind-cycle
model shows that individual families can still have strongly bounded
visibility (\(\kappa\in[3/4,1]\)); characterising which structural conditions
enforce such positive lower bounds on \(\kappa\) is a natural next step.

## Data and code availability

All numerical and exact-arithmetic certificates, the Python package
`stochforge`, and the Lean 4 development are available at
`https://github.com/DaHataaa/stochforge` under tag `v1.106.0`. The exact rational
certificate for Theorem A19 is produced by
`examples/project_a_uniform_gap_certificate.py`; the two-state interval
certificate by `examples/project_a_two_state_certificate.py`; their outputs
are stored in `results/project_a/`. The manuscript source and arXiv LaTeX
bundle (`paper/arxiv/main.tex`) are included in the same repository.

---

## Appendix A: Finite-horizon chain rule and residual

For finite distributions \(p,q\) on a finite set \(X\) and deterministic
\(g:X\to Y\), let \(P_y=\sum_{x:g(x)=y}p(x)\), \(Q_y=\sum_{x:g(x)=y}q(x)\).
Then
\[
\mathrm{KL}(p\|q)-\mathrm{KL}(g_*p\|g_*q)
 = \sum_y \left[
     \sum_{x:g(x)=y}p(x)\log\frac{p(x)}{q(x)}
       -P_y\log\frac{P_y}{Q_y}
   \right].
\]
When \(p,q>0\) this equals
\(\sum_y P_y\,\mathrm{KL}(p(\cdot\mid y)\|q(\cdot\mid y))\ge0\) by Gibbs'
inequality; the sparse-support version holds under
\(q(x)>0\) wherever \(p(x)>0\). The Lean names are:
`fiberKL`, `sum_fiberKL`, `klDiv_eq_push_add_sum_fiberKL`,
`fiberKL_nonneg`, `fiberKL_nonneg_support`.

## Appendix B: Canonical formulas

\[
\mathrm{bcDen}=cdg(a+b+e)+cdgk+cdek+bdgk+cgk(a+b),
\]
\[
A_{\mathrm{hidden}}=\frac{cdgk(3a+4b+3e)}{\mathrm{bcDen}},\qquad
A_{\mathrm{obs}}=\frac{3cdgk(a+b+e)}{\mathrm{bcDen}},
\]
\[
\kappa=\frac{A_{\mathrm{obs}}}{A_{\mathrm{hidden}}}
 =\frac{3(a+b+e)}{3a+4b+3e},\qquad
A_{\mathrm{hidden}}-A_{\mathrm{obs}}=\pi_3^0 c.
\]
At the default parameter set, \(R_{\mathrm{obs}}/\sigma_{\mathrm{hidden}}=
0.9716000275452624\) exactly as a Markov-renewal quadrature value, while the
unidirectional limit is \(\kappa=0.9677481777720441\).

## Appendix C: Exact rational certificate for Theorem A19

At default canonical parameters, the matrix \(M_4=S^{*(4)}(0)\) of Theorem
A19 is the exact rational matrix
\[
M_4=
\begin{pmatrix}
\dfrac{2304641395824846952201}{50000000000000000000000000} &
\dfrac{127965207429434275637}{18750000000000000000000}\\
\dfrac{127965207429434275637}{18750000000000000000000} &
\dfrac{100136038263865730321}{100000000000000000000}
\end{pmatrix},
\]
and
\[
\det M_4
=-\frac{19013141023389858065568655756875554259743}
        {45000000000000000000000000000000000000000000000}
<0.
\]
The entries are computed in exact rational arithmetic from
\[
H_{XY}^{(k)}(0)=v_XQ_D^k r_Y,\qquad
g_k=(H_{AB}H_{BA})^{(k)}(0),
\]
followed by the formal square-root recurrence
\(2s_0s_k=g_k-\sum_{j=1}^{k-1}\binom{k}{j}s_js_{k-j}\) for
\(s(t)=\sqrt{H_{AB}(t)H_{BA}(t)}\) with
\(s_0=\sqrt{H_{AB}(0)H_{BA}(0)}=9/1000\). The script
`examples/project_a_uniform_gap_certificate.py` reproduces the exact
certificate and writes
`results/project_a/uniform_gap_certificate.json`.

## References

1. <!-- ref:gallavotti1995 --> G. Gallavotti, E. G. D. Cohen, *Dynamical ensembles in stationary states*,
   J. Stat. Phys. **80**, 931 (1995).
2. <!-- ref:hatano2001 --> T. Hatano, S.-i. Sasa, *Steady-state thermodynamics of Langevin systems*,
   Phys. Rev. Lett. **86**, 3463 (2001).
3. <!-- ref:seifert2012 --> U. Seifert, *Stochastic thermodynamics, fluctuation theorems and molecular
   machines*, Rep. Prog. Phys. **75**, 126001 (2012).
4. <!-- ref:esposito2012 --> M. Esposito, *Stochastic thermodynamics under coarse graining*, Phys. Rev. E
   **85**, 041125 (2012).
5. <!-- ref:gomez2008 --> A. Gomez-Marin, J. M. R. Parrondo, C. Van den Broeck, *Lower bounds on
   dissipation upon coarse graining*, Phys. Rev. E **78**, 011107 (2008).
6. <!-- ref:rahav2007 --> S. Rahav, C. Jarzynski, *Fluctuation relations and coarse-graining*, Phys.
   Rev. E **76**, 021112 (2007).
7. <!-- ref:hartich2021 --> D. Hartich, A. Godec, *Thermodynamic inference in partially observable
   Markov networks*, PRX **11**, 041047 (2021).
8. <!-- ref:vankampen2007 --> N. G. van Kampen, *Stochastic Processes in Physics and Chemistry*
   (North-Holland, 2007).
9. <!-- ref:cox1962 --> D. R. Cox, *Renewal Theory* (Methuen, 1962).
10. <!-- ref:neuts1981 --> M. F. Neuts, *Matrix-Geometric Solutions in Stochastic Models* (Johns
    Hopkins University Press, 1981).
11. <!-- ref:asmussen2003 --> S. Asmussen, *Applied Probability and Queues*, 2nd ed. (Springer, 2003).
12. <!-- ref:mathlib2020 --> The Mathlib Community, *The Lean Mathematical Library*, CPP 2020;
    Lean 4 theorem prover, version used: `v4.37.1` with Mathlib `v4.37.1`.
