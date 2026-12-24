# Research log — stochforge

## 2026-12-19 — session: continuous-time trajectory inference

### Starting state (v0.7.0)
- GitHub: DaHataaa/stochforge, commit 7b0ed3e.
- Discrete-time observed-path KL campaign finished:
  - 12 iterations, 1426 genuine partially observed hidden DTMCs (`n_hidden > n_obs`),
  - screening 50.4 s + validation 2.2 s, 28.3 cases/s, ~35 ms/case,
  - 412 chains with `old_bound < 5% sigma`, 24 "heroes" (`old<5%`, `observed-KL>20%`),
  - best validated: seed 935287146 (`dtmc, nh=5, no=4, skewed, alpha=0.189`):
    `sigma=1.9733`, old TUR `0.0549` (2.8%), observed-KL LCB `1.1618` (58.9%).
  - For `ctmc_sampled` with small dt and T=60 the discrete-sampling KL bound was weak/negative:
    motivation for exact continuous-time event-path forward (waiting times included).
- Tests: 165 passed, ruff clean, version 0.7.0.

### Goal of this session
1. Implement exact CT-HMM event-path forward likelihood for hidden CTMC with deterministic
   observation: observed states + waiting-time durations, block sub-generators, cached
   eigendecomposition with expm fallback; forward generator W and time-reversed W^R.
2. Observed-path KL bound: `log P_fwd(path) - log P_rev(path)`; expected per unit time
   <= sigma_exact by data processing (finite-time exact bound: D_obs <= T*sigma).
3. Tests: details balance, involution, full observation equals hidden path entropy,
   reversible chain gives zero, hidden chain bound validity, evolution vs expm.
4. First CT adaptive campaign, timings, log everything here and in results/.
5. Update README/version, push GitHub, release; then shut down PC.

### Math notes (CT block forward)
- Compressed path: observed states `s_0..s_K`, durations `d_0..d_K`
  (state `s_k` lasts `d_k`; last interval is censored at t_end); total `T = sum d`.
- Probability density of path under generator G with stationary initial pi:
  - restrict `v = pi` to block `s_0`, normalize; `loglik = log(sum v)`;
  - for k=0..K-1: `v <- v exp(G_{s_k,s_k} d_k)`; jump density to next block:
    `w = v G_{s_k,s_{k+1}}`; `m=sum w`; `loglik += log m`; `v=w/m`;
  - final interval: `v <- v exp(G_{s_K,s_K} d_K)`; `loglik += log sum v`.
- Time-reversed generator: `W^R[i,j] = pi[j] W[j,i] / pi[i]`; diagonal fixed by row sums.
  Same stationary pi and same observation mapping. `log ratio = loglik(W) - loglik(W^R)`.
- Bound: `E[log ratio]/T <= sigma_CTMC(W)`; bootstrap lower confidence bound / T is used
  as a valid (statistical) lower bound.

### Progress log
- (started) notes created; implementing `stochforge/cthmm.py`.
- Implemented `cthmm.py`: `time_reversed_generator`, `_BlockEvolver` (cached eig +
  expm fallback), `CTHMM` (block event forward, loglik forward/reverse, log ratio),
  `estimate_observed_kl_rate_ctmc` (stationary path sampling + bootstrap LCB).
- Tests: `tests/test_cthmm.py` (6 tests) all green; full suite 171 passed, ruff clean.
- Bug/validation notes:
  - caught and excluded trivial full-observation cases (`n_hidden == n_obs`) in the
    earlier DTMC campaign; the 0.7.0 reported results are genuine partial observation;
  - path validation enforces compressed paths (no consecutive equal observed states);
  - CTHMM wraps generator/stationary/mapping errors into `CTHMMError`;
  - `_BlockEvolver` falls back to `expm` when eigendecomposition is ill-conditioned.
- Performance: event-path log-ratio costs ~10 ms/path at ~93 events (n=5, T=20,
  100 paths ≈ 1.0 s); precomputed cross-block matrices + cached eig gave ~15% speedup.
- CT campaign (`scripts/campaign_cthmm.py`, 14 iterations × 20, screening 50 paths,
  T=10, 80 bootstrap; validation 150 paths, T=20, 250 bootstrap, 99% LCB):
  - 280 valid hidden CTMC networks, 84.8 s screening + 13.0 s validation, 3.3 cases/s,
    ~300 ms/network screening, ~2.2 s per validated finalist;
  - best validated: seed 1614293513 (5→4 random, σ_log=1.3156): σ=12.9472,
    old MTUR=3.2011 (24.7%), observed-KL LCB=12.0695 (93.2%), gain=0.685;
  - medians: old_ratio 0.193, kl_ratio 0.246, gain 0.028; n_obs=4 median old 0.308 /
    kl 0.439; n_obs=2 both ~0;
  - no strict "heroes" (old<5%, kl>20%) in CT campaign (0/280); 80 blind-old cases
    mostly n_obs=2 where both bounds vanish;
  - best fitness curve plateau at iteration 11; recommend 12–14 CT iterations,
    vs 10–12 for discrete DTMC campaign.
- Honest verdict: solid methodology + validated continuous-time observed-path bound
  with large improvements on a subset; not yet a theoretical breakthrough. Missing:
  new inequality/semi-Markov theory, noisy observation channels, deterministic
  certificates, native acceleration, larger campaigns; these are next steps.
- Outputs: `results/campaign_cthmm/{records.jsonl,summary.json,run.log}`,
  `examples/demo_cthmm.py`, README section 0.8.0; version bumped to 0.8.0.
- Final session: committed and pushed to GitHub, release v0.8.0 created, PC shutdown
  requested after all work (see final message).

## Extended nested meta-campaign — final timing (2026-12-19)
- Start: 2026-12-19T13:50:51+03:00
- End (after tests/docs/packaging): 2026-12-19T13:58:21+03:00
- Total elapsed: 450.6 s = 7 min 30.6 s
- Machine compute for four epochs + fair audit + high-precision validations: ~210 s
  (epoch 1 36.7 s, epoch 2 27.6 s, epoch 3 41.9 s, epoch 4 67.6 s, fair audit 2.4 s,
  high-precision 800-path/T=80 checks ~17 s, smoke/other ~15 s).
- Result: 786 structured CT networks across 4 epochs, 108 hero records (some duplicated
  seeds across mutations), validated blind hero seed 352406173: old MTUR 0.000275
  (0.0064% sigma), observed-KL LCB 3.596 (83.6% sigma; independent 800-path/T=80 LCB
  87.5-94.2% across 3 fresh seeds); second strong hero seed 1356991480: old 3.96% ->
  observed-KL LCB 97.3% sigma (independent 97.8-98.6%).
- GitHub: committed and pushed as v0.9.0; PC shutdown after all work.



## 2026-12-19 ? extended nested meta-campaign (started 13:50:51 +03:00)

### Strategy analysis before running
- Fairness problem found: discrete DTMC campaign (0.7.0) compared against single-link TUR;
  fair baseline is MTUR over all observed links via CTMC embedding `W_emb = P - I`.
- Random dense lognormal CTMC campaign (0.8.0) produced 0 heroes / 280 networks because
  observed link currents are strong. Strategy change: generate sparse / near-deterministic
  hidden chains via `W = rate_scale * (P - I)` with `P` having Dirichlet(alpha) rows
  (low alpha), deterministic block observations (skewed / contiguous / random), and a
  fitness rewarding both KL gain and blind-old regime (`old_ratio < 0.05`).
- Nested loop: epoch 0 audit -> epoch 1 explore structured family -> epoch 2 exploit parents
  with higher precision -> epoch 3 narrow alpha/low-old range -> epoch 4 scale blind family.

### Epoch 0 ? fair baseline audit (`results/campaign_observed_kl/fair_audit.json`)
- 1425 valid DTMC records recomputed with MTUR on embedded generator `W_emb = P - I`.
- Old (single-link TUR) heroes: 24; fair (MTUR) heroes: **17** survived.
- Best fair hero: seed 935287146 + alpha=0.189 skewed: sigma=1.9733, old_mtur=0.08647
  (ratio 0.0438), observed-KL LCB ratio=0.567 at validation, gain 0.523.
- Median old ratio rose from single-link to fair; conclusion: discrete heroes are real but
  somewhat fewer; fair baseline must be used everywhere.

### Epoch 1 ? structured `dirichlet_ct` explore (`results/campaign_ct_dirichlet/`)
- Config: 12 iters max, batch 30, alpha 0.04..0.7, n_hidden 4..6, n_obs 3..4,
  n_paths=100, t_max=12, n_boot=80; validation 300 paths, T=30, 250 boot, 99% LCB.
- 245 records, 245 valid, **22 heroes**, 121 blind-old; time 31.25 s screening + 5.47 s
  validation; 7.84 cases/s (~120-145 ms/case).
- Best validated: seed 1606531773 nh4 no3 alpha~0.399 contiguous: sigma=0.6449,
  old=0.0280 (ratio .043), KL LCB ratio .898, gain .854; seed 1513302112 nh5 no4
  alpha .058 skewed: old ratio .035, KL .718, gain .684.
- Best fitness plateau at iteration 4 (1.332); early stop after 9 iterations (no improve 5).
- Decision: results impressive -> exploit around top parents with higher precision.

### Epoch 2 ? exploit (`results/campaign_ct_dirichlet_exploit/`)
- Config: parents from epoch 1, 10 iters max, batch 25, alpha 0.03..0.5, n_paths=150,
  t_max=20, n_boot=100; validation 400 paths, T=40, 300 boot, 99% LCB.
- 121 records (120 valid, 1 invalid), **24 heroes**, 65 blind-old; time 23.16 s + 4.44 s;
  5.23 cases/s (~180-220 ms/case).
- **Breakthrough blind hero**: seed 352406173 nh5 no4 alpha=0.04405 rate_scale=0.391
  mapping [3,0,2,1,1] skewed: sigma=4.30373, old MTUR=0.0002748 (**0.0064% of sigma**),
  observed-KL LCB=3.5961 (**83.6% of sigma**), gain 0.836.
  High-precision independent validation (800 paths, T=80, 400 boot, 99% LCB, 3 fresh seeds):
  mean ratio 0.941-1.006, LCB ratio 0.875-0.942, CI upper ~1.015-1.07 (finite-sample MC).
- Best gain hero: seed 1356991480 nh5 no4 alpha=.0785 rate_scale=.58 skewed:
  sigma=26.5968, old=1.0519 (3.96%), KL LCB=25.8915 (**97.3%**), gain 0.934;
  independent 800-path/T=80 validation: LCB ratios 0.978-0.986, est 0.992-0.9997.
- Other validated heroes: seed 1155491078 (.041 -> .813), 1063481422 (.025 -> .706),
  1670689952 (.039 -> .640), 1879683308 (.050 -> .723), 2004469068 (.035 -> .313),
  1501020788 (.042 -> .509).
- Decision: family clearly productive and blind hero discovered -> narrow to low-alpha
  skewed/contiguous blind family and scale.

### Epoch 3 ? narrow blind family (`results/campaign_ct_dirichlet_blind/`)
- Config: parents from epoch 2, alpha 0.02..0.15, 8 iters max, batch 25, n_paths=150,
  t_max=25, n_boot=100; validation 400 paths, T=50, 300 boot.
- 161 records (160 valid), **23 heroes**, 95 blind; 34.54 s + 7.36 s; 4.66 cases/s.
- Validated: seed 306632272 old .0297 -> KL .887 (gain .857); seed 221986511 old .0029 ->
  KL .772 (gain .769); seed 1623662626 .0489 -> .857; seed 1125907775 old .00083 ->
  KL .8919 (gain .891); seed 791033413 .0385 -> .704.
- Decision: more blind heroes confirmed; scale blind family with n_hidden up to 7, n_obs=4.

### Epoch 4 ? scaled blind family (`results/campaign_ct_blind_family/`)
- Config: parents from epoch 3, alpha 0.015..0.12, n_hidden 5..7, n_obs=4, 12 iters max,
  batch 30, n_paths=150, t_max=25, n_boot=100; validation 400 paths, T=50, 300 boot.
- 259 records (258 valid), **39 heroes**, 154 blind; 58.09 s + 9.49 s; 4.46 cases/s.
- Validated examples: seed 1691535241 nh5 no4 random old_r .0010 -> KL .845 (gain .844);
  seed 2121284623 nh7 no4 skewed old .0446 -> KL .855; seed 666268710 old .0185 -> .851;
  seed 365304417 old .0484 -> .894 (screen .99, fresh validation .894 - selection bias);
  seed 715737512 .040 -> .827; seeds 505682599, 1613443346, 874976409 all heroes.
- Best screen fitness 1.437 (iteration 8), then plateau through iteration 12.
- Decision: blind family confirmed across n_hidden=5,6,7 and mapping types; stop scaling,
  move to analysis/writing.

### Interpretation / global conclusions (draft; final README)
- Random dense CTMC nets are poor hosts for current-blind dissipation; sparse Dirichlet
  jump-chain embedding + deterministic merging of one/two hidden states creates hidden
  memory where observed link currents cancel/noisy while observed path irreversibility
  recovers 80-99% of sigma.
- Fair DTMC MTUR baseline reduces heroes 24 -> 17 but does not kill the phenomenon.
- Observed-path KL is a valid, strong complementary lower bound; in blind cases it
  outperforms MTUR by factors >100 in lower bound (old .000064 sigma vs KL .836).
- Still not a theorem: Monte Carlo LCB statistical, no closed-form bound/new inequality,
  deterministic observation only, adaptive selection requires independent validation.

## 2026-12-19 - 1.0.0: analytical blind-cycle model, exact semi-Markov KL rate, Lean L1

### Theory (`stochforge/blind_model.py`, `docs/ANALYTICAL_BLIND_MODEL.md`)
- Canonical model: 5 hidden states, mapping [1,0,2,3,3]: A={1}, B={0}, C={2} trap,
  D={3,4}; forward rates k=1,a=.9,b=.1,c=d=1,e=g=2e-4, reverse rho*forward.
- Closed-form unidirectional pi: weights [c d g(a+b+e), c d g k, c d e k, b d g k,
  c g k(a+b)]/Den.
- A_hidden=c d g k(3a+4b+3e)/Den, A_obs=3 c d g k(a+b+e)/Den,
  kappa=A_obs/A_hidden=3(a+b+e)/(3a+4b+3e) in [3/4,1].
- Exact sigma = ln(1/rho)*sum_forward J_ij (uniform edge affinity), and for a>0
  R_obs/sigma -> kappa with O(1/ln(1/rho)) correction; numerically fit intercept
  0.967782 vs kappa 0.967748, slope 0.03511, R^2 0.999962.
- Degenerate a=0 endpoint: forced internal 3->4 is exposed by the reversed likelihood,
  so R_obs/sigma -> 1 rather than kappa=3/4; kl_ratio_limit() handles both cases.
- Slow trap e,g->0: p_A=1/W_active, W_active=(a+b)/k+1+b/c+(a+b)/d;
  B_link ~ g + g^2 W_active/e (for e=g=eta: 4.1 eta); MTUR ~8.18 eta;
  both linear in eta while sigma stays O(1) and R_obs/sigma -> kappa.
  At eta=1e-3 exact link 0.00082015 vs formula 0.00082000 (rel 1.8e-4);
  at eta=2e-5 old MTUR/sigma 2.35e-5, R_obs/sigma 0.9716.

### Exact observed KL rate (`stochforge/semimarkov.py`)
- Observed process is Markov renewal on directed observed edges for partitions where
  every neighbour of a non-singleton block is a singleton; kernels
  psi_{ab,bc}(t)=v_{a->b} exp(Q_b t) r_{b->c}, embedded P, stationary rho,
  time-reversed kernel psi^R_{ab,bc}(t)=(rho_{cb}/rho_{ba}) psi_{cb,ba}(t).
- Exact rate integral; analytic for singleton blocks, deterministic quad for D.
- Validation: identity mapping equals sigma(W) for random CTMC n=3..7 to <1e-12;
  data processing holds on random parameter sets; MC cross-check canonical
  (a=.8,b=.2,e=g=.05,rho=.05): exact 2.141915 vs MC 2.180866 +- 0.0517 (z=0.75).
- Canonical default: R_obs=6.766329, ratio 0.971600 vs sigma 6.964110.
- Hero seed=352406173: exact R_obs=4.199245 (97.572% sigma) vs old MTUR 0.00639%;
  replaces MC LCB 83.6-94.2% by deterministic rate. Hero seed=1356991480:
  R_obs=26.565391 (99.882% sigma) vs old MTUR 3.955%.

### Lean 4 L1 certificate (`lean/BlindCertificate.lean`)
- Installed elan 4.5.0 + Lean 4.37.1 locally under `.tools/elan/home` (gitignored).
- `scripts/generate_lean_certificate.py` exports exact rational canonical instance
  (k=1,a=9/10,b=1/10,c=d=1,e=g=1/5000,rho=1/10000) and generates certificate
  using only `Init`, checked by `native_decide`: W generator axioms, exact rational
  pi stationarity/normalisation/positivity, activities and kappa closed form,
  Poisson solution r for observed link A-B, variance formula, bound=2 mean^2/var,
  blindness 1000*bound < 9*netFlux (implies bound/sigma<1/1000 as ln(10000)>9).
- Lean compile ~1.2 s; pytest test compiles when toolchain available.
- L1 does not formalise ln/exp/integral R_obs; L2 with Mathlib is future work.

### Sweeps / artifacts (`scripts/analytical_blind_model.py`, ~3.2 s)
- `results/analytical_blind_model/{summary.json,rho_sweep.csv,eta_sweep.csv,
  branch_sweep.csv,phase_grid.csv,phase_diagram.png}`.
- 96-model grid: b in 8 values, eta 1e-5..3e-2, rho=1e-4; old ratio 1.16e-5..3.42e-2,
  exact KL ratio 0.858..1.0 (slow log convergence when a<<b).
- Branch sweep rho=1e-8: a>0 converges to kappa; b=0 gives 1.0; singular a=0,b=1
  gives 1.000000 (kappa=0.75).
- Tests: 195 passed (171 + 24 new, including Lean certificate compile); ruff F/E9/B clean.
- Version bumped to 1.0.0; README updated with full results/limitations.
- Timing: start 2026-12-19T22:00:18+03:00 (first command), local finish
  2026-12-19T22:17:02+03:00 = 16 min 44 s (1004 s). Machine compute:
  analytical_blind_model.py 3.2 s, Lean compile 1.2 s, full pytest 23.8 s.
- Version 1.0.0 committed/pushed to GitHub and release v1.0.0 created after this log entry.

## 2026-12-19 - paper materials v0.1 (started 22:17:35 +03:00)

- Added `paper/`: `blind_cycle.md` (full Russian article draft with proofs),
  `blind_cycle.tex` (LaTeX version, not compiled locally: no TeX toolchain),
  `one_pager.md`, `README.md`, `figures/phase_diagram.png`.
- Content: Theorem 1 (exact semi-Markov observed KL rate, proof in Appendix A),
  Theorem 2 (`R_obs/sigma -> kappa = 3(a+b+e)/(3a+4b+3e)` as rho->0 for a>0,
  proof + persistent-edge kernel table in Appendix B), Proposition 2.1
  (degenerate a=0 limit 1), Lemma 3.1 (sigma = ln(1/rho) F_net), slow-trap
  mechanism section clearly marked as renewal asymptotics (not part of Theorem 2),
  exact hero values 97.572% and 99.882% sigma, Lean L1 certificate summary,
  limitations and next steps (campaign classification, noisy channels, Lean L2,
  preregistered validation).
- Honest boundary: exact semi-Markov integral for heroes is deterministic
  numerical quadrature, not Lean L2; Lean L1 covers rational algebra/TUR only;
  LaTeX source not compiled in this environment.
- Local finish 22:23:14 +03:00; elapsed 5 min 39 s (339 s). No push/release yet
  at time of writing (paper materials commit staged locally; push only for big
  milestones per user request).

## 2026-12-19 - 1.1.0: audit, README rewrite, Lean L2 (Mathlib) formalisation

### Audit before changes
- All 27 Python modules import; dependencies present: numpy 2.5.5, scipy 1.18.1,
  sympy 1.14.0, mpmath 1.3.0, networkx 3.7, numba 0.68.1, matplotlib 3.11.2,
  plotly 7.2.0, pytest 9.2.0, ziglang; stochforge_native.dll present; pip check clean.
- 195 existing tests passed; ruff F/E9/B clean.
- Fuzzed semi-Markov rate against CTHMM Monte-Carlo on 8 random complete 5-state
  chains with partition [0,0,1,2,3]: all DPI valid, exact vs MC z in [-1.6,1.3].
- No functional bugs found in modules; only known quadrature roundoff warnings
  for extreme rho (rho <= 1e-16) in semi-Markov quad, not affecting tests/results.
- README fully rewritten per user request: discoveries/proofs first, weaknesses
  second, then concise capabilities and quick start (removed 90KB historical log).

### Lean L2 (lean_l2/, Lean 4.37.1 + Mathlib v4.37.1)
- Installed Mathlib cache (9211 files) and created lake project `lean_l2`.
- Files:
  - `LeanL2/FiniteKL.lean`: finite klDiv, gibbs_finset, klDiv_nonneg,
    klDiv_push_le (deterministic DPI), push_sum/positivity.
  - `LeanL2/HMMStep.lean`: reverseP, pairWeight, sigmaDTMC, reverseP_stationary,
    reverseP_row_sum, pairWeight_klDiv_eq_sigma, observed_pair_kl_le_sigma,
    sigmaDTMC_nonneg.
  - `LeanL2/HMMPath.lean`: pathEquiv/pathWeight on Fin(N+1)->S, pathWeight_sum,
    pathWeight_reverse_sum, pathWeight_last_marginal, pathWeight_klDiv_eq,
    observed_path_kl_le_sigma: for every horizon N,
    klDiv(observed path || reversed observed path) <= N * sigmaDTMC.
  - `LeanL2/BlindCycle.lean`: general real-parameter canonical blind-cycle
    algebra: bc_den_pos, bc_weights_pos, bc_pi_sum, bc_pi_balance_A/C/D3/D4/B,
    bc_AHidden_eq_flux, bc_AObs_eq, bc_kappa_formula, bc_kappa_bounds
    ((3/4) <= bcKappa <= 1).
  - `LeanL2/Axioms.lean`: #print axioms shows only [propext, Classical.choice,
    Quot.sound] for all main theorems; no sorry/admit anywhere.
- `lake build` ~4 s after cache; `lake build LeanL2.Axioms` passes.
- Added `tests/test_lean_l2.py` (builds LeanL2.Axioms if toolchain exists) and
  `lean_l2/README.md`; no root .lake committed (nested .gitignore).
- Updated paper/blind_cycle.md, paper/blind_cycle.tex, paper/README.md,
  paper/one_pager.md and docs/ANALYTICAL_BLIND_MODEL.md to reflect L1+L2.
- Version bumped to 1.1.0; tests 197 passed (195 + 2 Lean L2 tests); ruff clean.
- Timing: start 2026-12-19T22:17:35+03:00, local finish 2026-12-19T22:46:22+03:00
  = 28 min 47 s (1727 s); machine: Mathlib cache download/decompress + first
  build ~2 min, Lean build 3.7 s, pytest 31.4 s, audit/fuzz ~1 min.

## 2026-12-19 - 1.2.0: L3 start (continuous-time CTMC, uniformization, exponential KL integral)

### Recheck before L3
- Repo clean at 48d2ee8; pytest 197 passed; ruff clean.
- Lean L2 replayed and axioms only [propext, Classical.choice, Quot.sound].

### Added L3 modules (`lean_l2/LeanL2/`, namespace BlindL3)
- `CTMC.lean`:
  - reverseW (time-reversed generator), sigmaCTMC (entropy production rate),
    uniformP (skeleton P = I + W/lambda);
  - reverseW_self, reverseW_offdiag, uniformP_row_sum, uniformP_nonneg,
    uniformP_pos, uniformP_stationary;
  - reverseP_uniformP: time reversal commutes with uniformization;
  - sigmaCTMC_uniform: sigmaCTMC pi W = lambda * sigmaDTMC pi (uniformP W lambda);
  - sigmaCTMC_nonneg: continuous-time second law 0 <= sigmaCTMC (via Gibbs/DPI).
- `CTMCIntegral.lean`:
  - integral_exp_density: integral_{t>0} q exp(-q t) dt = 1;
  - integrableOn_time_mul_exp, integral_time_mul_exp, integral_exp_density_mul_time:
    integral q exp(-q t) t dt = 1/q (using Gamma integral);
  - integral_exp_kl: integral q exp(-q t) log((q e^{-qt})/(q' e^{-q't})) dt
    = log(q/q') + q'/q - 1;
  - integral_exp_kl_nonneg: >= 0;
  - observed_skeleton_kl_le_CTMC: lambda * KL_obs(skeleton path) <= N * sigmaCTMC.
- Updated LeanL2.lean, LeanL2/Axioms.lean (all new theorems standard axioms only),
  README.md main/lean_l2 README, tests/test_lean_l2.py source checks.
- Build LeanL2.Axioms ~3.7 s after cache; 197 tests passed (run pytest alone;
  running pytest Lean tests in parallel with lake build can contend on elan/lock
  and time out - not a code bug).
- Version bumped to 1.2.0; timing: start 2026-12-19T22:48:02+03:00, finish
  2026-12-19T23:00:51+03:00 = 12 min 49 s (769 s).
- Honest boundary: L3 is started, not complete: full continuous-time path-space
  measure / hidden semi-Markov phase-type rate integral and rho -> 0 visibility
  limit are not yet formalised.

## 2026-12-19 - full verification, theorem ledger, Lean sparse-support iteration

### Verification
- `scripts/verify_all.py` added and run: 27/27 Python modules import; version 1.2.0;
  DLL present; pytest 197 passed (run alone; no concurrent lake build); ruff clean;
  pip check clean; Lean L1 compiled; LeanL2.Axioms built with 22 declarations and
  only [propext, Classical.choice, Quot.sound]; no sorry/admit in 8 Lean files;
  canonical and both hero exact values match references; DPI holds for heroes.
- `docs/THEOREM_STATUS.md` added: exact machine-checked theorem ledger for Lean
  L1/L2/L3, paper-only Theorems 1/2/Lemma 3.1, numerical/empirical statuses,
  and explicit open gaps.
- `results/verification/summary.json` stores machine-readable audit result.

### Iteration (Lean sparse support)
- Added `BlindL2.gibbs_finset_support`, `klDiv_nonneg_support` (q >= 0 with
  support containing support of p).
- Added `BlindL2.sigmaDTMC_nonneg_support` (P >= 0, row-stochastic, symmetric
  support).
- Added `BlindL3.sigmaCTMC_nonneg_support`: continuous-time second law for
  nonnegative off-diagonal W with symmetric support; now covers the sparse
  canonical blind-cycle generator for rho > 0 (previously only strictly positive
  support).
- Updated Axioms.lean (22 declarations), README, lean_l2/README, ledger.
- Remaining boundary: DPI/path bound `observed_path_kl_le_sigma` and
  `observed_skeleton_kl_le_CTMC` still require strictly positive P/W; full L3
  semi-Markov phase-type formula and rho -> 0 limit are not yet formalised.
- Timing: start 2026-12-19T23:00:59+03:00, finish 2026-12-19T23:15:13+03:00
  = 14 min 14 s (854 s).

## 2026-12-19 - 1.3.0: L3 semi-Markov exact rate for fully observed CTMC

- Added `lean_l2/LeanL2/SemiMarkovFull.lean` (namespace BlindL3):
  exitRate, ctmcActivity, edgeStationary, expKernel (exponential waiting-time
  kernel), semiMarkovRateFull; lemmas exitRate_pos, ctmcActivity_pos,
  edgeStationary_* , W_self_eq_neg_exitRate, kernel_ratio_const,
  integral_expKernel, semiMarkov_integral_eq, sigmaCTMC_eq_sum_erase; main theorem
  `semiMarkovRateFull_eq_sigma`:
  the fully observed CTMC semi-Markov relative-entropy rate computed from
  exponential kernels and Lebesgue integrals equals sigmaCTMC pi W.
  Assumptions: Nontrivial finite S, pi>0, generator row sums 0, pi stationary,
  strictly positive off-diagonal W.
- This is the fully observed continuous-time case of Theorem 1 formalised in
  Lean L3 with Real.exp / Real.log / set integrals.
- Updated LeanL2.lean, Axioms.lean (26 declarations, all standard axioms),
  README, lean_l2/README, docs/THEOREM_STATUS.md, tests/test_lean_l2.py,
  scripts/verify_all.py.
- Full verification: 197 tests, ruff clean, pip check clean, L1 compiled,
  L2/L3 build ok, 26 axiom lines standard, no sorry/admit; canonical/hero values OK.
- Version 1.3.0.
- Remaining L3 gaps: non-singleton hidden block phase-type kernels
  v exp(Q_D t) r and rho -> 0 visibility limit; DPI/path bound on sparse support.

## 2026-12-20 - 1.4.0: sparse symmetric support closure for DPI/path bound/skeleton bound

- Added L2 sparse-support results in `FiniteKL.lean` / `HMMPath.lean`:
  - `klDiv_push_le_support`;
  - `reverseP_nonneg`, `reverseP_pos_of_ne`,
    `pathWeight_reverse_pos_of_ne_zero`;
  - `pathWeight_klDiv_eq_support`;
  - `observed_path_kl_le_sigma_support`:
    finite-horizon observed-path KL <= N * sigmaDTMC for P >= 0, row-stochastic,
    symmetric support (P_ij != 0 -> P_ji != 0).
- Added L3 sparse-support skeleton corollary:
  - `observed_skeleton_kl_le_CTMC_support`: lambda * KL_obs(skeleton path) <=
    N * sigmaCTMC for W_ij >= 0, symmetric support, -lambda <= W_ii.
  Together with `sigmaCTMC_nonneg_support` this covers the sparse canonical
  blind-cycle model (rho > 0) for second law, DPI, path bound and skeleton bound.
- Axioms audit: 30 declarations, only [propext, Classical.choice, Quot.sound];
  no sorry/admit in 9 Lean files.
- Full verification: 27 Python modules, 197 tests passed, ruff/pip clean,
  Lean L1 compiled, Lean L2/L3 build ok, canonical/hero exact values OK.
- Updated Axioms.lean, README, lean_l2/README, docs/THEOREM_STATUS.md,
  tests/test_lean_l2.py, scripts/verify_all.py. Version 1.4.0.
- Remaining L3 gaps (honest): hidden non-singleton phase-type kernels
  v exp(Q_D t) r and exact hidden R_obs; rho -> 0 visibility limit.

## 2026-12-20 - 1.5.0: L3 phase-type layer (PhaseType.lean)

- Added `lean_l2/LeanL2/PhaseType.lean` (namespace BlindL3):
  - `phaseKernel2 lam1 lam2 w1 w2 t = w1 exp(lam1 t)+w2 exp(lam2 t)`:
    nonnegativity, integrability, exact integral
    `w1/(-lam1)+w2/(-lam2)`, normalization criterion;
  - `revKernel rho rev psi e f t = (rho (rev f)/rho (rev e)) psi (rev f) (rev e) t`
    and `revKernel_involutive`: double time reversal with reversed weights
    `rhoR e = rho (rev e)` returns the original kernel;
  - canonical hidden block D={3,4} algebra: `canonicalQD` (2x2 sub-generator),
    `canonicalEntryA`, `canonicalExitA/B`, `canonicalEntryA_sum`,
    `canonicalEntryA_nonneg`, `canonicalQD_offdiag_nonneg`,
    `canonicalQD_row_balance` (row sums = -(exitA+exitB)).
- Axioms audit: 35 declarations, only [propext, Classical.choice, Quot.sound];
  no sorry/admit in 10 Lean sources.
- Full verification: 27 Python modules, 197 tests, ruff/pip clean, L1 compiled,
  L2/L3 build ok, canonical/hero values OK.
- Updated LeanL2.lean, Axioms.lean, README, lean_l2/README,
  docs/THEOREM_STATUS.md, scripts/verify_all.py. Version 1.5.0.
- Remaining L3: connect canonicalQD to explicit v exp(Q_D t) r (eigen/ODE),
  exact hidden semi-Markov KL rate integral, and rho -> 0 limit.

## 2026-12-20 - 1.6.0: semi-Markov reversal row-stochasticity (L3)

- Added to `lean_l2/LeanL2/PhaseType.lean`:
  - `revEquiv`: involution as an equivalence;
  - `integral_revKernel`: integral of reversed kernel =
    `(rho (rev f)/rho (rev e)) * integral of psi (rev f) (rev e)`;
  - `revKernel_row_stochastic`: if `rho > 0` is stationary for the embedded
    chain `P e f = ?_{t>0} psi e f t`, then
    `? f ?_{t>0} revKernel rho rev psi e f t = 1`.
  This formalises normalization of the time-reversed semi-Markov kernel for
  arbitrary integrable/positive kernels, as used in Theorem 1 of the article.
- Axioms audit: 37 declarations, only [propext, Classical.choice, Quot.sound];
  no sorry/admit in 10 Lean files.
- Full verification: 27 Python modules, 197 tests, ruff/pip clean, L1 compiled,
  L2/L3 build ok; canonical/hero values OK.
- Updated Axioms.lean, README, lean_l2/README, docs/THEOREM_STATUS.md,
  scripts/verify_all.py. Version 1.6.0.
- Remaining L3: connect canonicalQD to explicit v exp(Q_D t) r via eigen/ODE;
  exact hidden semi-Markov KL rate integral; rho -> 0 limit.

## 2026-12-20 - 1.7.0: reversed CTMC generator properties and diagonal Matrix.exp phase kernel

- CTMC.lean: added reverseW_offdiag_nonneg, reverseW_row_sum,
  reverseW_stationary, reverseW_involutive - the time-reversed generator is a
  valid generator with the same stationary pi and time reversal is an involution.
- PhaseType.lean: added diagonal_exp_bilinear and diagonal_phaseType_kernel:
  the two-component phaseKernel2 is identified with the diagonal 2x2 phase-type
  kernel v exp(diagonal(lam1,lam2) * t) r using Mathlib NormedSpace.exp and
  Matrix.exp_diagonal (and Real.exp_eq_exp_R).
- Axioms audit: 42 declarations, only [propext, Classical.choice, Quot.sound];
  no sorry/admit in 10 Lean files.
- Full verification: 27 Python modules, 197 tests, ruff/pip clean, L1 compiled,
  L2/L3 build ok; canonical/hero values OK.
- Updated Axioms.lean, README, lean_l2/README, docs/THEOREM_STATUS.md,
  scripts/verify_all.py. Version 1.7.0.
- Remaining L3: diagonalize non-diagonal canonicalQD (eigenvalues/projectors),
  exact hidden semi-Markov KL rate integral, rho -> 0 limit.

## 2026-12-20 - 1.8.0: L3 point 1 closed - explicit phase-type kernel for non-diagonal canonicalQD (D={3,4})

- CanonicalPhase.lean greatly extended (new file since 1.7.0 work):
  * eigenvalues lambda+/lambda- of canonicalQD via trace/det/discriminant > 0,
    Vieta identities, strict negativity;
  * spectral projectors P+/P- = (Q - lambda-/+ I)/(lambda+ - lambda-),
    P+ + P- = I, Q = lambda+ P+ + lambda- P-, explicit two-exponential
    kernel canonicalPhaseKernel = c+ exp(lambda+ t) + c- exp(lambda- t);
  * generic 2x2 matrix algebra: explicit eigenvectors U, right inverse V,
    projectors as U diag(1,0) V and U diag(0,1) V, matrix exponential
    exp(t Q) = exp(l1 t) P1 + exp(l2 t) P2 proved via eigenvector
    diagonalisation and Mathlib Matrix.exp_conj + Matrix.exp_diagonal
    (no ODE/norm-instance pain);
  * instantiation to canonicalQD:
    exp(t Q_D) = exp(lambda+ t) P+ + exp(lambda- t) P- and
    v exp(t Q_D) r = canonicalPhaseKernel v r t for all v,r,t;
  * nonnegativity: P+ entrywise nonnegative (sqrt(disc) >= |delta-alpha|),
    coefficients c+ >= 0 and c+ + c- = v.r >= 0, hence
    canonicalPhaseKernel >= 0 for v,r >= 0 and t >= 0;
    canonicalKernelDB/DA/D nonnegativity;
  * integrability, closed-form integral c+/(-lambda+) + c-/(-lambda-),
    exit-vector row action P r_exit = (-lambda) P 1, and normalization:
    integral of total exit kernel D->(A u B) equals 1,
    integral K_DB + integral K_DA = 1, K_DB + K_DA = total exit kernel.
- Axioms audit: 60 declarations, only [propext, Classical.choice, Quot.sound];
  no sorry/admit.
- Full verification: 27 Python modules, 197 tests, ruff/pip clean, L1 compiled,
  L2/L3 build ok; canonical/hero values OK.
- Updated Axioms.lean, LeanL2.lean, README, lean_l2/README,
  docs/THEOREM_STATUS.md, tests/test_lean_l2.py, scripts/verify_all.py,
  pyproject.toml, stochforge/__init__.py. Version 1.8.0.
- Remaining L3: point 2 exact hidden semi-Markov R_obs integral over phase-type
  kernels; point 3 rho -> 0 limit and R_obs/sigma -> kappa.

## 2026-12-20 - 1.9.0: L3 point 2 closed - hidden semi-Markov R_obs and canonical edge kernels

- New SemiMarkovHidden.lean: abstract hidden semi-Markov layer on finite
  directed edges E with involution rev: edgeP, edgeMean, meanJumpTime,
  semiMarkovRateObs = (1/m) sum_e rho_e sum_f integral psi log(psi/revKernel),
  revKernel_nonneg, and edgePathWeight_rev: the weight of a reversed finite
  path under (rho o rev, revKernel rho rev psi) equals the original path
  weight.
- New CanonicalSemiMarkov.lean: explicit 5-state generator canonicalHiddenW,
  blocks A,B,C,D (mapping [1,0,2,3,3]), ten observed edges Edge, block/edge
  kernels canonicalPhi/canonicalPsi with singleton exponentials and the
  two-state hidden-D phase-type kernel. Proved nonnegativity, integrability,
  row stochasticity of the embedded edge chain; proved the matrix-integral
  identity integral exp(t Q_D) dt = S and integral phase kernels = v S r;
  proved hidden-stationary flux edge weights J_e/A_obs are positive, sum to
  one and are stationary for the embedded edge chain; proved reversed kernels
  are row stochastic; defined canonicalRObs.
- Axioms audit: 74 declarations, only [propext, Classical.choice, Quot.sound];
  no sorry/admit.
- Full verification: 27 Python modules, 197 tests, ruff/pip clean, L1 compiled,
  L2/L3 build ok; canonical/hero values OK.
- Updated Axioms.lean, LeanL2.lean, README, lean_l2/README,
  docs/THEOREM_STATUS.md, tests/test_lean_l2.py, scripts/verify_all.py,
  pyproject.toml, stochforge/__init__.py. Version 1.9.0.
- Remaining L3: point 3 rho -> 0 limit and R_obs/sigma -> kappa.
