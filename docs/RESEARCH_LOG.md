# Research log — sttools

## 2026-12-19 — session: continuous-time trajectory inference

### Starting state (v0.7.0)
- GitHub: DaHataaa/sttools, commit 7b0ed3e.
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
- (started) notes created; implementing `sttools/cthmm.py`.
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
