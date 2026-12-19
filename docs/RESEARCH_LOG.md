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

