# Реестр доказанного: точный статус теорем и проверок

> **Актуальный статус Project A / B (2027-01-02, `stochforge` v1.103.0):** Project A preprint `paper/project_a.md` v1.8.13 (tag v1.103.0, arXiv-bundle `paper/arxiv/`) содержит теоремы A1–A16, Proposition A17,
> Theorem A18 (сертифицированная нижняя оценка `sigma_hidden >= R_obs + 0.1799`
> для всего двухсостояниевого класса) и Theorem A19 — равномерный
> положительный зазор для всех конечных Markov-renewal lift'ов канонического
> закона (через симметричный тилт `theta=-1/2`, Loewner complete
> monotonicity и точный рациональный определитель
> `det S*^(4)(0) < 0`). Задача A19 закрыта.
> Открыт Project B (`docs/PROJECT_B.md`, `stochforge/symmetric_tilt.py`):
> общий symmetric-tilt критерий для произвольных semi-Markov блоков; первый
> probe-артефакт `results/project_b/symmetric_tilt_probe.json`.
> Project B preprint v1.57 (`paper/project_b.md`, tag v1.103.0, arXiv-bundle
> `paper/arxiv_b/`): Theorem B1 (general symmetric-tilt obstruction),
> Corollary B2/B3, Proposition B4, Theorem B5, Proposition B6, Theorem B7
> (uniform gap for the entire canonical family `rho != 1`), Theorem B8
> (general quantitative moment obstruction), Theorem B9 (explicit
> dimension-free bound `sigma_cond >= 1.4e-8` for the default model),
> Theorem B10 (matrix-valued quantitative moment obstruction) and Theorem B11
> (explicit non-default two-port bound `sigma_cond >= 8e-5`).
> Для порогового вопроса: Proposition B4z даёт точный рациональный
> двухпортовый контрпример (`M(t)=e^{-t}S0+e^{-2t}S1+e^{-3t}S2`, три
> rank-one атома, четыре тестовые меры; `<C_D,K>=-3627109816/59049<0`),
> опровергающий Conjecture B4w; следовательно, минимальное число портов, при
> котором multi-time CP moment condition перестаёт быть автоматическим, равно
> `2`. Proposition B4x/B4y остаются верными частичными результатами для
> `r=2`; Proposition B4u/B4v дают точные phase-type контрпримеры при `r=4` и
> `r=3`.
> Lean-статус: 168 проверенных деклараций, 287 Python-тестов, только
> стандартные аксиомы. Таблицы ниже — исторический реестр L1–L3 на момент
> v1.10.0; актуальная сводка ведётся в `README.md` и `paper/project_a.md`.
> Квантовое направление: локальный пакет `stochforge.quantum`, бенчмарки
> `results/quantum/quantum_benchmark.json`, план `docs/QUANTUM_PLAN.md`.

Дата: 2026-12-20. Версия кода: `1.10.0`. Состояние: L3 semi-Markov
full-observation + разреженный носитель + фазовый слой `PhaseType` +
закрытый пункт 1 (явный спектральный фазовый kernel недиагонального блока
`D={3,4}`) + закрытый пункт 2 (общий слой скрытой semi-Markov `R_obs`,
обращение конечных путей и стационарные flux-веса рёбер канонической модели;
`SemiMarkovHidden.lean`, `CanonicalSemiMarkov.lean`). Остаётся пункт 3:
предел `rho -> 0` и `R_obs/sigma -> kappa` (Теорема 2).
Машиночитаемый отчёт последней полной проверки:
`results/verification/summary.json` (скрипт `scripts/verify_all.py`).

Обозначения статусов:

- **Lean L1/L2/L3** — теорема формально доказана в Lean 4.37.1, без
  `sorry`/`admit`, зависит только от стандартных аксиом
  `[propext, Classical.choice, Quot.sound]`.
- **Paper** — есть доказательство в статье (`paper/blind_cycle.md`,
  Приложения A/B), но оно ещё не формализовано в Lean.
- **Numerical** — детерминированный численный расчёт/квадратура или
  эмпирический результат, не формальный сертификат.
- **Heuristic** — механизм/приближение, не теорема.

---

## 1. Полная проверка (2026-12-19)

`python scripts/verify_all.py`:

| проверка | результат |
|---|---|
| импорт Python-модулей | 27/27 |
| версия / native DLL | `1.2.0` / `stochforge_native.dll` есть |
| `pytest` (последовательно, без параллельного `lake build`) | **197 passed** |
| `ruff check --select F,E9,B` | чисто |
| `pip check` | без конфликтов |
| Lean L1 `lean/BlindCertificate.lean` | компилируется |
| Lean L2/L3 `lake build LeanL2.Axioms` | успешно, ~3.7 с после кэша |
| `sorry`/`admit` в Lean-файлах | не найдено |
| `#print axioms` | 74 декларации, только `[propext, Classical.choice, Quot.sound]` |
| каноническая модель: `σ`, old MTUR/σ, exact `R_obs/σ`, `κ` | совпадают с эталоном до `1e-10` |
| герои `352406173`, `1356991480`: `σ`, exact `R_obs/σ` | совпадают с эталоном до `1e-9` |
| DPI для героев `R_obs ≤ σ` | выполнено |

Важно: Lean-тесты нельзя запускать одновременно с `lake build` — конкуренция
за elan/lock может дать таймаут; последовательный запуск проходит.

---

## 2. Формально доказанные теоремы в Lean (machine-checked)

### 2.1. L1 — `lean/BlindCertificate.lean` (без Mathlib)

Рациональный экземпляр канонической blind-cycle модели:
`k=1, a=9/10, b=1/10, c=d=1, e=g=1/5000, rho=1/10000`.
Все проверки — точная рациональная арифметика (`native_decide`).

| группа | теоремы | что доказано |
|---|---|---|
| генератор | `w_offdiag_nonnegative`, `w_row_0..4` | `W` — корректный генератор (внедиагональ ≥0, строки в сумме 0) |
| стационарность | `pi_positive`, `pi_sum`, `stationary_0..4` | точное рациональное `pi`: положительность, сумма 1, `pi W = 0` |
| активности/κ | `hidden_activity_formula`, `observed_activity_formula`, `kappa_closed_form`, `kappa_identity`, `kappa_finite_close_to_closed_limit`, `kappa_visible_range` | точные активности, `kappa = observedActivity/hiddenActivity`, замкнутая формула, `|κ_fin − κ_closed| < 1/1000`, `3/4 ≤ κ_closed ≤ 1` |
| ток/Пуассон | `poisson_row_0_normalisation`, `poisson_row_1..4`, `variance_formula`, `mean_flux`, `tur_bound_formula`, `variance_positive` | точное рациональное решение уравнения Пуассона для тока A–B, формула дисперсии, `bound = 2 mean² / variance` |
| blindness | `net_flux_formula`, `blindness_ratio`, `blindness_sigma_sufficient` | `bound < netFlux/900`; `1000 bound < 9 netFlux` |

Оговорка: Lean L1 доказывает рациональное неравенство
`1000 bound < 9 netFlux`. Интерпретация `bound/σ < 1/1000` использует внешний
математический факт `ln(10000) > 9`; сам `ln` в L1 не формализован.

### 2.2. L2 — `lean_l2/LeanL2/{FiniteKL,HMMStep,HMMPath,BlindCycle}.lean`

Импортирует Mathlib v4.37.1; `lake build` ~4 с после кэша.

#### `FiniteKL.lean`

| теорема | предположения | утверждение |
|---|---|---|
| `gibbs_finset` | конечное `S`, `p i ≥ 0`, `q i > 0` на `S`, `∑ p = ∑ q` | `0 ≤ ∑_{i∈S} p_i log(p_i/q_i)` |
| `klDiv_nonneg` | конечный тип, `p ≥ 0`, `q > 0`, равные суммы | `0 ≤ klDiv p q` |
| `fiber_kl_le` | то же для слоя `g i = j` | пофиберное неравенство |
| `klDiv_push_le`, `klDiv_push_le_support` | конечные `α,β`, `p ≥ 0`, `q ≥ 0` (для support: `p≠0→q>0`), равные суммы | детерминированное DPI, включая разреженный носитель |
| `gibbs_finset_support`, `klDiv_nonneg_support` | `q ≥ 0`, `p ≠ 0 → q > 0`, равные суммы | Gibbs/KL ≥0 при разреженном носителе `q` |

#### `HMMStep.lean`

| теорема | предположения | утверждение |
|---|---|---|
| `reverseP_pos`, `reverseP_row_sum`, `reverseP_stationary` | `π > 0`; для row_sum/stationary — стационарность/стochasticity `P` | `P^R i j = π_j P_{ji}/π_i` положительна, строки в сумме 1, `π` стационарна для `P^R` |
| `pairWeight_klDiv_eq_sigma` | `π > 0` | `klDiv (pairWeight π P) (pairWeight π P^R) = sigmaDTMC π P` |
| `observed_pair_kl_le_sigma` | `π > 0`, `∑π=1`, `P > 0`, строки `P` =1, `π` стационарна, детерминированное `g` | `KL(наблюдаемая пара) ≤ sigmaDTMC π P` |
| `sigmaDTMC_nonneg` | `π>0`, `∑π=1`, `P>0`, строки `P`=1 | `0 ≤ sigmaDTMC π P` |
| `sigmaDTMC_nonneg_support` | `P ≥ 0`, строки `P`=1, симметричный носитель `P_ij≠0→P_ji≠0` | `0 ≤ sigmaDTMC π P` для разреженного носителя |

#### `HMMPath.lean`

| теорема | предположения | утверждение |
|---|---|---|
| `pathWeight_sum` | строки `P` =1, `∑π=1` | `∑_{x:Fin(N+1)→S} pathWeight π P N x = 1` |
| `pathWeight_reverse_sum` | `π>0`, строки `P`=1, `π` стационарна, `∑π=1` | то же для `reverseP π P` |
| `pathWeight_last_marginal` | строки `P`=1, `π` стационарна | суммарный вес путей с `x_N=i` равен `π_i` |
| `pathWeight_klDiv_eq` | `π>0`, `P>0`, строки `P`=1, `π` стационарна | скрытая path-KL `D(πP^N ‖ π(P^R)^N) = N · sigmaDTMC π P` |
| **`observed_path_kl_le_sigma`** | то же + конечный `O`, детерминированное `g:S→O` | **`KL(observed path ‖ reversed observed path) ≤ N · sigmaDTMC π P` для любого `N`** |
| `pathWeight_klDiv_eq_support`, `observed_path_kl_le_sigma_support` | `P ≥ 0`, строки/стационарность, симметричный носитель `P_ij≠0→P_ji≠0` | те же равенство/оценка для разреженного носителя |

#### `BlindCycle.lean`

Для произвольных положительных вещественных `k,a,b,c,d,e,g` определены
`bcDen`, `bcW0..4`, `bcPi0..4`, `bcAHidden`, `bcAObs`, `bcKappa`.

| теорема | утверждение |
|---|---|
| `bc_den_pos`, `bc_weights_pos` | положительность знаменателя и весов |
| `bc_pi_sum` | `pi0+...+pi4 = 1` |
| `bc_pi_balance_A/C/D3/D4/B` | пять точных уравнений баланса однонаправленного предела |
| `bc_AHidden_eq_flux` | `A_hidden` равна сумме forward-потоков |
| `bc_AObs_eq` | `A_obs = A_hidden − pi3·c` |
| `bc_kappa_formula` | `κ = 3(a+b+e)/(3a+4b+3e)` |
| `bc_kappa_bounds` | `3/4 ≤ κ ≤ 1` |

Это алгебра предела `rho -> 0`; конечное `rho` и предельный переход
`rho -> 0` в Lean L2 не входят.

### 2.3. L3 (начат) — `lean_l2/LeanL2/{CTMC,CTMCIntegral}.lean`

| теорема | предположения | утверждение |
|---|---|---|
| `uniformP_row_sum`, `uniformP_nonneg`, `uniformP_pos`, `uniformP_stationary` | генератор `W` (строки 0; внедиагональ >0 для pos), `λ>0`, `−λ < W_ii`, стационарность `π` | скелет `P = I + W/λ`: строки 1, положителен, `πP=π` |
| `uniformP_pos` | `W_ij>0` при `i≠j`, `−λ < W_ii` | `P_ij > 0` |
| `reverseW_offdiag_nonneg`, `reverseW_row_sum`, `reverseW_stationary`, `reverseW_involutive` | `π>0`, строки/стационарность `W` | `reverseW π W` — корректный обращённый генератор: внедиагональ ≥0, строки 0, `π` стационарна, инволюция |
| `reverseP_uniformP` | `π>0`, `λ≠0` | `reverseP π (uniformP W λ) = uniformP (reverseW π W) λ` |
| `sigmaCTMC_uniform` | `π>0`, `λ>0`, строки/стационарность `W`, двусторонний носитель (`W_ij≠0→W_ji≠0`) | `sigmaCTMC π W = λ · sigmaDTMC π (uniformP W λ)` |
| `sigmaCTMC_nonneg` | то же + **строго положительная внедиагональ** `W_ij>0` и `−λ < W_ii` | `0 ≤ sigmaCTMC π W` (непрерывное второе начало для полного носителя) |
| `sigmaCTMC_nonneg_support` | `W_ij ≥ 0` при `i≠j`, `W_ij≠0→W_ji≠0`, `−λ ≤ W_ii`, строки/стационарность `W` | `0 ≤ sigmaCTMC π W` для разреженного симметричного носителя (включая каноническую blind-cycle модель при `rho>0`) |
| `integral_exp_density` | `q>0` | `∫_{t>0} q e^{−qt} dt = 1` |
| `integral_exp_density_mul_time` | `q>0` | `∫_{t>0} q e^{−qt} t dt = 1/q` |
| `integral_exp_kl` | `q,q'>0` | `∫_{t>0} q e^{−qt} log((q e^{−qt})/(q' e^{−q't})) dt = log(q/q') + q'/q − 1` |
| `integral_exp_kl_nonneg` | `q,q'>0` | `0 ≤ log(q/q') + q'/q − 1` |
| **`observed_skeleton_kl_le_CTMC`** | `π>0`, `∑π=1`, `λ>0`, строки/стационарность `W`, `W_ij>0` при `i≠j`, `−λ<W_ii`, детерминированное `g` | **`λ · KL(observed skeleton path ‖ reversed) ≤ N · sigmaCTMC π W`** |
| **`observed_skeleton_kl_le_CTMC_support`** | `W_ij ≥ 0`, `W_ij≠0→W_ji≠0`, `−λ ≤ W_ii`, строки/стационарность | то же для разреженного симметричного носителя (включая каноническую blind-cycle модель) |
| **`SemiMarkovFull.lean`** (L3) | `[Nontrivial S]`, `π>0`, строки/стационарность `W`, `W_ij>0` при `i≠j` | определён полный semi-Markov rate `semiMarkovRateFull π W` через `expKernel W b c t = W_bc exp(-q_b t)`, `edgeStationary`, `∫_{t>0} ψ log(ψ/ψ^R) dt` |
| `integral_expKernel`, `kernel_ratio_const`, `semiMarkov_integral_eq`, `sigmaCTMC_eq_sum_erase`, **`semiMarkovRateFull_eq_sigma`** | то же | **`R_semiMarkov(fully observed CTMC) = sigmaCTMC π W`** — полностью наблюдаемый непрерывновременной случай Теоремы 1, с реальными `Real.exp/log` и интегралами Лебега |
| **`PhaseType.lean`** (L3) | `lam1,lam2<0`, `w1,w2≥0`, условие нормировки | `phaseKernel2 = w1 exp(λ1 t)+w2 exp(λ2 t)`: неотрицательность, интегрируемость, `∫ = w1/(-λ1)+w2/(-λ2)`, `phaseKernel2_integral_normalized`; `diagonal_exp_bilinear`, `diagonal_phaseType_kernel`: `phaseKernel2` совпадает с `v exp(diagonal(λ1,λ2) t) r` через Mathlib `NormedSpace.exp`/`Matrix.exp_diagonal` |
| **`PhaseType.lean`** (L3) | `ρ>0`, инволюция `rev` | `revKernel` — semi-Markov обращённое ядро; `revKernel_involutive`: двойное обращение с обращёнными весами `ρ(rev e)` возвращает исходное ядро; `integral_revKernel`, `revKernel_row_stochastic`: если `ρ` стационарно для вложенной цепи `P=∫ψ`, то обращённое ядро ряд-стохастично |
| **`PhaseType.lean`** (L3) | положительные параметры канонической модели | `canonicalQD` — 2×2 субгенератор блока `D={3,4}`, `canonicalEntryA`, `canonicalExitA/B`; доказаны неотрицательность внедиагонали, `canonicalEntryA_sum`, `canonicalQD_row_balance` (выходы `D` — ровно `A` и `B`) |
| **`CanonicalPhase.lean`** (L3) | `a,b,c,d,rho>0` | `canonicalTrace`, `canonicalDet`, `canonicalDisc` (дискриминант >0); собственные значения `canonicalLamPlus/Minus`: `canonicalLam_sum`, `canonicalLam_prod`, `canonicalLam_ne`, `canonicalLamPlus_neg`, `canonicalLamMinus_neg` |
| **`CanonicalPhase.lean`** (L3) | `a,b,c,d,rho>0` | спектральные проекторы `canonicalProj`, `canonicalPPlus`, `canonicalPMinus`: `canonicalPPlus_add_PMinus` (`P+ + P- = I`) и `canonicalQD_spectral` (`Q = λ+ P+ + λ- P-`) |
| **`CanonicalPhase.lean`** (L3) | `a,b,c,d,rho>0`, произвольные `v,r` | явный фазовый kernel `canonicalPhaseKernel = c+ exp(λ+ t) + c- exp(λ- t)`: `canonicalPhaseKernel_eq_spectral` (равен `v (exp(λ+ t)P+ + exp(λ- t)P-) r`), `canonicalPhaseKernel_zero`, `canonicalPhaseKernel_hasDerivAt`; определены `canonicalKernelDB`, `canonicalKernelDA` (`A→D→B`, `A→D→A`) |
| **`CanonicalPhase.lean`** (L3) | `a,b,c,d,rho>0`, `t:ℝ` | **матричная экспонента недиагонального блока:** `exp_spectral2` (общая 2×2 теорема через `Matrix.exp_conj`/`Matrix.exp_diagonal`), `canonicalQMat_exp_spectral`: `exp(t Q_D) = e^{λ+ t} P+ + e^{λ- t} P-`; `canonicalQMat_exp_bilinear`: `v exp(t Q_D) r = canonicalPhaseKernel v r t` |
| **`CanonicalPhase.lean`** (L3) | `a,b,c,d,rho>0`; `v,r ≥ 0`; `t ≥ 0` | **неотрицательность:** `canonicalPPlus_nonneg` (`P+ ≥ 0` поэлементно, из `√Δ ≥ |δ−α|`), `phaseKernel2_nonneg_of_coeff`, `canonicalPhaseKernel_nonneg`; `canonicalKernelDB_nonneg`, `canonicalKernelDA_nonneg`, `canonicalKernelD_nonneg` |
| **`CanonicalPhase.lean`** (L3) | `a,b,c,d,rho>0` | **интегрируемость и нормировка:** `integrableOn_canonicalPhaseKernel`, `integral_canonicalPhaseKernel` (`∫ = c+/(-λ+) + c-/(-λ-)`), `canonicalCoeffPlus_exitD`/`Minus_exitD`, `canonicalPhaseKernel_integral_one_D_block` (`∫` тотального exit-ядра `D→(A∪B)` равна 1), `canonicalKernelD_sum`, `integral_canonicalKernelDB_add_DA` (`∫K_DB + ∫K_DA = 1`) |
| **`SemiMarkovHidden.lean`** (L3) | абстрактные `E, rev, ρ, ψ` | определённые `edgeP`, `edgeMean`, `meanJumpTime`, `semiMarkovRateObs` (точная формула `(1/m)∑_e ρ_e ∑_f ∫ ψ log(ψ/ψ^R)`); `edgePathWeight_rev`: вес обращённого пути под обращённым законом равен весу исходного пути; `revKernel_nonneg`, `semiMarkovRateObs_eq` |
| **`CanonicalSemiMarkov.lean`** (L3) | `k,a,b,c,d,e,g,rho>0`, `π>0`, `∑π=1`, стационарность `πW=0` | явный 5-состояниевый генератор `canonicalHiddenW`, блоки `A,B,C,D`, 10 рёбер `Edge`, фазовые ядра `canonicalPhi`/`canonicalPsi`; `canonicalPsi_nonneg`, `canonicalPsi_integrableOn`, `canonicalPsi_row_integral` (вложенная цепь стохастична) |
| **`CanonicalSemiMarkov.lean`** (L3) | то же | `integral_canonicalQMat_exp_apply` (`∫ e^{tQ_D} dt = S`), `integral_canonicalPhaseKernel_eq_matrix`, `canonicalInFluxD_dot_integral`, `canonicalFlux_stationary` (`∑_u J_u P[u,v]=J_v`), `canonicalEdgeWeight_stationary`, `canonicalEdgeWeight_sum_one`; `canonicalPsi_revKernel_row_integral` (`∑_f ∫ ψ^R = 1`); определён `canonicalRObs` |

Граница L3: разреженный симметричный носитель покрыт в L2 DPI/path bound
(`observed_path_kl_le_sigma_support`), в L3 second law
(`sigmaCTMC_nonneg_support`) и в skeleton bound
(`observed_skeleton_kl_le_CTMC_support`). Фазовый слой `PhaseType.lean`
содержит двухкомпонентное экспоненциальное ядро, его интегрирование/нормировку,
инволюцию semi-Markov обращения ядер и явную алгебру скрытого блока `D={3,4}`
(`canonicalQD`, вход/выходы). В `CanonicalPhase.lean` **закрыт пункт 1**:
недиагональный `canonicalQD` диагонализован, доказано
`exp(t Q_D) = e^{λ+t} P+ + e^{λ-t} P-`, отождествление
`canonicalPhaseKernel = v exp(t Q_D) r`, неотрицательность (для `v,r ≥ 0`,
`t ≥ 0`), интегрируемость, точный интеграл и нормировка exit-ядра блока `D`.
Пункт 2 также закрыт: `SemiMarkovHidden.lean` формализует абстрактный слой
скрытой semi-Markov `R_obs` (формула, обращение конечных путей), а
`CanonicalSemiMarkov.lean` инстанцирует его на каноническую 5-состояниевую
модель: явные фазовые ядра рёбер, их неотрицательность/интегрируемость/
ряд-стохастичность, стационарные flux-веса рёбер, ряд-стохастичность
обращённых ядер и функция `canonicalRObs`. Остаётся пункт 3: предел
`rho -> 0` и `R_obs/sigma -> kappa` (Теорема 2).

---

## 3. Теоремы уровня статьи (Paper), ещё не формализованные в Lean

| утверждение | статус | где |
|---|---|---|
| **Теорема 1**: точная semi-Markov формула `R_obs` через марковское обновление для разбиений с условием (H) | **Paper** (полное доказательство в Приложении A) + Python-реализация `semimarkov.py`; **случай полного наблюдения CTMC теперь формально доказан в Lean L3 (`semiMarkovRateFull_eq_sigma`)**; общий скрытый случай не Lean | `paper/blind_cycle.md` §4, Прил. A; `SemiMarkovFull.lean` |
| Следствия 1.1–1.3 (DPI `R_obs ≤ σ`, равенство при полном наблюдении, применимость к канонической модели/героям) | **Paper** + Python-проверки; DPI-часть независимо есть в Lean L2 для дискретного времени | `paper/blind_cycle.md` §4 |
| **Теорема 2**: в канонической модели при `a>0`, `rho→0`: `R_obs(ρ)=A_obs ln(1/ρ)+O(1)`, `σ=A_hidden ln(1/ρ)+O(1)`, `R_obs/σ→κ` | **Paper** (доказательство в Прил. B) + численные свипы; не Lean | `paper/blind_cycle.md` §5, Прил. B |
| **Предложение 2.1**: вырожденный случай `a=0` даёт предел `1` | **Paper sketch** (подсчёт порядков `rho` в ядрах) + численное подтверждение; не Lean | `paper/blind_cycle.md` §5.2, Прил. B.4 |
| **Лемма 3.1**: `σ(W_ρ)=ln(1/ρ)F_net(ρ)` | **Paper** (элементарное доказательство) + L1 рациональный экземпляр; общая версия не Lean | `paper/blind_cycle.md` §3.3 |
| Замкнутые формулы `π^0`, `A_hidden`, `A_obs`, `κ` | **Paper + Lean L2** для произвольных положительных вещественных параметров (`BlindCycle.lean`) | `paper/...` §3.2; L2 |
| Slow-trap scaling `B_link ~ g + g²W_active/e`, MTUR `~8.18η` | **Heuristic** (приближение возобновления) + точная численная проверка; не входит в доказательство Теоремы 2 | `paper/...` §6 |

---

## 4. Численные/эмпирические результаты (не формальные доказательства)

| результат | значение | статус |
|---|---|---|
| каноническая модель по умолчанию (`k=1,a=.9,b=.1,c=d=1,e=g=2e-4,rho=1e-4`) | `σ=6.964109601`, old MTUR/σ=`2.3534e-4`, exact `R_obs=6.766329080`, `R_obs/σ=0.971600`, `κ=0.967748` | Numerical (semi-Markov quad; Lean L1 rational instance separately) |
| `rho`-свип | `R_obs/σ = 0.967782 + 0.03511/ln(1/ρ)` на `1e-3..1e-6`, `R²=0.999962` | Numerical |
| `eta`-свип | `eta=2e-5`: old MTUR/σ=`2.35e-5`, `R_obs/σ=0.9716`; slopes `0.9998`/`1.0000`, prefactors `8.18`/`4.10` | Numerical |
| герой `seed=352406173` | `σ=4.303730`, old MTUR/σ=`0.00639%`, exact `R_obs=4.199245`, **`R_obs/σ=97.572%`** | Numerical exact semi-Markov |
| герой `seed=1356991480` | `σ=26.596794`, old MTUR/σ=`3.955%`, exact `R_obs=26.565391`, **`R_obs/σ=99.882%`** | Numerical exact semi-Markov |
| semi-Markov vs Монте-Карло | `(a=.8,b=.2,e=g=.05,rho=.05)`: exact `2.141915`, MC `2.180866 ± 0.0517`, `z=0.75` | Numerical cross-check |
| кампания 0.9.0 | 786 CT-сетей, 108 hero-записей; fair-аудит DTMC: 17/24 героев | Empirical (адаптивный отбор) |
| Lean L1 blindness | `1000 bound < 9 netFlux`, фактически `bound/σ ≈ 1.18e-4` | Lean L1 rational + external `ln(10000)>9` |

---

## 5. Что НЕ доказано / открытые зазоры

1. **L3: закрыты пункты 1 и 2, остаётся пункт 3.** Формализованы:
   экспоненциальные semi-Markov ядра, точная формула
   `R_semiMarkov = sigmaCTMC` для **полностью наблюдаемой** CTMC, фазовый
   слой скрытого блока `D={3,4}` (`v exp(t Q_D) r`, неотрицательность,
   интегрируемость, нормировка), а также общий слой скрытой semi-Markov
   `R_obs` и его каноническая инстанцирование (ядра рёбер, стационарные
   flux-веса, `canonicalRObs`). Не формализованы:
   - мера на непрерывных путях CTMC (вероятностный вывод формулы Теоремы 1;
     сама формула и обращение путейformalised на уровне ядер и весов путей);
   - предел `rho -> 0` и `R_obs/σ -> κ` (Теорема 2).
2. **Разреженный носитель закрыт для основных оценок.** Доказаны
   `klDiv_push_le_support`, `pathWeight_klDiv_eq_support`,
   `observed_path_kl_le_sigma_support`, `sigmaDTMC_nonneg_support`,
   `sigmaCTMC_nonneg_support`, `observed_skeleton_kl_le_CTMC_support`.
   Остаётся строго положительный вариант `semiMarkovRateFull_eq_sigma`
   (полностью наблюдаемая CTMC; для разреженного полного наблюдения тривиально
   достаточно рассматривать носитель, но формально не обобщено).
3. **Теорема 1/2 не в Lean.** Доказательства в статье не прошли машинную
   проверку; Lean L2/L3 покрывают дискретную информационную часть и
   непрерывновременную униформизацию/интегралы, но не всю статью.
4. **Числа героев** — квадратура semi-Markov, не Lean L2/L3 и не
   интервальный сертификат; ошибка квадратуры контролируется, но не доказана.
5. **Slow-trap scaling** — эвристика возобновления, не теорема.
6. **Все DIRICHLET-герои** не сведены к канонической модели; адаптивный отбор
   остаётся; шумные каналы не включены; LaTeX не компилировался локально.
7. **Lean L1:** `ln(10000)>9` и интерпретация `bound/σ<1/1000` — внешняя
   математика, не строка Lean.

---

## 6. Ближайшие итерации (по приоритету)

1. **L3: скрытые блоки фазового типа — пункт 1 закрыт.** Алгебра `Q_D`,
   вход/выходы, спектральная диагонализация недиагонального `canonicalQD`,
   явный фазовый kernel `canonicalPhaseKernel = c+ exp(λ+ t)+c- exp(λ- t)`,
   равенство `v exp(t Q_D) r = canonicalPhaseKernel`, неотрицательность,
   интегрируемость и нормировка exit-ядра `D` formalised в
   `CanonicalPhase.lean`. Следующий шаг — пункт 2: общая скрытая
   semi-Markov формула `R_obs` (интеграл по фазовым ядрам).
2. **L3: пункт 2 закрыт** (`SemiMarkovHidden.lean`, `CanonicalSemiMarkov.lean`):
   абстрактная формула `semiMarkovRateObs`, обращение весов путей,
   канонические фазовые ядра рёбер, стационарные flux-веса и `canonicalRObs`.
3. **L3: предел `rho -> 0`** — единственный оставшийся пункт; требует
   асимптотики стационарных весов/ядер и теоремы о мажорируемой сходимости.
4. **Lean L1/L2:** интервальный сертификат для `R_obs` рационального
   экземпляра (квадратура + `Real.exp/log` bounds).
5. **Эмпирика:** классифицировать все кампанийные сети через semi-Markov,
   проверить, какие из них удовлетворяют условию (H), и сравнить точные
   `R_obs/σ` с `κ`.


## L3 ???? (v1.10.0)

????? 3 ??????? ?????????: `VisibilityLimit.lean` (`canonicalStationary_tendsto_pi0`, `sigmaCTMC_canonical_asymptotic`), `ObservedLimit.lean` (?????????? `canonicalRObs` ?? ?????? ? ?????????????? ?????), `DBlockBounds.lean` (??????????? ?????? ???????? ???? `D={3,4}`), `ObservedAsymptotics.lean` (`canonicalRObs_div_log_tendsto`, `canonicalRObs_div_sigma_tendsto : R_obs/sigma -> bcKappa`). ??? ?????????? ??? `sorry`/`admit`; ????? `LeanL2.Axioms` ? ?????? `[propext, Classical.choice, Quot.sound]`.


## L3 итог (v1.10.0)

Точка 3 закрыта полностью: `VisibilityLimit.lean` (`canonicalStationary_tendsto_pi0`, `sigmaCTMC_canonical_asymptotic`), `ObservedLimit.lean` (разложение `canonicalRObs` по блокам и одноэлементные блоки), `DBlockBounds.lean` (равномерные оценки фазового ядра `D={3,4}`), `ObservedAsymptotics.lean` (`canonicalRObs_div_log_tendsto`, `canonicalRObs_div_sigma_tendsto : R_obs/sigma -> bcKappa`). Все объявления без `sorry`/`admit`; аудит `LeanL2.Axioms` — только `[propext, Classical.choice, Quot.sound]`.


## Project A (v1.11.0, M0?M1): ????? semi-Markov ????????

???????? blueprint `docs/PROJECT_A.md` ? ????????? Python-????????? `stochforge.semimarkov_reduction`, ???????????? ?????, ?????, ???????/???????? ???????, `Q_b`, ?????? `J_e`, ???? `rho_e` ? ??????????? ?????????? flux-????? ?? ???????????? ?????????????? ????????? edge-????. ? `observed_kl_rate_semimarkov` ????????? ???? `sigma_hidden` ? `residual = sigma_hidden - R_obs`. ????? ?????????: rank-one multi-state ???????? ?????, singleton/reversible residual=0, ????? ??? non-renewal ?????????. ????????? ???? ? Lean-???? ????? ???????? (`ObservedReduction.lean`).


## Project A M2a (v1.12.0): общий конечномерный матричный слой

`ObservedReduction.lean`: `matrix_pow_entry_nonneg_general`, `matrix_pow_entry_le_general`, `matrix_exp_entry_nonneg_general`, `matrix_exp_diag_ge_one_general`, `matrix_exp_shift_general`, `matrix_exp_entry_nonneg_of_shift_general`, `phaseKernelGen_nonneg_of_shift`. Это обобщение D-блочных оценок на произвольный конечный индекс; аксиомы стандартные.


## Project A M2b (v1.13.0): общие данные блочной редукции

В `ObservedReduction.lean` добавлены `obsBlockSubGenerator`, `obsEntryFlux`, `obsBlockFlux`, `obsEntryVec`, `obsExitVec`, `obsEdgeKernel`; доказаны неотрицательность входа/выхода/ядра, включая `obsEdgeKernel_nonneg_of_shift`. Всё в Lean без `sorry`, аксиомы стандартные.


## Project A M3 (v1.14.0): отчёт о диссипации и черновик статьи

Добавлены `observed_dissipation_report`, случайные rank-one multi-block тесты и `paper/project_a.md` (формулировки A1–A5, proof sketches, Lean/численный статус). Проверки: 201+ тестов, Lean-сборка и аксиомы без изменений.


## Project A M4a (v1.15.0): остаточная диссипация канонической модели

`ProjectACanonical.lean`: `canonical_residual_activity` и `canonical_residual_div_log_tendsto : (sigmaCTMC - canonicalRObs)/log(1/rho) -> pi_3^0 c`. В статье `paper/project_a.md` развёрнуто доказательство A4 (finite-horizon chain rule, data processing, residual). Добавлен численный тест масштабирования residual.


## Project A A5/A6 (v1.16.0): two-block shielding

В `paper/project_a.md` добавлено Proposition A6: при двух наблюдаемых блоках наблюдаемый процесс является стационарным чередующимся renewal-процессом и обратим, поэтому `R_obs = 0`, даже если `sigma_hidden > 0`; видимость `kappa = 0`. Добавлен Python-тест для размеров блоков [1,2],[2,1],[2,2],[1,3].


## Project A A6 Lean (v1.17.0): двухрёберное экранирование

`ProjectATwoBlock.lean`: `edgeKLIntegral_two_eq_zero` и `semiMarkovRateObs_two_eq_zero`. Для абстрактной двухрёберной semi-Markov системы с равными стационарными весами, обращением рёбер и нулевыми диагональными ядрами `R_obs = 0` тождественно. Аксиомы стандартные.


## Project A M4b (v1.18.0): конечнопутевое разложение остаточной диссипации

`ProjectADissipation.lean`: `fiberKL_nonneg`, `sum_fiberKL`, `klDiv_eq_push_add_sum_fiberKL`, `observed_path_kl_residual_decomp`, `observed_path_residual_nonneg`, `observed_path_kl_eq_hidden_minus_residual`. Точное конечнопутевое тождество `KL(hidden)=KL(observed)+sum fiberKL` и `KL(observed)=N*sigmaDTMC - residual`, residual >= 0. Аксиомы стандартные.


## Project A A5 scan (v1.19.0): численный скан видимости

`examples/project_a_visibility_scan.py` и `results/project_a/visibility_scan.json`: 36 rank-one моделей, 20 двухблочных с `max |R_obs| = 0` (A6), мультиблочные `kappa in [0.00105, 0.96894]`, все проверки data-processing и residual >= 0 проходят.


## Project A M4c (v1.20.0): residual decomposition на CTMC-скелете

`ProjectASkeleton.lean`: `observed_skeleton_kl_residual_decomp` (`lam * KL_obs(skeleton) = N * sigmaCTMC(W) - lam * residual`) и `observed_skeleton_residual_nonneg`; связка конечнопутевого разложения A4 с униформизацией. Аксиомы стандартные.


## Project A M4d (v1.21.0): sparse-support residual decomposition

Добавлены sparse-support версии: `fiberKL_nonneg_support`, `observed_path_residual_nonneg_support`, `observed_path_kl_eq_hidden_minus_residual_support`, `observed_skeleton_kl_residual_decomp_support`, `observed_skeleton_residual_nonneg_support`. Теперь разложение применимо к скелету канонической blind-cycle модели с симметричным носителем.


## Project A M4e (v1.22.0): нормализация и стационарность общих semi-Markov ядер

`ProjectAResolvent.lean`: фундаментальная матрица `obsFundamental`, вложенное ядро `obsEmbeddedP`, flux-веса `obsEdgeWeight`. Доказаны `sum_obsEmbeddedP_eq_one` (нормировка строк), `obsEdgeWeight_stationary` (стационарность flux-весов), `sum_obsEdgeWeight_eq_one`, а также суммы потоков/выходов. Аксиомы стандартные.


## Project A Paper draft v1.0 (v1.23.0)

`paper/project_a.md` доведён до полноценного черновика: abstract, introduction/contributions, setup и Hypothesis R, Theorems A1-A6 с доказательствами (включая резольвентную нормализацию/стационарность и two-block shielding), canonical blind-cycle section, численный visibility scan, Lean formalisation status, limitations/outlook, appendices и references.


## Project A A7 (v1.24.0): полное сокрытие диссипации при трёх блоках

Theorem A7: явное семейство с блоками A={0}, B={1}, D={2,3}; выходы из D не зависят от скрытого состояния, блочная динамика детально сбалансирована, но внутренний скрытый цикл 2<->3 имеет ненулевой ток. Тогда observed block process обратим: `R_obs = 0`, `kappa = 0`, при этом `sigma_hidden > 0`. Добавлен тест на три набора параметров; статья обновлена (Theorem A7).


## Project A A8 (v1.25.0): обратимые законы и полное наблюдение

`ProjectAReversible.lean`: если `revKernel = ψ` поточечно, все edge-KL интегралы и `R_obs` равны нулю. `ProjectADissipation.lean`: для инъективного наблюдения `fiberKL=0`, residual=0, `observed_path_kl_eq_hidden_of_injective` (`KL_obs=KL_hidden`, случай `kappa=1`). Аксиомы стандартные.


## Project A A9 (v1.26.0): одно наблюдаемое ядро — неограниченная скрытая диссипация

Theorem A9: для одного и того же трёхблочного наблюдаемого semi-Markov закона существует обратимое скрытое realization с `sigma_hidden=0` и семейства с `sigma_hidden -> infinity` при `alpha -> infinity`; `R_obs=0` не меняется. Нижняя граница A4 точна, конечной верхней границы нет. Добавлен Python-тест.


## Project A A10 (v1.27.0): иерархия наблюдаемой диссипации и timing-вклад

Theorem A10: точное разложение `R_obs = R_edge + R_time`, где `R_edge` — скорость относительной энтропии вложенной цепи по направленным рёбрам, `R_time >= 0` — условный KL времён ожидания; `0 <= R_edge <= R_obs <= sigma_hidden`. Для полностью наблюдаемой цепи `R_time = 0`. При обратимой вложенной цепи `R_edge = 0`, но `R_obs` может быть положительным за счёт timing. Python: `observed_rate_decomposition`, поля `edge_kl_rate`, `timing_kl_rate`, `timing_fraction`; Lean `ProjectATiming.lean` (`revTransition_row_sum`, `edgeChainKL_nonneg`, `edgeChainRate_nonneg`, `edgeChainKL_eq_zero_of_detailed_balance`, `edgeChainRate_eq_zero_of_detailed_balance`).


## Project A A11 (v1.28.0): полное сокрытие при любом числе блоков + Lean transparent block

Theorem A11: для любого `k >= 2` существует семейство скрытых CTMC с k наблюдаемыми блоками, одним и тем же обратимым наблюдаемым semi-Markov законом (`R_obs=0`), обратимым lift с `sigma_hidden=0` и lift с `sigma_hidden -> infinity`. Python-тест `test_complete_shielding_all_block_counts_two_to_six`. Lean `ProjectATransparent.lean`: `sum_row_pow_of_row_sum`, `sum_row_exp_eq_exp_of_row_sum`, `sum_row_exp_eq_exp_of_row_sum_neg`, `phaseKernelGen_transparent` (transparent-block kernel = single exponential для любого конечного размера блока).


## Project A A12 (v1.29.0): точные характеризации концов видимости

Theorem A12: `R_obs=0` <=> `phi^R = phi` почти всюду (наблюдаемая обратимость); `R_obs = sigma_hidden` <=> `sigma_cond=0` (условная скрытая обратимость); `kappa=0` <=> `R_obs=0`, `kappa=1` <=> `sigma_cond=0`; оба конца достижимы при любом `k>=2`. Добавлен артефакт `results/project_a/hidden_dissipation_scan.json` (20 моделей, k=2..5; одинаковое наблюдаемое ядро, `sigma_hidden` от ~0 до 2.68, `R_obs=0`).


## Project A A9.1 (v1.30.0, первоначально Proposition A13): точная логарифмическая асимптотика скрытой диссипации

Corollary A9.1 (ранее Proposition A13): в трёхблочном семействе A9 `sigma_hidden(alpha) = (13/36) log alpha + (9 log 3 - 4 log 2)/36 + o(1)` при `alpha -> infinity`; следовательно расходимость логарифмическая с точным коэффициентом `13/36`. Добавлен Python-тест `test_three_block_unbounded_hidden_sigma_asymptotic`; статья обновлена.


## Project A A14 (v1.31.0): полный спектр видимости при фиксированном необратимом законе

Theorem A14: явное четырёхблочное семейство с прозрачным блоком D и фиксированным наблюдаемым законом (цикл с часовой скоростью p и против часовой q), `R_obs=(p-q) log(p/q) > 0`. Скрытое стационарное распределение выписано явно; при `alpha*=beta*v2/v1` достигается `sigma_hidden=R_obs`, `kappa=1`; при `alpha -> infinity` `sigma_hidden=((p+q)v1/4) log alpha + O(1) -> infinity`. По непрерывности образ `sigma_hidden` равен `[R_obs, infinity)`, а спектр видимости `kappa` равен `(0,1]`. Python-тест `test_full_visibility_spectrum_fixed_irreversible_observed_law`; обновлён артефакт `results/project_a/hidden_dissipation_scan.json`.


## Project A manuscript v1.3 (v1.32.0): полная вычитка и форматы статьи

Проведена полная перепроверка доказательств и численных значений: исправлены индекс в A2, формулировка A6, значение тока `j_{2->3}=1/72` в A7, формула `R_edge` и условие обратимости в A10, масштабирование стационарного вектора при добавлении листьев в A11, группировка KL в A12. Статья собрана в форматах `paper/project_a.md`, `.tex`, `.html`, `.docx`, `.pdf` (Pandoc + Word), добавлены рисунки и тест `tests/test_project_a_article.py`; полный `verify_all.py` пройден (`212 passed`, 139 аудированных Lean-деклараций).


## Inverse-probe (v1.33.0): быстрая проба sharp inverse problem

`examples/project_a_inverse_probe.py` / `results/project_a/inverse_probe.json`. Для канонической blind-cycle модели перебраны двухсостояниевые реализации блока D, сохраняющие наблюдаемые ядра (similarity-семейство), и прозрачные 2-состояниевые расширения A/B/C. Минимум в D-семействе `sigma_hidden=6.956897` при `R_obs=6.766329` (зазор `0.190568`), что ниже исходного `6.964110`, но строго выше `R_obs`; расширения A/B/C ниже не опускают; ещё три точки канонического семейства дают положительный зазор; A14-семейство даёт зазор `~1e-16`. Это численное свидетельство в пользу строгого зазора, не доказательство для произвольных lifts. Добавлен тест `tests/test_project_a_inverse_probe.py`.


## Project A A15 (v1.34.0): строгий зазор — недостижимость границы data processing

Theorem A15: для любого конечного hidden lift канонического наблюдаемого semi-Markov закона при `a,b,c,d,rho > 0`, `rho != 1` выполнено `sigma_cond > 0`, следовательно `sigma_hidden > R_obs` строго. Доказательство: если условный скрытый путь обратим при заданном наблюдаемом пути, то `w_ac(gamma)/w_ca(gamma^R)` не зависит от длительностей и `H_AB(t)/H_BA(t)` постоянно по `t`; для канонической модели `H_AB'(0)H_BA(0)-H_AB(0)H_BA'(0) = a b c d rho (1-rho)/(a+b) != 0`. Lean `ProjectAStrictGap.lean`: `strictGap_wronskian_ne_zero`, `strictGap_wronskian_pos` (6 новых аудированных деклараций, всего 145). Численные пробы: минимум в 2-состояниевом классе 6.956897 при `R_obs=6.766329`, зазор 0.190568; 3-состояниевые случайные поиски ниже не опускают; заметки `paper/project_a_strict_gap_notes.md`. Равномерный количественный зазор остаётся открытым.


## Project A manuscript v1.4 (v1.35.0): Theorem A15 в основной статье

Theorem A15 (строгий зазор / недостижимость data-processing bound для канонического наблюдаемого закона) добавлена в `paper/project_a.md` с полным доказательством, Wronskian-сертификатом, Lean-разделом и численным обсуждением. Статья пересобрана в `project_a.tex`, `.html`, `.docx`, `.pdf` (24 страницы), провалидирована. Обновлены README/paper README; равномерный gap остаётся открытой проблемой. Проверка: 213 тестов, 145 аксиом-аудитов.


## Project A A16 (v1.36.0): характеризация residual-free Markov-renewal lift-ов

Theorem A16: при положительном носителе блоков `sigma_cond=0` <=> для каждого блока существуют `γ_b>0`, `c_{a,b}>0`: `γ_b(i)Q_b(i,j)=γ_b(j)Q_b(j,i)` и `v_{a,b}(i)=c_{a,b}γ_b(i)r_{b,a}(i)`. Получен явный не-марковский tight-пример (различные собственные значения Q_D, но `R_obs=sigma_hidden`, residual ~7e-18). Lean `ProjectATightness.lean`: `path_weight_ratio_of_detailed_balance` и др. Статья обновлена до manuscript v1.5 и пересобрана во всех форматах.
