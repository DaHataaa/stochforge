# stochforge — стохастическая термодинамика и вывод диссипации по неполным наблюдениям

**GitHub:** https://github.com/DaHataaa/stochforge

Инструменты и исследования: TUR/MTUR, Mpemba, первые проходы, WTD, частичное
наблюдение, HMM/CT-HMM, observed-path KL, аналитическая blind-cycle модель,
Lean-сертификаты. Проверено на Windows, Python 3.13, Ryzen 5 2600; GPU не
требуется.

---

---

## Что доказано сейчас

Версия **1.106.0** (L3 закрыт полностью, Lean 4 + Mathlib, без `sorry`/`admit`; Project A v1.8.16 и Project B preprint v1.60 подготовлены к arXiv):

- **L3 / теорема 2 (канонический blind-cycle):**
  - `canonicalStationary_tendsto_pi0`: `pi_rho -> bcPi*`;
  - `sigmaCTMC_canonical_asymptotic`: `sigmaCTMC / log(1/rho) -> bcAHidden`;
  - `canonicalRObs_div_log_tendsto`: `R_obs / log(1/rho) -> bcAObs`;
  - **`canonicalRObs_div_sigma_tendsto`**:
    `R_obs / sigma -> bcKappa = 3(a+b+e)/(3a+4b+3e)`, причём
    `3/4 <= bcKappa <= 1`.
- **Project A / общий матричный слой:** `ObservedReduction.lean` — общая
  неотрицательность `exp(t Q)` для конечных матриц через сдвиг `Q + B I`,
  нижняя оценка диагонали `exp(-B t)` и неотрицательность общего
  фазово-типового ядра `phaseKernelGen` для произвольного конечного индекса.
  Также определены общие данные блочной редукции `obsBlockSubGenerator`, `obsEntryFlux`,
  `obsEntryVec`, `obsExitVec`, `obsEdgeKernel` и доказана неотрицательность
  `obsEdgeKernel_nonneg_of_shift` для произвольных конечных скрытых состояний и блоков.
  В `ProjectACanonical.lean` доказано уточнение остаточной диссипации канонической
  модели: `canonical_residual_activity` (`A_hidden - A_obs = pi_3^0 c`) и
  `canonical_residual_div_log_tendsto` (`(sigma - R_obs)/log(1/rho) -> pi_3^0 c`).
  В A5 доказано наблюдение A6: для двух наблюдаемых блоков наблюдаемый процесс обратим и `R_obs = 0` при `sigma_hidden > 0` (полная невидимость, `kappa = 0`).
  Численный скан видимости: `examples/project_a_visibility_scan.py` -> `results/project_a/visibility_scan.json` (мультиблочные `kappa` от ~0.001 до ~0.969; двухблочные `R_obs=0`).
  Theorem A7: полное сокрытие диссипации при трёх блоках (`R_obs=0`, `kappa=0` при `sigma_hidden>0`) — явное семейство и Python-тест `test_three_block_complete_shielding_explicit_family`.
  Proposition A8 (Lean): `ProjectAReversible.lean` — если обратное ядро совпадает с прямым, `R_obs=0`; `ProjectADissipation.lean` — для инъективного наблюдения residual=0 и `KL_obs=KL_hidden` (`kappa=1`).
  Theorem A9: одно и то же трёхблочное наблюдаемое semi-Markov ядро допускает скрытые реализации с `sigma_hidden=0` и `sigma_hidden -> infinity` при фиксированном `R_obs=0` — наблюдаемый закон не даёт конечной верхней границы на скрытую диссипацию.
  Theorem A10: точное разложение `R_obs = R_edge + R_time` на вложенную jump-chain и waiting-time части; иерархия `0 <= R_edge <= R_obs <= sigma_hidden`; чисто timing-driven наблюдаемая необратимость. Lean: `ProjectATiming.lean` (`edgeChainKL_nonneg`, `edgeChainRate_nonneg`, `edgeChainKL_eq_zero_of_detailed_balance`).
  Theorem A11 + Lean: полное сокрытие при любом числе блоков `k >= 2` (одно наблюдаемое обратимое ядро, `sigma_hidden` от 0 до бесконечности); общий transparent-block результат `phaseKernelGen_transparent` в `ProjectATransparent.lean` доказывает, что ядро блока с независимыми от состояния выходами является одной экспонентой.
  Theorem A12: точные характеризации концов видимости: `R_obs=0` <=> наблюдаемая обратимость (`phi^R = phi` п.в.), `kappa=1` <=> обратимость условного скрытого закона; оба конца достижимы при любом `k>=2`. Артефакт: `examples/project_a_hidden_dissipation_scan.py` -> `results/project_a/hidden_dissipation_scan.json` (20 моделей для k=2..5, одинаковое наблюдаемое ядро, `sigma_hidden` от 0 до 2.68, `R_obs=0`).
  Corollary A9.1 (ранее Proposition A13): точная логарифмическая асимптотика `sigma_hidden(alpha) = (13/36) log alpha + (9 log 3 - 4 log 2)/36 + o(1)` в трёхблочном семействе A9; Python-тест `test_three_block_unbounded_hidden_sigma_asymptotic`.
  Theorem A14 (финальный результат A): полный спектр видимости при фиксированном необратимом наблюдаемом законе. Для `R_obs = (p-q) log(p/q) > 0` скрытые lifts реализуют все `sigma_hidden in [R_obs, +infinity)` и все `kappa in (0, 1]`; нижняя граница `R_obs` достигается (`kappa=1`), а при `alpha -> infinity` `sigma_hidden = ((p+q)v_1/4) log alpha + O(1)`, `kappa -> 0+`. Python-тест `test_full_visibility_spectrum_fixed_irreversible_observed_law`; обновлён `results/project_a/hidden_dissipation_scan.json`.
  Inverse-probe (v1.45.0): `examples/project_a_inverse_probe.py` -> `results/project_a/inverse_probe.json`. Для канонической blind-cycle модели в классе двухсостояниевых реализаций D (similarity-семейство) минимум `sigma_hidden=6.956897` (ниже исходного `6.964110`, но строго выше `R_obs=6.766329`; зазор `0.190568`); прозрачные 2-состояниевые расширения A/B/C ниже не опускают; в трёх других точках канонического семейства зазор также положителен; A14-семейство даёт зазор `~1e-16`.
  Theorem A15 (v1.45.0): строгий зазор / недостижимость data-processing bound для канонического закона: любой конечный Markov-renewal lift при `a,b,c,d,rho>0, rho!=1` имеет `sigma_cond>0`, `sigma_hidden>R_obs`; Wronskian-сертификат в Lean `ProjectAStrictGap.lean`.
  Theorem A16 (v1.45.0): характеризация residual-free lift-ов (детальный баланс блока + факторизация вход/выход); не-марковский tight-пример; Lean `ProjectATightness.lean`.
  Theorem A18 / v1.45.0: сертифицированная нижняя оценка для всего двухсостояниевого класса канонического D-блока: `sigma_hidden >= R_obs + 0.1799 = 6.946229080078659` (vectorized outward-rounded interval branch-and-bound: 3 983 838 сертифицированных боксов, 178 076 отброшенных, 29 итераций, 0 неразрешённых; артефакт `results/project_a/two_state_certificate.json`, скрипт `examples/project_a_two_state_certificate.py`).
  Proposition A17 / v1.45.0: общая блочная нормальная форма `Q'=[[A0,B],[C,D]]`, `B D^p C=0`; явное слабое огрубление в случае `C=0`; контрпример к энтропийной монотонности слабого огрубления; точная convexity-defect формула для `sigma_cond`.
  Theorem A19 / v1.45.0: равномерный строгий зазор для **всех** конечных Markov-renewal lift'ов канонического закона: существует `Delta_0 > 0` такое, что `sigma_hidden(W') >= R_obs + Delta_0` для любого конечного lift'а. Доказательство: при `theta=-1/2` тилтованный генератор симметричен и отрицательно полуопределён, поэтому матрица аффинностей `S(t)_{ac} = u_a^T exp(t Q(-1/2)) u_c` полностью монотонна в порядке Лёвнера; предельное условие `S*(t)_{AB} = sqrt(H_AB(t) H_BA(t))` даёт отрицательный точный рациональный определитель `det S*^(4)(0) = -19013141023389858065568655756875554259743 / 45000000000000000000000000000000000000000000000 < 0`. Сертификат: `examples/project_a_uniform_gap_certificate.py`, `results/project_a/uniform_gap_certificate.json`. Задача A19 закрыта; открытыми остаются более общие вопросы для произвольных наблюдаемых законов, явная константа в произвольной размерности и Lean-формализация нового аргумента.
  В `ProjectAResolvent.lean` доказаны общая нормализация и стационарность
  полумарковских ядер в резольвентной форме: `sum_obsEmbeddedP_eq_one`
  (строки вложенной матрицы переходов равны 1), `obsEdgeWeight_stationary`
  (flux-веса стационарны), `sum_obsEdgeWeight_eq_one` (нормировка весов).
  В `ProjectASkeleton.lean` то же разложение связано с CTMC-униформизацией:
  `observed_skeleton_kl_residual_decomp`
  (`lam * KL_obs(skeleton) = N * sigmaCTMC(W) - lam * residual`) и
  `observed_skeleton_residual_nonneg`.
  Добавлены sparse-support версии разложения (`observed_skeleton_kl_residual_decomp_support`, `observed_skeleton_residual_nonneg_support`), применимые к канонической blind-cycle модели.
  В `ProjectADissipation.lean` формализовано точное конечнопутевое разложение A4:
  `fiberKL`, `klDiv_eq_push_add_sum_fiberKL`, `observed_path_kl_residual_decomp`,
  `observed_path_residual_nonneg` и `observed_path_kl_eq_hidden_minus_residual`
  (`KL(obs) = N*sigmaDTMC - residual`, residual >= 0).
  В `ProjectATwoBlock.lean` абстрактное ядро A6 формализовано в Lean:
  `edgeKLIntegral_two_eq_zero` и `semiMarkovRateObs_two_eq_zero` — для двух рёбер
  с равными весами, обращением `false <-> true` и нулевыми диагональными ядрами
  все edge-KL интегралы и `R_obs` тождественно равны нулю.
  Добавлен численный отчёт `observed_dissipation_report` (`sigma_hidden`, `R_obs`,
  `residual`, `visibility_kappa`, флаги data-processing), случайные rank-one
  multi-block тесты и черновик статьи [`paper/project_a.md`](paper/project_a.md).
- **Semi-Markov слой:** точная формула скорости relative entropy для
  наблюдаемого semi-Markov процесса, конечнопутевая формула обращения времени,
  стохастичность обратных ядер (`SemiMarkovHidden.lean`, `PhaseType.lean`).
- **Каноническая модель:** явное фазово-типовое ядро блока `D={3,4}` через
  матричную экспоненту, flux-форма `canonicalRObs`, асимптотический предел
  видимости (`CanonicalPhase.lean`, `CanonicalSemiMarkov.lean`,
  `VisibilityLimit.lean`, `ObservedLimit.lean`, `DBlockBounds.lean`,
  `ObservedAsymptotics.lean`).
- **Общий L2/L3 фундамент:** finite KL/Gibbs, data-processing для путей,
  `KL(observed path) <= N * sigmaDTMC`, скелетная CTMC-оценка,
  `0 <= sigmaCTMC`.
- **Python:** точная semi-Markov редукция и расчёт `R_obs` без Монте-Карло
  (`stochforge.semimarkov`), включая общий класс block-conditional /
  rank-one renewal разбиений; `semimarkov_reduction` возвращает блоки, ядра,
  входные/выходные векторы, потоки и стационарные веса рёбер.
- **Проверка:** `python scripts/verify_all.py` — Python-модули и тесты,
  Lean L1/L2/L3 сборка, аудит `LeanL2.Axioms` (только
  `[propext, Classical.choice, Quot.sound]`), отсутствие `sorry`/`admit`.

## Квантовые вычисления: что уже доказано и планы исследований

### Что уже доказано (фундамент для квантовых вычислений)

Квантовое направление не начинается с нуля: оно опирается на уже доказанные
результаты Project A и Project B, точные рациональные сертификаты и Lean-аудит.

- **Project A (наблюдаемая термодинамика и видимость):** точная semi-Markov
  редукция (A1–A2), разложение `KL_hidden = KL_observed + residual` с
  `residual >= 0` и `0 <= R_obs <= sigma_hidden` (A3–A4), функционал
  видимости `kappa` (A5), двухблочное и трёхблочное полное сокрытие (A6–A7),
  универсальное сокрытие для любого числа блоков (A11), точное разложение
  `R_obs = R_edge + R_time` (A10), характеризация концов `kappa=0,1` (A12),
  полный спектр видимости при фиксированном наблюдаемом законе (A14),
  строгое недостижение границы и характеризация tight-lift'ов (A15–A16),
  точный конечный `rho`-предел канонической модели (Theorem B1),
  блочная нормальная форма (A17), сертифицированная двухсостояниевая нижняя
  оценка (A18) и равномерный положительный зазор по всем конечным скрытым
  размерностям (A19).
- **Project B (Loewner/CP-препятствия):** tight-последовательность вынуждает
  `M(t)` быть completely monotone в порядке Лёвнера (B1, B1b, B1c), быть
  completely positive при `t=0` (B1d), при всех `t` (B1f) и для всех
  multi-time moment matrices (B1e). Есть количественные оценки зазора
  (B2, B3, B4i), устойчивость к возмущениям (B4j), строгая иерархия
  пятипортовых препятствий (B4d–B4h, B4l), точные рациональные четырёх- и
  трёхпортовые phase-type контрпримеры (B4u, B4v), частичные результаты для
  двух портов (B4x — два PSD-атома; B4y — rate-ordered случай).
  **Conjecture B4w опровергнута:** точный рациональный двухпортовый
  контрпример B4z (`w0=(3710,160)`, `w1=(3098,-1456)`, `w2=(2317,3787)`,
  `M(t)=e^{-t}S0+e^{-2t}S1+e^{-3t}S2`, четыре точечные тестовые меры при
  `s_i=i ln(3/2)`, `<C_D,K>=-3627109816/59049<0`, normalized
  `-11898733751388/11629986405964309<0`) доказывает, что минимальное число
  портов для автоматической multi-time CP moment condition равно **2**.
  Это матричный контрпример к B4w; вопрос о его конечной phase-type
  реализации при `r=2` остаётся отдельным realization-вопросом.
- **Lean и сертификаты:** Lean L1/L2/L3, 168 аудированных деклараций, только
  стандартные аксиомы `[propext, Classical.choice, Quot.sound]`, без
  `sorry`/`admit`; точные артефакты лежат в `results/project_a/` и
  `results/project_b/`.

### Что уже готово в квантовом инструментарии

Добавлен полностью локальный пакет `stochforge.quantum` (NumPy/SciPy dense
simulation; Qiskit 2.6.3 и Qiskit-Aer 0.18.4 установлены локально как
опциональные адаптеры, без облака и телеметрии):

- `linalg`: Pauli/Clifford-матрицы, partial trace, плотности, энтропия фон
  Неймана, относительная энтропия Умегаки, fidelity, trace distance,
  negativity, coherence, Bloch-вектор;
- `circuits`: `QuantumCircuit` (`h,x,y,z,s,t,sdg,tdg,rx,ry,rz,u3,p,cx,cz,cy,swap,ccx`),
  точные statevector/density matrix, expectation, sampling, Kraus noise model,
  экспорт/импорт Qiskit;
- `channels`: Kraus/Choi, CP/TP/unital проверки, Kraus rank, композиция и
  тензорные произведения каналов, Pauli transfer matrix, entanglement/process
  fidelity, depolarizing/amplitude/phase damping, bit/phase/Pauli-каналы;
- `lindblad`: уравнение Линдблада и супероператор Лиувилля, пропагация,
  стационарные состояния, Gibbs-состояния, Spohn entropy production,
  тепловая двухуровневая модель и трёхуровневая thermal chain;
- `thermo`: WP3 — наблюдаемые/скрытые энтропийные бюджеты с пинчингом,
  видимость `kappa`, residual of coherence, population и GNS detailed-balance
  диагностика, а также двухбанический когерентный thermal bridge;
- `qec`: трёхкубитный repetition code (bit/phase flip), стабилизаторные
  проекторы, пятикубитный код (стабилизаторы, логические операторы),
  syndrome extraction, логическая томография каналов (5-qubit и repetition),
  точный сертификат distance-3 rotated surface code (9 data qubits) и точный
  code-capacity бенчмарк по всем `4^9` ошибкам;
- `process`: WP1 — проекционные квантовые ядра Линдблада, симметризованные
  активные ядра, банк копозитивных свидетелей, сканы и векторный batch-скоринг
  по большому банку свидетелей;
- `optimize`: WP1 — derivative-free оптимизация (differential evolution)
  по 3-уровневому и 2-уровневому семействам с DN-штрафом;
- `tomography`: WP4 — CPTP-проекция Смолина–Гамбетты–Смита, PTM/Choi-инверсия,
  coherent information, конечная qubit-томография и обобщённая d-мерная
  (qutrit) томография;
- `nonmarkov`: WP2 — точные каналы дефазирования классического телеграфного
  процесса, логические revival-кривые и коллективное многокубитное
  телеграфное дефазирование;
- `circuit_noise`: WP2 — Pauli-frame симулятор memory-Z эксперимента
  distance-3 surface code с circuit-level шумом, опциональным per-layer
  idle-шумом и weighted lookup-декодером;
- `obstructions`: мост к Project B — построение moment matrix по ядру,
  CP-screen, Horn-свидетели, проверка точного B4z-артефакта;
- `benchmarks` и CLI:
  ```powershell
  python -m stochforge.quantum info
  python -m stochforge.quantum demo
  python -m stochforge.quantum bench
  python examples\quantum_benchmark.py
  python -m pytest tests\test_quantum.py -q
  ```
  Результат бенчмарков: `results/quantum/quantum_benchmark.json`.

**Что уже выполнено по плану (WP1 pilot, WP2, WP3, WP4, WP6):**

- **WP1 pilot:** `examples/quantum_wp1_scan.py` прогнал 1000 случайных
  генераторов Линдблада (размерности 2–4, два порта, положительные тестовые
  времена, 120 копозитивных свидетелей, включая точный B4z-свидетель).
  Получено 465 doubly-nonnegative moment matrices, 535 не прошли PSD-тест,
  отрицательных свидетелей — 0; лучшее нормированное значение `+0.0056715842`.
  Артефакт: `results/quantum/process_moment_scan.json`.
- **WP1 extended scan:** `examples/quantum_wp1_scan_large.py` →
  `results/quantum/process_moment_scan_large.json`: 3000 испытаний на
  размерностях `(2,3,4,5)`, времена `(0.25,1.0,2.25,4.0)`, 200 свидетелей;
  1207 doubly-nonnegative, 1793 не прошли PSD, отрицательных свидетелей — 0;
  лучшее нормированное значение `+0.00808172295675` (trial 1524, dim 3,
  `randTF245`). H1a по-прежнему не найдена.
- **WP1 big-bank scan:** `examples/quantum_wp1_scan_bigbank.py` →
  `results/quantum/process_moment_scan_bigbank.json`: исходная сетка 1000
  испытаний (dims 2–4, seed 2027) с векторным банком из **3057** копозитивных
  свидетелей (56 Horn pads, 3000 random triangle-free, B4z). 465 DN, 535 не
  прошли PSD, 0 отрицательных свидетелей; лучшее значение
  `+0.00567155539107` (trial 777, `randTF1340`). Векторный batch-скоринг
  сверен со скалярным. Всего по трём сканам: 5000 испытаний, 0 отрицательных
  свидетелей.
- **WP1 optimized search:** `examples/quantum_wp1_optimize.py` и
  `examples/quantum_wp1_optimize_dim2.py` → `results/quantum/process_moment_optimize.json`
  и `process_moment_optimize_dim2.json`. 3-уровневое семейство (10 DE-рестартов,
  Gell-Mann H + Kossakowski-грам, случайные порты): DN-кандидатов не найдено,
  лучший общий witness `+0.060878` (не-DN). 2-уровневое уточнение вокруг pilot
  trial 777 (6 DE-рестартов, 13 параметров, 177 свидетелей): базовое значение
  `+0.0056715842`, лучшее строго DN `+0.0045633844` (Horn(0,2,3,5,7));
  проверка двумя независимыми банками по 3057 свидетелей — по-прежнему
  `+0.0045633844`, отрицательных нет. Отрицательный witness не найден.
- **CP-divisibility/BLP:** марковский amplitude-damping путь CP-делим с нулевым
  backflow; путь `I → phase_damping(0.5) → I` не CP-делим, BLP-мера
  `0.2928932188`.
- **WP2:** `examples/quantum_qec_benchmarks.py` → `results/quantum/qec_benchmarks.json`:
  логическая томография 5-qubit кода (12 строк шума; `depolarizing p=0.01`:
  `F_e=0.9994468189`; `amplitude_damping p=0.1`: `F_e=0.9771391382`;
  Pauli-строки совпадают с точной таблицей логических ошибок) и 3-qubit
  repetition кода (8 строк; `bit_flip p=0.05`: `F_e=0.99275`).
  Distance-3 rotated surface code (9 data qubits): точный алгебраический
  сертификат (rank 8, размерность 1, distance 3) и точный code-capacity
  бенчмарк по всем `4^9=262144` ошибкам: `depolarizing p=0.01` →
  `7.35925935e-4`, `bit_flip/phase_flip p=0.01` → `1.73098923e-3`.
- **WP3:** `examples/quantum_thermo_benchmarks.py` →
  `results/quantum/thermo_benchmarks.json`: аналитическая Proposition Q1
  (incoherent pinching budget), тепловой qubit и 3-level thermal chain.
  Для диагональных начальных состояний `kappa=1`; для когерентных
  `0<kappa<1` (qubit, `beta=1`: `kappa(2)=0.005258`; chain: `kappa(2)=0.016814`),
  residual-бюджет равен `C_rel(rho_0)-C_rel(rho_T) >= 0`. Gibbs-состояние
  chain совпадает со стационарным с точностью `1.1e-16`; population detailed
  balance выполняется, GNS-дефект для когерентной модели нетривиален
  (`1.557917` для qubit), для pure dephasing — `0`.
- **WP3 thermal bridge:** `examples/quantum_thermal_bridge.py` →
  `results/quantum/thermal_bridge.json`: трёхуровневый ladder с двумя банями
  (`beta=[2.0,0.5]`, `gamma=0.2`) и когерентным drive `0<->2`. При
  `Omega=0` ток и когерентность нулевые; при `Omega=0.6` токи
  `J_cold=-0.020650`, `J_hot=+0.020650`, entropy production `0.030975`,
  coherence `l1=0.29123`; энергобаланс и скорость стационарны, все проверки
  `True`.
- **WP4 tomography:** `examples/quantum_tomography_robustness.py` →
  `results/quantum/tomography_robustness.json`: CPTP-проекция
  (Smolin–Gambetta–Smith), точная PTM/Choi-инверсия, coherent information
  (`I/2`: identity `1.0`, depolarizing `p=0.1` — `0.496816`) и конечная
  qubit-томография (12 испытаний на канал и число отсчётов). Для depolarizing
  `p=0.05`: process fidelity `0.9546 -> 0.9672 -> 0.9819 -> 0.9980` при
  `50 -> 200 -> 1000 -> 10000` отсчётов; сырая линейная инверсия при малых
  отсчётах не-CP, все спроецированные матрицы CPTP (`100%`).
- **WP4 qutrit tomography:** `examples/quantum_qutrit_tomography.py` →
  `results/quantum/qutrit_tomography.json`: обобщённый базис Гелл-Манна
  (`d=2,3`, ортонормальность `< 1e-15`), `d^2` пробных состояний, точная
  реконструкция qutrit-каналов с fidelity `1.0`; конечные отсчёты (8 испытаний
  на точку): identity `0.937673 -> 0.974550 -> 0.987852`, depolarizing `p=0.2`
  (`dim=3`) `0.866555 -> 0.921293 -> 0.970909` при `100 -> 500 -> 2000`
  отсчётов; сырой Choi не-CP при 100/500 отсчётах, все спроецированные
  каналы CPTP (`100%`).
- **WP2 non-Markovian:** `examples/quantum_nonmarkov_qec.py` →
  `results/quantum/nonmarkov_qec.json`: точный телеграфный процесс
  (`lambda=0.2, g=1.0`), путь каналов не CP-делим, BLP-мера `0.731944`;
  логическая fidelity 5-qubit кода возрождается с `0.013922` (`t=3`) до
  `0.383952` (`t=6`), repetition — с `0.431652` до `0.508069`.
- **WP2 correlated:** `examples/quantum_correlated_nonmarkov_qec.py` →
  `results/quantum/correlated_nonmarkov_qec.json`: коллективное телеграфное
  дефазирование (`lambda=0.2, g=0.2`, все связи 1) на 5 кубитах; матрица
  факторов PSD (`min eig ~ -5e-15`), repetition fidelity `0.513508` (`t=4`)
  → `0.550641` (`t=6`), 5-qubit fidelity `0.989393` (`t=2`) → `0.643245`
  (`t=8`).
- **WP2 circuit-level:** `examples/quantum_circuit_level_surface_code.py` →
  `results/quantum/circuit_level_surface_code.json`: Pauli-frame симулятор
  memory-Z эксперимента (9 data + 8 ancilla, 3 раунда, 24 детектора,
  1248 элементарных ошибок; CNOT-порядок без горизонтальных hook-пар).
  Одиночные ошибки: 168 с логическим эффектом, 0 с нулевым синдромом,
  0 ошибочно декодированных, ведущий коэффициент `O(p)` равен `0.0`.
  Логическая ошибка (10000 шотов): `0.0` (p=0.0005), `0.0004` (p=0.001),
  `0.0014` (p=0.002), `0.0069` (p=0.005), `0.0315` (p=0.01), `0.0980`
  (p=0.02). Декодер — weighted lookup по 1–2 ошибкам (не MWPM).
- **WP2 circuit-level idle noise:** `examples/quantum_circuit_level_idle.py` →
  `results/quantum/circuit_level_idle.json`: слоистая схема (8 слоёв на раунд,
  24 слоя) с независимым single-qubit depolarizing `p` на кубитах, не
  затронутых в слое. 630 idle Pauli ошибок, всего 1878 элементарных ошибок;
  single-fault `O(p)` коэффициент `0.0`, 276 ошибок с логическим эффектом,
  0 с нулевым синдромом, 0 ошибочно декодированных. Сравнение (5000 шотов):
  logical error без/с idle: `0.0/0.0006` (p=0.0005), `0.0002/0.0030`
  (p=0.001), `0.0004/0.0148` (p=0.002), `0.0068/0.0678` (p=0.005),
  `0.0284/0.2166` (p=0.01); idle-шум ухудшает ошибку при всех p.
- **WP6 интеграция:** локальный API `GET /api/quantum/summary` и
  `GET /api/quantum/artifact/<name>`, вкладка **Quantum** в локальном
  desktop UI; сводка — 16 артефактов и 46 проверок (все `True`).
- **WP4 cross-check:** `examples/quantum_qiskit_crosscheck.py` →
  `results/quantum/qiskit_crosscheck.json`: 5 statevector-схем и 3 шумовых
  канала совпадают с Qiskit 2.6.3 (расхождение `< 1e-15`).

Сводка результатов и ограничений: [`docs/QUANTUM_RESULTS.md`](docs/QUANTUM_RESULTS.md).

**Формальные теоремы и доказательства:** [`docs/QUANTUM_THEOREMS.md`](docs/QUANTUM_THEOREMS.md) — Theorem 1 (точные closed-form многочлены ошибки distance-3 кода: `18 p^2(1-p)^7 + ... + p^9`, ведущий член `18 p^2`), Theorem 2 (точный квадратичный закон circuit-level эксперимента: `P_fail = c2 p^2 + O(p^3)`, `c2 = 43867/225` без idle и `529292/225` с idle), Proposition 3 (обобщённая томография для любого `d>=2`), Theorem 4 (CPTP коллективного телеграфного канала и точная формула fidelity repetition-кода), Proposition 5 (incoherent pinching entropy budget, `0 <= kappa <= 1`).

### Планы на квантовые вычисления (только планы)

Подробный план с гипотезами, критериями успеха и 30-дневным чек-листом:
[`docs/QUANTUM_PLAN.md`](docs/QUANTUM_PLAN.md).

- **WP1 — Quantum process-moment diagnostics (главная цель):** строить
  проекционные ядра квантовых полугрупп Линдблада, формировать multi-time
  moment matrices по теореме B1e и искать точные/рациональные CP-свидетели
  скрытой памяти (не-марковского шума), отличимые от обычных PSD/Hankel
  тестов. Проверить гипотезы H1a/H1b на 3–4-уровневых системах с двумя
  наблюдаемыми подпространствами.
- **WP2 — Noise-aware QEC (базовая часть выполнена):** circuit-level
  memory-Z эксперимент с idle-шумом, независимый и коллективный
  non-Markovian телеграфный шум реализованы; осталось добавить MWPM/ML-
  декодирование, большие расстояния для пороговых кривых и CP-moment
  свидетели как ограничение на модель шума.
- **WP3 — Quantum thermodynamics / Gibbs samplers (базовая часть выполнена):**
  Spohn entropy production, видимость `kappa`, coherence residual,
  population/GNS detailed-balance диагностика и когерентный двухбанический
  thermal bridge реализованы; осталось добавить finite-time thermodynamic
  uncertainty relations и heat-engine/COP-бенчмарки.
- **WP4 — Channel geometry / CP-divisibility / tomography (базовая часть
  выполнена):** CPTP-проекция, PTM/Choi-инверсия, coherent information,
  BLP/trace-distance non-Markovianity, конечная qubit- и qutrit-томография и
  Qiskit/Aer кросс-проверка реализованы; осталось SDP-проекция и калибровка
  измерительных базисов.
- **WP5 — Честные критерии преимущества:** только проверяемые конструкции
  (точные свидетели + явные реализации + устойчивость), публикация
  отрицательных результатов, разделение «доказано / точный сертификат /
  численное свидетельство / гипотеза».
- **WP6 — Интеграция (базовая часть выполнена):** локальный API
  `/api/quantum/*` и вкладка Quantum в desktop lab уже подключены;
  версионирование сертификатов и бенчмарков идёт вместе с релизами.

## Что может быть дальше (Project A)

Сейчас начат **Project A** — обобщение с одной 5-состояниевой модели на общую
теорию наблюдаемой диссипации для скрытых CTMC с блочным наблюдением:

- точная semi-Markov редукция для класса block-conditional / rank-one
  renewal-lumpable CTMC;
- общая flux/phase-type формула для `R_obs`;
- неравенство `0 <= R_obs <= sigma_hidden` и разложение
  `sigma_hidden = R_obs + sigma_cond` (скрытая условная диссипация);
- характеризация случаев равенства и функционал видимости
  `kappa = R_obs / sigma_hidden`; канонический blind-cycle — следствие;
- Lean-ядро общей редукции и, по возможности, finite/skeleton версия
  data-processing; полный план: [`docs/PROJECT_A.md`](docs/PROJECT_A.md).

Ближайшие практические направления после A: sharp observed/coarse-grained
TUR и inference-неравенства, задача о минимальной скрытой диссипации по
наблюдаемому semi-Markov закону, фазовые переходы видимости для сетей.

## Быстрый старт

```powershell
git clone https://github.com/DaHataaa/stochforge.git
cd stochforge
python -m pip install -e .
python -m pytest -q
python scripts\verify_all.py
```

Пример общего semi-Markov reduction:

```python
import numpy as np
from stochforge import (
    BlindCycleModel,
    observed_kl_rate_semimarkov,
    semimarkov_reduction,
)

model = BlindCycleModel()
W = model.generator()
red = semimarkov_reduction(W, model.mapping)
print(red["n_obs"], red["n_edges"], red["observed_activity"])

detail = observed_kl_rate_semimarkov(W, model.mapping)
print(detail["rate"], detail["sigma_hidden"], detail["residual"])
```

Lean (L2/L3):

```powershell
cd lean_l2
lake build LeanL2.Axioms
```

---

## Что открыто и доказано

### 1. Токовая слепота при траекторной видимости

Найден и объяснён класс скрытых CTMC, в котором токовые границы (TUR/MTUR) почти
ничего не дают, а необратимость наблюдаемой траектории восстанавливает почти всю
диссипацию.

Каноническая модель (`stochforge/blind_model.py`): 5 скрытых состояний, 4
наблюдаемых блока `mapping = [1,0,2,3,3]`:

```
A={1}, B={0}, C={2} (ловушка), D={3,4};
прямые рёбра: 0→1:k, 1→4:a, 1→3:b, 3→4:c, 4→0:d, 1→2:e, 2→0:g;
обратные рёбра: rho × forward.
```

Скрытый переход `3→4` невидим внутри блока `D`. Для него выведены:

```
sigma = ln(1/rho) * F_net(rho)                         (точно при любом rho)
A_hidden = c d g k (3a+4b+3e) / Den
A_obs    = 3 c d g k (a+b+e) / Den
kappa    = A_obs/A_hidden = 3(a+b+e)/(3a+4b+3e) in [3/4, 1]
R_obs / sigma -> kappa   при rho -> 0, a > 0
```

- Медленная ловушка (`e=g=eta -> 0`) даёт токовую слепоту:
  `B_link ~ g + g^2 W_active/e` (`~4.1 eta`), MTUR по всем рёбрам `~8.18 eta`,
  тогда как `sigma` остаётся `O(1)`, а `R_obs/sigma -> kappa`.
- При `a=0` вырожденный предел равен `1` (обратное ядро получает лишний
  порядок `rho^2`).
- Свипы и фазовая диаграмма: `results/analytical_blind_model/` (96 моделей;
  `old MTUR/sigma` от `1.16e-5` до `3.42e-2`, точное `R_obs/sigma` от `0.858`
  до `1.0`; `rho`-свип подтверждает `R_obs/sigma = kappa + C/ln(1/rho)`).

### 2. Точная observed-KL скорость (без Монте-Карло)

`stochforge/semimarkov.py` даёт точную скорость относительной энтропии
`R_obs = lim (1/T) D(P_fwd || P_rev)` через марковский процесс обновления на
ориентированных наблюдаемых рёбрах:

```
psi_{e,f}(t) = v_{a->b} exp(Q_b t) r_{b->c}
psi^R_{e,f}(t) = (rho_{f^R}/rho_{e^R}) psi_{f^R,e^R}(t)
R_obs = (1/m) sum_e rho_e sum_f ∫ psi_{e,f} ln(psi_{e,f}/psi^R_{e,f}) dt
```

Это детерминированный интеграл, а не Монте-Карло и не bootstrap. Проверки:
`R_obs <= sigma` (data processing); при полном наблюдении `R_obs = sigma` точно
(случайные CTMC до `n=7`, ошибка `<1e-12`); semi-Markov совпадает с Монте-Карло
на тестовых моделях.

**Точные значения героев кампании 0.9.0:**

| герой | `sigma` | старый MTUR / sigma | точная `R_obs` | `R_obs / sigma` |
|---|---:|---:|---:|---:|
| `seed=352406173` | 4.303730 | 0.00639% | 4.199245 | **97.572%** |
| `seed=1356991480` | 26.596794 | 3.955% | 26.565391 | **99.882%** |

Прежние 83.6% для главного героя были консервативной Монте-Карло LCB.

### 3. Формальные доказательства в Lean

- **L1 (без Mathlib)** — `lean/BlindCertificate.lean`: для рационального
  экземпляра канонической модели (`k=1,a=9/10,b=1/10,c=d=1,e=g=1/5000,
  rho=1/10000`) проверены `native_decide` аксиомы генератора, точное `pi`,
  активности, `kappa`, уравнение Пуассона, TUR-граница и
  `1000 * bound < 9 * netFlux`, то есть `bound/sigma < 1/1000` (фактически
  `1.18e-4`).
- **L2 (Lean 4 + Mathlib)** — `lean_l2/`:
  - `BlindL2.gibbs_finset`, `klDiv_nonneg` — неравенство Гиббса;
  - `klDiv_push_le` — data processing inequality для детерминированного
    отображения;
  - `pathWeight_klDiv_eq`, `observed_path_kl_le_sigma` — конечногогоризонтная
    теорема для скрытой марковской цепи:
    `KL(observed path || reversed observed path) <= N * sigmaDTMC`;
  - `bc_den_pos`, `bc_pi_sum`, `bc_pi_balance_*`, `bc_AHidden_eq_flux`,
    `bc_AObs_eq`, `bc_kappa_formula`, `bc_kappa_bounds` — общая
    вещественнозначная алгебра канонической blind-cycle модели и
    `3/4 <= kappa <= 1`.
  - `no sorry/admit`; `LeanL2.Axioms` показывает только стандартные аксиомы
    `[propext, Classical.choice, Quot.sound]`.
- **L3 (начат, Lean 4 + Mathlib)** — `lean_l2/LeanL2/CTMC.lean`,
  `CTMCIntegral.lean`: обращённый генератор и униформизация `P = I + W/λ`;
  `sigmaCTMC π W = λ * sigmaDTMC π (uniformP W λ)`; непрерывное второе начало
  `0 ≤ sigmaCTMC` и все оценки/DPI для разреженного симметричного носителя
  (т.е. для канонической blind-cycle модели); интегралы экспоненциальных
  времён ожидания и точный
  exponential KL-интеграл `log(q/q') + q'/q - 1 ≥ 0`; униформизационное
  следствие `λ * KL_obs(skeleton path) ≤ N * sigmaCTMC`; точная semi-Markov
  формула для **полностью наблюдаемой** CTMC (`semiMarkovRateFull_eq_sigma`:
  `R_semiMarkov = sigmaCTMC` через экспоненциальные ядра и интегралы);
  двухкомпонентное фазовое ядро `phaseKernel2` (связка с
  `v exp(diagonal(λ1,λ2) t) r` через `Matrix.exp`), инволюция и
  ряд-стохастичность semi-Markov обращения ядер, свойства обращённого
  CTMC-генератора (`reverseW_*`) и явная алгебра скрытого блока `D={3,4}`
  (`canonicalQD`, вход/выходы). В `CanonicalPhase.lean` недиагональный
  `canonicalQD` диагонализован: доказаны
  `exp(t Q_D) = e^{λ+ t} P+ + e^{λ- t} P-`,
  `v exp(t Q_D) r = canonicalPhaseKernel`, неотрицательность ядра (для
  `v,r ≥ 0`, `t ≥ 0`), интегрируемость, точный интеграл и нормировка
  exit-ядра `D` (`∫(K_DB+K_DA)=1`). В `SemiMarkovHidden.lean` формализован
  абстрактный слой скрытой semi-Markov `R_obs` и обращение весов конечных
  путей; в `CanonicalSemiMarkov.lean` — явные фазовые ядра рёбер
  канонической модели, их ряд-стохастичность, стационарные flux-веса,
  ряд-стохастичность обращённых ядер и `canonicalRObs`. Предел
  `rho -> 0` ещё не формализован.

### 4. Эмпирическая кампания и fair baseline

Нулевая версия кампании 0.9.0: 786 структурированных разреженных CTMC
(`W = s(P-I)`, `Dirichlet(alpha)`-строки, детерминированные разбиения),
108 hero-записей в 4 эпохах. Fair-аудит дискретной кампании 0.7.0 с MTUR по всем
наблюдаемым рёбрам: 17 из 24 героев выжили. Главный слепой CT-герой —
`seed=352406173` (5→4, `mapping=[1,0,2,3,3]`, `alpha=0.044`, `rate_scale=0.391`).

---

## Слабые стороны и ограничения

- **Каноническая модель — минимальный механизм, а не общая теорема.** Не
  доказано, что все DIRICHLET-герои сводятся к ней; классификация всей кампании
  через semi-Markov формулу — следующий шаг.
- **Только детерминированные наблюдения.** Шумные/стохастические каналы не
  включены.
- **Slow-trap scaling** (`B_link ~ g + g^2 W_active/e`) выведен в приближении
  возобновления и подтверждён точными вычислениями, но не входит в Lean- или
  статью-доказательство Теоремы 2.
- **Lean L3: закрыты пункты 1 и 2, остаётся предел `rho -> 0`.** Формализованы
  униформизация, `sigmaCTMC = λ sigmaDTMC`, второе начало, экспоненциальные
  интегралы, skeleton-следствие, точная semi-Markov формула для полностью
  наблюдаемой CTMC, явный фазовый kernel скрытого блока `D={3,4}`, а также
  общий слой скрытой semi-Markov `R_obs` и его каноническая реализация
  (ядра рёбер, стационарные веса, обращённые ядра, `canonicalRObs`).
  Предел `rho -> 0` (Теорема 2) ещё не формализован; Lean L1 покрывает
  только рациональный экземпляр и TUR-часть.
- **Числа героев** — детерминированная квадратура semi-Markov, а не Lean L2
  сертификат; ошибка квадратуры контролируется, но формально не доказана.
- **Адаптивный отбор героев** остаётся selection bias; для фиксированной сети
  значение `R_obs` точное, но внешняя предрегистрированная валидация семейства
  ещё нужна.
- **LaTeX-версия статьи** (`paper/blind_cycle.tex`) локально не компилировалась:
  TeX в окружении не установлен.
- **Lean Mathlib** требует загрузки olean-кэша (`lake exe cache get`); `.lake`
  не хранится в git.

---

## Что умеет библиотека

- **CTMC/DTMC:** генераторы, стационарные распределения, энтропия, токи,
  активности, первые проходы, поглощение, committor, большие уклонения, SCGF,
  rate function, TUR/MTUR/WTD, Mpemba (включая спиновые цепочки и Фоккер–Планк).
- **Частичное наблюдение:** детерминированные и стохастические каналы,
  lumpability, сжатые наблюдаемые пути, времена ожидания, HMM/CT-HMM forward,
  оценка observed-path KL, semi-Markov точная скорость.
- **Blind-cycle аналитика:** `BlindCycleModel` (замкнутые формулы, активности,
  `kappa`, точная `R_obs`, slow-trap TUR-асимптотика, SymPy-выводы).
- **Симуляция и ускорение:** Gillespie SSA (numba), native DLL `stochforge_native.dll`
  (C + AVX2/FMA inline asm + Win32 threads), HMM native kernel, AVX-инструменты.
- **Визуализация:** matplotlib-панели и интерактивные Plotly HTML.
- **Исследовательские кампании:** адаптивные CT/DTMC-кампании, fair MTUR-аудит,
  фазовые диаграммы, высокоточные проверки.
- **Формальная верификация:** Lean L1 (`lean/`), Lean L2 + Mathlib и
  начатый L3 (`lean_l2/`).

### Ключевые модули

```
stochforge/blind_model.py      каноническая blind-cycle модель
stochforge/semimarkov.py       точная observed-KL скорость (марковское обновление)
stochforge/cthmm.py            CT-HMM likelihood и MC-оценка observed-KL
stochforge/trajectory_inference.py  DTMC/HMM observed-KL
stochforge/inference.py        модельные TUR/MTUR/WTD-границы
stochforge/estimators.py       оценки по конечным данным + bootstrap
stochforge/observation.py      частичное наблюдение, lumpability, waiting times
stochforge/mtur.py, wtd.py, first_passage.py, discrete.py, counting.py
stochforge/mpemba.py, spins.py, fokker.py, classification.py, networks.py
stochforge/simulation.py, hidden.py, benchmarks.py, native.py, visualize.py
```

---

## Быстрый старт

```powershell
git clone https://github.com/DaHataaa/stochforge.git
cd stochforge
python -m pip install -r requirements.txt
python -m pip install -e .
python -m pytest -q
```

Короткий пример:

```python
from stochforge import BlindCycleModel

model = BlindCycleModel()  # k=1, a=.9, b=.1, c=d=1, e=g=2e-4, rho=1e-4
s = model.summary()
print(s["sigma_exact"], s["old_mtur_ratio"], s["observed_kl_ratio_exact"])
# 6.964109601... 0.0002353... 0.971600...
```

Воспроизвести числа статьи и Lean-сертификаты:

```powershell
python scripts/analytical_blind_model.py --out results\analytical_blind_model
python scripts/generate_lean_certificate.py

# Lean L1 (без Mathlib)
lean lean\BlindCertificate.lean

# Lean L2 + Mathlib
cd lean_l2
lake exe cache get
lake build
lake build LeanL2.Axioms
```

Lean 4.37.1 ставится через общий elan (`ELAN_HOME`, на этой машине
`D:\Program Files\elan`; `%ELAN_HOME%\bin` добавлен в `PATH`). Локальная копия в
`.tools/elan` больше не используется. Без Lean Python-часть и тесты работают
независимо; Lean-тесты пропускаются, если toolchain недоступен.

---

## Где что лежит

| путь | содержимое |
|---|---|
| `stochforge/` | Python-библиотека |
| `csrc/` | исходники native DLL (`stochforge_native.c/.h`) |
| `tests/` | pytest: 197 тестов (включая Lean L1/L2 проверки) |
| `scripts/` | кампании, аналитические свипы, генератор Lean L1 |
| `results/` | результаты кампаний, свипов, фазовая диаграмма |
| `docs/ANALYTICAL_BLIND_MODEL.md` | полный вывод аналитической blind-модели |
| `docs/PROJECT_B.md` | план и инфраструктура второй статьи (Project B: общий symmetric-tilt критерий) |
| `docs/RESEARCH_LOG.md` | журнал исследований, решения, тайминги, ограничения |
| `paper/` | материалы статей: `project_a.*`, `project_b.*`, `project_a_strict_gap_notes.md`, `project_b_notes.md`, `blind_cycle.md`, `blind_cycle.tex`, `one_pager.md`, `README.md`, `figures/` |
| `lean/` | Lean L1 сертификат (без Mathlib) |
| `lean_l2/` | Lean L2 + Mathlib и L3 (CTMC/uniformization/integrals/semi-Markov/phase-type/CanonicalPhase), `README.md` |

---

## Статус

Версия `1.106.0`; Project A — `paper/project_a.md` (preprint v1.8.16, tag v1.106.0, arXiv-ready bundle `paper/arxiv/` и `paper/project_a_arxiv.zip`) и форматы `project_a.tex/.html/.docx/.pdf`; Project B — `paper/project_b.md` (preprint v1.60, tag v1.106.0, arXiv-ready bundle `paper/arxiv_b/` и `paper/project_b_arxiv.zip`) и форматы `project_b.tex/.html/.docx/.pdf`. Lean L1, L2 и L3 проверены
локально (`LeanL2.Axioms`: 168 аудированных деклараций, только стандартные
аксиомы; без `sorry`/`admit`). Тесты:
`290 passed` (Lean-часть — при установленном toolchain; не запускать
Lean-тесты параллельно с `lake build`; для сборки статей используется
`paper/build_article.py` и `paper/build_article.py --project b`). Project B:
препринт — `paper/project_b.md`, план — `docs/PROJECT_B.md`, заметки —
`paper/project_b_notes.md`, инструменты — `stochforge/symmetric_tilt.py`,
артефакты — `results/project_b/`. История решений и тайминги — в
`docs/RESEARCH_LOG.md`.


**L3 ПОЛНОСТЬЮ ЗАКРЫТ (v1.45.0).** Точка 3 теоремы 2 формализована: `canonicalStationary_tendsto_pi0`, `sigmaCTMC_canonical_asymptotic`, `canonicalRObs_div_log_tendsto` и итоговая `canonicalRObs_div_sigma_tendsto : R_obs/sigma -> bcKappa = 3(a+b+e)/(3a+4b+3e)` без `sorry`/`admit`; аудит аксиом — только стандартные `[propext, Classical.choice, Quot.sound]`.


**Project A:** общая теория наблюдаемой полумарковской диссипации; статья v1.8.16 (preprint) закрывает A19 и включает Theorems A15–A19, Proposition A17, сертифицированную оценку A18 и точный рациональный сертификат A19; `paper/project_a.md` (v1.8.16), `project_a.tex/.html/.docx/.pdf`, arXiv-bundle `paper/arxiv/` и `paper/project_a_arxiv.zip`. Автор — Danila Hatuncev, Ryazan State Radio Engineering University.

**Project B (v1.106.0, preprint v1.60):** общий критерий симметричного тилта для произвольных наблюдаемых semi-Markov законов. Препринт — `paper/project_b.md` (arXiv-ready bundle `paper/arxiv_b/` и `paper/project_b_arxiv.zip`, форматы `project_b.tex/.html/.docx/.pdf`); доказаны/сформулированы Theorem B1, **Theorem B1b** (boundary-support версия с нулями при `t=0`) и **Theorem B1c** (support-general версия с тождественно нулевыми каналами и приводимым носителем), Corollary B2 (равномерный зазор по конечному минору), Corollary B3 (скалярный диагональный тест), **Theorem B4b** (multi-port sharpness для диагональных hidden-блоков), **Proposition B4c** (явный недиагональный tight-пример), Proposition B4 (one-port sharpness), **Theorem B1d** (complete-positivity obstruction), **Theorem B1e** (completely positive multi-time moment obstruction), **Corollary B1f** (полная позитивность `M(t)` при всех временах), **Theorem B4d** (пятипортовый контрпример к полному converse), **Theorem B4e** (явная оценка `sigma_cond >= 0.0019` для пятипортового контрпримера), **Theorem B4f** (пятипортовый контрпример с completely positive `M(0)`), **Theorem B4g** (явная оценка `sigma_cond >= 2e-6` для all-time контрпримера), **Theorem B4h** (multi-time CP контрпример при all-time pointwise CP), **Theorem B4i** (общая количественная CP-моментная оценка `sigma_cond >= Delta / Gamma(C,phi)`), **Theorem B4j** (устойчивость CP-оценки к возмущениям ядер), **Corollary B4k** (скрытая диссипация при нулевом наблюдаемом производстве энтропии), **Corollary B4l** (отказ converse для всех `r>=5`), **Proposition B4m** (два rank-one спектральных атома всегда дают CP-моментную матрицу), **Proposition B4n** (Diananda-редукция для четырёх портов), **Conjecture B4o опровергнута Proposition B4u** (точный рациональный четырёхпортовый контрпример: `M(t)=e^{-t}S1+e^{-2t}S2`, `K=[[M0,M(s)],[M(s),M(2s)]]`, `<C0,K> = -93/2000 < 0`, плюс валидная 8-состояниевая phase-type реализация `Q,V,R`; следовательно полный converse отказывает уже при `r=4`, порог `<=4`), **Corollary B4u.1** (контрпример минимален: 2 атома, 2 тестовые меры, нужен sign-indefinite атом), **Proposition B4p** (один спектральный атом произвольного ранга всегда даёт CP-моментную матрицу при `r<=4`), **Proposition B4q** (разложение по entrywise-nonnegative PSD атомам всегда даёт CP-матрицу при `r<=4`), **Proposition B4r** (точный рациональный контрпример к decomposition-independent версии B4o: `∫tr(N_C(a)Σ) = -143/100 < 0` при CP `K`), **Proposition B4s** (block-Diananda достаточное условие неотрицательности интеграла для отдельных `C`: если `C=P+N`, `N>=0`, `D_P(a)>=0` при всех `a>=0`, то интеграл неотрицателен), **Corollary B4s.1** (явное хорошее разложение для `C8`), **Proposition B4t** (block-Diananda разложение не существует для всех копозитивных `C`: точный рациональный dual-сертификат `X∈K*∩NN`, `min X = 4047/12500000`, `<C0,X> = -4814275623986347/1250000000000000 < 0`), **Proposition B4v** (точный рациональный трёхпортовый контрпример: `S1,S2` 3×3, `M(t)=e^{-t}S1+e^{-2t}S2`, три тестовые меры `q=(1,1/2,1/10)`, `<C0,K>=-7/250<0`, валидная 6-состояниевая phase-type реализация; порог `<=3`, остаётся только `r=2`), **Proposition B4x** (two arbitrary-rank PSD spectral atoms at two ports always pass CP tests; следовательно, любой `r=2` контрпример к B4w требует как минимум трёх различных decay rates), **Proposition B4y** (rate-ordered sign principle: если все sign-indefinite атомы быстрее всех entrywise-nonnegative атомов, то K полностью положительна; значит, контрпример к B4w обязан иметь чередующиеся rates: positive slow — negative intermediate — positive fast), **Conjecture B4w опровергнута Proposition B4z** (точный рациональный двухпортовый контрпример: `w0=(3710,160)`, `w1=(3098,-1456)`, `w2=(2317,3787)`, `S_k=w_k w_k^T`, `M(t)=e^{-t}S0+e^{-2t}S1+e^{-3t}S2`, четыре точечные тестовые меры при `s_i=i ln(3/2)`; `8x8` матрица `K` с min entry `159939584/19683 > 0`, копозитивный свидетель `C_D` даёт `<C_D,K>=-3627109816/59049<0`, normalized `-11898733751388/11629986405964309<0`; следовательно, минимальное число портов для автоматического multi-time CP moment condition равно 2; скрипт `examples/project_b_b4w_r2_counterexample.py`, API `GET /api/r4/counterexample_r2`), Theorem B5 (устойчивость на окрестности параметров), Proposition B6 (явный рациональный параметрический бокс канонического семейства), **Theorem B7** (универсальный символьный минор блочного Hankel порядка 1 для всего канонического семейства `rho != 1`), **Theorem B8** (общий количественный моментный obstruction), **Theorem B9** (явная размерно-независимая оценка `sigma_cond >= 1.4e-8` для default-модели), **Theorem B10** (матричный количественный моментный obstruction) и **Theorem B11** (явная оценка `sigma_cond >= 8e-5` для не-default двухпортовой точки `(a,b,c,d,rho)=(1,1,1,2,1/4)`). Реализован точный модуль `stochforge/symmetric_tilt.py` (производные ядер, Loewner PSD-проверка, скалярные и блочные ганкелевы матрицы, JSON-сертификаты), скрипт `examples/project_b_symmetric_tilt_probe.py`, артефакт `results/project_b/symmetric_tilt_probe.json` (7 рациональных случаев + 15-точечная рациональная окрестность default + трёхпортный пример). Первые результаты: (i) для канонического default-блока скалярный ганкелев минор `H_AA(0) H_AA''(0) - (H_AA'(0))^2 = -25066932883/312500000000000000000 < 0` уже даёт более простое препятствие, чем матричный детерминант A19 порядка 4; (ii) скалярный тест не универсален — при `(a,b,c,d,rho)=(1,1,1,2,1/4)` оба диагональных минора положительны и все матричные derivative-PSD тесты до порядка 6 проходят, но блочный Hankel-тест порядка 1 падает (`-9/1024`); (iii) построен трёхпортный неканонический пример, где все диагональные ядра completely monotone, но `det M_{1,2}(0) = -1/512 < 0`, встроенный в конкретный пятисостояниевый CTMC; (iv) доказан явный параметрический бокс `[4/5,1] x [1/10,1/5] x [1,3/2] x [9/10,1] x [10^-4,10^-3]` с равномерным скалярным Hankel-препятствием (`results/project_b/canonical_box_certificate.json`); (v) **Theorem B7** — символьный сертификат для всего канонического семейства (`results/project_b/canonical_family_certificate.json`). План — `docs/PROJECT_B.md`, заметки — `paper/project_b_notes.md`. **Section 8** переводит критерии в наблюдаемый термодинамический протокол вывода и демонстрирует его на finite-affinity пятипортовом кольце (`examples/project_b_physical_ring.py`, `results/project_b/physical_ring.json`): при `R_obs≈0.00405` и истинном `sigma_hidden≈0.64765` сертифицирован дополнительный зазор `>=3.30e-4` (улучшение гарантированной нижней оценки над `R_obs` на ~8.2%). Конечные сертификаты, копозитивность Хорна и лемма о сжатии формализованы в Lean 4 (`lean_l2/LeanL2/ProjectB.lean`, 168 audited declarations, только стандартные аксиомы).

**StochForge — desktop (v1.106.0).** Универсальное локальное десктоп-приложение для исследования стохастической термодинамики, в котором Project B — отдельный модуль. Запуск окна: `StochForge.cmd`, `StochForge.pyw` или `python -m stochforge.lab desktop` (локальный сервер на loopback + отдельное окно Chrome/Edge в app-режиме с собственным профилем; закрытие окна останавливает сервер). Вкладка **Platform** охватывает CTMC-сети (two-state, driven 3/4-state rings), скрытую марковскую модель Project A blind cycle, overdamped Fokker-Planck double well, Ising/Glauber spin chains, произвольный custom CTMC, единую диагностику (EPR, активность, стационарное распределение, спектральная щель, edge currents, MTUR/TUR-оценки, semi-Markov observed KL, lumpability/observation, релаксационные кривые и Mpemba crossing), параметрические свипы и method toolbox по всем модулям `stochforge`. Вкладка **Currents & DTMC** добавляет произвольные наблюдаемые: пользовательский ток (ориентированное ребро, взвешенный набор рёбер или полная матрица приращений) на пресете или custom CTMC, long/finite-time кумулянты, SCGF \(\psi(\chi)\), функцию больших уклонений \(I(j)\), TUR-оценку, first-passage статистику/распределение/absorption probabilities и произвольную дискретную цепь Маркова (DTMC) с EPR, кумулянтами, TUR, SCGF, rate function и спектральной щелью. Вкладка **Experiment Studio** — среда для творчества: конструктор многошаговых экспериментов (multi-step pipelines), 8 шаблонов, редактор JSON, сохранение/загрузка именованных workspace в `results/lab/workspaces/`, журнал прогонов в `results/lab/experiments/`, экспорт автономного Python-скрипта, конструктор CTMC-сетей из направленных ставок или обратимых энергий с `beta`/`metropolis`, сравнение систем side-by-side. Project B модуль сохраняет модели, графики ядер, точные Loewner-сертификаты, B4i, ring sweep, QVR-редактор, реестр теорем, Lean-аудит, r=4 скан и сохранение прогонов. Для открытого вопроса добавлена рабочая панель `r4_lab`: анализ произвольных спектральных моделей `M(t)=sum exp(-lambda_k t) Sigma_k`, проверка `M(t)>=0` на плотной временной сетке, все главные `5x5` Horn-функционалы, cycle-свидетели `C_n`, structural scan 3+/4+-модовых моделей, CM log-convexity фильтр `cm_log_convexity_check`, `evaluate_spectral_values` (`/api/r4/evaluate_values`) и точная верификация B4u-сертификата `GET /api/r4/counterexample` (кнопка **Verify B4u four-port exact certificate**). Нижнепортовый SDP-скан `r=2` вынесен в `examples/project_b_low_port_sdp_search.py`: nontrivial copositive свидетели (Horn pads, cycles, maximal triangle-free, с фильтром PSD-тривиальных complete-bipartite), до 6 тестовых мер; все оптимумы положительны (`best_overall ≈ 6.63e-3`). **Proposition B4x**: два PSD-атома произвольного ранга при двух портах всегда дают CP-моментную матрицу, поэтому контрпример к B4w требует не менее трёх различных decay rates. **Proposition B4y**: если все sign-indefinite атомы имеют rates не меньше, чем все strictly positive-offdiag атомы, то K CP (доказательство через разбиение на двух-атомные пары и B4x); следовательно, контрпример к B4w обязан чередовать positive slow — negative intermediate — positive fast. **Proposition B4z**: точный рациональный двухпортовый контрпример (`M(t)=e^{-t}S0+e^{-2t}S1+e^{-3t}S2`, три rank-one атома, четыре тестовые меры; `<C_D,K>=-3627109816/59049<0`), опровергающий **Conjecture B4w**; минимальное число портов для автоматического multi-time CP moment condition равно 2. **Corollary B4u.1**: четырёхпортовый контрпример минимален — 2 атома, 2 тестовые меры и обязательный sign-indefinite атом. Полностью локальная основа: Plotly JS отдаётся из установленного Python-пакета, без внешних CDN и телеметрии. Автообновление предлагает новые релизы через GitHub Releases API или локальный JSON-manifest, показывает баннер и вкладку **Updates**, поддерживает опциональные auto-check/auto-download, проверяет SHA-256 и складывает загруженное в `results/lab/updates/downloads/` без молчаливой замены работающего пакета.

```powershell
python -m stochforge.lab desktop
python -m stochforge.lab serve --port 8765
python -m stochforge.lab update status
python -m stochforge.lab update check
python -m stochforge.lab update download
```

Интерфейс: `http://127.0.0.1:<port>` (desktop выбирает свободный порт; `serve --port 8765` — серверный режим). Код: `stochforge/lab/` (`desktop.py`, `studio.py`, `observables.py`, `platform.py`, `models.py`, `diagnostics.py`, `updater.py`, `theorems.py`, `lean.py`, `artifacts.py`, `server.py`, `web/index.html`, `data/`). API: `/api/platform/*`, `/api/observables/*`, `/api/studio/*`, `/api/update/*`. Тесты: `tests/test_project_b_lab.py`. Релизные артефакты собираются локально командой `python scripts/build_lab_release.py` (portable zip, wheel, `update_manifest.json`, `SHA256SUMS.txt`, `RELEASE_NOTES.md`).
