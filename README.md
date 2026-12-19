# sttools — лаборатория стохастической термодинамики (TUR / Mpemba)

**GitHub:** https://github.com/DaHataaa/sttools

Инструменты для численного, символьного и имитационного исследования:

- **TUR / MTUR** (thermodynamic uncertainty relation): флуктуации токов, производство
  энтропии, большие уклонения, проверка границ; многомерное TUR с матрицей ковариаций
  нескольких токов и оптимальной линейной комбинацией;
- **Mpemba effect**: аномальная релаксация, спектральные моды, сильный/слабый Mpemba,
  фазовые карты, релаксация в потенциалах (Фоккер–Планк), локальный Mpemba в спиновых
  цепочках (разреженный генератор Глаубера, N до 12–14);
- **first-passage и поглощение**: точные моменты времени первого достижения,
  вероятности поглощения, коммиттор, phase-type распределение, first-passage TUR;
- **дискретное время**: DTMC — стационарное распределение, энтропия, наклонённая
  матрица, SCGF, конечные/асимптотические моменты, rate function, дискретная TUR;
- **граница WTD** (waiting-time distribution) и TUR-граница по одному наблюдаемому
  ребру, поиск контрпримеров к гипотезе упорядочения (arXiv:2601.04039);
- **классификация** сильного Mpemba по атласу связных графов (n <= 7);
- **визуализация**: статические панели (PNG) и интерактивные HTML-графики (Plotly);
- **быстрые движки**: точная линейная алгебра, numba-параллельный Gillespie SSA,
  решёточный движок Фоккера–Планка, разреженные спиновые цепочки, перебор графов.

Версия `1.0.0`. Всё рассчитано на обычный ПК (проверено на Ryzen 5 2600, 6/12 потоков,
Windows, Python 3.13). GPU не требуется. Критичные к скорости ядра вынесены в нативную
DLL на C с инлайн-ассемблером AVX2/FMA и Win32-потоками (см. раздел «Нативный движок»).

## Структура

```
D:\Prog\Science\
  sttools\
    markov.py          CTMC: генератор, стационарное распределение, энтропия, токи
    thermodynamics.py  sigma, активность, TUR-функционал и проверки
    counting.py        наклонённый генератор, SCGF, конечные/асимптотические кумулянты,
                       rate_function (преобразование Лежандра)
    metrics.py         расстояния до равновесия + устойчивые формулы по отклонению delta
    networks.py        графы, обратимые генераторы (Metropolis/Glauber/heat-bath),
                       Гиббс, connected_graph_atlas(n) для n <= 7
    mpemba.py          спектральные моды, сильный/слабый Mpemba, времена пересечения
    search.py          случайные quench-протоколы, поиск сильного/слабого Mpemba
    simulation.py      Gillespie SSA: одиночные траектории, параллельный ансамбль,
                       первые времена достижения (numba)
    fokker.py          1D Фоккер–Планк на решётке: генератор, Гиббс, Mpemba в потенциале
    mtur.py            многомерное TUR: ковариация токов (конечное/асимптотическое время),
                       PSD-критерий, оптимальная комбинация токов, границы на sigma
    first_passage.py   точные моменты первого достижения, поглощение, коммиттор,
                       phase-type плотность, first-passage TUR
    discrete.py        DTMC: стационарное распределение, энтропия, наклонённая матрица,
                       SCGF, моменты (бинарное возведение), rate function, TUR
    wtd.py             WTD-граница по наблюдаемому ребру, TUR-граница по ребру,
                       сравнение границ, контрпример 2601.04039 и случайный поиск
    spins.py           спиновые цепочки Изинга: разреженный генератор Глаубера/Метрополиса,
                       разреженные спектральные моды, локальный Mpemba, фазовая карта
    classification.py  поиск сильного Mpemba на фиксированной сети и по атласу графов
    observation.py     частичное наблюдение: ObservationModel (детерминированные и
                       стохастические каналы), lumpability, огрублённые генераторы,
                       сжатие наблюдаемых траекторий, waiting times, occupation
    hidden.py          дискретный HMM: scaled forward, backward, forward-backward,
                       сэмплирование, батчевый forward (native C-ядро)
    benchmarks.py      эталонные генераторы: random CTMC, lumped/non-lumped hidden
                       chains, driven ring с скрытой диссипацией, random HMM
    inference.py       модельные нижние границы sigma: наблюдаемые TUR/MTUR-токи,
                       WTD для полностью наблюдаемых/сильно лумпуемых цепей,
                       evaluate_bounds, BoundResult
    estimators.py      конечные данные: TUR/MTUR plug-in оценки по ансамблю
                       траекторий, bootstrap-интервалы, извлечение токов из путей
    trajectory_inference.py  граница по необратимости наблюдаемых траекторий:
                       time reversal скрытой цепи, батчевый сэмплер HMM,
                       observed_kl_ratios, estimate_observed_kl_rate,
                       DTMC TUR-границы по наблюдаемым рёбрам
    cthmm.py           непрерывновременная observed-path KL граница: блочный
                       forward по событиям и временам ожидания, кэш eig/expm,
                       CTHMM, estimate_observed_kl_rate_ctmc
    semimarkov.py      точная observed-path KL скорость через марковское обновление
                       на ориентированных наблюдаемых рёбрах (без Монте-Карло)
    blind_model.py     каноническая 5-состояний/4-блока blind-модель: замкнутые
                       формулы pi, активности, kappa, slow-trap TUR-асимптотика,
                       точная KL-скорость, SymPy-формулы
    native.py          ctypes-обёртка нативной DLL + автоматический fallback
    visualize.py       графики matplotlib + интерактивные Plotly HTML + дашборды
  csrc\
    stfast.c           C-ядро: AVX2/FMA инлайн-asm, Win32-потоки, Gillespie, точные ядра
    stfast.h
  sttools\native\
    stfast.dll         собранная нативная библиотека (x86-64, AVX2+FMA)
  scripts\
    build_native.py    сборка DLL через zig cc (pip install ziglang)
    campaign_observed_kl.py  адаптивная многоитерационная кампания observed-KL vs TUR
    campaign_cthmm.py  адаптивная CT-кампания observed-KL vs TUR/MTUR/WTD
    campaign_ct_structured.py  вложенная CT-кампания по структурированным
                       Dirichlet-сетям W = rate_scale*(P-I) (blind-стратегия)
    analytical_blind_model.py  свипы rho/eta/b, фазовая диаграмма, точные
                       semi-Markov скорости героев, MC-кросс-проверка
    generate_lean_certificate.py  генерация рационального Lean 4 сертификата
  examples\
    demo_tur.py                 TUR: кольцевой мотор, случайные сети, конечное время
    demo_tur_visualization.py   дашборд TUR: сеть, Q(A), SCGF, rate function
    demo_mpemba.py              сильный и слабый Mpemba + график
    demo_visualization.py       дашборды, фазовая карта, Gillespie, HTML
    demo_fokker.py              Mpemba в асимметричной двойной яме (Фоккер–Планк)
    benchmark_native.py         бенчмарк native DLL против Python/numba
    mpemba_scan.py              статистика Mpemba по случайным обратимым сетям
    demo_mtur.py                MTUR: ковариация токов, PSD-проверка, лучшая комбинация
    demo_wtd_counterexample.py  WTD vs TUR: контрпример 2601.04039 и поиск новых
    demo_first_passage_discrete.py  first-passage статистика и дискретная TUR
    demo_spins.py               спиновые цепочки: моды, локальный Mpemba, N=12
    demo_classification.py      классификация сильного Mpemba по атласу графов n=4
    demo_partial_observation.py частичное наблюдение: lumping, hidden dissipation, HMM
    demo_inference.py           модельные границы и finite-data TUR-оценка
    demo_trajectory_inference.py  сильный пример observed-KL vs TUR
    demo_cthmm.py               сильный CT-пример observed-path KL vs TUR/MTUR
    benchmark_hmm.py            бенчмарк native HMM forward против Python
  results\campaign_observed_kl\  дискретная кампания + fair_audit.json (честный MTUR-baseline)
  results\campaign_cthmm\     CT-кампания 0.8.0 (280 сетей, 0 героев)
  results\campaign_ct_dirichlet\         эпоха 1: structured explore (245 сетей, 22 героя)
  results\campaign_ct_dirichlet_exploit\ эпоха 2: exploit (121 сеть, 24 героя)
  results\campaign_ct_dirichlet_blind\   эпоха 3: blind family (161 сеть, 23 героя)
  results\campaign_ct_blind_family\      эпоха 4: scaled blind family (259 сетей, 39 героев)
  results\analytical_blind_model\        свипы, сетка 96 моделей, phase_diagram.png, summary.json
  docs\RESEARCH_LOG.md        журнал исследований, решения, тайминги, ограничения
  docs\ANALYTICAL_BLIND_MODEL.md  полный вывод аналитической blind-модели
  lean\BlindCertificate.lean  рациональный Lean 4 сертификат (L1, без Mathlib)
  lean\README.md              как воспроизвести Lean-проверку
  paper\blind_cycle.md        материалы статьи: полный текст (Markdown, теоремы+доказательства)
  paper\blind_cycle.tex       материалы статьи: LaTeX-версия
  paper\one_pager.md          краткая выжимка формул/теорем/чисел
  paper\README.md             статус материалов, что готово/не готово, воспроизведение
  paper\figures\phase_diagram.png  рисунок для статьи
  tests\                        195 тестов pytest (включая проверку native vs fallback,
                                 semi-Markov vs MC/точные тождества, Lean-сертификат,
                                 независимую верификацию и hard-verification стресс-тесты)
  README.md, pyproject.toml, requirements.txt
```

## Установка

```powershell
cd D:\Prog\Science
python -m pip install -r requirements.txt
python -m pip install -e .
python -m pytest
```

`requirements.txt`: numpy, scipy, networkx, sympy, matplotlib, numba, plotly, pytest.
Numba компилирует горячие циклы в нативный код через LLVM, поэтому отдельный C-компилятор
не нужен.

## Визуализация: есть ли смысл и что именно видно

Смысл есть, и большой: в задачах релаксации и TUR глазами сразу видны вещи, которые
в числах теряются:

- **кто кого обгоняет** — две кривые расстояния `D_hot(t)`, `D_cold(t)` в log-log,
  точка пересечения `t*`; видно, сильный это Mpemba (асимптотически разные наклоны) или
  слабый (пересечение и возможное обратное пересечение);
- **как вероятности перетекают по состояниям** — `p_i(t)` для горячего и холодного
  стартов, видно, какие состояния «работают» на быстром этапе;
- **спектр и моды** — собственные значения на комплексной плоскости и амплитуды `c_k`;
  сразу понятно, какая мода подавлена (нулевой столбик у hot);
- **сеть и токи** — узлы окрашены по `pi_i`, стрелки показывают нетто-токи, так что
  видна циркуляция и источник энтропии;
- **реальные траектории** — скачки Гиллеспи по состояниям, видно перемешивание и
  редкие события;
- **фазовые карты** — `log10(t*)` и overlap медленной моды по сетке `(T_cold, T_hot)`,
  видно линии сильного Mpemba и области слабого;
- **в потенциале** — ландшафт `V(x)` и эволюция плотности `p(x,t)` в двойной яме;
- **флуктуации тока** — SCGF `lambda(chi)` и rate function `I(j)`.

### Что генерируют примеры (`examples\figures\`)

- `mpemba_dashboard_strong.png` — 6 панелей сильного Mpemba: релаксация KL/L1,
  вероятности, спектр, коэффициенты мод, сеть, другие метрики.
- `mpemba_dashboard_weak.png` — то же для слабого Mpemba.
- `mpemba_phase_map.png` — две тепловые карты по `(T_cold, T_hot)`.
- `mpemba_interactive.html` — интерактивный Plotly-график (лог-шкала, наведение,
  зум): расстояния и вероятности.
- `gillespie_trajectories.png` / `gillespie_interactive.html` — траектории SSA.
- `tur_dashboard.png` — сеть с токами, `Q(A)` с границей 2, SCGF и rate function.
- `fokker_dashboard.png` — потенциал, релаксация KL, снимки плотности.
- `fokker_interactive.html` — интерактивная релаксация в потенциале.
- `mtur_covariance.png` — эллипсы ковариации двух токов и MTUR-оценка.
- `wtd_counterexample.png` — плотности времени ожидания `psi_++`, `psi_--`.
- `first_passage_curves.png` — плотность, CDF и выживание времени первого достижения.
- `local_mpemba_spins.png` — локальная релаксация намагниченности в спиновой цепочке.

### API визуализации

```python
from sttools import (
    dashboard_mpemba, dashboard_fokker, plot_relaxation, plot_probabilities,
    plot_spectrum, plot_mode_coefficients, plot_network, plot_trajectories,
    plot_density_snapshots, plot_mpemba_phase, plot_large_deviations,
    interactive_relaxation_html, interactive_trajectories_html,
    plot_current_covariance, plot_first_passage_curves, plot_local_mpemba,
    plot_wtd_curves,
)

fig, axes = dashboard_mpemba(ex, save="figures/strong.png")
fig, axes, data = plot_mpemba_phase(edges, energies, kind="glauber", grid_size=18)
interactive_relaxation_html(ex, path="figures/interactive.html")
```

Все статические функции возвращают `(fig, ax)` (или `(fig, axes)`), принимают `ax=`
для встраивания и `save=` для сохранения. `ex` — словарь с полями `W`, `p_hot`,
`p_cold` (и, опционально, `result`), т.е. подходит вывод `find_*_mpemba_example` и
`analyze_fokker_mpemba`.

## Быстрый старт: TUR

```python
import numpy as np
from sttools import (
    entropy_production_rate, current_increments, long_time_cumulants,
    finite_time_current_moments, check_tur, rate_function, scgf,
)

A, n = 2.0, 3
kp, km = np.exp(A / (2 * n)), np.exp(-A / (2 * n))
W = np.zeros((n, n))
for i in range(n):
    j = (i + 1) % n
    W[i, j] += kp
    W[j, i] += km
np.fill_diagonal(W, -W.sum(axis=1))

sigma = entropy_production_rate(W)
d = current_increments(n, 0, 1)
lt = long_time_cumulants(W, d)
print(check_tur(sigma, lt["mean_rate"], lt["variance_rate"]))  # ratio >= 2
ft = finite_time_current_moments(W, d, t=10.0)
I = rate_function(W, d, [lt["mean_rate"] - 0.1, lt["mean_rate"], lt["mean_rate"] + 0.1])
```

Конвенции: `W[i, j]` — ставка прыжка `i -> j`, строки `W` суммируются в ноль;
вероятности — строки, `p(t) = p(0) @ expm(W t)`; `k_B = 1`, `beta = 1/T`.
`Z(chi) = p0 @ exp(W(chi) t) @ 1`, `W(chi)_ij = W_ij exp(chi d_ij)` (вне диагонали);
`<J_t> = Z'(0)`, `Var(J_t) = Z''(0) - Z'(0)^2`. Стандартная TUR:
`sigma * Var(J)/<J>^2 >= 2`.

## Быстрый старт: Mpemba

```python
from sttools import find_strong_mpemba_example, analyze_mpemba
from sttools import reversible_generator, equilibrium_distribution, distances_from_modes
from sttools import spectral_modes

ex = find_strong_mpemba_example()          # n=5, хорошо разделённые моды
r = ex["result"]
print(r.summary())
print(r.coefficients_hot, r.coefficients_cold)

W = reversible_generator(edges, energies, beta=1.0, kind="glauber")
p_hot = equilibrium_distribution(energies, T_hot)
p_cold = equilibrium_distribution(energies, T_cold)
r = analyze_mpemba(W, p_hot, p_cold, metric="kl")
modes = spectral_modes(W)
D_hot_t = distances_from_modes(modes, p_hot, t=10.0, metric="kl")
```

Что считается:
- `p_hot` — старт, который в выбранной метрике дальше от равновесия, чем `p_cold`;
- `crossing_time` — первое `t > 0`, где расстояния сравниваются;
- `strong_relaxation` — коэффициент самой медленной неравновесной моды у горячего
  старта равен нулю (в пределах `tol`), у холодного — нет;
- `strong_mpemba = initial_ordered and strong_relaxation and has_mpemba`;
- `suppressed_modes_*` — сколько подряд медленных мод подавлено;
  `leading_mode_*` — первая мода с ненулевым коэффициентом.

### Важное численное улучшение

Расстояния до равновесия при релаксации падают экспоненциально. При `D ~ 1e-16`
обычное вычисление `p(t)` в double теряет точность: `p_i(t)` округляется до `pi_i`,
и пересечение ловится в шуме. Поэтому в `metrics.py` добавлены устойчивые формулы
по вектору отклонения `delta = p - pi`:

- KL: `D = sum_i pi_i * phi(delta_i/pi_i)`, `phi(x) = (1+x)ln(1+x) - x`,
  для малых `|x|` используется ряд Тейлора (нет вычитания близких чисел);
- L1, L2, chi2, max — напрямую по `delta`;
- Хеллингер — через `expm1(0.5 * log1p(x))`.

`distances_from_modes` считает `delta(t) = sum_{k>=1} c_k v_k exp(lambda_k t)` без
прибавления `pi`, поэтому корректно работает вплоть до `D ~ 1e-180`. Для сильного
Mpemba с почти вырожденными медленными модами пересечение может находиться при
`D ~ 1e-11...1e-180` — это математически настоящее пересечение, просто
экспериментально недостижимое; `find_strong_mpemba_example(min_gap_ratio=5.0)`
отбирает примеры с хорошо разделёнными модами и умеренным `t*`.

## Новое в 0.4.0: расширенные движки и инструменты

### Многомерное TUR (`sttools/mtur.py`)

Для вектора токов `J = (J_1, ..., J_k)` со средними `j` и ковариационной матрицей `C`
MTUR эквивалентно матричному неравенству `C - (2/sigma) * j j^T >= 0` или, при
обратимой `C`, `sigma * j^T C^{-1} j >= 2`. Наиболее точная нижняя граница по всем
линейным комбинациям: `sigma >= 2 * j^T C^{-1} j` (аналитическое решение SDP-задачи
по ковариационным матрицам).

```python
import numpy as np
from sttools import (
    current_increments, entropy_production_rate,
    long_time_current_covariance, finite_time_current_covariance,
    check_mtur, best_current_combination, mtur_sigma_bound,
)

currents = [current_increments(n, 0, 1), current_increments(n, 1, 2)]
lt = long_time_current_covariance(W, currents)       # mean_rate, covariance_rate
ft = finite_time_current_covariance(W, currents, t=10.0, p0=p0)
sigma = entropy_production_rate(W)
res = check_mtur(sigma, lt["mean_rate"], lt["covariance_rate"])
print(res["ratio"], res["satisfied"], res["sigma_bound"], res["matrix_psd"])
best = best_current_combination(lt["mean_rate"], lt["covariance_rate"])
```

- `long_time_current_covariance` — теория возмущений 2-го порядка для нескольких
  считающих полей (точная асимптотика `Cov(J_a, J_b)/t`).
- `finite_time_current_covariance` — точные конечные моменты через многопараметрическую
  униформизацию (`O(K n^2 k^2)`).
- `check_mtur` возвращает `ratio = sigma / (j^T C^+ j)`, `sigma_bound`, минимальное
  собственное значение `M = C - (2/sigma) j j^T`, `matrix_psd`, `satisfied` и
  `per_current_ratio` для каждого отдельного тока.
- `best_current_combination` — веса `w* ∝ C^+ j`, оптимум точности и граница `sigma`.

### First-passage, поглощение и дискретное время (`first_passage.py`, `discrete.py`)

```python
from sttools import (
    first_passage_stats, mean_first_passage_times, first_passage_variance,
    absorption_probabilities, committor, first_passage_distribution,
    check_first_passage_tur, mean_return_time,
    dtmc_stationary, dtmc_entropy_production, dtmc_long_time_cumulants,
    dtmc_finite_time_moments, dtmc_scgf, dtmc_rate_function, dtmc_check_tur,
)
```

Точные first-passage величины считаются по переходному подгенератору `Q = W[U, U]`:

- `first_passage_moments(W, target, order)` — сырые моменты `E[tau^k]` для всех стартов
  (`Q m_k = -k m_{k-1}`), `first_passage_stats` — среднее, дисперсия, CV;
- `absorption_probabilities(W, target)` — вероятности поглощения в каждое целевое
  состояние (`Q h = -R`), `committor(W, A, B)` — вероятность попасть в A раньше B;
- `first_passage_distribution(W, target, x0, times)` — phase-type pdf/CDF/выживание;
- `check_first_passage_tur(sigma, mean, var)` — граница Гингрича–Хоровица для времени
  достижения большого порога тока: `sigma * Var(T) / <T> >= 2`;
- `mean_return_time(W, i)` — среднее время возврата `1/(pi_i q_i)`.

Дискретные цепи (`P[i, j] = Prob(i -> j)`):

- `dtmc_stationary`, `dtmc_entropy_production` (энтропия на шаг);
- `dtmc_tilted_matrix`, `dtmc_scgf` (лог доминантного собственного значения `P(chi)`),
  `dtmc_long_time_cumulants`, `dtmc_finite_time_moments` (точные моменты за `n` шагов
  бинарным возведением полиномиальных матриц, `O(n^3 log n_steps)`),
  `dtmc_rate_function`;
- `dtmc_check_tur`: корректная дискретная TUR получается вложением в CTMC с
  генератором `W = P - I`: `sigma * (Var_rate + j^2) / j^2 >= 2`
  (наивное `sigma * Var_rate / j^2` может быть чуть меньше 2 — оно возвращается как
  `naive_ratio` для диагностики). Для случайного блуждания по кольцу с `p=0.6, q=0.4`
  новая граница даёт `2.027 >= 2`, а наивная — `1.946 < 2`.

### WTD-граница и контрпримеры (`wtd.py`)

```python
from sttools import entropy_bounds, wtd_bound, link_tur_bound
from sttools.wtd import counterexample_2601_04039, search_wtd_tur_counterexample

ex = counterexample_2601_04039()
eb = entropy_bounds(ex["W"], ex["link"])
# sigma_exact=40.9908, sigma_TUR=12.3527, sigma_WTD=12.2041 (sigma_l=11.9478, sigma_t=0.2563)
found = search_wtd_tur_counterexample(seed=3, max_trials=1500)
```

`wtd_bound(W, link)` реализует формулу ван дер Меера–Эртеля–Зайферта / Харунари и др.:
плотности времени ожидания `psi_++`, `psi_--` через собственное разложение генератора
выживания `S` (удалены наблюдаемые переходы, диагональ сохранена), KL-интегралы
трапециями на сетке до `tail_factor / alpha`. Воспроизводит значения из
arXiv:2601.04039 с точностью до 1e-6: для явного четырёхсостоятельного контрпримера
`sigma_WTD = 12.2040771 < sigma_TUR = 12.3527084 < sigma_exact = 40.9908376`.
`entropy_bounds` возвращает все три величины и флаг `wtd_tighter_than_tur`.
`search_wtd_tur_counterexample` сэмплирует логнормальные матрицы скоростей и находит
новые контрпримеры (seed=3, trial 1045: `sigma_WTD=0.66581 < sigma_TUR=0.67543`).

### Спиновые цепочки и локальный Mpemba (`spins.py`)

Разреженный генератор Глаубера/Метрополиса для цепочки Изинга `2**N` состояний
(`O(N 2^N)` ненулевых элементов), детальный баланс с распределением Гиббса,
симметризация `S = D^{1/2} W D^{-1/2}` и ведущие собственные пары через `eigsh`
(для `2**N <= 1024` — полный dense-спектр). Для `N = 12` (4096 состояний) построение
и 6 медленных мод занимают ~0.06 с.

```python
from sttools import analyze_local_mpemba, ising_generator, sparse_spectral_modes

r = analyze_local_mpemba(4, T_bath=1.0, T_hot=3.505, T_cold=1.425,
                         J=-1.0, h=0.2, observable="magnetization",
                         k_modes=12, tol=1e-9)
print(r["has_mpemba"], r["crossing_time"], r["strong_mpemba"])
phase = local_mpemba_phase(4, 1.0, [1.3, 1.8, 2.5], [1.05, 1.2], J=-1.0, h=0.2)
```

Найден и проверен локальный Mpemba в антиферромагнитной цепочке (`J = -1, h = 0.2`,
`T_bath = 1`): при `N = 4`, `T_hot = 3.505`, `T_cold = 1.425` пересечение
`|<m>(t) - <m>_eq|` происходит при `t* ≈ 0.0818` (подтверждено прямым
`expm_multiply`), аналогичные пересечения есть для `N = 6` (`t* ≈ 0.0221`), а для
`N = 8, 10` — слабый Mpemba при `T_hot = 1.6 / 2.0`, `T_cold = 1.4`, `h = 0.1`
(`t* ≈ 5.20 / 6.73`). Временные кривые для `2**N <= 1024` строятся по полному
спектру, для больших `N` — по `k_modes` медленным модам.

### Классификация сильного Mpemba (`classification.py`)

- `find_strong_mpemba_for_network(edges, energies, kind, ...)` — поиск корня
  коэффициента медленной моды по `beta_hot` (`brentq`) для фиксированной сети;
- `classify_graph_atlas(n, n_energy_samples, seed, ...)` — скан всех связных графов
  из `connected_graph_atlas(n)` со случайными энергиями; возвращает число попаданий
  по графам и найденные примеры. Для `n = 4` с seed=0 (8 выборок энергий на граф)
  находится пример на графе #1 (`metropolis`, `t* ≈ 4.0`).

### Новые графики

`plot_current_covariance` (эллипсы 1σ/2σ ковариации токов + MTUR Q),
`plot_first_passage_curves` (pdf/CDF/выживание), `plot_local_mpemba` (log-log
релаксация локальной наблюдаемой), `plot_wtd_curves` (`psi_++`, `psi_--`).

---

## Материалы статьи (`paper/`)

Подготовлен черновик статьи «Токовая слепота и траекторная видимость
диссипации в скрытой марковской динамике: точная semi-Markov формула и
минимальная модель» (v0.1, материалы; не официальная подача):

- `paper/blind_cycle.md` — полный текст на русском: аннотация, введение,
  каноническая модель, **Теорема 1** (точная semi-Markov формула `R_obs`),
  **Теорема 2** (`R_obs/sigma -> kappa` при `rho -> 0`, `a > 0`),
  **Предложение 2.1** (вырожденный случай `a=0`), механизм медленной ловушки,
  точные значения героев, Lean L1, ограничения, приложения с доказательствами,
  литература.
- `paper/blind_cycle.tex` — та же статья в LaTeX (стандартные пакеты; локально
  не компилировалась, т.к. TeX в окружении не установлен).
- `paper/one_pager.md` — короткая выжимка формул, теорем и чисел.
- `paper/README.md` — статус материалов: что доказано, что является
  механизмом/эвристикой, что осталось (классификация кампании, шумные каналы,
  Lean L2, предрегистрированная валидация).
- `paper/figures/phase_diagram.png` — рисунок фазовой диаграммы.

Ключевые числа статьи совпадают с `results/analytical_blind_model/summary.json`
и Lean-сертификатом: точные `R_obs/sigma` героев **97.572%** и **99.882%**;
Lean L1 проверяет `1000 * bound < 9 * netFlux`, то есть `bound/sigma < 1/1000`
(фактически `1.18e-4`).

---

## Новое в 1.0.0: аналитическая модель blind-класса, точная observed-KL скорость и Lean-сертификат

Главный сдвиг версии: от эмпирического поиска героев к **минимальной
аналитической теории** «токи слепы — траектория видит». Добавлены
`sttools/blind_model.py`, `sttools/semimarkov.py`, скрипт
`scripts/analytical_blind_model.py`, вывод `docs/ANALYTICAL_BLIND_MODEL.md`,
рациональный Lean 4 сертификат `lean/BlindCertificate.lean` и 24 новых теста
(всего **195 passed**).

### Каноническая blind-модель (`blind_model.py`)

5 скрытых состояний, 4 наблюдаемых блока `mapping = [1,0,2,3,3]`:
`A={1}`, `B={0}`, `C={2}` (медленная ловушка), `D={3,4}` (слитая пара).
Прямые интенсивности: `0->1: k`, `1->4: a`, `1->3: b`, `3->4: c`, `4->0: d`,
`1->2: e`, `2->0: g`; обратные рёбра имеют интенсивность `rho * forward`,
общий масштаб `scale`. Скрытый переход `3->4` происходит внутри блока D и
невидим, но время ожидания и память в D необратимы.

В однонаправленном пределе `rho -> 0` выведены замкнутые формулы:

```
Den = c d g (a+b+e) + c d g k + c d e k + b d g k + c g k (a+b)
pi0 = c d g (a+b+e)/Den,  pi1 = c d g k/Den,  pi2 = c d e k/Den,
pi3 = b d g k/Den,        pi4 = c g k (a+b)/Den
A_hidden = c d g k (3a + 4b + 3e)/Den
A_obs    = 3 c d g k (a + b + e)/Den
kappa    = A_obs/A_hidden = 3(a+b+e)/(3a+4b+3e)  in [3/4, 1].
```

Точная энтропия при конечном `rho`: `sigma = ln(1/rho) * F_net`, где
`F_net = sum_forward J_ij` — рациональная функция параметров. Для `a > 0`
обратная плотность наблюдаемого пути с `K` прыжками имеет порядок `rho^K`,
поэтому `R_obs = A_obs ln(1/rho) + O(1)` и

```
R_obs / sigma = kappa + O(1/ln(1/rho)),   rho -> 0.
```

При `a = 0` прямой ветви нет, вынужденный внутренний переход становится
виден обратному правдоподобию, и предел равен `1` (особый случай отражён в
`kl_ratio_limit()`).

### Точная observed-KL скорость без Монте-Карло (`semimarkov.py`)

Для разбиений, где у нетривиального блока только одноэлементные соседи
(каноническая модель и оба героя), наблюдаемый процесс — марковский процесс
обновления на ориентированных рёбрах `e=(a,b)`. Для текущего блока `b`
плотность времени ожидания и следующего состояния:

```
psi_{(a,b),(b,c)}(t) = v_{a->b} exp(Q_b t) r_{b->c}
P[(a,b),(b,c)] = v_{a->b} (-Q_b)^{-1} r_{b->c}
psi^R_{(a,b),(b,c)}(t) = (rho_{(c,b)}/rho_{(b,a)}) psi_{(c,b),(b,a)}(t)
R_obs = (1/m) sum rho_e ∫ psi_{e,f}(t) ln(psi_{e,f}(t)/psi^R_{e,f}(t)) dt.
```

Это детерминированный интеграл (аналитика для одноэлементных блоков,
`quad` для фазового типа D), а не Монте-Карло. Свойства: `R_obs <= sigma`
(data processing); при полном наблюдении `R_obs = sigma` точно (случайные
CTMC до `n=7`, ошибка `<1e-12`); на канонической модели `R_obs/sigma =
0.971600` при `kappa = 0.967748`.

**Точные значения для героев 0.9.0 (без статистики):**

| Герой | `sigma` | старый MTUR / sigma | точная `R_obs` | точная `R_obs / sigma` | MC LCB 0.9.0 |
|---|---|---|---|---|---|
| `seed=352406173` | 4.303730 | 0.00639% | 4.199245 | **97.572%** | 83.6–94.2% |
| `seed=1356991480` | 26.596794 | 3.955% | 26.565391 | **99.882%** | 97.3–98.6% |

То есть главный герой на самом деле восстанавливает **97.57% sigma**;
прежняя LCB 83.6% была консервативной конечной статистикой.

### Токовая слепота: аналитика медленной ловушки

При `e,g -> 0` активная подсистема быстро перемешивается; условная
вероятность A в активном периоде `p_A = 1/W_active`,
`W_active = (a+b)/k + 1 + b/c + (a+b)/d`. Телеграфный шум ловушки даёт для
одиночного активного тока

```
B_link ~ g + g^2 W_active / e;   при e=g=eta: B_link ~ eta (1+W_active) = 4.1 eta.
```

MTUR по всем наблюдаемым рёбрам больше, но также `~8.18 eta`; при этом
`sigma -> const(rho)` и `R_obs/sigma -> kappa`. Проверка: при `eta=1e-3`
точный `B_link=0.00082015` против формулы `0.00082000` (ошибка `1.8e-4`);
при `eta=2e-5` `old MTUR/sigma=2.35e-5`, `old best-link/sigma=1.18e-5`,
`R_obs/sigma=0.9716`. Slopes log-log по малым `eta`: `0.9998` (MTUR) и
`1.0000` (link), prefactors `8.1796` и `4.1014` против предсказанных `4.1`
для одиночной границы.

### Lean 4 сертификат L1 (без Mathlib)

`lean/BlindCertificate.lean` (генерируется `scripts/generate_lean_certificate.py`)
для рационального экземпляра `k=1, a=9/10, b=1/10, c=d=1, e=g=1/5000,
rho=1/10000` проверяет в Lean 4.37.1 (`native_decide`, только ядро `Init`):
аксиомы генератора, точное рациональное `pi` (`pi W=0`, сумма 1), активности и
`kappa`, уравнение Пуассона для одиночного тока, точную формулу дисперсии и
TUR-границы, а также `1000 * bound < 9 * netFlux` (так как
`sigma=ln(10000)*netFlux` и `ln(10000)>9`, это даёт `bound/sigma < 1/1000`;
фактически `1.18e-4`). Компиляция занимает ~1.2 с; тест
`tests/test_lean_certificate.py` запускает Lean, если toolchain доступен.
Lean L1 сертифицирует рациональные структурные/TUR факты, но не логарифмы,
экспоненты и интеграл `R_obs` — это уровень L2 (Mathlib + интервалы).

### Численные свипы, фазовая диаграмма, проверка

`python scripts/analytical_blind_model.py` (≈**3.2 с**): 9 значений `rho`,
10 значений `eta`, 12 значений `b`, сетка 96 моделей `(b, eta)`,
`results/analytical_blind_model/phase_diagram.png` и `summary.json`.
- `rho`-свип: fit `R/sigma = kappa + C/ln(1/rho)`: intercept `0.967782`
  (при `kappa=0.967748`), slope `0.03511`, `R^2=0.999962`; при `rho=1e-6`
  отношение `0.970318`.
- `eta`-свип: старое MTUR-отношение падает до `2.35e-5` при `eta=2e-5`,
  точное `R_obs/sigma` остаётся `0.9716`.
- `b`-свип при `rho=1e-8`: для `a>0` `R_obs/sigma` идёт к `kappa`; при
  `b=0` ровно `1.0`; особый случай `a=0,b=1`: `R_obs/sigma = 1.000000`
  (при `kappa=0.75`), что подтверждает вырожденный предел.
- Сетка 96 моделей: `old MTUR/sigma` от `1.16e-5` до `3.42e-2`, точное
  `R_obs/sigma` от `0.858` до `1.0`.
- MC-кросс-проверка semi-Markov: `(a=.8,b=.2,e=.05,g=.05,rho=.05)`:
  exact `2.141915`, MC (300 путей, T=40) `2.180866 ± 0.0517`, `z=0.75`.

### Честная оценка: что это меняет

**Сильные стороны:**
- Это уже **теоретический результат**: явный механизм, замкнутые формулы и
  точная детерминированная observed-KL скорость; герои 0.9.0 объяснены как
  деформации канонической модели.
- Снята главная претензия к 0.9.0: 83.6% были MC LCB; точная скорость —
  **97.57% sigma** для главного героя и **99.88%** для второго.
- Lean L1 даёт проверяемый рациональный сертификат blindness-неравенства и
  стационарности; semi-Markov формула проверена на полном наблюдении,
  data-processing и Монте-Карло.
- Воспроизводимость: один скрипт (~3.2 с) пересчитывает все свипы, фигуру и
  точные значения героев; Lean-сертификат компилируется за ~1.2 с.

**Ограничения / что ещё не сделано:**
- Каноническая модель — минимальный механизм, а не доказательство, что все
  DIRICHLET-герои сводятся к ней; точные semi-Markov скорости для всей
  кампании и классификация семейств — следующий шаг.
- Только детерминированные наблюдения; шумные каналы не включены.
- Lean L1 не покрывает `ln/exp` и интеграл `R_obs`; для полного формального
  сертификата нужен L2 с Mathlib/интервальной арифметикой.
- Сходимость `R_obs/sigma -> kappa` логарифмически медленная при `a << b`,
  а при `a=0` предел сингулярно меняется на 1 — важно для интерпретации
  «detour-доминирующих» сетей.
- Отбор героев в 0.9.0 остаётся адаптивным; теперь для фиксированной сети
  число точное, но внешняя предрегистрированная валидация семейства всё ещё
  нужна.

### Время работы этой сессии

Старт `2026-12-19T22:00:18+03:00`, финиш локальной части (теория, код,
свипы, Lean-сертификат, 195 тестов, документация) `2026-12-19T22:17:02+03:00`;
**всего 16 мин 44 с** (1004 с). Машинное время: `analytical_blind_model.py`
3.2 с (включая 1.1 с MC-проверки), Lean-компиляция 1.2 с, полный pytest
23.8 с; остальное — вывод формул, реализация semi-Markov/Lean-генератора,
отладка и документация. Детали — `results/analytical_blind_model/summary.json`
и `docs/RESEARCH_LOG.md`.

---

## Новое в 0.9.0: вложенная мета-кампания — честный baseline и слепые CT-герои

### Аудит методики (эпоха 0)

Старая дискретная кампания 0.7.0 сравнивала observed-KL с лучшей **одиночной** TUR-границей.
Честный baseline для DTMC — MTUR по всем наблюдаемым рёбрам через вложение `W_emb = P - I`.
Пересчёт 1425 валидных записей (`results/campaign_observed_kl/fair_audit.json`):
- «героев» по одиночной TUR было 24, по честному MTUR осталось **17**;
- лучший fair-герой `seed=935287146` (DTMC 5→4 skewed, α=0.189): `σ=1.9733`,
  `old_MTUR=0.0865` (**4.4% σ**), observed-KL LCB `0.567 σ`, gain 0.523.
Вывод: дискретные герои в основном выживают, но baseline нужно везде делать честным.

### Стратегия: структурированные разреженные CTMC вместо плотных случайных

Плотные lognormal-CTMC (0.8.0) дали 0 героев из 280: наблюдаемые токи слишком сильные.
Новая стратегия: `W = rate_scale * (P - I)`, где `P` — случайная стохастическая матрица
с `Dirichlet(alpha)`-строками (малые `alpha` → разреженная/почти детерминированная
скрытая динамика с сильной памятью), детерминированное разбиение (skewed/contiguous/random),
fitness поощряет и gain, и blind-режим (`old_ratio < 0.05`). Вложенный цикл:
audit → explore → exploit → narrow blind family → scaled blind family.

| Эпоха | Стратегия | Сетей | Время скрин.+вал. | Героев | Лучший валидированный результат |
|---|---|---|---|---|---|
| 1 | explore α=0.04..0.7, nh 4..6, no 3–4, 100 путей, T=12 | 245 | 31.25 + 5.47 с | 22 | `0.043 → 0.898 σ` (seed 1606531773, gain 0.854) |
| 2 | exploit родителей, α=0.03..0.5, 150 путей, T=20 | 121 | 23.16 + 4.44 с | 24 | **`0.000064 σ → 0.836 σ`** (seed 352406173); `0.0396 → 0.973` (seed 1356991480) |
| 3 | narrow blind α=0.02..0.15, 150 путей, T=25 | 161 | 34.54 + 7.36 с | 23 | `0.0029 → 0.772 σ`; `0.0297 → 0.887 σ` |
| 4 | scaled blind α=0.015..0.12, nh 5..7, no=4 | 259 | 58.09 + 9.49 с | 39 | `0.0010 → 0.845 σ`; `0.0185 → 0.851 σ` |

Скорость структурированных CT-кампаний: **4.5–7.8 сети/с**, ~120–270 мс на сеть
(скрининг 100–150 путей, `T=12–25`), валидация финалиста ~0.9–1.2 с
(400 путей, `T=50`). 1425 DTMC-записей fair-audit пересчитаны за 2.4 с.

### Главный результат: слепой CT-герой

Сеть `seed=352406173` (hidden 5 состояний, observed 4, α=0.04405, rate_scale=0.391,
mapping `[3,0,2,1,1]` — объединены два скрытых состояния):
- `σ_exact = 4.30373`;
- старые границы: TUR по лучшему ребру `0.000165`, **MTUR `0.000275` = 0.0064% σ**;
- observed-KL нижняя граница (99% LCB): **`3.596` = 83.6% σ** (screen/validation 400 путей, T=40);
- независимая проверка (800 путей, `T=80`, 400 bootstrap, 3 fresh seed):
  оценка `0.94–1.006 σ`, 99% LCB **`0.875–0.942 σ`**, CI сверху `1.015–1.07 σ`
  (конечная статистика Монте-Карло; LCB везде ≤ σ).

Второй сильный пример `seed=1356991480` (5→4 skewed, α=.0785, rate_scale=.58):
`σ=26.5968`, old MTUR `1.0519` (3.96%), observed-KL LCB `25.8915` (**97.3% σ**),
gain 0.934; независимо (800 путей, T=80): оценка `0.992–1.000 σ`, LCB **0.978–0.986 σ**.

### Честная оценка: прорыв или нет

**Что это даёт:**
- Найден класс скрытых CTMC, где все токовые границы (TUR/MTUR) практически слепы
  (`<0.01% σ`), а граница по полной необратимости наблюдаемых путей с временами
  ожидания восстанавливает **84–97% σ**. Это сильный кандидат на прорывной результат
  и на отдельную статью.
- Механизм: объединение пары скрытых состояний в один наблюдаемый блок в разреженной
  почти детерминированной скрытой динамике создаёт скрытую память/необратимость в
  последовательности и временах ожидания, тогда как наблюдаемые токи между блоками
  сокращаются/становятся шумовыми.
- Fair-baseline аудит не убивает дискретные герои: 17 из 24 выживают с MTUR.

**Ограничения / почему это ещё не полный прорыв:**
- Граница статистическая (Монте-Карло + bootstrap LCB), а не детерминированный
  сертификат; нужна независимая теория/интервальные оценки.
- Новая математическая граница/неравенство сверх data processing не выведена;
  результат — метод + эмпирическое открытие класса сетей.
- Только детерминированное наблюдение; шумные каналы не проверены.
- Адаптивный отбор + конечная статистика дают selection bias: screen `kl_ratio`
  систематически выше fresh-validation (например, 0.99 → 0.894); нужна внешняя
  предрегистрированная валидация на новых семействах.
- Baseline — TUR/MTUR по наблюдаемым токенам; WTD и другие оценки не применимы к
  нелумпуемым сетям, но для честности нужны и они там, где возможны.

### Глобальные выводы и задел на будущее

1. **Стратегия важнее числа итераций.** Плотные случайные CTMC: 280 сетей, 0 героев.
   Структурированные Dirichlet-сети: 786 сетей, 108 героев (22+24+23+39) и blind-герой
   с old bound < 0.01% σ. Смена параметризации пространства дала качественный скачок.
2. **Вложенная итеративность работает:** audit → explore → exploit → narrow → scale;
   плато лучшего fitness служило сигналом к сужению/смене стратегии, а не к остановке.
3. **Новый класс наблюдаемости.** «Слепая по токам, но видимая по траектории»
   диссипация реализуется при слиянии пары скрытых состояний в разреженном драйвовом
   цикле. Это главный объект для будущей теории: аналитически охарактеризовать
   минимальную модель, вывести строгую границу и условия равенства.
4. **Следующие шаги:** (а) аналитическая/интервальная сертификация и semi-Markov/WTD
   теория для blind-класса; (б) шумные/стохастические наблюдения; (в) native-ускорение
   CT block forward; (г) предрегистрированная проверка на новых семействах и больших
   `n_hidden`; (д) только после этого — заявка на статью/препринт.

**Время работы этой сессии:** старт `2026-12-19T13:50:51+03:00`, финиш
`2026-12-19T13:58:21+03:00`; **всего прошло 7 мин 30.6 с** (450.6 с), включая
написание/отладку скриптов, 4 эпохи кампании, fair-audit, высокоточные валидации,
тесты и документацию. Суммарное машинное время кампаний и валидаций — около
3.5 мин (≈210 с); остальное — разработка, анализ и упаковка. Детали по эпохам —
`results/*/summary.json` и `docs/RESEARCH_LOG.md`.

## Новое в 0.8.0: непрерывновременная observed-path KL граница и CT-кампания

### `cthmm.py` — точное правдоподобие наблюдаемых CT-путей с временами ожидания

Для скрытой CTMC `W`, стационарного `pi` и детерминированного разбиения
`mapping: microstate -> observed state` сжатый наблюдаемый путь задаётся
состояниями `s_0..s_K` и длительностями `d_0..d_K` (последний интервал цензурирован).
Плотность вероятности пути считается блочным forward-алгоритмом:

```
v = pi в блоке s_0 (нормирован); loglik = log sum(v)
для k=0..K-1:
    v <- v exp(W[s_k,s_k] d_k)
    w <- v W[s_k,s_{k+1}];  m = sum(w); loglik += log(m); v = w/m
v <- v exp(W[s_K,s_K] d_K); loglik += log sum(v)
```

Обращённый генератор `W^R[i,j] = pi[j] W[j,i] / pi[i]`. Отношение
`R = log P_fwd(path) - log P_rev(path)`; по data processing inequality
`E[R]/T <= sigma_CTMC(W)`. Эволюция блоков использует кэш собственных разложений
`W_aa` с fallback на `scipy.linalg.expm` для плохо обусловленных/дефектных блоков.

- `CTHMM` — кэшированный класс для фиксированной сети (`loglik`, `log_ratio`, `loglik_compressed`, `log_ratio_compressed`);
- `time_reversed_generator`, `cthmm_path_loglik`, `cthmm_log_ratio`;
- `estimate_observed_kl_rate_ctmc(W, mapping, n_paths, t_max, seed, confidence, n_boot)` —
  Монте-Карло оценка с bootstrap-нижней границей (симуляция стационарных путей через `simulate_observation`).

### Результаты CT-кампании

Запуск: `results/campaign_cthmm/run.log`, команда:

```powershell
python scripts\campaign_cthmm.py --iterations 14 --batch 20 --seed 20261220 `
  --n-paths 50 --t-max 10 --n-boot 80 --out results\campaign_cthmm `
  --n-paths-val 150 --t-max-val 20 --n-boot-val 250 --n-finalists 6
```

- 14 итераций, **280** валидных скрытых CTMC (только `n_hidden > n_obs`), **84.8 с** скрининг + **13.0 с** валидация, **3.3 сети/с**, **~300 мс на сеть** в скрининге; валидация финалиста ~2.2 с.
- Все 280 скрининговых оценок валидны (`lcb <= sigma_hidden`), все финалисты прошли fresh-seed валидацию (99% LCB).
- Лучшие валидированные результаты:

| seed / сеть | σ_hidden | old bound (TUR/MTUR) | old_ratio | observed-KL LCB | kl_ratio | gain |
|---|---|---|---|---|---|---|
| `1614293513`, CTMC 5→4 random, σ_log=1.316 | 12.9472 | 3.2011 | 0.247 | 12.0695 | **0.932** | **0.685** |
| `1485154494`, CTMC 5→4 contiguous, σ_log=1.54 | 3.5007 | 1.2170 | 0.348 | 2.9071 | 0.830 | 0.483 |
| `2117533210`, CTMC 5→4 contiguous, σ_log=1.56 | 2.7826 | 0.8507 | 0.306 | 2.2879 | 0.822 | 0.516 |
| `1392411114`, CTMC 5→4 random, σ_log=1.08 | 7.6344 | 2.4236 | 0.317 | 6.7165 | 0.880 | 0.562 |
| `41264163`, CTMC 6→4 contiguous, σ_log=1.66 | 14.0875 | 4.1004 | 0.291 | 11.1383 | 0.791 | 0.500 |

- Медианы по всем 280 сетям: `old_ratio=0.193`, `kl_ratio=0.246`, `gain=0.028`.
  По `n_obs`: `n_obs=4` — медиана `old=0.308`, `kl=0.439`, max gain 0.707;
  `n_obs=3` — `old=0.067`, `kl=0.119`, max gain 0.442; `n_obs=2` — оба ≈0
  (наблюдаемый двухсостоятельный процесс слишком беден).
- Лучший пример: `old MTUR = 24.7% sigma`, observed-KL LCB `= 93.2% sigma`
  (на fresh seed; демо `examples/demo_cthmm.py` даёт 94.8% при `T=20`, 150 путей).
- Кривая лучшего fitness: `0.244, 0.385, 0.385, 0.442, 0.442, 0.442, 0.552, 0.599,
  0.599, 0.599, 0.707, 0.707, 0.707, 0.707` — выход на плато к 11-й итерации;
  для CT-кампании разумно **12–14 итераций** (в отличие от 10–12 для дискретной).

### Честная оценка: прорыв или нет

**Плюсы / что уже сильно:**
- Получена валидная граница, использующая полную необратимость наблюдаемых
  непрерывновременных путей, включая времена ожидания и скрытую память; она работает
  для нелумпуемых скрытых CTMC, где WTD-граница по одному ребру неприменима.
- На части сетей она радикально усиливает лучшую старую оценку: `24.7% → 93.2% σ`
  (в 3.8 раза по нижней границе), медианный прирост положителен для `n_obs=4`.
- Нет ни одного нарушения валидности на 280 сетях и 6 fresh-seed финалистах; метод
  гарантирован data-processing inequality.
- Дискретная кампания (0.7.0) дала ещё более яркие «слепые» примеры:
  `2.8% → 58.9% σ` на скрытой 5→4 DTMC.

**Минусы / почему это пока не прорыв:**
- В CT-кампании не найдено «героев» со строгим условием `old < 5% σ` и `kl > 20% σ`:
  при `n_obs=2` обе границы почти нулевые, а при `n_obs=3–4` старый MTUR уже даёт
  15–40% σ. Наблюдаемая KL-граница — сильное **дополнение**, но не замена MTUR.
- Оценка статистическая (Монте-Карло + bootstrap LCB), а не детерминированный
  сертификат; для строгих утверждений нужны интервальные/аналитические оценки.
- Новая теория (неравенство сверх data processing, semi-Markov WTD-граница) пока
  не выведена; результат — метод + эмпирическая кампания.
- Модель наблюдения только детерминированная; шумные каналы и непрерывное
  наблюдение с ошибками не исследованы.
- Python-реализация ~0.3 с/сеть на скрининге; для больших кампаний нужно native
  ускорение блочного forward.

**Вывод:** это уверенный методический результат и хорошая основа для сильной статьи
(особенно вместе с дискретными «героями»), но не готовый «прорыв». Следующие шаги:
(1) 12–14 итераций CT-кампании на `n_obs=4` с большим `T`/числом путей и поиском
«слепых» зон, (2) semi-Markov/WTD-граница и теория, (3) сертификаты и native-ядро.

## Новое в 0.7.0: граница по необратимости наблюдаемых траекторий и первая кампания

### `trajectory_inference.py`

Для стационарной скрытой DTMC `(P, E, pi)` обращённая скрытая цепь:
`P_rev[i, j] = pi[j] P[j, i] / pi[i]`. Для наблюдаемой последовательности
`R(o) = log P_fwd(o) - log P_rev(o)`. По data-processing inequality:

```
E[R(o)] / (T - 1) <= sigma_hidden(P)
```

(для любого `T >= 2`; при полном наблюдении достигается равенство). Функции:

- `reverse_markov_chain`, `deterministic_emission`;
- `sample_hmm_sequences` — векторизованный батчевый сэмплер наблюдаемых
  последовательностей (и скрытых путей при необходимости);
- `observed_kl_ratios` — батчевые log-likelihood ratios через native HMM forward;
- `estimate_observed_kl_rate` — plug-in оценка, односторонняя bootstrap-нижняя
  граница (по умолчанию 95%) и двусторонний CI;
- `observed_link_tur_bound_dtmc`, `best_observed_link_tur_bound_dtmc` — валидная
  дискретная TUR-граница по наблюдаемому ребру через вложение в CTMC
  (`sigma >= 2 j^2 / (Var + j^2)`).

### Результаты первой адаптивной кампании

Запуск: `results/campaign_observed_kl/run.log`, команда

```powershell
python scripts\campaign_observed_kl.py --iterations 12 --batch 120 `
  --seed 20261219 --T 60 --n-sequences 400 --n-boot 100 `
  --T-val 200 --n-sequences-val 2000 --n-boot-val 400
```

- 12 итераций, 1426 валидных скрытых сетей (только частичное наблюдение
  `n_hidden > n_obs`), 50.4 с расчёта + 2.2 с независимой валидации финалистов,
  **28.3 сети/с**, ~35 мс на сеть при скрининге (`T=60`, 400 последовательностей,
  100 bootstrap).
- 412 сетей с `old_bound < 5% sigma`; **24 «героя»**, где одновременно
  `old_bound < 5% sigma` и `observed-KL bound > 20% sigma`.
- Лучшие валидированные результаты (fresh seed, `T=200`, 2000 последовательностей,
  99% lower bound): для скрытой 5-состоятельной DTMC с наблюдением 5→4
  `old_ratio ≈ 0.10–0.15`, `kl_ratio ≈ 0.92–0.99` (gain ≈ 0.83–0.87);
  в «слепых» примерах (`seed=935287146`: `sigma=1.9733`, `old=0.0549` (2.8%),
  observed-KL LCB `=1.1618` (58.9%)) — выигрыш более чем в 20 раз по нижней границе.
- Для `ctmc_sampled` при дискретном сэмплировании (`dt` мал, `T=60`) выигрыш
  существенно слабее/отрицателен: конечная выборка и редкие переходы теряют
  информацию; это мотивирует CT-HMM/HSMM с временами ожидания как следующий шаг.
- Эмпирическая валидность: 1425 из 1426 скрининговых оценок `<= sigma_hidden`
  (одна статистическая флуктуация при 95% LCB); все финалисты на fresh seed
  прошли проверку при 99% LCB.

### Сколько итераций нужно

Кривая лучшего fitness по итерациям: 0.622, 0.706, 0.706, 0.794, 0.794, 0.832,
0.832, 0.858, 0.858, 0.858, 0.858, 0.858 — плато с 8-й итерации. Герои
продолжали находиться до 11-й итерации. Вывод: для такого пространства
достаточно **10–12 итераций** (8 на сходимость лучшего + 2–4 на разнообразие
«героев»); дальнейшее увеличение даёт в основном косметический прирост.
Для CT-HMM/временных ожиданий ожидаемо понадобится 15–25 итераций.

## Новое в 0.6.0: модельные оценки и жёсткая проверка

### `inference.py` — модельные нижние границы

- `observed_current_increments(model, link)` — матрица приращений наблюдаемого
  нетто-тока через ребро наблюдаемых состояний `(a, b)` (для детерминированного
  канала): переход между блоками `a -> b` даёт `+1`, `b -> a` даёт `-1`.
- `observed_link_tur_bound(W, model, link)` — TUR-граница по наблюдаемому току;
  область действия `sigma_micro` (справедлива и для скрытой немарковской динамики).
- `observed_mtur_bound(W, model, links)` — MTUR-граница `2 j^T C^+ j` по вектору
  наблюдаемых токов; также `sigma_micro`.
- `wtd_bound_for_model(W, model, link)` — WTD-граница: для полностью наблюдаемой
  цепи (`ObservationModel.trivial`) имеет область `sigma_micro`; для детерминированной
  сильно лумпуемой цепи считается на точном огрублённом генераторе и имеет область
  `sigma_observed`. Для нелумпуемой/стохастической наблюдения бросает
  `InferenceError`, так как наблюдаемый процесс не марковский и стандартная
  одновыборочная WTD-формула напрямую неприменима.
- `exact_observed_entropy_production(W, model)` — точная энтропия огрублённой
  марковской цепи (только сильная лумпуемость).
- `evaluate_bounds(W, model, link=None, links=None, include_wtd=True, ...)` —
  собирает все применимые границы, проверяет области действия и возвращает
  `sigma_exact`, `sigma_observed`, `best_sigma_micro_bound`,
  `best_sigma_observed_bound`, список `BoundResult`.

 демонстрационный пример `alternating_ring_example`: `sigma_exact = 2.079442`,
`sigma_observed = 0`, наблюдаемый ток имеет нулевые среднее и дисперсию, поэтому
`TUR_link = MTUR = 0`, WTD пропускается (нет положительных conditional same-direction
probabilities из-за детерминированного чередования). Это честная иллюстрация того,
что простые оценки по одному наблюдаемому ребру не видят скрытую диссипацию.

### `estimators.py` — оценки по конечным данным

- `estimate_tur_bound_from_samples(integrated_currents, total_time, confidence=0.95,
  n_boot=2000, seed=0)` — plug-in TUR-граница `2 mean^2 / variance` по ансамблю
  интегральных токов `J_i` одинаковой длительности `T` плюс percentile bootstrap CI.
- `estimate_mtur_bound_from_samples(integrated_current_vectors, total_time, ...)` —
  то же для вектора токов (MTUR по выборочной ковариации).
- `integrated_current_from_compressed`, `integrated_currents_from_ensemble` —
  извлечение интегральных токов по наблюдаемому ребру из сжатых путей.
- Оценки возвращают `sigma_bound`, `ci_low`, `ci_high`, `mean_rate`,
  `variance_rate` (для MTUR — число токов), `n_samples`, `total_time`, `n_boot`.

### Жёсткая проверка (`tests/test_hard_verification.py`)

Дополнительно к 133 предыдущим тестам добавлены стресс-тесты всего инструментария:
инварианты 25 случайных CTMC, сверка SSA с блочной экспонентой, Гиббс Фоккера–Планка,
детальный баланс спиновых генераторов, HMM против полного перебора и native-батча,
согласованность `simulate_observation`/`compress_path`/`waiting_times`/токов,
стресс-тест всех границ на 24 случайных скрытых цепях, валидность WTD/TUR на случайных
сетях, DTMC/first-passage, покрытие bootstrap-интервалов, согласованность MTUR и
ковариаций. Всего **158 тестов**, ruff (`F`, `E9`, `B`) чист.

## Новое в 0.5.0: модули частичного наблюдения (фундамент thermodynamic inference)

Три новых модуля без оценок энтропии — только модели, точные преобразования и движки,
на которые дальше будут опираться границы и оценки.

### `observation.py`

- `ObservationModel`: канал `emission[o, i] = P(observe o | microstate i)`, форма
  `(n_obs, n_micro)`. Детерминированные модели — `ObservationModel.from_mapping(...)`,
  стохастические — `from_emission(...)`; `project_distribution(p) = emission @ p`,
  `posterior_given_obs`, `project_states`, `sample_observed_micro`, композиция `then`.
- `lumpability_error(W, model)`, `is_strongly_lumpable(W, model)` — проверка сильной
  лумпуемости; `lumped_generator(W, model)` возвращает точный генератор на наблюдаемых
  блоках (или бросает `ObservationError`); `coarse_grained_generator(W, model)` —
  стационарно-взвешенный эффективный генератор (для нелумпуемых систем это лишь
  приближение); `projected_stationary`.
- `compress_path(times, states, model)` — проекция микропути и слияние подряд идущих
  одинаковых наблюдений; возвращает наблюдаемые состояния, времена смены, длительности,
  матрицу счётчиков переходов. `waiting_times`, `observed_transition_list`,
  `empirical_occupation`, `simulate_observation`.

### `hidden.py`

- Дискретный HMM: `P[i,j] = P(h_{t+1}=j | h_t=i)`, `E[o,i] = P(obs=o | hidden=i)`
  (та же ориентация, что у `ObservationModel.emission`).
- `hmm_forward` — масштабированный forward-алгоритм (`log_likelihood = sum log scales`),
  `hmm_backward`, `hmm_forward_backward` (сглаженные апостериорные `gamma`),
  `hmm_sample`, `hmm_forward_batch` — батч последовательностей через native C-ядро
  `st_hmm_forward_batch` (Win32-потоки), с автоматическим fallback на Python.

### `benchmarks.py`

- `random_rate_matrix`, `random_ctmc_benchmark`, `lumped_chain_from_generator`,
  `random_hidden_ctmc(lumpable=True/False)`, `alternating_ring_example`, `random_hmm`,
  `benchmark_suite(kind, n_samples, seed)`.
- `alternating_ring_example`: 4-состоятельное кольцо, наблюдаемое по чётности
  (`{0,2}`, `{1,3}`). Наблюдение сильно лумпуемо, но огрублённая двухсостоятельная
  цепь равновесна (`sigma_observed = 0`), тогда как микрогенератор диссипирует
  (`sigma_exact = 2.079442` при `k+ = 2, k- = 0.5`) — эталон скрытой диссипации.

Бенчмарк HMM (`python examples/benchmark_hmm.py`, n_hidden=24, n_obs=6,
400 последовательностей длины 120): native **13.6 мс** против **563 мс** у Python,
ускорение **×41.5**, расхождение `max |dlogL| ≈ 8.5e-14`.

## Нативный движок `stfast.dll` (C + inline asm AVX2/FMA + Win32 threads)

Собран компилятором `zig cc` (clang 22, target `x86_64-windows-gnu`) с флагами
`-O3 -mavx2 -mfma -mbmi2 -mtune=znver1 -funroll-loops`. Требуется CPU с AVX2+FMA
(Ryzen 5 2600 подходит). Если DLL отсутствует или задано `STTOOLS_DISABLE_NATIVE=1`,
все функции автоматически откатываются на Python/numba.

Пересборка:

```powershell
python -m pip install ziglang
python scripts\build_native.py
```

Что внутри:

- `st_axpy_avx2`, `st_dot_avx2` — ручные AVX2/FMA-ядра на инлайн-ассемблере
  (только `ymm0..ymm5`, корректно по Windows x64 ABI) + скалярный хвост;
- `st_stationary` — решение `pi W = 0` методом Гаусса с выбором ведущего элемента;
- `st_long_time_cumulants` — теория возмущений 1-го/2-го порядка для наклонённого
  генератора (средняя скорость и скорость дисперсии тока);
- `st_finite_time_moments` — униформизация с авто-векторизацией внутреннего цикла;
- `st_gillespie_ensemble`, `st_first_passage_ensemble` — SSA на Win32-потоках
  (`CreateThread`), counter-based RNG (xorshift64*), до 12 потоков на этом ПК;
- `st_gillespie_path` — одиночная траектория;
- `st_hmm_forward_batch` — масштабированный forward-алгоритм HMM для батча
  последовательностей (Win32-потоки, E формы `(n_obs, n_hidden)`).

Бенчмарк (`python examples\benchmark_native.py`, этот ПК):

| Задача | Native C | Python/numba | Ускорение |
|---|---|---|---|
| `axpy` 1M doubles | 2.5 мс (≈10 ГБ/с) | — | — |
| `dot` 1M doubles | 0.56 мс (≈30 ГБ/с) | — | — |
| `stationary`, n=12 | 99 мкс | 120 мкс | ×1.2 |
| `long_time_cumulants`, n=12 | 106 мкс | 263 мкс | ×2.5 |
| `finite_time_moments`, n=40, t=20 | 2.1 мс | 24.5 мс | ×11.5 |
| Gillespie, 200k траекторий, n=10, T=5 | 39 мс | 46 мс (numba) | ×1.2 |
| First-passage, 200k траекторий | 22 мс | 17–23 мс (numba) | ≈×1 |

Gillespie throughput ≈ 5 млн траекторий/с на 12 потоках. На малых матрицах
основное время уходит на Python-валидацию и ctypes-обёртку, поэтому ускорение там
скромнее; на больших `n`, `t` и ансамблях выигрыш существенный.

## Движки

### 1. Точный марковский движок
Линейная алгебра над генераторами: стационарное распределение, спектральное
разложение (симметризация для обратимых, комплексное согласование для необратимых),
конечные моменты токов через униформизацию (устойчиво при больших `t`), асимптотические
кумулянты через теорию возмущений, SCGF и rate function.

### 2. Gillespie SSA (`simulation.py`)
- `gillespie_trajectory(W, x0, t_max, seed)` — точная траектория скачков;
- `gillespie_ensemble(W, x0, t_max, n_traj, seed, d=None, n_threads=0)` — параллельный
  ансамбль: native C/Win32-потоки или numba `prange` fallback, собственный
  counter-based RNG xorshift64* на траекторию, без гонок: доли времени в состояниях,
  число скачков, интегрированный ток, финальное распределение;
- `first_passage_ensemble(W, x0, target, t_max, n_traj, seed, n_threads=0)` — времена
  первого достижения цели.

Проверено: средние доли времени в состояниях и средний ток совпадают с точными
значениями (`expm`, конечные моменты) в пределах статистической погрешности.

### 3. Фоккер–Планк движок (`fokker.py`)
Решёточная аппроксимация 1D переохлаждённого уравнения:
`dx = -mu V'(x) dt + sqrt(2 mu T) dW`, генератор с детальным балансом
`W[i,i+1] = (D/h^2) exp(-(V[i+1]-V[i])/(2T))`, стационарное распределение на сетке
точно совпадает с `exp(-V/T)`. `analyze_fokker_mpemba(V_of_x, T_bath, T_hot, T_cold,
x_min, x_max, N)` возвращает словарь с `x, V, W, p_hot, p_cold, result`.

Найден и проверен пример слабого Mpemba в асимметричной двойной яме
(`b=0.9598, tilt=-0.4062, cubic=0.4304`, `T_bath=1`, `T_hot=2.1943`, `T_cold=1.5031`):
`t* ≈ 0.1952`, `D(t*) ≈ 3.4e-5`; при `N = 101, 121, 161, 241` результат сходится
(`t*`: 0.19608, 0.19574, 0.19541, 0.19518), то есть это не численный артефакт.

### 4. Перебор графов
`connected_graph_atlas(n)` возвращает все неизоморфные связные простые графы на
`n <= 7` вершинах (2, 6, 21, 112, 853 для n = 3..7) — база для исчерпывающей
классификации сильного Mpemba и TUR-контрпримеров.

## Что проверено тестами (171)

- стационарное распределение, детальный баланс, энтропия, активность;
- TUR на случайных необратимых сетях и `Q -> 2` для кольца при `A -> 0`;
- конечные и асимптотические кумулянты, SCGF, rate function, устойчивая KL для
  отклонений `1e-150`;
- восстановление `p(t)` по модам (обратимые и необратимые цепи);
- сильный Mpemba (подавление медленной моды, знак разности расстояний меняется),
  слабый Mpemba, независимость от метрик;
- Gillespie: траектории, ансамбль против точных долей времени и тока, активность,
  first-passage (экспоненциальное распределение для двух состояний);
- Фоккер–Планк: стационарное распределение = Гиббс, пример Mpemba и сходимость по сетке;
- визуализация: все графики, дашборды, фазовая карта, интерактивные HTML (smoke-тесты);
- графовый атлас;
- native DLL: загрузка, AVX2/FMA-ядра `axpy`/`dot` на разных длинах, совпадение точных
  ядер с Python-реализацией, совпадение ансамблевой статистики native и numba,
  работа с 1/2/4/12 потоками и одиночные траектории;
- MTUR: ковариация нескольких токов (конечное и асимптотическое время) против
  попарных комбинаций и `finite_time_current_moments`, PSD-критерий и границы,
  оптимальная комбинация токов, насыщение TUR кольцевого мотора вблизи равновесия;
- first-passage: экспоненциальные моменты двух состояний, сверка со статистикой SSA,
  вероятности поглощения, коммиттор, нормировка phase-type pdf, время возврата Каца,
  функционалы first-passage TUR;
- DTMC: валидация и стационарное распределение (включая периодическую цепь), энтропия,
  моменты против прямого перебора и асимптотики, SCGF против производных,
  rate function, дискретная TUR (включая случай `naive_ratio < 2 < ratio`);
- WTD: точное воспроизведение контрпримера arXiv:2601.04039 (все компоненты
  `sigma_L, sigma_l, sigma_t, traffic, P(+), P(+|+)`), симметрия по ориентации ребра,
  нулевые границы для обратной цепи, поиск нового контрпримера;
- спиновые цепочки: энергии и наблюдаемые, детальный баланс генераторов
  Глаубера/Метрополиса (открытая и периодическая цепочка), разреженные моды против
  dense-спектра и прямого `expm_multiply`, локальный Mpemba в антиферромагнитной
  цепочке (`N=4`) и обратный порядок температур, фазовая карта;
- классификация: воспроизведение известного примера на фиксированной сети,
  работоспособность `classify_graph_atlas`;
- новые графики: smoke-тесты всех четырёх функций;
- частичное наблюдение: детерминированные/стохастические каналы, проекция распределений,
  сильная лумпуемость и точность огрублённого генератора, нелумпуемые цепи,
  сжатие путей, waiting times, occupation, `simulate_observation`;
- HMM: forward и forward-backward против полного перебора скрытых путей, невозможные
  и пустые последовательности, валидация, батчевый native forward против Python
  (включая 1/2/4/12 потоков), сэмплирование;
- бенчмарки: random CTMC, lumped/non-lumped hidden chains, скрытая диссипация
  чередующегося кольца, random HMM, `benchmark_suite`;
- inference: наблюдаемые токи и их TUR/MTUR-границы, WTD для полностью наблюдаемых
  и сильно лумпуемых цепей, `evaluate_bounds`, области действия и ошибки;
- estimators: TUR/MTUR plug-in оценки на гауссовых выборках и SSA-ансамблях,
  bootstrap-интервалы и их покрытие, извлечение токов из сжатых путей;
- hard verification: сквозные стресс-тесты всех движков и их взаимная согласованность;
- trajectory inference: обратимость/инволюция time reversal, детерминированное
  наблюдение, батчевый сэмплер HMM, KL-отношения для полного наблюдения и
  обратимых цепей, data-processing на скрытых сетях, bootstrap-структура оценок,
  DTMC TUR-границы по наблюдаемым рёбрам и граничные случаи;
- continuous-time HMM: обратимость и инволюция `W^R`, кэш eig vs `expm` (включая
  дефектный жорданов блок), полное наблюдение (сумма лог-аффинностей переходов),
  нулевое отношение для обратимых цепей, data-processing на скрытых CTMC,
  bootstrap-оценка и валидация ошибок.

### Независимая верификация в 0.4.1

Добавлены отдельные проверочные наборы `tests/test_verification_core.py` и
`tests/test_verification_engines.py`, которые сверяют движки с независимыми
эталонами, а не только с внутренними реализациями:

- конечные моменты токов — с блочной матричной экспонентой (3n x 3n);
- производные SCGF высших порядков (1–4) — с аналитической производной через
  `mpmath` для двухсостоятельной цепи;
- MTUR — со стресс-тестом на случайных необратимых сетях и антисимметричных
  токах (20 сетей, до 3 токов), попарными тождествами ковариаций и проверкой
  сингулярных/вырожденных случаев; многомерная ковариация на конечном времени —
  с независимыми конечными разностями многопараметрической MGF;
- first-passage — со статистикой Гиллеспи SSA, гармоническим уравнением
  коммиттора, нормировкой и моментами phase-type распределения;
- DTMC — со стресс-тестом TUR на 25 случайных цепях, комплексным SCGF,
  диагональными приращениями и периодическими/вырожденными случаями;
- WTD — с проверкой валидности обеих границ на 15 случайных сетях, симметрией
  по ориентации ребра, сходимостью по сетке и точными значениями контрпримера
  arXiv:2601.04039;
- спиновые цепочки — с детальным балансом для N = 1..4 (открытые/периодические,
  Глаубер/Метрополис), сверкой разреженных мод с dense-спектром и прямым
  `expm_multiply`, проверкой локального Mpemba прямым распространением;
- визуализация — smoke-тесты для односостоятельной цепи и явного массива осей.

В ходе верификации найдены и исправлены дефекты:

- `CTMC.mean_jump_rate` включал диагональ и возвращал ~0 вместо активности;
- `rates_from_energies`: heat-bath давал `0/0 = NaN` при экстремальных энергиях,
  Metropolis — overflow-предупреждения; теперь устойчивые логистическая и
  Metropolis-формулы;
- `gibbs_distribution`: устойчивое смещение экспоненты (в том числе при `beta < 0`);
- `validate_generator` и `validate_transition_matrix`: проверка конечности,
  копирование, очистка малых отрицательных значений и точная нормировка;
- `current_increments`: проверка диапазона индексов;
- `simulation`: валидация `x0`, `target`, `n_traj`, `max_jumps` (защита нативной
  DLL от выхода за границы) и устойчивый выбор следующего состояния при
  округлении;
- `spins`: согласованность периодической цепочки при `N = 1`; защита от
  ложных пересечений из-за нулевых по симметрии перекрытий и underflow;
  точное уточнение времени пересечения для больших `N` прямым `expm_multiply`;
- `mpemba.crossing_time`: защита от underflow и точное пересечение в узле сетки;
- `metrics`: корректная обработка нулевых весов стационарного распределения
  (KL, chi2, Hellinger, включая batch-версии);
- `mtur.check_mtur`: корректный случай `sigma = 0` и равновесного состояния;
- `wtd`: валидация параметров и fallback на прямое `expm` при плохо
  обусловленном собственном разложении генератора выживания;
- `visualize`: безопасный спектральный зазор для односостоятельной цепи и
  корректная обработка массива осей в `plot_large_deviations`.

### Исправления 0.4.2

- `first_passage_moments`: строка 0 теперь действительно равна 1 на переходных
  состояниях и 0 на целевых (как и обещает документация); добавлена проверка в тесте.
- Из репозитория удалены отладочные артефакты сборки (`*.pdb`, `*.lib`); в git
  остаётся только рабочая `stfast.dll` и исходники C.
- Устранены замечания ruff (`F`, `E9`, `B`); проверки: ruff + pytest (102 теста).

## Наблюдения из `mpemba_scan.py`

Для случайных обратимых равновесных quench-протоколов (n = 3–5) слабое пересечение
встречается в ~85–94% случаев, где горячий старт изначально дальше по KL. Сильный
Mpemba случаен почти никогда: нужен точный нуль коэффициента медленной моды, поэтому
его поиск идёт через корень по температуре (`brentq`).

## Дорожная карта

Сделано в 0.4.0:

1. WTD-граница, TUR-граница по наблюдаемому ребру, сравнение и поиск контрпримеров
   к гипотезе упорядочения (arXiv:2601.04039).
2. Многомерное TUR (MTUR): ковариационные матрицы токов, PSD-критерий, аналитическая
   оптимизация по линейным комбинациям (двойственная SDP-граница).
3. First-passage статистика и first-passage TUR; дискретные цепи Маркова (DTMC)
   с корректной дискретной TUR.
4. Поиск сильного Mpemba на фиксированной сети и сканирование атласа графов n <= 7.
5. Разреженные спиновые цепочки Изинга (N до 12–14) и локальный Mpemba.

Дальше:

6. Интервальные/символьные сертификаты найденных контрпримеров (строгие оценки
   коэффициентов мод и времён пересечения).
7. Спиновые цепочки с беспорядком (случайные `J_i`, `h_i`), сильный локальный Mpemba
   и поиск корней по температуре/полю.
8. Комбинирование TUR/WTD/KUR/MTUR-оценок энтропии по неполным данным и границы
   для частично наблюдаемых сетей.
