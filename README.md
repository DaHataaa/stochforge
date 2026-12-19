# sttools — лаборатория стохастической термодинамики (TUR / Mpemba)

**GitHub:** https://github.com/DaHataaa/sttools

Инструменты для численного, символьного и имитационного исследования:

- **TUR** (thermodynamic uncertainty relation): флуктуации токов, производство энтропии,
  большие уклонения, проверка границ;
- **Mpemba effect**: аномальная релаксация, спектральные моды, сильный/слабый Mpemba,
  фазовые карты, релаксация в потенциалах (Фоккер–Планк);
- **визуализация**: статические панели (PNG) и интерактивные HTML-графики (Plotly);
- **быстрые движки**: точная линейная алгебра, numba-параллельный Gillespie SSA,
  решёточный движок Фоккера–Планка, перебор графов.

Версия `0.3.0`. Всё рассчитано на обычный ПК (проверено на Ryzen 5 2600, 6/12 потоков,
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
    native.py          ctypes-обёртка нативной DLL + автоматический fallback
    visualize.py       графики matplotlib + интерактивные Plotly HTML + дашборды
  csrc\
    stfast.c           C-ядро: AVX2/FMA инлайн-asm, Win32-потоки, Gillespie, точные ядра
    stfast.h
  sttools\native\
    stfast.dll         собранная нативная библиотека (x86-64, AVX2+FMA)
  scripts\
    build_native.py    сборка DLL через zig cc (pip install ziglang)
  examples\
    demo_tur.py                 TUR: кольцевой мотор, случайные сети, конечное время
    demo_tur_visualization.py   дашборд TUR: сеть, Q(A), SCGF, rate function
    demo_mpemba.py              сильный и слабый Mpemba + график
    demo_visualization.py       дашборды, фазовая карта, Gillespie, HTML
    demo_fokker.py              Mpemba в асимметричной двойной яме (Фоккер–Планк)
    benchmark_native.py         бенчмарк native DLL против Python/numba
    mpemba_scan.py              статистика Mpemba по случайным обратимым сетям
  tests\                        41 тест pytest (включая проверку native vs fallback)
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

### API визуализации

```python
from sttools import (
    dashboard_mpemba, dashboard_fokker, plot_relaxation, plot_probabilities,
    plot_spectrum, plot_mode_coefficients, plot_network, plot_trajectories,
    plot_density_snapshots, plot_mpemba_phase, plot_large_deviations,
    interactive_relaxation_html, interactive_trajectories_html,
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
- `st_gillespie_path` — одиночная траектория.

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

## Что проверено тестами (41)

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
  работа с 1/2/4/12 потоками и одиночные траектории.

## Наблюдения из `mpemba_scan.py`

Для случайных обратимых равновесных quench-протоколов (n = 3–5) слабое пересечение
встречается в ~85–94% случаев, где горячий старт изначально дальше по KL. Сильный
Mpemba случаен почти никогда: нужен точный нуль коэффициента медленной моды, поэтому
его поиск идёт через корень по температуре (`brentq`).

## Дорожная карта

1. WTD-граница и комбинирование оценок энтропии по неполным данным, поиск
   контрпримеров к гипотезам об упорядочении (arXiv:2601.04039).
2. Многомерное TUR (MTUR), SDP-оптимизация по ковариационным матрицам.
3. First-passage TUR и дискретное время.
4. Исчерпывающая классификация сильного Mpemba по графам n <= 7 и случайным энергиям.
5. Многочастичные спиновые цепочки (точная диагонализация n <= 14) — классический
   локальный Mpemba.
6. Интервальные/символьные сертификаты найденных контрпримеров.
