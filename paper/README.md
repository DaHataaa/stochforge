# Материалы статьи (draft v0.1)

Статус: **рабочие материалы**, не официальная подача. Цель — довести узкий
результат до полностью доказанной теоремы и понятного текста.

## Файлы

| файл | назначение |
|---|---|
| `blind_cycle.md` | полный текст статьи на русском (Markdown, рендерится на GitHub): аннотация, введение, модель, Теорема 1, Теорема 2, механизм, численные результаты, ограничения, приложения с доказательствами, литература |
| `blind_cycle.tex` | та же статья в LaTeX (стандартные пакеты `amsmath,amssymb,amsthm,graphicx,booktabs,geometry,hyperref`; компилировать `pdflatex`/`xelatex`) |
| `one_pager.md` | краткая выжимка: главные формулы, теоремы, числа, что доказано/не доказано |
| `figures/phase_diagram.png` | фазовая диаграмма (копия `results/analytical_blind_model/phase_diagram.png`) |

## Что уже готово

- **Теорема 1** (точная semi-Markov формула `R_obs`): полное доказательство в
  Приложении A; проверки в `sttools/semimarkov.py` и `tests/test_semimarkov.py`.
- **Теорема 2** (`R_obs/sigma -> kappa = 3(a+b+e)/(3a+4b+3e)` при `rho -> 0`,
  `a > 0`): доказательство + таблица персистентных переходов в Приложении B;
  вырожденный случай `a=0` — Предложение 2.1.
- **Лемма 3.1** (`sigma = ln(1/rho) F_net`), замкнутые формулы `pi^0`,
  `A_hidden`, `A_obs`, `kappa`.
- **Точные значения героев:** `97.572%` и `99.882% sigma` (semi-Markov,
  детерминированно).
- **Lean L1 сертификат:** `lean/BlindCertificate.lean` (рациональная алгебра,
  `pi`, активности, `kappa`, уравнение Пуассона, TUR-граница,
  `1000 bound < 9 netFlux`).
- **Lean L2 (Mathlib):** `lean_l2/` — Gibbs, детерминированное DPI,
  `observed_path_kl_le_sigma` (`KL_obs <= N * sigmaDTMC` для любого горизонта
  `N`), общая вещественнозначная алгебра `kappa in [3/4,1]`; без `sorry`,
  только стандартные аксиомы.
- **Численные свипы и фазовая диаграмма:** `results/analytical_blind_model/`.

## Что пока не сделано / открытые места

1. **LaTeX не компилировался в этом окружении** (нет TeX). Синтаксис проверен
   на баланс скобок/формул; перед подачей/печатью прогнать `pdflatex` или
   `xelatex` и поправить переносы/ссылки.
2. **Связь всех героев кампании с канонической моделью** — не доказана;
   планируется прогнать semi-Markov формулу по всем валидным сетям 0.9.0.
3. **Шумные каналы наблюдения** не включены.
4. **Lean L3** (непрерывновременная semi-Markov формула, `rho -> 0`, `ln/exp`,
   интеграл `R_obs`, интервальные оценки) не начат; L2 покрывает дискретную
   конечногогоризонтную часть и общую алгебру `kappa`.
5. **Slow-trap scaling** (`B_link ~ g + g^2 W_active/e`) — расчёт в приближении
   возобновления + точная численная проверка; в статье явно помечен как
   механизм, а не часть доказательства Теоремы 2.
6. **Предрегистрированная валидация** семейства и окончательная
   библиография/оформление — перед внешней подачей.

## Воспроизведение чисел

```powershell
cd D:\Prog\Science
python scripts/analytical_blind_model.py --out results\analytical_blind_model
python scripts/generate_lean_certificate.py
$env:ELAN_HOME = (Resolve-Path .tools\elan\home).Path
.\.tools\elan\home\bin\lean.exe lean\BlindCertificate.lean
python -m pytest -q
```

Все числа в таблицах статьи берутся из
`results/analytical_blind_model/summary.json`; точные semi-Markov значения —
из `BlindCycleModel.observed_kl_rate()` / `observed_kl_rate_semimarkov`.
