# Project A — статья о наблюдаемой semi-Markov диссипации

Полноценная рукопись Project A (`manuscript draft v1.5`) в нескольких форматах.

## Основные файлы статьи

| Файл | Описание |
|---|---|
| `project_a.md` | исходный Markdown-текст статьи (LaTeX-математика, таблицы, рисунки) |
| `project_a.tex` | standalone LaTeX-версия (ASCII-safe, `pdflatex`/`xelatex`-совместимая структура) |
| `project_a.pdf` | PDF-версия (22 страницы, A4, OMML-формулы через Word) |
| `project_a.docx` | Word-версия с нативными формулами OMML и встроенными рисунками |
| `project_a.html` | автономная HTML-версия (MathML, встроенные CSS и PNG) |
| `project_a.css` | CSS для HTML-версии |
| `figures/project_a_visibility_scan.png` | Рисунок 1: скан видимости и timing-вклад |
| `figures/project_a_full_spectrum.png` | Рисунок 2: спектры скрытой диссипации A11 и A14 |

## Содержание статьи

- Abstract, Introduction, Contributions.
- Setup: скрытая CTMC, блочное наблюдение, Hypothesis R, каноническая blind-cycle модель.
- **Theorem A1** — точная semi-Markov редукция.
- **Theorem A2** — нормализация и стационарность ядер (резольвентная форма).
- **Theorem A3** — точная observed KL rate и flux-формула.
- **Theorem A4** — residual decomposition и data processing \(0\le R_{\mathrm{obs}}\le\sigma_{\mathrm{hidden}}\).
- **Theorems A5–A7, Proposition A8** — видимость, two-block shielding, three-block complete hiding, обратимые законы и injective equality case.
- **Theorem A9, Proposition A13** — одно наблюдаемое ядро: \(\sigma_{\mathrm{hidden}}\in[0,\infty]\), точная логарифмическая асимптотика.
- **Theorem A10** — иерархия \(R_{\mathrm{obs}}=R_{\mathrm{edge}}+R_{\mathrm{time}}\).
- **Theorem A11** — полное сокрытие при любом числе блоков \(k\ge2\).
- **Theorem A12** — точные характеризации концов \(\kappa=0,1\).
- **Theorem A14** — полный спектр видимости \((0,1]\) при фиксированном необратимом наблюдаемом законе.
- **Theorem A15** - ??????? ????? / ?????????????? data-processing bound ??? ????????????? ??????: ??? ?????? ????????? Markov-renewal lift-? \(\sigma_{\mathrm{hidden}}>R_{\mathrm{obs}}\) ??? \(a,b,c,d,\rho>0\), \(\rho\ne1\); Lean-?????????? Wronskian `ProjectAStrictGap.lean`.
- **Theorem A16** - характеризация residual-free Markov-renewal lift-ов: детальный баланс подгенератора блока и факторизация вход/выход; пример не-марковского наблюдаемого закона с точной границей; Lean `ProjectATightness.lean`.
- Canonical blind-cycle (Theorem B1), численные сканы, Lean-верификация, обсуждение, приложения, references.

## Пересборка

```powershell
cd D:\Prog\Science
python paper\make_project_a_figures.py
python paper\build_article.py
python paper\validate_article.py
```

`build_article.py` использует Pandoc (через `pypandoc-binary`) для MD → HTML/LaTeX/DOCX и Word COM для DOCX → PDF. Для сборки PDF нужен установленный Microsoft Word; HTML, LaTeX и DOCX собираются без него.

## Проверка

```powershell
cd D:\Prog\Science
python scripts\verify_all.py
```

Полная проверка включает Python-тесты (в том числе `tests/test_project_a_article.py`) и Lean L1/L2/L3 с аудитом аксиом (`LeanL2.Axioms`: 139 деклараций, только стандартные аксиомы).

## Другие материалы в `paper/`

- `blind_cycle.md`, `blind_cycle.tex`, `one_pager.md` — более ранние материалы по канонической blind-cycle модели (L3).
- `figures/phase_diagram.png` — фазовая диаграмма канонической модели.

## Заметки по строгому зазору

- `project_a_strict_gap_notes.md` — Theorem A15 (non-attainment of data-processing bound for any finite hidden lift of the canonical observed law), доказательство через постоянство отношения ядер, Lean-сертификат `ProjectAStrictGap.lean`, численные пробы и открытая задача равномерного количественного зазора.
