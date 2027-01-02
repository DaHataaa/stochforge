# Project A — статья о наблюдаемой semi-Markov диссипации

Препринт Project A (`v1.8.13`, arXiv-ready) в нескольких форматах; исходники для arXiv — в `paper/arxiv/` и `paper/project_a_arxiv.zip`.

## Основные файлы статьи

| Файл | Описание |
|---|---|
| `project_a.md` | исходный Markdown-текст статьи (LaTeX-математика, таблицы, рисунки) |
| `project_a.tex` | standalone LaTeX-версия (ASCII-safe, `pdflatex`/`xelatex`-совместимая структура) |
| `project_a.pdf` | PDF-версия (34 страницы, A4, OMML-формулы через Word) |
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
- **Theorem A9, Corollary A9.1** — одно наблюдаемое ядро: \(\sigma_{\mathrm{hidden}}\in[0,\infty]\), точная логарифмическая асимптотика (ранее Proposition A13).
- **Theorem A10** — иерархия \(R_{\mathrm{obs}}=R_{\mathrm{edge}}+R_{\mathrm{time}}\).
- **Theorem A11** — полное сокрытие при любом числе блоков \(k\ge2\).
- **Theorem A12** — точные характеризации концов \(\kappa=0,1\).
- **Theorem A14** — полный спектр видимости \((0,1]\) при фиксированном необратимом наблюдаемом законе.
- **Theorem A15** — строгий зазор / недостижимость data-processing bound для канонического закона: любой конечный Markov-renewal lift при \(a,b,c,d,\rho>0\), \(\rho\ne1\) имеет \(\sigma_{\mathrm{hidden}}>R_{\mathrm{obs}}\); Lean-сертификат Wronskian в `ProjectAStrictGap.lean`.
- **Theorem A16** — характеризация residual-free Markov-renewal lift-ов: детальный баланс подгенератора блока и факторизация вход/выход; пример не-марковского наблюдаемого закона с точной границей; Lean `ProjectATightness.lean`.
- **Proposition A17** — общая блочная нормальная форма \(Q'=\begin{pmatrix}A_0&B\\C&D\end{pmatrix}\), \(BD^pC=0\); структура случая \(C=0\) и явное слабое огрубление; контрпример к энтропийной монотонности слабого огрубления; точная convexity-defect формула.
- **Theorem A18** — компьютерно-сертифицированная нижняя оценка \(\sigma_{\mathrm{hidden}}\ge R_{\mathrm{obs}}+0.1799\) для всех двухсостояниевых реализаций \(D\)-блока (outward-rounded interval branch-and-bound, `results/project_a/two_state_certificate.json`).
- **Theorem A19** — равномерный положительный зазор для всех конечных lift'ов канонического закона доказан: \(\exists\Delta_0>0\), \(\sigma_{\mathrm{hidden}}\ge R_{\mathrm{obs}}+\Delta_0\). Доказательство через симметричный тилт \(\theta=-1/2\), Loewner-полную монотонность матрицы аффинностей и точный рациональный определитель \(\det S^{*(4)}(0)<0\) (`examples/project_a_uniform_gap_certificate.py`).
- Canonical blind-cycle (Theorem B1), численные сканы, Lean-верификация, обсуждение, приложения, references.

## Пересборка

Из корня репозитория:

```powershell
python paper\make_project_a_figures.py
python paper\build_article.py
python paper\build_arxiv.py
python paper\validate_article.py
```

`build_article.py` использует Pandoc (через `pypandoc-binary`) для MD → HTML/LaTeX/DOCX и Word COM для DOCX → PDF. Для сборки PDF нужен установленный Microsoft Word; HTML, LaTeX и DOCX собираются без него.

## Проверка

```powershell
python scripts\verify_all.py
```

Полная проверка включает Python-тесты (в том числе `tests/test_project_a_article.py` и `tests/test_project_b_article.py`) и Lean L1/L2/L3 с аудитом аксиом (`LeanL2.Axioms`: 148 деклараций, только стандартные аксиомы; версия 1.103.0).

## Другие материалы в `paper/`

- `blind_cycle.md`, `blind_cycle.tex`, `one_pager.md` — более ранние материалы по канонической blind-cycle модели (L3).
- `figures/phase_diagram.png` — фазовая диаграмма канонической модели.

## Заметки по строгому зазору

- `project_a_strict_gap_notes.md` — исследовательские заметки по строгому зазору: Theorem A15/A16, Proposition A17, Theorem A18, доказательство A19 и точный рациональный сертификат (равномерный зазор закрыт).
- `arxiv/` и `project_a_arxiv.zip` — готовый arXiv-бандл (`main.tex`, `figures/`, `metadata.txt`); пересборка: `python paper/build_article.py && python paper/build_arxiv.py`.

## Project B (вторая статья): общий symmetric-tilt критерий

Препринт Project B (`v1.57`, arXiv-ready) и производные форматы:

- `project_b.md/.tex/.html/.docx/.pdf` — Theorem B1 (общий obstruction), Corollary B2 (равномерный зазор), Corollary B3 (скалярный диагональный тест), Proposition B4 (one-port sharpness), Theorem B5 (устойчивость), Proposition B6 (явный параметрический бокс), Theorem B7 (равномерный зазор для всего канонического семейства), Theorem B8 (общий количественный моментный obstruction), Theorem B9 (явная размерно-независимая оценка `sigma_cond >= 1.4e-8`), Theorem B10 (матричный количественный obstruction), Theorem B11 (явная оценка `sigma_cond >= 8e-5` для не-default двухпортовой точки), Theorem B4b (multi-port sharpness для диагональных hidden-блоков), Proposition B4c (недиагональный tight-пример), Theorem B1d (complete-positivity obstruction), Theorem B1e (CP multi-time moment obstruction), Corollary B1f (полная позитивность `M(t)` при всех временах), Theorem B4d (контрпример к полному converse), Theorem B4e (явная оценка 0.0019 для пятипортового контрпримера), Theorem B4f (контрпример с completely positive `M(0)`), Theorem B4g (явная оценка `sigma_cond >= 2e-6`), Theorem B4h (multi-time CP контрпример при all-time pointwise CP), Theorem B4i (общая количественная CP-моментная оценка `sigma_cond >= Delta / Gamma(C,phi)`), Theorem B4j (устойчивость к возмущениям), Corollary B4k (скрытая диссипация при `R_obs=0`), Corollary B4l (отказ converse для всех `r>=5`), Proposition B4m (два rank-one спектральных атома), Proposition B4n (Diananda-редукция), Conjecture B4o (Diananda positivity), Proposition B4u (точный 4-портовый контрпример), Proposition B4v (точный 3-портовый контрпример), Proposition B4x (два PSD-атома произвольного ранга при двух портах), Conjecture B4w (two-port automaticity), канонический и трёхпортный примеры.
- `arxiv_b/` и `project_b_arxiv.zip` — готовый arXiv-бандл (`main.tex`, `metadata.txt`, `README.txt`).
- Пересборка:
  ```powershell
  python paper\build_article.py --project b
  python paper\build_arxiv.py --project b
  python paper\validate_project_b.py
  ```
- `project_b_notes.md` — исследовательские заметки и proof skeleton.
- План и дорожная карта — `docs/PROJECT_B.md`.
- Инструменты — `stochforge/symmetric_tilt.py`; probe — `examples/project_b_symmetric_tilt_probe.py` → `results/project_b/symmetric_tilt_probe.json`; сертификаты — `examples/project_b_canonical_box_certificate.py`, `examples/project_b_canonical_family_theorem.py`, `examples/project_b_explicit_gap_certificate.py`.
