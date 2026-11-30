[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.9+](https://img.shields.io/badge/python-3.9+-blue.svg)](https://www.python.org/downloads/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21921488.svg)](https://doi.org/10.5281/zenodo.21921488)

# English

**Open-source numerical verification artifact for: *"Turtle Shell (TurtleShell):
A Multi-Level Isolation System for Multi-User Quantum Information Systems Based on
Trapped Particles"*.**

## Overview

**TurtleShell Demo** provides **reproducible numerical verification** of the analytical
model for **Contour 3** (temporal laser-cooling buffers) from the TurtleShell
multi-tenant quantum cloud isolation architecture.

**Scope:** This artifact verifies the phonon-cooling dynamics model (Eqs. 5–6 in the
paper) using two independent methods:
1. **Analytical closed-form solution** of the cooling ODE;
2. **Independent Lindblad master-equation integration** via the QuTiP `mesolve` solver (optional).

The full four-contour platform (spectral partitioning, compiler anomaly detection, cooling buffers,
Differential-SPC telemetry, `qib` CLI, and live interactive web simulator) is published in the
companion repository **[TurtleShell](https://github.com/Iqumnov/TurtleShell)**
(Zenodo DOI [10.5281/zenodo.24528037](https://doi.org/10.5281/zenodo.24528037) ·
Live demo: [turtleshell.iqumnov.com](https://turtleshell.iqumnov.com)).

## What Is Verified

### Contour 3 — Temporal Laser-Cooling Buffers

**Physical Model:** Doppler laser cooling of shared trapped-ion motional bus modes between
untrusted multi-tenant sessions to quench residual anomalous phonon heating.

**Key Equations:**
- **Eq. (5):** Mean phonon number dynamics: `n̄(τ) = n̄_∞ + (n̄₀ − n̄_∞)·exp(−ητ)`, where `n̄_∞ = ṅ/η`
- **Eq. (6):** Required buffer duration: `τ_b = (1/η)·ln[(n̄₀ − ṅ/η)/(n* − ṅ/η)]` (or `0` when `n̄₀ ≤ n*`)

**Baseline Parameters** (Table 2 in paper):
- `η = 10 s⁻¹` (laser cooling rate)
- `ṅ = 1 phonon/s` (anomalous heating rate)
- `n* = 0.2` (safe inter-tenant residual threshold)

**Result:** At baseline parameters (`n̄₀ = 100`), Eq. (6) yields
**`τ_b = 0.6906754779 s`** (exact `0.1·ln 999`), and the independent QuTiP Lindblad
solver reproduces Eq. (5) with maximum absolute deviation **below `10⁻⁶`**.

## Quick Start

### Requirements

- **Core:** Python 3.9+, NumPy ≥ 1.24, Matplotlib ≥ 3.7
- **Optional (Method B Lindblad verifier):** QuTiP ≥ 4.7 (tested with 4.x and 5.x)
- **Dev / Exact Superoperator Tests:** pytest ≥ 8.0, SciPy ≥ 1.10

### Installation

```bash
git clone https://github.com/Iqumnov/turtleshell-demo.git
cd turtleshell-demo
pip install -r requirements.txt
pip install qutip   # optional independent QuTiP solver
```

### Running the Verification

```bash
python turtleshell_contour3.py --output-dir out
# Useful flags: --skip-plots | --no-qutip | --initial-state {fock,thermal}
```

**Outputs written to `--output-dir` (default: current directory):**
- `contour3_buffer_duration.png` — Fig. 6 (`τ_b(ṅ)` scaling & `ṅ = n*η` asymptote);
- `figure6_data_n10.csv`, `figure6_data_n100.csv`, `figure6_data_n1000.csv` — Fig. 6 datasets for LaTeX/pgfplots;
- `contour3_buffer_dynamics.png` — Fig. 7 (analytical cooling dynamics + QuTiP points);
- `figure7_data.csv` — Fig. 7 analytical curves (`τ`, `n̄_0 = 10, 100, 1000`);
- `figure7_qutip.csv` — QuTiP Lindblad reference curve (emitted when QuTiP is installed);
- Console verification report with strict assertions (`< 10⁻¹²` analytical parity, `< 10⁻⁶` QuTiP parity).

## Reproducibility

This artifact is **fully deterministic**: zero PRNG sampling, bit-for-bit identical CSV exports
verified automatically across runs in CI.

### Control Numbers

| Parameter | Exact Value | Source |
|---|---|---|
| `τ_b (n̄₀ = 100)` | `0.6906754779 s` | Eq. (6), `0.1·ln 999` |
| `τ_b (n̄₀ = 10)` | `0.4595119850 s` | Eq. (6), `0.1·ln 99` |
| `τ_b (n̄₀ = 1000)` | `0.9210240367 s` | Eq. (6), `0.1·ln 9999` |
| `n̄_∞` | `0.1 phonons` | `ṅ/η` |
| `max \|n̄_QuTiP − n̄_analytical\|` | `< 10⁻⁶` | independent Lindblad solve |

### Independent Lindblad Verification (Eq. 2)

Both `qutip_cooling_curve()` and the SciPy superoperator unit test integrate the master equation

```text
dρ/dt = Σ_k [ L_k ρ L_k† − ½ {L_k† L_k, ρ} ]
```

with the collapse operators from Eq. (2) of the paper:
- `L_1 = √η · a` (Doppler laser cooling, contributing `−η·n̄`);
- `L_2 = √ṅ · a` and `L_3 = √ṅ · a†` (symmetric infinite-temperature anomalous heating pair, contributing constant `dn̄/dt = +ṅ` independent of `n̄`).

Starting from the Fock state `|n̄₀ = 100⟩` (`qt.ket2dm(qt.basis(dim, 100))`), the finite-basis truncation error is zero and the QuTiP trajectory matches Eq. (5) within **`10⁻⁶`**.

## Repository Structure

```text
turtleshell-demo/
├── .github/workflows/
│   ├── ci.yml                       # Core & QuTiP CI workflows
│   └── release.yml                  # Automated GitHub Release artifact workflow
├── README.md                        # Bilingual technical documentation (EN / RU)
├── LICENSE                          # MIT License
├── CITATION.cff                     # Machine-readable academic citation
├── pyproject.toml                   # Python packaging & pytest configuration
├── requirements.txt                 # Pinned minimum runtime dependencies
├── turtleshell_contour3.py          # Standalone Contour 3 CLI & numerical verifier
└── tests/
    └── test_contour3.py             # Analytical, SciPy Lindblad, QuTiP, CSV & determinism tests
```

## Testing

```bash
pip install pytest scipy
pytest -v
```

The test suite checks:
1. Exact closed-form formulas for `n̄₀ = 10, 100, 1000` and arbitrary parameter grids `(η, ṅ, n*)`;
2. Monotonicity and clamping `tau_buffer(n̄₀ ≤ n*) == 0.0`;
3. Input validation (`n* ≤ ṅ/η`, `η ≤ 0`, `ṅ < 0`, `τ < 0`, `n̄₀ < 0` raise `ValueError`);
4. Exact finite-Fock SciPy Lindblad superoperator parity (`< 10⁻⁸`) and QuTiP solver parity (`< 10⁻⁶` when installed);
5. Bit-for-bit deterministic CSV generation.

## Limitations & Scope

This repository isolates **only Contour 3** for lightweight standalone reproduction.
For Contours 1–4, multi-platform QPU simulation (IBM Eagle/Heron, Sr-87 lattice, Paul trap),
ROI modeling, and the browser app, use **[Iqumnov/TurtleShell](https://github.com/Iqumnov/TurtleShell)**.

Physical assumptions: Lamb–Dicke linear Doppler cooling, stationary anomalous heating rate `ṅ`,
single motional bus mode (Paper Section 5.3).

## Contact

- **Matvei Igumnov** — `matvei@iqumnov.com` · [iqumnov.com](https://iqumnov.com)

**Affiliation:** Independent Researcher (Quantum Systems & Security)

**Updated:** December 2026 · **Version:** 1.1.0 · **License:** MIT (`LICENSE`)

---

# Русский

**Открытый артефакт численной верификации для статьи: «Черепаший панцирь
(TurtleShell): многоуровневая система изоляции многопользовательских квантовых
информационных систем на основе удерживаемых частиц».**

## Обзор

**TurtleShell Demo** обеспечивает **воспроизводимую численную верификацию** аналитической
модели **Контура 3** (временны́е буферы лазерного охлаждения) многопользовательской
архитектуры изоляции квантовых облаков TurtleShell.

**Область применения:** скрипт проверяет модель динамики охлаждения фононов
(уравнения (5)–(6) статьи) двумя независимыми способами:
1. **Аналитическое решение** ОДУ охлаждения;
2. **Независимое численное интегрирование** уравнения Линдблада в QuTiP (опционально).

Полная четырёхконтурная платформа (спектральное разбиение, детекция аномалий компиляции,
буферы охлаждения, дифференциальная телеметрия SPC, CLI `qib` и интерактивный веб-симулятор)
опубликована в основном репозитории **[TurtleShell](https://github.com/Iqumnov/TurtleShell)**
(Zenodo DOI [10.5281/zenodo.24528037](https://doi.org/10.5281/zenodo.24528037) ·
Живое демо: [turtleshell.iqumnov.com](https://turtleshell.iqumnov.com)).

## Что верифицируется

### Контур 3 — Временны́е буферы лазерного охлаждения

**Физическая модель:** доплеровское лазерное охлаждение общих колебательных мод
захваченных ионов между сеансами разных пользователей для подавления остаточного
фононного возбуждения.

**Ключевые уравнения:**
- **Ур. (5):** динамика среднего числа фононов: `n̄(τ) = n̄_∞ + (n̄₀ − n̄_∞)·exp(−ητ)`, где `n̄_∞ = ṅ/η`
- **Ур. (6):** требуемая длительность буфера: `τ_b = (1/η)·ln[(n̄₀ − ṅ/η)/(n* − ṅ/η)]` (или `0`, если `n̄₀ ≤ n*`)

**Базовые параметры** (Таблица 2 статьи):
- `η = 10 с⁻¹` (скорость лазерного охлаждения)
- `ṅ = 1 фонон/с` (скорость аномального нагрева)
- `n* = 0.2` (порог безопасного сеанса)

**Результат:** при базовых параметрах (`n̄₀ = 100`) аналитическая оценка даёт
**`τ_b = 0.6906754779 с`** (точно `0.1·ln 999`), а независимое решение Линдблада в QuTiP
воспроизводит ур. (5) с максимальным отклонением **менее `10⁻⁶`**.

## Быстрый старт

### Установка и запуск

```bash
git clone https://github.com/Iqumnov/turtleshell-demo.git
cd turtleshell-demo
pip install -r requirements.txt
pip install qutip   # опционально для независимой проверки в QuTiP

python turtleshell_contour3.py --output-dir out
```

**Выходные файлы в `--output-dir`:**
- `contour3_buffer_duration.png` — Рис. 6 (зависимость `τ_b(ṅ)` и асимптота `ṅ = n*η`);
- `figure6_data_n10.csv`, `figure6_data_n100.csv`, `figure6_data_n1000.csv` — CSV-данные для LaTeX/pgfplots;
- `contour3_buffer_dynamics.png` — Рис. 7 (аналитические кривые + точки QuTiP);
- `figure7_data.csv` — воспроизводимые аналитические кривые;
- `figure7_qutip.csv` — опорная кривая QuTiP (при установленном QuTiP);
- Консольный отчёт верификации с жёсткими проверками.

### Контрольные числа и тест-сьют

| Параметр | Точное значение | Источник |
|---|---|---|
| `τ_b (n̄₀ = 100)` | `0.6906754779 с` | Ур. (6), `0.1·ln 999` |
| `τ_b (n̄₀ = 10)` | `0.4595119850 с` | Ур. (6), `0.1·ln 99` |
| `τ_b (n̄₀ = 1000)` | `0.9210240367 с` | Ур. (6), `0.1·ln 9999` |
| `n̄_∞` | `0.1 фонона` | `ṅ/η` |
| `макс. \|n̄_QuTiP − n̄_аналитика\|` | `< 10⁻⁶` | независимый расчёт Линдблада |

```bash
pip install pytest scipy
pytest -v
```

Тесты проверяют точность ур. (5)–(6), монотонность, обработку пограничных случаев (`ValueError` при `n* ≤ ṅ/η`, `0.0` при `n̄₀ ≤ n*`), точное совпадение с численным супероператором Линдблада (`SciPy`, точность `< 10⁻⁸`) и опциональным `QuTiP` (`< 10⁻⁶`), а также побитовый детерминизм экспорта CSV.

## Контакты

- **Матвей Игумнов** — `matvei@iqumnov.com` · [iqumnov.com](https://iqumnov.com)

**Аффилиация:** Независимый исследователь (квантовые системы и информационная безопасность).

**Обновлено:** декабрь 2026 · **Версия:** 1.1.0 · **Лицензия:** MIT (см. `LICENSE`)
