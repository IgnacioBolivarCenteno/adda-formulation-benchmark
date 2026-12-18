# ADDA formulation benchmark: DDA formulations for spheres against Mie theory

An accuracy-versus-cost map of the discrete dipole approximation (DDA) formulations in
[ADDA](https://github.com/adda-team/adda), the open-source light-scattering code, for homogeneous spheres, judged
against exact Mie theory. It bears on [ADDA issue #305](https://github.com/adda-team/adda/issues/305), which
proposes making IGT_SO the default formulation instead of LDR.

**What was measured.** 1003 ADDA runs: spheres at 32 combinations of size parameter x (1 to 15) and refractive
index m (1.05 to 3+0.1i), each on up to six grids from half to 2.8 times ADDA's default, with five formulations.
Each run's extinction efficiency Qext and scattered intensity S11(θ) were compared with Mie theory, and its cost
counted in matrix-vector products.

**Findings, in plain words.**

- On ADDA's default grid, for optically soft spheres (m = 1.05, x ≥ 2), IGT_SO underestimates Qext by about
  2 (kd)^2/24, about 2.9% at x = 7 and 10 (kd is the dipole size in radians of phase, about 0.59 there); LDR's
  error there is a few hundredths of a percent. Full IGT has the same error, so comparing IGT_SO with full IGT
  cannot reveal it.
- Over all 32 points, IGT_SO's default-grid Qext error exceeds LDR's at 23, at about the same cost per run.
- To reach a given accuracy, 25 of the 128 (point, target) cells give a clear-cut cheapest formulation: FCD in 21,
  LDR in 4, IGT_SO in none. IGT_SO is cheaper than LDR in 8 cells, all at m = 3+0.1i and x ≥ 4.
- IGT_SO and full IGT do not differ significantly in Qext, Qabs or S11 in any of the 186 cases where both
  converged.

Qext error at ADDA's default grid, m = 1.05 (`results/default_grid.csv`):

| x (grid, kd) | LDR | FCD | IGT_SO | IGT_SO, `-scat dr` | full IGT |
|---|---|---|---|---|---|
| 7 (24, 0.58) | +0.059% | +0.042% | -2.95% | -1.55% | -2.94% |
| 10 (34, 0.59) | +0.010% | -0.015% | -2.95% | -1.53% | -2.94% |
| 15 (51, 0.59) | -0.007% | -0.033% | -2.76% | -1.34% | -2.75% |

![Qext error against cost for every (x, m) point](results/figures/error_vs_cost_qext.png)

*|Qext error| against cost for every (x, m) point (rows m, columns x); each curve is one formulation over its
grids. The x = 3.9 and 4.1 columns have runs only at m = 2. Runs that did not converge are not drawn, which is
why the x = 15, m = 2 panel is sparse.*

None of this says FCD should be the default: it never converged at x = 15, m = 2 and is 5.7-8.1 times dearer than
LDR at x = 10, m = 1.5. The full report, with every number and its source, is [`docs/analysis.md`](docs/analysis.md).

## Setup

- **ADDA** master commit 8f550a7 (version 1.5.0-alpha3), sequential build with FFTW3 and GCC 16
  ([`docs/build.md`](docs/build.md)).
- **Formulations and their exact flags:**

  | Name | Flags |
  |---|---|
  | LDR (lattice dispersion relation, ADDA's default) | `-pol ldr -int poi -scat dr` |
  | FCD (filtered coupled dipoles) | `-pol fcd -int fcd -scat dr` |
  | IGT_SO (second-order integrated Green's tensor, analytical) | `-pol igt_so -int igt_so -scat igt_so` |
  | IGT3 (Green's tensor integrated up to 3 dipole sizes) | `-pol igt_so -int igt 3 5 -scat igt_so` |
  | IGT (full integrated Green's tensor) | `-pol igt_so -int igt 1e6 5 -scat igt_so` |

  IGT_SO_dr, IGT3_dr and IGT_dr are the last three with `-scat dr`, derived exactly from the same runs (Qext
  divided by eta, S11 by eta^2, eta = 1 - (kd)^2/24).
- **Every run:** `-shape sphere -lambda 6.283185307179586 -eq_rad <x> -grid <nD> -m <Re m> <Im m> -iter qmr -eps 6
  -init_field zero -ntheta 180 -maxiter 50000 -sym auto`. The exact command of each run is in `results/runs.csv`
  (column `args`) and `scripts/grid.json`.
- **Points:** x = 1, 2, 4, 7, 10, 15 with m = 1.05, 1.33, 1.5, 2, 3+0.1i, plus x = 3.9 and 4.1 at m = 2.
- **Grids** (dipoles per diameter): up to six levels, round(nD_def 2^((j-2)/2)) for j = 0..5, where nD_def =
  max(ceil(10|m|x/π), 16) is the grid ADDA picks by default, so level 2 is what a default user gets. In dipoles per
  wavelength in vacuum (dpl) the default is 10|m|.
- **Errors** are against Mie theory from two independent codes; **cost** (cost_hw) is (products to reach ADDA's
  default residual 1e-5, plus the initialization in products) times F log2 F, with F the FFT size.
- **Machine:** an Apple M4 laptop, up to eight runs at once, from 2026-11-07 to 2026-11-11.

The full design is [`docs/design.md`](docs/design.md); the Mie reference and ADDA's conventions are
[`docs/mie-reference.md`](docs/mie-reference.md); the literature and the fairness rules are
[`docs/literature.md`](docs/literature.md).

## Main results

1. **Accuracy at the default grid** ([report, section 1](docs/analysis.md#1-accuracy-at-addas-default-grid)).
   IGT_SO is less accurate than LDR at most points for the same cost per run; the loss is at m ≤ 1.5. At m ≥ 2
   the two are about at parity, and at m = 3+0.1i, x ≥ 4 IGT_SO is ahead in Qext. At m = 1.05 and x ≥ 2 its
   error is a median -1.97 (kd)^2/24 (-0.99 with `-scat dr`), against LDR's +0.05.
2. **Cost to reach a target** ([section 2](docs/analysis.md#2-cost-to-reach-a-target)). Targets: Qext error 1%
   and 0.1%, S11 L2 error 0.1 and 0.01. 95 of the 128 cells have a winner; 25 are clear-cut (no tie, no missing
   or non-converged run, no sharp resonance, no rise of the error on a finer grid that changes the cost): FCD 21,
   LDR 4. At m ≤ 1.33, IGT_SO is dearer than LDR in all 32 comparisons the data decide (median 16.5 times).
3. **IGT_SO against full IGT** ([section 3](docs/analysis.md#3-igt_so-against-full-igt)). No significant
   difference in Qext, Qabs or S11 on 186 cases; full IGT's initialization costs a median of about 370 products.
4. **Iterations** ([section 4](docs/analysis.md#4-iterations-and-initialization)). On the same grid IGT_SO needs
   about as many products as LDR, so its extra cost comes from the finer grid it needs.
5. **Convergence** ([sections 5 and 6](docs/analysis.md#5-the-10-runs-that-did-not-converge-and-the-resonance-check)).
   10 runs, all at x = 15, m = 2, hit the 50,000-iteration cap; a link to the sharp Mie resonances there is
   plausible but not shown. At x = 15, m = 3+0.1i, FCD needed 5.6 times LDR's products to 1e-5 on the finest grid
   (one run).

## Limits

- Spheres with cubical dipoles only; nothing on rectangular voxels, where the ADDA maintainer has said the change
  of default matters most.
- x ≤ 15; one build, one machine and one solver (QMR). The product count is machine-independent; the
  initialization part of the cost is not, hence a near-tie rule.
- The x = 15, m = 2 corner is provisional: 6 planned runs there were not made and 10 of the 19 made did not
  converge.
- Errors come from the `-eps 6` solutions; `-eps 5` errors were not measured.
- Some numbers in the report come from check scripts that are not included (they are marked there).

## How to reproduce

Requirements: macOS on Apple Silicon with Homebrew's `python3`, `gcc-16`, `gfortran-16`, `g++-16`, `gmake` and
`fftw` (the scripts install nothing system-wide).

```sh
python3 -m venv .venv
.venv/bin/pip install --only-binary=:all: -r requirements.txt
.venv/bin/python -B -m unittest discover -s scripts/tests -v   # 39 tests; no ADDA needed
```

**From the included tables** (no ADDA needed): every table in `results/` can be read directly;
`python3 scripts/run_grid.py --status` summarizes the runs; `.venv/bin/python scripts/make_grid.py --out <file>
--dry-out <file> --plan <file>` regenerates `scripts/grid.json`, `grid_dryrun.json` and `grid_plan.csv`;
`scripts/mie_ref.py` and `scripts/mie_benchmarks.py` regenerate `results/mie_ref/` (commands in
`docs/mie-reference.md`).

**From scratch** (needs ADDA; the 1003 runs made here took 284.9 CPU hours, and the six left out would add about
220):

```sh
scripts/build_adda.sh          # clones ADDA, builds master 8f550a7 into bin/adda (docs/build.md)
scripts/postbuild_check.sh     # version, dry run, Mie convention and memory checks; under a minute
caffeinate -i python3 scripts/run_grid.py --deadline <ISO time> [--max-parallel 8] [--skip 'main-x15_m2-']
python3 scripts/run_grid.py --status       # progress; the same run command resumes
.venv/bin/python scripts/analyze.py        # errors, costs, figures and summary.md into results/
```

`scripts/analyze.py` reads `results/runs.csv` **and** each run's raw ADDA output in `runs/<id>/out` (about
165 MB, 7,643 files), which is not in this repository; without it the script stops with a message. On the raw
output of this study it reproduces the tables, `summary.md` and the figures in `results/` byte for byte, in about
5 s. `scripts/run_grid.py` stops with a message if `bin/adda` is missing. `scripts/tests/mock_adda.py` stands in
for ADDA to test the pipeline (`docs/design.md`, section 11); its numbers are not results.

## Repository layout

| Path | What it holds |
|---|---|
| `docs/analysis.md` | The report: every finding, with its source |
| `docs/design.md`, `docs/build.md`, `docs/mie-reference.md`, `docs/literature.md` | Design of the run, ADDA build, Mie reference and conventions, literature and fairness rules |
| `results/runs.csv` | One row per run attempt: command, iterations, products, timings, Qext, Qabs |
| `results/errors.csv`, `cost_to_target.csv`, `cheapest.csv`, `default_grid.csv`, `validation.csv`, `summary.md` | The tables of `scripts/analyze.py` (column meanings in its docstring and `docs/design.md`, section 10) |
| `results/figures/` | Qext and S11 error against cost; the cheapest-formulation map (see the note below) |
| `results/mie_ref/` | Mie cross-check of the two codes and the published benchmarks |
| `scripts/` | Build, grid, driver, analysis and Mie code; `scripts/tests/` the unit tests and the ADDA stand-in |

`results/figures/cheapest_formulation.png` does not mark nonmonotone cells (where the error rises again on a finer
grid and the winner depends on the interpolation rule), so four wins of the IGT family look cleaner there than
they are; `results/cheapest.csv` has the `nonmonotone` column, and `docs/analysis.md`, section 2, discusses the four.

## Status

Finished on 2026-11-16. It has not been reviewed by the ADDA maintainers or by anyone else outside this project.

## Use of AI

The runs, code and checks were made by AI agents (Claude, by Anthropic) under my direction and cross-checked by
separately written programs.

## Licence

- Code (`scripts/`): MIT, see [`LICENSE`](LICENSE).
- Text, tables and figures (`docs/`, `results/`, this README): CC BY 4.0, see
  [`LICENSE-CC-BY-4.0.txt`](LICENSE-CC-BY-4.0.txt).
- ADDA itself is GPL-3 software by its authors and is not included; `scripts/build_adda.sh` downloads it from its
  official repository.

## How to cite

See [`CITATION.cff`](CITATION.cff): Ignacio Bolívar Centeno, *ADDA formulation benchmark: DDA formulations for
homogeneous spheres against Mie theory* (2026), https://github.com/IgnacioBolivarCenteno/adda-formulation-benchmark.
