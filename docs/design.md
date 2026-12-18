# Run design: DDA formulations for spheres (ADDA issue #305)

The design of the grid run, written on 2026-11-06 before ADDA was built, with the section "How the run went" at the
end recording where the run departed from it. The per-run plan (grid, |m|kd, predicted time and RAM) is
`scripts/grid_plan.csv`; every run's exact command line is in `scripts/grid.json` and `results/runs.csv`. The rules
R1 to R14 cited below are defined in `docs/literature.md`, section 3.

## 1. What it measures, and what it does not

It measures, for homogeneous spheres with size parameter x from 1 to 15 and refractive index m from
1.05 to 3+0.1i, the error against exact Mie results of five ADDA formulations (plus three exactly
derived variants) as a function of computational cost, from one build, one solver and one machine.

It does not cover:

- rectangular voxels, where Yurkin's comment of 2021-12-02 on the issue says the change of default matters most;
- shapes other than spheres (the staircase error of a sphere is common to all formulations and may
  hide differences that cubes would show);
- other machines or solvers (results hold for this M4 and QMR only, rule R13);
- grids that need more than 8 GB: four (x, m, grid) points are not in the grid at all (section 3).

## 2. Formulations and flags

| Name | Flags | Note |
|---|---|---|
| LDR | `-pol ldr -int poi -scat dr` | current default |
| FCD | `-pol fcd -int fcd -scat dr` | both FCD flags together (Yurkin, adda-discuss 2025-05-02); needs dpl > 2, here dpl is 5 or more |
| IGT_SO | `-pol igt_so -int igt_so -scat igt_so` | analytical IGT_SO of PR #299 (master only), the formulation issue #305 proposes as the default; run with the `-scat` that `doc/history` names with it |
| IGT3 | `-pol igt_so -int igt 3 5 -scat igt_so` | IGT integrated up to 3 dipole sizes, point dipoles beyond (manual: 1 to 3) |
| IGT | `-pol igt_so -int igt 1e6 5 -scat igt_so` | full IGT: a limit of 1e6 dipole sizes is no limit; `-pol igt_so` as Yurkin advises for full IGT |
| IGT_SO_dr, IGT3_dr, IGT_dr | derived, not run | the same three with `-scat dr`; IGT_SO_dr is the triple as Yurkin writes it in 2026 (no `-scat`) |

The issue does not say which `-scat` goes with IGT_SO, so neither variant is called "the proposed
default": every table shows IGT_SO and IGT_SO_dr side by side.

Identical for every run (rule R2): `-shape sphere -lambda 6.283185307179586 -eq_rad <x> -grid <nD>
-m <Re m> <Im m> -iter qmr -eps 6 -init_field zero -ntheta 180 -maxiter 50000 -sym auto`, volume
correction on (ADDA's default). The IGT integration precision is written as 5 because by default it
follows `-eps`, which is 6 here; 5 is what a user with default settings gets.

The flags were checked against the option parser of master 8f550a7 (`src/param.c`: help and parsers of `-int`,
`-pol`, `-scat`, `-sym`, `-init_field`; `src/make_particle.c` lines 2415-2416 for the FCD condition). The driver's
preflight passes every distinct flag set through `adda -prognosis` before the first run and skips (and logs) any
formulation the build refuses, for example full IGT if Fortran were missing; the build used here accepted all five.

**Why the `-scat dr` variants need no runs of their own.** In `src/crosssec.c` (lines 502-516, 587,
812-834, 859-870), for cubical voxels, a plane wave and free space, `-scat igt_so` multiplies the
scattering amplitude by eta = 1 - (kd)^2/24 for every direction, so Cext by eta and the Mueller
matrix by eta^2, and leaves Cabs as `-scat dr` computes it; `ScatRelation` is used nowhere else. The
solution is identical, so Qext(dr) = Qext(igt_so)/eta and S(dr) = S(igt_so)/eta^2 exactly, with
kd = x (4 pi/(3N))^(1/3) from the dipole count. This avoids three extra runs per grid point. Three explicit
`-scat dr` runs in the validation block test the relation; if any pair differs by more than 1e-8,
`analyze.py` stops deriving and says so. At ADDA's default grid the factor eta moves Qext by
0.2% (m = 3) to 1.5% (m = 1.05), as large as the errors compared (`docs/literature.md`, section 5).

No formulation gets its own solver or `-scat` beyond these: FCD uses Draine's formulas in ADDA's
documentation and in the cross-code paper's command line (arXiv:2603.02871), and the IGT family uses
`-scat igt_so` as the release history defines it, with the `dr` variant derived.

## 3. Discretization: what "dipoles per wavelength" means here

ADDA's `-dpl` counts dipoles per wavelength **in vacuum**, so at a fixed `-dpl` the grid does not
depend on m. This study sets the grid directly with `-grid nD` (dipoles per sphere diameter) and
reports for every run y = |m| k d, with d the volume-corrected dipole size (kd = x (4 pi/(3N))^(1/3),
N the number of dipoles), the dipoles per internal wavelength n = 2 pi / y, and the vacuum dpl that
the log prints.

Six grids per (x, m): nD_j = round(nD_def 2^((j-2)/2)), j = 0..5, at least 8, where nD_def is the
grid ADDA chooses itself for `-eq_rad x` without `-grid` or `-dpl` (max(ceil(10 |m| x / pi), 16),
`make_particle.c` lines 2015-2018). So level 2 is exactly what a default user gets (rule R9), and for
larger particles the levels are n = 5, 7, 10, 14, 20 and 28 dipoles per internal wavelength
(y from 1.26 to 0.22). For small particles ADDA's minimum grid of 16 sets the default, and the
levels refine the shape instead (x = 1, m = 1.05: y from 0.26 to 0.047).

| x | m | grids nD, levels 0 to 5 | y = \|m\|kd | default nD |
|---|---|---|---|---|
| 1 | all five m | 8, 11, 16, 23, 32, 45 | 0.26 to 0.047 (m 1.05) ... 0.74 to 0.13 (m 3+0.1i) | 16 |
| 2 | 1.05, 1.33, 1.5, 2 | 8, 11, 16, 23, 32, 45 | 0.52 to 0.093 (m 1.05) ... 0.99 to 0.18 (m 2) | 16 |
| 2 | 3+0.1i | 10, 14, 20, 28, 40, 57 | 1.18 to 0.21 | 20 |
| 4 | 1.05 | 8, 11, 16, 23, 32, 45 | 1.03 to 0.19 | 16 |
| 4 | 1.33 | 8, 12, 17, 24, 34, 48 | 1.31 to 0.22 | 17 |
| 4 | 1.5 | 10, 14, 20, 28, 40, 57 | 1.18 to 0.21 | 20 |
| 4 | 2 | 13, 18, 26, 37, 52, 74 | 1.22 to 0.22 | 26 |
| 4 | 3+0.1i | 20, 28, 39, 55, 78, 110 | 1.20 to 0.22 | 39 |
| 3.9, 4.1 | 2 | 12 to 71; 14 to 76 | 1.30 to 0.22 | 25; 27 |
| 7 | 1.05, 1.33, 1.5 | 12 to 68; 15 to 85; 17 to 96 | about 1.23 to 0.22 | 24; 30; 34 |
| 7 | 2; 3+0.1i | 22 to 127; 34 to 190 | about 1.25 to 0.22 | 45; 67 |
| 10 | 1.05, 1.33, 1.5 | 17 to 96; 22 to 122; 24 to 136 | about 1.24 to 0.22 | 34; 43; 48 |
| 10 | 2; 3+0.1i | 32 to 181; 48 to 192 (grid 272 over 8 GB) | 1.25 to 0.22; 1.25 to 0.31 | 64; 96 |
| 15 | 1.05, 1.33, 1.5 | 26 to 144; 32 to 181; 36 to 204 | about 1.23 to 0.22 | 51; 64; 72 |
| 15 | 2; 3+0.1i | 48 to 192 (272 over 8 GB); 72 to 204 (288, 407 over 8 GB) | 1.25 to 0.31; 1.25 to 0.44 | 96; 144 |

Every run's own y, n, N and FFT grid are in `scripts/grid_plan.csv` and in the run's row of `results/runs.csv`.

The two neighbours x = 3.9 and 4.1 at m = 2 are there because x = 4, m = 2 sits among narrow
resonances (a 0.5% change of x changes Qext by 8%); they show whether the ranking of the
formulations survives a 2.5% change of size. `analyze.py` also reports, for every (x, m), the
curvature of ln Qext against ln x from Mie as a resonance indicator (it is above 1000 for m = 2 at
x = 4, 10 and 15, and below 3 for m = 1.05); results at such points need care (Zhu, Liu and Yurkin
2019).

## 4. Validation first (block 0: 25 runs)

1. **Reproduction** of Yurkin, Maltsev and Hoekstra, JOSA A 23, 2592 (2006), Table 1 (`docs/literature.md`,
   section 4): LDR, `-eps 8`, m = 1.5, x = 1.5 on grids 16, 32, 64, 128 and x = 5 on grids 64, 128.
   Pass: the dipole counts are 2176, 17256, 137376 and 1099136; the Mie Qext rounds to the published
   0.753 and 3.928 (it is 0.752818 and 3.927827); for the five points with grid 32 or more, the
   error of Qext is positive and within 10% of the published 9.0e-4, 6.8e-4, 4.0e-4, 1.5e-3 and
   5.5e-4. The grid 16 point (published -2.4e-4, near a zero crossing) is reported, not graded.
2. **Mie end to end**: LDR at x = 1 for m = 1.05 and 3+0.1i on all six grids (8 to 45): the Qext
   error must fall below 5% on the finest grid and be smaller there than on the coarsest; the S11
   error (L2 norm over the angle grid) is checked the same way, against a bound of 10%.
3. **`-scat dr` pairs**: IGT_SO at (x 1, m 3+0.1i, grid 16) and (x 2, m 1.5, grid 16) and full IGT
   at (x 1, m 1.05, grid 16), each run with both `-scat` choices: Qext, Qabs and S11 must follow the
   eta relation to 1e-8.
4. **Conventions**: one LDR run (x 4, m 1.5, grid 20) with `-scat_matr both`: the amplitude S1 must
   agree with Mie to 10% of its maximum, as `scripts/check_adda_convention.py` measures it.

`scripts/grid.json` carries the Mie S11 and S1 of these points on ADDA's angle grid, so the driver
evaluates all of this with the standard library when block 0 is done, and writes
`runs/validation_gate.json` and one line "validation gate: ...; reproduction of the 2006 LDR errors:
..." in `runs/driver.log`. The results of these checks on the real run are in `results/validation.csv` and at the
top of `results/summary.md` (reproduction: PASS).

**Hard failures stop the run**: a validation run that does not finish cleanly, a wrong dipole count
or size parameter, a reproduction error above 1% (a broken pipeline, not a subtle mismatch), Mie
values that do not round as published, or a finest end-to-end Qext error above 5%. **Soft failures
are logged and the run continues**: the published values missed by more than 10% or with the wrong
sign, an end-to-end error that does not shrink, an S11 or S1 comparison out of bounds (they concern
the analysis of stored output, which can be redone), a `-scat dr` pair that disagrees, a
validation run skipped because the build refuses its formulation.

The reproduction result is the first line of `results/summary.md`, and no result of the grid is meant to be used
while it says anything other than PASS. A miss would be traced first to the Mie reference, the volume correction,
the discretization or the normalization (`docs/literature.md`, section 4), starting with the signs read from
Fig. 2(b).

## 5. Serial calibration (block 1: 39 runs)

Thirteen main-grid points, each run three times, one at a time with nothing else running: LDR at
m = 1.05 on grids 16, 24, 32, 48, 68, 96 and 144 (few iterations, so mostly setup and products), full
IGT on grids 16, 32 and 48 (its integration cost), and FCD, IGT_SO and IGT3 on grid 48 (their
D-matrix cost). They give the time of one matrix-vector product on one cool performance core for each
grid size (the reference for the calibrated cost, section 8), the spread of timings (rule R7:
coefficient of variation, flagged above 5%, graded only for runs of 0.1 s or more because ADDA prints
times to 0.1 ms), and repeatability (rule R12: Qext equal to the main-grid copy to 1e-8). R12 is not
tested at 1e-10 because ADDA plans its FFTs with FFTW_MEASURE (`src/fft.c` line 63): a repeat may get
another plan and round differently, so differences up to the solver tolerance are not a pipeline
error.

## 6. The grid and its order (blocks 2 and 3)

- 32 (x, m) points: x in {1, 2, 4, 7, 10, 15} times m in {1.05, 1.33, 1.5, 2, 3+0.1i}, plus x = 3.9 and 4.1
  at m = 2.
- Six grids each, minus four over the RAM cap: 188 (x, m, grid) groups, times five formulations:
  940 runs (15 of them already run in block 0).
- 20 runs with `-Csca` (x 4 and 10, m 1.5 and 3+0.1i, default grid, all five formulations): the
  integrated Qsca against Qext - Qabs, the optical-theorem check of ADDA issue #148. They are sorted with
  the main grid at twice their predicted cost, so they come late. ADDA's own estimate of the
  integration error (`log_int_Csca-Y`) is recorded with each, and a discrepancy counts only where it
  is at least ten times that estimate.

In all, 1009 planned runs.

**Order.** Block 0, the gate, block 1, then groups in increasing predicted cost. A group is all five
formulations at one (x, m, grid), started together in a fixed shuffled order (rule R7), so a stop
never leaves a group with some formulations and not others except the one in progress. Because cost
grows with the grid for a fixed (x, m), a stop at any time leaves, for every (x, m), the coarsest
grids up to some level: a usable error-against-cost map that a later session extends. After every
finished run the remaining groups are re-sorted with the refined predictions.

## 7. Budget and predictions

Limits enforced by the driver (defaults; section "How the run went" gives the values used): at most 4 concurrent
single-threaded runs (2 while the Mac is in use), all under `nice -n 10`; the sum of the predicted RAM of the runs
in memory under 8 GB (7629 MiB), each prediction being ADDA's `-prognosis` "Total memory usage" times 1.2 plus
30 MiB; no start unless the run is predicted to end 3 minutes before the stop time (`--deadline`, default 06:58
UTC); every run still going at the stop time stopped and recorded as cut; a timeout at 10 times the predicted
time, and never before 300 s. The timeout is that loose on purpose: the iteration prior may be off by a factor of
10 for m = 2 and 3+0.1i, and the stop time bounds every run anyway; a timeout only guards against a run that
blocks a slot for hours.

The predicted cost of the whole grid was about 342 core-hours, dominated by m = 2 at x = 10 and 15 (the run used
284.9 CPU hours for the 1003 runs it made; `docs/analysis.md`, section 5). The same command resumes an interrupted
grid: it skips runs that are ok, not converged or failed, reruns runs that were cut or never started, and reruns
a timed-out run once its refined prediction asks for a longer limit than the one that stopped it (at most three
attempts in all; `--retry-timeout` and `--retry-failed` force the others).

**How good the predictions are.** They were not calibrated on ADDA before the run. RAM: the model's replica of
ADDA's bookkeeping (`scripts/adda_model.py`) reproduces both sphere logs in ADDA's repository exactly, the
preflight replaces it with `-prognosis` for every grid size, and the driver raises it if a measured resident size
exceeds it. Time per matrix-vector product: from a 3D FFTW benchmark on the same M4 (a separate program, not
included) and ADDA's sample log, probably within a factor of 2. Iterations: from Yurkin et al. 2007, Table 1
(x = 20) scaled to smaller x and anchored on ADDA's sample log; probably within a factor of 3 for m up to 1.5, and
only within a factor of about 10 for m = 2 and 3+0.1i (there is no published count for the absorbing case). Full
IGT's integration prior (50 microseconds per cubature) is probably 2 to 4 times low; the serial IGT runs on grids
16, 32 and 48 calibrate it early. The driver corrects itself as the run goes: the time per product comes from
finished runs of the nearest FFT size, the iteration count from the coarser grid of the same (x, m, formulation),
the D-matrix time from finished runs of the same formulation. A run stopped by a timeout or a cut gives lower
bounds that only raise predictions: on its own CPU time, on the iterations of its (x, m, formulation) if it wrote
residuals, and otherwise on the time before the first iteration of every run of the same interaction kind (scaled
with grid^3, the number of D-matrix elements full IGT integrates).

## 8. Cost measures, and the performance and efficiency cores

Recorded for every run (`results/runs.csv`, one row per finished run): wall time from the driver
(exact, from `os.wait4`), the child's CPU time (user plus system) and peak resident size from its
rusage, ADDA's own timing lines (wall and processor time by phase), iterations, matrix-vector
products, the iterations needed to reach the default 1e-5 (from the `RE_` history), how far a stopped
run got, the FFT grid, the dipole count, ADDA's memory figures, the number of Green's tensor
integration warnings, plus whether the Mac was in use and how many runs shared the machine.

`analyze.py` computes three costs (rule R13: valid for this grid and this machine only):

- **cost_hw** = (products to reach 1e-5 + the formulation's initialization expressed in products of
  the same run) times F log2 F, F the FFT grid size. The products are counted to 1e-5 because that is
  what a default user pays (with `-init_field zero` QMR makes one product per iteration), while the
  errors come from the `-eps 6` solution of the same run. It does not depend on which core a run
  landed on, and it is the axis of the maps.
- **cost_cal**, the same count times the per-product time measured in the serial calibration block:
  seconds of a cool performance core, without the effects of efficiency cores, contention or thermal
  throttling (the machine is a fanless MacBook Air).
- **cpu_form**, ADDA's processor time for init interaction, init Dmatrix and internal fields; reported, not used
  for the maps, because macOS moves processes between the 4 performance and 6 efficiency cores and cannot pin
  them.

ADDA prints times to 0.1 ms. When a run's products took under 10 ms in total, its initialization is
expressed in units of the calibrated per-product time instead of its own; an initialization under
1 ms is flagged `init_mv_coarse`.

A run whose per-product time is more than 1.5 times the serial reference is flagged `slow_core`;
`summary.md` gives the median ratio to the reference by hour, and the driver logs the
thermal state (`pmset -g therm`, read only) every 10 minutes, so contention and throttling can be told
apart from the formulations.

## 9. The driver (`scripts/run_grid.py`, standard library only)

- Reads `scripts/grid.json`; every run gets `runs/<id>/` with `cmd.txt` (the exact command, as run
  and as it would be typed from the project folder), ADDA's output in `out/`, stdout,
  stderr and `run.json`.
- Runs ADDA under `nice -n 10`; at most `--max-parallel` at once, at most `--user-parallel` while the Mac is in use
  (HID idle time under 300 s from `ioreg -c IOHIDSystem`, checked every 5 s): extra runs are paused with SIGSTOP and
  resumed with SIGCONT, and the paused time is excluded from timeouts and recorded.
- Keeps the summed predicted RAM under the cap; starts nothing predicted to end after the start limit; stops
  and records as cut whatever is running at the stop time; times a run out after 10 times its prediction
  (at least 300 s).
- No ADDA run outlives its driver. SIGINT, SIGTERM or SIGHUP to the driver cut the running runs and
  record them; an error inside the driver stops them (SIGTERM, then SIGKILL) before it exits; and
  because a driver killed outright (SIGKILL, power loss) cannot clean up, each run's pid and start time
  stay in `runs/<id>/pid` until its row is written, and the next driver stops any such run that is
  still alive before it starts anything. ADDA runs stay in the driver's process group.
- Resumable: see section 7. Old folders of rerun runs are kept in `runs/_attempts/`.
- A run whose output cannot be parsed is recorded as failed instead of stopping the grid.
- A run predicted to end after the start limit is held, and reconsidered after every finished run
  as the predictions improve.
- `--skip <pattern>` leaves out the runs whose id contains the pattern (it refuses a pattern that matches a
  validation run).
- Appends one row per finished run to `results/runs.csv` (fsync after each row), logs to
  `runs/driver.log`, and prints one summary line at the end. Options: `--deadline` (`06:58`,
  `+20m` or an ISO time), `--dry-run`, `--status`, `--retry-failed`, `--retry-timeout`,
  `--timeout-factor`, `--timeout-floor`, `--no-gate`, `--skip`.
- Writes the environment (macOS version, CPU, `adda -V`, binary and grid checksums) to
  `runs/driver_env.txt`.

## 10. The analysis (`scripts/analyze.py`)

For every run: Mie at the same x and m on ADDA's exact angle grid (`scripts/mie_bh.py` as the
reference, miepython as the check, their difference recorded); signed and absolute Qext error; Qabs
error (absorbing m) or |Qabs|/Qext (real m); g from S11 by the same quadrature on both sides; the
L2, maximum and RMS errors of S11. Errors below 1e-5 are below the solver tolerance and are not
resolved.

**Cost to reach a target error** (|Qext error| 1e-2 and 1e-3, S11 L2 error 0.1 and 0.01), per
(x, m, formulation), from its grid levels. The signed Qext error can cross zero along the grid (the
reproduction case itself goes from -2.4e-4 at grid 16 to +9.0e-4 at grid 32), so the first level
below a target is not a safe answer. Three costs are kept: `cost_envelope`, the log-log
interpolation of the running maximum of the error over finer levels (a level counts only if no finer
level rises above the target again), used for the maps and every ratio to LDR; `cost_conservative`,
the cost of the coarsest level from which every finer level stays below the target; and
`cost_first_crossing`, the optimistic first crossing, kept for comparison (`nonmonotone` marks curves
where it differs). The flags of the cheapest-formulation map are defined in the docstring of `analyze.py` and in
`docs/analysis.md`, section 2.

**Full IGT with integration warnings.** ADDA logs a warning for every D-matrix element whose cubature
misses its precision (`src/interaction.c` lines 617-622; ADDA issue #252 reports such failures at
distances much smaller than the wavelength). The count is kept per run (`n_igt_fail`); such points
are drawn with a cross on the maps, counted per formulation in `summary.md`, and their curves are left
out of the cheapest-formulation map and of any IGT_SO-versus-IGT statement. No run of the grid logged one.

Outputs in `results/`:

- `errors.csv`: one row per run and derived variant (errors, costs and their bases, timing flags,
  warnings, dipoles and symmetry);
- `cost_to_target.csv`: the three costs, the ratios to LDR (envelope and conservative), the number of
  grid levels, IGT warnings and sign changes of the Qext error per curve;
- `cheapest.csv`: the cheapest formulation per (x, m, target) under the envelope rule and under the
  strict rule, the ratios to LDR, and whether the two rules agree;
- `default_grid.csv`: the formulations at ADDA's default grid as ratios to LDR (rule R9);
- `validation.csv`: reproduction, end to end (Qext and S11), conventions, R12, R7, R14 (every
  formulation of a group with the same dipole count and symmetry, and the expected count), Mie codes;
- `summary.md`: a digest whose first line is the reproduction result, followed by the `-scat` note,
  the cost basis, how robust the cheapest-formulation map is, the IGT warnings, R14, the timing
  drift, the optical-theorem resolution and the checks;
- figures: error against cost for each (x, m), one panel each, for Qext and S11, and the cheapest
  formulation per target over (x, m), with marks where the strict rule picks another winner (`*`) or
  where a curve with IGT warnings would have been cheaper (`!`). The map does not mark nonmonotone cells.

## 11. Testing without ADDA

`scripts/tests/mock_adda.py` stands in for ADDA: it accepts the same options, writes `log`, `CrossSec-Y`,
`mueller`, `ampl` and `log_int_Csca-Y` in ADDA's format (Mie values plus made-up errors, marked as such in every
file; full IGT on grid 8 also logs two Green's tensor integration warnings), answers `-V` and `-prognosis`, and
sleeps instead of computing. Its numbers are not results. A dry run of the whole pipeline with it:

```
rm -rf runs/dryrun
MOCK_ADDA_SLEEP=0.5 python3 scripts/run_grid.py --dry-run --adda ".venv/bin/python scripts/tests/mock_adda.py"
.venv/bin/python scripts/analyze.py --csv runs/dryrun/results/runs.csv --runs-dir runs/dryrun \
    --grid scripts/grid_dryrun.json --out runs/dryrun/results
```

The dry grid (28 runs) includes an end-to-end pair and a convention run, so every gate check is exercised.
`scripts/postbuild_check.sh` also runs with the mock in place of ADDA (see its header). The unit tests in
`scripts/tests/` cover the cost-to-target rules, the derived `-scat dr` rows, the flags of the map, an end-to-end
pass of `analyze.py` on synthetic output, and the driver's memory and timing model. The driver's failure paths (a
driver killed with SIGKILL while four runs were going, an exception inside the driver, a build that refuses
`-int igt`, runs that time out before writing a residual, runs cut at the deadline and resumed, SIGINT and SIGTERM,
the RAM cap, pausing while the Mac is in use) were tested with the mock in scratch folders by scripts that are not
included.

**ADDA against Mie on real ADDA output.** The driver's parsers, `analyze.py` and
`scripts/check_adda_convention.py` were run on the output shipped in ADDA's repository
(`sample/run000_sphere_g16_m1.5`, v1.4.0: LDR, x = 3.367, m = 1.5, grid 16, y = 0.63): Qext error
-0.428%, S11 L2 error 0.26%, largest pointwise S11 error 8.1% at 78 degrees (where S11 is 2% of its
maximum), S11(0) ratio 1.0003, the signs of S12, S33 and S34 as Mie at 97%, 100% and 95% of the angles,
the two Mie codes 2e-16 apart; the error matches Fig. 2(b) of the 2006 paper (kD = 3 at y = 0.56:
-0.41%). Every field of that log and of two v1.5.0-alpha logs (`misc/parse_log/run1`, `run2`) parses.

## 12. Before a run

1. `scripts/build_adda.sh` (gmake -j2 at nice 10; not `/usr/bin/make`, see `docs/build.md`).
2. `scripts/postbuild_check.sh`, which stops at the first failure: `bin/adda -V` shows 1.5.0-alpha3;
   the dry run with the real binary does not fail its gate (warnings are printed for a look) and its
   analysis runs; the convention check of `docs/mie-reference.md` (Qext within 5% and S1 within 10% of Mie);
   one `/usr/bin/time -l` run on grid 64 whose peak resident size stays within the driver's RAM rule.
3. The Mac stays on power with the lid open; the launch command holds a sleep assertion with
   `caffeinate -i` for as long as the driver runs (no setting is changed).

Then, from the project folder: `caffeinate -i python3 scripts/run_grid.py` (with the options of the next
section to repeat this run). Progress at any time: `python3 scripts/run_grid.py --status` or `tail runs/driver.log`;
the gate result is in `runs/validation_gate.json`. Afterwards: `.venv/bin/python scripts/analyze.py`. A
restart after the driver stopped for any reason uses the same command; it stops leftovers of a dead driver
itself (`pgrep -fl bin/adda` shows them by hand).

## How the run went

- **Build.** ADDA master 8f550a7 was built on 2026-11-07 at 02:09 UTC with `scripts/build_adda.sh` (`docs/build.md`).
- **Sessions.** The driver ran in five sessions from 2026-11-07 02:12 UTC to 2026-11-11 20:41 UTC. The first
  (`--max-parallel 8 --user-parallel 8`, stop time 2026-11-09 06:58 UTC) ran up to eight jobs at once on the 10
  cores instead of the design's 4, so per-product times include shared cores and memory bandwidth: 582 runs ran at
  least 1.5 times slower per product than the serial reference (`results/summary.md`; `max_concurrent` and
  `slow_core` in the tables). The second session (from 2026-11-09 04:16 UTC) allowed up to eight jobs under a
  10 GB cap and the last three two at a time under the 8 GB cap; the 13 runs made after the first session ran one
  or two at a time (`docs/analysis.md`, section 6). `cost_hw`, the axis of the maps, counts products and does not depend on this; its initialization part does,
  which is why the map has a near-tie rule (`docs/analysis.md`, section 2).
- **Runs left out.** From 2026-11-09 12:47 UTC the driver ran with `--skip 'main-x15_m2-'`, which left out the
  six runs at x = 15, m = 2 not yet made (FCD on grid 136 and all five formulations on grid 192): about 220 CPU
  hours, and most would not have converged (`docs/analysis.md`, section 6). The driver in this repository is the
  version of those last three sessions, with `--skip` and timing predictions matched to the load; the first two ran
  a version without them. The two differ only in scheduling, not in the command lines of the runs.
- **Result.** 1003 of the 1009 planned runs were made: 993 converged and 10, all at x = 15, m = 2, stopped at the
  50,000-iteration cap. Four runs have a first attempt that timed out or was cut, and their second attempt is used.
  The rule R3 fallback (rerunning a failed point with another solver) was not used.
