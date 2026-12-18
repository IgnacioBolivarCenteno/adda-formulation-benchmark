# Analysis of the grid run of 2026-11-07 to 2026-11-11

What the grid run says about ADDA issue #305 (https://github.com/adda-team/adda/issues/305): should IGT_SO replace
LDR as ADDA's default? Every finding here was recomputed by separately written check code.

**Sources** are in brackets. A path names a file of this repository: `results/` holds the tables of
`scripts/analyze.py`, made from all 1003 runs, and `docs/` the design, the Mie reference and the literature notes.
Many numbers come from check scripts that read `results/runs.csv`, the tables in `results/` and, where residual
histories or Mie modes enter, the raw ADDA output; those scripts and the raw output are not in this repository, and
such numbers are marked "separate check, not included". Where a table is named next to that mark, the inputs of the number
are in that table.

**Terms.** x is the size parameter (2π times the sphere radius over the wavelength) and m the refractive index.
The grid is the number of dipoles along the sphere's diameter; d is the dipole size and k the wave number, so kd
is the dipole size in radians of phase, and dpl the number of dipoles per wavelength in vacuum. Qext, Qabs and
Qsca are the extinction, absorption and scattering efficiencies, g the asymmetry parameter and S11(θ) the first
element of the Mueller matrix (the scattered intensity against angle); the S11 L2 error is
||S11 - S11_Mie|| / ||S11_Mie|| over the angles. The formulations are ADDA's choices of dipole polarizability, interaction term and
scattering formula: LDR (lattice dispersion relation, ADDA's default), FCD (filtered coupled dipoles), IGT (integrated Green's tensor,
IGT3 when integrated only up to 3 dipole sizes) and IGT_SO (its second-order analytical approximation); they are
defined by their flags in the next section and in `docs/design.md`.

## What was run

ADDA master 8f550a7 computed homogeneous spheres at 32 (x, m) points: x = 1, 2, 4, 7, 10, 15 with m = 1.05,
1.33, 1.5, 2, 3+0.1i, plus x = 3.9 and 4.1 at m = 2, on up to six grids each from half to 2.8 times ADDA's default
grid. Level 2 is the default: max(ceil(10|m|x/π), 16) dipoles per diameter, which is what ADDA chooses without
`-grid` or `-dpl` (checked at all 32 points) [docs/design.md section 3; separate check, not included].
Formulations: LDR (`-pol ldr -int poi -scat dr`), FCD (`-pol fcd -int fcd -scat dr`), and, with
`-pol igt_so -scat igt_so`, IGT_SO (`-int igt_so`), IGT3 (`-int igt 3 5`) and full IGT (`-int igt 1e6 5`: no
distance limit, cubature to 1e-5, the precision a user with ADDA's default `-eps 5` gets; no run logged an
integration warning). IGT_SO_dr, IGT3_dr and IGT_dr are the last three with `-scat dr`, derived exactly from the
same runs (Qext/eta, S11/eta^2, eta = 1 - (kd)^2/24). All main runs use
`-iter qmr -eps 6 -init_field zero -maxiter 50000` [docs/design.md section 2; results/runs.csv], up to eight at
once on an Apple M4 laptop (a MacBook Air) [results/summary.md; docs/design.md section 8]. Errors are against Mie and come from
the `-eps 6` solution. The cost, cost_hw, is (products to reach ADDA's default residual 1e-5, plus the
initialization in products) × F log2 F, with F the FFT size. Products to 1e-6 are a median 1.166-1.167 times those
to 1e-5 for every formulation, so counting to 1e-5 favours none [results/errors.csv, columns n_mv and n_mv_all]. The run lasted from 2026-11-07 02:12 UTC to 2026-11-11 20:41 UTC.
results/runs.csv holds 1003 of the 1009 planned runs, 10 of them not converged, in 1007 rows: four runs have a
first attempt that timed out or was interrupted, and their second attempt is the one used. The six runs left out
are at x = 15, m = 2 (section 6), so 934 of the 940 planned main runs have a result [results/runs.csv;
results/summary.md]. Checks: the 2006 LDR errors of Yurkin, Maltsev and Hoekstra are reproduced within 1.4%, the two Mie
codes agree to 4.7e-14 in Qext and 2.4e-12 in S11, explicit `-scat dr` runs match the derived ones to 8.2e-11,
independent code reproduces the errors of all 934 main runs from raw output to 4.9e-6, the 25 unit tests of
scripts/analyze.py pass (39 with the 14 of scripts/run_grid.py), the map rules pass two independent recomputations,
and the headline numbers were recomputed from raw output and results/errors.csv by separate code
[results/validation.csv; results/summary.md; scripts/tests/; the other checks: separate check, not included].

## 1. Accuracy at ADDA's default grid

Median absolute Qext error, and IGT_SO's error over LDR's (geometric mean over x), raw and with each error replaced
by its largest value over levels 1-3 on the levels where both converged (the envelope, which removes LDR's
accidental zero crossings) [results/errors.csv, results/default_grid.csv; separate check, not included]:

| m | LDR | FCD | IGT_SO | IGT_SO_dr | IGT_SO/LDR | envelope |
|---|---|---|---|---|---|---|
| 1.05 | 0.02% | 0.03% | 2.5% | 1.3% | 66 | 11.5 |
| 1.33 | 0.57% | 0.41% | 1.4% | 1.1% | 3.0 | 3.5 |
| 1.5 | 0.54% | 0.44% | 1.7% | 1.2% | 4.9 | 2.4 |
| 2 | 3.2% | 3.0% | 4.3% | 4.6% | 0.95 | 1.16 |
| 3+0.1i | 4.4% | 1.0% | 3.6% | 3.5% | 1.36 | 0.70 |

IGT_SO's error exceeds LDR's at 23 of 32 points in Qext and 24 in S11 L2 (median ratios 1.93 and 1.6), and at
20-23 on every measure with envelopes, for a median 1.00 times LDR's cost; IGT_SO_dr's Qext error also exceeds
LDR's at 23. Without m = 1.05 IGT_SO is still worse in Qext at 17 of 26. At m ≥ 2 the two are at parity: at
m = 2 IGT_SO is ahead at only 2 of the 6 points with x ≥ 3.9, and which two depends on the basis. IGT_SO is ahead
at m = 3+0.1i for x ≥ 4 (envelope 0.39-0.75), though its Qabs is worse there for x ≥ 7 (envelope 1.21-1.82), and
also at x = 4, m = 1.5 (envelope 0.46) and at x = 1 for m = 1.33-2. FCD, not IGT_SO, beats LDR at the default
grid at the same cost (Qext 0.85 and S11 L2 0.64 times LDR's), mostly at m ≥ 2 [results/errors.csv, results/default_grid.csv;
separate check, not included].

**Soft spheres.** At m = 1.05 and x ≥ 2 (30 grids), IGT_SO and full IGT carry a negative Qext error that LDR does
not: in units of (kd)^2/24, a median -1.97 (range -2.18 to -1.78) with `-scat igt_so` and -0.99 (-1.19 to -0.81)
with `-scat dr`, against LDR's +0.05, with fitted order 1.93-1.99. Truncated IGT3 carries less: -1.22
(-1.51 to -0.78) with `-scat igt_so` and -0.22 (-0.53 to +0.22) with `-scat dr`, positive at x = 2 on grids 32
and 45. At the default grid (kd 0.58-0.59) [results/default_grid.csv; results/errors.csv]:

| x (grid) | LDR | FCD | IGT_SO | IGT_SO_dr | full IGT |
|---|---|---|---|---|---|
| 7 (24) | +0.059% | +0.042% | -2.95% | -1.55% | -2.94% |
| 10 (34) | +0.010% | -0.015% | -2.95% | -1.53% | -2.94% |
| 15 (51) | -0.007% | -0.033% | -2.76% | -1.34% | -2.75% |

As exact differences between run configurations, -0.99 units is the `-scat igt_so` factor, -0.76 the integrated
interactions beyond 3 dipole sizes and -0.25 the rest; this is not a proof of mechanism. IGT_SO and IGT differ by
at most 0.015 units, so this is not the IGT_SO tensor error of Yurkin's 2025 caution, and a check against
`-int igt` cannot reveal it [results/errors.csv; separate check, not included]. Yurkin's 2025 caution is summarized in
`docs/literature.md`, section 1.

**The `-scat` choice** changes only Qext (by 1/eta) and S11 (by 1/eta^2). At the default grid for x ≥ 4,
(kd)^2/24 is 1.0-1.4% at m = 1.05 and 0.18% at m = 3+0.1i; over all grids it is a median 0.40-0.48 of the
IGT_SO-LDR Qext difference at m ≤ 1.5 and 0.14-0.21 at m ≥ 2. `-scat dr` is the more accurate at m = 1.05 (35 of
36 grids, halving the Qext error and cutting the S11 L2 error tenfold); elsewhere it wins on about half the
grids, depending on the sign of the error [results/errors.csv; separate check, not included]. Optical theorem (ADDA issue #148), resolved only at
x = 4: LDR and FCD hold to 1.4e-7, the IGT family misses by up to 4.0e-3 with `-scat igt_so` and 6.6e-3 with
`-scat dr` [results/summary.md; results/errors.csv, column optical_theorem].

## 2. Cost to reach a target

Targets: Qext error ≤ 0.01 and 0.001, S11 L2 error ≤ 0.1 and 0.01. The cost is interpolated where the running
maximum of the error over the finer grids reaches the target; a grid whose run did not converge counts as not
reaching it. Flags in results/cheapest.csv: coarsest_tie (the winner and LDR or the runner-up meet the target on
their coarsest grid), near_tie (runner-up within 1.15 times, inside the timing noise of the initialization),
provisional (missing or non-converged runs at the point) and resonant (Mie resonance indicator above 1000, or a
failed neighbour test). nonmonotone is a separate column: it marks a cell where the error of the winner or of LDR
rises again on a finer grid by enough to change its interpolated cost, so that the cost depends on the rule (the
running maximum used here, or the first crossing of the target); "monotone" below means the column is 0
[scripts/analyze.py docstring; results/cheapest.csv]:

| Target | Winners | coarsest_tie | near_tie | provisional | resonant | Flag-free | Flag-free, monotone |
|---|---|---|---|---|---|---|---|
| Qext 0.01 | 28 | 8 | 10 | 0 | 2 | 12 | 7: FCD 6, LDR 1 |
| Qext 0.001 | 14 | 0 | 2 | 0 | 1 | 11 | 4: FCD 3, LDR 1 |
| S11 L2 0.1 | 31 | 20 | 16 | 1 | 4 | 7 | 5: FCD 5 |
| S11 L2 0.01 | 22 | 7 | 9 | 0 | 1 | 9 | 9: FCD 7, LDR 2 |
| All | 95 of 128 | 35 | 37 | 1 | 8 | 39 | 25: FCD 21, LDR 4 |

Raw winners: FCD 41, LDR 30, IGT_SO 12, IGT_SO_dr 7, IGT3_dr 3, IGT3 2. The only provisional cells are the four at
x = 15, m = 2 (6 runs left out, 10 not converged), and one of them has a winner. The four flag-free wins of IGT
variants (IGT_SO_dr at x = 1, m = 1.05, Qext 0.001 and at x = 15, m = 1.33, Qext 0.01; IGT3_dr at x = 15, m = 1.33,
Qext 0.001; IGT3 at x = 15, m = 3+0.1i, Qext 0.01) are all nonmonotone. In two of the four neither the winner nor
LDR is above the target on a grid finer than one that meets it: at x = 1, m = 1.05, Qext 0.001 (0.51 times LDR)
the column is set by a 0.3% shift of LDR's interpolated cost, and at x = 15, m = 3+0.1i, Qext 0.01 by errors that
rise again below the target on grids 144 and 204. With that narrower test in place of the column the flag-free cells are 32
(FCD 23, LDR 7, IGT3 1, IGT_SO_dr 1), still with no win of IGT_SO with `-scat igt_so` [results/cheapest.csv,
results/cost_to_target.csv; separate check, not included]. The 25 firm cells include FCD at m = 3+0.1i
for x = 1-4 (0.020 times LDR to Qext 0.01 at x = 1) and at m = 1.5 to S11 0.01 (0.026 to 0.84 times), and LDR at
x = 10, m = 1.5. S11 0.1 ranks nothing at m ≤ 1.5: all 18 cells are coarsest-grid ties. No formulation reaches Qext
0.001 at x = 10 or 15 for m = 3+0.1i: on the finest grids the Qext errors are +0.18% to +0.55% (x = 10, grid 192)
and +0.63% to +0.76% (x = 15, grid 204), and at x = 15 those of every formulation but FCD are larger on grid 204
than on grid 144. None reaches S11 0.01 at x = 15, m = 3+0.1i (0.011-0.013 on grid 204). At x = 10, m = 2, only LDR
reaches Qext 0.001 and only FCD reaches S11 0.01 [results/cheapest.csv; results/cost_to_target.csv;
results/errors.csv].

IGT_SO against LDR, cell by cell; "cheaper" and "dearer" need a factor of 1.1 [results/cost_to_target.csv;
separate check, not included]:

| m | Cheaper | Dearer | Both met on coarsest grid | Undecided |
|---|---|---|---|---|
| ≤ 1.33 | 0 | 32 (median 16.5; 23 are lower bounds) | 10 | 6 |
| 1.5 | 3 | 13 (median 7.5) | 3 | 4, plus 1 similar |
| 2 | 2 | 7 (median 3.3) | 1 | 22 |
| 3+0.1i | 8 (0.34-0.85, at x ≥ 4) | 4 (1.2-1.6) | 1 | 11 |

These comparisons leave non-converged grids out. Counting them as not reached, as analyze.py does, changes no
verdict: at x = 15, m = 2, S11 0.1, LDR then never reaches the target and IGT_SO's ratio becomes a bound of 0.08
instead of 0.23 [separate check, not included]. With the 15% margin of the near-tie rule instead of 10%,
IGT_SO is dearer in 31 cells at m ≤ 1.33 (median 17.8, 22 of them lower bounds), because x = 10, m = 1.05, S11 0.1
(at least 1.12) becomes undecided [separate check, not included]. With `-scat dr` the m ≤ 1.33 counts are 5 cheaper and 21 dearer
(median 14); three of the five gains rest on LDR's error rising again at x = 15, m = 1.33, grid 45 (FCD and IGT3_dr
show the same bump) and turn dearer under the first-crossing rule [results/cost_to_target.csv;
separate check, not included]. The m = 1.5 gains vanish with `-scat dr`. The two m = 2 gains are both to S11 0.1: at x = 7 (0.85
times LDR's cost) and at x = 15, where no cost can be claimed. At x = 10, m = 2, IGT_SO reaches Qext 0.01 only on
its finest grid, 181, at 3.3 times LDR's cost [results/cost_to_target.csv]. The 8 gains at m = 3+0.1i are at x = 4 (S11 0.1), x = 7 (three targets), x = 10 (three, 0.42-0.61) and
x = 15 (Qext 0.01, 0.34); two of those at x = 7 become ties under the strict rule, and four of the eight (x = 4,
S11 0.1; x = 10, Qext 0.01 and S11 0.01; x = 15, Qext 0.01) hold under every variant of the next sentence. Under
the strict and first-crossing rules, cost_cal, products without initialization, all `-eps 6` products and cpu_form,
IGT_SO stays dearer in 51-62 decided comparisons and cheaper in 12-17 [separate check, not included]. On one grid IGT_SO
costs what LDR costs (per-run median 1.00; this holds for x ≥ 4, while for x ≤ 2 and m ≤ 2 its initialization makes
a run 1.25-1.59 times dearer), but its Qext error is 8.6 times LDR's at m ≤ 1.33 (21.9 at x ≥ 10), so its extra
cost is the finer grid it needs; in plain products without initialization, which ignore the grid, it is never
dearer [results/errors.csv; separate check, not included]. FCD is cheaper than LDR in 34 cells and dearer in 19,
notably at x = 10, m = 1.5 (5.7-8.1 times) [results/cost_to_target.csv; separate check, not included].

## 3. IGT_SO against full IGT

Definition, fixed in the comparison script after only a few rows at x = 1 and 2 had been seen: on the same
(x, m, grid), a case is significant if either error is more than twice the other, or if the results differ by
more than LDR's error. A stricter second test is also applied: a difference above 10% of IGT's error and above 1e-4.
Measures: Qext, Qabs, g, and S11 (L2, maximum and RMS).

Over the 186 points where both converged (kd 0.044-1.18) there is no case in Qext, Qabs or S11, with either
`-scat`. IGT_SO's error over IGT's stays within 0.981-1.035 for Qext and 0.993-1.024 for S11 L2, and the largest
Qext difference is 1.2e-3 (x = 15, m = 1.5, coarsest grid), at most 3.5% of IGT's own error. The one case is in g
on that grid, where LDR's g error passes through zero (error ratio 1.04); the stricter test finds one, with
`-scat dr` only (x = 15, m = 2, grid 48). Not covered: x = 15, m = 2 on grid 68, where neither converged, and on
grid 192, which was not run. No integration warnings [results/errors.csv; results/summary.md;
separate check, not included]. Full IGT's initialization
costs a median 370 products (143-717; about 200 on FFT grids of 200^3 and more) [results/errors.csv,
column init_mv; separate check, not included]. Truncated IGT3 does differ from full IGT (by more than LDR's error at 74 of 184 points), mostly by
being closer to Mie, though not for Qabs [results/errors.csv; separate check, not included].

## 4. Iterations and initialization

With both runs converged on the same grid, products to 1e-5 over LDR's have geometric means of 0.96 for FCD, IGT_SO
and IGT and 0.98 for IGT3. IGT_SO needs at most 1.27 times LDR's products (x = 15, m = 3+0.1i, grid 204) and at
most 1.17 times on every other grid. At x = 15, m = 3+0.1i, FCD's ratio rises with refinement: it is 0.88, 1.00,
1.22 and 5.56 on grids 72, 102, 144 (the default there) and 204. At x = 10 it goes from 0.84 on grid 48 to 1.12 and
1.07 on grids 136 and 192, at x = 4 it stays within 0.82-0.88, and at x = 1 and 2 it falls with refinement. On grid 204 FCD needed 17,696 products to 1e-5
and 24,940 to 1e-6, against LDR's 3,185 and 4,056; it converged, and its errors on that grid are like the others'
(section 6). On every other grid FCD needs at most 1.33 times LDR's products. From x = 4 to 15, LDR's products at
the default grid grow as x^0.38, x^1.85, x^2.73, x^3.69 and x^1.27 for m = 1.05, 1.33, 1.5, 2 and 3+0.1i (16,931 at
x = 15, m = 2); fitted over all six x from 1 to 15 the exponents are 0.36, 1.22, 1.78, 2.80 and 1.86.
Going from 1e-5 to `-eps 6` adds a median 17% of products for every formulation (13-19% by m). Initialization in
median products: LDR 1.5, FCD 2.0, IGT_SO 2.0, IGT3 1.9, full IGT 370 [results/runs.csv; results/errors.csv;
separate check, not included].

## 5. The 10 runs that did not converge, and the resonance check

All are at x = 15, m = 2 and stopped at the 50,000-iteration cap. Converged there: IGT_SO and IGT on 3 of 4
grids, LDR 2, IGT3 1, FCD 0 of 3; the 9 converged runs reached 1e-6 in 13,797-20,369 iterations
[results/runs.csv, results/errors.csv; residual histories from the raw ADDA output, separate check, not included]:

| Group | Grid, formulation | Residual at the cap | Decades in the last 10,000 | Qext error |
|---|---|---|---|---|
| nearly converged | 48 IGT3; 68 FCD | 2.1e-6; 1.8e-6 | 0.77; 0.53 | +1.67%; +3.73% |
| slow descent | 68 IGT_SO, IGT, IGT3; 48 FCD | 1.9e-5 to 3.2e-4 | 0.31-0.44 | +2.60% to +5.11% |
| stalled | 136 IGT3, LDR; 68 LDR; 96 FCD | 5.1e-5 to 7.2e-4 | 0.02-0.14 | -2.92% to +2.60% |

The two runs that were tried twice failed deterministically: the timed-out first attempts of the grid-48 FCD and
IGT3 runs are bit-identical to their reruns over 36,000 iterations [raw ADDA output, separate check, not included]. The error's sign
does not mark failure, since converged runs swing from -3.6% to +12.2% between grids, so the 10 runs count as not
reached. They used 66.6 CPU hours, 23% of the run's 284.9. Every converged run of the whole grid passed 1e-4 by
iteration 11,118 and no failed one before 13,686, so a stop at 12,000 would have saved 50.6 h (a rule fitted on
these runs) [results/runs.csv, column cpu_s; residual histories from the raw ADDA output, separate check, not included].

Mie has sharp modes there: a second-order TM mode 0.1% below x = 15 (Q 1.5e4), on which Qext is 13.6% higher, and
first-order modes with Q up to 1.5e8 within 0.5% [Mie mode search by separate code, not included]. But no grid descriptor separates the failing grids, converged and failed runs share the same dipoles
on 3 of 4 grids, and IGT_SO and IGT share the outcome on all four [results/runs.csv; separate check, not included]. Against a resonance
cause: x = 10, m = 2 has a Q 3.8e4 mode 0.45% away and all 30 of its runs converged, x = 7, m = 2 varies 2.47
times in products with no strong mode nearby, and the converged run with the most iterations of the whole run is
at an absorbing point with no sharp mode (FCD at x = 15, m = 3+0.1i, grid 204: 24,940 iterations, resonance
indicator 6.2; section 6). Verdict: plausible, not shown [results/runs.csv; results/errors.csv, column resonance;
Mie mode search by separate code, not included]. The map agrees that m = 2 is fragile: the resonance
indicator exceeds 1000 at x = 3.9, 4, 10 and 15, and the neighbour test disagrees for 2 of 4 targets
[results/summary.md].

## 6. The six runs left out, and the finest grids at x = 10 and 15

Six of the 1009 planned runs were not made, all at x = 15, m = 2: FCD on grid 136 and the five formulations on grid
192. Their CPU hours on one core are estimated from each formulation's products on its finest converged grid at
that point, its share of failed runs there (a failed run stops at the 50,000-iteration cap), and the time per
product measured at the same FFT size [estimate from results/runs.csv by separate code, not included]:

| Group | Runs | Hours (range) | Why it was left out |
|---|---|---|---|
| x = 15, m = 2, grid 136 (FCD) | 1 | 21 (5-27) | FCD converged on none of its 3 grids at this point |
| x = 15, m = 2, grid 192 | 5 | 197 (74-311); 82 with a stop at 12,000 iterations | 10 of the 19 runs made at this point did not converge and a failed run costs 55 h at the cap; one more level at a resonant point gives no robust cost |
| Both | 6 | 218 (79-338) | |

Without them the four cells at x = 15, m = 2 stay provisional: three have no winner, and S11 0.1 goes to IGT_SO in
a near tie with IGT (1.05 times) [results/cheapest.csv]. The other 31 points have every planned run.

The last 13 runs made (2026-11-09 04:16 UTC to 2026-11-11 20:41 UTC, one or two at a time) are on the finest grids
at x = 10, m = 3+0.1i, at x = 10, m = 2 and at x = 15, m = 3+0.1i. They used 70.2 CPU hours, and all converged
without a warning [results/runs.csv; results/errors.csv; results/cost_to_target.csv; results/cheapest.csv]:

| Finest grid | Runs | CPU hours (per run) | Products to 1e-6 | Qext error | What it shows |
|---|---|---|---|---|---|
| x = 10, m = 3+0.1i, grid 192 | 5 | 14.2 (2.6-3.4) | 2,687-2,935 | LDR +0.18%; IGT_SO, IGT3 and IGT +0.33% to +0.34%; FCD +0.55% | IGT_SO's -0.003% on grid 136 is a zero crossing; no formulation reaches Qext 0.001 |
| x = 10, m = 2, grid 181 (LDR, IGT_SO, IGT) | 3 | 12.6 (3.9-4.5) | 4,205-5,296 | LDR +0.085%; IGT_SO and IGT +0.88% | IGT_SO reaches Qext 0.01 only on this grid (+2.62% on grid 128), at 3.3 times LDR's cost; LDR alone reaches Qext 0.001 |
| x = 15, m = 3+0.1i, grid 204 | 5 | 43.4 (4.0-25.6) | 4,056-4,829; FCD 24,940 | +0.63% to +0.67% for all five | LDR's -0.024% on grid 144 is a zero crossing; no formulation reaches Qext 0.001 or S11 0.01 |

At x = 15, m = 3+0.1i, grid 204 is less accurate than grid 144 (the default) for LDR, IGT_SO, IGT3 and IGT: their
Qext errors are +0.63% to +0.67% against -0.02% to +0.50%, and their S11 L2 errors 0.011-0.012 against 0.007-0.009.
Only FCD improves (+0.97% to +0.67%, and 0.017 to 0.012). The cells at the two m = 3+0.1i points: at x = 15, Qext
0.01 goes to IGT3 at 0.29 times LDR's cost (no flag, but nonmonotone, and the strict rule picks IGT_SO) and S11 0.1
to IGT_SO in a coarsest-grid near tie; at x = 10, Qext 0.01 (IGT3_dr) and S11 0.01 (IGT_SO_dr) are near ties inside
the IGT family, and S11 0.1 goes to FCD at 0.26 times LDR's cost (no flag, nonmonotone). Where both reach a target
beyond the coarsest grid at these two points (4 cells), IGT_SO costs 0.34-0.61 times LDR (section 2).

**FCD at x = 15, m = 3+0.1i, grid 204.** This run needed 24,940 products to reach 1e-6 and 17,696 to reach 1e-5.
The other four formulations on the same grid needed 4,056-4,829 and 3,185-4,044, so FCD took 5.2-6.1 and 4.4-5.6
times as many, and 25.6 CPU hours against 4.0-5.0. It converged, with no warning. Its residual passed 1e-4 at
iteration 3,834 (LDR: 2,532) and then needed 13,862 more iterations to pass 1e-5: from iteration 6,000 to 24,000
the residual fell by one decade (4.7e-5 to 4.5e-6). On the coarser grids of the same point FCD's products to 1e-5
are 0.88, 1.00 and 1.22 times LDR's (grids 72, 102 and 144), and no other converged run, of any formulation at
any point, needs more than 1.33 times LDR's products to 1e-5 on the same grid. The point is absorbing and has no
sharp Mie mode (resonance indicator 6.2), so resonances do not explain it. It is one run: whether FCD's iteration
count keeps growing with refinement at large x and |m| is not known. A stop at 12,000 iterations for runs still
above 1e-4 would not have cut it [results/runs.csv; results/errors.csv; residual history from the raw ADDA
output, separate check, not included].

**If x = 15, m = 2 matters for #305.** Rerun the failed grid-48 and grid-68 runs with x shifted by 0.01% and by
about ±0.3%, or with another solver (rule R3 of `docs/literature.md`); each took 0.9 or 3.2-3.3 CPU hours at the cap
[results/runs.csv, column cpu_s]. The six runs left out would add about 220 CPU hours for one more level
at that point.

## Robustness and limits

- Spheres and cubical dipoles only: nothing on rectangular voxels, where Yurkin says the change matters most.
- One build, one machine (up to eight concurrent jobs; the last 13 runs one or two at a time) and one solver (QMR).
  cost_hw's product count is machine-independent, its initialization part is not, hence the near-tie rule
  [results/summary.md; results/runs.csv, max_concurrent].
- x ≤ 15; the finest grid is 1.42-2.85 times the default (1.42 at x = 15 for m = 2 and 3+0.1i, 2.0 at x = 10, m =
  3+0.1i, 2.81-2.85 elsewhere) [results/runs.csv].
- Six of the 940 planned main runs were not made, all at x = 15, m = 2 (section 6), where 10 of the 19 runs made
  did not converge, so the four cells at that point are provisional. The other 31 points have every planned run
  [results/summary.md, results/cheapest.csv; results/runs.csv].
- At m = 3+0.1i the finest grid is not always the most accurate: at x = 15 four of the five formulations have a
  larger Qext and S11 error on grid 204 than on the default grid 144, and at x = 10 the IGT family's Qext error
  grows from grid 136 to grid 192, so a target met on one grid (Qext 0.001 at both points, S11 0.01 at x = 15) is
  not held on the next [results/errors.csv].
- FCD's slow convergence at x = 15, m = 3+0.1i, grid 204 (5.6 times LDR's products to 1e-5) is a single run; the
  grid has no finer level and no larger x to show whether it is a trend [results/errors.csv].
- Errors are those of the `-eps 6` solution; `-eps 5` errors were not measured, which matters only near 1e-4
  [separate check, not included].
- To reproduce results/ (about 5 s), run `.venv/bin/python -B scripts/analyze.py --out <folder>`. It reads
  results/runs.csv and each run's raw ADDA output in `runs/`, which is not in this repository (README, "How to
  reproduce"); on that output the five tables, summary.md and the three figures come out byte-identical to those in
  results/ [separate check, not included]. Tests: `.venv/bin/python -B -m unittest discover -s scripts/tests -v`.

## What the data support, and what they do not

Within the scope above, the data support these statements:

- The pipeline is validated and reproducible.
- At ADDA's default grid IGT_SO is less accurate than LDR at most points at the same cost, with either `-scat`;
  the loss is at m ≤ 1.5, and at m = 1.05 it is a second-order Qext error of about -2 (kd)^2/24 (-1 with
  `-scat dr`) that full IGT shares.
- No case where IGT_SO differs significantly from full IGT, under the stated definition.
- Per cost, FCD 21 and LDR 4 of the 25 firm cells, with no IGT_SO win among them. At m ≤ 1.33 IGT_SO is dearer
  than LDR in every comparison the data decide: 32 with a 10% margin (median 16.5), 31 with 15% (median 17.8),
  most of them lower bounds.
- The iteration and initialization figures, the x = 15, m = 2 convergence facts, FCD's slow convergence at x = 15,
  m = 3+0.1i on grid 204 as one observed run, and the optical theorem at x = 4.
- At m = 3+0.1i, where every planned run was made: IGT_SO is cheaper than LDR in 8 cells, all at x ≥ 4 (0.34-0.85
  times LDR's cost; 4 of them under every cost variant), and dearer in 4 (1.2-1.6 times); no formulation reaches
  Qext 0.001 at x = 10 or 15 (section 2) [results/cost_to_target.csv; results/cheapest.csv;
  separate check, not included].

They do not support these:

- A winner in a coarsest-tie or near-tie cell, or any cost ratio at x = 15, m = 2.
- A general ranking at m = 2.
- Final results at x = 15, m = 2: 6 of its 25 planned runs were not made and 10 of the 19 made did not converge.
- A trend or a cause for FCD's slow convergence at x = 15, m = 3+0.1i, grid 204: it is one run.
- That a target reached on one grid holds on finer grids at m = 3+0.1i, x ≥ 10 (section 6).
- That cost_hw is machine-independent, or that cost_cal is a measured time.
- `-eps 5` errors, or the optical theorem at x = 10.
- Qext at the 1e-3 level for the IGT family at m = 3+0.1i without naming the definition: at x = 4, Qext and
  Qabs + Qsca differ by 1.1e-3 to 4.0e-3 [results/summary.md].
- What causes the soft-sphere error, or that it is the IGT_SO error of Yurkin's 2025 caution.
- That resonances cause the x = 15, m = 2 failures.
- That FCD should be the default: it never converged at x = 15, m = 2, is 5.7-8.1 times dearer than LDR at x = 10,
  m = 1.5, and needed 5.6 times LDR's products at x = 15, m = 3+0.1i on grid 204.
- Anything beyond spheres, cubical dipoles, x ≤ 15, QMR and this machine.