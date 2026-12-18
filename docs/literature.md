# Literature and fairness notes for ADDA issue #305

Written on 2026-11-06, before the run, from sources read on the web that day. Quotations are kept out on purpose:
everything below is paraphrased, and the exact wording of each source is one click away in the source list at the
end. The fairness rules R1 to R14 of section 3 are the ones `docs/design.md` and `scripts/analyze.py` cite.

## Verdict (2026-11-06): partly covered

- **What is published.** LDR on its own has been mapped for spheres (errors, sometimes run time) by Draine and
  Flatau (1994), Yurkin, Maltsev and Hoekstra (2006, two papers) and Yurkin, Maltsev and Hoekstra (2007).
  FCD has been compared with LDR in other regimes: cubes with extreme m, gold nanoparticles, and one slab in the
  DDSCAT guide. The analytical IGT_SO has one published convergence curve, for a single cube
  (Yurkin and Smunev 2023, a 4-page workshop paper).
- **What is missing, and what this study adds.** No source we could read compares LDR, FCD, IGT_SO and IGT head to
  head for spheres over x of about 1 to 15 and m from 1.05 to 3+0.1i, with error against cost from one build and
  one solver. In particular, nobody has measured the analytical IGT_SO (in master since 2021-12-12) for spheres,
  although Yurkin's caution of 2025-07-14 is about exactly this kind of case: optically soft, larger particles at
  the usual kd. This study adds that map, with full IGT as the accuracy reference for IGT_SO.
- **The maintainer says the question is open.** On 2025-07-14 Yurkin wrote that IGT(SO) cannot yet be called
  universally better and that there are no general guidelines for FCD. The v1.4.0 manual advises testing
  formulations for each class of problems. The 2007 large-sphere paper names the cost of reaching a given
  accuracy as future work. So, as far as these sources show, the map did not exist.
- **What we could not read.** Some sources were not read and could in principle change the verdict:
  - Chaumet's 2022 review in *Mathematics* and its open review report (MDPI answered 403);
  - Yurkin's 2023 book chapter (abstract only);
  - Yurkin and Hoekstra 2011 (abstract only);
  - the ELS-2025 abstract "Recent developments of the ADDA code" (HAL bot wall);
  - the 2023 conference slides (ResearchGate);
  - the journal version of arXiv:2603.02871 (only arXiv v1 was read).

  This is unlikely to matter: Yurkin's posts of 2025-07-14 and 2026-07-31 come after almost all of them and still
  treat the question as open.
- **Limits any report of this study must state.**
  - Spheres only, cubical voxels only. The issue's 2021-12-02 comment says rectangular voxels are where the change
    matters most.
  - One machine.
  - For spheres, every formulation keeps the staircase shape error. Its convergence is linear in y = kd|m|, and
    it dominates S11 near backscattering (Yurkin, Maltsev and Hoekstra 2006). So the formulations may differ less
    than they do for cubes.

## 1. What issue #305 asks for

Paraphrased from https://github.com/adda-team/adda/issues/305 (body, both comments, timeline read through the
GitHub API on 2026-11-06).

- **Body (myurkin, 2021-12-01).** The analytical IGT of #299 can now be used in all cases and often beats the
  default LDR with point dipoles, so it could become the default formulation. Yurkin warns that this needs extensive
  testing and changes to the example simulations and tutorials. It also breaks backward compatibility and the
  `tests/2exec` comparisons, so it should be done before a release and kept apart from testing other features.
- **Comment, 2021-12-02 (myurkin).** The change matters most for rectangular voxels, where the point-dipole
  default is far from optimal in most practical cases.
- **Comment, 2025-07-16 (myurkin).** IGT(SO) is not always the best option; it links the adda-discuss thread
  summarized below.
- **Which formulation the issue proposes as the default.** #299 is the pull request "Integrating Green's tensor: second
  order kD approximation in ADDA" (by dsmunev, merged 2021-12-12 as commit 3db1118). It reworked `-igt_so` without
  tables and extended it to rectangular voxels. So the proposed default is IGT_SO, `-pol igt_so -int igt_so`
  (whether `-scat igt_so` goes with it is not said). It would replace `-pol ldr -int poi -scat dr`. Full IGT
  (`-int igt`) is not proposed, because its initialization is slow.
- **What must be tested.** No test plan is given beyond "a lot of testing" of the change itself. The 2025 thread
  asks users to report cases where IGT(SO) differs significantly from full IGT.
- **Timeline.**
  - Created with the labels comp-UI, usability, accuracy and pri-Medium. breaking was added 2026-02-18;
    pri-Medium was removed 2026-09-09.
  - Milestone #7, recorded as "1.6" in 2021 and now titled "2.1".
  - Issue type Feature since 2025-04-02. Assigned to myurkin. Cross-referenced from #351 (design docs) on
    2026-02-18.
  - Nobody but Yurkin has commented.
- **Related open issues.**
  - #8 (2008) proposes one option that selects a whole formulation, equivalent to a combination of `-pol`, `-int`
    and `-scat`; same milestone 2.1.
  - #148 (2012) notes that with `-int igt_so` the optical theorem holds only to O[(kd)^2].
  - #252 (2018) notes that IGT is slow and unstable at distances much smaller than the wavelength.

**The adda-discuss thread** (Yurkin, 2025-07-14, "caution with current version of `-int igt_so`",
https://groups.google.com/g/adda-discuss/c/LrYzwVL3sKM), in five points:

1. The polarizability `-pol igt_so` is fine, and it is the one to use with both IGT_SO and full IGT.
2. The table-based igt_so of release v1.4.0 should not be used at all; the analytical one is only in master.
3. IGT(SO) gets each interaction element right to (kd)^2. The error per element is O[(kd)^4], which sums to
   O[(kd)^2]. That is the same order as the other DDA errors, and it allows quadratic convergence for cubes of
   moderate m. But the prefactor can be large, so at the usual kd (rule of thumb kd = pi/(5|m|)) this term can
   exceed even the linear one. This was seen for sources inside particles and may matter for large optically
   soft particles in the far field. IGT(SO) is almost perfect at small kd (nanoparticles).
4. In doubt, compare with `-int igt`, whose initialization costs about as much as several hundred iterations. Or
   use the truncated `-int igt 3` or `-int igt 5`, which gives most of the benefit at about IGT_SO's cost. FCD can
   also be competitive, but there are no general guidelines.
5. Please report cases where IGT(SO) differs significantly from full IGT, for instance by replying to the thread.

**Later posts that bear on the flags.**

- 2025-05-02: FCD should always be `-pol fcd -int fcd`, and bcgs2 costs four matrix-vector products per
  iteration.
- 2026-07-31: for rectangular voxels the IGT_SO formulation (`-pol igt_so -int igt_so`, given without `-scat`) is
  critical. For cubical voxels and ice-like m Yurkin suggests FCD (`-pol fcd -int fcd`), and also mentions weighted
  discretization by P. Bouillon (LIP 2026), which currently works for spheres and cylinders.

## 2. What already exists

| Source | What it compares | Cases | Covers our map? |
|---|---|---|---|
| Yurkin, Maltsev, Hoekstra, JOSA A 23, 2578 and 2592 (2006); arXiv:0704.0033, 0704.0035 | LDR convergence; extrapolation | spheres kD = 3, 10, 30 and a cube, m = 1.5, y from about 0.02 to 1 | LDR only, one m; reproduction target (section 4) |
| Yurkin, Maltsev, Hoekstra, JQSRT 106, 546 (2007); arXiv:0704.0037 | LDR error and wall time | spheres x = 20 to 160, m = 1.05 to 2, about 10 dipoles per internal wavelength | LDR only, larger x |
| DDSCAT 7.3 guide (arXiv:1305.6497): Figs. 1 and 2 after Draine and Flatau 1994, Fig. 6 after Gutkowicz-Krusin and Draine 2004 | LDR (and GKDLDR) error | spheres, m = 1.33+0.01i, 2+i, 1.7+0.1i | LDR only; the guide's FCD test is a slab (FCD not more accurate, about twice the CPU time) |
| Yurkin, Min, Hoekstra, PRE 82, 036703 (2010) | FCD, LDR, RR: accuracy and iterations | cubes, m = 10+10i, 0.1+i, 1.6+0.01i | FCD vs LDR, not spheres or our m |
| Yurkin, de Kanter, Hoekstra, J. Nanophoton. 4, 041585 (2010) | FCD vs LDR | gold spheres, cubes, rods, 10 to 100 nm | metals; FCD more accurate and up to 2 times faster |
| Smunev, Chaumet, Yurkin, JQSRT 156, 67 (2015) | IGT vs point dipoles for rectangular voxels | flat and elongated particles | other regime (abstract level only) |
| Yurkin and Smunev, Bremen workshop 2023, pp. 67 to 71 | analytical IGT_SO convergence | one cube, kD = 8, m = 1.6+0.01i (Fig. 1) | IGT_SO only, cubes |
| Argentin, Chaumet, Gross, Yurkin, arXiv:2603.02871 (2026), Comput. Phys. Commun. 325, 110172 | cross-code verification and runtime | FCD only, ice cube kD = 30 | methodology, not a formulation map |
| Zhu, Liu, Yurkin, Opt. Express 27, 22827 (2019) | sphere resonances (MDRs) in the DDA | spheres | warns that narrow resonances can mislead validation |
| ADDA manual v1.4.0, wiki (Features, FAQ, Publications), Yurkin et al. J. Phys. Conf. Ser. 1461, 012197 (2020) | qualitative statements | none | FCD and IGT may greatly outperform point dipoles in some cases; users told to test |

Also seen but not used: Liu et al., Opt. Express 20, 16763 (2012), which compares PSTD with ADDA defaults over x
and m. There is also a 2015 polarizability comparison for soot aggregates that includes the old table-based IGT_SO
(Skorupski, SPIE 9503); we saw only a search snippet.

## 3. Fairness rules

The benchmarking paper (arXiv:2603.02871v1) aligns every free parameter so that the remaining differences are
real. It treats solver tolerance as setting the level of agreement and reports timing with stated hardware and
build. It does not compare formulations; its Table 2 says two formulations agree to only 1 to 2 digits. These are
the rules it implies for us:

**Build and inputs**

- **R1, one build.** Use one ADDA binary for everything: master 8f550a7 (ADDA_VERSION 1.5.0-alpha3), sequential,
  FFTW3, one compiler and one set of flags. Record `adda -V` and the build log. The paper used one toolchain,
  reported its flags and recommends FFTW.
- **R2, only the formulation flags differ.** Every other flag is written out explicitly and kept identical, even
  when it equals the default: `-shape sphere`, `-lambda`, `-eq_rad`, `-m`, `-grid`, `-iter`, `-eps`,
  `-init_field`, `-ntheta`, `-maxiter`, `-sym`, and volume correction left on. The paper's Table 2 ranks which
  parameters break agreement.

**Solver**

- **R3, same solver, no tuning.** Use the ADDA default QMR, which needs one matrix-vector product per iteration,
  for all formulations. Do not pick a solver per formulation. If a point fails, rerun all four formulations
  together with another solver and report that separately. The paper chose one solver because implementations
  differ by a factor of two in matrix-vector products.
- **R4, fixed initial field.** Use `-init_field zero` for every run, as in the paper's command lines. The default
  `auto` makes a choice that depends on the formulation.
- **R5, tolerance and error floor.** The solver tolerance sets an error floor: derived quantities carry a
  relative error of about eta. Use one value of `-eps` for every run, at least a decade below the smallest error
  we report: `-eps 6`, with any error below 1e-5 treated as unresolved. Read the number of iterations needed to
  reach the default 1e-5 from the residual history in the log (`RE_nnn` lines), so that the cost to a default
  user comes from the same run.
- **R6, iteration cap.** Set one `-maxiter` for all runs. A run that hits it counts as "not converged" and is
  listed, never silently mixed into the map. The paper notes that ADDA still outputs results at the cap.

**Timing and reporting**

- **R7, timing hygiene.**
  - Keep the machine otherwise quiet and run every job at the same nice level.
  - Run at most 4 jobs at once, the number of performance cores; macOS cannot pin a job to a performance core.
  - Interleave the four formulations in run order so that any drift hits all of them.
  - Repeat a subset 3 times and report mean and standard deviation, flagging a coefficient of variation above 5%
    as the paper does.
- **R8, report the setup.** Report the hardware (Apple M4, 4 performance and 6 efficiency cores, 16 GB), macOS
  version, compiler and FFTW versions, and memory as resident set size in binary units (the paper's convention).
- **R9, compare at equal accuracy or equal cost.** Compare error against cost, not results at the same dpl
  alone, since fewer iterations can simply mean lower accuracy. Report the point at ADDA's default discretization
  (dpl = 10|m|) separately, because that is what a default user gets.
- **R10, references.**
  - Use Mie results from two independent codes that agree to at least 100 times below the smallest DDA error
    reported.
  - Use the same definitions as ADDA: its Mueller matrix follows Bohren and Huffman and is not normalized; Qext
    is normalized by pi a^2 of the true sphere, which volume correction keeps exact.
- **R11, judge by error against Mie.** Formulations agree with each other to only 1 to 2 digits (paper, Table 2),
  so judge each by its error against Mie, never by its difference from LDR.
- **R12, reproducibility check.** Rerun a few points: on the same binary and machine they should agree to at
  least 10 significant digits. Store every command line in a machine-readable table.
- **R13, scope of the cost results.** Speed results depend on problem size and hardware (paper, section 4), so
  do not extrapolate the cost map beyond our grid and machine.
- **R14, symmetry.** Keep `-sym auto` for all runs; ADDA then solves one polarization for a sphere. Check in each
  log that every formulation used the same symmetry.

## 4. Reproduction target (validate the pipeline before the map)

**Source.** Yurkin, Maltsev and Hoekstra, "Convergence of the discrete dipole approximation. II", J. Opt. Soc.
Am. A 23, 2592 to 2601 (2006), arXiv:0704.0035:

- Table 1, column "Error for y_min" (the error of a single DDA run);
- signs read off Fig. 2(b);
- exact Qext from Part I (J. Opt. Soc. Am. A 23, 2578; arXiv:0704.0033), Table 1: 0.753 for kD = 3 and 3.928
  for kD = 10, both at m = 1.5.

**Setup in the paper.** ADDA with LDR, point dipoles and Draine's scattering formulas. Volume (dipole size)
correction on; residual stopping criterion 1e-8. Incidence along a lattice axis, polarization along a lattice
axis. Spheres at m = 1.5. The number of dipoles per diameter is nD, and y = kd|m| uses the corrected dipole size.

| kD (x) | `-grid` | N expected | y | published abs. error of Qext | sign in Fig. 2(b) |
|---|---|---|---|---|---|
| 3 (1.5) | 16 | 2176 | 0.280 | 2.4e-4 | negative, just past a zero crossing |
| 3 (1.5) | 32 | 17256 | 0.140 | 9.0e-4 | positive |
| 3 (1.5) | 64 | 137376 | 0.0703 | 6.8e-4 | positive |
| 3 (1.5) | 128 | 1099136 | 0.0351 | 4.0e-4 | positive |
| 10 (5) | 64 | 137376 | 0.234 | 1.5e-3 | positive |
| 10 (5) | 128 | 1099136 | 0.117 | 5.5e-4 | positive |

The N values come from counting voxel centres inside the sphere: 2176 at nD = 16 matches the paper. The y values
are recomputed with volume correction and match the table's y_min. The nD = 256 rows (2.2e-4, 2.7e-4, and 3.8e-4
for kD = 30) need about 8 GiB according to ADDA's memory bookkeeping (`scripts/adda_model.py`), so they are left
out.

**Command per point** (default lambda = 2 pi, so `-eq_rad` is x):

`adda -shape sphere -lambda 6.283185307179586 -eq_rad 1.5 -grid 32 -m 1.5 0 -pol ldr -int poi -scat dr -iter qmr -eps 8 -init_field zero -ntheta 180 -dir <dir>`

(with `-eq_rad 5` for kD = 10). Estimates made before ADDA was built: the grid 16 to 64 cases at x = 1.5 should
take seconds each, and the grid 128 cases need about 1 GiB and minutes. The grid run includes all six
(`docs/design.md`, section 4).

**How to compare.**

1. Compute dQ = Qext(ADDA, `CrossSec-Y`) / Qext(Mie) - 1, with Mie from both codes.
2. Check that the Mie values round to 0.753 and 3.928.
3. Check that the log's number of dipoles equals N.

**Pass.** All of the following must hold:

- N matches at every grid;
- both Mie codes agree, and their values round as published;
- for the five points with nD of 32 or more, dQ is positive and |dQ| is within 10% of the published value.

The expected agreement is within the two-digit rounding of the table. The changes we know of since 2006 (more
digits in the LDR coefficients, commit 887a63c in 2022; a different solver and FFT library) should move Qext only
at about the 1e-7 level. The nD = 16 point is reported but not graded, because near the zero crossing a 1e-5 change in Qext moves
its error by 4%. A failure stops the grid run until the cause is found: Mie reference, volume correction,
discretization or normalization.

## 5. Exact formulation flags

| Name | Flags | Parameters and notes | Documentation |
|---|---|---|---|
| LDR (current default) | `-pol ldr -int poi -scat dr` | All three are the defaults for cubical voxels; LDR without `avgpol`. For incidence along z and polarizations along x and y, LDR's polarization term S vanishes. | manual v1.4.0 section 10.1, Eqs. (28) to (30), sections 10.2 and 10.4; master `src/param.c` help ("Default: ldr (without averaging)", "Default: poi", "Default: dr") |
| FCD | `-pol fcd -int fcd -scat dr` | Needs dpl > 2 (kd < pi). Always pair the two FCD flags (Yurkin, adda-discuss 2025-05-02). Master modified the FCD code in commit 357c445 (2023-05-15; according to its message, only for points closer than one voxel), so use master for all four formulations, not v1.4.0. | manual section 10.1, Eq. (32), section 10.2, Eqs. (45) to (47); arXiv:2603.02871, Table C1 and the section 4 command line |
| IGT_SO | `-pol igt_so -int igt_so -scat igt_so` | The analytical version exists only after 3db1118 (2021-12-12), so v1.4.0 must not be used. The release history defines IGT_SO as applying to polarizability, interaction and scattering quantities. Yurkin's own 2026-07-31 command line omits `-scat`, which leaves `dr`. | `doc/history` (version 1.1 entry); master `src/param.c`; manual section 10.4, Eqs. (63) and (64); adda-discuss 2025-07-14 and 2026-07-31 |
| IGT | `-pol igt_so -int igt [<lim> [<prec>]] -scat igt_so` | `<lim>`: the largest distance, in largest-voxel sizes, at which the tensor is integrated; default no limit. `<prec>`: minus log10 of the relative integration error; default the `-eps` value. Needs the Fortran sources compiled in (no `NO_FORTRAN`). The code compares each distance with lim, so `-int igt 1e6 5` gives no limit with an explicit precision. Truncated variant: `-int igt 3` (the manual recommends 1 to 3; Yurkin suggests 3 or 5). Initialization costs about several hundred iterations. | manual section 10.2 and the `-int` entry; master `src/param.c` (lines 1273 to 1290) and `src/interaction.c` (`igtLimR2`); adda-discuss 2025-07-14 point 1 |

**Recommendation on `-scat`.** This choice is not cosmetic. From the manual's Eqs. (63) and (64), `-scat igt_so`
multiplies Cext by 1 - (kd)^2/24 for cubical voxels. At ADDA's default dpl = 10|m| that changes Qext by 1.5%
(m = 1.05), 0.7% (m = 1.5), 0.4% (m = 2) and 0.2% (m = 3); this is our derivation. That is as large as the
errors being compared.

- Run IGT_SO and IGT on the full grid with the documented triple (`-scat igt_so`).
- Also run IGT_SO with `-scat dr` on the full grid, since it costs the same as an LDR run.
- Run IGT with `-scat dr` on a subset.

(The design derives all three `-scat dr` variants exactly from the `-scat igt_so` runs instead, and checks the
relation on three explicit pairs; `docs/design.md`, section 2.)

`-scat` changes only the post-processing, not the solution, but ADDA needs a separate run for each choice. In the
cross-code tables (dda-bench), the IGT case is `-pol ldr -int igt 1 -scat dr`. That pairing exists to match
IFDDA, not to define ADDA's formulation.

## 6. Error and cost measures

**Errors**, for each run against Mie:

- **Qext.** The signed relative error, plus its absolute value.
- **Qabs** for absorbing m only (3+0.1i). For real m, check that Qabs is about 0.
- **Asymmetry parameter g** through `-asym`, as an option: Yurkin et al. 2007 used it.
- **Csca through `-Csca`**, on a subset only. It is an optical-theorem check (#148), not an accuracy measure.
- **S11(theta)** with `-ntheta 180` (1 degree steps; the oscillation period is roughly 180/x degrees, 12 degrees
  at x = 15). Report three numbers:
  1. the maximum relative error over theta;
  2. the RMS relative error over theta (both as in Yurkin et al. 2007, for comparability);
  3. the L2-normalized error ||S11_DDA - S11_Mie|| / ||S11_Mie||, which deep minima do not dominate. Use this one
     in the main map.

**Aggregation**

- **Error against cost per (x, m).** For each (x, m), plot the four formulations' error against cost on log-log
  axes.
- **Cost to reach a target.** Read the cost needed to reach target errors by log-log interpolation, or
  conservatively as the first grid after which the error stays below the target. Targets: Qext error 1e-2 and
  1e-3; L2 error of S11 0.1 and 0.01. These follow the paper's levels: 1% is satisfactory for integral quantities
  and up to 10% for angle-resolved ones.
- **Winner map.** From that, a winner map over (x, m) with cost ratios relative to LDR.
- **Default-discretization comparison.** Separately, compare the formulations at the default dpl = 10|m| point.
  Use paired ratios to LDR on the same grid, summarized by geometric means, medians and the worst case over x.
  Never average signed errors.
- **Resonances.** Several neighbouring x values per decade help. Flag points sitting on a narrow resonance (Zhu
  et al. 2019) and show them separately.

**Cost**

- **Primary: processor time from ADDA's own log.** The sequential build reports processor times. Use the sum of
  `init interaction` + `init Dmatrix` (this part depends on the formulation) and `Internal fields` (the iterative
  solve). Report `Scattered fields` separately: it is post-processing, about equal for all formulations. (The
  analysis reports this as `cpu_form` but uses the product count below as the axis of the maps, because macOS
  cannot pin a job to a performance core; `docs/design.md`, section 8.)
- **Secondary, independent of hardware.** The number of matrix-vector products (`Total number of matrix-vector
  products`). On a given grid each product costs the same for every formulation, so the cost of a run is close to
  the initialization time plus the number of products times the time per product. Also give the iterations to
  1e-5 read from the residual history.
- **Also report.** Total wall time, ADDA's `Total memory usage`, and maximum RSS from `/usr/bin/time -l`. Memory
  is identical across formulations on the same grid, so it is reported but does not separate them.

## 7. Risks for the run, as foreseen before it

- **Iteration counts at high m.** LDR can need very many iterations there. At x = 20, QMR to 1e-5 took 58,546
  iterations for m = 2 and 28,171 for m = 1.8 (Yurkin et al. 2007, Table 1), so x = 15 with m = 3+0.1i could take
  hours. Set `-maxiter` and a per-run time cap. FCD and IGT can need far fewer iterations at high m (Yurkin et al.
  2020; Yurkin, Min and Hoekstra 2010).
- **What "dipoles per wavelength" means.** ADDA's `-dpl` counts dipoles per vacuum wavelength; the rule of thumb is
  10 per wavelength inside the particle (dpl = 10|m|). A vacuum dpl of 5 at m = 3 gives |m|kd = 3.8, far outside
  the DDA's range. Define the grid by y = |m|kd, or by dipoles per internal wavelength n, with nx = x n |m| / pi.
  Keep nx at least 16 for small x; the manual asks for at least 10 voxels across a small particle.
- **Memory caps the fine grids.** At m = 3+0.1i and x = 15, n = 20 already needs about 11,500 MiB (ADDA's memory
  bookkeeping, `scripts/adda_model.py`). Under 8 GB the largest box is about 250 voxels. Run `-prognosis` for every grid point.
- **Full IGT initialization.**
  - It is long, and its integration precision follows `-eps`: with `-eps 6` that is 1e-6, slower than a default
    user's 1e-5.
  - IFAIL warnings are possible at small distances (#252). Record them.
  - Report IGT's initialization time separately.
- **Shape errors.** For spheres the staircase boundary error is the same for every formulation; it can hide
  differences, especially in S11 near backscattering. Weighted discretization, which would reduce it, is out of
  scope.

## 8. Sources

- Issue #305 and related issues #8, #148, #252, #299 and #351: https://github.com/adda-team/adda/issues (GitHub
  API, 2026-11-06)
- adda-discuss threads:
  - 2025-07-14: https://groups.google.com/g/adda-discuss/c/LrYzwVL3sKM
  - 2025-04-30 to 2025-05-06: https://groups.google.com/g/adda-discuss/c/VbbhVSw7byY
  - 2026-03-05 and 2026-05-12: https://groups.google.com/g/adda-discuss/c/fIw36O7-ySk
  - 2026-07-31: https://groups.google.com/g/adda-discuss/c/Wf5DZsZ_ROI
- C. Argentin, P. C. Chaumet, M. Gross, M. A. Yurkin, arXiv:2603.02871v1 (2026-03-03); Comput. Phys. Commun. 325,
  110172 (2026), https://doi.org/10.1016/j.cpc.2026.110172; code https://github.com/Argencle/dda-bench
- ADDA manual v1.4.0, `doc/manual.pdf` (2020-12-15), and master source at commit 8f550a7 (`src/param.c`,
  `src/interaction.c`, `src/timing.c`, `doc/history`), from the official repository https://github.com/adda-team/adda
- ADDA wiki pages Features, FAQ and Publications: https://github.com/adda-team/adda/wiki
- M. A. Yurkin, D. A. Smunev, Bremen Zoom Workshop on Light Scattering 2023, pp. 67 to 71 (PDF linked from the
  2025-07-14 thread)
- M. A. Yurkin, V. P. Maltsev, A. G. Hoekstra, J. Opt. Soc. Am. A 23, 2578 and 2592 (2006); JQSRT 106, 546 (2007);
  arXiv:0704.0033, 0704.0035, 0704.0037
- B. T. Draine, P. J. Flatau, DDSCAT 7.3 user guide, arXiv:1305.6497
- M. A. Yurkin et al., J. Phys. Conf. Ser. 1461, 012197 (2020)
- Records only (abstract or search summary): Yurkin, Min, Hoekstra, PRE 82, 036703 (2010); Yurkin, de Kanter,
  Hoekstra, J. Nanophoton. 4, 041585 (2010); Smunev, Chaumet, Yurkin, JQSRT 156, 67 (2015); Zhu, Liu, Yurkin,
  Opt. Express 27, 22827 (2019); Liu et al., Opt. Express 20, 16763 (2012); Liu et al., JQSRT 221, 98 (2018);
  Yurkin, chapter 9 in *Light, Plasmonics and Particles* (Elsevier, 2023)
