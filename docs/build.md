# Building ADDA for this study

ADDA is not part of this repository (it is GPL-3 software by its own authors). `scripts/build_adda.sh` clones it
from its official repository, checks out the commit below and builds the sequential binary into `bin/adda`. The
binary used for every run was built on 2026-11-07 at 02:09 UTC on an Apple M4 laptop with macOS 27.2.

## Source

| Item | Value |
|---|---|
| Repository | https://github.com/adda-team/adda (cloned into `vendor/adda`) |
| Commit built | master `8f550a7786bd4cff5abf3cb2f2180690a08e1157`, 2026-03-30 ("minor changes") |
| `git describe` | `v1.4.0-117-g8f550a7`; version string in `src/const.h`: `1.5.0-alpha3` |
| Latest release | `v1.4.0`, published 2020-12-15 (commit `5fb6f96cfa5e7c884f05060417a2ab3ca979021b`) |
| Last commit in the repository | 2026-03-30 (all branches checked on 2026-11-06) |

Why master and not v1.4.0:

1. Issue #305 justifies the change of default with "analytical IGT (#299)". PR #299 (merged 2021-12-12,
   commit `3db1118`) rewrote `igt_so` to be fully analytic (no tables, works for rectangular dipoles, errors of
   order (kd)^4) and removed the old `-int so`, `-pol so` and `-scat so`. v1.4.0 only has the earlier table-based
   `igt_so`, so it cannot test what the issue proposes.
2. v1.4.0 does not compile with gcc 10 or newer (fixed upstream in `3f9b7b0`, 2021-01-26, ADDA issue #284).
3. FCD was changed after the release (`357c445`, 2023-05-15, "continuously consistent" FCD).

Documentation caveat: `doc/manual.pdf` is still the v1.4.0 manual (revised 2020-12-15); `doc/manual.docx` is
newer (1.5.0-alpha2, revised 2024-06-26) but still describes `igt_so` as table based. The help text in
`src/param.c` is the current reference for options.

## Toolchain

The script installs nothing; these must already be present (here from Homebrew):

| Tool | Version |
|---|---|
| C, C++, Fortran | GCC 16.2.0: `gcc-16`, `g++-16`, `gfortran-16` (sysroot `MacOSX26.sdk`) |
| FFTW | 3.3.10_2, double precision `libfftw3` |
| make | GNU Make 4.4.1 (`gmake`) |
| OS | macOS 27.2, Apple M4 |

Use `gmake`, not `/usr/bin/make`. `src/Makefile` adds `-j8` to `MAKEFLAGS`; with Apple's GNU Make 3.81 the sub-make
then ignores the command-line `-j2` (a toy makefile with the same structure ran 8 one-second jobs in 1.0 s under
`make -j2`, and in 4.0 s under `gmake -j2`). Apple clang is not used.

## Command

`scripts/build_adda.sh` checks the tools, checks out the commit above (refusing a modified tree), runs
`gmake cleanseq` and then, in effect:

```
cd vendor/adda/src
nice -n 10 gmake -j2 seq OPTIONS= CC=gcc-16 CF=gfortran-16 CCPP=g++-16 \
    FFTW3_INC_PATH=$HOMEBREW_PREFIX/opt/fftw/include FFTW3_LIB_PATH=$HOMEBREW_PREFIX/opt/fftw/lib
cp seq/adda ../../../bin/adda
```

It writes `bin/BUILD_INFO.txt` (commit, tool versions, the exact compile and link flags) and prints `bin/adda -V`.
`HOMEBREW_PREFIX` defaults to `/opt/homebrew`. The build used for the study recorded:

```
source:   https://github.com/adda-team/adda @ 8f550a7786bd4cff5abf3cb2f2180690a08e1157 (v1.4.0-117-g8f550a7)
make:     GNU Make 4.4.1, -j2, nice 10
cc:       gcc-16 (Homebrew GCC 16.2.0) 16.2.0
fortran:  GNU Fortran (Homebrew GCC 16.2.0) 16.2.0
fftw:     ../Cellar/fftw/3.3.10_2
c flags:  gcc-16 -I/opt/homebrew/opt/fftw/include -Ofast -w  -std=c99
f flags:  gfortran-16 -Ofast -w
link:     gcc-16 -L/opt/homebrew/opt/fftw/lib -w -lm -lfftw3 -lgfortran
```

These are the Makefile's default release flags: there is no `-march`/`-mcpu` flag, and `-Ofast` implies
`-ffast-math`; it is what the ADDA authors ship, so it is kept. Every run of the grid that wrote a log reports ADDA
version 1.5.0-alpha3 and symmetry `XYR` (`results/runs.csv`, columns `adda_version` and `symmetries`; the two
attempts that were cut have neither).

## What needs Fortran

| Feature | Source | Without Fortran (`OPTIONS=NO_FORTRAN`) |
|---|---|---|
| `-int igt` (full IGT) | `src/fort/propaesplibreintadda.f` plus the DCUHRE cubature `d*hre.f` | refused with an error |
| Bessel beams `-beam bes*` | `src/fort/bessel.f90` | unavailable (not needed here) |
| Temperton FFT | `src/fort/cfft99D.f` | unavailable (FFTW3 is used) |

LDR, FCD and IGT_SO (`-pol igt_so`, `-int igt_so`, `-scat igt_so`, in `src/igt_so.c`) are pure C. If the
Fortran part failed, only the full IGT formulation would be lost. The seq build compiles no C++.

## Warnings

- In release mode the Makefile passes `-w`, so the compilers print no warnings by design; listing them would need a
  separate `OPTIONS=DEBUG` build, which was not made.
- The Makefile writes its option stamps (`seq/.copts`, `.fopts`, `.ldopts`) with `echo -n`, which macOS `/bin/sh`
  prints literally; the stamps start with `-n ` and every `make` call recompiles everything. Harmless.
- The Makefile probes the compiler version with plain `gcc` (Apple clang 17.0.0 here); this only affects the flags
  of the DEBUG modes.

## Interface notes (from the source and the manual)

- Formulation flags (defaults first): `-pol ldr` (alternatives used here: `fcd`, `igt_so`), `-int poi` (`fcd`,
  `igt_so`, `igt [<lim> [<prec>]]`), `-scat dr` (`igt_so`). IGT precision defaults to the `-eps` value and the
  distance limit to infinity; the manual recommends a limit of 1 to 3 dipole sizes (for example `-int igt 3`)
  and pairing IGT with `-pol igt_so`. Integration failures appear as warnings in the log.
- Size: with the default `-lambda` (2 pi), `-eq_rad x` gives size parameter x. The grid is
  `ceil(2*x*dpl/(2*pi))` dipoles across; `-dpl` counts dipoles per wavelength in vacuum, so it does not depend on
  m. By default the volume correction then adjusts dpl so that the dipole volume equals the sphere's; the log
  reports the adjusted `Dipoles/lambda`, and Qext and Qabs are normalised by pi*a^2 of that volume.
- Symmetry: with `-sym auto` (default) a sphere at the default orientation is symmetric under a 90 degree
  rotation about the propagation axis (log `Symmetries: XYR`), so only the Y polarization is solved and only
  `CrossSec-Y` is written. `-sym no`, `-store_scat_grid` or `-phi_integr` make it solve both.
- Defaults: orientation `0 0 0` (zyz Euler angles), propagation `0 0 1`, polarizations Y(par) `(0,1,0)` and
  X(per) `(1,0,0)`, scattering in the yz-plane from 0 to 180 degrees with 91 angles when the box holds fewer
  than 1000 dipoles, 181 below 10^4, 361 below 10^5 and 721 otherwise (steps of 2, 1, 0.5 and 0.25 degrees);
  solver QMR (complex symmetric) with relative residual `|r|/|b| < 1e-5` (`-eps 5`); initial field `auto`. The
  study sets `-ntheta 180`, `-eps 6` and `-init_field zero` explicitly (`docs/design.md`, section 2).
- Output: a folder `run###_sphere_g<box>_m<Re m>` in the working directory (numbered through `ExpCount`), or the
  folder given by `-dir` (its parent must exist). It holds `log`, `CrossSec-Y`, `mueller`, and with `-Csca` or
  `-asym` also `log_int_*` files. `-Csca` and `-asym` read `alldir_params.dat` from the working directory (or
  `-alldir_inp <file>`; a copy is in `vendor/adda/input/`).
- `-prognosis` runs the sizing and memory bookkeeping only (not even the interaction matrix) and writes a
  `test###_...` folder with a log.

RAM planning: `scripts/adda_model.py` replicates ADDA's grid and memory bookkeeping. The replica reproduces the two
sphere logs shipped in ADDA's repository exactly (`sample/`, v1.4.0, 16-cube: 2176 dipoles, 1.3 MB MatVec, 2.2 MB
total; `misc/parse_log/run1`, v1.5.0-alpha, 32-cube: 17256 dipoles, 9.8 MB, 16.6 MB). ADDA's "MB" are MiB.
`-prognosis` is the authority once the binary exists, and the resident memory of a real run (FFTW plans,
temporary arrays) is somewhat higher; step 4 of `scripts/postbuild_check.sh` checks one run against the driver's
rule.
