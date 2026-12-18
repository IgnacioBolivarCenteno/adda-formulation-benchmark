# Mie reference for the ADDA comparisons

Exact Mie values for homogeneous spheres, from two independent codes, written in ADDA's
conventions, written on 2026-11-06 for this study. Every command below runs in about a second.

## Files

| Path | What it is |
|---|---|
| `scripts/mie_bh.py` | Code 1 and the reference: the Mie series written from the BHMIE recurrences of Bohren and Huffman (1983) |
| `scripts/mie_ref.py` | Reference tables for a list of spheres and an angle grid, with miepython (code 2) as the cross-check |
| `scripts/mie_benchmarks.py` | Both codes against Wiscombe's MIEV0 test answers and the Bohren and Huffman sample output |
| `scripts/check_adda_convention.py` | One ADDA sphere run against Mie: efficiencies, S11 ratio, signs of S12, S33, S34, and S1(0) when `ampl` exists |
| `results/mie_ref/crosscheck_grid_*` | Cross-check tables for the 8 x 6 grid below, 1 degree steps |
| `results/mie_ref/benchmarks.csv` | The benchmark comparison |
| `requirements.txt` | Pinned packages: Python 3.15.0, numpy 2.5.4, scipy 1.18.1, miepython 3.3.1, matplotlib 3.11.2 |

## How to run

```sh
python3 -m venv .venv
.venv/bin/pip install --only-binary=:all: -r requirements.txt

# reference tables; --ntheta is ADDA's -ntheta (theta_i = i*180/ntheta)
.venv/bin/python scripts/mie_ref.py --x 1 2 3 5 7 10 12 15 \
    --m 1.05 1.33 1.5 2 3+0.1j 1.5+0.5j --ntheta 180 --name crosscheck_grid
.venv/bin/python scripts/mie_ref.py --cases cases.csv --ntheta 180 --name run1   # header: x,m_re,m_im

.venv/bin/python scripts/mie_benchmarks.py --csv results/mie_ref/benchmarks.csv
.venv/bin/python scripts/check_adda_convention.py vendor/adda/sample/run000_sphere_g16_m1.5
```

`mie_ref.py` exits with status 2 when the two codes differ by more than `--tol` (default 1e-10).
Its output, in `results/mie_ref/` by default, reads with
`numpy.genfromtxt(path, delimiter=",", names=True)` (the `.gz` file included):

- `<name>_integral.csv`, one row per sphere: `x, m_re, m_im`; `qext, qsca, qabs, g, qback`, each
  as `_bh` (reference), `_mp` (miepython) and `_rel` (|bh - mp| / |mp|); `trunc_q` and `trunc_s11`,
  the change of the reference when 10 more series terms are added.
- `<name>_angular.csv.gz`, one row per sphere and angle: `i_theta`, `theta_deg` (exact),
  `theta_adda` (two decimals, as ADDA prints it); `s11, s12, s33, s34` for both codes with
  `s11_rel` and `s12/s33/s34_diff_over_s11`; S1 and S2 (real and imaginary parts) for both codes
  with `s1_rel`, `s2_rel`.
- `<name>_meta.json`: command line, versions, conventions, angle grid, the largest difference of
  each quantity and where it occurs.

Use the `_bh` columns as the reference.

## ADDA's conventions, and the evidence

ADDA source: master 8f550a7786bd (2026-03-30), checked out into `vendor/adda` by `scripts/build_adda.sh`. Manual: `doc/manual.docx`
(1.5.0-alpha2) and `doc/manual.pdf` (1.4.0); the passages quoted appear in both, and the section
and equation numbers below are those of the docx.

| Item | ADDA | Evidence | Reference |
|---|---|---|---|
| Time dependence, absorption | exp(-iωt); Im m >= 0 absorbs | far field exp(ikr)/(-ikr) F(n), manual Eqs. (54), (71); F = -ik³ Σ P_i exp(-ik r_i·n), `src/crosssec.c` | the same (Bohren and Huffman) |
| Amplitude matrix | (E∥, E⊥)sca = exp(ikr)/(-ikr) [S2 S3; S4 S1] (E∥, E⊥)in; "corresponds to that in" Bohren and Huffman | manual §11.3, Eq. (71) | S1, S2 of Bohren and Huffman (chapters 3 and 4) |
| Mueller matrix | Bohren and Huffman Eq. (3.16); "dimensionless and not normalized"; dCsca/dΩ = S11/k² for unpolarized light | manual §11.2, Eq. (67); `ComputeMuellerMatrix` in `src/CalculateE.c` ("according to formula 3.16 from Bohren and Huffman") | S11 = (\|S1\|² + \|S2\|²)/2, S12 = (\|S2\|² - \|S1\|²)/2, S33 = Re(S1 S2*), S34 = Im(S2 S1*); S22 = S11, S21 = S12, S44 = S33, S43 = -S34 |
| Normalized forms | S/k² is the phase matrix Z; λ²S/(π Csca) is the normalized F, whose F11 averages to 1 | manual, footnote in §11.2 | not applied; the reference is unnormalized like ADDA's file |
| Angles | θ in degrees from the incident direction, in the scattering plane (free-space default: yz plane, φ = 90°); θ_i = i·180/N_θ, i = 0..N_θ, printed with `%.2f`; default N_θ from 90 to 720 depending on the grid | manual §11.1; `theta=i*dtheta_deg` and `ANGLE_FORMAT "%.2f"` in `src/CalculateE.c` | `--ntheta N` gives the same exact angles; give ADDA `-ntheta` explicitly |
| Efficiencies | Q = C/(π a_eq²), a_eq the volume-equivalent radius of the dipole set; the log line "Volume-equivalent size parameter" is k·a_eq | manual §11.4; `a_eq`, `inv_G` in `src/make_particle.c`; log line in `src/param.c` | x = that log value (with the default volume correction it equals π·size/λ) |
| Which quantities | Qext, Qabs always; Qsca with `-Csca`; g = (gx, gy, gz) with `-asym`; both by quadrature over the angle grid of `alldir_params.dat` | manual §11.4; `src/CalculateE.c` | Mie g is ADDA's gz |
| Output precision | CrossSec `%.10g`, mueller `%.10E` | `src/const.h` | 17 significant digits |

### Check on ADDA's own output

ADDA's repository ships the output of one sphere run, made by v1.4.0
(`vendor/adda/sample/run000_sphere_g16_m1.5`: LDR, 16 dipoles across, 15 per wavelength,
x = 3.367275909, m = 1.5). Against the reference (`scripts/check_adda_convention.py`):

- Qext: ADDA 3.791150, Mie 3.807450 (-0.43 %).
- S11 at 0 degrees: ratio 1.0003. S11 within 8.1 % at all 181 angles (median 0.86 %).
- Signs, at the angles where |S_ij/S11| > 0.05: S12 agrees at 97 % of them, S33 at 100 %, S34 at
  95 %. The misses lie within 8 degrees of a zero crossing of the Mie curve, which the coarse grid
  shifts, except S12 at 40 degrees, where both values are small (0.056 and -0.002). Each sign tests
  one possible mismatch: swapped ∥ and ⊥ would flip S12, a reversed basis vector would flip S33,
  and conjugate amplitudes (the other time convention) would flip S34, giving 3 %, 0 % and 5 %.
- Amplitudes (the manual's `ampl` excerpt, §C.6, from a run with the sample's parameters): S1(0)
  is 10.7465 - 5.1049i in ADDA and 10.7927 - 5.0019i from Mie; S1(180) is 0.351 + 1.671i and
  0.002 + 1.710i. The conjugate convention would put +5.0i and -1.7i.
- `ComputeMuellerMatrix` and the yz-plane output code are the same in v1.4.0 and master 8f550a77
  (`git diff v1.4.0 master -- src/CalculateE.c`), so the check carries over to the master build.

On the master build itself the same check, with the amplitude matrix, is step 3 of
`scripts/postbuild_check.sh` (under a second):

```sh
bin/adda -scat_matr both -ntheta 180 -dir runs/conv_check
.venv/bin/python scripts/check_adda_convention.py runs/conv_check
```

In the grid run, the validation run `val-x4_m1.5-g20-LDR-ampl` makes the same comparison: max |S1 - S1_Mie| is
0.0189 of max |S1_Mie|, within the bound of 0.1 (`results/validation.csv`).

## Cross-check of the two codes

Grid: x = 1, 2, 3, 5, 7, 10, 12, 15 and m = 1.05, 1.33, 1.5, 2, 3+0.1i, 1.5+0.5i (48 spheres);
θ from 0 to 180 degrees in 0.25 degree steps (the kept tables use 1 degree steps). Largest
difference over the grid:

| Quantity | Largest difference | Where |
|---|---|---|
| Qext, Qsca | 4.7e-14 | x = 15, m = 2 |
| Qabs (difference / Qext) | 8.2e-15 | x = 7, m = 3+0.1i |
| g | 7.0e-14 | x = 15, m = 2 |
| Qback | 3.4e-13 | x = 7, m = 3+0.1i |
| S11 (relative, any angle) | 2.4e-12 | x = 15, m = 2, 145 degrees |
| S12, S33, S34 (difference / S11) | 2.6e-12 | x = 15, m = 2, 144 degrees |
| S1, S2 (complex, relative) | 7.8e-12 | x = 1, m = 1.05, 90.25 degrees, where S2 is near zero |

Below the grid the agreement degrades: at x = 0.3 and 0.5 the codes still agree to 1e-13, but near
x = 0.1 miepython's g differs from the full series by up to 1.5e-6 (and matches Wiscombe's
small-particle values), so it apparently switches to small-particle formulas there. The study
starts at x = 1.

Both codes cut the series near n_stop = x + 4x^(1/3) + 2, so their agreement does not measure the
truncation. Adding 10 terms changes the reference by at most 4.4e-9 (relative, x = 15,
m = 3+0.1i), which bounds its error on this grid; the DDA errors to be measured are 1e-4 or larger.

The BHMIE program as printed (and Draine's version) starts the downward recurrence for D_n(mx) 15
orders above max(n_stop, |mx|). For |mx| above about 30 that leaves relative errors in a_n and
b_n of 1e-8 (m = 3+0.1i, x = 15), 3e-8 (m = 2, x = 15) and 2e-6 (m = 3, x = 15), and with it
the two codes differ by up to 4e-8. `mie_bh.py` starts 15 + 6|mx|^(1/3) orders higher, which
brings the error below 1e-15 for |mx| up to 200 (checked against a start 800 orders higher).

## Published benchmarks

**Wiscombe's MIEV0 test cases** (W. J. Wiscombe, NCAR Technical Note NCAR/TN-140+STR, 1979,
revised 1996, doi:10.5065/D6ZP4414). The answers are those in Wiscombe's test driver `MVTstNew.f`,
computed on a Cray at 14 digits and printed to 7 significant digits. All 15 non-conducting cases
(5 to 19; x from 0.055 to 10000; m up to 10+10i) were run with both codes. For x >= 1, Qext, Qsca,
g and S1, S2 at 0, 30, ..., 180 degrees from `mie_bh.py` agree with the tabulated values to within
4.4e-7, the rounding level of 7 digits; miepython does too, except S1, S2 at x = 10000,
m = 1.33+1e-5i (4.4e-6). For the four cases with x <= 0.101 the deviations reach 2.3e-6; below
x = 0.1 MIEV0 itself uses small-particle formulas, and so, apparently, does miepython (see the
cross-check section). In or near the study range:

| Case | x | m | Qext, Wiscombe / ours | Qsca, Wiscombe / ours | g, Wiscombe / ours | S1, S2 worst rel. |
|---|---|---|---|---|---|---|
| 7 | 10 | 0.75 | 2.232265 / 2.232265 | 2.232265 / 2.232265 | 0.8964724 / 0.8964726 | 4.4e-7 |
| 9 | 1 | 1.33+1e-5i | 0.09395198 / 0.09395198 | 0.0939233 / 0.0939233 | 0.1845174 / 0.1845173 | 4.3e-7 |
| 14 | 1 | 1.5+1i | 2.336321 / 2.336321 | 0.6634538 / 0.6634538 | 0.1921364 / 0.1921364 | 1.5e-7 |
| 17 | 1 | 10+10i | 2.532993 / 2.532993 | 2.049405 / 2.049405 | -0.1106644 / -0.1106644 | 8.8e-8 |

Wiscombe's g is GQSC/QSCA from the table. Wiscombe's m has a negative imaginary part and the S1, S2 there are
van de Hulst's; the `MIEV.doc` states that their complex conjugates are the amplitudes for a
positive imaginary part, so the comparison uses the conjugates. The NASA ftp site of the original
distribution is gone and the NCAR OpenSky copy of the report sits behind a bot check, so the file
came from the GitHub mirror `cfinch/Mie_scattering` (commit 19a38ef, 2013-04-17); its values are written
into `scripts/mie_benchmarks.py`, and the file itself is not included.

**Bohren and Huffman (1983), appendix A**, the sample output of BHMIE (radius 0.525, wavelength
0.6328, so x = 5.21282; m = 1.55): ours gives Qext = Qsca = 3.105426 and Qback = 2.925341; the
book prints 3.10543, 3.10543 and 2.92534. Those three printed values are quoted from memory, not
re-read from the page.

## miepython's conventions (3.3.1)

- It works with m = n - ik and conjugates a positive imaginary part, so the efficiencies are the
  same for either sign.
- `S1_S2(m, x, mu, norm="wiscombe")` returns the complex conjugates of Bohren and Huffman's S1, S2
  (agreement 1e-11 on all 48 spheres); `norm="bohren"` returns twice those, so its S11 is four
  times Bohren and Huffman's and is not ADDA's normalization.
- `phase_matrix(m, x, mu, norm="wiscombe")` returns Bohren and Huffman's S11, S12, S33 and minus S34.

`mie_ref.py` maps these to ADDA's conventions.

## Limits

- Homogeneous spheres only; a host medium enters through the relative index and the wavelength in
  the medium, as in ADDA (manual §4.2). Checked here for x up to 15, and up to 10000 in the
  benchmarks.
- S12, S33 and S34 cross zero: compare them as differences divided by S11, not as relative errors.
- ADDA's Qsca and g include the error of its angular quadrature (reported in its `log_int_*`
  files); its Qext and Qabs do not.
