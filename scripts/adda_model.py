"""Sizing, memory and run-time model for ADDA sphere runs (standard library only).

Used by make_grid.py (static predictions written into grid.json) and by run_grid.py
(the same predictions, refined during the night from finished runs).

Sizing and memory replicate ADDA master 8f550a77 (sequential FFTW3 build, cubical dipoles,
free space); the replica reproduces the two sphere logs shipped in ADDA's repository
(checked with a separate replica of the same bookkeeping, not included):
  - voxel (i, j, k) of an n^3 box is inside when (2i+1-n)^2 + (2j+1-n)^2 + (2k+1-n)^2 <= n^2;
  - FFT grid gridX = fftFit(2 boxX, 1), gridY = fftFit(2 boxY, 1), gridZ = fftFit(2 boxZ, 2);
  - MatVec memory 16 (Dsize + 3 local_Nsmall + 6 gridYZ) bytes with the reduced D-matrix;
  - 31 bytes of particle arrays plus 48 bytes per solver vector for each occupied dipole.
With volume correction (ADDA's default) the dipole size d satisfies N d^3 = (4/3) pi a^3, so
kd = x (4 pi / (3 N))^(1/3) exactly, and y = |m| kd.

The time model is a prior with stated uncertainty, not a measurement:
  - one matrix-vector product costs C_MV * F log2 F CPU seconds, F the number of FFT grid points;
    C_MV = 2.0e-9 s comes from a 3D FFTW benchmark on this M4 (2026-11-06; 60 ms per 192^3
    transform, 89 ms per 128^3, at nice 10) times about 3.8 transforms per product, and agrees
    within a factor of 2 with ADDA's own log on Yurkin's machine (misc/parse_log/run1: 19.6 ms
    per product on a 64^3 grid);
  - QMR iterations to 1e-5 for LDR at about 10 dipoles per internal wavelength, from Yurkin,
    Maltsev and Hoekstra, JQSRT 106, 546 (2007), Table 1 (x = 20: m = 1.2: 86, 1.4: 1344, 1.6: 8496,
    1.8: 28171, 2.0: 58546; m = 1.05: 6 BiCGSTAB iterations, about 12 QMR), scaled to smaller x
    as x^alpha with alpha fitted to ADDA's sample log (x = 3.37, m = 1.5: 22 iterations); for the
    absorbing m = 3+0.1i there is no published anchor and 40 x^1.2 is a guess;
  - -eps 6 costs 1.25 times the iterations of -eps 5, -eps 8 2.2 times;
  - setup (FFTW planning, D-matrix) and the scattered fields from ADDA's two sample logs;
  - full IGT integrates the Green tensor over about box^3 voxel pairs at about 50 us each
    (a guess consistent with Yurkin's "several hundred iterations" for its initialization).
Expected quality: matvec time within a factor of 2; iteration counts within a factor of 3 for
real m up to 1.5 and worse (up to 10) for m = 2 and 3+0.1i. run_grid.py replaces both by
measured values as soon as runs finish.
"""

import math

TWO_PI = 2.0 * math.pi
MIB = 1048576.0

# Time-model constants (CPU seconds on one M4 performance core; see the module docstring).
C_MV = 2.0e-9          # per F*log2(F) for one matrix-vector product
C_FFT_SETUP = 10.0     # FFTW planning, in units of one matrix-vector product
T_FIXED = 0.05         # process start, particle, file output (s)
C_SCAT = 5.0e-9        # per dipole and scattering direction (two planes of ntheta+1 angles)
C_CUBATURE = 5.0e-5    # one Green-tensor cubature of full IGT (s)
# D-matrix initialization in units of one matrix-vector product, per interaction term
DMATRIX_MV = {"poi": 2.0, "fcd": 10.0, "igt_so": 6.0, "igt": 2.0}
EPS_FACTOR = {5: 1.0, 6: 1.25, 7: 1.6, 8: 2.2}

# QMR iterations to 1e-5 at x = 20, LDR, about 10 dipoles per internal wavelength (2007 paper).
_N20_TABLE = [(1.05, 12.0), (1.2, 86.0), (1.4, 1344.0), (1.6, 8496.0), (1.8, 28171.0), (2.0, 58546.0)]
_ALPHA_LOW, _ALPHA_HIGH = 0.4, 2.8   # exponent of x at m = 1.05 and at m >= 1.4
ITER_FLOOR = 10.0
BETA_Y = 0.2                          # iterations scale as (0.63 / y)^BETA_Y with refinement


def fft_fit(x, divis):
    """Smallest y >= x that is even, divisible by divis, and 2^a 3^b 5^c 7^d (11 or 13)^{0,1}."""
    while True:
        if x % 2 == 0 and x % divis == 0:
            y = x
            for p in (2, 3, 5, 7):
                while y % p == 0:
                    y //= p
            if y % 11 == 0:
                y //= 11
            elif y % 13 == 0:
                y //= 13
            if y == 1:
                return x
        x += 1


def fft_grid(box):
    return fft_fit(2 * box, 1), fft_fit(2 * box, 1), fft_fit(2 * box, 2)


_SPHERE_CACHE = {}


def sphere_dipoles(n):
    """Number of occupied voxels of ADDA's 'sphere' shape in an n x n x n box."""
    if n in _SPHERE_CACHE:
        return _SPHERE_CACHE[n]
    total = 0
    n2 = n * n
    for i in range(n):
        u2 = (2 * i + 1 - n) ** 2
        for j in range(n):
            rem = n2 - u2 - (2 * j + 1 - n) ** 2
            if rem < 0:
                continue
            s = math.isqrt(rem)
            if n % 2 == 0:
                total += 2 * ((s + 1) // 2)
            else:
                total += 2 * (s // 2) + 1
    _SPHERE_CACHE[n] = total
    return total


def ram_mib(box, ntheta=180, solver_vectors=8):
    """ADDA's 'Total memory usage' (MiB) for a sphere in a box^3 grid, QMR (8 vectors)."""
    gx, gy, gz = fft_grid(box)
    grid_yz = gy * gz
    dsize = 6 * gx * (gy // 2 + 1) * (gz // 2 + 1)
    local_nsmall = (gx // 2) * (grid_yz // 2)
    matvec = 16.0 * (dsize + 3 * local_nsmall + 6 * grid_yz)
    nreal = sphere_dipoles(box)
    others = (31 + 48 * solver_vectors) * nreal
    planes = 64.0 * (ntheta + 1)
    return (matvec + others + planes) / MIB


def kd_of(x, n_dipoles):
    """k d with volume correction: N d^3 = (4/3) pi a^3."""
    return x * (4.0 * math.pi / (3.0 * n_dipoles)) ** (1.0 / 3.0)


def default_box(x, mabs):
    """ADDA's grid for '-eq_rad x' without -grid or -dpl: max(ceil(10 |m| x / pi), 16)."""
    return max(int(math.ceil(10.0 * mabs * x / math.pi - 1e-9)), 16)


def describe(x, m, box):
    """Discretization numbers of one sphere run."""
    n = sphere_dipoles(box)
    kd = kd_of(x, n)
    mabs = abs(m)
    y = mabs * kd
    gx, gy, gz = fft_grid(box)
    return {"n_dipoles": n, "kd": kd, "y": y, "dpl_vacuum": TWO_PI / kd,
            "n_internal": TWO_PI / y, "fft": [gx, gy, gz], "fft_points": gx * gy * gz,
            "eta_igt_so": 1.0 - kd * kd / 24.0}


def t_matvec(fft_points):
    f = float(fft_points)
    return C_MV * f * math.log2(f)


def _interp(table, v):
    if v <= table[0][0]:
        return table[0][1]
    for (a, fa), (b, fb) in zip(table, table[1:]):
        if v <= b:
            t = (v - a) / (b - a)
            return math.exp(math.log(fa) + t * (math.log(fb) - math.log(fa)))
    return table[-1][1]


def iterations_prior(x, m, y, eps=6):
    """Prior QMR iteration count (zero initial field) for LDR; the same for every formulation."""
    m = complex(m)
    if m.imag > 0.05:
        base = 40.0 * x ** 1.2
    else:
        re = m.real
        n20 = _interp(_N20_TABLE, re)
        if re <= 1.05:
            alpha = _ALPHA_LOW
        elif re >= 1.4:
            alpha = _ALPHA_HIGH
        else:
            alpha = _ALPHA_LOW + (re - 1.05) / (1.4 - 1.05) * (_ALPHA_HIGH - _ALPHA_LOW)
        base = n20 * (x / 20.0) ** alpha
    base = max(base, ITER_FLOOR)
    refine = (0.63 / max(y, 1e-3)) ** BETA_Y
    return base * refine * EPS_FACTOR.get(int(eps), 1.25)


def interaction_kind(form_args):
    """'poi', 'fcd', 'igt_so' or 'igt' from a formulation's argument list, plus the IGT limit."""
    if "-int" not in form_args:
        return "poi", None
    i = form_args.index("-int")
    kind = form_args[i + 1]
    lim = None
    if kind == "igt" and i + 2 < len(form_args) and not form_args[i + 2].startswith("-"):
        lim = float(form_args[i + 2])
    return kind, lim


def cpu_prior(x, m, box, form_args, eps=6, ntheta=180, n_iter=None):
    """Prior CPU time (s) of one run, by component, and the number of matrix-vector products."""
    d = describe(x, m, box)
    tmv = t_matvec(d["fft_points"])
    kind, lim = interaction_kind(form_args)
    if n_iter is None:
        n_iter = iterations_prior(x, m, d["y"], eps)
    t_dm = DMATRIX_MV.get(kind, 2.0) * tmv
    if kind == "igt":
        if lim is None or lim * lim * 3 >= box * box:
            n_cub = box ** 3
        else:
            n_cub = (4.0 / 3.0) * math.pi * lim ** 3 / 8.0 + 8
        t_dm += C_CUBATURE * n_cub
    t_setup = T_FIXED + C_FFT_SETUP * tmv + 1e-8 * box ** 3
    t_solve = n_iter * tmv
    t_scat = C_SCAT * d["n_dipoles"] * 2 * (ntheta + 1)
    total = t_setup + t_dm + t_solve + t_scat
    return {"cpu_s": total, "t_setup": t_setup, "t_dmatrix": t_dm, "t_solve": t_solve,
            "t_scat": t_scat, "n_mv": n_iter, "t_mv": tmv}
