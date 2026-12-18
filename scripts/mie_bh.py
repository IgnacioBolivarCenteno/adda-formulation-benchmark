"""Mie scattering by a homogeneous sphere, written from the BHMIE algorithm of
Bohren and Huffman, "Absorption and Scattering of Light by Small Particles"
(Wiley, 1983), chapter 4 and appendix A.

Conventions, which are also ADDA's (see docs/mie-reference.md):
- time dependence exp(-i omega t); relative refractive index m = n + i k with
  k >= 0 for an absorbing sphere;
- size parameter x = 2 pi a / lambda, with a the sphere radius and lambda the
  wavelength in the host medium;
- amplitude matrix elements S1, S2 as in Bohren and Huffman (chapters 3 and 4),
  so the far field is exp(ikr)/(-ikr) times S applied to the incident field;
- Mueller matrix elements as in Bohren and Huffman Eq. (3.16): dimensionless and
  not normalized, so that dCsca/dOmega = S11/k^2 for unpolarized light;
- scattering angle theta in degrees, measured from the incident direction.

Algorithm:
- n_stop = int(x + 4 x^(1/3) + 2) terms of the series;
- logarithmic derivative D_n(mx) by downward recurrence
  D_{n-1} = n/(mx) - 1/(D_n + n/(mx)) from D = 0 at n = int(max(n_stop, |mx|)) + 15 + int(6 |mx|^(1/3)).
  BHMIE itself starts 15 terms above max(n_stop, |mx|); for |mx| above about
  30 that leaves relative errors of 1e-8 (m = 3+0.1i, x = 15) to 2e-6 (m = 3,
  x = 15) in a_n and b_n, because the start error is damped only in the few
  orders just above |mx|. The extra 6 |mx|^(1/3) orders bring the error below
  1e-15 for |mx| up to 200 (checked against a start 800 orders higher);
- Riccati-Bessel functions psi_n(x) = x j_n(x) and chi_n(x) = -x y_n(x) by
  upward recurrence from n = -1 and n = 0, xi_n = psi_n - i chi_n;
- a_n, b_n in the logarithmic-derivative form used by BHMIE;
- angular functions pi_n, tau_n by upward recurrence.

Usage as a module:  mie_bh(m, x, theta_deg) -> dict (see its docstring).
Usage from the shell:
    python scripts/mie_bh.py --x 5.213 --m 1.55 --theta 0:180:9
"""

import argparse
import sys

import numpy as np


def nstop_bh(x):
    """Number of series terms used by BHMIE: int(x + 4 x^(1/3) + 2)."""
    return int(x + 4.0 * x ** (1.0 / 3.0) + 2.0)


def mie_coefficients(m, x, nstop=None, pad=None):
    """Scattering coefficients a_n, b_n for n = 1..nstop.

    m: complex relative refractive index (Im m >= 0 absorbs).
    x: size parameter.
    nstop: number of terms (default nstop_bh(x)).
    pad: the downward recurrence for D_n starts at int(max(nstop, |mx|)) + pad
         (default 15 + int(6 |mx|^(1/3)); pad=15 reproduces BHMIE's start).
    Returns (a, b), complex arrays of length nstop; a[0] is a_1.
    """
    m = complex(m)
    x = float(x)
    if x <= 0:
        raise ValueError("size parameter must be positive")
    if nstop is None:
        nstop = nstop_bh(x)
    y = m * x
    if pad is None:
        pad = 15 + int(6.0 * abs(y) ** (1.0 / 3.0))
    nmx = int(max(nstop, abs(y))) + pad

    # Logarithmic derivative D_n(y) = psi_n'(y)/psi_n(y), downward recurrence:
    # D_{n-1} = n/y - 1/(D_n + n/y), started from D_nmx = 0.
    d = np.zeros(nmx + 1, dtype=complex)
    for n in range(nmx, 0, -1):
        d[n - 1] = n / y - 1.0 / (d[n] + n / y)

    # Riccati-Bessel functions at order n-2 and n-1, upward recurrence
    # f_n = (2n-1)/x f_{n-1} - f_{n-2}, from psi_{-1} = cos x, psi_0 = sin x,
    # chi_{-1} = -sin x, chi_0 = cos x.
    psi_nm2, psi_nm1 = np.cos(x), np.sin(x)
    chi_nm2, chi_nm1 = -np.sin(x), np.cos(x)
    xi_nm1 = complex(psi_nm1, -chi_nm1)

    a = np.empty(nstop, dtype=complex)
    b = np.empty(nstop, dtype=complex)
    for n in range(1, nstop + 1):
        psi_n = (2.0 * n - 1.0) / x * psi_nm1 - psi_nm2
        chi_n = (2.0 * n - 1.0) / x * chi_nm1 - chi_nm2
        xi_n = complex(psi_n, -chi_n)
        ta = d[n] / m + n / x
        tb = m * d[n] + n / x
        a[n - 1] = (ta * psi_n - psi_nm1) / (ta * xi_n - xi_nm1)
        b[n - 1] = (tb * psi_n - psi_nm1) / (tb * xi_n - xi_nm1)
        psi_nm2, psi_nm1 = psi_nm1, psi_n
        chi_nm2, chi_nm1 = chi_nm1, chi_n
        xi_nm1 = xi_n
    return a, b


def amplitude_functions(a, b, theta_deg):
    """Amplitude matrix elements S1(theta), S2(theta) from a_n, b_n.

    pi_n and tau_n by upward recurrence:
    pi_n = (2n-1)/(n-1) mu pi_{n-1} - n/(n-1) pi_{n-2}, pi_0 = 0, pi_1 = 1;
    tau_n = n mu pi_n - (n+1) pi_{n-1}.
    """
    theta = np.radians(np.atleast_1d(np.asarray(theta_deg, dtype=float)))
    mu = np.cos(theta)
    s1 = np.zeros(mu.shape, dtype=complex)
    s2 = np.zeros(mu.shape, dtype=complex)
    pi_nm2 = np.zeros_like(mu)  # pi_0
    pi_nm1 = np.ones_like(mu)   # pi_1
    for n in range(1, len(a) + 1):
        if n == 1:
            pi_n = pi_nm1
            pi_prev = pi_nm2
        else:
            pi_n = ((2.0 * n - 1.0) * mu * pi_nm1 - n * pi_nm2) / (n - 1.0)
            pi_prev = pi_nm1
        tau_n = n * mu * pi_n - (n + 1.0) * pi_prev
        fn = (2.0 * n + 1.0) / (n * (n + 1.0))
        s1 += fn * (a[n - 1] * pi_n + b[n - 1] * tau_n)
        s2 += fn * (a[n - 1] * tau_n + b[n - 1] * pi_n)
        if n > 1:
            pi_nm2, pi_nm1 = pi_nm1, pi_n
    return s1, s2


def mueller_from_amplitude(s1, s2):
    """Non-zero Mueller elements of a sphere, Bohren and Huffman Eq. (3.16).

    S11 = (|S1|^2 + |S2|^2)/2, S12 = (|S2|^2 - |S1|^2)/2,
    S33 = Re(S1 S2*), S34 = Im(S2 S1*); also S22 = S11, S21 = S12,
    S44 = S33, S43 = -S34. This is ADDA's ComputeMuellerMatrix
    (src/CalculateE.c) with S3 = S4 = 0.
    """
    p1 = np.abs(s1) ** 2
    p2 = np.abs(s2) ** 2
    s11 = 0.5 * (p1 + p2)
    s12 = 0.5 * (p2 - p1)
    s33 = np.real(s1 * np.conj(s2))
    s34 = np.imag(s2 * np.conj(s1))
    return s11, s12, s33, s34


def mie_bh(m, x, theta_deg=None, nstop=None, pad=None):
    """Integral and (optionally) angular scattering quantities of a sphere.

    Returns a dict with
      qext, qsca, qabs, qback, g, nstop  (efficiencies over pi a^2);
      and, when theta_deg is given: theta_deg, s1, s2, s11, s12, s33, s34.
    qabs is computed as qext - qsca.
    """
    a, b = mie_coefficients(m, x, nstop=nstop, pad=pad)
    n = np.arange(1, len(a) + 1, dtype=float)
    x2 = float(x) ** 2
    qext = 2.0 / x2 * np.sum((2.0 * n + 1.0) * (a.real + b.real))
    qsca = 2.0 / x2 * np.sum((2.0 * n + 1.0) * (np.abs(a) ** 2 + np.abs(b) ** 2))
    # Asymmetry parameter from the coefficients (Bohren and Huffman, chapter 4).
    nn = n[:-1]
    gq = np.sum(nn * (nn + 2.0) / (nn + 1.0)
                * np.real(a[:-1] * np.conj(a[1:]) + b[:-1] * np.conj(b[1:])))
    gq += np.sum((2.0 * n + 1.0) / (n * (n + 1.0)) * np.real(a * np.conj(b)))
    g = 4.0 / x2 * gq / qsca
    sign = (-1.0) ** n
    qback = abs(np.sum((2.0 * n + 1.0) * sign * (a - b))) ** 2 / x2
    out = {"qext": qext, "qsca": qsca, "qabs": qext - qsca, "qback": qback,
           "g": g, "nstop": len(a)}
    if theta_deg is not None:
        s1, s2 = amplitude_functions(a, b, theta_deg)
        s11, s12, s33, s34 = mueller_from_amplitude(s1, s2)
        out.update({"theta_deg": np.atleast_1d(np.asarray(theta_deg, dtype=float)),
                    "s1": s1, "s2": s2, "s11": s11, "s12": s12,
                    "s33": s33, "s34": s34})
    return out


def parse_m(text):
    """Parse a refractive index such as '1.5', '3+0.1j' or '1.5+0.5i'."""
    return complex(text.strip().replace("i", "j").replace(" ", ""))


def parse_theta(text):
    """'start:stop:step' in degrees (stop included) or a comma list."""
    if ":" in text:
        start, stop, step = (float(v) for v in text.split(":"))
        count = int(round((stop - start) / step)) + 1
        return start + step * np.arange(count)
    return np.array([float(v) for v in text.split(",")])


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--x", type=float, required=True, help="size parameter")
    p.add_argument("--m", type=parse_m, required=True,
                   help="relative refractive index, e.g. 1.5 or 3+0.1j")
    p.add_argument("--theta", default=None,
                   help="angles in degrees: start:stop:step or a comma list")
    args = p.parse_args(argv)
    theta = parse_theta(args.theta) if args.theta else None
    r = mie_bh(args.m, args.x, theta)
    print(f"x = {args.x!r}  m = {args.m!r}  nstop = {r['nstop']}")
    for k in ("qext", "qsca", "qabs", "qback", "g"):
        print(f"{k:6s} = {r[k]: .15e}")
    if theta is not None:
        print("theta s11 s12 s33 s34 (Bohren and Huffman / ADDA convention)")
        for i, t in enumerate(r["theta_deg"]):
            print(f"{t:8.3f} {r['s11'][i]: .10e} {r['s12'][i]: .10e} "
                  f"{r['s33'][i]: .10e} {r['s34'][i]: .10e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
