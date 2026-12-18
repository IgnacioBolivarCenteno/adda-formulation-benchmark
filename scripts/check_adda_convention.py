"""Compare one ADDA sphere run with the Mie reference, to check that the conventions match.

Reads from an ADDA output folder:
  log          the "Volume-equivalent size parameter" and the "refractive index" (one domain);
  CrossSec-Y   (or CrossSec-X, or CrossSec) Qext, Qabs and, when ADDA computed them, Qsca and g;
  mueller      the Mueller matrix in the scattering plane, theta from 0 to 180 degrees;
  ampl         the amplitude matrix, if the run used -scat_matr ampl or both.
and prints, against scripts/mie_bh.py at the same x and m:
  - the relative differences of the efficiencies (and of g_z);
  - the ratio ADDA/Mie of S11 in the forward direction and the spread of the S11 differences;
  - how often the signs of S12, S33 and S34 agree with Mie where |S_ij/S11| > 0.05;
  - S1(0) and S2(0) from both, if ampl exists.
A convention mismatch shows as a constant factor in S11 or Q, a shifted angle axis, or flipped
signs of S12, S33 or S34 at most angles. Discretization error shows as differences of a few
percent that shrink when the dipole grid is refined.

Usage:
  .venv/bin/python scripts/check_adda_convention.py RUN_FOLDER
  .venv/bin/python scripts/check_adda_convention.py vendor/adda/sample/run000_sphere_g16_m1.5
"""

import argparse
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mie_bh import mie_bh  # noqa: E402


def read_log(run):
    text = open(os.path.join(run, "log"), encoding="latin-1").read()
    mx = re.search(r"Volume-equivalent size parameter:\s*([0-9.eE+-]+)", text)
    mm = re.search(r"refractive index:\s*([^\s]+)", text)
    if not mx or not mm:
        raise SystemExit("log lacks the size parameter or the refractive index")
    if re.search(r"refractive index:\s*1\.\s", text):
        raise SystemExit("several refractive indices in log; this check handles one domain")
    m = complex(mm.group(1).replace("i", "j"))
    return float(mx.group(1)), m


def read_crosssec(run):
    for name in ("CrossSec-Y", "CrossSec-X", "CrossSec"):
        path = os.path.join(run, name)
        if os.path.exists(path):
            out = {}
            for line in open(path, encoding="latin-1"):
                if "=" in line:
                    key, val = (s.strip() for s in line.split("=", 1))
                    if val.startswith("("):
                        out[key] = [float(v) for v in val.strip("()").split(",")]
                    else:
                        out[key] = float(val)
            return name, out
    return None, {}


def exact_angles(theta_file):
    """ADDA prints theta_i = i*dtheta with two decimals; rebuild the exact values."""
    n = len(theta_file) - 1
    exact = np.arange(n + 1) * (theta_file[-1] / n)
    if np.max(np.abs(exact - theta_file)) > 0.0051:
        raise SystemExit("mueller angles are not a uniform grid starting at 0")
    return exact


def main(argv=None):
    p = argparse.ArgumentParser(description="Check an ADDA sphere run against Mie (conventions).")
    p.add_argument("run", help="ADDA output folder")
    args = p.parse_args(argv)

    x, m = read_log(args.run)
    print(f"run: {args.run}")
    print(f"x (volume-equivalent) = {x}, m = {m}")
    cs_name, cs = read_crosssec(args.run)
    mie = mie_bh(m, x)
    if cs_name:
        print(f"{cs_name}:")
        for key, mkey in (("Qext", "qext"), ("Qabs", "qabs"), ("Qsca", "qsca")):
            if key in cs:
                ref = mie[mkey]
                diff = cs[key] - ref
                if mkey == "qabs" and m.imag == 0:
                    scale, note = mie["qext"], " (divided by Qext: Mie Qabs is 0)"
                else:
                    scale, note = abs(ref), ""
                print(f"  {key}: ADDA {cs[key]:.10g}  Mie {ref:.10g}  rel. diff {diff / scale:+.3e}{note}")
        if "g" in cs:
            g = cs["g"][2]
            print(f"  g_z: ADDA {g:.10g}  Mie {mie['g']:.10g}  rel. diff {(g - mie['g']) / mie['g']:+.3e}")

    path = os.path.join(args.run, "mueller")
    if os.path.exists(path):
        d = np.genfromtxt(path, names=True)
        if d["theta"][-1] > 180.0001:
            raise SystemExit("mueller covers more than 180 degrees; this check expects a symmetric sphere")
        theta = exact_angles(d["theta"])
        r = mie_bh(m, x, theta)
        rel11 = d["s11"] / r["s11"] - 1
        print(f"mueller ({len(theta)} angles, step {theta[1]:.6g} deg):")
        print(f"  S11(0) ADDA/Mie = {d['s11'][0] / r['s11'][0]:.6f}")
        print(f"  S11 rel. diff over angles: median {np.median(np.abs(rel11)):.2e}, "
              f"max {np.max(np.abs(rel11)):.2e} at {theta[np.argmax(np.abs(rel11))]:.2f} deg")
        for el in ("s12", "s33", "s34"):
            mask = np.abs(r[el] / r["s11"]) > 0.05
            if mask.any():
                agree = np.mean(np.sign(d[el][mask]) == np.sign(r[el][mask]))
                print(f"  sign of {el.upper()} agrees with Mie at {100 * agree:.0f}% of the "
                      f"{mask.sum()} angles where |{el.upper()}/S11| > 0.05")
        sym = max(np.max(np.abs(d["s43"] + d["s34"])), np.max(np.abs(d["s44"] - d["s33"])))
        print(f"  sphere symmetry in ADDA's file: max |S43+S34|, |S44-S33| = {sym:.2e}")

    path = os.path.join(args.run, "ampl")
    if os.path.exists(path):
        a = np.genfromtxt(path, names=True)
        theta = exact_angles(a["theta"])
        r = mie_bh(m, x, theta)
        s1 = a["s1r"] + 1j * a["s1i"]
        s2 = a["s2r"] + 1j * a["s2i"]
        print("ampl:")
        print(f"  S1(0): ADDA {s1[0]:.6g}  Mie {r['s1'][0]:.6g}")
        print(f"  S2(0): ADDA {s2[0]:.6g}  Mie {r['s2'][0]:.6g}")
        print(f"  max |S1 - S1_Mie| / max|S1_Mie| = {np.max(np.abs(s1 - r['s1'])) / np.max(np.abs(r['s1'])):.2e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
