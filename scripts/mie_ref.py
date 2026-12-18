"""Exact Mie reference tables for comparison with ADDA, from two independent codes.

Code 1 ("bh"): scripts/mie_bh.py, written from the Bohren and Huffman (1983)
BHMIE recurrences. Its values are the reference.
Code 2 ("mp"): miepython (version recorded in the metadata), used as an
independent cross-check.

All quantities follow ADDA's conventions (docs/mie-reference.md): exp(-i omega t),
Im m >= 0 for absorption, amplitude matrix S1, S2 as in Bohren and Huffman,
Mueller elements as in Bohren and Huffman Eq. (3.16) (dimensionless, not
normalized), scattering angle theta in degrees from the incident direction,
efficiencies over pi a^2 with a the sphere radius (ADDA: the volume-equivalent
radius, so x is the "Volume-equivalent size parameter" printed in ADDA's log).
miepython uses m = n - ik, so its amplitudes are the complex conjugates of
these: the script passes conj(m) to miepython, conjugates S1 and S2, and flips
the sign of S34 from miepython's phase matrix.

Outputs (in --out, default results/mie_ref), with <name> from --name:
  <name>_integral.csv    one row per (x, m): qext, qsca, qabs, g, qback for
                         both codes and their relative differences;
  <name>_angular.csv.gz  one row per (x, m, theta): s11, s12, s33, s34, S1,
                         S2 for both codes and their differences;
  <name>_meta.json       command line, versions, conventions, angle grid and
                         the largest difference of each quantity.
The CSV files have one header line; numbers are written with 17 significant
digits. numpy.genfromtxt(path, delimiter=",", names=True) reads both files
(it decompresses .gz itself).

Examples:
  .venv/bin/python scripts/mie_ref.py --x 1 2 3 --m 1.5 3+0.1j --ntheta 180 --name demo
  .venv/bin/python scripts/mie_ref.py --cases cases.csv --ntheta 180 --name run1
where cases.csv has the header x,m_re,m_im and one sphere per line.
"""

import argparse
import csv
import datetime as _dt
import gzip
import json
import os
import platform
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mie_bh import mie_bh, parse_m  # noqa: E402

DEFAULT_OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                           "results", "mie_ref")

INTEGRAL_COLUMNS = [
    "case", "x", "m_re", "m_im", "nstop_bh",
    "qext_bh", "qext_mp", "qext_rel",
    "qsca_bh", "qsca_mp", "qsca_rel",
    "qabs_bh", "qabs_mp", "qabs_diff_over_qext",
    "g_bh", "g_mp", "g_rel",
    "qback_bh", "qback_mp", "qback_rel",
    "trunc_q", "trunc_s11",
]

ANGULAR_COLUMNS = [
    "case", "x", "m_re", "m_im", "i_theta", "theta_deg", "theta_adda",
    "s11_bh", "s11_mp", "s11_rel",
    "s12_bh", "s12_mp", "s12_diff_over_s11",
    "s33_bh", "s33_mp", "s33_diff_over_s11",
    "s34_bh", "s34_mp", "s34_diff_over_s11",
    "s1_re_bh", "s1_im_bh", "s2_re_bh", "s2_im_bh",
    "s1_re_mp", "s1_im_mp", "s2_re_mp", "s2_im_mp",
    "s1_rel", "s2_rel",
]

# Quantities summarized in the metadata, with the column that holds the difference.
SUMMARY = [
    ("qext", "qext_rel", "integral"),
    ("qsca", "qsca_rel", "integral"),
    ("qabs (diff/qext)", "qabs_diff_over_qext", "integral"),
    ("g", "g_rel", "integral"),
    ("qback", "qback_rel", "integral"),
    ("s11", "s11_rel", "angular"),
    ("s12 (diff/s11)", "s12_diff_over_s11", "angular"),
    ("s33 (diff/s11)", "s33_diff_over_s11", "angular"),
    ("s34 (diff/s11)", "s34_diff_over_s11", "angular"),
    ("S1", "s1_rel", "angular"),
    ("S2", "s2_rel", "angular"),
]

# Size of the series-truncation error of the reference (not part of the tolerance check).
TRUNCATION_SUMMARY = [
    ("qext, qsca, g, qback", "trunc_q", "integral"),
    ("s11", "trunc_s11", "integral"),
]

# Difference columns are diagnostics: four significant digits are enough.
DIFF_COLUMNS = {c for c in INTEGRAL_COLUMNS + ANGULAR_COLUMNS
                if c.endswith("_rel") or "_diff_over_" in c or c.startswith("trunc_")}


def rel(a, b):
    """|a - b| / |b|, elementwise (b is miepython's value)."""
    a = np.asarray(a)
    b = np.asarray(b)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.abs(a - b) / np.abs(b)


def adda_angles(ntheta):
    """ADDA's scattering-plane grid: theta_i = i*180/ntheta, i = 0..ntheta."""
    return np.arange(ntheta + 1) * (180.0 / ntheta)


def parse_theta(text):
    """'start:stop:step' in degrees (stop included) or a comma list."""
    if ":" in text:
        start, stop, step = (float(v) for v in text.split(":"))
        count = int(round((stop - start) / step)) + 1
        return start + step * np.arange(count)
    return np.array([float(v) for v in text.split(",")])


def read_cases(path):
    cases = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            cases.append((float(row["x"]), complex(float(row["m_re"]), float(row["m_im"]))))
    return cases


def miepython_side(mp, m, x, theta_deg):
    """miepython results mapped to ADDA's (Bohren and Huffman's) conventions."""
    mw = complex(m.real, -abs(m.imag))  # miepython's m = n - ik
    qext, qsca, qback, g = (float(v) for v in mp.efficiencies_mx(mw, x))
    mu = np.cos(np.radians(theta_deg))
    s1w, s2w = mp.S1_S2(mw, x, mu, norm="wiscombe")
    p = mp.phase_matrix(mw, x, mu, norm="wiscombe")
    p = p.reshape(4, 4, -1)
    return {
        "qext": qext, "qsca": qsca, "qabs": qext - qsca, "g": g, "qback": qback,
        "s1": np.conj(np.asarray(s1w)), "s2": np.conj(np.asarray(s2w)),
        "s11": p[0, 0], "s12": p[0, 1], "s33": p[2, 2], "s34": -p[2, 3],
    }


def fmt(v, short=False):
    if isinstance(v, str):
        return v
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    return format(float(v), ".3e" if short else ".17g")


def build(cases, theta_deg):
    import miepython as mp
    integral_rows = []
    angular_rows = []
    for k, (x, m) in enumerate(cases):
        b = mie_bh(m, x, theta_deg)
        q = miepython_side(mp, m, x, theta_deg)
        # Truncation estimate: change of the reference when 10 more terms are added.
        bt = mie_bh(m, x, theta_deg, nstop=b["nstop"] + 10)
        trunc_q = max(float(rel(b[name], bt[name])) for name in ("qext", "qsca", "g", "qback"))
        trunc_s11 = float(np.max(rel(b["s11"], bt["s11"])))
        integral_rows.append({
            "case": k, "x": x, "m_re": m.real, "m_im": m.imag, "nstop_bh": b["nstop"],
            "qext_bh": b["qext"], "qext_mp": q["qext"], "qext_rel": rel(b["qext"], q["qext"]),
            "qsca_bh": b["qsca"], "qsca_mp": q["qsca"], "qsca_rel": rel(b["qsca"], q["qsca"]),
            "qabs_bh": b["qabs"], "qabs_mp": q["qabs"],
            "qabs_diff_over_qext": abs(b["qabs"] - q["qabs"]) / abs(q["qext"]),
            "g_bh": b["g"], "g_mp": q["g"], "g_rel": rel(b["g"], q["g"]),
            "qback_bh": b["qback"], "qback_mp": q["qback"], "qback_rel": rel(b["qback"], q["qback"]),
            "trunc_q": trunc_q, "trunc_s11": trunc_s11,
        })
        s11d = rel(b["s11"], q["s11"])
        d12 = np.abs(b["s12"] - q["s12"]) / q["s11"]
        d33 = np.abs(b["s33"] - q["s33"]) / q["s11"]
        d34 = np.abs(b["s34"] - q["s34"]) / q["s11"]
        r1 = rel(b["s1"], q["s1"])
        r2 = rel(b["s2"], q["s2"])
        for i, t in enumerate(theta_deg):
            angular_rows.append({
                "case": k, "x": x, "m_re": m.real, "m_im": m.imag, "i_theta": i,
                "theta_deg": t, "theta_adda": format(t, ".2f"),
                "s11_bh": b["s11"][i], "s11_mp": q["s11"][i], "s11_rel": s11d[i],
                "s12_bh": b["s12"][i], "s12_mp": q["s12"][i], "s12_diff_over_s11": d12[i],
                "s33_bh": b["s33"][i], "s33_mp": q["s33"][i], "s33_diff_over_s11": d33[i],
                "s34_bh": b["s34"][i], "s34_mp": q["s34"][i], "s34_diff_over_s11": d34[i],
                "s1_re_bh": b["s1"][i].real, "s1_im_bh": b["s1"][i].imag,
                "s2_re_bh": b["s2"][i].real, "s2_im_bh": b["s2"][i].imag,
                "s1_re_mp": q["s1"][i].real, "s1_im_mp": q["s1"][i].imag,
                "s2_re_mp": q["s2"][i].real, "s2_im_mp": q["s2"][i].imag,
                "s1_rel": r1[i], "s2_rel": r2[i],
            })
    return integral_rows, angular_rows


def write_csv(path, columns, rows):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "wt", newline="") as f:
        w = csv.writer(f)
        w.writerow(columns)
        for r in rows:
            w.writerow([fmt(r[c], c in DIFF_COLUMNS) for c in columns])


def summarize(integral_rows, angular_rows, entries=SUMMARY):
    """Largest value of each difference column, with the (x, m, theta) where it occurs."""
    out = {}
    tables = {"integral": integral_rows, "angular": angular_rows}
    for label, col, table in entries:
        rows = [r for r in tables[table] if np.isfinite(r[col])]
        if not rows:
            out[label] = None
            continue
        worst = max(rows, key=lambda r: r[col])
        entry = {"max": float(worst[col]), "x": worst["x"],
                 "m": f"{worst['m_re']}{worst['m_im']:+}j"}
        if table == "angular":
            entry["theta_deg"] = float(worst["theta_deg"])
        out[label] = entry
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description="Exact Mie reference tables (two codes) in ADDA's conventions.")
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--cases", help="CSV file with header x,m_re,m_im (one sphere per line)")
    src.add_argument("--x", type=float, nargs="+", help="size parameters (combined with every --m)")
    p.add_argument("--m", type=parse_m, nargs="+", help="refractive indices, e.g. 1.5 3+0.1j")
    ang = p.add_mutually_exclusive_group()
    ang.add_argument("--ntheta", type=int, default=None,
                     help="ADDA's -ntheta: theta_i = i*180/ntheta, i = 0..ntheta (default 180)")
    ang.add_argument("--theta", help="angles in degrees: start:stop:step or a comma list")
    p.add_argument("--out", default=DEFAULT_OUT, help="output folder (default results/mie_ref)")
    p.add_argument("--name", default="mie_ref", help="file name prefix")
    p.add_argument("--tol", type=float, default=1e-10,
                   help="exit with status 2 if any largest difference exceeds this (default 1e-10)")
    args = p.parse_args(argv)

    if args.cases:
        cases = read_cases(args.cases)
    else:
        if not args.m:
            p.error("--x needs --m")
        cases = [(x, m) for x in args.x for m in args.m]
    if args.theta:
        theta = parse_theta(args.theta)
        grid = {"type": "explicit", "spec": args.theta}
    else:
        nt = args.ntheta if args.ntheta else 180
        theta = adda_angles(nt)
        grid = {"type": "adda_ntheta", "ntheta": nt,
                "rule": "theta_i = i*180/ntheta (ADDA src/CalculateE.c), printed by ADDA with %.2f"}

    integral_rows, angular_rows = build(cases, theta)
    os.makedirs(args.out, exist_ok=True)
    f_int = os.path.join(args.out, f"{args.name}_integral.csv")
    f_ang = os.path.join(args.out, f"{args.name}_angular.csv.gz")
    f_meta = os.path.join(args.out, f"{args.name}_meta.json")
    write_csv(f_int, INTEGRAL_COLUMNS, integral_rows)
    write_csv(f_ang, ANGULAR_COLUMNS, angular_rows)

    import miepython
    summary = summarize(integral_rows, angular_rows)
    trunc_summary = summarize(integral_rows, angular_rows, TRUNCATION_SUMMARY)
    worst = max((v["max"] for v in summary.values() if v is not None), default=0.0)
    meta = {
        "created_utc": _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "command": " ".join([os.path.relpath(sys.executable)] + [os.path.relpath(sys.argv[0])] + sys.argv[1:])
                   if argv is None else "mie_ref.main(" + repr(argv) + ")",
        "python": platform.python_version(),
        "numpy": np.__version__,
        "miepython": miepython.__version__,
        "reference_code": "scripts/mie_bh.py (Bohren and Huffman 1983 BHMIE recurrences)",
        "crosscheck_code": ("miepython: efficiencies_mx(conj m, x); S1_S2(conj m, x, mu, norm='wiscombe') "
                            "conjugated; phase_matrix(conj m, x, mu, norm='wiscombe') with S34 sign flipped"),
        "conventions": ("ADDA = Bohren and Huffman: exp(-i omega t); m = n + ik, k >= 0; "
                        "far field exp(ikr)/(-ikr) [S2 S3; S4 S1]; Mueller elements B&H Eq. 3.16, "
                        "dimensionless, not normalized (dCsca/dOmega = S11/k^2); theta in degrees "
                        "from the incident direction; Q = C/(pi a^2)"),
        "difference_definitions": {
            "*_rel": "|bh - mp| / |mp|",
            "qabs_diff_over_qext": "|qabs_bh - qabs_mp| / qext_mp (qabs is 0 up to rounding for real m)",
            "s12/s33/s34_diff_over_s11": "|bh - mp| / s11_mp (these elements cross zero)",
            "s1_rel, s2_rel": "|S_bh - S_mp| / |S_mp| (complex)",
        },
        "angle_grid": grid,
        "n_angles": int(len(theta)),
        "cases": [{"case": k, "x": x, "m_re": m.real, "m_im": m.imag} for k, (x, m) in enumerate(cases)],
        "largest_difference": summary,
        "truncation_estimate": {
            "definition": ("largest relative change of the reference (mie_bh) when 10 terms are added "
                           "to n_stop = int(x + 4 x^(1/3) + 2); trunc_q is the largest over qext, qsca, "
                           "g, qback, trunc_s11 the largest over angles; not part of the tolerance check"),
            "largest": trunc_summary,
        },
        "tolerance": args.tol,
        "within_tolerance": bool(worst <= args.tol),
        "files": [os.path.basename(f_int), os.path.basename(f_ang)],
    }
    with open(f_meta, "w") as f:
        json.dump(meta, f, indent=2)

    print(f"{len(cases)} spheres x {len(theta)} angles -> {f_int}, {f_ang}, {f_meta}")
    print("largest difference between the two codes:")
    for label, entry in summary.items():
        if entry is None:
            print(f"  {label:18s} n/a")
            continue
        where = f"x={entry['x']}, m={entry['m']}"
        if "theta_deg" in entry:
            where += f", theta={entry['theta_deg']:.4g}"
        print(f"  {label:18s} {entry['max']:.2e}   ({where})")
    print("series truncation estimate of the reference (10 more terms):")
    for label, entry in trunc_summary.items():
        print(f"  {label:18s} {entry['max']:.2e}   (x={entry['x']}, m={entry['m']})")
    if worst > args.tol:
        print(f"WARNING: largest difference {worst:.2e} exceeds tolerance {args.tol:.0e}")
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
