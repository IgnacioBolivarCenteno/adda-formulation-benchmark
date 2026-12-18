"""Check both Mie codes against published benchmark values.

1. Wiscombe's MIEV0 test cases (W. J. Wiscombe, "Mie scattering calculations:
   advances in technique and fast, vector-speed computer codes", NCAR Technical
   Note NCAR/TN-140+STR, 1979, revised 1996, doi:10.5065/D6ZP4414). The
   "correct answers" below are the ones in Wiscombe's test driver MVTstNew.f,
   distributed with MIEV0 (computed on a Cray with 14-digit precision and
   printed to 7 significant digits); copied from the mirror
   https://github.com/cfinch/Mie_scattering/tree/master/Wiscombe (commit
   19a38ef, 2013-04-17, which cites the original NASA GSFC ftp site). The
   perfectly conducting cases 1-4 are left out.
   Wiscombe's refractive index has a negative imaginary part and his S1, S2
   are those of van de Hulst; MIEV.doc states that the complex conjugates are
   the amplitudes for a positive imaginary part, which is the Bohren and
   Huffman (and ADDA) convention used here.
   The angles are 0, 30, ..., 180 degrees; g = GQSC / QSCA.

2. The sample output of BHMIE in Bohren and Huffman (1983), appendix A:
   sphere radius 0.525, wavelength 0.6328 (x = 5.21282), m = 1.55, printed
   QSCA = 3.10543, QEXT = 3.10543, QBACK = 2.92534. These three values are
   quoted without the printed page at hand; check them against the book before
   citing them.

Usage:
    .venv/bin/python scripts/mie_benchmarks.py [--csv results/mie_ref/benchmarks.csv]
"""

import argparse
import csv
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mie_bh import mie_bh  # noqa: E402

ANGLES_DEG = [0.0, 30.0, 60.0, 90.0, 120.0, 150.0, 180.0]

# Wiscombe's test answers, cases 5-19 (keys are his case numbers).
# m_wiscombe has Wiscombe's sign convention (Im <= 0); s1, s2 are his amplitudes.
WISCOMBE_CASES = {5: {'x': 0.099,
     'm_wiscombe': (0.75+0j),
     'qext': 7.417859e-06,
     'qsca': 7.417859e-06,
     'gqsc': 1.074279e-08,
     's1': [(1.817558e-08-0.0001654225j),
            (1.817558e-08-0.0001653815j),
            (1.817558e-08-0.0001652694j),
            (1.817558e-08-0.0001651163j),
            (1.817558e-08-0.0001649631j),
            (1.817558e-08-0.000164851j),
            (1.817558e-08-0.00016481j)],
     's2': [(1.817558e-08-0.0001654225j),
            (1.574051e-08-0.0001432172j),
            (9.087788e-09-8.261265e-05j),
            (9.797186e-23+2.938374e-08j),
            (-9.087788e-09+8.25036e-05j),
            (-1.574051e-08+0.0001427725j),
            (-1.817558e-08+0.00016481j)]},
 6: {'x': 0.101,
     'm_wiscombe': (0.75+0j),
     'qext': 8.033542e-06,
     'qsca': 8.033542e-06,
     'gqsc': 1.211e-08,
     's1': [(2.048754e-08-0.0001756419j),
            (2.048754e-08-0.0001755965j),
            (2.048753e-08-0.0001754726j),
            (2.048751e-08-0.0001753033j),
            (2.04875e-08-0.0001751341j),
            (2.048749e-08-0.0001750103j),
            (2.048749e-08-0.000174965j)],
     's2': [(2.048754e-08-0.0001756419j),
            (1.774273e-08-0.0001520629j),
            (1.024377e-08-8.771198e-05j),
            (1.845057e-15+3.24727e-08j),
            (-1.024375e-08+8.759147e-05j),
            (-1.774269e-08+0.0001515715j),
            (-2.048749e-08+0.000174965j)]},
 7: {'x': 10.0,
     'm_wiscombe': (0.75+0j),
     'qext': 2.232265,
     'qsca': 2.232265,
     'gqsc': 2.001164,
     's1': [(55.80662-9.758097j),
            (-7.672879+10.87317j),
            (3.587894-1.756177j),
            (-1.785905-0.05232828j),
            (1.537971-0.08329374j),
            (-0.4140427+0.1876851j),
            (-1.078568-0.03608807j)],
     's2': [(55.80662-9.758097j),
            (-10.92923+9.629667j),
            (3.427411+0.08082691j),
            (-0.5148748-0.7027288j),
            (-0.6908338+0.2152693j),
            (0.5247557-0.1923391j),
            (1.078568+0.03608807j)]},
 8: {'x': 1000.0,
     'm_wiscombe': (0.75+0j),
     'qext': 1.997908,
     'qsca': 1.997908,
     'gqsc': 1.688121,
     's1': [(499477-13365.02j),
            (-399.9296-331.6361j),
            (-520.9852-577.6614j),
            (-160.0887+134.8013j),
            (84.3172-120.9493j),
            (-75.56092-81.3481j),
            (17.05778+484.251j)],
     's2': [(499477-13365.02j),
            (-394.6018-114.7791j),
            (-197.0767-693.747j),
            (-41.52365+114.3j),
            (-42.61732+55.35055j),
            (42.18303+91.00831j),
            (-17.05778-484.251j)]},
 9: {'x': 1.0,
     'm_wiscombe': (1.33-1e-05j),
     'qext': 0.09395198,
     'qsca': 0.0939233,
     'gqsc': 0.01733048,
     's1': [(0.023488+0.2281705j),
            (0.02341722+0.2217102j),
            (0.02322408+0.2046815j),
            (0.02296081+0.1828349j),
            (0.0226982+0.1625401j),
            (0.02250635+0.148617j),
            (0.02243622+0.1437106j)],
     's2': [(0.023488+0.2281705j),
            (0.0203483+0.1938171j),
            (0.01181704+0.1075976j),
            (0.0002729533+0.006702879j),
            (-0.01114466-0.07646326j),
            (-0.019423-0.1271557j),
            (-0.02243622-0.1437106j)]},
 10: {'x': 100.0,
      'm_wiscombe': (1.33-1e-05j),
      'qext': 2.101321,
      'qsca': 2.096594,
      'gqsc': 1.821854,
      's1': [(5253.302-124.3188j),
             (-55.34573-29.71881j),
             (17.10488-15.20096j),
             (-3.655758+8.76986j),
             (2.414318+0.5380874j),
             (-1.222996+32.83917j),
             (-56.59205+46.50974j)],
      's2': [(5253.302-124.3188j),
             (-84.67204-19.9947j),
             (33.10764-2.709787j),
             (-6.550512-4.67537j),
             (6.039011-11.69971j),
             (-9.653812+14.74455j),
             (56.59205-46.50974j)]},
 11: {'x': 10000.0,
      'm_wiscombe': (1.33-1e-05j),
      'qext': 2.004089,
      'qsca': 1.723857,
      'gqsc': 1.564987,
      's1': [(50102220-153581.5j),
             (3786.814-7654.293j),
             (-2731.172+1326.633j),
             (-1061.003-193.0155j),
             (-1058.14+22.98414j),
             (-2748.855+2298.181j),
             (-182.1193-951.9122j)],
      's2': [(50102220-153581.5j),
             (5074.755-7515.986j),
             (-3076.558-177.5975j),
             (243.092+84.09836j),
             (59.06487-537.0283j),
             (-80.36201-4.939186j),
             (182.1194+951.9123j)]},
 12: {'x': 0.055,
      'm_wiscombe': (1.5-1j),
      'qext': 0.101491,
      'qsca': 1.131687e-05,
      'gqsc': 5.558541e-09,
      's1': [(7.675259e-05+8.343879e-05j),
             (7.674331e-05+8.343495e-05j),
             (7.671794e-05+8.342445e-05j),
             (7.668328e-05+8.341012e-05j),
             (7.664863e-05+8.339578e-05j),
             (7.662326e-05+8.338529e-05j),
             (7.661398e-05+8.338145e-05j)],
      's2': [(7.675259e-05+8.343879e-05j),
             (6.646948e-05+7.225169e-05j),
             (3.838246e-05+4.169695e-05j),
             (3.132066e-08-2.037399e-08j),
             (-3.830082e-05-4.171317e-05j),
             (-6.634986e-05-7.221887e-05j),
             (-7.661398e-05-8.338145e-05j)]},
 13: {'x': 0.056,
      'm_wiscombe': (1.5-1j),
      'qext': 0.1033467,
      'qsca': 1.216311e-05,
      'gqsc': 6.193255e-09,
      's1': [(8.102381e-05+8.807251e-05j),
             (8.101364e-05+8.80683e-05j),
             (8.098587e-05+8.805682e-05j),
             (8.094795e-05+8.804113e-05j),
             (8.091003e-05+8.802545e-05j),
             (8.088228e-05+8.801396e-05j),
             (8.087213e-05+8.800976e-05j)],
      's2': [(8.102381e-05+8.807251e-05j),
             (7.016844e-05+7.626381e-05j),
             (4.051865e-05+4.401169e-05j),
             (3.427277e-08-2.229631e-08j),
             (-4.042932e-05-4.402945e-05j),
             (-7.003755e-05-7.62279e-05j),
             (-8.087213e-05-8.800976e-05j)]},
 14: {'x': 1.0,
      'm_wiscombe': (1.5-1j),
      'qext': 2.336321,
      'qsca': 0.6634538,
      'gqsc': 0.1274736,
      's1': [(0.5840802+0.1905153j),
             (0.565702+0.1871997j),
             (0.5175251+0.1784426j),
             (0.4563396+0.1671665j),
             (0.4002117+0.1566427j),
             (0.3621572+0.149391j),
             (0.3488438+0.1468286j)],
      's2': [(0.5840802+0.1905153j),
             (0.500161+0.1456112j),
             (0.2879639+0.04105398j),
             (0.03622847-0.06182646j),
             (-0.174875-0.1229586j),
             (-0.3056823-0.143846j),
             (-0.3488438-0.1468286j)]},
 15: {'x': 100.0,
      'm_wiscombe': (1.5-1j),
      'qext': 2.097502,
      'qsca': 1.283697,
      'gqsc': 1.091466,
      's1': [(5243.754-293.4167j),
             (40.49055-18.98456j),
             (-26.46835-19.29564j),
             (12.6889+23.97474j),
             (5.149886+22.90736j),
             (-16.05395+14.18642j),
             (-20.2936+4.384435j)],
      's2': [(5243.754-293.4167j),
             (20.19198+3.110731j),
             (9.152743-7.470202j),
             (-12.32914-7.823167j),
             (-7.173357-16.55464j),
             (14.48052-13.93594j),
             (20.2936-4.384435j)]},
 16: {'x': 10000.0,
      'm_wiscombe': (1.5-1j),
      'qext': 2.004368,
      'qsca': 1.236574,
      'gqsc': 1.046525,
      's1': [(50109190-175340.4j),
             (-3690.394-1573.897j),
             (239.1551+3247.786j),
             (-2607.463+741.4859j),
             (-618.3154+2264.97j),
             (-336.8019+2115.75j),
             (-218.4719-2064.61j)],
      's2': [(50109190-175340.4j),
             (-933.3175-1839.736j),
             (-1202.951-189.9647j),
             (1013.073-1064.666j),
             (133.4826-1800.859j),
             (229.3862-1996.754j),
             (218.4719+2064.61j)]},
 17: {'x': 1.0,
      'm_wiscombe': (10-10j),
      'qext': 2.532993,
      'qsca': 2.049405,
      'gqsc': -0.2267961,
      's1': [(0.6332483+0.4179305j),
             (0.6162264+0.4597163j),
             (0.5736317+0.5602514j),
             (0.5238628+0.6675352j),
             (0.4825816+0.7434033j),
             (0.4570214+0.7809867j),
             (0.4485464+0.7912365j)],
      's2': [(0.6332483+0.4179305j),
             (0.5573186+0.2954338j),
             (0.3525107-0.005921611j),
             (0.07881172-0.3435544j),
             (-0.1881212-0.6028739j),
             (-0.3793898-0.7473279j),
             (-0.4485464-0.7912365j)]},
 18: {'x': 100.0,
      'm_wiscombe': (10-10j),
      'qext': 2.071124,
      'qsca': 1.836785,
      'gqsc': 1.021648,
      's1': [(5177.811-26.33811j),
             (52.27436-12.70012j),
             (-27.05712-39.51751j),
             (1.00886+46.63027j),
             (-15.0564+43.33057j),
             (-45.1077+5.199554j),
             (-41.45383-18.21808j)],
      's2': [(5177.811-26.33811j),
             (-23.80252-0.3872567j),
             (25.85821+33.23624j),
             (-3.479935-43.64245j),
             (13.60634-42.38302j),
             (44.74564-5.452513j),
             (41.45383+18.21808j)]},
 19: {'x': 10000.0,
      'm_wiscombe': (10-10j),
      'qext': 2.005914,
      'qsca': 1.795393,
      'gqsc': 0.9842238,
      's1': [(50147860-120600.4j),
             (-4080.09-2664.399j),
             (-1224.04+4596.569j),
             (-4579.49-859.0486j),
             (-3356.286+3125.121j),
             (-3149.584+3270.358j),
             (2252.48-3924.468j)],
      's2': [(50147860-120600.4j),
             (3351.286+729.1906j),
             (449.7446-4072.999j),
             (4313.394+496.9719j),
             (3171.91-3129.068j),
             (3105.243-3269.355j),
             (-2252.48+3924.468j)]}}

BH_EXAMPLE = {"x": 2.0 * math.pi * 0.525 / 0.6328, "m": 1.55,
              "qsca": 3.10543, "qext": 3.10543, "qback": 2.92534}


def miepython_values(m, x, theta_deg):
    import miepython as mp
    mw = complex(m.real, -abs(m.imag))
    qext, qsca, qback, g = (float(v) for v in mp.efficiencies_mx(mw, x))
    s1, s2 = mp.S1_S2(mw, x, np.cos(np.radians(theta_deg)), norm="wiscombe")
    return {"qext": qext, "qsca": qsca, "qback": qback, "g": g,
            "s1": np.conj(np.asarray(s1)), "s2": np.conj(np.asarray(s2))}


def rel(a, b):
    return abs(a - b) / abs(b)


def check_wiscombe():
    rows = []
    for case, c in WISCOMBE_CASES.items():
        m = complex(c["m_wiscombe"].real, abs(c["m_wiscombe"].imag))  # ADDA / Bohren and Huffman sign
        x = c["x"]
        ref_g = c["gqsc"] / c["qsca"]
        ref_s1 = np.conj(np.array(c["s1"]))
        ref_s2 = np.conj(np.array(c["s2"]))
        bh = mie_bh(m, x, ANGLES_DEG)
        mp = miepython_values(m, x, ANGLES_DEG)
        for code, r in (("mie_bh", bh), ("miepython", mp)):
            s_rel = max(np.max(np.abs(r["s1"] - ref_s1) / np.abs(ref_s1)),
                        np.max(np.abs(r["s2"] - ref_s2) / np.abs(ref_s2)))
            rows.append({
                "source": "Wiscombe MIEV0 test case %d" % case, "code": code,
                "x": x, "m": f"{m.real:g}{m.imag:+g}i",
                "qext_ref": c["qext"], "qext": r["qext"], "qext_rel": rel(r["qext"], c["qext"]),
                "qsca_ref": c["qsca"], "qsca": r["qsca"], "qsca_rel": rel(r["qsca"], c["qsca"]),
                "g_ref": ref_g, "g": r["g"], "g_rel": rel(r["g"], ref_g),
                "s1s2_max_rel": s_rel,
            })
    return rows


def check_bh_example():
    rows = []
    x, m = BH_EXAMPLE["x"], BH_EXAMPLE["m"]
    bh = mie_bh(m, x)
    mp = miepython_values(complex(m), x, ANGLES_DEG)
    for code, r in (("mie_bh", bh), ("miepython", mp)):
        rows.append({
            "source": "Bohren and Huffman (1983) appendix A sample", "code": code,
            "x": x, "m": f"{m:g}",
            "qext_ref": BH_EXAMPLE["qext"], "qext": r["qext"],
            "qext_rel": rel(r["qext"], BH_EXAMPLE["qext"]),
            "qsca_ref": BH_EXAMPLE["qsca"], "qsca": r["qsca"],
            "qsca_rel": rel(r["qsca"], BH_EXAMPLE["qsca"]),
            "qback_ref": BH_EXAMPLE["qback"], "qback": r["qback"],
            "qback_rel": rel(r["qback"], BH_EXAMPLE["qback"]),
        })
    return rows


def main(argv=None):
    p = argparse.ArgumentParser(description="Mie codes against published benchmark values.")
    p.add_argument("--csv", default=None, help="also write the comparison to this CSV file")
    args = p.parse_args(argv)
    rows = check_wiscombe() + check_bh_example()
    print("Wiscombe MIEV0 test cases (answers printed to 7 significant digits):")
    print(f"{'case':>4} {'x':>8} {'m':>12} {'code':>10} {'Qext rel':>9} {'Qsca rel':>9} "
          f"{'g rel':>9} {'S1,S2 rel':>9}")
    for r in rows:
        if r["source"].startswith("Wiscombe"):
            case = r["source"].split()[-1]
            print(f"{case:>4} {r['x']:8g} {r['m']:>12} {r['code']:>10} {r['qext_rel']:9.1e} "
                  f"{r['qsca_rel']:9.1e} {r['g_rel']:9.1e} {r['s1s2_max_rel']:9.1e}")
    print("Bohren and Huffman appendix A sample (x = 5.21282, m = 1.55; printed to 6 digits):")
    for r in rows:
        if r["source"].startswith("Bohren"):
            print(f"  {r['code']:>10}: Qext {r['qext']:.6f} (book {r['qext_ref']}), "
                  f"Qsca {r['qsca']:.6f} (book {r['qsca_ref']}), "
                  f"Qback {r['qback']:.6f} (book {r['qback_ref']})")
    if args.csv:
        cols = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("source", "code", "x", "m"), k))
        os.makedirs(os.path.dirname(os.path.abspath(args.csv)), exist_ok=True)
        with open(args.csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols)
            w.writeheader()
            for r in rows:
                w.writerow({k: (format(v, ".17g") if isinstance(v, float) else v) for k, v in r.items()})
        print("written", args.csv)
    return 0


if __name__ == "__main__":
    sys.exit(main())
