"""Write the run grid for the ADDA formulation study: scripts/grid.json (the night run) and
scripts/grid_dryrun.json (a tiny grid for --dry-run), plus a plan table and a predicted schedule.

Run from the project folder with the project venv (the Mie values come from scripts/mie_bh.py):
    .venv/bin/python scripts/make_grid.py

Discretization. ADDA's -dpl counts dipoles per wavelength in vacuum; this study sets the grid
directly with -grid (dipoles per sphere diameter, nD) and reports y = |m| k d and the number of
dipoles per internal wavelength n = 2 pi / y, with d the volume-corrected dipole size. For each
(x, m) the six levels are nD = round(nD_def * 2^((j-2)/2)), j = 0..5, at least 8, where nD_def is
the grid ADDA picks by default for '-eq_rad x' (max(ceil(10 |m| x / pi), 16)). Level 2 is that
default; for large particles the levels sit at n of about 5, 7, 10, 14, 20 and 28.
"""

import argparse
import hashlib
import json
import math
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import adda_model as am  # noqa: E402

ADDA_COMMIT = "8f550a7786bd4cff5abf3cb2f2180690a08e1157"
LAMBDA = "6.283185307179586"
NTHETA = 180
EPS = 6
MAXITER = 50000
RAM_CAP_MIB = 8.0e9 / am.MIB          # 8 GB in total for the concurrent runs
RAM_MARGIN = 1.2                      # prognosis plus 20%
RAM_OVERHEAD_MIB = 30.0               # binary, FFTW plans, stdio buffers

X_VALUES = [1, 2, 4, 7, 10, 15]
M_VALUES = [complex(1.05, 0), complex(1.33, 0), complex(1.5, 0), complex(2.0, 0), complex(3.0, 0.1)]
LEVELS = range(6)
# Neighbours of x = 4 at m = 2, where Qext changes by 8% for a 0.5% change of x (narrow resonances):
# they show whether the ranking of the formulations at that point survives a 2.5% change of size.
EXTRA_POINTS = [(3.9, complex(2.0, 0)), (4.1, complex(2.0, 0))]

FORMULATIONS = {
    "LDR": {"args": ["-pol", "ldr", "-int", "poi", "-scat", "dr"],
            "note": "current default"},
    "FCD": {"args": ["-pol", "fcd", "-int", "fcd", "-scat", "dr"],
            "note": "filtered coupled dipoles; both flags together"},
    "IGT_SO": {"args": ["-pol", "igt_so", "-int", "igt_so", "-scat", "igt_so"],
               "note": "analytical second-order IGT (PR #299), the formulation issue #305 proposes as the "
                       "default; the issue does not say which -scat goes with it, so IGT_SO_dr (-scat dr) is "
                       "reported next to it",
               "derived": "IGT_SO_dr"},
    "IGT3": {"args": ["-pol", "igt_so", "-int", "igt", "3", "5", "-scat", "igt_so"],
             "note": "IGT integrated up to 3 dipole sizes, relative precision 1e-5",
             "derived": "IGT3_dr"},
    "IGT": {"args": ["-pol", "igt_so", "-int", "igt", "1e6", "5", "-scat", "igt_so"],
            "note": "full IGT (limit 1e6 dipole sizes, i.e. none), relative precision 1e-5",
            "derived": "IGT_dr"},
}
DERIVED = {
    "IGT_SO_dr": "IGT_SO with -scat dr: Qext / eta, Qabs unchanged, Mueller / eta^2, eta = 1 - (kd)^2/24",
    "IGT3_dr": "IGT3 with -scat dr, derived the same way",
    "IGT_dr": "IGT with -scat dr, derived the same way",
}

# Reproduction target: Yurkin, Maltsev, Hoekstra, JOSA A 23, 2592 (2006), Table 1 'Error for ymin',
# signs from Fig. 2(b); exact Qext 0.753 (kD = 3) and 3.928 (kD = 10) from Part I, Table 1.
REPRO = [(1.5, 16, -2.4e-4, False), (1.5, 32, 9.0e-4, True), (1.5, 64, 6.8e-4, True),
         (1.5, 128, 4.0e-4, True), (5.0, 64, 1.5e-3, True), (5.0, 128, 5.5e-4, True)]
REPRO_EXPECT_N = {16: 2176, 32: 17256, 64: 137376, 128: 1099136}
REPRO_PUBLISHED_QEXT = {1.5: 0.753, 5.0: 3.928}


def fnum(v):
    return format(v, "g")


def m_tag(m):
    s = "m" + fnum(m.real)
    if m.imag:
        s += "i" + fnum(m.imag)
    return s


def common_args(eps=EPS):
    return ["-iter", "qmr", "-eps", str(eps), "-init_field", "zero", "-ntheta", str(NTHETA),
            "-maxiter", str(MAXITER), "-sym", "auto"]


def run_args(x, m, box, form_args, eps=EPS, extra=()):
    return (["-shape", "sphere", "-lambda", LAMBDA, "-eq_rad", fnum(x), "-grid", str(box),
             "-m", fnum(m.real), fnum(m.imag)] + list(form_args) + common_args(eps) + list(extra))


def mie_values(cases):
    """Exact Mie efficiencies (scripts/mie_bh.py) for the (x, m) pairs."""
    from mie_bh import mie_bh
    out = {}
    for x, m in cases:
        r = mie_bh(m, x)
        out[mie_key(x, m)] = {"x": x, "m_re": m.real, "m_im": m.imag, "qext": float(r["qext"]),
                              "qsca": float(r["qsca"]), "qabs": float(r["qabs"]), "g": float(r["g"])}
    return out


def mie_key(x, m):
    return f"{fnum(x)}|{fnum(m.real)}|{fnum(m.imag)}"


def mie_angular(x, m):
    """Mie S11 and S1 on ADDA's angle grid (theta_i = i 180/NTHETA), so that the driver's gate can check
    S11 and the amplitude convention without numpy."""
    from mie_bh import mie_bh
    r = mie_bh(m, x, [i * 180.0 / NTHETA for i in range(NTHETA + 1)])
    return {"ntheta": NTHETA, "s11": [float(v) for v in r["s11"]],
            "s1": [[float(v.real), float(v.imag)] for v in r["s1"]]}


def predict(x, m, box, form, eps=EPS, extra=()):
    d = am.describe(x, m, box)
    p = am.cpu_prior(x, m, box, FORMULATIONS[form]["args"] if form in FORMULATIONS else [],
                     eps=eps, ntheta=NTHETA)
    if "-Csca" in extra:
        p["cpu_s"] += am.C_SCAT * d["n_dipoles"] * 2080
    ram = am.ram_mib(box, NTHETA) * RAM_MARGIN + RAM_OVERHEAD_MIB
    return {"cpu_s": round(p["cpu_s"], 3), "n_mv": round(p["n_mv"], 1), "t_mv": p["t_mv"],
            "t_dmatrix": round(p["t_dmatrix"], 3), "ram_mib": round(ram, 1),
            "n_dipoles": d["n_dipoles"], "kd": d["kd"], "y": d["y"], "n_internal": d["n_internal"],
            "dpl_vacuum": d["dpl_vacuum"], "fft": d["fft"], "eta_igt_so": d["eta_igt_so"]}


def levels_for(x, m):
    nd_def = am.default_box(x, abs(m))
    boxes = []
    for j in LEVELS:
        b = max(int(round(nd_def * 2.0 ** ((j - 2) / 2.0))), 8)
        if b not in [bb for _, bb in boxes]:
            boxes.append((j, b))
    return nd_def, boxes


def make_run(kind, block, x, m, box, form, level=None, eps=EPS, extra=(), suffix="", group=None,
             expect=None, copy_inputs=None, serial=False):
    fargs = list(FORMULATIONS[form]["args"]) if form in FORMULATIONS else []
    if form.endswith("_scatdr"):
        base = form[: -len("_scatdr")]
        fargs = list(FORMULATIONS[base]["args"])
        fargs[fargs.index("-scat") + 1] = "dr"
    args = run_args(x, m, box, fargs, eps=eps, extra=extra)
    base_form = form.replace("_scatdr", "")
    rid = f"{kind}-x{fnum(x)}_{m_tag(m)}-g{box}-{form}{suffix}"
    gid = group or f"{kind}-x{fnum(x)}_{m_tag(m)}-g{box}{suffix}"
    pred = predict(x, m, box, base_form, eps=eps, extra=extra)
    run = {"id": rid, "kind": kind, "block": block, "group": gid, "form": form, "x": x,
           "m_re": m.real, "m_im": m.imag, "box": box, "level": level, "eps": eps,
           "args": args, "pred": pred, "mie_key": mie_key(x, m), "serial": serial}
    if expect:
        run["expect"] = expect
    if copy_inputs:
        run["copy_inputs"] = copy_inputs
    return run


def shuffled_forms(gid, forms):
    """Formulation order inside a group: a fixed shuffle seeded by the group id (fairness rule R7)."""
    seed = int(hashlib.sha256(gid.encode()).hexdigest()[:8], 16)
    out = list(forms)
    random.Random(seed).shuffle(out)
    return out


def build_night():
    runs = []
    forms = list(FORMULATIONS)
    main = {}
    for x, m in [(x, m) for x in X_VALUES for m in M_VALUES] + EXTRA_POINTS:
        nd_def, boxes = levels_for(x, m)
        for j, b in boxes:
            pred_ram = am.ram_mib(b, NTHETA) * RAM_MARGIN + RAM_OVERHEAD_MIB
            if pred_ram > RAM_CAP_MIB:
                continue
            gid = f"main-x{fnum(x)}_{m_tag(m)}-g{b}"
            for f in shuffled_forms(gid, forms):
                r = make_run("main", 2, x, m, b, f, level=j, group=gid)
                r["default_grid"] = (b == nd_def)
                main[(x, m, j, f)] = r

    # Block 0: validation.
    val = []
    for x, nd, err, graded in REPRO:
        m = complex(1.5, 0)
        r = make_run("val", 0, x, m, nd, "LDR", eps=8, suffix="-repro",
                     group=f"val-repro-x{fnum(x)}",
                     expect={"check": "repro", "n_dipoles": REPRO_EXPECT_N[nd],
                             "published_err": err, "graded": graded,
                             "published_qext": REPRO_PUBLISHED_QEXT[x]})
        val.append(r)
    # Mie end to end: every level of LDR at x = 1 for the two extreme m (main runs moved forward).
    for m in (complex(1.05, 0), complex(3.0, 0.1)):
        for j in LEVELS:
            r = main.get((1, m, j, "LDR"))
            if r:
                r["block"] = 0
                r["expect"] = {"check": "e2e"}
    # -scat dr derived from -scat igt_so: explicit pairs.
    for x, m, f in ((1, complex(3.0, 0.1), "IGT_SO"), (2, complex(1.5, 0), "IGT_SO"), (1, complex(1.05, 0), "IGT")):
        r = main[(x, m, 2, f)]
        r["block"] = 0
        r["expect"] = {"check": "scatdr_base"}
        twin = make_run("val", 0, x, m, r["box"], f + "_scatdr", level=2,
                        group=f"val-scatdr-x{fnum(x)}_{m_tag(m)}",
                        expect={"check": "scatdr", "pair": r["id"]})
        val.append(twin)
    # Convention check with the amplitude matrix.
    m = complex(1.5, 0)
    _, boxes = levels_for(4, m)
    b2 = dict(boxes)[2]
    val.append(make_run("val", 0, 4, m, b2, "LDR", level=2, extra=["-scat_matr", "both"],
                        suffix="-ampl", group="val-ampl", expect={"check": "convention"}))

    # Block 1: serial calibration, three copies of main runs spanning the box sizes (R7, R12).
    calib = []
    m105 = [r for (x, m, j, f), r in main.items() if m == complex(1.05, 0)]
    picks = []
    for target in (16, 24, 32, 48, 64, 96, 128):
        cand = [r for r in m105 if r["form"] == "LDR"]
        best = min(cand, key=lambda r: (abs(r["box"] - target), r["x"]))
        if best not in picks:
            picks.append(best)
    for target in (16, 32, 48):
        cand = [r for r in m105 if r["form"] == "IGT"]
        best = min(cand, key=lambda r: (abs(r["box"] - target), r["x"]))
        if best not in picks:
            picks.append(best)
    for f in ("FCD", "IGT_SO", "IGT3"):
        cand = [r for r in m105 if r["form"] == f]
        best = min(cand, key=lambda r: (abs(r["box"] - 48), r["x"]))
        picks.append(best)
    for rep in (1, 2, 3):
        for src in picks:
            c = json.loads(json.dumps(src))
            c["id"] = src["id"].replace("main-", "cal-", 1) + f"-r{rep}"
            c["kind"] = "cal"
            c["block"] = 1
            c["serial"] = True
            c["group"] = f"cal-r{rep}"
            c["repeat_of"] = src["id"]
            c.pop("expect", None)
            calib.append(c)

    # Block 3 (sorted with block 2 at a lower priority): optical-theorem check with -Csca (#148).
    extras = []
    for x in (4, 10):
        for m in (complex(1.5, 0), complex(3.0, 0.1)):
            _, boxes = levels_for(x, m)
            b2 = dict(boxes)[2]
            gid = f"csca-x{fnum(x)}_{m_tag(m)}-g{b2}"
            for f in shuffled_forms(gid, forms):
                extras.append(make_run("csca", 3, x, m, b2, f, level=2, extra=["-Csca"],
                                       group=gid, copy_inputs=["vendor/adda/input/alldir_params.dat"]))

    runs = val + [r for r in main.values() if r["block"] == 0]
    runs += calib
    runs += [r for r in main.values() if r["block"] == 2]
    runs += extras
    return runs


def build_dryrun():
    """About thirty runs that each take well under a second with the real ADDA."""
    runs = []
    forms = list(FORMULATIONS)
    for m in (complex(1.5, 0), complex(3.0, 0.1)):
        for b in (8, 11):
            gid = f"main-x1_{m_tag(m)}-g{b}"
            for f in shuffled_forms(gid, forms):
                r = make_run("main", 2, 1, m, b, f, level=0 if b == 8 else 1, group=gid)
                runs.append(r)
    m = complex(1.5, 0)
    runs.insert(0, make_run("val", 0, 1.5, m, 16, "LDR", eps=8, suffix="-repro", group="val-repro-x1.5",
                            expect={"check": "repro", "n_dipoles": 2176, "published_err": -2.4e-4,
                                    "graded": False, "published_qext": 0.753}))
    base = [r for r in runs if r["form"] == "IGT_SO" and r["m_im"] == 0 and r["box"] == 8][0]
    base["block"] = 0
    base["expect"] = {"check": "scatdr_base"}
    runs.insert(1, make_run("val", 0, 1, m, 8, "IGT_SO_scatdr", level=0, group="val-scatdr",
                            expect={"check": "scatdr", "pair": base["id"]}))
    cal = json.loads(json.dumps(runs[2]))
    for rep in (1, 2):
        c = json.loads(json.dumps(cal))
        c["id"] = c["id"].replace("main-", "cal-", 1) + f"-r{rep}"
        c.update({"kind": "cal", "block": 1, "serial": True, "group": f"cal-r{rep}",
                  "repeat_of": cal["id"]})
        c.pop("expect", None)
        runs.append(c)
    runs.append(make_run("csca", 3, 1, m, 11, "LDR", level=1, extra=["-Csca"], group="csca-x1",
                         copy_inputs=["vendor/adda/input/alldir_params.dat"]))
    # The gate's other checks, on cheap points: Mie end to end (S11 too) and the amplitude convention.
    m105 = complex(1.05, 0)
    for j, b in ((0, 8), (1, 11)):
        r = make_run("main", 0, 1, m105, b, "LDR", level=j, group=f"main-x1_{m_tag(m105)}-g{b}")
        r["expect"] = {"check": "e2e"}
        runs.append(r)
    runs.append(make_run("val", 0, 1, m, 11, "LDR", level=1, extra=["-scat_matr", "both"], suffix="-ampl",
                         group="val-ampl", expect={"check": "convention"}))
    return runs


def simulate(runs, start_h=22.5, stop_h=24 + 6 + 58 / 60, slots=4, wall_factor=1.15):
    """Greedy replay of the driver's policy with the predicted times (hours past midnight UTC)."""
    t = start_h * 3600.0
    stop = stop_h * 3600.0
    latest_end = stop - 180.0
    order = sorted([r for r in runs if r["block"] == 0], key=lambda r: r["pred"]["cpu_s"])
    order += [r for r in runs if r["block"] == 1]
    rest = [r for r in runs if r["block"] >= 2]
    gcost = {}
    for r in rest:
        w = 2.0 if r["block"] == 3 else 1.0
        gcost[r["group"]] = gcost.get(r["group"], 0.0) + w * r["pred"]["cpu_s"]
    rest.sort(key=lambda r: (gcost[r["group"]], r["group"]))
    order += rest
    running = []  # (end, ram, run)
    done, skipped = [], []
    queue = list(order)
    core_s = 0.0
    while queue or running:
        running.sort(key=lambda e: e[0])
        # start what fits
        started = True
        while started:
            started = False
            busy_serial = any(e[2]["serial"] for e in running)
            for r in list(queue):
                blk = r["block"]
                if any(q["block"] < min(blk, 2) for q in queue if q is not r) or \
                        any(e[2]["block"] < min(blk, 2) for e in running):
                    break
                if busy_serial or (r["serial"] and running):
                    break
                if len(running) >= slots:
                    break
                ram = sum(e[1] for e in running)
                if ram + r["pred"]["ram_mib"] > RAM_CAP_MIB:
                    continue
                dur = r["pred"]["cpu_s"] * wall_factor
                if t + dur > latest_end:
                    skipped.append(r)
                    queue.remove(r)
                    continue
                running.append((t + dur, r["pred"]["ram_mib"], r))
                core_s += r["pred"]["cpu_s"]
                queue.remove(r)
                started = True
                break
        if not running:
            break
        end, _, r = running.pop(0)
        t = end
        done.append((r, t))
    return done, skipped + queue, core_s, t


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--out", default=os.path.join(HERE, "grid.json"))
    p.add_argument("--dry-out", default=os.path.join(HERE, "grid_dryrun.json"))
    p.add_argument("--plan", default=os.path.join(HERE, "grid_plan.csv"))
    args = p.parse_args(argv)

    night = build_night()
    dry = build_dryrun()
    cases = sorted({(r["x"], complex(r["m_re"], r["m_im"])) for r in night + dry},
                   key=lambda c: (c[0], c[1].real, c[1].imag))
    mie = mie_values(cases)
    for r in night + dry:
        if r.get("expect", {}).get("check") in ("e2e", "convention") and "s11" not in mie[r["mie_key"]]:
            mie[r["mie_key"]].update(mie_angular(r["x"], complex(r["m_re"], r["m_im"])))
    meta = {
        "adda_commit": ADDA_COMMIT,
        "generator": "scripts/make_grid.py",
        "units": "x is the size parameter (lambda = 2 pi, so -eq_rad is x); box is -grid, dipoles per "
                 "diameter; y = |m| k d with the volume-corrected d; n_internal = 2 pi / y; "
                 "dpl_vacuum = 2 pi / (k d), what ADDA's log prints as Dipoles/lambda",
        "ram_cap_mib": RAM_CAP_MIB, "ram_margin": RAM_MARGIN, "ram_overhead_mib": RAM_OVERHEAD_MIB,
        "time_model": {"C_MV": am.C_MV, "C_FFT_SETUP": am.C_FFT_SETUP, "C_SCAT": am.C_SCAT,
                       "C_CUBATURE": am.C_CUBATURE, "BETA_Y": am.BETA_Y, "EPS_FACTOR": am.EPS_FACTOR},
        "formulations": FORMULATIONS, "derived": DERIVED,
        "blocks": {"0": "validation (reproduction, Mie end to end, -scat dr pairs, convention)",
                   "1": "serial calibration: three copies of main runs, one at a time",
                   "2": "main grid, groups (all formulations at one x, m, grid) by predicted cost",
                   "3": "-Csca optical-theorem subset, sorted with block 2 at twice its cost"},
    }
    for path, runs in ((args.out, night), (args.dry_out, dry)):
        ids = [r["id"] for r in runs]
        assert len(ids) == len(set(ids)), "duplicate run ids"
        used = {r["mie_key"] for r in runs}
        with open(path, "w") as f:
            json.dump({"meta": meta, "mie": {k: v for k, v in mie.items() if k in used}, "runs": runs},
                      f, indent=1)
        print(f"wrote {path}: {len(runs)} runs")

    # Plan table.
    os.makedirs(os.path.dirname(args.plan), exist_ok=True)
    cols = ["id", "block", "form", "x", "m_re", "m_im", "box", "level", "default_grid", "n_dipoles",
            "y", "n_internal", "dpl_vacuum", "fft", "ram_mib", "n_mv", "cpu_s"]
    with open(args.plan, "w") as f:
        f.write(",".join(cols) + "\n")
        for r in night:
            pr = r["pred"]
            row = [r["id"], r["block"], r["form"], fnum(r["x"]), fnum(r["m_re"]), fnum(r["m_im"]),
                   r["box"], "" if r["level"] is None else r["level"], int(bool(r.get("default_grid"))),
                   pr["n_dipoles"], f"{pr['y']:.4f}", f"{pr['n_internal']:.2f}", f"{pr['dpl_vacuum']:.2f}",
                   "x".join(map(str, pr["fft"])), f"{pr['ram_mib']:.1f}", f"{pr['n_mv']:.0f}",
                   f"{pr['cpu_s']:.1f}"]
            f.write(",".join(map(str, row)) + "\n")
    print(f"wrote {args.plan}")

    # Budget summary.
    tot = {}
    for r in night:
        tot.setdefault(r["block"], [0, 0.0])
        tot[r["block"]][0] += 1
        tot[r["block"]][1] += r["pred"]["cpu_s"]
    for b in sorted(tot):
        print(f"block {b}: {tot[b][0]} runs, predicted {tot[b][1] / 3600:.2f} core-hours")
    done, left, core_s, t_end = simulate(night)
    print(f"simulated night (22:30 to 06:58 UTC, 4 slots, wall = 1.15 cpu): {len(done)} runs finish, "
          f"{core_s / 3600:.1f} core-hours used, {len(left)} left for later nights")
    # Coverage per (x, m): deepest level with all five formulations finished.
    fin = {r["id"] for r, _ in done}
    print("deepest complete level per (x, m) [0..5; '-' none]; columns m = "
          + ", ".join(fnum(m.real) + (f"+{fnum(m.imag)}i" if m.imag else "") for m in M_VALUES))
    for x in X_VALUES:
        cells = []
        for m in M_VALUES:
            deepest = "-"
            for j in LEVELS:
                grp = [r for r in night if r["kind"] == "main" and r["x"] == x and
                       complex(r["m_re"], r["m_im"]) == m and r["level"] == j]
                if grp and all(r["id"] in fin for r in grp):
                    deepest = str(j)
                elif grp:
                    break
            cells.append(deepest)
        print(f"  x = {x:>2}: " + "  ".join(f"{c:>2}" for c in cells))
    for x, m in ((1.5, 1.5), (5.0, 1.5)):
        k = mie_key(x, complex(m, 0))
        print(f"Mie Qext x={x}, m={m}: {mie[k]['qext']:.6f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
