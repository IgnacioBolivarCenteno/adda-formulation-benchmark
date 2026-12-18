"""Errors against Mie and cost of every ADDA run, the error-against-cost maps, and the checks.

Reads results/runs.csv (written by run_grid.py), each run's ADDA output in runs/<id>/out, and
scripts/grid.json; compares every run with the Mie solution (scripts/mie_bh.py is the
reference, miepython the check) and writes, in --out (default results/):
  errors.csv           one row per run (and per derived -scat dr variant): errors and costs
  cost_to_target.csv   cost for each formulation to reach each target error, per (x, m)
  cheapest.csv         the cheapest formulation per (x, m, target), with flags saying how much
                       each winner can carry (see "Flags" below)
  default_grid.csv     the formulations at ADDA's default grid, as ratios to LDR
  validation.csv       reproduction of the 2006 LDR errors, Mie end to end, -scat dr pairs,
                       conventions, repeatability (R12) and timing spread (R7)
  summary.md           a short generated digest of the above
  figures/*.png        error against cost per (x, m); cheapest formulation per target

Run with the project venv:
  .venv/bin/python scripts/analyze.py
  .venv/bin/python scripts/analyze.py --csv runs/dryrun/results/runs.csv --runs-dir runs/dryrun \
      --grid scripts/grid_dryrun.json --out runs/dryrun/results

Error measures (fairness rules R9 to R11 in docs/literature.md):
  qext_err  (Qext - Qext_Mie) / Qext_Mie, signed; maps use its absolute value;
  qabs_err  relative error of Qabs for absorbing m; for real m, |Qabs| / Qext;
  g_err     error of g from S11(theta) by Simpson's rule on ADDA's angle grid, against the same
            quadrature of the Mie S11 (the quadrature error cancels; it is below 1e-7 at x = 3.4);
  s11_l2    ||S11 - S11_Mie|| / ||S11_Mie|| over the angle grid (the main angular measure);
  s11_max, s11_rms  maximum and RMS of the pointwise relative error of S11 (as in the 2007 paper).
Errors below 1e-5 are below the solver tolerance (-eps 6), so they are not resolved: errors.csv keeps
them as computed, the cost-to-target rules use max(target, 1e-5) and the figures clip them.

The -scat dr variants (IGT_SO_dr, IGT3_dr, IGT_dr) are the -scat igt_so runs with the scattered
amplitude divided by eta = 1 - (kd)^2/24, which is exact for cubical voxels (ADDA's crosssec.c): Qext
is divided by eta, S11 and the integrated Qsca by eta^2, while Qabs (from the internal field) and g (a
ratio of S11 integrals) do not change. Every column that depends on Qext, S11 or Qsca is recomputed
from those, including qabs_err for real m and the optical-theorem columns.

Cost measures (R13: valid for this grid and this machine only):
  cpu_form   ADDA's processor time for init interaction + init Dmatrix + internal fields;
  n_mv       matrix-vector products a default user pays: those needed to reach the default
             relative residual 1e-5 (iter_to_1e5 from the RE_ history; with -init_field zero one
             product per QMR iteration), while the errors come from the -eps 6 solution of the same
             run; n_mv_all counts every product of the -eps 6 solve; F the FFT grid size;
  init_mv    the formulation's initialization (init interaction + init Dmatrix) in units of one
             product of the same run. ADDA prints times to 0.1 ms, so when a run's products took
             under 10 ms in total the per-product time comes from the serial calibration instead,
             and init_mv is flagged coarse when the initialization took under 1 ms;
  cost_hw    (n_mv + init_mv) * F log2 F (the map axis). Its product count does not depend on the
             core a run landed on; init_mv does, because it is a ratio of two times measured on that
             core under whatever load the run had;
  cost_cal   (n_mv + init_mv) * t_mv_ref(F), in seconds of a cool performance core running alone,
             with t_mv_ref from the serial calibration block (block 1, at the start of the night),
             so that runs that landed on an efficiency core, shared memory bandwidth or ran on a
             throttled core late in the night are not penalized.

Cost to reach a target error, per (x, m, formulation), from its grid levels. The rules are defined on
the levels in grid order, coarse to fine, whatever the cost does along them. A level whose run did not
converge counts as not reaching the target, and no cost is interpolated across it:
  cost_envelope        log-log interpolation of the running maximum of the error over the finer
                       levels, so a level counts only if no finer level rises above the target again
                       or fails to converge; the maps and every ratio to LDR use it. An accidental
                       zero crossing of the signed Qext error is therefore not credited when a finer
                       level rises above the target again, but it still is at the finest available
                       level, or when the finer levels stay low;
  cost_conservative    the cost of the coarsest level from which every finer level stays below the
                       target (no interpolation);
  cost_first_crossing  the first crossing, interpolated (optimistic; kept for comparison).
When every level meets the target (met_on_coarsest), the cost is that of the coarsest grid that was
run: an upper bound, since no coarser grid was run.

Flags in cheapest.csv. The winner of a cell is the formulation with the lowest cost_envelope among the
curves without Green's tensor integration warnings; the runner-up is the cheapest formulation other
than the winner (the winner's other -scat variant is the same runs, so it is not a rival):
  coarsest_tie  "ldr" when the winner and LDR, "runner_up" when the winner and the runner-up, both meet
                the target on their coarsest grid: the ratio then compares coarsest-grid costs only;
  near_tie      the runner-up costs less than NEAR_TIE times the winner, a margin inside the timing
                noise of init_mv (summary.md gives the measured noise);
  provisional   the (x, m) point still misses planned runs, or one of its runs did not converge;
  resonant      the point's resonance indicator is above RESONANT, or the point is part of a neighbour
                test whose winners differ for this target (neighbour_groups; only m = 2 has one).
The column flags lists the ones that apply. A cell with none passes these four checks only: whether
the winner's or LDR's error crosses the target more than once (nonmonotone) and whether the strict
rule agrees (same_winner) are separate columns.
"""

import argparse
import csv
import json
import math
import os
import sys
from collections import Counter, defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from mie_bh import mie_bh  # noqa: E402

FORMS = ["LDR", "FCD", "IGT_SO", "IGT3", "IGT"]
DERIVED = {"IGT_SO": "IGT_SO_dr", "IGT3": "IGT3_dr", "IGT": "IGT_dr"}
COLORS = {"LDR": "#2a78d6", "FCD": "#eb6834", "IGT_SO": "#1baf7a", "IGT3": "#eda100", "IGT": "#e87ba4"}
MARKERS = {"LDR": "o", "FCD": "s", "IGT_SO": "^", "IGT3": "D", "IGT": "v"}
TARGETS = [("qext_abs", 1e-2), ("qext_abs", 1e-3), ("s11_l2", 1e-1), ("s11_l2", 1e-2)]
UNRESOLVED = 1e-5
# A winner less than 15% cheaper than the runner-up is not established: init_mv is a ratio of times
# measured under load, and the init_mv of identical runs timed in the main grid and in the serial
# calibration differ by more than that (summary.md reports the measured range).
NEAR_TIE = 1.15
# Curvature of ln Qext against ln x above which a point sits among narrow Mie resonances
# (docs/design.md section 3: above 1000 for m = 2 at x = 4, 10 and 15, below 3 for m = 1.05).
RESONANT = 1000.0
# Points of one m whose x lie within 3% of each other form a neighbour test: does the winner survive a
# small change of size? The grid has such neighbours only at m = 2 (x = 3.9, 4 and 4.1), so the test
# exists only there; elsewhere only the resonance indicator speaks.
NEIGHBOUR = 0.03
FLAGS = ("coarsest_tie", "near_tie", "provisional", "resonant")
FLAG_CODES = {"coarsest_tie": "C", "near_tie": "N", "provisional": "P", "resonant": "R"}
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"


def base_form(f):
    for b, d in DERIVED.items():
        if f == d:
            return b
    return f


def ff(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


def latest_rows(path):
    rows = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            prev = rows.get(r["run_id"])
            if prev is None or int(r["attempt"] or 1) >= int(prev["attempt"] or 1):
                rows[r["run_id"]] = r
    return rows


def read_matrix(path):
    if not os.path.exists(path):
        return None
    d = np.genfromtxt(path, names=True)
    n = len(d) - 1
    theta = np.arange(n + 1) * (180.0 / n)
    if np.max(np.abs(theta - d["theta"])) > 0.0051:
        return None
    return theta, d


_MIE = {}


def mie(x, m, theta):
    key = (x, m, len(theta))
    if key not in _MIE:
        r = mie_bh(m, x, theta)
        check = {}
        try:
            import miepython
            from mie_ref import miepython_side
            q = miepython_side(miepython, m, x, theta)
            check = {"qext": abs(r["qext"] / q["qext"] - 1),
                     "s11": float(np.max(np.abs(r["s11"] / q["s11"] - 1)))}
        except Exception as e:  # the check is reported, never silently skipped
            check = {"error": str(e)}
        r["check"] = check
        r["g_quad"] = g_quad(theta, r["s11"])
        # curvature of ln Qext against ln x (zero for a power law, large on a narrow resonance)
        h = 0.003
        lo, hi = mie_bh(m, x * math.exp(-h)), mie_bh(m, x * math.exp(h))
        r["resonance"] = abs(math.log(hi["qext"]) + math.log(lo["qext"]) - 2 * math.log(r["qext"])) / h ** 2
        _MIE[key] = r
    return _MIE[key]


def g_quad(theta_deg, s11):
    th = np.radians(theta_deg)
    n = len(th) - 1
    if n % 2 == 0:
        w = np.ones(n + 1)
        w[1:-1:2], w[2:-1:2] = 4.0, 2.0
    else:
        w = np.ones(n + 1)
        w[0] = w[-1] = 0.5
    return float(np.sum(w * s11 * np.cos(th) * np.sin(th)) / np.sum(w * s11 * np.sin(th)))


def gate_allows_derived(runs_dir):
    p = os.path.join(runs_dir, "validation_gate.json")
    if not os.path.exists(p):
        return False, "no validation_gate.json"
    with open(p) as fh:
        g = json.load(fh)
    bad = [s for s in g.get("soft", []) if "scat dr" in s] + [s for s in g.get("hard", []) if "scat" in s]
    ok_checks = [c for c in g.get("checks", []) if c.startswith("scat dr vs igt_so")]
    if bad or not ok_checks:
        return False, "the -scat dr pairs did not confirm the relation" if bad else "no -scat dr pair was run"
    return True, f"{len(ok_checks)} -scat dr pairs agree to better than 1e-8"


def t_mv_reference(rows):
    """Per-product time on one core from the serial calibration runs: {F: median seconds}."""
    ref = defaultdict(list)
    for r in rows.values():
        if r["kind"] == "cal" and r["status"] == "ok":
            mv, tm, F = ff(r["matvecs"]), ff(r["t_matvec"]), ff(r["fft_points"])
            if mv >= 3 and tm > 0 and F > 0:
                ref[F].append(tm / mv)
    return {F: float(np.median(v)) for F, v in ref.items()}


def ref_lookup(ref, F):
    if not ref:
        return float("nan")
    F0 = min(ref, key=lambda f: abs(math.log(f / F)))
    return ref[F0] * (F * math.log2(F)) / (F0 * math.log2(F0))


def analyze_run(r, runs_dir, ref):
    out = os.path.join(runs_dir, r["run_id"], "out")
    x, m = ff(r["x"]), complex(ff(r["m_re"]), ff(r["m_im"]))
    xl = ff(r["x_log"])
    x_used = x if (np.isfinite(xl) and abs(xl / x - 1) < 1e-8) else (xl if np.isfinite(xl) else x)
    mm = read_matrix(os.path.join(out, "mueller"))
    res = {k: r[k] for k in ("run_id", "kind", "block", "status", "form", "box", "level", "default_grid",
                             "eps", "y", "n_internal", "n_dipoles", "iter_to_1e5", "user_active")}
    res.update({k: r.get(k, "") for k in ("n_dipoles_expected", "symmetries", "started_utc")})
    nf = ff(r.get("n_igt_fail"))
    res["n_igt_fail"] = int(nf) if np.isfinite(nf) else 0
    res.update({"x": x, "m_re": m.real, "m_im": m.imag, "x_used": x_used})
    if mm is None:
        res["note"] = "no mueller file"
        theta = np.arange(181.0)
    else:
        theta, d = mm
    M = mie(x_used, m, theta)
    res["_mie"] = M
    qext, qabs = ff(r["qext"]), ff(r["qabs"])
    res["_qabs"] = qabs
    res["qext"], res["qext_mie"] = qext, M["qext"]
    res["qext_err"] = qext / M["qext"] - 1
    res["qext_abs"] = abs(res["qext_err"])
    res["qabs_err"] = (qabs / M["qabs"] - 1) if m.imag > 0 else abs(qabs) / qext
    res["mie_code_diff_qext"] = M["check"].get("qext", float("nan"))
    res["mie_code_diff_s11"] = M["check"].get("s11", float("nan"))
    res["resonance"] = M["resonance"]
    if mm is not None:
        s11 = d["s11"]
        rel = s11 / M["s11"] - 1
        res["s11_max"] = float(np.max(np.abs(rel)))
        res["s11_rms"] = float(np.sqrt(np.mean(rel ** 2)))
        res["s11_l2"] = float(np.linalg.norm(s11 - M["s11"]) / np.linalg.norm(M["s11"]))
        res["g_s11"] = g_quad(theta, s11)
        res["g_err"] = res["g_s11"] / M["g_quad"] - 1
        res["_s11"] = s11
    if r.get("qsca_int"):
        res["_qsca_int"] = ff(r["qsca_int"])
        res["optical_theorem"] = res["_qsca_int"] / (qext - qabs) - 1
        res["csca_int_err"] = ff(r.get("csca_int_err"))
        res["ot_resolved"] = ot_resolved(res["csca_int_err"], res["optical_theorem"])
    # cost: products a default user pays (to 1e-5), plus the formulation's initialization
    mv_all, F = ff(r["matvecs"]), ff(r["fft_points"])
    it5 = ff(r.get("iter_to_1e5"))
    to_1e5 = bool(np.isfinite(it5) and it5 > 0)
    mv = it5 if to_1e5 else mv_all
    t_ref = ref_lookup(ref, F) if F > 0 else float("nan")
    tm = ff(r["t_matvec"])
    t_mv_run = tm / mv_all if mv_all > 0 and tm > 0 else float("nan")
    # ADDA prints times to 0.1 ms: under 10 ms in total the run's own per-product time is too coarse
    fine_timing = bool(np.isfinite(tm) and tm >= 0.010)
    own_timing = fine_timing or not np.isfinite(t_ref)
    t_mv = t_mv_run if own_timing else t_ref
    t_dm = ff(r["t_init_dmatrix"])
    t_int = ff(r["t_init_interaction"])
    t_init_form = (t_dm if np.isfinite(t_dm) else 0.0) + (t_int if np.isfinite(t_int) else 0.0)
    init_mv = t_init_form / t_mv if t_mv > 0 else 0.0
    res.update({"n_mv": mv, "n_mv_all": mv_all, "cost_basis": "1e-5" if to_1e5 else "all products",
                "fft_points": F, "t_mv": t_mv_run, "t_mv_source": "run" if own_timing else "calibration",
                "init_mv": init_mv, "init_mv_coarse": int(t_init_form < 1e-3),
                "cpu_form": ff(r["t_init_interaction"]) + t_dm + ff(r["t_internal_fields"]),
                "cpu_total": ff(r["cpu_s"]), "wall": ff(r["t_adda_wall"]),
                "maxrss_mib": ff(r["maxrss_mib"])})
    work = F * math.log2(F) if F > 0 else float("nan")
    res["cost_hw"] = (mv + init_mv) * work
    res["cost_cal"] = (mv + init_mv) * t_ref
    res["slow_core"] = int(bool(fine_timing and np.isfinite(t_ref) and t_mv_run > 1.5 * t_ref))
    res["t_mv_over_ref"] = t_mv_run / t_ref if fine_timing and np.isfinite(t_ref) and t_ref > 0 else float("nan")
    res["eta"] = ff(r["eta_igt_so"])
    # other runs alive at once during this run (the driver's count): the load its timings were taken under
    res["_max_conc"] = ff(r.get("max_concurrent"))
    return res


def ot_resolved(csca_int_err, discrepancy):
    """1 if the optical-theorem discrepancy is at least ten times ADDA's own estimate of the relative
    error of the integrated Csca (log_int_Csca-Y); a smaller discrepancy says nothing."""
    return int(bool(np.isfinite(csca_int_err) and 10 * csca_int_err < abs(discrepancy)))


def derived_row(res):
    """The -scat dr variant of a -scat igt_so run (see the module docstring): the amplitude divided by
    eta, so Qext / eta, S11 and the integrated Qsca / eta^2, Qabs and g unchanged."""
    d = dict(res)
    eta = res["eta"]
    d["run_id"] = res["run_id"] + "+scatdr"
    d["form"] = DERIVED[res["form"]]
    d["qext"] = res["qext"] / eta
    d["qext_err"] = d["qext"] / res["qext_mie"] - 1
    d["qext_abs"] = abs(d["qext_err"])
    if not res["m_im"] > 0:
        d["qabs_err"] = abs(res["_qabs"]) / d["qext"]
    if "_s11" in res:
        s11 = res["_s11"] / eta ** 2
        M = res["_mie"]
        rel = s11 / M["s11"] - 1
        d["s11_max"] = float(np.max(np.abs(rel)))
        d["s11_rms"] = float(np.sqrt(np.mean(rel ** 2)))
        d["s11_l2"] = float(np.linalg.norm(s11 - M["s11"]) / np.linalg.norm(M["s11"]))
        d["_s11"] = s11
    if "_qsca_int" in res:
        d["_qsca_int"] = res["_qsca_int"] / eta ** 2
        d["optical_theorem"] = d["_qsca_int"] / (d["qext"] - res["_qabs"]) - 1
        # csca_int_err is a relative error, so it is the same for the rescaled Csca
        d["ot_resolved"] = ot_resolved(d["csca_int_err"], d["optical_theorem"])
    d["derived"] = 1
    return d


def levels(rows, cost, metric):
    """(grid, cost, error) for the runs of one curve; a run that did not converge has error +inf, so
    it never meets a target."""
    return [(int(r["box"]), r[cost], r.get(metric, float("nan")) if r["status"] == "ok" else math.inf)
            for r in rows]


def _levels(points):
    """The usable levels in grid order. A level with a finite error needs a positive finite cost; a
    level that did not converge (error +inf) is kept whatever its cost; a level without an error
    (nan, e.g. no Mueller file) is dropped, like a run not yet done. Pairs (cost, error), which
    carry no grid, are taken in cost order, which is the grid order only when the cost grows with
    the grid."""
    out = []
    for p in points:
        g, c, e = (p[0], p[0], p[1]) if len(p) == 2 else p
        if e == math.inf or (np.isfinite(e) and np.isfinite(c) and c > 0):
            out.append((g, c, e))
    return sorted(out, key=lambda p: (p[0], p[1], p[2]))


def _crossing(pts, target):
    """Cost where the error first falls to the target, by log-log interpolation from the level
    before; a level that did not converge says nothing about where the error crossed, so nothing is
    interpolated across it."""
    for (c0, e0), (c1, e1) in zip([(None, None)] + pts[:-1], pts):
        if e1 <= target:
            if c0 is None or e0 <= target or not np.isfinite(e0) or e0 <= 0 or e1 <= 0:
                return c1
            t = (math.log(target) - math.log(e0)) / (math.log(e1) - math.log(e0))
            return math.exp(math.log(c0) + t * (math.log(c1) - math.log(c0)))
    return float("nan")


def cost_to_target(points, target):
    """points: (grid, cost, error) for the levels of one (x, m, form), error +inf for a level that did
    not converge (see levels). Returns (first crossing, envelope, conservative), see the module
    docstring; first <= envelope <= conservative."""
    pts = _levels(points)
    if not pts:
        return float("nan"), float("nan"), float("nan")
    env = [e for _, _, e in pts]
    for i in range(len(env) - 2, -1, -1):
        env[i] = max(env[i], env[i + 1])
    envelope = _crossing([(c, e) for (_, c, _), e in zip(pts, env)], target)
    cons = next((pts[i][1] for i in range(len(pts)) if env[i] <= target), float("nan"))
    return _crossing([(c, e) for _, c, e in pts], target), envelope, cons


def meets_on_coarsest(points, target):
    """True when every level, the coarsest included, meets the target: the envelope then credits the
    coarsest grid's cost, an upper bound on the cost to the target, since no coarser grid was run."""
    pts = _levels(points)
    return bool(pts) and all(e <= target for _, _, e in pts)


def sign_changes(values):
    v = [x for x in values if np.isfinite(x) and x != 0]
    return sum(1 for a, b in zip(v, v[1:]) if a * b < 0)


def m_label(m_re, m_im):
    return f"{m_re:g}" + (f"+{m_im:g}i" if m_im else "")


def plot_maps(table, out_dir, metric, ylabel, fname):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    xs = sorted({r["x"] for r in table if r["kind"] == "main"})
    ms = sorted({(r["m_re"], r["m_im"]) for r in table if r["kind"] == "main"})
    if not xs or not ms:
        return None
    from matplotlib.ticker import LogLocator, NullFormatter
    fig, axes = plt.subplots(len(ms), len(xs), figsize=(2.6 * len(xs) + 1, 2.2 * len(ms) + 1),
                             squeeze=False, sharex=False, sharey=False)
    for i, m in enumerate(ms):
        for j, x in enumerate(xs):
            ax = axes[i][j]
            for spine in ("top", "right"):
                ax.spines[spine].set_visible(False)
            for s in ax.spines.values():
                s.set_color(MUTED)
            ax.tick_params(colors=MUTED, labelsize=7)
            ax.grid(True, which="major", color=GRID, linewidth=0.6)
            ax.set_axisbelow(True)
            sel = [r for r in table if r["x"] == x and (r["m_re"], r["m_im"]) == m and r["status"] == "ok"
                   and r["kind"] == "main" and np.isfinite(r.get(metric, float("nan")))]
            for f in FORMS:
                for derived in (False, True):
                    name = DERIVED.get(f) if derived else f
                    if derived and name is None:
                        continue
                    pts = [(r["cost_hw"], r[metric]) for r in sorted(sel, key=lambda r: int(r["box"]))
                           if r["form"] == name and r["cost_hw"] > 0]
                    if not pts:
                        continue
                    c, e = zip(*pts)
                    e = np.maximum(np.array(e), UNRESOLVED * 0.5)
                    ax.plot(c, e, color=COLORS[f], linewidth=2 if not derived else 1.2,
                            linestyle="-" if not derived else "--", marker=MARKERS[f],
                            markersize=4 if not derived else 3, markerfacecolor=COLORS[f] if not derived else "white",
                            label=name)
                    # runs whose Green's tensor cubature missed its precision: not a clean full-IGT point
                    bad = [(r["cost_hw"], max(r[metric], UNRESOLVED * 0.5)) for r in sel
                           if r["form"] == name and r["cost_hw"] > 0 and r.get("n_igt_fail")]
                    if bad:
                        ax.plot(*zip(*bad), linestyle="none", marker="x", markersize=6, color=INK,
                                label="IGT integration warning")
            ax.set_xscale("log")
            ax.set_yscale("log")
            for axis in (ax.xaxis, ax.yaxis):
                axis.set_major_locator(LogLocator(base=10, numticks=6))
                axis.set_minor_formatter(NullFormatter())
            if i == 0:
                ax.set_title(f"x = {x:g}", fontsize=9, color=INK)
            if j == 0:
                ax.set_ylabel(f"m = {m_label(*m)}\n{ylabel}", fontsize=8, color=INK)
            if i == len(ms) - 1:
                ax.set_xlabel("cost: (products to 1e-5 + init) x F log2 F", fontsize=7, color=MUTED)
    handles, labels = [], []
    for ax in np.ravel(axes):
        for h, l in zip(*ax.get_legend_handles_labels()):
            if l not in labels:
                handles.append(h)
                labels.append(l)
    if handles:
        fig.legend(handles, labels, loc="upper center", ncol=4, frameon=False, fontsize=8)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    path = os.path.join(out_dir, fname)
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


def other_scat(form):
    """The same runs with the other -scat: IGT_SO <-> IGT_SO_dr and so on; None for LDR and FCD."""
    if form in DERIVED:
        return DERIVED[form]
    return base_form(form) if form in DERIVED.values() else None


def winners(ctt):
    """Cheapest formulation per (x, m, metric, target) from the cost_hw rows of cost_to_target, with
    the runner-up and the coarsest_tie and near_tie flags (module docstring). Curves with Green's
    tensor integration warnings are not eligible (not a clean full IGT)."""
    cells = defaultdict(list)
    for r in ctt:
        if r["cost"] == "cost_hw":
            cells[(r["x"], r["m_re"], r["m_im"], r["metric"], r["target"])].append(r)
    out = []
    for (x, mre, mim, metric, target), rs in sorted(cells.items()):
        ok = [r for r in rs if not r["igt_fail_runs"]]
        env = [r for r in ok if np.isfinite(r["cost_envelope"])]
        cons = [r for r in ok if np.isfinite(r["cost_conservative"])]
        ldr = next((r for r in rs if r["form"] == "LDR"), None)
        row = {"x": x, "m_re": mre, "m_im": mim, "metric": metric, "target": target,
               "winner": "", "ratio_to_ldr": float("nan"), "winner_conservative": "",
               "ratio_to_ldr_conservative": float("nan"), "same_winner": "", "nonmonotone": 0,
               "excluded_cheaper": "", "coarsest_tie": "", "near_tie": 0, "runner_up": "",
               "runner_up_ratio": float("nan"), "scat_tie": ""}
        if env:
            best = min(env, key=lambda r: r["cost_envelope"])
            row["winner"] = best["form"]
            if ldr and ldr["cost_envelope"] > 0:
                row["ratio_to_ldr"] = best["cost_envelope"] / ldr["cost_envelope"]
            row["nonmonotone"] = int(bool(best["nonmonotone"] or (ldr and ldr["nonmonotone"])))
            row["excluded_cheaper"] = " ".join(sorted(
                r["form"] for r in rs if r["igt_fail_runs"] and r["cost_envelope"] < best["cost_envelope"]))
            rivals = [r for r in env if base_form(r["form"]) != base_form(best["form"])]
            runner = min(rivals, key=lambda r: r["cost_envelope"]) if rivals else None
            if runner:
                row["runner_up"] = runner["form"]
                row["runner_up_ratio"] = runner["cost_envelope"] / best["cost_envelope"]
                row["near_tie"] = int(row["runner_up_ratio"] < NEAR_TIE)
            twin = next((r for r in env if r["form"] == other_scat(best["form"])), None)
            if twin and twin["cost_envelope"] == best["cost_envelope"]:
                row["scat_tie"] = twin["form"]
            tie = []
            if best.get("met_on_coarsest"):
                if best["form"] != "LDR" and ldr and ldr.get("met_on_coarsest"):
                    tie.append("ldr")
                if runner and runner.get("met_on_coarsest"):
                    tie.append("runner_up")
            row["coarsest_tie"] = " ".join(tie)
        if cons:
            bc = min(cons, key=lambda r: r["cost_conservative"])
            row["winner_conservative"] = bc["form"]
            if ldr and ldr["cost_conservative"] > 0:
                row["ratio_to_ldr_conservative"] = bc["cost_conservative"] / ldr["cost_conservative"]
        if env and cons:
            row["same_winner"] = int(row["winner"] == row["winner_conservative"])
        out.append(row)
    return out


def point_runs(table, gruns):
    """Per (x, m) of the main grid: runs planned in grid.json, planned runs without a result yet
    (missing), runs that did not converge (noconv) and the resonance indicator."""
    planned, done, noconv, reso = Counter(), Counter(), Counter(), {}
    for g in gruns.values():
        if g.get("kind") == "main":
            planned[(float(g["x"]), float(g["m_re"]), float(g["m_im"]))] += 1
    for r in table:
        if r["kind"] != "main" or r.get("derived"):
            continue
        p = (r["x"], r["m_re"], r["m_im"])
        done[p] += 1
        noconv[p] += int(r["status"] == "noconv")
        if np.isfinite(r["resonance"]):
            reso[p] = max(reso.get(p, 0.0), r["resonance"])
    return {p: {"planned": planned[p], "missing": max(planned[p] - done[p], 0), "noconv": noconv[p],
                "resonance": reso.get(p, float("nan"))} for p in set(planned) | set(done)}


def neighbour_groups(points, tol=NEIGHBOUR):
    """Groups of (x, m_re, m_im) points with the same m whose x lie within tol of a neighbour."""
    by_m = defaultdict(set)
    for x, mre, mim in points:
        by_m[(mre, mim)].add(x)
    groups = []
    for (mre, mim), xs in sorted(by_m.items()):
        xs = sorted(xs)
        run = [xs[0]]
        for a, b in zip(xs, xs[1:]):
            if b / a - 1 <= tol:
                run.append(b)
                continue
            if len(run) > 1:
                groups.append([(x, mre, mim) for x in run])
            run = [b]
        if len(run) > 1:
            groups.append([(x, mre, mim) for x in run])
    return groups


def neighbour_test(cheap, groups):
    """'pass' or 'fail' per (x, m_re, m_im, metric, target) cell of a neighbour group: it passes when
    every point of the group has a winner of the same formulation (either -scat). A point where no
    formulation reaches the target while a neighbour has a winner fails it too. Cells of a group in
    which no point has a winner get no verdict."""
    cell = {(c["x"], c["m_re"], c["m_im"], c["metric"], c["target"]): c for c in cheap}
    out = {}
    for grp in groups:
        for metric, target in TARGETS:
            keys = [p + (metric, target) for p in grp]
            fams = [base_form(cell[k]["winner"]) if k in cell else "" for k in keys]
            if not any(fams):
                continue
            verdict = "pass" if all(fams) and len(set(fams)) == 1 else "fail"
            out.update({k: verdict for k in keys})
    return out


def flag_cells(cheap, points):
    """Adds provisional and resonant (with what they rest on) and the list of flags to every cell."""
    test = neighbour_test(cheap, neighbour_groups({(c["x"], c["m_re"], c["m_im"]) for c in cheap}))
    for c in cheap:
        info = points.get((c["x"], c["m_re"], c["m_im"]), {})
        c["missing_runs"] = info.get("missing", 0)
        c["noconv_runs"] = info.get("noconv", 0)
        c["provisional"] = int(bool(c["missing_runs"] or c["noconv_runs"]))
        c["resonance"] = info.get("resonance", float("nan"))
        c["neighbour_test"] = test.get((c["x"], c["m_re"], c["m_im"], c["metric"], c["target"]), "")
        c["resonant"] = int(bool(c["resonance"] > RESONANT or c["neighbour_test"] == "fail"))
        c["flags"] = " ".join(f for f in FLAGS if c[f])
    return cheap


def target_label(metric, target):
    return ("|Qext error|" if metric == "qext_abs" else "S11 L2 error") + f" <= {target:g}"


def plot_winners(cheap, out_dir, neighbour_note="the neighbour test"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    if not cheap:
        return None
    xs = sorted({r["x"] for r in cheap})
    ms = sorted({(r["m_re"], r["m_im"]) for r in cheap})
    cell = {(r["x"], r["m_re"], r["m_im"], r["metric"], r["target"]): r for r in cheap}
    ncol = 2
    nrow = math.ceil(len(TARGETS) / ncol)
    # cells wide enough for the longest label (IGT_SO_dr*!) at this font size
    fig, axes = plt.subplots(nrow, ncol, figsize=(ncol * (0.86 * len(xs) + 0.8), nrow * (0.66 * len(ms) + 0.8) + 1.5),
                             squeeze=False)
    for k, (metric, target) in enumerate(TARGETS):
        ax = axes[k // ncol][k % ncol]
        ax.set_xlim(-0.5, len(xs) - 0.5)
        ax.set_ylim(-0.5, len(ms) - 0.5)
        n_win = n_clean = 0
        for i, m in enumerate(ms):
            for j, x in enumerate(xs):
                c = cell.get((x, m[0], m[1], metric, target))
                if c is None:
                    continue
                code = " ".join(FLAG_CODES[f] for f in FLAGS if c[f])
                if not c["winner"]:
                    ax.text(j, i, "none" + (f"\n{code}" if code else ""), ha="center", va="center",
                            fontsize=6.5, color=MUTED, linespacing=1.3)
                    continue
                best = c["winner"]
                n_win += 1
                n_clean += not code
                ax.add_patch(plt.Rectangle((j - 0.46, i - 0.44), 0.92, 0.88, facecolor=COLORS[base_form(best)],
                                           alpha=0.14 if code else 0.6, linewidth=0))
                ratio = c["ratio_to_ldr"]
                lines = [best + ("*" if c["same_winner"] == 0 else "") + ("!" if c["excluded_cheaper"] else "")]
                if best != "LDR":
                    lines.append(f"{ratio:.2g}x LDR" if np.isfinite(ratio) else "LDR not reached")
                if code:
                    lines.append(code)
                ax.text(j, i, "\n".join(lines), ha="center", va="center", fontsize=6.5,
                        color=MUTED if code else INK, linespacing=1.3)
        ax.set_xticks(range(len(xs)), [f"{x:g}" for x in xs], fontsize=7.5, color=MUTED)
        ax.set_yticks(range(len(ms)), [m_label(*m) for m in ms], fontsize=7.5, color=MUTED)
        ax.set_xlabel("x", fontsize=8, color=INK)
        ax.set_ylabel("m", fontsize=8, color=INK)
        ax.set_title(f"Cheapest to {target_label(metric, target)}: {n_clean} of {n_win} winners carry no flag",
                     fontsize=8.5, color=INK, loc="left")
        for s in ax.spines.values():
            s.set_visible(False)
        ax.tick_params(length=0)
    for k in range(len(TARGETS), nrow * ncol):
        axes[k // ncol][k % ncol].set_visible(False)
    handles = [Patch(facecolor=COLORS[f], alpha=0.6, label=f if f not in DERIVED else f"{f} or {DERIVED[f]}")
               for f in FORMS]
    handles.append(Patch(facecolor=MUTED, alpha=0.14, label="pale: winner with a flag"))
    fig.legend(handles=handles, loc="upper center", ncol=len(handles), frameon=False, fontsize=7.5)
    fig.text(0.01, 0.01,
             "Solid cells carry no flag; pale cells carry the flags their letters name. "
             "C coarsest-grid tie: the winner and LDR, or the winner and the runner-up, meet the target on their "
             "coarsest grid, so the ratio compares coarsest-grid costs only. "
             f"N near tie: the runner-up (another formulation) costs less than {NEAR_TIE:g} times the winner, inside "
             "the timing noise of the initialization. P provisional: the point still misses runs, or a run there did "
             f"not converge. R resonant: resonance indicator above {RESONANT:g}, or {neighbour_note} gives different "
             "winners. * the strict rule picks another formulation. ! a curve with Green's tensor integration "
             "warnings would be cheaper and is left out. none: no formulation reaches the target on the grids run. "
             "Cost where the running maximum of the error over the finer grids, in grid order, reaches the target; "
             "a grid whose run did not converge does not reach it. Cost = (products to 1e-5 + init) x F log2 F, "
             "this machine and grid only.",
             fontsize=7, color=MUTED, wrap=True)
    fig.tight_layout(rect=(0, 0.075, 1, 0.965))
    path = os.path.join(out_dir, "cheapest_formulation.png")
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


def write_csv(path, rows, cols):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for r in rows:
            w.writerow([fmt(r.get(c, "")) for c in cols])


def fmt(v):
    if isinstance(v, float):
        return "" if not np.isfinite(v) else f"{v:.6g}"
    return v


def reproduction_line(val, grid):
    """First line of summary.md: nothing from the night is posted unless this says PASS."""
    expected = sum(1 for g in grid["runs"] if g.get("expect", {}).get("check") == "repro" and g["expect"].get("graded"))
    graded = [v for v in val if v["check"] == "repro" and v["pass"] != ""]
    head = "Reproduction of the 2006 LDR errors (Yurkin, Maltsev and Hoekstra, JOSA A 23, 2592, Table 1): "
    if not expected:
        return head + "not graded in this grid (no graded reproduction point)."
    n_ok = sum(int(v["pass"]) for v in graded)
    if len(graded) < expected:
        return head + (f"INCOMPLETE, {len(graded)} of {expected} graded points analysed ({n_ok} pass); "
                       "nothing from this analysis is posted until all pass.")
    if n_ok == expected:
        return head + f"PASS, {n_ok} of {expected} graded points of the right sign and within 10%."
    return head + (f"FAIL, {expected - n_ok} of {expected} graded points of the wrong sign or off by more than 10%; "
                   "nothing from this analysis is posted while this fails.")


def main(argv=None):
    p = argparse.ArgumentParser(description="Errors against Mie and cost maps for the ADDA runs.")
    p.add_argument("--csv", default=os.path.join(ROOT, "results", "runs.csv"))
    p.add_argument("--runs-dir", default=os.path.join(ROOT, "runs"))
    p.add_argument("--grid", default=os.path.join(HERE, "grid.json"))
    p.add_argument("--out", default=os.path.join(ROOT, "results"))
    a = p.parse_args(argv)
    # Without the raw output the Mueller files and the validation gate are missing, and the tables would
    # come out without S11 errors or -scat dr variants instead of failing.
    if not os.path.isdir(a.runs_dir):
        sys.exit(f"analyze.py: no raw ADDA output at {a.runs_dir}. This script reads each run's ADDA output "
                 "(runs/<id>/out) besides results/runs.csv, and that output is not in this repository: "
                 "run the grid first (README.md, How to reproduce). The tables in results/ are its output.")
    os.makedirs(os.path.join(a.out, "figures"), exist_ok=True)
    with open(a.grid) as fh:
        grid = json.load(fh)
    gruns = {r["id"]: r for r in grid["runs"]}
    rows = latest_rows(a.csv)
    ref = t_mv_reference(rows)
    allow, why = gate_allows_derived(a.runs_dir)

    table, skipped = [], []
    for rid, r in rows.items():
        if r["status"] not in ("ok", "noconv"):
            skipped.append((rid, r["status"]))
            continue
        res = analyze_run(r, a.runs_dir, ref)
        table.append(res)
        if allow and res["form"] in DERIVED and r["status"] == "ok":
            table.append(derived_row(res))

    cols = ["run_id", "kind", "block", "status", "form", "x", "m_re", "m_im", "box", "level", "default_grid",
            "y", "n_internal", "n_dipoles", "n_dipoles_expected", "symmetries", "qext", "qext_mie", "qext_err",
            "qext_abs", "qabs_err", "g_err", "s11_l2", "s11_max", "s11_rms", "optical_theorem", "csca_int_err",
            "ot_resolved", "n_mv", "n_mv_all", "cost_basis", "iter_to_1e5", "init_mv", "init_mv_coarse",
            "fft_points", "t_mv", "t_mv_source", "t_mv_over_ref", "cpu_form", "cpu_total", "wall", "cost_hw",
            "cost_cal", "slow_core", "user_active", "started_utc", "maxrss_mib", "n_igt_fail", "resonance",
            "mie_code_diff_qext", "mie_code_diff_s11", "derived"]
    write_csv(os.path.join(a.out, "errors.csv"), table, cols)

    # cost to target, per (x, m, form), main grid only. A run that did not converge stays in its curve as
    # a level that reaches no target; its -scat dr variant is the same run, so it fails there too.
    groups = defaultdict(list)
    for r in table:
        if r["kind"] == "main" and r["status"] in ("ok", "noconv"):
            groups[(r["x"], r["m_re"], r["m_im"], r["form"])].append(r)
            if allow and r["status"] == "noconv" and r["form"] in DERIVED:
                groups[(r["x"], r["m_re"], r["m_im"], DERIVED[r["form"]])].append(r)
    ctt = []
    for (x, mre, mim, f), rs in sorted(groups.items()):
        ok = [r for r in rs if r["status"] == "ok"]
        n_fail = sum(1 for r in ok if r.get("n_igt_fail"))
        sc = sign_changes([r["qext_err"] for r in sorted(ok, key=lambda r: int(r["box"]))])
        for metric, target in TARGETS:
            goal = max(target, UNRESOLVED)
            for cost in ("cost_hw", "cost_cal"):
                lv = levels(rs, cost, metric)
                cf, ce, cc = cost_to_target(lv, goal)
                ctt.append({"x": x, "m_re": mre, "m_im": mim, "form": f, "metric": metric, "target": target,
                            "cost": cost, "cost_envelope": ce, "cost_conservative": cc, "cost_first_crossing": cf,
                            "nonmonotone": int(bool(np.isfinite(cf) and not (np.isfinite(ce) and ce <= cf * (1 + 1e-9)))),
                            "first_gt2x_below": int(bool(np.isfinite(cf) and not (np.isfinite(ce) and ce <= 2 * cf))),
                            "n_grids": len(ok), "igt_fail_runs": n_fail, "qext_sign_changes": sc,
                            "n_noconv": len(rs) - len(ok), "met_on_coarsest": int(meets_on_coarsest(lv, goal))})
    ldr_rows = {(q["x"], q["m_re"], q["m_im"], q["metric"], q["target"], q["cost"]): q for q in ctt if q["form"] == "LDR"}
    for r in ctt:
        ldr = ldr_rows.get((r["x"], r["m_re"], r["m_im"], r["metric"], r["target"], r["cost"]))
        for col, src in (("ratio_to_ldr", "cost_envelope"), ("ratio_to_ldr_conservative", "cost_conservative")):
            r[col] = r[src] / ldr[src] if ldr and ldr[src] > 0 else float("nan")
    write_csv(os.path.join(a.out, "cost_to_target.csv"), ctt,
              ["x", "m_re", "m_im", "form", "metric", "target", "cost", "cost_envelope", "cost_conservative",
               "cost_first_crossing", "nonmonotone", "first_gt2x_below", "ratio_to_ldr", "ratio_to_ldr_conservative",
               "n_grids", "igt_fail_runs", "qext_sign_changes", "n_noconv", "met_on_coarsest"])
    points = point_runs(table, gruns)
    cheap = flag_cells(winners(ctt), points)
    write_csv(os.path.join(a.out, "cheapest.csv"), cheap,
              ["x", "m_re", "m_im", "metric", "target", "winner", "ratio_to_ldr", "winner_conservative",
               "ratio_to_ldr_conservative", "same_winner", "nonmonotone", "excluded_cheaper",
               "coarsest_tie", "near_tie", "provisional", "resonant", "flags", "runner_up", "runner_up_ratio",
               "scat_tie", "missing_runs", "noconv_runs", "resonance", "neighbour_test"])
    groups_nb = neighbour_groups({(c["x"], c["m_re"], c["m_im"]) for c in cheap})
    neighbour_note = ("the neighbour test, which exists only at " + "; ".join(
        f"m = {m_label(g[0][1], g[0][2])} (x = {', '.join(f'{p[0]:g}' for p in g)})" for g in groups_nb) + ","
        if groups_nb else "a neighbour test (none in this grid)")

    # default grid comparison (R9)
    dg = []
    for r in table:
        if r["kind"] == "main" and str(r["default_grid"]) == "1" and r["status"] == "ok":
            ldr = [q for q in table if q["kind"] == "main" and q["form"] == "LDR" and q["x"] == r["x"]
                   and (q["m_re"], q["m_im"]) == (r["m_re"], r["m_im"]) and q["box"] == r["box"] and q["status"] == "ok"]
            row = {k: r.get(k) for k in ("x", "m_re", "m_im", "box", "form", "qext_err", "s11_l2", "n_mv", "cost_hw",
                                         "n_igt_fail")}
            if ldr:
                l0 = ldr[0]
                row["qext_ratio_to_ldr"] = r["qext_abs"] / l0["qext_abs"] if l0["qext_abs"] > 0 else float("nan")
                row["s11_ratio_to_ldr"] = r.get("s11_l2", float("nan")) / l0.get("s11_l2", float("nan"))
                row["cost_ratio_to_ldr"] = r["cost_hw"] / l0["cost_hw"] if l0["cost_hw"] > 0 else float("nan")
            dg.append(row)
    write_csv(os.path.join(a.out, "default_grid.csv"), dg,
              ["x", "m_re", "m_im", "box", "form", "qext_err", "s11_l2", "n_mv", "cost_hw", "qext_ratio_to_ldr",
               "s11_ratio_to_ldr", "cost_ratio_to_ldr", "n_igt_fail"])

    # validation and repeatability
    val = []
    for r in table:
        g = gruns.get(r["run_id"], {})
        exp = g.get("expect", {})
        if exp.get("check") == "repro":
            pub = exp["published_err"]
            ok = (r["qext_err"] * pub > 0 and abs(abs(r["qext_err"]) - abs(pub)) <= 0.1 * abs(pub)) if exp["graded"] else None
            val.append({"check": "repro", "run_id": r["run_id"], "value": r["qext_err"], "reference": pub,
                        "pass": "" if ok is None else int(ok),
                        "note": f"x={r['x']:g} grid {r['box']}; Mie Qext {r['qext_mie']:.6f} (published {exp['published_qext']})"})
        elif exp.get("check") == "e2e":
            val.append({"check": "e2e", "run_id": r["run_id"], "value": r["qext_err"], "reference": 0.0, "pass": "",
                        "note": f"x={r['x']:g} m={m_label(r['m_re'], r['m_im'])} grid {r['box']}, y={float(r['y']):.3f}, "
                                f"S11 L2 error {r.get('s11_l2', float('nan')):.2e}"})
        elif exp.get("check") == "convention":
            amp = read_matrix(os.path.join(a.runs_dir, r["run_id"], "out", "ampl"))
            if amp:
                theta, d = amp
                M = mie(r["x_used"], complex(r["m_re"], r["m_im"]), theta)
                s1 = d["s1r"] + 1j * d["s1i"]
                err = float(np.max(np.abs(s1 - M["s1"])) / np.max(np.abs(M["s1"])))
                val.append({"check": "convention_S1", "run_id": r["run_id"], "value": err, "reference": 0.1,
                            "pass": int(err < 0.1), "note": f"S1(0) ADDA {s1[0]:.5g}, Mie {M['s1'][0]:.5g}"})
        if r["kind"] == "cal" and g.get("repeat_of"):
            orig = [q for q in table if q["run_id"] == g["repeat_of"]]
            if orig:
                dq = abs(r["qext"] / orig[0]["qext"] - 1)
                val.append({"check": "repeat_R12", "run_id": r["run_id"], "value": dq, "reference": 1e-8,
                            "pass": int(dq <= 1e-8),
                            "note": f"Qext against {g['repeat_of']}; FFTW_MEASURE may pick another plan per run, so "
                                    "differences up to the solver tolerance are not a pipeline error"})
    by_src = defaultdict(list)
    for r in table:
        g = gruns.get(r["run_id"], {})
        if r["kind"] == "cal" and g.get("repeat_of") and np.isfinite(r["cpu_form"]):
            by_src[g["repeat_of"]].append(r["cpu_form"])
    for src, v in by_src.items():
        if len(v) >= 2 and np.mean(v) > 0:
            cv = float(np.std(v, ddof=1) / np.mean(v))
            # ADDA prints times to 0.1 ms: below 0.1 s the spread is mostly rounding, so it is not graded
            graded = np.mean(v) >= 0.1
            val.append({"check": "timing_cv_R7", "run_id": src, "value": cv, "reference": 0.05,
                        "pass": int(cv <= 0.05) if graded else "",
                        "note": f"{len(v)} serial copies, mean {np.mean(v):.3g} s" + ("" if graded else ", too short to grade")})
    # R14: every formulation of a group used the same dipoles and symmetry, and the count is the expected one
    r14 = []
    by_g = defaultdict(list)
    for r in table:
        if r["kind"] == "main" and not r.get("derived"):
            by_g[(r["x"], r["m_re"], r["m_im"], int(r["box"]))].append(r)
    for (x, mre, mim, box), rs in sorted(by_g.items()):
        nd = sorted({str(r["n_dipoles"]) for r in rs})
        sy = sorted({str(r["symmetries"]) for r in rs})
        if len(nd) > 1 or len(sy) > 1:
            r14.append(f"x={x:g} m={m_label(mre, mim)} grid {box}: dipoles {nd}, symmetries {sy}")
    for r in table:
        if not r.get("derived") and str(r.get("n_dipoles_expected", "")) not in ("", str(r["n_dipoles"])):
            r14.append(f"{r['run_id']}: {r['n_dipoles']} dipoles, expected {r['n_dipoles_expected']}")
    val.append({"check": "same_dipoles_symmetry_R14", "run_id": "", "value": len(r14), "reference": 0,
                "pass": int(not r14), "note": f"{len(by_g)} groups checked" + ("; " + "; ".join(r14[:5]) if r14 else "")})
    worst_codes = max([r["mie_code_diff_qext"] for r in table if np.isfinite(r["mie_code_diff_qext"])] or [float("nan")])
    val.append({"check": "mie_codes", "run_id": "", "value": worst_codes, "reference": 1e-10,
                "pass": int(worst_codes < 1e-10) if np.isfinite(worst_codes) else "", "note": "largest Qext difference mie_bh vs miepython"})
    write_csv(os.path.join(a.out, "validation.csv"), val, ["check", "run_id", "value", "reference", "pass", "note"])

    figs = [plot_maps(table, os.path.join(a.out, "figures"), "qext_abs", "|Qext error|", "error_vs_cost_qext.png"),
            plot_maps(table, os.path.join(a.out, "figures"), "s11_l2", "S11 L2 error", "error_vs_cost_s11.png"),
            plot_winners(cheap, os.path.join(a.out, "figures"), neighbour_note)]

    nan = float("nan")
    base = [r for r in table if not r.get("derived")]
    n_ok = sum(1 for r in base if r["status"] == "ok")
    n_nc = sum(1 for r in base if r["status"] == "noconv")
    planned_main = sum(1 for g in grid["runs"] if g.get("kind") == "main")
    missing_main = max(planned_main - sum(1 for r in base if r["kind"] == "main"), 0)
    fails = defaultdict(int)
    for r in base:
        if r.get("n_igt_fail"):
            fails[r["form"]] += 1
    drift = defaultdict(list)
    for r in base:
        if np.isfinite(r.get("t_mv_over_ref", nan)) and len(str(r.get("started_utc", ""))) >= 13:
            drift[str(r["started_utc"])[:13]].append((r["t_mv_over_ref"], r["fft_points"]))
    # init_mv of a main run against its serial copies (R7): the timing noise behind NEAR_TIE
    init_copies = defaultdict(list)
    for r in base:
        src = gruns.get(r["run_id"], {}).get("repeat_of")
        if r["kind"] == "cal" and src and r["init_mv"] > 0:
            init_copies[src].append(r["init_mv"])
    by_id = {r["run_id"]: r for r in base}
    init_noise = [by_id[s]["init_mv"] / float(np.median(v)) for s, v in init_copies.items()
                  if s in by_id and by_id[s]["init_mv"] > 0]
    conc = [r["_max_conc"] for r in base if r["kind"] == "main" and np.isfinite(r.get("_max_conc", nan))]
    ot = [r for r in base if np.isfinite(r.get("optical_theorem", nan))]
    ot_res = [r for r in ot if r.get("ot_resolved")]
    ot_none = sorted({r["x"] for r in ot} - {r["x"] for r in ot_res})
    ot_dr = [r for r in table if r.get("derived") and np.isfinite(r.get("optical_theorem", nan))]
    ot_dr_res = [r["optical_theorem"] for r in ot_dr if r.get("ot_resolved")]
    main_base = [r for r in base if r["kind"] == "main"]
    n_basis = sum(1 for r in main_base if r.get("cost_basis") != "1e-5")
    n_basis_nc = sum(1 for r in main_base if r.get("cost_basis") != "1e-5" and r["status"] == "noconv")
    n_nc_1e5 = sum(1 for r in main_base if r["status"] == "noconv" and r.get("cost_basis") == "1e-5")
    n_coarse = sum(1 for r in main_base if r.get("init_mv_coarse"))

    wc = [c for c in cheap if c["winner"]]
    clean = [c for c in wc if not c["flags"]]
    n_flag = {f: sum(1 for c in wc if c[f]) for f in FLAGS}
    n_tie_ldr = sum(1 for c in wc if "ldr" in c["coarsest_tie"].split())
    n_tie_ru = sum(1 for c in wc if "runner_up" in c["coarsest_tie"].split())
    by_count = lambda cnt: ", ".join(f"{f} {n}" for f, n in sorted(cnt.items(), key=lambda kv: (-kv[1], kv[0])))  # noqa: E731
    per_target = [f"{target_label(mt, t)}: " + (by_count(Counter(c["winner"] for c in clean
                                                                if (c["metric"], c["target"]) == (mt, t))) or "none")
                  for mt, t in TARGETS]
    verdicts = {(mt, t): {c["neighbour_test"] for c in cheap if (c["metric"], c["target"]) == (mt, t)} - {""}
                for mt, t in TARGETS}
    nb_fail = [target_label(*k) for k, v in verdicts.items() if "fail" in v]
    nb_pass = sum(1 for v in verdicts.values() if v == {"pass"})
    nb_none = sum(1 for v in verdicts.values() if not v)

    def cell_text(c):
        if c["winner"] != "LDR":
            ratio = f" {c['ratio_to_ldr']:.2g}x LDR" if np.isfinite(c["ratio_to_ldr"]) else " (LDR does not reach it)"
        elif c["runner_up"]:
            ratio = f" (next {c['runner_up']} at {c['runner_up_ratio']:.2g}x)"
        else:
            ratio = " (no other formulation reaches it)"
        return f"x={c['x']:g} m={m_label(c['m_re'], c['m_im'])} {target_label(c['metric'], c['target'])}: {c['winner']}{ratio}"

    lines = ["# Analysis digest (generated by scripts/analyze.py)", "",
             "- " + reproduction_line(val, grid),
             f"- Input: {os.path.relpath(a.csv, ROOT)}; {len(rows)} runs with a row, {n_ok} ok, {n_nc} not converged, "
             f"{len(skipped)} other ({', '.join(sorted({s for _, s in skipped})) or 'none'}); {missing_main} of the "
             f"{planned_main} planned main runs have no result yet. In the cost-to-target rules a run that did not "
             f"converge counts as not reaching any target; the error figures leave such runs out.",
             f"- Derived -scat dr variants: {'included' if allow else 'not included'} ({why}).",
             "- -scat: the issue does not say which -scat goes with IGT_SO. IGT_SO, IGT3 and IGT are run with "
             "-scat igt_so; IGT_SO_dr, IGT3_dr and IGT_dr are the same runs with -scat dr (derived exactly), and "
             "every table lists both.",
             f"- Cost: matrix-vector products to reach 1e-5 (what a default user pays) plus the formulation's "
             f"initialization (init_mv, in products of the same run), times F log2 F. {n_basis} main runs had no "
             f"1e-5 crossing in their residual history and count all products ("
             + ("none of them converged" if n_basis and n_basis_nc == n_basis else f"{n_basis_nc} of them did not converge")
             + f"); {n_nc_1e5} runs that did not converge did pass 1e-5, so a default user would have had a "
             f"result from them, but they still count as not converged. {n_coarse} main runs have an "
             f"initialization under 1 ms (init_mv_coarse).",
             "- Timing noise: the product count in cost_hw does not depend on the machine, but init_mv is a ratio "
             "of times measured under the night's load. "
             + (f"For the {len(init_noise)} runs repeated serially (R7), init_mv in the main grid is "
                f"{min(init_noise):.2f} to {max(init_noise):.2f} times that of the serial copies, so cost "
                f"margins under {NEAR_TIE - 1:.0%} are reported as near ties (near_tie)."
                if init_noise else f"No serial repeats measure how much; cost margins under {NEAR_TIE - 1:.0%} "
                "are reported as near ties (near_tie)."),
             f"- Cheapest-formulation map (cheapest.csv, figures/cheapest_formulation.png): {len(wc)} of {len(cheap)} "
             f"cells have a winner. Flags say how far a winner can be trusted: coarsest_tie {n_flag['coarsest_tie']} "
             f"(the winner and LDR meet the target on their coarsest grid in {n_tie_ldr}, the winner and the "
             f"runner-up in {n_tie_ru}; the ratio then compares coarsest-grid costs only), near_tie "
             f"{n_flag['near_tie']} (the runner-up, another formulation, costs less than {NEAR_TIE:g} times the "
             f"winner), provisional {n_flag['provisional']} (the point misses runs or a run there did not converge), "
             f"resonant {n_flag['resonant']} (resonance indicator above {RESONANT:g}, or the neighbour test fails). "
             f"{len(clean)} cells carry no flag.",
             f"- Winners in the {len(clean)} cells with no flag: " + "; ".join(per_target)
             + (f". In all: {by_count(Counter(c['winner'] for c in clean))}. Of these cells, "
                f"{sum(1 for c in clean if c['nonmonotone'])} are nonmonotone and "
                f"{sum(1 for c in clean if c['same_winner'] == 0)} have another winner under the strict rule."
                if clean else "."),
             "- Cells with no flag: " + ("; ".join(cell_text(c) for c in clean) or "none") + ".",
             f"- Rules: the strict rule (coarsest grid from which every finer grid is below the target) picks the "
             f"same formulation in {sum(1 for c in wc if c['same_winner'] == 1)} of the {len(wc)} cells with a "
             f"winner; in {sum(1 for c in wc if c['nonmonotone'])} the winner's or LDR's error crosses the target "
             f"more than once (nonmonotone); in {sum(1 for c in wc if c['scat_tie'])} the winner's other -scat "
             f"variant costs exactly the same (scat_tie), so its -scat label is a tie.",
             ("- Neighbour test (x within " + f"{NEIGHBOUR:.0%} at the same m; it exists only at "
              + "; ".join(f"m = {m_label(g[0][1], g[0][2])}, x = {', '.join(f'{p[0]:g}' for p in g)}" for g in groups_nb)
              + f"): the winning formulation differs between the neighbours for {len(nb_fail)} of the "
              f"{len(TARGETS)} targets ({', '.join(nb_fail) or 'none'})"
              + (f"; it is the same for {nb_pass}" if nb_pass else "")
              + (f"; for {nb_none} no formulation reaches the target at any of the neighbours" if nb_none else "")
              + ". Cells of a target whose winners differ are marked resonant."
              if groups_nb else "- Neighbour test: none in this grid; only the resonance indicator marks cells resonant."),
             "- Green's tensor integration warnings (full IGT cubature short of its precision): "
             + (", ".join(f"{f} {n} runs" for f, n in sorted(fails.items())) if fails else "none")
             + "; such curves are left out of the cheapest-formulation map and of any IGT_SO-versus-IGT statement.",
             f"- R14 (same dipoles and symmetry across the formulations of a group, expected dipole counts): "
             + ("all consistent." if not r14 else f"{len(r14)} problems: " + "; ".join(r14[:5])),
             f"- Serial calibration: per-product reference times for {len(ref)} FFT grid sizes. "
             + (f"Main runs shared the machine with up to {max(conc):.0f} other runs (median {np.median(conc):.0f}; "
                "max_concurrent in runs.csv), so per-product times include shared cores and memory bandwidth: "
                if conc else "")
             + f"{sum(1 for r in base if r.get('slow_core'))} runs ran at least 1.5 times slower per product than "
             "the serial reference (slow_core). cost_cal converts to seconds of a cool performance core running "
             "alone, not the time the main runs took.",
             "- Per-product time over the serial reference, median by start date and hour (UTC), with the number "
             "of runs and their median FFT size F: "
             + (", ".join(f"{k[:10]} {k[11:13]}h {np.median([v for v, _ in vs]):.2f} "
                          f"(n={len(vs)}, F {np.median([f for _, f in vs]):.2g})" for k, vs in sorted(drift.items()))
                or "no data") + ".",
             f"- Optical theorem (-Csca runs): {len(ot)} runs; {len(ot_res)} with a discrepancy at least 10 times "
             f"ADDA's estimate of its integration error (only those say anything)"
             + (": " + ", ".join(f"{r['run_id']} {r['optical_theorem']:+.2g}" for r in ot_res) if ot_res else "")
             + (f"; none at x = {', '.join(f'{x:g}' for x in ot_none)}" if ot_none else "")
             + (f". Their -scat dr variants (derived): {len(ot_dr_res)} of {len(ot_dr)} resolved"
                + (f", {min(ot_dr_res):+.2g} to {max(ot_dr_res):+.2g}" if ot_dr_res else "") if ot_dr else "") + ".",
             f"- Largest difference between the two Mie codes (Qext): {worst_codes:.1e}.", ""]
    for v in val:
        if v["check"] in ("repro", "convention_S1", "timing_cv_R7", "repeat_R12") and v["pass"] != "":
            lines.append(f"- {v['check']} {v['run_id']}: {v['value']:.3g} (reference {v['reference']:g}) "
                         f"{'pass' if v['pass'] else 'FAIL'}; {v['note']}")
    lines += ["", "Figures: " + ", ".join(os.path.relpath(f, a.out) for f in figs if f)]
    with open(os.path.join(a.out, "summary.md"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
