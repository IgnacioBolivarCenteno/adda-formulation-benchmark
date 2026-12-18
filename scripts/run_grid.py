#!/usr/bin/env python3
"""Night-run driver for the ADDA formulation study (standard library only).

Reads scripts/grid.json (written by scripts/make_grid.py) and runs ADDA once per entry, each run in
runs/<id>/ (ADDA's own output in runs/<id>/out), under 'nice -n 10'. Rules it enforces:
  - at most --max-parallel runs at once (4), and at most --user-parallel (2) while someone uses the
    Mac (HID idle time under 300 s, from 'ioreg -c IOHIDSystem'); extra runs are paused with
    SIGSTOP and resumed with SIGCONT, so no work is lost;
  - the summed predicted RAM of the runs in memory stays under the cap (8 GB);
  - no run starts unless it is predicted to end 3 minutes before the stop time (with the default
    stop at 06:58 UTC this is the rule 'nothing starts after 06:30 unless predicted to end by
    06:55', applied all night); at the stop time every run still going is killed and recorded
    as 'cut';
  - a run is killed and recorded as 'timeout' after --timeout-factor (10) times its predicted time
    (at least --timeout-floor, 300 s) of unpaused wall time; the prior may be 10 times off, and the
    stop time bounds every run anyway;
  - block 0 (validation) runs first and its checks gate the rest; block 1 (calibration) runs one
    at a time; blocks 2 and 3 follow in order of predicted cost, all formulations of one
    (x, m, grid) together.
Predictions start from the prior in scripts/adda_model.py and are refined from every finished run.
A run stopped by a timeout or a cut gives lower bounds: on its matrix-vector products if it wrote
residuals, otherwise on the time before the first iteration (the D-matrix phase of full IGT).

Resumable: a run whose latest row in the CSV is ok, noconv or failed is skipped; a cut run (or one
without a row) is run again, its old folder kept in runs/_attempts/. A timed-out run of the main
grid is run again (at most MAX_TIMEOUT_ATTEMPTS attempts in all) once its refined prediction no longer
fits the limit that stopped it; --retry-failed and --retry-timeout rerun the others.
Each child's pid and start time are kept in runs/<id>/pid until its row is written: a driver that
dies without cleaning up (SIGKILL, power loss) leaves these files, and the next driver stops any such
run that is still alive before it starts anything, so no run is ever duplicated.
One row per finished run is appended to results/runs.csv; the log is runs/driver.log, which also
gets the thermal state ('pmset -g therm', read only) every 10 minutes.

Usage (from the project folder):
  python3 scripts/run_grid.py                       # the night run; stops at 06:58 UTC
  python3 scripts/run_grid.py --dry-run             # tiny grid into runs/dryrun/
  python3 scripts/run_grid.py --deadline 06:58 | +20m | 2026-11-07T06:58Z
  python3 scripts/run_grid.py --status              # print progress and exit
"""

import argparse
import csv
import datetime as dt
import hashlib
import json
import math
import os
import platform
import re
import shlex
import shutil
import signal
import statistics
import subprocess
import sys
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import adda_model as am  # noqa: E402

UTC = dt.timezone.utc
DONE_STATUSES = {"ok", "noconv", "failed", "timeout", "rejected"}
NICE = 10
POLL_S = 1.0
HID_POLL_S = 5.0
THERM_POLL_S = 600.0
KILL_GRACE_S = 10.0
MAX_TIMEOUT_ATTEMPTS = 3

CSV_COLUMNS = [
    "run_id", "attempt", "status", "kind", "block", "group", "form", "x", "m_re", "m_im", "box",
    "level", "default_grid", "eps",
    "n_dipoles", "n_dipoles_expected", "x_log", "kd", "y", "n_internal", "dpl_vacuum_log",
    "fft_grid", "fft_points", "symmetries", "x0", "pol_log", "int_log", "scat_log",
    "qext", "qabs", "qsca", "g_s11", "csca_int", "qsca_int", "csca_int_err", "qext_mie", "qext_err",
    "eta_igt_so",
    "iterations", "matvecs", "iter_to_1e5", "last_iter", "final_residual", "noconv", "n_warnings",
    "n_igt_fail",
    "wall_s", "active_s", "paused_s", "cpu_s", "cpu_user_s", "cpu_sys_s", "maxrss_mib",
    "adda_mem_mib", "adda_matvec_mem_mib",
    "t_adda_wall", "t_adda_cpu", "t_init", "t_init_interaction", "t_init_dmatrix", "t_fft_setup",
    "t_make_particle", "t_internal_fields", "t_matvec", "t_one_iter", "t_scattered_fields",
    "t_other_sq", "t_file_io", "t_integration",
    "pred_cpu_s", "pred_wall_s", "pred_ram_mib", "pred_n_mv", "timeout_s",
    "user_active", "max_concurrent", "started_utc", "ended_utc", "exit_code", "adda_version",
    "host", "args",
]

TIMING_LINES = [
    ("t_adda_wall", r"Total wall time:\s+(\S+)"),
    ("t_adda_cpu", r"Total time:\s+(\S+)"),
    ("t_init", r"Initialization time:\s+(\S+)"),
    ("t_init_interaction", r"init interaction:\s+(\S+)"),
    ("t_init_dmatrix", r"init Dmatrix:\s+(\S+)"),
    ("t_fft_setup", r"FFT setup:\s+(\S+)"),
    ("t_make_particle", r"make particle:\s+(\S+)"),
    ("t_internal_fields", r"Internal fields:\s+(\S+)"),
    ("t_matvec", r"\n {6}matvec products:\s+(\S+)"),
    ("t_one_iter", r"one iteration:\s+(\S+)"),
    ("t_scattered_fields", r"Scattered fields:\s+(\S+)"),
    ("t_other_sq", r"Other sc\.quantities:\s+(\S+)"),
    ("t_file_io", r"File I/O:\s+(\S+)"),
    ("t_integration", r"Integration:\s+(\S+)"),
]


# ----------------------------------------------------------------------------------------------
# small helpers

def utcnow():
    return dt.datetime.now(UTC)


def iso(t):
    return t.strftime("%Y-%m-%dT%H:%M:%SZ")


def ffloat(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def parse_deadline(text, now):
    """'HH:MM' (next occurrence, UTC), '+90s', '+20m', '+2h', or an ISO time."""
    text = text.strip()
    m = re.fullmatch(r"\+(\d+(?:\.\d+)?)([smh])", text)
    if m:
        mult = {"s": 1, "m": 60, "h": 3600}[m.group(2)]
        return now + dt.timedelta(seconds=float(m.group(1)) * mult)
    m = re.fullmatch(r"(\d{1,2}):(\d{2})", text)
    if m:
        t = now.replace(hour=int(m.group(1)), minute=int(m.group(2)), second=0, microsecond=0)
        if t <= now:
            t += dt.timedelta(days=1)
        return t
    t = dt.datetime.fromisoformat(text.replace("Z", "+00:00"))
    if t.tzinfo is None:
        t = t.replace(tzinfo=UTC)
    return t.astimezone(UTC)


def hid_idle_seconds():
    """Seconds since the last keyboard or mouse event; None if ioreg fails."""
    try:
        out = subprocess.run(["ioreg", "-c", "IOHIDSystem"], capture_output=True, text=True,
                             timeout=10).stdout
        m = re.search(r'"HIDIdleTime"\s*=\s*(\d+)', out)
        return int(m.group(1)) / 1e9 if m else None
    except Exception:
        return None


def proc_lstart(pid):
    """Start time of a process as ps prints it ('' if there is no such process)."""
    try:
        return subprocess.run(["ps", "-p", str(pid), "-o", "lstart="], capture_output=True, text=True,
                              timeout=10).stdout.strip()
    except Exception:
        return ""


def thermal_state():
    """'pmset -g therm' on one line (read only); the M4 MacBook Air has no fan and may throttle."""
    try:
        out = subprocess.run(["pmset", "-g", "therm"], capture_output=True, text=True, timeout=10).stdout
        return "; ".join(s.strip() for s in out.splitlines() if s.strip()) or "(empty)"
    except Exception as e:
        return f"(pmset failed: {e})"


class Logger:
    def __init__(self, path, echo=True):
        self.path = path
        self.echo = echo
        os.makedirs(os.path.dirname(path), exist_ok=True)

    def __call__(self, msg, echo=None):
        line = f"{iso(utcnow())} {msg}"
        with open(self.path, "a") as f:
            f.write(line + "\n")
        if self.echo if echo is None else echo:
            print(line, flush=True)


# ----------------------------------------------------------------------------------------------
# ADDA output parsing

def parse_log(text):
    r = {}

    def grab(key, pat, conv=str, flags=0):
        m = re.search(pat, text, flags)
        if m:
            try:
                r[key] = conv(m.group(1).strip())
            except ValueError:
                pass

    grab("adda_version", r"Generated by ADDA v\.(\S+)")
    grab("n_dipoles", r"Total number of occupied dipoles:\s*(\d+)", int)
    grab("x_log", r"Volume-equivalent size parameter:\s*(\S+)", float)
    grab("dpl_vacuum_log", r"Dipoles/lambda:\s*(\S+)", float)
    grab("dipole_size", r"Dipole size:\s*(\S+)", float)
    grab("symmetries", r"Symmetries:\s*(.*)")
    grab("x0", r"\nx_0 = (.*)")
    grab("pol_log", r"Polarizability relation:\s*(.*)")
    grab("int_log", r"Interaction term prescription:\s*(.*)")
    grab("scat_log", r"Scattering quantities formulae:\s*(.*)")
    grab("adda_mem_mib", r"Total memory usage:\s*(\S+) MB", float)
    grab("adda_matvec_mem_mib", r"Memory usage for MatVec matrices:\s*(\S+) MB", float)
    grab("iterations", r"Total number of iterations:\s*(\d+)", int)
    grab("matvecs", r"Total number of matrix-vector products:\s*(\d+)", int)
    m = re.search(r"The FFT grid is:\s*(\d+)x(\d+)x(\d+)", text)
    if m:
        g = [int(v) for v in m.groups()]
        r["fft_grid"] = "x".join(map(str, g))
        r["fft_points"] = g[0] * g[1] * g[2]
    for key, pat in TIMING_LINES:
        grab(key, pat, float)
    res = [(int(a), float(b)) for a, b in re.findall(r"RE_(\d+) = ([0-9.Ee+-]+)", text)]
    if res:
        # one residual history per solved polarization; the index restarts at 0 for each
        solves = []
        for i, v in res:
            if i == 0 or not solves:
                solves.append([])
            solves[-1].append((i, v))
        r["final_residual"] = res[-1][1]
        r["last_iter"] = sum(sv[-1][0] for sv in solves)
        hits = [next((i for i, v in sv if v < 1e-5), None) for sv in solves]
        r["iter_to_1e5"] = sum(hits) if all(h is not None for h in hits) else ""
    r["noconv"] = int("haven't converged" in text)
    r["n_warnings"] = len(re.findall(r"WARNING", text))
    # One line per D-matrix element whose cubature missed its precision (interaction.c, full IGT)
    r["n_igt_fail"] = len(re.findall(r"Green's tensor integration", text))
    return r


def parse_int_error(outdir):
    """Relative error estimate of ADDA's Csca integration (log_int_Csca-*). With eps=0 in
    alldir_params.dat the outer integration never 'converges' and ADDA prints the error it reached."""
    for name in ("log_int_Csca-Y", "log_int_Csca-X", "log_int_Csca"):
        path = os.path.join(outdir, name)
        if os.path.exists(path):
            m = re.search(r"reached d=(\S+)", open(path, encoding="latin-1").read())
            return ffloat(m.group(1)) if m else None
    return None


def parse_crosssec(path):
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path, encoding="latin-1"):
        if "=" not in line:
            continue
        k, v = (s.strip() for s in line.split("=", 1))
        if v.startswith("("):
            out[k] = [float(t) for t in v.strip("()").split(",")]
        else:
            try:
                out[k] = float(v)
            except ValueError:
                pass
    return out


def g_from_mueller(path):
    """Asymmetry parameter from S11(theta) in the scattering plane (sphere: no phi dependence),
    Simpson's rule on ADDA's uniform theta grid; trapezoid if the number of intervals is odd."""
    if not os.path.exists(path):
        return None
    th, s11 = [], []
    with open(path) as f:
        head = f.readline().split()
        if not head or head[0] != "theta":
            return None
        for line in f:
            p = line.split()
            if len(p) >= 2:
                th.append(math.radians(float(p[0])))
                s11.append(float(p[1]))
    n = len(th) - 1
    if n < 2 or abs(th[-1] - math.pi) > 1e-3:
        return None
    h = math.pi / n
    w = [1.0] * (n + 1)
    if n % 2 == 0:
        w = [1.0 if i in (0, n) else (4.0 if i % 2 else 2.0) for i in range(n + 1)]
        fac = h / 3.0
    else:
        w = [0.5 if i in (0, n) else 1.0 for i in range(n + 1)]
        fac = h
    th = [i * h for i in range(n + 1)]
    num = fac * sum(wi * s * math.cos(t) * math.sin(t) for wi, s, t in zip(w, s11, th))
    den = fac * sum(wi * s * math.sin(t) for wi, s, t in zip(w, s11, th))
    return num / den if den else None


# ----------------------------------------------------------------------------------------------
# online cost model

def form_kind(run):
    args = run["args"]
    i = args.index("-int") if "-int" in args else -1
    kind = args[i + 1] if i >= 0 else "poi"
    if kind == "igt":
        lim = ffloat(args[i + 2]) if i + 2 < len(args) else None
        return "igt_full" if lim is None or lim * lim * 3 >= run["box"] ** 2 else "igt_lim"
    return kind


class Model:
    """Prediction of CPU time, wall time and matrix-vector products, refined by finished runs."""

    def __init__(self, runs_by_id, max_load=None):
        self.runs = runs_by_id
        # The most other runs that can share the machine with a run of this driver (max_parallel - 1).
        # A product takes about twice as long with 7 others as with 1 (shared cores and memory
        # bandwidth), so per-product times are taken from runs measured under no heavier load.
        self.max_load = max_load
        self.fin = {}          # run_id -> measured dict
        self.run_lb = {}       # run_id -> lower bound on the CPU time of that run (it was stopped)
        self.pre_lb = {}       # run_id -> lower bound on the time before the first iteration
        self._cache = {}

    def add(self, run, row):
        if row.get("status") not in ("ok", "noconv", "timeout", "cut"):
            return
        if row.get("status") in ("timeout", "cut"):
            # A stopped run needed at least its CPU time, or its unpaused wall time over the wall
            # factor if that is larger (a busy single-threaded run).
            cpu = ffloat(row.get("cpu_s")) or 0.0
            act = ffloat(row.get("active_s")) or 0.0
            lb = max(cpu, act / self.wall_factor())
            if lb > 0:
                self.run_lb[run["id"]] = max(lb, self.run_lb.get(run["id"], 0.0))
                if ffloat(row.get("matvecs")) is None and ffloat(row.get("last_iter")) is None:
                    # stopped before its first residual: the setup and D-matrix phase alone took that long
                    self.pre_lb[run["id"]] = {"kind": form_kind(run), "box": run["box"], "cpu": lb}
            self._cache = {}
        mv = ffloat(row.get("matvecs"))
        lower = False
        if mv is None:
            last = ffloat(row.get("last_iter"))
            if last is None:
                return
            mv, lower = last, True
        rec = {"x": run["x"], "m": (run["m_re"], run["m_im"]), "form": run["form"].replace("_scatdr", ""),
               "box": run["box"], "y": run["pred"]["y"], "n_mv": mv, "lower": lower,
               "fft": run["pred"]["fft"], "kind": form_kind(run), "eps": run["eps"]}
        f = 1
        for v in rec["fft"]:
            f *= v
        rec["F"] = f
        tm = ffloat(row.get("t_matvec"))
        if tm and mv and mv >= 3 and not lower:
            rec["t_mv"] = tm / mv
        for k in ("t_init_dmatrix", "t_fft_setup", "cpu_s", "active_s", "maxrss_mib"):
            rec[k] = ffloat(row.get(k))
        if rec["t_init_dmatrix"] is not None:
            # the formulation-dependent initialization: interaction setup plus D-matrix
            rec["t_init_dmatrix"] += ffloat(row.get("t_init_interaction")) or 0.0
        rec["pred_ram_raw"] = am.ram_mib(run["box"])
        rec["load"] = ffloat(row.get("max_concurrent"))
        self.fin[run["id"]] = rec
        self._cache = {}

    # -- components
    def t_mv(self, F):
        key = ("tmv", F)
        if key in self._cache:
            return self._cache[key]
        val = self._t_mv(F)
        self._cache[key] = val
        return val

    def _t_mv(self, F):
        meas = [(r["F"], r["t_mv"], r.get("load")) for r in self.fin.values() if r.get("t_mv")]
        if not meas:
            return am.t_matvec(F)
        if self.max_load is not None:
            # light-load measurements within a factor 2 of this FFT size (scaling with F log F from
            # much smaller grids misses their cache advantage), at the heaviest load among them: a run
            # that may share the machine with max_load others is 10-30% slower than one timed alone
            near = [p for p in meas if p[2] is not None and p[2] <= self.max_load
                    and abs(math.log(p[0] / F)) <= math.log(2.0)]
            if near:
                top = max(p[2] for p in near)
                meas = [p for p in near if p[2] == top]
        F0 = min((p[0] for p in meas), key=lambda f: abs(math.log(f / F)))
        t0 = statistics.median([t for f, t, _ in meas if f == F0])
        return t0 * (F * math.log2(F)) / (F0 * math.log2(F0))

    def n_mv(self, run):
        key = ("n", run["id"])
        if key in self._cache:
            return self._cache[key]
        x, m = run["x"], (run["m_re"], run["m_im"])
        form = run["form"].replace("_scatdr", "")
        y = run["pred"]["y"]
        eps_f = am.EPS_FACTOR.get(int(run["eps"]), 1.25)
        same = [r for r in self.fin.values() if r["x"] == x and r["m"] == m and r["form"] == form
                and not r["lower"]]
        est = None
        if same:
            r0 = min(same, key=lambda r: abs(math.log(r["y"] / y)))
            est = r0["n_mv"] * (r0["y"] / y) ** am.BETA_Y * eps_f / am.EPS_FACTOR.get(int(r0["eps"]), 1.25)
        else:
            other = [r for r in self.fin.values() if r["x"] == x and r["m"] == m and not r["lower"]]
            if other:
                r0 = min(other, key=lambda r: abs(math.log(r["y"] / y)))
                base = [r["n_mv"] for r in other if r["box"] == r0["box"]]
                est = statistics.median(base) * self.form_factor(form) * (r0["y"] / y) ** am.BETA_Y
                est *= eps_f / am.EPS_FACTOR.get(int(r0["eps"]), 1.25)
            else:
                prior = am.iterations_prior(x, complex(*m), y, run["eps"])
                est = prior * self.m_factor(m) * self.form_factor(form)
        # A run stopped by a timeout or a cut only gives a lower bound; it can raise the estimate
        # of this (x, m, formulation), never lower it.
        for r0 in self.fin.values():
            if r0["lower"] and r0["x"] == x and r0["m"] == m and r0["form"] == form:
                lb = r0["n_mv"] * (r0["y"] / y) ** am.BETA_Y * eps_f / am.EPS_FACTOR.get(int(r0["eps"]), 1.25)
                est = max(est, 1.5 * lb)
        self._cache[key] = est
        return est

    def form_factor(self, form):
        if form == "LDR":
            return 1.0
        key = ("ff", form)
        if key in self._cache:
            return self._cache[key]
        ldr = {(r["x"], r["m"], r["box"]): r["n_mv"] for r in self.fin.values()
               if r["form"] == "LDR" and not r["lower"]}
        ratios = [r["n_mv"] / ldr[(r["x"], r["m"], r["box"])] for r in self.fin.values()
                  if r["form"] == form and not r["lower"] and (r["x"], r["m"], r["box"]) in ldr
                  and ldr[(r["x"], r["m"], r["box"])] > 0]
        val = statistics.median(ratios) if ratios else 1.0
        self._cache[key] = val
        return val

    def m_factor(self, m):
        key = ("mf", m)
        if key in self._cache:
            return self._cache[key]
        ratios = [r["n_mv"] / am.iterations_prior(r["x"], complex(*r["m"]), r["y"], r["eps"])
                  for r in self.fin.values() if r["m"] == m and not r["lower"]]
        val = statistics.median(ratios) if ratios else 1.0
        self._cache[key] = val
        return val

    def dmatrix(self, run, tmv):
        kind = form_kind(run)
        box = run["box"]
        meas = [r for r in self.fin.values() if r["kind"] == kind and r.get("t_init_dmatrix") is not None
                and r["box"] >= 8]
        if kind == "igt_full":
            cub = [r["t_init_dmatrix"] / r["box"] ** 3 for r in meas if r["box"] >= 12]
            c = statistics.median(cub) if cub else am.C_CUBATURE
            return c * box ** 3 + 2.0 * tmv
        rel = [r["t_init_dmatrix"] / r["t_mv"] for r in meas if r.get("t_mv")]
        if rel:
            return statistics.median(rel) * tmv
        prior_kind = {"igt_lim": "igt"}.get(kind, kind)
        t = am.DMATRIX_MV.get(prior_kind, 2.0) * tmv
        if kind == "igt_lim":
            t += am.C_CUBATURE * 30
        return t

    def setup(self, F, tmv):
        meas = [(r["F"], r["t_fft_setup"], r.get("t_mv")) for r in self.fin.values()
                if r.get("t_fft_setup") is not None and r.get("t_mv")]
        if meas:
            F0, ts, t0 = min(meas, key=lambda p: abs(math.log(p[0] / F)))
            return am.T_FIXED + ts / t0 * tmv
        return am.T_FIXED + am.C_FFT_SETUP * tmv

    def cpu(self, run, n_mv=None):
        key = ("cpu", run["id"], n_mv)
        if key in self._cache:
            return self._cache[key]
        val = self._cpu(run, n_mv)
        self._cache[key] = val
        return val

    def _cpu(self, run, n_mv=None):
        F = 1
        for v in run["pred"]["fft"]:
            F *= v
        tmv = self.t_mv(F)
        n = self.n_mv(run) if n_mv is None else n_mv
        extra = run["args"]
        pre = (self.setup(F, tmv) + self.dmatrix(run, tmv)) * self.calib_factor()
        t = max(pre, self.pre_floor(run)) + n * tmv * self.calib_factor()
        scat = am.C_SCAT * run["pred"]["n_dipoles"] * 2 * (am_ntheta(extra) + 1)
        if "-Csca" in extra:
            scat += am.C_SCAT * run["pred"]["n_dipoles"] * 2080
        return max(t + scat * self.calib_factor(), 1.5 * self.run_lb.get(run["id"], 0.0))

    def pre_floor(self, run):
        """Lower bound on the CPU time before the first iteration, from runs of the same interaction
        kind stopped before writing a residual: 1.5 times their time, scaled with box^3 (the number of
        D-matrix elements to integrate for full IGT; about the FFT work for the others)."""
        kind = form_kind(run)
        done = [(r["box"], r["cpu_s"]) for r in self.fin.values()
                if r["kind"] == kind and not r["lower"] and r.get("cpu_s") is not None]
        # a bound contradicted by a finished run of the same kind on a grid as large or larger (it
        # took less time in all) came from an anomalous run and is not used
        lbs = [lb["cpu"] * (run["box"] / lb["box"]) ** 3 for lb in self.pre_lb.values()
               if lb["kind"] == kind and not any(b >= lb["box"] and c < lb["cpu"] for b, c in done)]
        return 1.5 * max(lbs) if lbs else 0.0

    def calib_factor(self):
        key = ("cf",)
        if key in self._cache:
            return self._cache[key]
        ratios = []
        for rid, r in self.fin.items():
            if r["lower"] or not r.get("cpu_s") or r["cpu_s"] < 1.0:
                continue
            run = self.runs.get(rid)
            if not run:
                continue
            F = r["F"]
            # the run's own per-product time, so that this factor corrects the rest of the model and
            # not the load the run happened to share the machine with (t_mv handles that)
            tmv = r.get("t_mv") or self.t_mv(F)
            model = (self.setup(F, tmv) + self.dmatrix(run, tmv) + r["n_mv"] * tmv
                     + am.C_SCAT * run["pred"]["n_dipoles"] * 2 * (am_ntheta(run["args"]) + 1))
            if model > 0:
                ratios.append(r["cpu_s"] / model)
        val = min(max(statistics.median(ratios), 0.5), 3.0) if ratios else 1.0
        self._cache[key] = val
        return val

    def wall_factor(self):
        key = ("wf",)
        if key in self._cache:
            return self._cache[key]
        self._cache[key] = self._wall_factor()
        return self._cache[key]

    def _wall_factor(self):
        ratios = [r["active_s"] / r["cpu_s"] for r in self.fin.values()
                  if r.get("cpu_s") and r.get("active_s") and r["cpu_s"] >= 2.0 and not r["lower"]]
        if not ratios:
            return 1.15
        return min(max(statistics.median(ratios), 1.0), 3.0)

    def ram(self, run):
        key = ("ramf",)
        if key not in self._cache:
            over = [r["maxrss_mib"] / (r["pred_ram_raw"] * 1.2 + 30.0) for r in self.fin.values()
                    if r.get("maxrss_mib") and r["box"] >= 24]
            self._cache[key] = max(1.0, max(over) * 1.05) if over else 1.0
        pred = run["pred"]["ram_mib"] * self._cache[key]
        # ADDA's memory follows the box: the formulations measured on one box peaked within about 10%
        # of each other, while the a-priori formula is about 30% high on the largest boxes. A measured
        # peak on the same box, plus 15%, is the tighter bound; it never raises the prediction.
        same = [r["maxrss_mib"] for r in self.fin.values() if r.get("maxrss_mib") and r["box"] == run["box"]]
        if same:
            return min(pred, 1.15 * max(same))
        return pred


def am_ntheta(args):
    if "-ntheta" in args:
        return int(args[args.index("-ntheta") + 1])
    return 180


# ----------------------------------------------------------------------------------------------
# the driver

class Driver:
    def __init__(self, a):
        self.a = a
        self.log = Logger(a.log)
        with open(a.grid) as f:
            self.grid = json.load(f)
        self.runs = {r["id"]: r for r in self.grid["runs"]}
        self.order = [r["id"] for r in self.grid["runs"]]
        self.pos = {rid: i for i, rid in enumerate(self.order)}
        self.mie = self.grid.get("mie", {})
        self.ram_cap = a.ram_cap_mib or self.grid["meta"]["ram_cap_mib"]
        self.model = Model(self.runs, max_load=max(a.max_parallel - 1, 0))
        self.skip_re = re.compile(a.skip) if getattr(a, "skip", None) else None
        if self.skip_re:
            gate_runs = [rid for rid in self.order if self.runs[rid]["block"] < 2 and self.skip_re.search(rid)]
            if gate_runs:
                # the validation gate needs every run of blocks 0 and 1
                raise SystemExit(f"--skip {a.skip!r} matches validation or calibration runs "
                                 f"({', '.join(gate_runs[:3])}{', ...' if len(gate_runs) > 3 else ''}); not starting")
        self.rows = {}           # run_id -> latest CSV row
        self.attempts = {}
        self.running = {}        # run_id -> state dict
        self.deferred = set()        # skipped tonight: predicted RAM above the cap
        self.late = set()            # skipped for now: predicted to end after the start limit
        self.late_logged = set()
        self.rejected_forms = set()
        self.user_active = False
        self.last_hid = 0.0
        self.stop_reason = None
        self.session_cpu = 0.0
        self.gate = None
        self.adda_cmd = self._adda_cmd(a.adda)
        self._load_csv()

    # -- setup
    def _adda_cmd(self, text):
        parts = shlex.split(text)
        out = []
        for p in parts:
            cand = p if os.path.isabs(p) else os.path.join(ROOT, p)
            out.append(os.path.abspath(cand) if os.path.exists(cand) else p)
        return out

    def _load_csv(self):
        if not os.path.exists(self.a.csv):
            return
        with open(self.a.csv, newline="") as f:
            for row in csv.DictReader(f):
                rid = row["run_id"]
                self.rows[rid] = row
                self.attempts[rid] = max(self.attempts.get(rid, 0), int(row.get("attempt") or 1))
        for rid, row in self.rows.items():
            if rid in self.runs:
                self.model.add(self.runs[rid], row)

    def is_done(self, rid):
        row = self.rows.get(rid)
        if not row:
            return False
        st = row["status"]
        if st == "failed" and self.a.retry_failed:
            return False
        if st == "timeout":
            if self.a.retry_timeout:
                return False
            # The timeout taught the model a lower bound; once the refined prediction asks for a
            # longer limit than the one that stopped the run, the run is worth another attempt. It
            # is then sorted by its new, larger cost, so cheaper runs still go first. Validation and
            # calibration runs are small and fixed: a timeout there is a fault for the gate to see,
            # and a long retry would hold the gate or, for the serial block, the whole machine.
            old = ffloat(row.get("timeout_s"))
            r = self.runs.get(rid)
            if (old and r is not None and r["block"] >= 2 and self.attempts.get(rid, 1) < MAX_TIMEOUT_ATTEMPTS
                    and self.timeout_for(self.model.cpu(r) * self.model.wall_factor()) > old):
                return False
        return st in DONE_STATUSES

    def timeout_for(self, wall):
        return max(self.a.timeout_factor * wall, self.a.timeout_floor)

    def skipped(self, rid):
        return bool(self.skip_re and self.skip_re.search(rid))

    def pending(self):
        return [rid for rid in self.order if not self.is_done(rid) and rid not in self.running
                and rid not in self.deferred and rid not in self.late and not self.skipped(rid)]

    # -- preflight
    def preflight(self):
        env = os.path.join(self.a.runs_dir, "driver_env.txt")
        os.makedirs(self.a.runs_dir, exist_ok=True)
        lines = [f"utc: {iso(utcnow())}", f"python: {platform.python_version()}",
                 f"platform: {platform.platform()}", f"adda command: {shlex.join(self.adda_cmd)}",
                 f"grid: {self.a.grid} sha256 {hashlib.sha256(open(self.a.grid, 'rb').read()).hexdigest()}"]
        for cmd in (["sw_vers"], ["sysctl", "-n", "machdep.cpu.brand_string"],
                    ["sysctl", "-n", "hw.perflevel0.logicalcpu", "hw.perflevel1.logicalcpu", "hw.memsize"]):
            try:
                lines.append(f"{' '.join(cmd)}: " + subprocess.run(cmd, capture_output=True, text=True,
                                                                     timeout=10).stdout.strip().replace("\n", "; "))
            except Exception as e:
                lines.append(f"{' '.join(cmd)}: {e}")
        binary = next((p for p in self.adda_cmd if os.path.isfile(p) and os.access(p, os.X_OK)), None)
        if binary:
            lines.append(f"adda binary sha256: {hashlib.sha256(open(binary, 'rb').read()).hexdigest()}")
        try:
            v = subprocess.run(self.adda_cmd + ["-V"], capture_output=True, text=True, timeout=60)
            ver = (v.stdout + v.stderr).strip()
        except Exception as e:
            self.log(f"PREFLIGHT FAILED: cannot run ADDA ({e}); build it with scripts/build_adda.sh first")
            return False
        lines.append("adda -V:\n" + ver)
        with open(env, "w") as f:
            f.write("\n".join(lines) + "\n")
        self.log(f"preflight: adda -V -> {ver.splitlines()[0] if ver else '(empty)'}")
        # Each distinct formulation must be accepted by this build (a -prognosis call parses all options).
        pdir = os.path.join(self.a.runs_dir, "_prognosis")
        os.makedirs(pdir, exist_ok=True)
        seen = {}
        for rid in self.order:
            r = self.runs[rid]
            key = r["form"] + ("|" + " ".join(a for a in r["args"] if a in ("-Csca", "-scat_matr")))
            seen.setdefault(key, r)
        for key, r in seen.items():
            for src in r.get("copy_inputs", []):
                # e.g. alldir_params.dat for -Csca, read from the working directory
                shutil.copy(os.path.join(ROOT, src), pdir)
            args = self._set_opt(self._set_opt(self._with(r["args"], "-grid", "8"), "-eq_rad", ["1"]),
                                 "-m", ["1.5", "0"])
            args += ["-prognosis", "-dir", f"check_{len(os.listdir(pdir))}"]
            res = subprocess.run(["nice", "-n", str(NICE)] + self.adda_cmd + args, cwd=pdir,
                                 capture_output=True, text=True, timeout=120)
            if res.returncode != 0:
                self.rejected_forms.add(r["form"])
                self.log(f"PREFLIGHT: formulation {r['form']} REJECTED by this build: "
                         f"{(res.stdout + res.stderr).strip().splitlines()[-1:]} ; its runs are skipped")
            else:
                self.log(f"preflight: formulation {key} accepted")
        # RAM from ADDA's own -prognosis, once per box size.
        cache_path = os.path.join(pdir, "ram_cache.json")
        cache = json.load(open(cache_path)) if os.path.exists(cache_path) else {}
        boxes = sorted({self.runs[rid]["box"] for rid in self.pending()})
        t0 = time.time()
        for b in boxes:
            if str(b) in cache:
                continue
            r = next(self.runs[rid] for rid in self.order if self.runs[rid]["box"] == b)
            args = self._with(self._with_form(r["args"], ["-pol", "ldr", "-int", "poi", "-scat", "dr"]),
                              "-grid", str(b))
            args += ["-prognosis", "-dir", f"ram_g{b}"]
            res = subprocess.run(["nice", "-n", str(NICE)] + self.adda_cmd + args, cwd=pdir,
                                 capture_output=True, text=True, timeout=300)
            m = re.search(r"Total memory usage:\s*(\S+) MB", res.stdout)
            n = re.search(r"Total number of occupied dipoles:\s*(\d+)", res.stdout)
            if res.returncode == 0 and m:
                cache[str(b)] = {"total_mib": float(m.group(1)), "n_dipoles": int(n.group(1)) if n else None}
            with open(cache_path, "w") as f:
                json.dump(cache, f)
        worst = 0.0
        for rid in self.order:
            r = self.runs[rid]
            c = cache.get(str(r["box"]))
            if c:
                est = am.ram_mib(r["box"])
                worst = max(worst, abs(c["total_mib"] - est) / max(est, 1e-9))
                r["pred"]["ram_mib"] = round(c["total_mib"] * 1.2 + 30.0, 1)
                if c.get("n_dipoles") and c["n_dipoles"] != r["pred"]["n_dipoles"]:
                    self.log(f"WARNING: -prognosis gives {c['n_dipoles']} dipoles for box {r['box']}, "
                             f"the replica {r['pred']['n_dipoles']}")
        self.log(f"preflight: -prognosis RAM for {len(cache)} box sizes ({time.time() - t0:.1f} s); "
                 f"largest relative difference from the replica {worst:.2%}")
        return True

    @staticmethod
    def _set_opt(args, opt, values):
        """Replace option opt and its values (all tokens up to the next option) by values."""
        out = []
        i = 0
        found = False
        while i < len(args):
            if args[i] == opt:
                found = True
                out += [opt] + list(values)
                i += 1
                while i < len(args) and not re.match(r"-[A-Za-z]", args[i]):
                    i += 1
                continue
            out.append(args[i])
            i += 1
        if not found:
            out += [opt] + list(values)
        return out

    @classmethod
    def _with(cls, args, opt, val):
        return cls._set_opt(args, opt, [val])

    @classmethod
    def _with_form(cls, args, form_args):
        out = list(args)
        i = 0
        fa = list(form_args)
        while i < len(fa):
            j = i + 1
            while j < len(fa) and not re.match(r"-[A-Za-z]", fa[j]):
                j += 1
            out = cls._set_opt(out, fa[i], fa[i + 1:j])
            i = j
        return out

    # -- scheduling
    def blocks_open(self):
        """The lowest block that still has work; blocks 2 and 3 run together."""
        for b in (0, 1):
            if any(self.runs[rid]["block"] == b and not self.is_done(rid) and rid not in self.deferred
                   and rid not in self.late and self.runs[rid]["form"] not in self.rejected_forms
                   for rid in self.order):
                return b
        return 2

    def ordered_candidates(self):
        blk = self.blocks_open()
        pend = [rid for rid in self.pending() if self.runs[rid]["form"] not in self.rejected_forms]
        if blk == 0:
            c = [rid for rid in pend if self.runs[rid]["block"] == 0]
            return sorted(c, key=lambda rid: self.model.cpu(self.runs[rid]))
        if blk == 1:
            return [rid for rid in pend if self.runs[rid]["block"] == 1]
        c = [rid for rid in pend if self.runs[rid]["block"] >= 2]
        gcost = {}
        for rid in c:
            r = self.runs[rid]
            w = 2.0 if r["block"] == 3 else 1.0
            gcost[r["group"]] = gcost.get(r["group"], 0.0) + w * self.model.cpu(r)
        return sorted(c, key=lambda rid: (gcost[self.runs[rid]["group"]], self.runs[rid]["group"],
                                          self.pos[rid]))

    def allowed_slots(self):
        return self.a.user_parallel if self.user_active else self.a.max_parallel

    def try_start(self, now):
        if self.stop_reason:
            return
        if sum(1 for s in self.running.values() if not s["paused"]) >= self.allowed_slots():
            return
        cands = self.ordered_candidates()
        if not cands:
            return
        serial_running = any(s["run"]["serial"] for s in self.running.values())
        if serial_running:
            return
        for rid in cands:
            unpaused = sum(1 for s in self.running.values() if not s["paused"])
            if unpaused >= self.allowed_slots():
                return
            r = self.runs[rid]
            if r["serial"] and self.running:
                return
            ram_used = sum(s["ram"] for s in self.running.values())
            ram = self.model.ram(r)
            if ram > self.ram_cap:
                self.deferred.add(rid)
                self.log(f"defer {rid}: predicted RAM {ram:.0f} MiB above the cap")
                continue
            if ram_used + ram > self.ram_cap:
                continue
            cpu = self.model.cpu(r)
            wall = cpu * self.model.wall_factor()
            latest_end = self.deadline - dt.timedelta(seconds=self.margin)
            if now + dt.timedelta(seconds=wall) > latest_end:
                self.late.add(rid)
                if rid not in self.late_logged:
                    self.late_logged.add(rid)
                    self.log(f"hold {rid}: predicted {wall:.0f} s would end after {iso(latest_end)}")
                continue
            self.start(r, cpu, wall, ram, now)
            if r["serial"]:
                return

    def start(self, r, cpu, wall, ram, now):
        rid = r["id"]
        d = os.path.join(self.a.runs_dir, rid)
        attempt = self.attempts.get(rid, 0) + 1
        if os.path.exists(d):
            keep = os.path.join(self.a.runs_dir, "_attempts", f"{rid}.{attempt - 1}.{int(time.time())}")
            os.makedirs(os.path.dirname(keep), exist_ok=True)
            shutil.move(d, keep)
        os.makedirs(d)
        for src in r.get("copy_inputs", []):
            shutil.copy(os.path.join(ROOT, src), d)
        args = list(r["args"]) + ["-dir", "out"]
        cmd = ["nice", "-n", str(NICE)] + self.adda_cmd + args
        rel_bin = " ".join(shlex.quote(os.path.relpath(p, d) if os.path.isabs(p) else p) for p in self.adda_cmd)
        rel_root = " ".join(shlex.quote(os.path.relpath(p, ROOT) if os.path.isabs(p) else p) for p in self.adda_cmd)
        with open(os.path.join(d, "cmd.txt"), "w") as f:
            f.write(f"# run {rid}, attempt {attempt}, started {iso(now)} by scripts/run_grid.py\n")
            f.write(f"# executed in {os.path.relpath(d, ROOT)}/ (ADDA writes into its subfolder 'out'):\n")
            f.write(f"cd {shlex.quote(os.path.relpath(d, ROOT))} && nice -n {NICE} {rel_bin} {shlex.join(args)}\n")
            f.write("# the same run started from the project folder:\n")
            f.write(f"{rel_root} {shlex.join(r['args'] + ['-dir', os.path.relpath(os.path.join(d, 'out'), ROOT)])}\n")
        timeout = self.timeout_for(wall)
        out = open(os.path.join(d, "stdout.txt"), "w")
        err = open(os.path.join(d, "stderr.txt"), "w")
        p = subprocess.Popen(cmd, cwd=d, stdout=out, stderr=err, stdin=subprocess.DEVNULL)
        # pid plus start time identify this child even after the pid is reused (see reap_orphans)
        with open(os.path.join(d, "pid"), "w") as f:
            json.dump({"pid": p.pid, "lstart": proc_lstart(p.pid), "run_id": rid, "attempt": attempt}, f)
        exit_info = {}

        def wait_child(pid=p.pid, box=exit_info):
            # blocking wait4 records the exact exit time and the child's resource usage
            _, status, ru = os.wait4(pid, 0)
            box.update({"t": time.time(), "status": status, "ru": ru})

        threading.Thread(target=wait_child, daemon=True).start()
        self.attempts[rid] = attempt
        self.running[rid] = {"run": r, "proc": p, "pid": p.pid, "t0": time.time(), "start": now,
                             "paused": False, "paused_s": 0.0, "pause_t": None, "cpu": cpu,
                             "wall": wall, "ram": ram, "timeout": timeout, "attempt": attempt,
                             "files": (out, err), "user_active": self.user_active,
                             "max_conc": len(self.running), "killed": None, "dir": d,
                             "exit": exit_info}
        for s in self.running.values():
            s["max_conc"] = max(s["max_conc"], len(self.running) - 1)
        self.log(f"start {rid} (attempt {attempt}) pid {p.pid}: predicted {cpu:.1f} cpu-s, "
                 f"{wall:.1f} s wall, {ram:.0f} MiB; timeout {timeout:.0f} s; "
                 f"{len(self.running)} running")

    # -- monitoring
    def pause_resume(self):
        allowed = self.allowed_slots()
        live = sorted([s for s in self.running.values() if not s["paused"]], key=lambda s: s["t0"])
        paused = sorted([s for s in self.running.values() if s["paused"]], key=lambda s: s["t0"])
        while len(live) > allowed:
            s = live.pop()
            self._signal(s, signal.SIGSTOP)
            s["paused"], s["pause_t"] = True, time.time()
            self.log(f"pause {s['run']['id']} (Mac in use: at most {allowed} running)")
        while paused and len(live) < allowed:
            s = paused.pop(0)
            self._signal(s, signal.SIGCONT)
            s["paused"] = False
            s["paused_s"] += time.time() - s["pause_t"]
            s["pause_t"] = None
            live.append(s)
            self.log(f"resume {s['run']['id']}")

    def _signal(self, s, sig):
        if "t" in s["exit"]:
            return
        try:
            os.kill(s["pid"], sig)  # 'nice' execs ADDA, so this pid is ADDA itself
        except ProcessLookupError:
            pass

    def active_seconds(self, s, t=None):
        t = t or time.time()
        paused = s["paused_s"] + ((t - s["pause_t"]) if s["paused"] else 0.0)
        return t - s["t0"] - paused, paused

    def kill(self, s, why):
        if s["killed"] or "t" in s["exit"]:
            return
        s["killed"] = why
        if s["paused"]:
            self._signal(s, signal.SIGCONT)
        self._signal(s, signal.SIGTERM)
        s["kill_t"] = time.time()

    def reap(self):
        for rid, s in list(self.running.items()):
            ex = s["exit"]
            if "t" not in ex:
                if s["killed"] and time.time() - s.get("kill_t", 0) > KILL_GRACE_S:
                    self._signal(s, signal.SIGKILL)
                continue
            s["proc"].returncode = os.waitstatus_to_exitcode(ex["status"])
            self.finish(rid, s, s["proc"].returncode, ex["ru"], ex["t"])

    def abort(self, why):
        """Stop every child (SIGCONT, SIGTERM, then SIGKILL after KILL_GRACE_S) and record what can be
        recorded. Called when the driver itself fails, so that no ADDA run outlives it."""
        if not self.running:
            return
        for s in self.running.values():
            self.kill(s, "cut")
        for grace in (KILL_GRACE_S, 5.0):
            t0 = time.time()
            while any("t" not in s["exit"] for s in self.running.values()) and time.time() - t0 < grace:
                time.sleep(0.2)
            for s in self.running.values():
                self._signal(s, signal.SIGKILL)
        try:
            self.log(f"driver error ({why}): stopped {len(self.running)} runs")
        except Exception:
            pass
        for rid, s in list(self.running.items()):
            if "t" in s["exit"]:
                try:
                    s["proc"].returncode = os.waitstatus_to_exitcode(s["exit"]["status"])
                    self.finish(rid, s, s["proc"].returncode, s["exit"]["ru"], s["exit"]["t"])
                except Exception:
                    pass

    def reap_orphans(self):
        """Stop runs left alive by a driver that died without cleaning up (SIGKILL, power loss): every
        runs/<id>/pid whose process still has the recorded start time (a reused pid has another one).
        Such a run has no CSV row, so it is started again later; without this step it would run twice
        and the caps on runs and RAM would no longer hold. Returns False if one cannot be stopped."""
        try:
            names = sorted(os.listdir(self.a.runs_dir))
        except OSError:
            return True
        ok = True
        for name in names:
            path = os.path.join(self.a.runs_dir, name, "pid")
            if name.startswith("_") or not os.path.isfile(path):
                continue
            try:
                info = json.load(open(path))
                pid, lstart = int(info["pid"]), info.get("lstart") or ""
            except (OSError, ValueError, KeyError, TypeError):
                continue
            if lstart and proc_lstart(pid) == lstart:
                self.log(f"orphan {name} (pid {pid}, started {lstart}) left by an earlier driver: stopping it")
                for sig in (signal.SIGCONT, signal.SIGTERM, None, signal.SIGKILL, None):
                    if sig is None:
                        t0 = time.time()
                        while proc_lstart(pid) == lstart and time.time() - t0 < KILL_GRACE_S:
                            time.sleep(0.5)
                        continue
                    if proc_lstart(pid) != lstart:
                        break
                    try:
                        os.kill(pid, sig)
                    except ProcessLookupError:
                        break
                if proc_lstart(pid) == lstart:
                    self.log(f"ERROR: orphan {name} (pid {pid}) is still alive; not starting anything")
                    ok = False
                    continue
            os.remove(path)
        return ok

    def finish(self, rid, s, code, ru, t_end):
        for f in s["files"]:
            f.close()
        if s["paused"]:
            s["paused_s"] += t_end - s["pause_t"]
            s["paused"] = False
        active, paused = self.active_seconds(s, t_end)
        r = s["run"]
        outdir = os.path.join(s["dir"], "out")
        logp = os.path.join(outdir, "log")
        info, cs, g, int_err = {}, {}, None, None
        try:
            if os.path.exists(logp):
                info = parse_log(open(logp, encoding="latin-1").read())
            for name in ("CrossSec-Y", "CrossSec-X", "CrossSec"):
                cs = parse_crosssec(os.path.join(outdir, name))
                if cs:
                    break
            g = g_from_mueller(os.path.join(outdir, "mueller"))
            int_err = parse_int_error(outdir)
        except Exception as e:
            # one unreadable output must not stop the night: the run is recorded as failed
            self.log(f"WARNING: cannot parse the output of {rid} ({e!r}); recorded as failed")
            info, cs, g, int_err = {}, {}, None, None
        stopped = code in (-signal.SIGINT, -signal.SIGTERM, -signal.SIGHUP, -signal.SIGKILL)
        if s["killed"] and t_end >= s["kill_t"]:
            status = s["killed"]
        elif stopped:
            status = "cut"  # stopped from outside the driver: run it again next time
        elif code != 0 or "Qext" not in cs:
            status = "failed"
        elif info.get("noconv"):
            status = "noconv"
        else:
            status = "ok"
        mie = self.mie.get(r["mie_key"], {})
        qext = cs.get("Qext")
        qabs = cs.get("Qabs")
        row = {c: "" for c in CSV_COLUMNS}
        row.update({k: v for k, v in info.items() if k in row})
        pr = r["pred"]
        row.update({
            "run_id": rid, "attempt": s["attempt"], "status": status, "kind": r["kind"],
            "block": r["block"], "group": r["group"], "form": r["form"], "x": r["x"],
            "m_re": r["m_re"], "m_im": r["m_im"], "box": r["box"],
            "level": "" if r.get("level") is None else r["level"],
            "default_grid": int(bool(r.get("default_grid"))), "eps": r["eps"],
            "n_dipoles_expected": pr["n_dipoles"], "kd": f"{pr['kd']:.10g}", "y": f"{pr['y']:.6g}",
            "n_internal": f"{pr['n_internal']:.6g}", "eta_igt_so": f"{pr['eta_igt_so']:.12g}",
            "qext": "" if qext is None else repr(qext), "qabs": "" if qabs is None else repr(qabs),
            "qsca": "" if qext is None or qabs is None else repr(qext - qabs),
            "g_s11": "" if g is None else f"{g:.10g}",
            "csca_int": cs.get("Csca", ""), "qsca_int": cs.get("Qsca", ""),
            "csca_int_err": "" if int_err is None else f"{int_err:.6g}",
            "qext_mie": mie.get("qext", ""),
            "qext_err": f"{qext / mie['qext'] - 1:.6e}" if qext is not None and mie.get("qext") else "",
            "wall_s": f"{t_end - s['t0']:.3f}", "active_s": f"{active:.3f}", "paused_s": f"{paused:.3f}",
            "pred_cpu_s": f"{s['cpu']:.3f}", "pred_wall_s": f"{s['wall']:.3f}",
            "pred_ram_mib": f"{s['ram']:.1f}", "pred_n_mv": f"{self.model.n_mv(r):.1f}",
            "timeout_s": f"{s['timeout']:.1f}", "user_active": int(s["user_active"]),
            "max_concurrent": s["max_conc"], "started_utc": iso(s["start"]), "ended_utc": iso(utcnow()),
            "exit_code": code, "host": platform.node(), "args": shlex.join(r["args"]),
        })
        if ru is not None:
            cpu = ru.ru_utime + ru.ru_stime
            self.session_cpu += cpu
            row.update({"cpu_s": f"{cpu:.3f}", "cpu_user_s": f"{ru.ru_utime:.3f}",
                        "cpu_sys_s": f"{ru.ru_stime:.3f}",
                        "maxrss_mib": f"{ru.ru_maxrss / am.MIB:.1f}"})  # macOS: bytes
        if info.get("iter_to_1e5") is not None:
            row["iter_to_1e5"] = info["iter_to_1e5"]
        if info.get("last_iter") is not None:
            row["last_iter"] = info["last_iter"]
        if status in ("timeout", "cut") and info.get("last_iter") is not None:
            row["matvecs"] = ""
        self.append_row(row)
        self.rows[rid] = row
        self.model.add(r, row)
        del self.running[rid]
        try:
            os.remove(os.path.join(s["dir"], "pid"))
        except OSError:
            pass
        self.late.clear()  # predictions changed: held runs are considered again
        tail = ""
        if row["qext_err"]:
            tail = f", Qext err vs Mie {float(row['qext_err']):+.3e}"
        self.log(f"end {rid}: {status} (exit {code}), {row['matvecs'] or '?'} matvecs, "
                 f"cpu {row['cpu_s'] or '?'} s (predicted {s['cpu']:.1f}), wall {t_end - s['t0']:.1f} s, "
                 f"rss {row['maxrss_mib'] or '?'} MiB{tail}")
        with open(os.path.join(s["dir"], "run.json"), "w") as f:
            json.dump({"run": r, "row": row}, f, indent=1)

    def append_row(self, row):
        new = not os.path.exists(self.a.csv)
        os.makedirs(os.path.dirname(self.a.csv), exist_ok=True)
        with open(self.a.csv, "a", newline="") as f:
            w = csv.writer(f)
            if new:
                w.writerow(CSV_COLUMNS)
            w.writerow([row.get(c, "") for c in CSV_COLUMNS])
            f.flush()
            os.fsync(f.fileno())

    # -- validation gate
    def evaluate_gate(self):
        val = [rid for rid in self.order if self.runs[rid]["block"] == 0]
        res = {"hard": [], "soft": [], "checks": []}
        repro_graded, repro_missed = 0, 0
        for rid in val:
            r = self.runs[rid]
            row = self.rows.get(rid)
            exp = r.get("expect", {})
            if r["form"] in self.rejected_forms:
                # the design skips (and logs) formulations this build refuses; that is not a pipeline error
                res["soft"].append(f"{rid}: formulation {r['form']} refused by this build, not run")
                continue
            if not row or row["status"] != "ok":
                res["hard"].append(f"{rid}: status {row['status'] if row else 'missing'}")
                continue
            n = int(row["n_dipoles"] or 0)
            if n != r["pred"]["n_dipoles"] or (exp.get("n_dipoles") and n != exp["n_dipoles"]):
                res["hard"].append(f"{rid}: {n} dipoles, expected {exp.get('n_dipoles', r['pred']['n_dipoles'])}")
            xl = ffloat(row["x_log"])
            if xl is None or abs(xl - r["x"]) > 1e-6 * r["x"]:
                res["hard"].append(f"{rid}: log size parameter {row['x_log']} differs from {r['x']}")
            err = ffloat(row["qext_err"])
            if exp.get("check") == "repro":
                pub = exp["published_err"]
                line = (f"{rid}: Qext error {'missing' if err is None else format(err, '+.3e')}, "
                        f"published {pub:+.1e}")
                res["checks"].append(line)
                if exp.get("graded"):
                    repro_graded += 1
                if err is None or abs(err) > 1e-2:
                    res["hard"].append(line + " (gross mismatch)")
                    repro_missed += int(bool(exp.get("graded")))
                elif exp.get("graded") and (err * pub <= 0 or abs(abs(err) - abs(pub)) > 0.1 * abs(pub)):
                    res["soft"].append(line + " (outside 10% or wrong sign)")
                    repro_missed += 1
                q = self.mie.get(r["mie_key"], {}).get("qext")
                if q is not None and round(q, 3) != exp["published_qext"]:
                    res["hard"].append(f"{rid}: Mie Qext {q:.6f} does not round to {exp['published_qext']}")
        # A reproduction miss does not stop the night (the raw runs stay valid ADDA runs), but nothing
        # from the night is posted while it fails; analyze.py puts it on the first line of summary.md.
        if repro_graded:
            res["reproduction"] = ("pass" if not repro_missed else
                                   f"FAIL ({repro_missed} of {repro_graded} graded points outside 10% or wrong sign)")
        else:
            res["reproduction"] = "not graded (no graded reproduction point in this grid)"
        # Mie end to end: x = 1, LDR, every grid; the error must shrink to under 5% at the finest.
        e2e, s11e = {}, {}
        for rid in val:
            r = self.runs[rid]
            row = self.rows.get(rid, {})
            if r.get("expect", {}).get("check") != "e2e" or row.get("status") != "ok":
                continue
            if row.get("qext_err"):
                e2e.setdefault(r["mie_key"], []).append((r["box"], float(row["qext_err"])))
            l2 = self._s11_l2(rid, r["mie_key"])
            if l2 is None:
                res["soft"].append(f"{rid}: S11 not compared with Mie (no mueller file, or another angle grid)")
            else:
                s11e.setdefault(r["mie_key"], []).append((r["box"], l2))
        for key, pts in e2e.items():
            pts.sort()
            line = f"e2e {key}: " + ", ".join(f"g{b} {e:+.2e}" for b, e in pts)
            res["checks"].append(line)
            if abs(pts[-1][1]) > 5e-2:
                res["hard"].append(line + " (finest grid off by more than 5%)")
            elif abs(pts[-1][1]) >= abs(pts[0][1]):
                res["soft"].append(line + " (finest grid not better than the coarsest)")
        # S11 against Mie and the amplitude convention are soft: a problem there concerns the analysis
        # of the stored output (angle grid, normalization, convention), which the morning can redo.
        for key, pts in s11e.items():
            pts.sort()
            line = f"e2e S11 L2 {key}: " + ", ".join(f"g{b} {e:.2e}" for b, e in pts)
            res["checks"].append(line)
            if pts[-1][1] > 0.1:
                res["soft"].append(line + " (finest grid S11 L2 error above 10%)")
            elif pts[-1][1] >= pts[0][1]:
                res["soft"].append(line + " (finest grid not better than the coarsest)")
        for rid in val:
            r = self.runs[rid]
            if r.get("expect", {}).get("check") != "convention" or self.rows.get(rid, {}).get("status") != "ok":
                continue
            err = self._s1_err(rid, r["mie_key"])
            if err is None:
                res["soft"].append(f"convention {rid}: no amplitude matrix (or no Mie S1) to compare")
                continue
            line = f"convention {rid}: max|S1 - S1_Mie| / max|S1_Mie| = {err:.2e}"
            res["checks"].append(line)
            if err >= 0.1:
                res["soft"].append(line + " (10% or more: check the amplitude convention, docs/mie-reference.md)")
        # -scat dr derived from -scat igt_so.
        for rid in val:
            r = self.runs[rid]
            if r.get("expect", {}).get("check") != "scatdr":
                continue
            a, b = self.rows.get(rid), self.rows.get(r["expect"]["pair"])
            if not a or not b or not a["qext"] or not b["qext"]:
                continue
            eta = r["pred"]["eta_igt_so"]
            d_ext = abs(float(b["qext"]) / (float(a["qext"]) * eta) - 1)
            d_abs = abs(float(b["qabs"]) - float(a["qabs"])) / abs(float(a["qext"]))
            ma = self._s11(rid)
            mb = self._s11(r["expect"]["pair"])
            d_s11 = max(abs(v2 / (v1 * eta * eta) - 1) for v1, v2 in zip(ma, mb)) if ma and mb else float("nan")
            line = (f"scat dr vs igt_so {rid}: Qext ratio off by {d_ext:.1e}, Qabs by {d_abs:.1e}, "
                    f"S11 ratio off by {d_s11:.1e} (eta = {eta:.8f})")
            res["checks"].append(line)
            if not (d_ext < 1e-8 and d_abs < 1e-8 and d_s11 < 1e-8):
                res["soft"].append(line + ": derived -scat dr values are NOT exact; analyze.py must not derive them")
        res["status"] = "fail" if res["hard"] else ("pass_with_warnings" if res["soft"] else "pass")
        with open(os.path.join(self.a.runs_dir, "validation_gate.json"), "w") as f:
            json.dump(res, f, indent=1)
        for line in res["checks"]:
            self.log("gate check: " + line)
        for line in res["soft"]:
            self.log("GATE WARNING: " + line)
        for line in res["hard"]:
            self.log("GATE FAILURE: " + line)
        self.log(f"validation gate: {res['status']}; reproduction of the 2006 LDR errors: {res['reproduction']}")
        return res["status"]

    def _s11(self, rid):
        p = os.path.join(self.a.runs_dir, rid, "out", "mueller")
        if not os.path.exists(p):
            return None
        vals = []
        with open(p) as f:
            f.readline()
            for line in f:
                q = line.split()
                if len(q) > 1:
                    vals.append(float(q[1]))
        return vals

    def _s11_l2(self, rid, key):
        """||S11 - S11_Mie|| / ||S11_Mie|| on ADDA's angle grid, or None if either side is missing."""
        ref = self.mie.get(key, {}).get("s11")
        try:
            s = self._s11(rid)
        except (OSError, ValueError):
            return None
        if not s or not ref or len(s) != len(ref):
            return None
        num = math.sqrt(sum((a - b) ** 2 for a, b in zip(s, ref)))
        den = math.sqrt(sum(b * b for b in ref))
        return num / den if den else None

    def _s1_err(self, rid, key):
        """max |S1 - S1_Mie| / max |S1_Mie| from the 'ampl' file, as analyze.py and docs/mie-reference.md do."""
        ref = self.mie.get(key, {}).get("s1")
        p = os.path.join(self.a.runs_dir, rid, "out", "ampl")
        if not ref or not os.path.exists(p):
            return None
        try:
            with open(p) as f:
                head = f.readline().split()
                i_re, i_im = head.index("s1.r"), head.index("s1.i")
                s1 = [complex(float(q[i_re]), float(q[i_im])) for q in (line.split() for line in f) if len(q) > i_im]
        except (OSError, ValueError, IndexError):
            return None
        if len(s1) != len(ref):
            return None
        mie = [complex(re_, im_) for re_, im_ in ref]
        return max(abs(a - b) for a, b in zip(s1, mie)) / max(abs(b) for b in mie)

    # -- main loop
    def run(self):
        now = utcnow()
        self.deadline = self.a.deadline_dt
        # 3 minutes before the stop time; a short test deadline gets a tenth of its length instead
        self.margin = min(self.a.start_margin, 0.1 * max((self.deadline - now).total_seconds(), 0.0))
        self.log(f"driver start: grid {os.path.relpath(self.a.grid, ROOT)} ({len(self.order)} runs, "
                 f"{sum(1 for r in self.order if self.is_done(r))} already done), deadline {iso(self.deadline)}, "
                 f"max {self.a.max_parallel} runs ({self.a.user_parallel} while the Mac is in use), "
                 f"RAM cap {self.ram_cap:.0f} MiB")
        if self.skip_re:
            left_out = [rid for rid in self.order if self.skipped(rid) and not self.is_done(rid)]
            self.log(f"--skip {self.skip_re.pattern!r}: {len(left_out)} runs left out"
                     + (f" ({', '.join(left_out)})" if left_out else ""))
        if not self.reap_orphans():
            self.stop_reason = "a run left by an earlier driver could not be stopped"
            return self.summary()
        if not self.a.no_preflight and not self.preflight():
            self.stop_reason = "preflight failed"
            return self.summary()
        gate_done = False
        last_hid = 0.0
        last_therm = 0.0
        while True:
            now = utcnow()
            t = time.time()
            if t - last_therm >= THERM_POLL_S:
                last_therm = t
                self.log(f"thermal state: {thermal_state()}; {len(self.running)} running", echo=False)
            if now >= self.deadline and not self.stop_reason:
                self.stop_reason = "deadline"
                self.log(f"deadline {iso(self.deadline)} reached: cutting {len(self.running)} runs")
                for s in self.running.values():
                    self.kill(s, "cut")
            if STOP_SIGNAL["sig"] and not self.stop_reason:
                self.stop_reason = f"signal {STOP_SIGNAL['sig']}"
                self.log(f"stop requested ({self.stop_reason}): cutting {len(self.running)} runs")
                for s in self.running.values():
                    self.kill(s, "cut")
            if t - last_hid >= HID_POLL_S:
                last_hid = t
                if self.a.idle_file:
                    try:
                        idle = float(open(self.a.idle_file).read().strip())
                    except (OSError, ValueError):
                        idle = None
                else:
                    idle = hid_idle_seconds() if not self.a.ignore_user else 1e9
                active = idle is None or idle < self.a.idle_threshold
                if active != self.user_active:
                    self.log(f"Mac {'in use' if active else 'idle'} (HID idle "
                             f"{'unknown' if idle is None else f'{idle:.0f} s'}): at most "
                             f"{self.a.user_parallel if active else self.a.max_parallel} runs")
                self.user_active = active
                if active:
                    for s in self.running.values():
                        s["user_active"] = True
            for s in self.running.values():
                if "t" in s["exit"]:
                    continue
                act, _ = self.active_seconds(s)
                if not s["killed"] and act > s["timeout"]:
                    self.log(f"timeout {s['run']['id']}: {act:.0f} s active, limit {s['timeout']:.0f} s")
                    self.kill(s, "timeout")
            self.reap()
            if not self.stop_reason:
                self.pause_resume()
            if not gate_done and self.blocks_open() > 0 and not self.running:
                gate_done = True
                if any(self.runs[rid]["block"] == 0 for rid in self.order):
                    status = self.evaluate_gate()
                    self.gate = status
                    if status == "fail" and not self.a.no_gate:
                        self.stop_reason = "validation gate failed (runs/validation_gate.json)"
            if self.stop_reason:
                if not self.running:
                    break
            else:
                if gate_done or self.blocks_open() == 0:
                    self.try_start(now)
                if not self.running and not self.ordered_candidates():
                    if self.deferred or self.late:
                        self.stop_reason = "nothing else fits before the deadline"
                    elif any(self.skipped(rid) and not self.is_done(rid) for rid in self.order):
                        self.stop_reason = SKIP_DONE
                    else:
                        self.stop_reason = "grid done"
                    break
            time.sleep(POLL_S)
        return self.summary()

    def summary(self):
        counts = {}
        for rid in self.order:
            st = self.rows.get(rid, {}).get("status", "pending")
            if st in ("failed", "timeout") and not self.is_done(rid):
                st = "pending"  # the next invocation runs it again
            counts[st] = counts.get(st, 0) + 1
        pend = counts.get("pending", 0) + counts.get("cut", 0)
        line = (f"run_grid: {counts.get('ok', 0)} ok, {counts.get('noconv', 0)} not converged, "
                f"{counts.get('failed', 0)} failed, {counts.get('timeout', 0)} timed out, "
                f"{counts.get('cut', 0)} cut, {pend} to run on a later night "
                f"({len(self.late)} held for time, {len(self.deferred)} over the RAM cap"
                + (f", {sum(1 for rid in self.order if self.skipped(rid) and not self.is_done(rid))} "
                   f"left out by --skip" if self.skip_re else "")
                + (f", formulations refused by the build: {', '.join(sorted(self.rejected_forms))}"
                   if self.rejected_forms else "")
                + f"); {self.session_cpu / 3600:.2f} core-hours this "
                f"session; gate {self.gate or 'not evaluated'}; stop: {self.stop_reason}")
        self.log(line, echo=False)
        print(line, flush=True)
        return 0 if self.stop_reason in ("grid done", SKIP_DONE, "deadline", "nothing else fits before the deadline") else 1


STOP_SIGNAL = {"sig": None}
SKIP_DONE = "grid done except the runs left out by --skip"


def _on_signal(sig, frame):
    STOP_SIGNAL["sig"] = signal.Signals(sig).name


def status_report(a):
    grid = json.load(open(a.grid))
    rows = {}
    if os.path.exists(a.csv):
        for row in csv.DictReader(open(a.csv, newline="")):
            rows[row["run_id"]] = row
    counts = {}
    for r in grid["runs"]:
        st = rows.get(r["id"], {}).get("status", "pending")
        counts[st] = counts.get(st, 0) + 1
    cpu = sum(float(r["cpu_s"]) for r in rows.values() if r.get("cpu_s"))
    print(f"{a.grid}: " + ", ".join(f"{k} {v}" for k, v in sorted(counts.items()))
          + f"; {cpu / 3600:.2f} core-hours recorded")
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(description="Night-run driver for the ADDA formulation study.")
    p.add_argument("--grid", default=None, help="grid file (default scripts/grid.json)")
    p.add_argument("--adda", default="bin/adda", help="ADDA executable, optionally with an interpreter")
    p.add_argument("--runs-dir", default=None)
    p.add_argument("--csv", default=None)
    p.add_argument("--log", default=None)
    p.add_argument("--deadline", default=None, help="stop time: HH:MM UTC, +20m, or ISO (default 06:58)")
    p.add_argument("--max-parallel", type=int, default=4)
    p.add_argument("--user-parallel", type=int, default=2)
    p.add_argument("--idle-threshold", type=float, default=300.0)
    p.add_argument("--ram-cap-mib", type=float, default=None)
    p.add_argument("--timeout-factor", type=float, default=10.0,
                   help="kill a run after this many times its predicted wall time (default 10)")
    p.add_argument("--timeout-floor", type=float, default=300.0,
                   help="but never before this many seconds of unpaused run time (default 300)")
    p.add_argument("--start-margin", type=float, default=180.0,
                   help="no run starts unless predicted to end this many seconds before the deadline")
    p.add_argument("--skip", default=None,
                   help="leave out the runs whose id matches this regular expression (re.search)")
    p.add_argument("--retry-failed", action="store_true")
    p.add_argument("--retry-timeout", action="store_true")
    p.add_argument("--no-gate", action="store_true", help="continue even if the validation gate fails")
    p.add_argument("--no-preflight", action="store_true")
    p.add_argument("--ignore-user", action="store_true", help="do not check HID idle time (tests only)")
    p.add_argument("--idle-file", default=None, help="read the idle time in seconds from this file (tests only)")
    p.add_argument("--dry-run", action="store_true", help="tiny grid into runs/dryrun/")
    p.add_argument("--status", action="store_true", help="print progress from the CSV and exit")
    a = p.parse_args(argv)
    now = utcnow()
    if a.dry_run:
        a.grid = a.grid or os.path.join(HERE, "grid_dryrun.json")
        a.runs_dir = a.runs_dir or os.path.join(ROOT, "runs", "dryrun")
        a.csv = a.csv or os.path.join(a.runs_dir, "results", "runs.csv")
        a.deadline = a.deadline or "+15m"
    a.grid = a.grid or os.path.join(HERE, "grid.json")
    a.runs_dir = a.runs_dir or os.path.join(ROOT, "runs")
    a.csv = a.csv or os.path.join(ROOT, "results", "runs.csv")
    a.log = a.log or os.path.join(a.runs_dir, "driver.log")
    a.deadline_dt = parse_deadline(a.deadline or "06:58", now)
    if a.status:
        return status_report(a)
    os.makedirs(a.runs_dir, exist_ok=True)
    lock = os.path.join(a.runs_dir, "driver.lock")
    if os.path.exists(lock):
        try:
            pid = int(open(lock).read().strip())
            os.kill(pid, 0)
            print(f"another driver (pid {pid}) is running on {a.runs_dir}; not starting", file=sys.stderr)
            return 2
        except (ValueError, ProcessLookupError, PermissionError):
            pass
    with open(lock, "w") as f:
        f.write(str(os.getpid()))
    for sig in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, _on_signal)
    d = None
    try:
        d = Driver(a)
        if not any(os.path.isabs(x) and os.path.exists(x) for x in d.adda_cmd):
            print(f"ADDA executable not found: {a.adda} (build it with scripts/build_adda.sh)", file=sys.stderr)
            return 2
        return d.run()
    except BaseException as e:
        # whatever went wrong in the driver, its ADDA runs must not keep running unsupervised
        if d is not None:
            d.abort(repr(e))
        raise
    finally:
        try:
            os.remove(lock)
        except OSError:
            pass


if __name__ == "__main__":
    sys.exit(main())
