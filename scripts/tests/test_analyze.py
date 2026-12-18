"""Tests of scripts/analyze.py: the derived -scat dr rows, the cost-to-target rules, the flags of the
cheapest-formulation map, and one end-to-end run of main() on a few synthetic runs (made-up errors
around exact Mie values, written in ADDA's output format; they are not results).

Run from the project folder with the project venv (standard library unittest, no extra packages):
    .venv/bin/python -B -m unittest discover -s scripts/tests -v
"""

import contextlib
import csv
import io
import json
import math
import os
import sys
import tempfile
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import analyze as A  # noqa: E402
from mie_bh import mie_bh  # noqa: E402

INF = math.inf


class DerivedRow(unittest.TestCase):
    """-scat dr divides the amplitude by eta: Qext by eta, S11 and the integrated Qsca by eta^2."""

    def base(self, m_im, qabs, qsca_int=None, csca_int_err=None):
        res = {"run_id": "csca-x4_m1.5-g20-IGT_SO", "form": "IGT_SO", "eta": 0.99, "qext": 2.0,
               "qext_mie": 2.01, "m_im": m_im, "_qabs": qabs}
        res["qabs_err"] = (qabs / 0.4 - 1) if m_im > 0 else abs(qabs) / res["qext"]
        if qsca_int is not None:
            res["_qsca_int"] = qsca_int
            res["optical_theorem"] = qsca_int / (res["qext"] - qabs) - 1
            res["csca_int_err"] = csca_int_err
            res["ot_resolved"] = A.ot_resolved(csca_int_err, res["optical_theorem"])
        return res

    def test_optical_theorem_is_recomputed_not_copied(self):
        res = self.base(0.1, 0.5, qsca_int=1.52, csca_int_err=1.5e-3)
        d = A.derived_row(res)
        qext, qsca = 2.0 / 0.99, 1.52 / 0.99 ** 2
        self.assertAlmostEqual(d["optical_theorem"], qsca / (qext - 0.5) - 1, places=14)
        self.assertGreater(abs(d["optical_theorem"] - res["optical_theorem"]), 5e-3)
        # 0.0133 is under ten times the integration error, the -scat dr value 0.0202 is not
        self.assertEqual(res["ot_resolved"], 0)
        self.assertEqual(d["ot_resolved"], 1)
        self.assertEqual(d["csca_int_err"], res["csca_int_err"])

    def test_qabs_err_for_real_m_uses_the_derived_qext(self):
        res = self.base(0.0, 1e-17)
        d = A.derived_row(res)
        self.assertAlmostEqual(d["qabs_err"] / (1e-17 / (2.0 / 0.99)), 1.0, places=12)
        self.assertNotAlmostEqual(d["qabs_err"] / res["qabs_err"], 1.0, places=6)

    def test_qabs_err_for_absorbing_m_is_unchanged(self):
        res = self.base(0.1, 0.5)
        self.assertEqual(A.derived_row(res)["qabs_err"], res["qabs_err"])

    def test_qext_and_s11(self):
        res = self.base(0.0, 0.0)
        s11 = np.array([2.0, 1.0, 0.5])
        res["_s11"], res["_mie"] = s11, {"s11": s11 / 0.99 ** 2}
        d = A.derived_row(res)
        self.assertAlmostEqual(d["qext"], 2.0 / 0.99, places=14)
        self.assertAlmostEqual(d["s11_l2"], 0.0, places=12)
        self.assertEqual((d["form"], d["run_id"], d["derived"]), ("IGT_SO_dr", res["run_id"] + "+scatdr", 1))
        self.assertNotIn("optical_theorem", d)


class CostToTarget(unittest.TestCase):

    def test_levels_mark_runs_that_did_not_converge(self):
        rows = [{"box": "16", "status": "ok", "cost_hw": 2.0, "qext_abs": 0.03},
                {"box": "8", "status": "noconv", "cost_hw": 9.0, "qext_abs": 0.001}]
        self.assertEqual(A.levels(rows, "cost_hw", "qext_abs"), [(16, 2.0, 0.03), (8, 9.0, INF)])

    def test_rules_follow_the_grid_order_not_the_cost_order(self):
        # cost falling with the grid, as for a plain product count
        lv = [(16, 3.0, 0.2), (32, 2.0, 0.05), (64, 1.0, 0.01)]
        first, env, cons = A.cost_to_target(lv, 0.1)
        self.assertTrue(2.0 < env < 3.0)
        self.assertEqual(first, env)
        self.assertEqual(cons, 2.0)
        # the same points without their grids are taken in cost order and never reach the target
        self.assertTrue(all(math.isnan(v) for v in A.cost_to_target([(c, e) for _, c, e in lv], 0.1)[1:]))

    def test_no_cost_is_interpolated_across_a_level_that_did_not_converge(self):
        lv = [(8, 1.0, 0.3), (11, 2.0, INF), (16, 4.0, 0.05), (23, 8.0, 0.04)]
        self.assertEqual(A.cost_to_target(lv, 0.1), (4.0, 4.0, 4.0))
        # without the failed level the crossing would be interpolated between grids 8 and 16
        self.assertLess(A.cost_to_target([lv[0]] + lv[2:], 0.1)[1], 4.0)

    def test_a_finest_level_that_did_not_converge_means_target_not_reached(self):
        lv = [(8, 1.0, 0.05), (11, 2.0, 0.04), (16, 4.0, INF)]
        first, env, cons = A.cost_to_target(lv, 0.1)
        self.assertEqual(first, 1.0)
        self.assertTrue(math.isnan(env) and math.isnan(cons))
        self.assertTrue(all(math.isnan(v) for v in A.cost_to_target([(8, 1.0, INF), (11, 2.0, INF)], 0.1)))

    def test_a_level_without_an_error_is_skipped(self):
        lv = [(8, 1.0, 0.3), (11, 2.0, float("nan")), (16, 4.0, 0.05)]
        self.assertLess(A.cost_to_target(lv, 0.1)[1], 4.0)

    def test_meets_on_coarsest(self):
        self.assertTrue(A.meets_on_coarsest([(16, 2.0, 0.01), (8, 1.0, 0.02)], 0.05))
        self.assertFalse(A.meets_on_coarsest([(8, 1.0, 0.02), (11, 2.0, INF)], 0.05))
        self.assertFalse(A.meets_on_coarsest([(8, 1.0, 0.2), (11, 2.0, 0.01)], 0.05))
        self.assertFalse(A.meets_on_coarsest([], 0.05))


def ctt_row(form, cost, met, x=1.0, m=(1.5, 0.0), metric="qext_abs", target=0.01, igt_fail=0):
    return {"x": x, "m_re": m[0], "m_im": m[1], "form": form, "metric": metric, "target": target,
            "cost": "cost_hw", "cost_envelope": cost, "cost_conservative": cost, "cost_first_crossing": cost,
            "nonmonotone": 0, "igt_fail_runs": igt_fail, "met_on_coarsest": met}


class Winners(unittest.TestCase):

    def test_coarsest_tie_with_ldr_and_runner_up_and_near_tie(self):
        (c,) = A.winners([ctt_row("LDR", 10.0, 1), ctt_row("FCD", 9.0, 1), ctt_row("IGT_SO", 12.0, 0)])
        self.assertEqual((c["winner"], c["runner_up"]), ("FCD", "LDR"))
        self.assertAlmostEqual(c["runner_up_ratio"], 10 / 9)
        self.assertEqual((c["coarsest_tie"], c["near_tie"]), ("ldr runner_up", 1))
        self.assertAlmostEqual(c["ratio_to_ldr"], 0.9)

    def test_other_scat_variant_is_a_tie_not_a_rival(self):
        (c,) = A.winners([ctt_row("IGT_SO", 5.0, 0), ctt_row("IGT_SO_dr", 5.0, 0), ctt_row("LDR", 8.0, 0)])
        self.assertEqual((c["winner"], c["scat_tie"], c["runner_up"]), ("IGT_SO", "IGT_SO_dr", "LDR"))
        self.assertEqual((c["coarsest_tie"], c["near_tie"]), ("", 0))

    def test_ldr_winner_can_only_tie_with_its_runner_up(self):
        (c,) = A.winners([ctt_row("LDR", 4.0, 1), ctt_row("FCD", 6.0, 1)])
        self.assertEqual((c["winner"], c["coarsest_tie"], c["near_tie"]), ("LDR", "runner_up", 0))

    def test_winner_alone_on_its_coarsest_grid_is_no_tie(self):
        (c,) = A.winners([ctt_row("FCD", 4.0, 1), ctt_row("LDR", 9.0, 0)])
        self.assertEqual((c["coarsest_tie"], c["near_tie"]), ("", 0))

    def test_uncontested_and_empty_cells(self):
        cells = A.winners([ctt_row("FCD", 4.0, 0), ctt_row("LDR", float("nan"), 0),
                           ctt_row("FCD", float("nan"), 0, target=0.001), ctt_row("LDR", float("nan"), 0, target=0.001)])
        self.assertEqual([(c["winner"], c["runner_up"], c["near_tie"]) for c in cells], [("", "", 0), ("FCD", "", 0)])
        self.assertTrue(math.isnan(cells[1]["ratio_to_ldr"]))

    def test_curves_with_integration_warnings_are_left_out(self):
        (c,) = A.winners([ctt_row("IGT", 1.0, 0, igt_fail=2), ctt_row("LDR", 3.0, 0), ctt_row("FCD", 3.3, 0)])
        self.assertEqual((c["winner"], c["excluded_cheaper"], c["runner_up"]), ("LDR", "IGT", "FCD"))


class PointFlags(unittest.TestCase):

    def test_neighbour_groups(self):
        pts = {(3.9, 2.0, 0.0), (4.0, 2.0, 0.0), (4.1, 2.0, 0.0), (7.0, 2.0, 0.0), (4.0, 1.5, 0.0), (7.0, 1.5, 0.0)}
        self.assertEqual(A.neighbour_groups(pts), [[(3.9, 2.0, 0.0), (4.0, 2.0, 0.0), (4.1, 2.0, 0.0)]])

    def cell(self, x, winner, metric="qext_abs", target=0.01, **kw):
        c = {"x": x, "m_re": 2.0, "m_im": 0.0, "metric": metric, "target": target, "winner": winner,
             "coarsest_tie": "", "near_tie": 0}
        c.update(kw)
        return c

    def test_neighbour_test(self):
        grp = [[(3.9, 2.0, 0.0), (4.0, 2.0, 0.0), (4.1, 2.0, 0.0)]]
        cheap = [self.cell(3.9, "FCD"), self.cell(4.0, "FCD"), self.cell(4.1, "LDR"),
                 self.cell(3.9, "IGT_SO", "s11_l2", 0.1), self.cell(4.0, "IGT_SO_dr", "s11_l2", 0.1),
                 self.cell(4.1, "IGT_SO", "s11_l2", 0.1),
                 self.cell(3.9, "", "s11_l2", 0.01), self.cell(4.0, "FCD", "s11_l2", 0.01),
                 self.cell(4.1, "FCD", "s11_l2", 0.01),
                 self.cell(3.9, "", "qext_abs", 0.001), self.cell(4.0, "", "qext_abs", 0.001),
                 self.cell(4.1, "", "qext_abs", 0.001)]
        t = A.neighbour_test(cheap, grp)
        self.assertEqual(t[(4.0, 2.0, 0.0, "qext_abs", 0.01)], "fail")
        self.assertEqual(t[(4.0, 2.0, 0.0, "s11_l2", 0.1)], "pass")
        self.assertEqual(t[(4.1, 2.0, 0.0, "s11_l2", 0.01)], "fail")
        self.assertNotIn((4.0, 2.0, 0.0, "qext_abs", 0.001), t)

    def test_flag_cells(self):
        cheap = [self.cell(3.9, "FCD"), self.cell(4.0, "FCD"), self.cell(4.1, "LDR"),
                 self.cell(7.0, "FCD", coarsest_tie="ldr runner_up"), self.cell(10.0, "LDR", near_tie=1)]
        points = {(3.9, 2.0, 0.0): {"missing": 0, "noconv": 0, "resonance": 40.0},
                  (4.0, 2.0, 0.0): {"missing": 0, "noconv": 0, "resonance": 1143.0},
                  (4.1, 2.0, 0.0): {"missing": 1, "noconv": 0, "resonance": 432.0},
                  (7.0, 2.0, 0.0): {"missing": 0, "noconv": 0, "resonance": 232.0},
                  (10.0, 2.0, 0.0): {"missing": 0, "noconv": 2, "resonance": 5.0}}
        out = {c["x"]: c for c in A.flag_cells(cheap, points)}
        self.assertEqual(out[3.9]["flags"], "resonant")  # the neighbour test fails
        self.assertEqual(out[4.0]["flags"], "resonant")
        self.assertEqual(out[4.1]["flags"], "provisional resonant")
        self.assertEqual((out[7.0]["flags"], out[7.0]["neighbour_test"]), ("coarsest_tie", ""))
        self.assertEqual((out[10.0]["flags"], out[10.0]["noconv_runs"]), ("near_tie provisional", 2))

    def test_point_runs(self):
        gruns = {f"main-{i}": {"kind": "main", "x": 1, "m_re": 1.5, "m_im": 0.0} for i in range(4)}
        table = [{"kind": "main", "x": 1.0, "m_re": 1.5, "m_im": 0.0, "status": s, "resonance": 2.0}
                 for s in ("ok", "noconv")] + [{"kind": "main", "x": 1.0, "m_re": 1.5, "m_im": 0.0, "status": "ok",
                                                "resonance": 2.0, "derived": 1}]
        self.assertEqual(A.point_runs(table, gruns)[(1.0, 1.5, 0.0)],
                         {"planned": 4, "missing": 2, "noconv": 1, "resonance": 2.0})


# the columns readers of the outputs rely on, in their order; the flag and detail columns come after them
BASE_COLUMNS = {
    "errors.csv": ["run_id", "kind", "block", "status", "form", "x", "m_re", "m_im", "box", "level", "default_grid",
                   "y", "n_internal", "n_dipoles", "n_dipoles_expected", "symmetries", "qext", "qext_mie", "qext_err",
                   "qext_abs", "qabs_err", "g_err", "s11_l2", "s11_max", "s11_rms", "optical_theorem", "csca_int_err",
                   "ot_resolved", "n_mv", "n_mv_all", "cost_basis", "iter_to_1e5", "init_mv", "init_mv_coarse",
                   "fft_points", "t_mv", "t_mv_source", "t_mv_over_ref", "cpu_form", "cpu_total", "wall", "cost_hw",
                   "cost_cal", "slow_core", "user_active", "started_utc", "maxrss_mib", "n_igt_fail", "resonance",
                   "mie_code_diff_qext", "mie_code_diff_s11", "derived"],
    "cost_to_target.csv": ["x", "m_re", "m_im", "form", "metric", "target", "cost", "cost_envelope",
                           "cost_conservative", "cost_first_crossing", "nonmonotone", "first_gt2x_below",
                           "ratio_to_ldr", "ratio_to_ldr_conservative", "n_grids", "igt_fail_runs",
                           "qext_sign_changes"],
    "cheapest.csv": ["x", "m_re", "m_im", "metric", "target", "winner", "ratio_to_ldr", "winner_conservative",
                     "ratio_to_ldr_conservative", "same_winner", "nonmonotone", "excluded_cheaper"],
    "default_grid.csv": ["x", "m_re", "m_im", "box", "form", "qext_err", "s11_l2", "n_mv", "cost_hw",
                         "qext_ratio_to_ldr", "s11_ratio_to_ldr", "cost_ratio_to_ldr", "n_igt_fail"],
    "validation.csv": ["check", "run_id", "value", "reference", "pass", "note"],
}
EXTRA_COLUMNS = {
    "cost_to_target.csv": ["n_noconv", "met_on_coarsest"],
    "cheapest.csv": ["coarsest_tie", "near_tie", "provisional", "resonant", "flags", "runner_up", "runner_up_ratio",
                     "scat_tie", "missing_runs", "noconv_runs", "resonance", "neighbour_test"],
}
RUN_COLUMNS = ["run_id", "attempt", "status", "kind", "block", "form", "x", "m_re", "m_im", "box", "level",
               "default_grid", "eps", "n_dipoles", "n_dipoles_expected", "x_log", "y", "n_internal", "fft_points",
               "symmetries", "qext", "qabs", "qsca_int", "csca_int_err", "eta_igt_so", "matvecs", "iter_to_1e5",
               "n_igt_fail", "cpu_s", "maxrss_mib", "t_adda_wall", "t_init_interaction", "t_init_dmatrix",
               "t_internal_fields", "t_matvec", "user_active", "max_concurrent", "started_utc"]


class EndToEnd(unittest.TestCase):
    """main() on x = 1, m = 1.5: LDR, FCD and IGT_SO on grids 8, 11 and 16 (IGT_SO's grid 11 did not
    converge, LDR's grid 23 is planned but missing) and one IGT_SO -Csca run."""

    X, M = 1.0, complex(1.5, 0.0)
    # relative Qext error per form and grid; S11 gets the same error times a smooth angular shape
    ERR = {"LDR": {8: 0.04, 11: 0.02, 16: 0.004}, "FCD": {8: 0.03, 11: 0.006, 16: 0.002},
           "IGT_SO": {8: 0.05, 11: 0.03, 16: 0.003}}

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        root = cls.tmp.name
        runs_dir, out = os.path.join(root, "runs"), os.path.join(root, "out")
        theta = np.arange(181.0)
        mie = mie_bh(cls.M, cls.X, theta)
        rows, grid = [], []
        for form, errs in cls.ERR.items():
            for box, e in errs.items():
                rid = f"main-x1_m1.5-g{box}-{form}"
                status = "noconv" if (form, box) == ("IGT_SO", 11) else "ok"
                rows.append(cls.run_row(rid, "main", form, box, mie, e, status))
                cls.write_mueller(runs_dir, rid, theta, mie["s11"] * (1 + e * np.cos(np.radians(theta))))
                grid.append({"id": rid, "kind": "main", "form": form, "x": 1, "m_re": 1.5, "m_im": 0.0, "box": box})
        grid.append({"id": "main-x1_m1.5-g23-LDR", "kind": "main", "form": "LDR", "x": 1, "m_re": 1.5, "m_im": 0.0,
                     "box": 23})
        csca = cls.run_row("csca-x1_m1.5-g16-IGT_SO", "csca", "IGT_SO", 16, mie, 0.003, "ok")
        csca["qsca_int"] = repr(float(csca["qext"]) * 1.001)
        csca["csca_int_err"] = "1e-7"
        rows.append(csca)
        cls.write_mueller(runs_dir, csca["run_id"], theta, mie["s11"])
        grid.append({"id": csca["run_id"], "kind": "csca", "form": "IGT_SO", "x": 1, "m_re": 1.5, "m_im": 0.0,
                     "box": 16})
        with open(os.path.join(runs_dir, "validation_gate.json"), "w") as fh:
            json.dump({"hard": [], "soft": [], "checks": ["scat dr vs igt_so test pair: agree"]}, fh)
        csv_path, grid_path = os.path.join(root, "runs.csv"), os.path.join(root, "grid.json")
        with open(csv_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=RUN_COLUMNS)
            w.writeheader()
            w.writerows(rows)
        with open(grid_path, "w") as fh:
            json.dump({"runs": grid}, fh)
        with contextlib.redirect_stdout(io.StringIO()):
            A.main(["--csv", csv_path, "--runs-dir", runs_dir, "--grid", grid_path, "--out", out])
        cls.out, cls.csca = out, csca

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    @classmethod
    def run_row(cls, rid, kind, form, box, mie, e, status):
        F = (2 * box) ** 3
        kd = 2 * cls.X / box
        return {"run_id": rid, "attempt": "1", "status": status, "kind": kind, "block": "2", "form": form,
                "x": "1", "m_re": "1.5", "m_im": "0.0", "box": str(box), "level": "0", "default_grid": "0",
                "eps": "6", "n_dipoles": "100", "n_dipoles_expected": "100", "x_log": "1.0", "y": "0.2",
                "n_internal": "20", "fft_points": str(F), "symmetries": "XYR", "qext": repr(float(mie["qext"]) * (1 + e)),
                "qabs": "0.0", "qsca_int": "", "csca_int_err": "", "eta_igt_so": repr(1 - kd ** 2 / 24),
                "matvecs": "50000" if status == "noconv" else "20", "iter_to_1e5": "" if status == "noconv" else "17",
                "n_igt_fail": "0", "cpu_s": "0.05", "maxrss_mib": "10", "t_adda_wall": "0.05",
                "t_init_interaction": "0.0", "t_init_dmatrix": "0.002", "t_internal_fields": "0.03",
                "t_matvec": repr(2e-9 * F * math.log2(F) * 20), "user_active": "0", "max_concurrent": "3",
                "started_utc": "2026-11-07T02:12:06Z"}

    @staticmethod
    def write_mueller(runs_dir, rid, theta, s11):
        d = os.path.join(runs_dir, rid, "out")
        os.makedirs(d, exist_ok=True)
        np.savetxt(os.path.join(d, "mueller"), np.column_stack([theta, s11, 0 * s11]), header="theta s11 s12",
                   comments="")

    def read(self, name):
        with open(os.path.join(self.out, name), newline="") as fh:
            return list(csv.DictReader(fh))

    def test_base_columns_keep_their_place(self):
        for name, cols in BASE_COLUMNS.items():
            with open(os.path.join(self.out, name), newline="") as fh:
                header = next(csv.reader(fh))
            self.assertEqual(header[:len(cols)], cols, name)
            self.assertEqual(header[len(cols):], EXTRA_COLUMNS.get(name, []), name)

    def test_derived_optical_theorem(self):
        row = next(r for r in self.read("errors.csv") if r["run_id"] == self.csca["run_id"] + "+scatdr")
        eta, qext = float(self.csca["eta_igt_so"]), float(self.csca["qext"])
        want = (float(self.csca["qsca_int"]) / eta ** 2) / (qext / eta) - 1
        self.assertAlmostEqual(float(row["optical_theorem"]) / want, 1.0, places=5)
        self.assertEqual(row["ot_resolved"], "1")

    def test_the_failed_level_stops_the_curve(self):
        q = {(r["form"], r["target"]): r for r in self.read("cost_to_target.csv")
             if r["metric"] == "qext_abs" and r["cost"] == "cost_hw"}
        err = {r["run_id"]: r for r in self.read("errors.csv")}
        g16 = float(err["main-x1_m1.5-g16-IGT_SO"]["cost_hw"])
        for form in ("IGT_SO", "IGT_SO_dr"):
            # grid 8 misses 0.01, grid 11 did not converge: no interpolation between 8 and 16
            self.assertAlmostEqual(float(q[(form, "0.01")]["cost_envelope"]) / g16, 1.0, places=5)
            self.assertEqual(q[(form, "0.01")]["n_noconv"], "1")
        self.assertEqual(q[("LDR", "0.01")]["n_noconv"], "0")

    def test_cheapest_flags(self):
        c = {r["target"]: r for r in self.read("cheapest.csv") if r["metric"] == "qext_abs"}
        self.assertEqual(c["0.01"]["winner"], "FCD")
        self.assertEqual((c["0.01"]["missing_runs"], c["0.01"]["noconv_runs"], c["0.01"]["provisional"]),
                         ("1", "1", "1"))
        self.assertIn("provisional", c["0.01"]["flags"].split())
        self.assertEqual(c["0.01"]["neighbour_test"], "")

    def test_summary_and_figures(self):
        with open(os.path.join(self.out, "summary.md")) as fh:
            text = fh.read()
        self.assertIn("cells carry no flag", text)
        self.assertIn("1 of the 10 planned main runs have no result yet", text)
        self.assertIn("Neighbour test: none in this grid", text)
        self.assertNotIn("does not depend on that", text)
        for name in ("error_vs_cost_qext.png", "error_vs_cost_s11.png", "cheapest_formulation.png"):
            self.assertTrue(os.path.getsize(os.path.join(self.out, "figures", name)) > 0, name)
        self.assertFalse(os.path.exists(os.path.join(self.out, "runs.csv")))


if __name__ == "__main__":
    unittest.main()
