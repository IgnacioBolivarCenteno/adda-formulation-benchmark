"""Tests of the driver's cost model and run selection (standard library only; no ADDA).

    .venv/bin/python -B -m unittest discover -s scripts/tests -v
"""
import argparse
import json
import math
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import run_grid as rg  # noqa: E402

FFT = 364
F364 = FFT ** 3


def make_run(rid, box=181, form="LDR", x=10, m=(2.0, 0.0), fft=FFT, ram=3521.3, block=2):
    return {"id": rid, "kind": "main", "block": block, "group": rid.rsplit("-", 1)[0], "form": form,
            "x": x, "m_re": m[0], "m_im": m[1], "box": box, "eps": 6, "serial": False,
            "args": ["-grid", str(box), "-int", "poi", "-eps", "6", "-ntheta", "180"],
            "pred": {"y": 0.22, "fft": [fft, fft, fft], "ram_mib": ram, "n_dipoles": 3106137,
                     "cpu_s": 1000.0, "n_mv": 100.0}}


def make_row(n_mv, t_mv, load, cpu=None, rss=None, status="ok"):
    return {"status": status, "matvecs": str(n_mv), "t_matvec": str(n_mv * t_mv),
            "t_init_dmatrix": "1.0", "t_init_interaction": "0", "t_fft_setup": "1.0",
            "cpu_s": str(cpu if cpu is not None else n_mv * t_mv + 5.0), "active_s": str(n_mv * t_mv + 5.0),
            "maxrss_mib": "" if rss is None else str(rss), "max_concurrent": str(load)}


def model_with(entries, max_load):
    runs = {r["id"]: r for r, _ in entries}
    m = rg.Model(runs, max_load=max_load)
    for r, row in entries:
        m.add(r, row)
    return m


class PerProductTime(unittest.TestCase):
    """The x = 10, m = 2, grid-181 case of 2026-11-09: five runs at this FFT size were timed with 7 others
    running (7.3-7.8 s a product) and two with 1 other (3.20 and 3.31 s)."""

    def entries(self):
        heavy = [(make_run(f"h{i}", form="LDR", x=15, m=(1.33, 0.0)), make_row(241, t, 7))
                 for i, t in enumerate((7.55, 7.80, 7.68, 7.32, 7.30))]
        light = [(make_run("l1", form="FCD"), make_row(3753, 3.31, 1)),
                 (make_run("l2", form="IGT3"), make_row(4211, 3.20, 1))]
        return heavy + light

    def test_light_load_measurements_predict_a_two_run_night(self):
        m = model_with(self.entries(), max_load=1)
        self.assertAlmostEqual(m.t_mv(F364), (3.31 + 3.20) / 2, places=6)

    def test_without_a_load_limit_all_measurements_count(self):
        m = model_with(self.entries(), max_load=None)
        self.assertAlmostEqual(m.t_mv(F364), 7.32, places=6)  # the median of all seven

    def test_an_eight_run_driver_uses_the_eight_run_measurements(self):
        m = model_with(self.entries(), max_load=7)
        self.assertAlmostEqual(m.t_mv(F364), 7.55, places=6)  # the median of the five load-7 runs

    def test_far_light_measurements_do_not_replace_near_heavy_ones(self):
        entries = [(make_run(f"h{i}"), make_row(241, t, 7)) for i, t in enumerate((7.0, 7.2, 7.4))]
        entries.append((make_run("small", fft=64), make_row(100, 0.01, 0)))
        m = model_with(entries, max_load=1)
        self.assertAlmostEqual(m.t_mv(F364), 7.2, places=6)

    def test_light_measurements_within_a_factor_2_are_scaled(self):
        f2 = 400
        entries = [(make_run("h"), make_row(241, 7.0, 7)), (make_run("l", fft=f2), make_row(500, 4.0, 1))]
        m = model_with(entries, max_load=1)
        F2 = f2 ** 3
        self.assertAlmostEqual(m.t_mv(F364), 4.0 * F364 * math.log2(F364) / (F2 * math.log2(F2)), places=6)

    def test_shared_runs_are_predicted_from_shared_measurements(self):
        # box 204 was timed alone (load 0); box 192 runs shared the machine with one other (load 1).
        # For a driver that pairs runs, the load-1 times, scaled to the larger FFT, are the closer match.
        solo = [(make_run(f"s{i}", box=204, fft=416), make_row(900, 3.85, 0)) for i in range(5)]
        paired = [(make_run(f"p{i}", box=192, fft=384), make_row(2700, t, 1)) for i, t in enumerate((3.36, 3.42, 3.36, 3.33))]
        m = model_with(solo + paired, max_load=1)
        F416, F384 = 416 ** 3, 384 ** 3
        expect = 3.36 * F416 * math.log2(F416) / (F384 * math.log2(F384))
        self.assertAlmostEqual(m.t_mv(F416), expect, places=6)
        self.assertAlmostEqual(model_with(solo + paired, max_load=0).t_mv(F416), 3.85, places=6)

    def test_rows_without_a_recorded_load_fall_back_to_every_measurement(self):
        entries = [(make_run(f"n{i}"), make_row(241, t, "")) for i, t in enumerate((7.0, 7.2, 7.4))]
        m = model_with(entries, max_load=1)
        self.assertAlmostEqual(m.t_mv(F364), 7.2, places=6)

    def test_calibration_uses_each_runs_own_product_time(self):
        # cpu_s equals what the model gives with the run's own per-product time, so the factor is 1
        # whatever load the per-product estimate assumes
        for load in (None, 1):
            m = model_with(self.entries(), max_load=load)
            self.assertAlmostEqual(m.calib_factor(), 1.0, delta=0.02)


class Memory(unittest.TestCase):
    def test_measured_peak_on_the_same_box_bounds_the_prediction(self):
        entries = [(make_run(f"g204-{f}", box=204, form=f, fft=416, ram=5145.0), make_row(900, 3.9, 0, rss=rss))
                   for f, rss in (("LDR", 3961.0), ("IGT3", 4089.0))]
        m = model_with(entries, max_load=1)
        new = make_run("new", box=204, form="FCD", fft=416, ram=5145.0)
        self.assertAlmostEqual(m.ram(new), 1.15 * 4089.0, places=6)

    def test_a_box_without_measurements_keeps_the_formula(self):
        entries = [(make_run("g204", box=204, fft=416, ram=5145.0), make_row(900, 3.9, 0, rss=3961.0))]
        m = model_with(entries, max_load=1)
        other = make_run("other", box=192, fft=384, ram=4155.0)
        self.assertAlmostEqual(m.ram(other), 4155.0 * m._cache[("ramf",)], places=6)

    def test_never_above_the_formula(self):
        entries = [(make_run("g16", box=16, fft=32, ram=100.0), make_row(10, 0.01, 0, rss=500.0))]
        m = model_with(entries, max_load=1)
        self.assertLessEqual(m.ram(make_run("again", box=16, fft=32, ram=100.0)),
                             100.0 * m._cache[("ramf",)] + 1e-9)


class Skip(unittest.TestCase):
    def driver(self, skip, runs):
        tmp = tempfile.mkdtemp()
        grid = os.path.join(tmp, "grid.json")
        with open(grid, "w") as f:
            json.dump({"meta": {"ram_cap_mib": 8000}, "mie": {}, "runs": runs}, f)
        a = argparse.Namespace(grid=grid, csv=os.path.join(tmp, "runs.csv"), log=os.path.join(tmp, "driver.log"),
                               runs_dir=tmp, ram_cap_mib=None, adda="bin/adda", max_parallel=2, skip=skip,
                               retry_failed=False, retry_timeout=False, timeout_factor=10.0, timeout_floor=300.0)
        return rg.Driver(a)

    def test_skipped_runs_are_never_candidates(self):
        runs = [make_run("main-x15_m2-g192-LDR"), make_run("main-x15_m2-g136-FCD"), make_run("main-x10_m2-g181-LDR")]
        d = self.driver("main-x15_m2-", runs)
        self.assertEqual(d.pending(), ["main-x10_m2-g181-LDR"])
        self.assertEqual(d.ordered_candidates(), ["main-x10_m2-g181-LDR"])

    def test_no_skip_keeps_every_run(self):
        runs = [make_run("main-x15_m2-g192-LDR"), make_run("main-x10_m2-g181-LDR")]
        d = self.driver(None, runs)
        self.assertEqual(len(d.pending()), 2)

    def test_a_pattern_that_matches_validation_runs_is_refused(self):
        runs = [make_run("val-skipme", block=0), make_run("main-x10_m2-g181-LDR")]
        with self.assertRaises(SystemExit):
            self.driver("skipme", runs)


if __name__ == "__main__":
    unittest.main()
