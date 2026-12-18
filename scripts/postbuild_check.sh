#!/usr/bin/env bash
# Checks to run once ADDA is built (scripts/build_adda.sh) and before the night run. They stop at the first
# failure and take well under a minute in all:
#   1. 'adda -V' reports the version the study pins (1.5.0-alpha3, master 8f550a7);
#   2. the dry run with this binary (runs/dryrun) must not fail its validation gate, and its analysis must run;
#   3. the convention check of docs/mie-reference.md: ADDA's default sphere with the amplitude matrix, against Mie;
#   4. one peak resident size, measured with /usr/bin/time -l, must stay within the driver's RAM rule
#      (ADDA's own 'Total memory usage' times 1.2 plus 30 MiB), on which the 8 GB cap relies.
# Installs nothing; writes only under runs/ (not in git). Every ADDA call runs under nice -n 10.
#
# Usage:  scripts/postbuild_check.sh
# To test this script without ADDA:  ADDA=".venv/bin/python scripts/tests/mock_adda.py" scripts/postbuild_check.sh
set -euo pipefail

P="$(cd "$(dirname "$0")/.." && pwd)"
cd "$P"
ADDA="${ADDA:-bin/adda}"
read -r -a ADDA_CMD <<< "$ADDA"
PY=".venv/bin/python"

step() { printf '\n== %s\n' "$*"; }
die() { echo "postbuild_check.sh: FAILED: $*" >&2; exit 1; }

[ -x "$PY" ] || die "no project venv at $PY (see README.md, Install)"

step "1. version"
ver="$(nice -n 10 "${ADDA_CMD[@]}" -V 2>&1 | head -n 1)"
echo "$ver"
case "$ver" in *1.5.0-alpha3*) ;; *) die "expected ADDA 1.5.0-alpha3 (master 8f550a7)" ;; esac

step "2. dry run with this binary, then its analysis"
rm -rf runs/dryrun
nice -n 10 python3 scripts/run_grid.py --dry-run --adda "$ADDA" || die "the dry run did not finish cleanly (runs/dryrun/driver.log)"
gate="$(python3 -c 'import json; g = json.load(open("runs/dryrun/validation_gate.json")); print(g["status"]); [print("  soft:", s) for s in g["soft"]]')"
echo "gate: $gate"
case "$gate" in fail*) die "the dry-run gate failed (runs/dryrun/validation_gate.json)" ;; esac
nice -n 10 "$PY" scripts/analyze.py --csv runs/dryrun/results/runs.csv --runs-dir runs/dryrun \
  --grid scripts/grid_dryrun.json --out runs/dryrun/results > /dev/null || die "the analysis of the dry run failed"
sed -n '3,4p' runs/dryrun/results/summary.md

step "3. convention check (docs/mie-reference.md)"
rm -rf runs/conv_check
nice -n 10 "${ADDA_CMD[@]}" -scat_matr both -ntheta 180 -dir runs/conv_check > /dev/null
nice -n 10 "$PY" scripts/check_adda_convention.py runs/conv_check
nice -n 10 "$PY" - runs/conv_check <<'PYEOF' || die "the convention check is outside its bounds (runs/conv_check)"
import os
import sys

import numpy as np

sys.path.insert(0, "scripts")
from check_adda_convention import exact_angles, read_crosssec, read_log  # noqa: E402
from mie_bh import mie_bh  # noqa: E402

run = sys.argv[1]
x, m = read_log(run)
_, cs = read_crosssec(run)
a = np.genfromtxt(os.path.join(run, "ampl"), names=True)
r = mie_bh(m, x, exact_angles(a["theta"]))
s1 = a["s1r"] + 1j * a["s1i"]
e_s1 = float(np.max(np.abs(s1 - r["s1"])) / np.max(np.abs(r["s1"])))
e_q = abs(cs["Qext"] / r["qext"] - 1)
print(f"bounds: |Qext/Qext_Mie - 1| = {e_q:.2e} (under 0.05); max|S1 - S1_Mie| / max|S1_Mie| = {e_s1:.2e} (under 0.1)")
sys.exit(0 if e_q < 0.05 and e_s1 < 0.1 else 1)
PYEOF

step "4. peak resident size against ADDA's memory estimate"
rm -rf runs/rss_check runs/rss_check.time
/usr/bin/time -l nice -n 10 "${ADDA_CMD[@]}" -shape sphere -lambda 6.283185307179586 -eq_rad 1 -grid 64 -m 1.05 0 \
  -iter qmr -eps 6 -init_field zero -ntheta 180 -sym auto -dir runs/rss_check > /dev/null 2> runs/rss_check.time
rss="$(awk '/maximum resident set size/ {print $1}' runs/rss_check.time)"
mem="$(sed -n 's/^Total memory usage: *\([0-9.]*\).*/\1/p' runs/rss_check/log)"
[ -n "$rss" ] && [ -n "$mem" ] || die "could not read the resident size or ADDA's memory line (runs/rss_check*)"
python3 - "$rss" "$mem" <<'PYEOF' || die "the measured resident size exceeds the driver's RAM rule"
import sys
rss = float(sys.argv[1]) / 1048576.0  # macOS /usr/bin/time -l reports bytes
mem = float(sys.argv[2])
rule = mem * 1.2 + 30.0
print(f"peak resident size {rss:.1f} MiB; ADDA's Total memory usage {mem:.1f} MB; driver's rule {rule:.1f} MiB")
sys.exit(0 if rss <= rule else 1)
PYEOF

printf '\npostbuild_check.sh: all checks passed; the grid can be launched (README.md, How to reproduce)\n'
