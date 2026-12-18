#!/usr/bin/env bash
# Build the sequential ADDA used by this project from a clean checkout of the recorded commit.
#
# Installs nothing. It needs, already present: git, Homebrew GNU make 4.x (gmake), gcc-16 and gfortran-16
# (Homebrew gcc 16.2.0) and FFTW3 (Homebrew fftw). Output: bin/adda and bin/BUILD_INFO.txt.
#
# Usage: scripts/build_adda.sh            (2 parallel compile jobs at nice 10)
#        JOBS=1 scripts/build_adda.sh     (serial)
set -euo pipefail

ADDA_REPO="https://github.com/adda-team/adda"
# master on 2026-03-30 (git describe: v1.4.0-117-g8f550a7, version string 1.5.0-alpha3). The v1.4.0 release is not
# used: it predates the analytic igt_so of PR #299 that issue #305 refers to, and it does not compile with gcc >= 10.
ADDA_COMMIT="8f550a7786bd4cff5abf3cb2f2180690a08e1157"

P="$(cd "$(dirname "$0")/.." && pwd)"
SRC="$P/vendor/adda"
JOBS="${JOBS:-2}"
BREW="${HOMEBREW_PREFIX:-/opt/homebrew}"
FFTW="$BREW/opt/fftw"
CC_BIN="gcc-16"
FC_BIN="gfortran-16"
CXX_BIN="g++-16"
MAKE_BIN="gmake"

die() { echo "build_adda.sh: $*" >&2; exit 1; }

for tool in git "$MAKE_BIN" "$CC_BIN" "$FC_BIN" "$CXX_BIN"; do
  command -v "$tool" >/dev/null 2>&1 || die "'$tool' not found (this script installs nothing)"
done
[ -f "$FFTW/include/fftw3.h" ] && [ -e "$FFTW/lib/libfftw3.dylib" ] || die "FFTW3 not found under $FFTW"
# src/Makefile appends -j8 to MAKEFLAGS. GNU make 3.81 (/usr/bin/make on macOS) then runs the sub-make with an unlimited
# job count whatever -j is given; GNU make 4.x honours the command-line -j.
"$MAKE_BIN" --version | head -n 1 | grep -Eq '^GNU Make [4-9]\.' || die "'$MAKE_BIN' must be GNU make 4 or newer"

# The ADDA Makefile also reads these from the environment; clear them so the build depends only on this script.
unset CFLAGS FFLAGS CPPFLAGS LDFLAGS LDLIBS OPTIONS EXTRA_FLAGS COMPILER FORT_LIB_PATH FFTW3_INC_PATH FFTW3_LIB_PATH \
  CPATH LIBRARY_PATH MAKEFLAGS

if [ ! -d "$SRC/.git" ]; then
  mkdir -p "$P/vendor"
  git clone --quiet "$ADDA_REPO" "$SRC"
fi
if ! git -C "$SRC" cat-file -e "$ADDA_COMMIT^{commit}" 2>/dev/null; then
  git -C "$SRC" fetch --quiet origin
fi
[ -z "$(git -C "$SRC" status --porcelain --untracked-files=no)" ] || die "$SRC has local modifications"
git -C "$SRC" checkout --quiet --detach "$ADDA_COMMIT"

cd "$SRC/src"
# cleanseq removes only the objects, option stamps and binary in src/seq, so every source is recompiled.
"$MAKE_BIN" --no-print-directory cleanseq >/dev/null
# Release mode as the Makefile sets it: -Ofast -std=c99, compiler warnings off (-w). Fortran sources stay enabled
# because '-int igt' (and Bessel beams) need them. Linking goes through gcc-16, which finds its own libgfortran.
nice -n 10 "$MAKE_BIN" -j"$JOBS" seq OPTIONS= \
  CC="$CC_BIN" CF="$FC_BIN" CCPP="$CXX_BIN" \
  FFTW3_INC_PATH="$FFTW/include" FFTW3_LIB_PATH="$FFTW/lib"

mkdir -p "$P/bin"
cp seq/adda "$P/bin/adda"
{
  echo "built:    $(date -u '+%Y-%m-%d %H:%M UTC')"
  echo "source:   $ADDA_REPO @ $ADDA_COMMIT ($(git -C "$SRC" describe --tags --long))"
  echo "make:     $("$MAKE_BIN" --version | head -n 1), -j$JOBS, nice 10"
  echo "cc:       $("$CC_BIN" --version | head -n 1)"
  echo "fortran:  $("$FC_BIN" --version | head -n 1)"
  echo "fftw:     $(readlink "$FFTW" || echo "$FFTW")"
  # The Makefile writes these stamps with 'echo -n', which macOS /bin/sh prints literally as '-n '.
  echo "c flags:  $(sed 's/^-n //' seq/.copts)"
  echo "f flags:  $(sed 's/^-n //' seq/.fopts)"
  echo "link:     $(sed 's/^-n //' seq/.ldopts)"
} > "$P/bin/BUILD_INFO.txt"
"$P/bin/adda" -V
echo "build_adda.sh: bin/adda ready; details in bin/BUILD_INFO.txt"
