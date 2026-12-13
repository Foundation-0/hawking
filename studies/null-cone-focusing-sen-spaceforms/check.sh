#!/bin/sh
# Rebuild from this directory and keep generated files outside the checkout.
set -eu
cd "$(dirname "$0")"
export LC_ALL=C CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 LEAN_NUM_THREADS=1
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
trap 'exit 1' HUP INT TERM

python3 -I -B src/verify.py >"$work/python"
python3 -I -O -B src/verify.py >"$work/optimised"
python3 -I -B -W error src/verify.py >"$work/warnings"

build_verifier() {
    "${CC:-cc}" -std=c11 -Wall -Wextra -Werror src/nullcone_sen_ade_cert.c "$@"
}
build_verifier -O3 -o "$work/fast"
build_verifier -O1 -fsanitize=address,undefined -fno-sanitize-recover=all \
    -fno-omit-frame-pointer -o "$work/sanitised"
"$work/fast" >"$work/c"
ASAN_OPTIONS=halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 "$work/sanitised" >"$work/san"
for name in python optimised warnings c san; do
    cmp certificate.json "$work/$name"
done
sha256sum certificate.json
"$work/fast" --bench

export LEAN_PATH="$work"
module=NullConeSenAdeCert
source_file="lean/$module.lean"
timed_lean() {
    label=$1
    shift
    if test -x "${GNU_TIME:-/usr/bin/time}"; then
        "${GNU_TIME:-/usr/bin/time}" -v -o "$work/$label.rss" "$@"
    else
        # Minimal Linux installations can still enforce the peak memory cap.
        python3 -I -B - "$label" "$@" <<'PYTHON'
import resource
import subprocess
import sys

subprocess.run(sys.argv[2:], check=True)
rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
print(sys.argv[1], "peak RSS", rss, "KiB")
if not 0 < rss < 250*1024:
    raise SystemExit("RSS limit exceeded")
PYTHON
        return
    fi
    awk -v label="$label" '
        /Maximum resident set size/ { rss = $NF }
        END {
            print label, "peak RSS", rss, "KiB"
            if (rss <= 0 || rss >= 250*1024) exit 1
        }' "$work/$label.rss"
}
timed_lean compile lean -j1 -R lean -o "$work/$module.olean" "$source_file" >"$work/log"
cat "$work/log"
# Check each theorem by name, including helpers, against the actual compiler report.
awk '/^theorem / { print $2 }' "$source_file" | sort >"$work/names"
sed -n "s/^'NullCone\.\([[:alnum:]_]*\)' does not depend on any axioms$/\1/p" \
    "$work/log" | sort >"$work/clean"
test -s "$work/names"
cmp "$work/names" "$work/clean"
printf '%s theorems, all axiom lists empty\n' "$(wc -l <"$work/clean")"
timed_lean replay leanchecker --fresh NullConeSenAdeCert
