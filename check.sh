#!/bin/bash
# check.sh -- run the six interval-arithmetic certificates named in the paper (folder certificates/).
# Prints PASS or FAIL for each and exits with status 1 if any fails. Each certificate also runs planted
# faults (tightened constants that are false) and fails unless it rejects them.
# Usage: bash check.sh        (Python 3 with NumPy, SciPy and mpmath; see requirements.txt)
# Logs: written to a fresh temporary folder, named on the last line.
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT="$(mktemp -d)"
cd "$HERE/certificates" || exit 2
fail=0
run() {
  name=$1; shift
  if python3 -I "$@" > "$OUT/$name.log" 2>&1; then
    echo "PASS $name"
  else
    echo "FAIL $name"
    fail=1
  fi
}
run certify certify.py "$OUT/certify_output.json"
run cert_dn cert_dn.py
if [ -s "$OUT/certify_output.json" ]; then
  run cert_misc cert_misc.py "$OUT/certify_output.json"
else
  echo "FAIL cert_misc (certify.py wrote no output)"
  fail=1
fi
run cert_s7 cert_s7.py
run cert_s29 cert_s29.py
run cert_s30 cert_s30.py
if [ "$fail" -eq 0 ]; then
  echo "ALL CERTIFICATES PASSED"
else
  echo "SOME CERTIFICATES FAILED"
fi
echo "logs: $OUT"
exit "$fail"
