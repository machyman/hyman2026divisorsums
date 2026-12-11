#!/bin/bash
# test_runner_fails.sh -- plant a false inequality in a copy of the package and require check.sh to fail.
# Exit status 0 if the runner rejects the planted fault, 1 if it reports success.
HERE="$(cd "$(dirname "$0")/.." && pwd)"
WORK="$(mktemp -d)"
cp -r "$HERE/certificates" "$HERE/check.sh" "$WORK/"
sed -i 's/r11.b <= 6.634/r11.b <= 6.600/' "$WORK/certificates/cert_dn.py"
grep -q 'r11.b <= 6.600' "$WORK/certificates/cert_dn.py" || { echo 'planting failed'; exit 1; }
if bash "$WORK/check.sh" > "$WORK/log.txt" 2>&1; then
  echo 'FAIL: check.sh reported success with a false inequality planted'; exit 1
else
  echo 'PASS: check.sh rejected the planted false inequality (2 sqrt 11 <= 6.600)'; exit 0
fi
