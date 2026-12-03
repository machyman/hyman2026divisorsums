#!/bin/bash
# check.sh -- run every interval-arithmetic certificate and the independent checks named in the paper.
# Exit status 0 only if all of them exit 0 (each certificate also rejects its planted faults).
# Usage: bash check.sh        (Python 3 with NumPy, SciPy and mpmath; see requirements.txt)
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT="$(mktemp -d)"
cd "$HERE/certificates"
python3 -I certify.py "$OUT/certify_output.json"
python3 -I cert_dn.py
python3 -I cert_misc.py "$OUT/certify_output.json"
python3 -I cert_s7.py
python3 -I cert_s29.py
python3 -I cert_s30.py
echo "ALL CERTIFICATES PASSED"
