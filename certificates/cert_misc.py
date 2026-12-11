"""cert_misc.py -- interval certificates for the remaining numerical constants in three proofs.

Paper: Proposition S9.1 (prop:second_digit, Supplement Section S9), Theorem 3.10 (thm:main) and
Proposition 3.11 (prop:monotonicity). Listed in Supplement Table S3.

Certified inequalities (xi = 2 pi / ln 10):
  Proposition S9.1: 4(pi^2/6-1)/(xi^2 ln 10) < 0.151; |c1(g_k)| >= 0.668 for all k
     (k <= 4 from certify_output.json, k >= 5 from 1 - 3.28*2^-6); 2*0.668/sqrt(1+xi^2) > 0.459;
     0.151/0.459 <= 0.33; 1/pi + 0.33 <= 0.65; log10(10/9) > 0.0457; 4*0.65/0.0457 < 57; 29*0.035 >= 1.
  Theorem 3.10: sqrt(2(pi^2/6-1))/xi <= 0.42. The output prints this check under its older tag "Thm 1.1".
  Proposition 3.11 (k >= 5): xi^2 (k+1)(0.2k - 0.8) >= 1.8 at k = 5 (the left side increases in k);
     3.28*6/64 < 0.9.
Method: mpmath.iv interval arithmetic at 80-bit precision.
Negative controls: 4(pi^2/6-1)/(xi^2 ln 10) < 0.150 and 4*0.65/0.0457 < 56 must be rejected.

Usage:        python3 -I cert_misc.py CERTIFY_OUTPUT_JSON
Inputs:       the JSON file written by certify.py (a recorded copy is certify_output.json in this folder).
Output:       one PASS or FAIL line per check on stdout; exit status 1 on any failure.
              Recorded output: cert_misc_log.txt.
Dependencies: mpmath.
Run time:     under a second.
"""
import json
import sys

from mpmath import iv

iv.prec = 80
cert = json.load(open(sys.argv[1]))
PI = iv.pi
ALPHA = 2 * PI / iv.log(10)
ONE = iv.mpf(1)
z2 = PI ** 2 / 6 - 1
tail = 4 * z2 / (ALPHA ** 2 * iv.log(10))
c1 = {}
for k, (a, b) in cert["A_sigma"].items():
    k = int(k)
    c1[k] = iv.mpf([a, b]) * iv.sqrt(ONE + k * k * ALPHA ** 2) / 2
c1_k5 = ONE - iv.mpf("3.28") * iv.mpf(2) ** -6
Ak = 2 * iv.mpf("0.668") / iv.sqrt(ONE + ALPHA ** 2)
lb = iv.log(iv.mpf(10) / 9) / iv.log(10)
checks = {
    "tail 4(pi^2/6-1)/(alpha^2 ln10) < 0.151": tail.b < 0.151,
    "|c1(g_k)| >= 0.668, k <= 4": all(c1[k].a >= 0.668 for k in (1, 2, 3, 4)),
    "|c1(g_k)| >= 0.668, k >= 5": c1_k5.a >= 0.668,
    "2*0.668/sqrt(1+alpha^2) > 0.459": Ak.a > 0.459,
    "0.151/0.459 <= 0.33": 0.151 / 0.459 <= 0.33,
    "1/pi + 0.33 <= 0.65": (ONE / PI + iv.mpf("0.33")).b <= 0.65,
    "log10(10/9) > 0.0457": lb.a > 0.0457,
    "4*0.65/0.0457 < 57": 4 * 0.65 / 0.0457 < 57,
    "29*0.035 >= 1": 29 * 0.035 >= 1,
    "Thm 1.1: sqrt(2(pi^2/6-1))/alpha <= 0.42": (iv.sqrt(2 * z2) / ALPHA).b <= 0.42,
    "monotonicity: alpha^2*6*0.2 >= 1.8 (k=5)": (ALPHA ** 2 * 6 * iv.mpf("0.2")).a >= 1.8,
    "monotonicity: 3.28*6/64 < 0.9": 3.28 * 6 / 64 < 0.9,
}
neg = {"N9 tail < 0.150": tail.b < 0.150, "N10 4*0.65/0.0457 < 56": 4 * 0.65 / 0.0457 < 56}
print("tail in", [float(tail.a), float(tail.b)], " |c1| k=1..4 lower:", [round(float(c1[k].a), 6) for k in (1, 2, 3, 4)],
      " 2*0.668/sqrt(1+a^2):", float(Ak.a), " log10(10/9):", float(lb.a))
for k, v in checks.items():
    print(f"{k}: {'PASS' if v else 'FAIL'}")
for k, v in neg.items():
    print(f"{k}: {'REJECTED (control passes)' if not v else 'ACCEPTED (control FAILS)'}")
ok = all(checks.values()) and not any(neg.values())
print("ALL PASS" if ok else "SOME FAIL")
sys.exit(0 if ok else 1)
