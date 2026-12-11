"""cert_dn.py -- interval certificate for the numerical constants in the proof of Proposition 5.2.

Paper: Proposition 5.2 (prop:dn_discrepancy), the discrepancy of d(n). Listed in Supplement Table S3.

Certified inequalities:
  1 - P(2) > 0.5477,  0.5477 - 2/11 > 0.3658,  2 sqrt(11) <= 6.634,  and pi(N) <= N/2 for N >= 8.
  P(s) is the prime zeta function. The last inequality is checked directly up to 10^6; for N > 10^6
  it holds because every prime above 2 is odd and 1 and 9 are not prime.
Method: mpmath.iv interval arithmetic at 80-bit precision. P(2) is summed over the primes p <= X = 10^5,
  and the omitted primes are bounded by sum_{n > X} n^-2 < 1/X.
Negative controls: the planted false claims 1 - P(2) > 0.548 and 2 sqrt(11) <= 6.633 must be rejected.

Usage:        python3 -I cert_dn.py
Inputs:       none.
Output:       one PASS or FAIL line per check on stdout; exit status 1 if any check fails or any planted
              false claim passes. Recorded output: cert_dn_log.txt.
Dependencies: mpmath, numpy.
Run time:     under a second.
"""
import sys

import numpy as np
from mpmath import iv

iv.prec = 80
X = 100_000
s = np.ones(X + 1, dtype=bool)
s[:2] = False
for i in range(2, int(X ** 0.5) + 1):
    if s[i]:
        s[i * i::i] = False
P2 = iv.mpf(0)
for p in np.nonzero(s)[0]:
    P2 += iv.mpf(int(p)) ** -2
P2 += iv.mpf([0, 1.0 / X])                       # sum_{n > X} n^-2 < 1/X
sq = 1 - P2
r11 = 2 * iv.sqrt(iv.mpf(11))
c = iv.mpf("0.5477") - iv.mpf(2) / 11
S = np.ones(1_000_001, dtype=bool)
S[:2] = False
for i in range(2, 1001):
    if S[i]:
        S[i * i::i] = False
pi = np.cumsum(S)
n = np.arange(len(pi))
pi_ok = bool(np.all(pi[8:] <= n[8:] / 2))
checks = {"1-P(2) > 0.5477": sq.a > 0.5477, "0.5477-2/11 > 0.3658": c.a > 0.3658,
          "2 sqrt(11) <= 6.634": r11.b <= 6.634, "pi(N) <= N/2, 8 <= N <= 1e6": pi_ok}
neg = {"N7 1-P(2) > 0.548": sq.a > 0.548, "N8 2 sqrt(11) <= 6.633": r11.b <= 6.633}
print("1-P(2) in", [float(sq.a), float(sq.b)], " 2 sqrt 11 in", [float(r11.a), float(r11.b)],
      " 0.5477-2/11 in", [float(c.a), float(c.b)])
for k, v in checks.items():
    print(f"{k}: {'PASS' if v else 'FAIL'}")
for k, v in neg.items():
    print(f"{k}: {'REJECTED (control passes)' if not v else 'ACCEPTED (control FAILS)'}")
ok = all(checks.values()) and not any(neg.values())
print("ALL PASS" if ok else "SOME FAIL")
sys.exit(0 if ok else 1)
