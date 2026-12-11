"""cert_s7.py -- interval-arithmetic certificates for the numerical inequalities in the proofs of
Section 5 and of Supplement Section S7.

Paper: Lemma 5.4 (lem:dioph), Proposition 5.3 (prop:dn_twosided), Corollary 5.5 (cor:dn_power) and
Proposition 5.6 (prop:nkd); Supplement Lemmas S7.3 (lem:S_G) and S7.5 (lem:S_dioph2); and the partial
quotients a_1, ..., a_40 of log10 2 printed in Supplement Section S7. Listed in Supplement Table S3.

Printed tags: the check names keep older statement numbers. L6.6 is Lemma 5.4, P6.5 is Proposition 5.3,
C6.7 is Corollary 5.5, P6.8 is Proposition 5.6, S7.3a and S7.3b are Lemma S7.3, and S7.5 is Lemma S7.5.

Method: every quantity is an mpmath.iv interval (outward rounding, 100-bit precision). Prime sums run over
p <= X = 10^6 in intervals; the tail over p > X is bounded by the corresponding sum over all n > X:
  sum_{p>X} 1/(p(p-1)) <= 1/X,   sum_{p>X} 1/(p-1)^2 <= 1/(X-1),   prod_{p>X}(1-2/p^2) >= 1 - 2/(X-1).
Each statement prints its interval and PASS or FAIL. Planted faults (tightened constants) must be rejected;
they show that the checks can fail. The integral bounds of Supplement Lemma S7.4 are proved in the text
by comparing derivatives and need no certificate.

Usage:        python3 -I cert_s7.py
Inputs:       none.
Output:       one line per check and the partial quotients on stdout; exit status 1 on any failure.
              Recorded output: cert_s7_log.txt.
Dependencies: mpmath, numpy.
Run time:     about 6 seconds.
"""
import sys

import mpmath
import numpy as np
from mpmath import iv

iv.prec = 100
X = 10**6
sv = np.ones(X + 1, dtype=bool)
sv[:2] = False
for i in range(2, int(X**0.5) + 1):
    if sv[i]:
        sv[i * i::i] = False
PR = [int(p) for p in np.nonzero(sv)[0]]

one = iv.mpf(1)
pi = iv.pi
alpha = 2 * pi / iv.log(10)
euler = iv.mpf([0.5772156649015328606065, 0.5772156649015328606066])
results = []


def check(name, ok, val):
    """Record a named check and print PASS or FAIL with its value."""
    results.append((name, bool(ok)))
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {val}")


def lt(a, b):   # certified a < b
    """Return True if a < b holds for every point of the two intervals."""
    return iv.mpf(a).b < iv.mpf(b).a


def le(a, b):
    """Return True if a <= b holds for every point of the two intervals."""
    return iv.mpf(a).b <= iv.mpf(b).a


# ---------------- prime sums and products (Lemma S7.3) ----------------
s1 = iv.mpf(0)
s2 = iv.mpf(0)
lp = iv.mpf(0)            # log prod (1 - 2/p^2) over p <= X
for p in PR:
    P = iv.mpf(p)
    lp += iv.log(1 - 2 / P**2)
    if p >= 3:
        s1 += 1 / (P * (P - 1))
        s2 += 1 / (P - 1) ** 2
s1u = s1 + iv.mpf([0, 1.0 / X])
s2u = s2 + iv.mpf([0, 1.0 / (X - 1)])
Pi2 = iv.exp(lp) * iv.mpf([1 - 2.0 / (X - 1), 1])
check("S7.3a  sum_{p>=3} 1/(p(p-1)) < 0.27316", lt(s1u, 0.27316), s1u)
check("S7.3a  sum_{p>=3} 1/(p-1)^2 < 0.37507", lt(s2u, 0.37507), s2u)
e3 = iv.exp(iv.mpf(0.27316) + iv.mpf(0.37507))
check("S7.3a  exp(0.27316 + 0.37507) < 1.9122", lt(e3, 1.9122), e3)


def f2(r):
    """Interval value of 2^-r ((5/4 + r)^(1/2) + 1/2), the function maximized in Lemma S7.3."""
    return iv.mpf(2) ** (-r) * (iv.sqrt(iv.mpf(5) / 4 + r) + iv.mpf(1) / 2)


def max_bound(f, lo, hi, thr, n0=400, depth=12):
    """Certify max_{[lo,hi]} f < thr by adaptive interval subdivision; return (ok, worst upper end)."""
    stack = [(lo + (hi - lo) * i / n0, lo + (hi - lo) * (i + 1) / n0, 0) for i in range(n0)]
    worst = -1e9
    while stack:
        a, b, d = stack.pop()
        v = f(iv.mpf([a, b]))
        if v.b < thr:
            worst = max(worst, float(v.b))
            continue
        if d >= depth:
            return False, float(v.b)
        m = (a + b) / 2
        stack += [(a, m, d + 1), (m, b, d + 1)]
    return True, worst


ok, w = max_bound(f2, -1.0, 1.0, 2.0413)
check("S7.3a  max_{r in [-1,1]} 2^-r((5/4+r)^(1/2)+1/2) <= 2.0413", ok, w)
check("S7.3a  1.9122 * 2.0413 <= 3.91", le(iv.mpf(1.9122) * iv.mpf(2.0413), 3.91), iv.mpf(1.9122) * iv.mpf(2.0413))
eg = iv.exp(euler + pi**2 / 12)
check("S7.3a  exp(gamma + pi^2/12) < 4.06", lt(eg, 4.06), eg)
check("S7.3a  3.91 * 4.06 <= 15.9 (C_c)", le(iv.mpf(3.91) * iv.mpf(4.06), 15.9), iv.mpf(3.91) * iv.mpf(4.06))
check("S7.3b  Pi_2 = prod_p (1 - 2/p^2) > 0.3226", lt(0.3226, Pi2), Pi2)


# ---------------- series used in Lemma 5.4 and Lemma S7.5 ----------------
def ser(fn, J=12):
    """Sum fn(j) for j = 0, ..., J-1 in interval arithmetic."""
    s = iv.mpf(0)
    for j in range(J):
        s += fn(j)
    return s


T = ser(lambda j: iv.mpf(2) ** j * iv.exp(-iv.mpf(4) ** j))
T += iv.mpf([0, 1e-300])                       # terms j >= 12 are below 2^13 e^{-4^12}
U = ser(lambda j: iv.mpf(4) ** j * iv.exp(-iv.mpf(4) ** j)) + iv.mpf([0, 1e-300])
V = ser(lambda j: iv.mpf(2) ** j * iv.exp(-(iv.mpf(4) ** j - 1))) + iv.mpf([0, 1e-300])
r = iv.sqrt(pi) / 2
check("L6.6   1 + sqrt(pi)/2 <= 1.887", le(1 + r, 1.887), 1 + r)
check("L6.6   4 sum_j 2^j e^{-4^j} < 1.62", lt(4 * T, 1.62), 4 * T)
check("L6.6   3.774 sum_j 2^j e^{-4^j} < 1.53", lt(iv.mpf(3.774) * T, 1.53), iv.mpf(3.774) * T)
check("L6.6   2 * 1.887 <= 3.774", le(2 * iv.mpf(1.887), 3.774), 2 * iv.mpf(1.887))
check("L6.6   8 + 1.62 + 1.53 < 11.2", lt(iv.mpf(8) + iv.mpf(1.62) + iv.mpf(1.53), 11.2), iv.mpf(11.15))
check("S7.5   3 sum_j 2^j e^{-(4^j - 1)} < 3.3", lt(3 * V, 3.3), 3 * V)
check("S7.5   sum_j 2^j e^{-4^j} < 0.41 (K_1 <= 2.41)", lt(T, 0.41), T)
check("S7.5   sum_i 4^i e^{-4^i} < 0.4412", lt(U, 0.4412), U)
check("S7.5   4 * 3.3 = 13.2 and 13.2 * 0.4412 < 5.83", lt(iv.mpf(13.2) * iv.mpf(0.4412), 5.83), iv.mpf(13.2) * iv.mpf(0.4412))
c75 = (iv.mpf(5.83) + 24 * iv.mpf(2.41)) / 8
check("S7.5   (5.83 + 24 * 2.41)/8 < 7.96", lt(c75, 7.96), c75)

# ---------------- Proposition 5.3 ----------------
c4 = 4 * iv.mpf(15.9) / pi
check("P6.5   (4/pi) C_c < 20.3", lt(c4, 20.3), c4)
c22 = (6 + iv.mpf(20.3) * (iv.mpf(11.2) + 2 * iv.sqrt(pi))) / iv.sqrt(8)
check("P6.5   (6 + 20.3(11.2 + 2 sqrt(pi)))/sqrt(8) < 108", lt(c22, 108), c22)
c3 = 6 + iv.mpf(20.3) * iv.mpf(11.2) * iv.mpf(1.5)
check("P6.5   6 + 20.3*11.2*1.5 < 350", lt(c3, 350), c3)
c23 = iv.mpf(0.3226) / (2 * iv.sqrt(pi))
check("P6.5   Pi_2/(2 sqrt(pi)) > 0.0910 (with Pi_2 > 0.3226)", lt(0.0910, c23), c23)
lo1 = iv.mpf(0.0910) * iv.exp(-2 * pi**2)
check("P6.5   0.0910 e^{-2 pi^2} > 2.43e-10", lt(2.43e-10, lo1), lo1)
lo2 = iv.mpf(0.0910) * iv.exp(-one)
check("P6.5   0.0910 e^{-1} > 0.033", lt(0.033, lo2), lo2)
lo3 = iv.mpf(0.033) * iv.sqrt(iv.mpf(0.9)) / (pi * iv.sqrt(2))
check("P6.5   0.033 sqrt(0.9)/(pi sqrt 2) > 0.007", lt(0.007, lo3), lo3)

# ---------------- Corollary 5.5 ----------------
C1 = iv.e * iv.mpf(30) ** 5 * iv.mpf(2) ** iv.mpf(3.5)
check("C6.7   e 30^5 2^3.5 < 7.48e8 (and < 2^32)", lt(C1, 7.48e8) and lt(C1, 2**32), C1)
C = C1 * iv.log(2) * iv.log(10)
check("C6.7   C_1(2) log2 log10 < 1.1937e9 (C_1(2) = e 30^5 2^3.5)", lt(C, 1.1937e9), C)
check("C6.7   2 * 1.1937e9 + 1 <= 2.4e9", le(2 * iv.mpf(1.1937e9) + 1, 2.4e9), 2 * iv.mpf(1.1937e9) + 1)
th = iv.log(2) / iv.log(10)
check("C6.7   ||theta|| >= 0.301 and ||2 theta|| >= 0.301", le(0.301, th) and le(0.301, 1 - 2 * th), (th, 1 - 2 * th))
mu = iv.mpf(2.4e9)
g1 = (iv.mpf(0.3) * iv.sqrt(8)) ** (-1 / mu)
check("C6.7   (0.3 sqrt 8)^(-1/mu) < 1.001", lt(g1, 1.001), g1)
check("C6.7   L >= 1/(0.3^2 * 8) = 1.389 < 1.39", lt(1 / (iv.mpf(0.09) * 8), 1.39), 1 / (iv.mpf(0.09) * 8))
check("C6.7   6 + 20.3 * 11.2 <= 234", le(6 + iv.mpf(20.3) * iv.mpf(11.2), 234), 6 + iv.mpf(20.3) * iv.mpf(11.2))
check("C6.7   2 * 234 * 1.001 < 470", lt(2 * 234 * iv.mpf(1.001), 470), 2 * 234 * iv.mpf(1.001))
check("C6.7   1/(2 mu) > 2e-10", lt(2e-10, 1 / (2 * mu)), 1 / (2 * mu))
wu = 1 / (2 * iv.mpf(15.3577))
check("C6.7   1/(2 * 15.3577) > 0.03255", lt(0.03255, wu), wu)

# ---------------- Proposition 5.6 ----------------
s = iv.sqrt(1 + alpha**2)
check("P6.8   sqrt(1 + alpha^2) < 2.9063", lt(s, 2.9063), s)
check("P6.8   1 + 2 pi alpha < 18.2", lt(1 + 2 * pi * alpha, 18.2), 1 + 2 * pi * alpha)
check("P6.8   2.9063 * 2 pi < 18.3", lt(iv.mpf(2.9063) * 2 * pi, 18.3), iv.mpf(2.9063) * 2 * pi)
eh = iv.exp(-one / 2)
a1 = iv.mpf(0.94) * iv.mpf(0.3226) * eh / (2 * iv.sqrt(pi) * iv.mpf(2.9063))
check("P6.8   0.94 Pi_2 e^{-1/2}/(2 sqrt(pi) 2.9063) > 0.0178", lt(0.0178, a1), a1)
a2 = iv.mpf(0.0178) / (4 * pi**2)
check("P6.8   0.0178/(4 pi^2) > 4.5e-4", lt(4.5e-4, a2), a2)
a3 = iv.mpf(0.3226) * eh / (2 * iv.mpf(2.9063) * 4 * pi**2)
check("P6.8   Pi_2 e^{-1/2}/(2 * 2.9063 * 4 pi^2) > 8.5e-4", lt(8.5e-4, a3), a3)
a4 = 4 * iv.mpf(15.9) / (pi * alpha) * iv.mpf(7.96)
check("P6.8   (4 C_c/(pi alpha)) * 7.96 < 60", lt(a4, 60), a4)
a5 = iv.mpf(0.0178) / (32 * pi**2)
check("P6.8   converse constant 0.0178/(32 pi^2) > 0", lt(0, a5), a5)

# ---------------- partial quotients of log10 2 ----------------
iv.prec = 400
x = iv.log(2) / iv.log(10)
aq = []
for _ in range(40):
    x = 1 / x
    fl = int(mpmath.floor(x.a))
    if int(mpmath.floor(x.b)) != fl:
        break
    aq.append(fl)
    x = x - fl
expect = [3, 3, 9, 2, 2, 4, 6, 2, 1, 1, 3, 1, 18, 1, 6, 1, 2, 1, 1, 4, 1, 42, 6, 1, 4, 2, 3, 1, 2, 6,
          1, 3, 4, 1, 8, 1, 4, 1, 2, 2]
q = [1, aq[0]]
for a in aq[1:13]:
    q.append(a * q[-1] + q[-2])
check("S7.2   partial quotients a_1..a_40 of log10 2 as printed", aq == expect, aq)
check("S7.2   q_13 = 6 107 016 and max(a_1..a_12) = 9", q[13] == 6107016 and max(aq[:12]) == 9, (q[13], max(aq[:12])))
iv.prec = 100

# ---------------- planted faults (must be REJECTED) ----------------
print("--- planted faults ---")
faults = [
    ("F1 sum 1/(p(p-1)) < 0.27315", lt(s1u, 0.27315)),
    ("F2 Pi_2 > 0.3227", lt(0.3227, Pi2)),
    ("F3 max f2 <= 2.0410", max_bound(f2, -1.0, 1.0, 2.0410)[0]),
    ("F4 sum 4^i e^{-4^i} < 0.4411", lt(U, 0.4411)),
    ("F5 sqrt(1+alpha^2) < 2.9062", lt(s, 2.9062)),
    ("F6 0.0910 e^{-2pi^2} > 2.44e-10", lt(2.44e-10, lo1)),
]
nf = 0
for name, passed in faults:
    print(f"{'REJECTED (control passes)' if not passed else 'ACCEPTED (CONTROL FAILS)'}  {name}")
    nf += passed
allok = all(o for _, o in results) and nf == 0
print("ALL PASS" if allok else "FAILURES PRESENT")
sys.exit(0 if allok else 1)
