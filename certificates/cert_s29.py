"""cert_s29.py -- interval certificates for the numerical constants in five proofs.

Paper: Lemma 5.7 (lem:dioph3), Theorem 3.8(e) (thm:rotating), Theorem 4.1 (thm:nps), Theorem 6.1
(thm:limit0, the case l = 1) and Theorem C (thm:C). Listed in Supplement Table S3. Each check is printed
with the LaTeX label of its statement, because labels do not change between versions of the paper.

Method: mpmath.iv interval arithmetic at 100-bit precision with outward rounding. Each check prints PASS or
FAIL. Then planted faults (the same inequalities with tightened, false constants) must FAIL.

Usage:        python3 -I cert_s29.py
Inputs:       none.
Output:       one line per check on stdout; exit status 1 if any real check fails or any planted fault
              passes. Recorded output: cert_s29_log.txt.
Dependencies: mpmath.
Run time:     about a second.
"""
import sys

import mpmath
from mpmath import iv

iv.prec = 100
ok = True
results = []


def check(name, cond_iv_upper_lt=None, value=None, bound=None, kind="lt"):
    """kind 'lt': certify value < bound (value.b < bound); 'gt': certify value > bound (value.a > bound)."""
    v = value
    if kind == "lt":
        passed = v.b < bound
    else:
        passed = v.a > bound
    results.append((name, passed, v))
    return passed


def S0(n_terms=12):
    """Enclose sum_{j >= 0} e^{-j^2}: the first n_terms terms plus a bound on the rest."""
    s = iv.mpf(0)
    for j in range(n_terms):
        s += iv.exp(-iv.mpf(j) ** 2)
    # tail j >= n_terms: sum e^{-j^2} <= e^{-n^2} / (1 - e^{-(2n+1)})
    n = iv.mpf(n_terms)
    tail = iv.exp(-n ** 2) / (1 - iv.exp(-(2 * n + 1)))
    return s + iv.mpf([0, tail.b])


def T4(n_terms=8):
    """Enclose sum_{i >= 0} 4^i e^{-4^i}: the first n_terms terms plus a bound on the rest."""
    s = iv.mpf(0)
    for i in range(n_terms):
        x = iv.mpf(4) ** i
        s += x * iv.exp(-x)
    # tail i >= n_terms: terms 4^i e^{-4^i} decrease faster than geometric ratio 1/2 once 4^i >= 2
    x = iv.mpf(4) ** n_terms
    tail = 2 * x * iv.exp(-x)
    return s + iv.mpf([0, tail.b])


pi = iv.pi
alpha = 2 * pi / iv.log(10)
s0 = S0()
t4 = T4()
c1 = 2 * s0
blocks_beyond = c1 * pi ** 2 / 6
top = c1 * 4
low = c1 * 4 * iv.mpf("0.442")

real = [
    ("lem:dioph3  sum_{j>=0} e^{-j^2} < 1.3864", s0, 1.3864, "lt"),
    ("lem:dioph3  2 sum e^{-j^2} < 2.773", c1, 2.773, "lt"),
    ("lem:dioph3  sum_i 4^i e^{-4^i} < 0.442", t4, 0.442, "lt"),
    ("lem:dioph3  2.773 pi^2/6 < 4.57 (blocks h > Q)", iv.mpf("2.773") * pi ** 2 / 6, 4.57, "lt"),
    ("lem:dioph3  2.773*4 < 11.1 (top dyadic piece)", iv.mpf("2.773") * 4, 11.1, "lt"),
    ("lem:dioph3  2.773*4*0.442 < 5.0 (lower dyadic pieces)", iv.mpf("2.773") * 4 * iv.mpf("0.442"), 5.0, "lt"),
    ("lem:dioph3  4.57 + 11.1 + 5.0 < 21", iv.mpf("4.57") + iv.mpf("11.1") + iv.mpf("5.0"), 21, "lt"),
    ("thm:rotating(e)  max q_delta at delta = ln 10, which is (10/9) ln 10, < 2.56", iv.log(10) * iv.exp(iv.log(10)) / (iv.exp(iv.log(10)) - 1), 2.56, "lt"),
    ("thm:nps  1 - cos(pi/4) > 0.29", 1 - iv.cos(pi / 4), 0.29, "gt"),
    ("thm:limit0 (l=1)  1 + cos(alpha log 2)/2 - 1/2 > 0.34", 1 + iv.cos(alpha * iv.log(2)) / 2 - iv.mpf("0.5"), 0.34, "gt"),
    ("thm:limit0 (l=1)  alpha log 2 < pi", alpha * iv.log(2) - pi, 0, "lt"),
    ("thm:C  1/14.5640221 > 0.0686", 1 / iv.mpf("14.5640221"), 0.0686, "gt"),
    ("thm:C  1/(2*14.5640221) > 0.0343", 1 / (2 * iv.mpf("14.5640221")), 0.0343, "gt"),
    ("thm:constant_prime(iv)  1/135.898431 > 0.00735", 1 / iv.mpf("135.898431"), 0.00735, "gt"),
    ("thm:D  beta = 1 - cos(2 pi log10 2) in (1.3151, 1.3152)", 1 - iv.cos(2 * pi * iv.log(2) / iv.log(10)), 1.3151, "gt"),
    ("thm:D  beta < 1.3152", 1 - iv.cos(2 * pi * iv.log(2) / iv.log(10)), 1.3152, "lt"),
]
for name, v, b, kind in real:
    p = check(name, value=v, bound=b, kind=kind)
    ok &= p
    print(f"{'PASS' if p else 'FAIL'}  {name}   [{mpmath.nstr(v.a, 12)}, {mpmath.nstr(v.b, 12)}]")

faults = [
    ("FAULT lem:dioph3 sum e^{-j^2} < 1.3862", s0, 1.3862, "lt"),
    ("FAULT lem:dioph3 sum 4^i e^{-4^i} < 0.441", t4, 0.441, "lt"),
    ("FAULT thm:nps 1 - cos(pi/4) > 0.293", 1 - iv.cos(pi / 4), 0.293, "gt"),
    ("FAULT thm:limit0 bound > 0.343", 1 + iv.cos(alpha * iv.log(2)) / 2 - iv.mpf("0.5"), 0.343, "gt"),
    ("FAULT thm:C 1/14.5640221 > 0.0687", 1 / iv.mpf("14.5640221"), 0.0687, "gt"),
]
rej = 0
for name, v, b, kind in faults:
    p = check(name, value=v, bound=b, kind=kind)
    print(f"{'ACCEPTED (bad)' if p else 'rejected'}  {name}")
    if p:
        ok = False
    else:
        rej += 1
n_pass = sum(1 for n, p, _ in results[:len(real)] if p)
print(f"{n_pass}/{len(real)} PASS, {rej}/{len(faults)} planted faults rejected")
sys.exit(0 if ok else 1)
