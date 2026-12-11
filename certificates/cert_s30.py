"""cert_s30.py -- interval certificate for the phase bound of Corollary 3.14 at every real k >= 1, and a
sampled check of Supplement Lemma S6.2.

Paper: Corollary 3.14 (cor:phase_opposition) and Supplement Lemma S6.2 (lem:S_p2, the prime 2 dominates
delta_N). Listed in Supplement Table S3.

(1) With r = 1/p, M_p = -xi log(1 - 1/p) and F_p(v) = 1 - r + r e^{iv}, the bound of Corollary 3.14 is
    S = sum_p a_p(M_p), a_p(v) = arg F_p(v) = atan(r sin v / (1 - r + r cos v)), which equals |arg c_1(g_{J_1})|.
    S is enclosed over p <= X = 10^4 in mpmath interval arithmetic. Tail p > X: a_p(M_p) <= (pi/2)|F_p(M_p) - 1|
    <= (pi/2) r M_p <= (pi/2) xi / (p (p - 1)), summed over all integers n > X: <= pi xi / (2 X).
    The script asserts S < 1.56 < pi, that 1 - r + r cos M_p > 0 (so atan gives the principal argument), and
    that a_p'(v) > 0 on [0, M_p] (r + (1 - r) cos M_p > 0 suffices, since cos decreases on [0, pi] and M_p < pi).
    Planted fault: S < 1.559 is false and must be rejected.
(2) Floating-point sample of Lemma S6.2, which the Supplement proves analytically. For k = 1..10 (and real k
    on a grid), for sigma_k and J_k, the term t_p = log|1 + u_p| - Re u_p, u_p = (g(p)^{i xi} - 1)/p,
    satisfies |t_2| > max_{p >= 3} |t_p|.

Usage:        python3 -I cert_s30.py
Inputs:       none.
Output:       PASS or FAIL lines on stdout; exit status 1 on any failure. Recorded output: cert_s30_log.txt.
Dependencies: mpmath, numpy.
Run time:     under a second.
"""
import math
import sys

import numpy as np
from mpmath import iv, mp

mp.dps = 30
iv.dps = 30
ALPHA_I = 2 * iv.pi / iv.log(10)
X = 10_000


def primes(n):
    """Return the primes up to n (sieve of Eratosthenes)."""
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


ok = True
S = iv.mpf(0)
for p in primes(X):
    r = iv.mpf(1) / p
    M = -ALPHA_I * iv.log(1 - r)
    re = 1 - r + r * iv.cos(M)
    der = r + (1 - r) * iv.cos(M)
    if not (re.a > 0 and der.a > 0 and M.b < mp.pi):
        ok = False
        print("FAIL local condition at p =", p)
    S += iv.atan2(r * iv.sin(M), re)
tail = ALPHA_I * iv.pi / (2 * X)
S_hi = S.b + tail.b
print(f"(1) sum_p a_p(M_p): p <= {X} in {iv.nstr(S, 12)}, tail <= {iv.nstr(tail, 4)}; "
      f"S <= {iv.nstr(S_hi, 10)}")
c1 = S_hi < mp.mpf("1.56")
print("    PASS S < 1.56" if c1 else "    FAIL S < 1.56")
ok &= c1
fault = S_hi < mp.mpf("1.559")  # planted fault: the true S exceeds 1.5590, so this must be rejected
print("    FAULT S < 1.559:", "ACCEPTED (control FAILS)" if fault else "REJECTED (control passes)")
ok &= not fault

# (2) delta_N at p = 2 dominates, sigma_k and J_k
alpha = 2 * math.pi / math.log(10)
P = np.array(primes(200_000), float)


def t(gp):
    """Return t_p = log|1 + u_p| - Re u_p, u_p = (g(p)^{i xi} - 1)/p, for the array gp of g(p)."""
    u = (np.exp(1j * alpha * np.log(gp)) - 1) / P
    return np.log(np.abs(1 + u)) - u.real


bad = []
for k in list(range(1, 11)) + list(np.linspace(1, 10, 91)):
    for name, gp in (("sigma", 1 + P ** (-k)), ("J", 1 - P ** (-k))):
        tt = np.abs(t(gp))
        if not tt[0] > tt[1:].max():
            bad.append((name, k))
c2 = not bad
print("(2) sampled check of Supplement Lemma S6.2 (proved analytically): |t_2| > max_{p>=3}|t_p| for sigma_k and J_k, k = 1..10 and real k in [1, 10]:", "PASS" if c2 else f"FAIL {bad[:5]}")
ok &= c2
print("ALL PASS" if ok else "SOME FAIL")
sys.exit(0 if ok else 1)
