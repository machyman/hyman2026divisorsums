"""cert_A1_iv.py -- interval-arithmetic enclosure of A^(1) in Proposition 6.3.

Paper: Proposition 6.3 (prop:limit0_first), proved in Supplement Section S11; named in the Data and Code
Availability statement.

A^(1) = (i t/2) [ z*gamma - sum_p log p * D_p ],  D_p = T_p/S_p - z/(p-1),  t = 2*pi/ln 10, z = 2^{it},
S_p = sum_{a>=0} (a+1)^{it} p^{-a},  T_p = sum_{a>=0} a (a+1)^{it} p^{-a}.

Method (all arithmetic in mpmath.iv, outward rounded):
1. Primes p <= X: S_p and T_p are summed to a = A_p, and the omitted tails are added as intervals
   [-e, e] to the real and imaginary parts, with e = x^{A+1}/(1-x) for S and (A+1) x^{A+1}/(1-x)^2 for T, x = 1/p.
2. Primes p > X: with x = 1/p, D_p = sum_{j>=2} d_j x^j, where d_2 = 2*3^{it} - z^2 - z and |d_j| <= 2^j
   (the coefficients q_j of T/S satisfy q_j = j w_j - sum_{a=1}^{j} w_a q_{j-a}, so |q_j| <= 2^j - 1 by induction,
   and d_j = q_j - z). Hence D_p = d_2 /(p^2 - 1) + R_p with |R_p| <= (8/(1-2x) + 4/(1-x)) x^3.
   sum_{p>X} log p/(p^2-1) = -zeta'(2)/zeta(2) - sum_{p<=X} log p/(p^2-1), where -zeta'(2) = sum_{n>=2} log n/n^2
   is bracketed by its partial sum to M plus the integral bounds [(log(M+1)+1)/(M+1), (log M + 1)/M] for the tail
   (log t/t^2 decreases for t >= 2), and zeta(2) = pi^2/6.
   sum_{p>X} log p/p^3 <= 3 log 4 /(2 X^2), from theta(x) < x log 4 and partial summation.

Usage:        python3 -I cert_A1_iv.py [X] [M]        (default X = 2e5)
Output:       the enclosure of A^(1) on stdout. Exit status 0 if the enclosure lies within 2.2e-8 of the printed
              centre -1.2672368 + 1.3719147i (the bound stated in Proposition 6.3). A coarser run (for example
              X = 100000) gives an inconclusive enclosure and exits 1. Recorded output: cert_A1_iv_log.txt.
Dependencies: mpmath, numpy.
Run time:     about 12 seconds.
"""
import math
import sys

import numpy as np
from mpmath import iv

X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 200_000
M = int(float(sys.argv[2])) if len(sys.argv) > 2 else 200_000
iv.dps = 30

sv = np.ones(X + 1, dtype=bool)
sv[:2] = False
for i in range(2, int(X ** 0.5) + 1):
    if sv[i]:
        sv[i * i::i] = False
P = [int(p) for p in np.nonzero(sv)[0]]

t = 2 * iv.pi / iv.log(10)
zr, zi = iv.cos(t * iv.log(2)), iv.sin(t * iv.log(2))
w2r, w2i = iv.cos(t * iv.log(3)), iv.sin(t * iv.log(3))
AMAX = 120
wr = [iv.cos(t * iv.log(a + 1)) for a in range(AMAX + 1)]
wi = [iv.sin(t * iv.log(a + 1)) for a in range(AMAX + 1)]


def pm(e):
    """Return the interval [-e, e]; for an interval e, use its upper end."""
    return iv.mpf([-e, e]) if not isinstance(e, iv.mpf) else iv.mpf([-e.b, e.b])


sum_r = iv.mpf(0)
sum_i = iv.mpf(0)
sum_l = iv.mpf(0)  # sum_{p<=X} log p/(p^2-1)
for p in P:
    x = iv.mpf(1) / p
    A = min(AMAX, max(4, math.ceil(36 / math.log10(p))))
    Sr, Si, Tr, Ti = iv.mpf(0), iv.mpf(0), iv.mpf(0), iv.mpf(0)
    xa = iv.mpf(1)
    for a in range(A + 1):
        Sr += wr[a] * xa
        Si += wi[a] * xa
        Tr += a * wr[a] * xa
        Ti += a * wi[a] * xa
        xa = xa * x
    eS = xa / (1 - x)
    eT = (A + 1) * xa / (1 - x) ** 2
    Sr += pm(eS)
    Si += pm(eS)
    Tr += pm(eT)
    Ti += pm(eT)
    den = Sr * Sr + Si * Si
    Qr = (Tr * Sr + Ti * Si) / den
    Qi = (Ti * Sr - Tr * Si) / den
    lp = iv.log(p)
    sum_r += lp * (Qr - zr / (p - 1))
    sum_i += lp * (Qi - zi / (p - 1))
    sum_l += lp / (iv.mpf(p) ** 2 - 1)

# -zeta'(2) bracket
part = iv.mpf(0)
for n in range(2, M + 1):
    part += iv.log(n) / iv.mpf(n) ** 2
tail_lo = (iv.log(M + 1) + 1) / (M + 1)
tail_hi = (iv.log(M) + 1) / M
mzp2 = part + iv.mpf([tail_lo.a, tail_hi.b])
L_tail = mzp2 / (iv.pi ** 2 / 6) - sum_l  # sum_{p>X} log p/(p^2-1)

d2r = 2 * w2r - (zr * zr - zi * zi) - zr
d2i = 2 * w2i - (2 * zr * zi) - zi
xX = iv.mpf(1) / X
cR = 8 / (1 - 2 * xX) + 4 / (1 - xX)
R_tail = cR * 3 * iv.log(4) / (2 * iv.mpf(X) ** 2)
tot_r = sum_r + d2r * L_tail + pm(R_tail)
tot_i = sum_i + d2i * L_tail + pm(R_tail)

# A1 = (i t/2) (z*gamma - tot) = (t/2) * ( -(Im) + i (Re) ) of (z*gamma - tot)
Br = zr * iv.euler - tot_r
Bi = zi * iv.euler - tot_i
A_r = -(t / 2) * Bi
A_i = (t / 2) * Br
cr, ci = iv.mpf("-1.2672368"), iv.mpf("1.3719147")
dist = iv.sqrt(iv.mpf(max(abs((A_r - cr).a), abs((A_r - cr).b))) ** 2 + iv.mpf(max(abs((A_i - ci).a), abs((A_i - ci).b))) ** 2)
print(f"X = {X}, primes = {len(P)}, M = {M}")
print("Re A1 in", A_r)
print("Im A1 in", A_i)
print("upper bound on |A1 - (-1.2672368 + 1.3719147i)|:", dist.b)
ok = dist.b < iv.mpf("2.2e-8").a
print("certified within 2.2e-8:", ok)
sys.exit(0 if ok else 1)
