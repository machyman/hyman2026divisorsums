"""cert_A1.py -- floating-point enclosure of A^(1) in Proposition 6.3 (an earlier check; see cert_A1_iv.py).

Paper: Proposition 6.3 (prop:limit0_first), proved in Supplement Section S11. The certificate the paper
cites is cert_A1_iv.py, which encloses the same quantity in interval arithmetic. This script is the faster
floating-point check and is kept for comparison.

A^(1) = (i t/2) [ z*gamma - sum_p log p ( T_p/S_p - z/(p-1) ) ],  t = 2*pi/ln 10, z = 2^{it},
S_p = sum_{a>=0} (a+1)^{it} p^{-a},  T_p = sum_{a>=0} a (a+1)^{it} p^{-a}.
Primes p < P0 = 10^5 are summed in mpmath at 40 digits (local factors to a <= 200); primes P0 <= p <= X in
float64 (local factors to a <= 6; the omitted terms are below 1e-30 each). Tail p > X: for p >= 3,
|T_p/S_p - z/(p-1)| <= [ (2p-1)/(p(p-1)^2) + 1/(p(p-1)) ] / (1 - 1/(p-1)) + 1/(p(p-1)) =: c_p/p^2, c_p <= 4.001 for p >= 1e6,
and sum_{p>X} log p / p^2 <= 2*1.01624/X (theta(x) < 1.01624 x, Rosser-Schoenfeld). So |tail| <= (t/2)*4.001*2.0325/X.
Float error: for p >= P0, |T_p/S_p| < 2/p and z/(p-1) carry relative error < 1e-15, so each float term has absolute
error < 1e-18 (times log p < 20); over fewer than 1.2e7 terms, summed with fsum, the total is below 1e-11.

Usage:        python3 -I cert_A1.py [X]        (default X = 2e8)
Output:       A^(1), the tail and total error bounds, and the enclosures of Re A^(1) and Im A^(1) on stdout.
              Recorded output: cert_A1_log.txt.
Dependencies: mpmath, numpy.
Run time:     about 10 seconds.
"""
import math
import sys

import mpmath as mp
import numpy as np

X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 200_000_000
P0 = 100_000
mp.mp.dps = 40
t = 2 * mp.pi / mp.log(10)
z = mp.expj(t * mp.log(2))

sv = np.ones(X + 1, dtype=bool)
sv[:2] = False
for i in range(2, int(X ** 0.5) + 1):
    if sv[i]:
        sv[i * i::i] = False
P = np.nonzero(sv)[0]
del sv

# exact part, p < P0
small = mp.mpc(0)
for p in P[P < P0]:
    p = int(p)
    S = mp.mpc(0)
    T = mp.mpc(0)
    for a in range(0, 200):
        w = mp.expj(t * mp.log(a + 1)) * mp.power(p, -a)
        S += w
        T += a * w
        if abs(w) < mp.mpf(10) ** -45:
            break
    small += mp.log(p) * (T / S - z / (p - 1))

# float part, P0 <= p <= X
tf = float(t)
zf = complex(z)
big_re, big_im = [], []
Pb = P[P >= P0].astype(np.float64)
for lo in range(0, len(Pb), 1_000_000):
    p = Pb[lo:lo + 1_000_000]
    S = np.ones_like(p, dtype=complex)
    T = np.zeros_like(p, dtype=complex)
    for a in range(1, 7):
        w = np.exp(1j * tf * math.log(a + 1)) * p ** (-a)
        S += w
        T += a * w
    term = np.log(p) * (T / S - zf / (p - 1))
    big_re.append(math.fsum(term.real))
    big_im.append(math.fsum(term.imag))
big = complex(math.fsum(big_re), math.fsum(big_im))

total = small + mp.mpc(big.real, big.imag)
A1 = (1j * t / 2) * (z * mp.euler - total)
tail = float(t / 2) * 4.001 * 2.0325 / X
err = tail + 1e-11
print(f"X = {X:.3g}, primes = {len(P)}")
print(f"A1 = {mp.nstr(A1.real, 12)} {mp.nstr(A1.imag, 12)}i")
print(f"tail bound {tail:.3e}; total error bound {err:.3e}")
print(f"Re A1 in [{float(A1.real) - err:.9f}, {float(A1.real) + err:.9f}]")
print(f"Im A1 in [{float(A1.imag) - err:.9f}, {float(A1.imag) + err:.9f}]")
re_lo, re_hi = float(A1.real) - err, float(A1.real) + err
im_lo, im_hi = float(A1.imag) - err, float(A1.imag) + err
ok = round(re_lo, 5) == round(re_hi, 5) == -1.26724 and round(im_lo, 5) == round(im_hi, 5) == 1.37191
print("five-decimal rounding -1.26724 + 1.37191i certified:", ok)
sys.exit(0 if ok else 1)
