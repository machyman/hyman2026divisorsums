"""check_A1.py -- quick floating-point evaluation of the first-order coefficient A^(1) of Theorem D.

Paper: Theorem D (thm:D) and Proposition 6.3 (prop:limit0_first). This is an independent, uncertified check
of the value that cert_A1_iv.py encloses in interval arithmetic.

A1 = (i t / 2) [ z*gamma - sum_p log p ( T_p/S_p - z/(p-1) ) ],  t = xi, z = 2^{i t},
S_p = sum_{a>=0} (a+1)^{i t} p^{-a},  T_p = sum_{a>=0} a (a+1)^{i t} p^{-a}.
The summand is O(log p / p^2); the tail beyond X is bounded by 4 * sum_{p>X} log p / p^2 < 4 * 2 / X (a crude
Chebyshev-type bound).

Usage:        python3 -I check_A1.py [X]        (default X = 2e6)
Output:       A1, |A1| and the crude tail bound on stdout. Recorded output: check_A1_log.txt.
Dependencies: numpy.
Run time:     about a second.
"""
import sys
import numpy as np

X = int(sys.argv[1]) if len(sys.argv) > 1 else 2_000_000
alpha = 2 * np.pi / np.log(10)
t = alpha
z = np.exp(1j * t * np.log(2))
gamma = 0.57721566490153286
sv = np.ones(X + 1, bool); sv[:2] = False
for i in range(2, int(X ** 0.5) + 1):
    if sv[i]:
        sv[i * i::i] = False
P = np.nonzero(sv)[0].astype(float)
a = np.arange(0, 80)[None, :]
w = np.exp(1j * t * np.log(a + 1.0))
S = np.zeros(len(P), complex); T = np.zeros(len(P), complex)
for lo in range(0, len(P), 20000):
    p = P[lo:lo + 20000][:, None]
    pw = p ** (-a.astype(float))
    S[lo:lo + 20000] = np.sum(w * pw, axis=1)
    T[lo:lo + 20000] = np.sum(a * w * pw, axis=1)
terms = np.log(P) * (T / S - z / (P - 1))
A1 = (1j * t / 2) * (z * gamma - np.sum(terms))
print(f"X = {X}, primes = {len(P)}")
print(f"A1 = {A1.real:.7f} {A1.imag:+.7f}i   |A1| = {abs(A1):.6f}")
print(f"crude tail bound on |A1| change: {t / 2 * 4 * 2 / X:.2e}")
