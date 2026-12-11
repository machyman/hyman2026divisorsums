"""convergents.py -- the digit modes of d(n) at the continued-fraction denominators of log10 2, against the
leading Selberg-Delange term.

Paper: Table 2 (tab:dn_modes) and Corollary 5.1 (cor:dn_modes).

For q = 3, 10, 93, 196, 485, denominators of convergents of theta = log10 2, the script prints ||q theta||,
beta = 1 - cos(2 pi q theta), the constant |G_q/Gamma(z_q)| with z_q = 2^{i q xi}, the empirical mode
|W_q(N)| = |N^-1 sum_{n<=N} exp(2 pi i q log10 d(n))| at N = 1e5, 1e6 and 4e6, and the leading term
|G_q/Gamma(z_q)| (log N)^{Re z_q - 1} at N = 4e6.
G_q = exp( sum_p [ z_q log(1 - 1/p) + log sum_a (a+1)^{i q xi} p^-a ] ) over the primes below 10^6,
with prime powers a < 70 for p < 3000 and a < 6 above. d(n) is computed exactly by a divisor sieve.

Usage:        python3 -I convergents.py
Inputs:       none.
Output:       one line per q on stdout (no log file is kept).
Dependencies: numpy, scipy.
Run time:     about 6 seconds.
"""
import math, numpy as np
from scipy.special import gamma as cgamma
N = 4_000_000; ALPHA = 2*math.pi/math.log(10)
dc = np.zeros(N+1, dtype=np.int64)
for d in range(1, N+1):
    dc[d::d] += 1
L = np.log10(dc[1:].astype(float))
sv = np.ones(10**6, dtype=bool); sv[:2] = False
for i in range(2, 1001):
    if sv[i]: sv[i*i::i] = False
P = np.nonzero(sv)[0].astype(float)
def G(ell):
    """Return G_l/Gamma(z_l) and z_l = 2^{i l xi} for the l-th digit mode of d(n)."""
    z = complex(math.cos(ell*ALPHA*math.log(2)), math.sin(ell*ALPHA*math.log(2)))
    tot = 0j
    for p in P[P < 3000]:
        s = sum(np.exp(1j*ell*ALPHA*math.log(a+1))*p**(-a) for a in range(70))
        tot += z*math.log(1-1/p) + np.log(s)
    b = P[P >= 3000]; s = np.zeros(len(b), complex)
    for a in range(6):
        s += np.exp(1j*ell*ALPHA*math.log(a+1))*b**(-a)
    tot += np.sum(z*np.log1p(-1/b) + np.log(s))
    return np.exp(tot)/cgamma(z), z
th = math.log10(2)
for q in [3, 10, 93, 196, 485]:
    beta = 1-math.cos(2*math.pi*q*th)
    g, z = G(q)
    W = np.cumsum(np.exp(2j*np.pi*q*L))
    emp = [abs(W[M-1]/M) for M in (10**5, 10**6, N)]
    pred = abs(g)*math.log(N)**(z.real-1)
    print(f"q={q:4d} ||q th||={abs(q*th-round(q*th)):.5f} beta={beta:.2e} |G/Gamma|={abs(g):.4f} "
          f"|W_q| N=1e5,1e6,4e6: {emp[0]:.4f} {emp[1]:.4f} {emp[2]:.4f}  SD(4e6)={pred:.4f}")
