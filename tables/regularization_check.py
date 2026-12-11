"""regularization_check.py -- the ratios |c1(g_eps)|/eps^beta of Corollary 6.2 as eps -> 0.

Paper: Corollary 6.2 (thm:regularization, the power law at k = 0) and its constant C, equation (21).

The Euler product for the correction factor g_eps(n) = sigma_eps(n)/n^eps runs over the primes
below 1.6e7. The prime tail beyond that point is added from the prime number theorem:
  sum_{p > X} F(p^-eps)/p  ~  int_{ln X}^inf F(e^{-eps t})/t dt,   F(u) = 1 - cos(xi log(1+u)),
since log|L_eps(p)| = -F(p^-eps)/p + O(p^-2). The script also prints the limit C/2 of the
corollary and the residuals 1 - ratio/(C/2).

Usage:        python3 -I regularization_check.py OUTJSON
Output:       the ratios and residuals on stdout and in OUTJSON. A recorded copy is
              regularization_check_output.json in this folder.
Dependencies: numpy, scipy.
Run time:     about 10 seconds.
"""
import json
import math
import sys

import numpy as np
from scipy import integrate

ALPHA = 2 * math.pi / math.log(10)
X = 16_000_000
sieve = np.ones(X + 1, dtype=bool)
sieve[:2] = False
for i in range(2, int(X ** 0.5) + 1):
    if sieve[i]:
        sieve[i * i::i] = False
P = np.nonzero(sieve)[0].astype(np.float64)
BETA = 1 - math.cos(ALPHA * math.log(2))


def local_factors(logg):
    """Local factors (1 - 1/p) sum_{a<65} g(p^a)^{i xi} p^{-a} at every prime, given log g by logg."""
    acc = np.zeros(len(P), dtype=np.complex128)
    for a in range(0, 65):
        w = P ** (-float(a))
        m = w > 1e-22
        if not m.any():
            break
        acc[m] += np.exp(1j * ALPHA * logg(P[m], a)) * w[m]
    return (1 - 1 / P) * acc


Fu = lambda u: 1 - math.cos(ALPHA * math.log1p(u))
Gw = lambda w: Fu(math.exp(-w))
M = 0.5772156649015329 + float(np.sum(np.log1p(-1 / P) + 1 / P))
J1 = integrate.quad(lambda w: (Gw(w) - BETA) / w, 0, 1, limit=200)[0]
J2 = integrate.quad(lambda w: Gw(w) / w, 1, np.inf, limit=200)[0]
L0 = local_factors(lambda p, a: np.full_like(p, math.log(a + 1)))
K0 = float(np.sum(np.log(np.abs(L0)) + BETA / P))
C = 2 * math.exp(-BETA * M - J1 - J2 + K0)
out = {"beta": BETA, "M": M, "J1": J1, "J2": J2, "K0": K0, "C": C, "primes_below": X, "n_primes": int(len(P)),
       "ratios": {}}
for eps in (0.20, 0.15, 0.10, 0.05):
    Lp = local_factors(lambda p, a, e=eps: np.log1p(-(p ** (-e * (a + 1)))) - np.log1p(-(p ** (-e))))
    logmod = float(np.sum(np.log(np.abs(Lp))))
    tail = integrate.quad(lambda t: Fu(math.exp(-eps * t)) / t, math.log(X), np.inf, limit=400)[0]
    r_trunc = math.exp(logmod) / eps ** BETA
    r = math.exp(logmod - tail) / eps ** BETA
    out["ratios"][f"{eps:.2f}"] = {"ratio": r, "ratio_without_tail": r_trunc, "tail": tail,
                                   "residual": 1 - r / (C / 2),
                                   "residual_over_eps_log": (1 - r / (C / 2)) / (eps * math.log(1 / eps))}
    print(f"eps={eps:.2f} ratio={r:.4f} (without tail {r_trunc:.4f}) residual={1 - r/(C/2):.4f}")
print(f"C={C:.5f}  C/2={C/2:.4f}  K0={K0:.4f}  J1={J1:.4f}  J2={J2:.4f}  M={M:.4f}")
json.dump(out, open(sys.argv[1], "w"), indent=1)
