"""recovery_interval_check.py -- S28 check for Supplement S8 step (iv) (R15.3 repair, Kimi 5.1).
For each sigma_k in Table S(recovery), lambda_hat = -phi_hat_g/alpha must lie in (P(k+3/2), P(k+1/2))
for Corollary (Parameter Recovery) to return k.  P(s) over primes <= 10^7.  The omitted primes only
raise P(s), so the truncated P(k+1/2) is a valid lower estimate of the upper endpoint; for the lower
endpoint P(k+3/2), s >= 2.5, the omitted part is below int_X^inf x^{-2.5} dx < 1e-10 (the quad value
printed as "tail" is not used for the upper endpoint).
Usage: python3 -I recovery_interval_check.py
"""
import numpy as np
from scipy.integrate import quad

alpha = 2 * np.pi / np.log(10)
X = 10_000_000
sv = np.ones(X + 1, bool); sv[:2] = False
for i in range(2, int(X**0.5) + 1):
    if sv[i]:
        sv[i * i::i] = False
P = np.nonzero(sv)[0].astype(float)


def Pz(s):
    tail = quad(lambda x: x ** (-s) / np.log(x), X, np.inf, limit=200)[0]
    return np.sum(P ** (-s)), tail


phi = {1: -1.1850, 2: -0.4752, 3: -0.2101, 4: -0.0976, 5: -0.0466, 6: -0.0226}
ok = True
for k, ph in phi.items():
    lam = -ph / alpha
    lo, tlo = Pz(k + 1.5)
    hi, thi = Pz(k + 0.5)
    inside = (lo + tlo) < lam < hi
    ok &= inside
    s_star = None
    print(f"k={k}: P(k+3/2) = {lo:.6f} (+tail<{tlo:.1e})  lambda_hat = {lam:.6f}  P(k+1/2) = {hi:.6f}  inside: {inside}")
print("ALL INSIDE" if ok else "SOME OUTSIDE")
