"""recovery_interval_check.py -- check of step (iv) in the proof of Supplement Theorem S8.1.

Paper: Supplement Theorem S8.1 (thm:recovery, parameter recovery) and Supplement Table S2 (tab:recovery).

For each sigma_k in Table S2, L_hat = -phi_hat_g/xi must lie in (P(k+3/2), P(k+1/2)) for
Theorem S8.1 to return k. P(s) is summed over the primes <= 10^7. The omitted primes only raise P(s), so
the truncated P(k+1/2) is a valid lower estimate of the upper end point; for the lower end point
P(k+3/2), s >= 2.5, the omitted part is below int_X^inf x^{-2.5} dx < 1e-10 (the quad value printed as
"tail" is not used for the upper end point).

Usage:        python3 -I recovery_interval_check.py
Output:       L_hat (printed as lambda_hat), the interval and the verdict for each k on stdout.
              Recorded output: recovery_interval_log.txt.
Dependencies: numpy, scipy.
Run time:     about 7 seconds.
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
    """Return P(s) over the primes up to 10^7 and the integral estimate of the omitted tail."""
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
