"""verify_s3.py -- independent recomputation, from the definitions only, of the constants of Supplement
Table S1 and of the k = 1 example of the Gaussian approximation.

Paper: Supplement Table S1 (tab:lambda_k_values) and Supplement Section S6 (the Gaussian approximation of
the amplitude). The output heading "Table 1" refers to what is now Supplement Table S1.

Computes:
  - the prime zeta function P(s) over the first 10^6 primes, with the crude tail bound
    sum_{n > pmax} n^-2 < 1/pmax;
  - the Table S1 entries P(k+1), -P(2k+1)/2 and L_k;
  - D_u(sigma_k)^2 = sum_p (log(1+p^-k))^2 / p;
  - the Euler product c_l(g_k) = prod_p (1-1/p) sum_a g_k(p^a)^{i l xi} / p^a and its saturation;
  - the k = 1 example: A_1, S_4(1), the delta_T bound and delta_1, and the higher modes |c_l(g_1)| against
    their Gaussian values.

Usage:        python3 -I verify_s3.py
Inputs:       none.
Output:       the values on stdout (no log file is kept).
Dependencies: numpy.
Run time:     a few seconds.
"""
import cmath
import math

import numpy as np

NPRIMES = 10**6
LIMIT = 15_485_864  # the 10^6-th prime is 15,485,863

sieve = np.ones(LIMIT, dtype=bool)
sieve[:2] = False
for i in range(2, int(LIMIT**0.5) + 1):
    if sieve[i]:
        sieve[i * i::i] = False
primes = np.nonzero(sieve)[0][:NPRIMES].astype(np.float64)
pmax = primes[-1]
print(f"primes used: {len(primes)}, largest {int(pmax)}")
print(f"crude tail bound for P(s), s>=2: sum_(n>pmax) n^-2 < 1/pmax = {1/pmax:.2e}")

ALPHA = 2 * math.pi / math.log(10)


def P(s):
    """Prime zeta P(s) over the first 10^6 primes."""
    return float(np.sum(primes ** (-s)))


print("\n== Table 1 (lambda_k) ==")
for k in range(1, 5):
    lam = float(np.sum(np.log1p(primes ** (-k)) / primes))
    print(f"k={k}: P(k+1)={P(k+1):.6f}  -P(2k+1)/2={-P(2*k+1)/2:.6f}  net={lam:.6f}")

print("\n== D_u(sigma_k)^2 and D_u ==")
Du2 = {}
for k in range(1, 7):
    Du2[k] = float(np.sum(np.log1p(primes ** (-k)) ** 2 / primes))
    print(f"k={k}: Du^2={Du2[k]:.6f}  Du={math.sqrt(Du2[k]):.4f}")


def chat(k, ell):
    """log of the Euler product c_ell(g_k), returned as a complex number."""
    a_ = ell * ALPHA
    total = 0j
    small = primes[primes < 2000]
    for p in small:
        s = 0j
        for a in range(0, 80):
            g = (1 - p ** (-k * (a + 1))) / (1 - p ** (-k))
            term = cmath.exp(1j * a_ * math.log(g)) * p ** (-a)
            s += term
            if p ** (-a) < 1e-18:
                break
        total += math.log(1 - 1 / p) + cmath.log(s)
    big = primes[primes >= 2000]
    s = np.zeros(len(big), dtype=complex)
    for a in range(0, 6):
        g = (1 - big ** (-k * (a + 1))) / (1 - big ** (-k))
        s += np.exp(1j * a_ * np.log(g)) * big ** (-a)
    total += np.sum(np.log1p(-1 / big) + np.log(s))
    return total


print("\n== |c_1(g_k)| saturation (E-sat) ==")
for k in range(1, 7):
    lc = chat(k, 1)
    mod = math.exp(lc.real)
    gauss = math.exp(-ALPHA**2 * Du2[k] / 2)
    print(f"k={k}: |c1|={mod:.4f}  arg={lc.imag:+.4f}  1-|c1|={1-mod:.2e}  "
          f"Gaussian={gauss:.4f}  delta_k={lc.real + ALPHA**2*Du2[k]/2:+.4f}  "
          f"A_k={2*mod/math.sqrt(1+k*k*ALPHA**2):.4f}  pure dilution 2/sqrt(1+k^2a^2)="
          f"{2/math.sqrt(1+k*k*ALPHA**2):.4f}")

print("\n== Example k=1 ==")
print(f"alpha={ALPHA:.6f}  sqrt(1+alpha^2)={math.sqrt(1+ALPHA**2):.4f}")
m1 = math.exp(chat(1, 1).real)
print(f"Du^2={Du2[1]:.4f}  2|c1|={2*m1:.4f}  A1={2*m1/math.sqrt(1+ALPHA**2):.4f}")
S4 = float(np.sum(np.log1p(1 / primes) ** 4 / primes))
print(f"S4(1)={S4:.5f}  p=2 share={(math.log(1.5)**4)/2:.5f}  "
      f"alpha^4 S4/24={ALPHA**4*S4/24:.4f}")

print("\n== Higher modes, k=1 (for S5) ==")
for ell in range(1, 6):
    m = math.exp(chat(1, ell).real)
    g = math.exp(-ell**2 * ALPHA**2 * Du2[1] / 2)
    print(f"ell={ell}: |c_ell(g_1)|={m:.4f}  Gaussian={g:.4f}")
