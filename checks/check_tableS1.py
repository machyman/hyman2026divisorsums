"""check_tableS1.py -- R13: high-precision values of Table S1 and their distance to the six-decimal rounding boundaries.
P(s) = sum_{n>=1} mu(n)/n log zeta(n s); lambda_k = sum_{m>=1} (-1)^{m+1} P(m k + 1)/m.
Usage: python3 -I check_tableS1.py
"""
import mpmath as mp

mp.mp.dps = 40


def mobius(n):
    r, m, p = 1, n, 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0:
                return 0
            r = -r
        p += 1
    return -r if m > 1 else r


def P(s):
    tot = mp.mpf(0)
    for n in range(1, 400):
        mu = mobius(n)
        if mu:
            term = mp.mpf(mu) / n * mp.log(mp.zeta(n * s))
            tot += term
            if abs(term) < mp.mpf(10) ** -35:
                break
    return tot


def margin(x):
    y = x * 10 ** 6
    return abs(y - mp.floor(y) - mp.mpf(0.5)) / 10 ** 6  # distance to nearest rounding boundary


for k in range(1, 5):
    a = P(k + 1)
    b = -P(2 * k + 1) / 2
    lam = mp.nsum(lambda m: (-1) ** (int(m) + 1) * P(int(m) * k + 1) / m, [1, 60])
    for name, v in (("P(k+1)", a), ("-P(2k+1)/2", b), ("lambda_k", lam)):
        print(f"k={k} {name:11s} {mp.nstr(v, 12):>16s}  rounded {float(v):.6f}  margin {float(margin(v)):.2e}")
