"""cert_phi1_iv.py -- certified enclosure of the digit-1 limit points of sigma(n) (Section 7.3).

Paper: Section 7.3 (subsec:limitD) and Theorem 3.8(d) (thm:rotating, k = 1); named in the Data and Code
Availability statement.

F_1(r) = nu_1([0, theta) - r), theta = log10 2, is the limiting digit-1 frequency at rotation r = log10 N mod 1.
Its minimum and maximum over r are the extreme limit points of the digit-1 frequency of sigma(n). The paper
prints 0.1866 and 0.4258 and says they lie within 2e-4 of those limit points. This script certifies that claim.

All arithmetic is Arb ball arithmetic (python-flint), so every rounding error is enclosed. Steps:
1. Fourier coefficients a_h = c_h / (1 + i h xi), xi = 2 pi / ln 10, h = 1..H, with
   c_h = prod_{p <= X} (1 - 1/p) (1 + sum_{a >= 1} p^-a e(h log10 g(p^a))),  g(p^a) = sum_{j <= a} p^-j.
   For each p the terms a > A_p are enclosed by a ball of radius p^-(A_p+1) / (1 - 1/p).
2. phi_H(r) = theta + 2 Re sum_{h <= H} a_h (1 - e(-h theta)) / (2 pi i h) e(h r), a trigonometric polynomial.
   With all modes and primes <= X, phi^X differs from phi_H by at most 2/(pi xi H) at every r, since |a_h| <= 1/(h xi)
   and sum_{h > H} h^-2 < 1/H (the bound printed in Section 7.3).
3. The primes above X move every arc probability by at most 1/X (Section 7.3: the arc probability is delta-Lipschitz in a shift,
   delta = ln 10, and E|log10 g(p^v)| <= 1/(p (p-1) ln 10); sum_{p > X} 1/(p(p-1)) < 1/X).
4. min and max of phi_H over r in [0, 1): adaptive subdivision. On a box of half-width w around c, phi_H lies within L w of
   phi_H(c), with L = sum_{h <= H} 2 |a_h| |1 - e(-h theta)| >= sup |phi_H'|. A box is discarded once it cannot hold the extremum.
So  min phi  is in  [min phi_H lower bound - E, min phi_H upper bound + E],  E = 2/(pi xi H) + 1/X, and likewise for max.

Planted faults: the same enclosures must reject the claims "within 2e-4 of 0.1870" and "within 2e-4 of 0.4254".

Usage:        python3 -I cert_phi1_iv.py [X] [H]      (defaults X = 100000, H = 2048)
Output:       the enclosures and verdicts on stdout. Exit status 0 if both printed claims are certified and both
              planted faults are rejected; 1 otherwise. Recorded output: cert_phi1_iv_log.txt (its timing line
              varies from run to run).
Dependencies: python-flint, numpy.
Run time:     about 2 minutes.
"""
import math
import sys
import time

import numpy as np
from flint import acb, arb, ctx

X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 100_000
H = int(float(sys.argv[2])) if len(sys.argv) > 2 else 2048
ctx.prec = 80
t0 = time.time()

sv = np.ones(X + 1, dtype=bool)
sv[:2] = False
for i in range(2, int(X ** 0.5) + 1):
    if sv[i]:
        sv[i * i::i] = False
P = [int(p) for p in np.nonzero(sv)[0]]

PI = arb.pi()
LN10 = arb(10).log()
THETA = arb(2).log() / LN10
ALPHA = 2 * PI / LN10


def e(x):
    """e(x) = exp(2 pi i x) for a real ball x, from sin and cos of pi*(2x). Each power is computed afresh:
    Arb's complex balls are rectangles, and repeated multiplication by a unit-modulus number inflates them geometrically."""
    s, co = (2 * x).sin_cos_pi()
    return acb(co, s)


# per-prime data: weights p^-a, phases log10 g(p^a), tail ball, factor (1 - 1/p)
data = []
for p in P:
    A = max(1, math.ceil(12 / math.log10(p)) - 1)
    ap = arb(p)
    w = [ap ** (-a) for a in range(1, A + 1)]
    x = [((1 - ap ** (-(a + 1))) / (1 - 1 / ap)).log() / LN10 for a in range(1, A + 1)]
    R = (ap ** (-(A + 1)) / (1 - 1 / ap)).upper()
    tail = acb(arb(0, R), arb(0, R))
    data.append((w, x, tail, 1 - 1 / ap))

c = []
for h in range(1, H + 1):
    prod = acb(1)
    for w, x, tail, f in data:
        s = acb(1) + tail
        for j in range(len(w)):
            s += w[j] * e(h * x[j])
        prod *= f * s
    c.append(prod)
t1 = time.time()

a = [c[h - 1] / acb(1, h * ALPHA) for h in range(1, H + 1)]
coef = [a[h - 1] * (1 - e(-h * THETA)) / acb(0, 2 * PI * h) for h in range(1, H + 1)]
L = arb(0)
for h in range(1, H + 1):
    L += 2 * abs(a[h - 1]) * abs(1 - e(-h * THETA))
L = arb(L.upper())
E = 2 / (PI * ALPHA * H) + arb(1) / X


def phiH(r):
    """phi_H(r) for an exact dyadic r; each e(h r) is computed afresh (no recurrence)."""
    ar = arb(r)
    s = arb(0)
    for h in range(1, H + 1):
        sn, cs = (2 * h * ar).sin_cos_pi()
        ch = coef[h - 1]
        s += ch.real * cs - ch.imag * sn
    return THETA + 2 * s


def extremum(sign, vals0, cap=60_000, wstop=2e-7):
    """Certified [lo, hi] for min (sign=+1) or -max (sign=-1) of sign*phi_H, starting from the shared grid values."""
    vals = [(cc, w, sign * v) for cc, w, v in vals0]
    evals = 0
    U = min(v.upper() for _, _, v in vals)
    while True:
        keep = [(cc, w, v) for cc, w, v in vals if (v - L * w).lower() <= U]
        w_now = max(w for _, w, _ in keep)
        if w_now <= wstop or evals > cap:
            lo = min((v - L * w).lower() for cc, w, v in keep)
            arg = min(keep, key=lambda t: t[2].mid())[0]
            return arb(lo), arb(U), evals, len(keep), w_now, arg
        vals = []
        for cc, w, v in keep:
            for s in (-1, 1):
                c2 = cc + s * w / 2
                v2 = sign * phiH(c2)
                evals += 1
                vals.append((c2, w / 2, v2))
                U = min(U, v2.upper())


M0 = 4096
grid = [((j + 0.5) / M0, 0.5 / M0, phiH((j + 0.5) / M0)) for j in range(M0)]
lo_min, hi_min, n1, k1, w1, r1 = extremum(+1, grid)
lo_mx, hi_mx, n2, k2, w2, r2 = extremum(-1, grid)
n1 += M0
min_lo, min_hi = lo_min - E, hi_min + E
max_lo, max_hi = -hi_mx - E, -lo_mx + E
t2 = time.time()


def within(lo, hi, centre, tol):
    """Return True if the ball interval [lo, hi] lies within tol of centre."""
    return bool((lo - arb(centre)).lower() > -tol and (hi - arb(centre)).upper() < tol)


print(f"X = {X} ({len(P)} primes), H = {H}, precision {ctx.prec} bits")
print(f"coefficients: {t1 - t0:.1f} s; extrema: {t2 - t1:.1f} s")
print(f"L (Lipschitz bound of phi_H) <= {float(L.upper()):.4f};  E = 2/(pi alpha H) + 1/X <= {float(E.upper()):.4e}")
print(f"|c_1| in {abs(c[0])};  a_1 in {a[0]}")
print(f"min phi_H in [{float(lo_min.lower()):.7f}, {float(hi_min.upper()):.7f}]  near r = {r1:.6f}  "
      f"({n1} evaluations, {k1} final boxes of half-width {w1:.1e})")
print(f"max phi_H in [{float(-hi_mx.upper()):.7f}, {float(-lo_mx.lower()):.7f}]  near r = {r2:.6f}  "
      f"({n2} evaluations, {k2} final boxes of half-width {w2:.1e})")
print(f"certified: min phi_1 in [{float(min_lo.lower()):.6f}, {float(min_hi.upper()):.6f}]")
print(f"certified: max phi_1 in [{float(max_lo.lower()):.6f}, {float(max_hi.upper()):.6f}]")
ok = []
for name, lo, hi, centre, expect in (("min within 2e-4 of 0.1866", min_lo, min_hi, 0.1866, True),
                                     ("max within 2e-4 of 0.4258", max_lo, max_hi, 0.4258, True),
                                     ("planted: min within 2e-4 of 0.1870", min_lo, min_hi, 0.1870, False),
                                     ("planted: max within 2e-4 of 0.4254", max_lo, max_hi, 0.4254, False)):
    got = within(lo, hi, centre, 2e-4)
    good = got == expect
    ok.append(good)
    print(f"{'PASS' if good else 'FAIL'}  {name}: {'certified' if got else 'not certified'}"
          + ("" if expect else " (must be rejected)"))
print("ALL PASS" if all(ok) else "SOME FAILED")
sys.exit(0 if all(ok) else 1)
