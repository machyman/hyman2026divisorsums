"""d(n) modes at continued-fraction denominators of log10 2; SD leading term."""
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
