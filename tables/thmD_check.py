"""thmD_check.py -- numerics for Theorem D: Table 3 and the constant C of Corollary 6.2.

Paper: Theorem D (thm:D), Theorem 6.1 (thm:limit0), Table 3 (tab:thmD, the residual r(eps) for l = 1) and
the constant C of Corollary 6.2 (thm:regularization), equation (21).

   c_1(g_eps) = G_1 exp(b*gamma + J_1) eps^(1-z) [1 + O(eps)],  z = 2^{i xi}, b = z - 1,
   G_1 = prod_p (1-1/p)^z sum_a (a+1)^{i xi} p^{-a},  J_1 = int_0^1 (B(u)-b) du/u + int_1^inf B(u) du/u,
   B(u) = (1+e^{-u})^{i xi} - 1,  g_eps(n) = sigma_eps(n)/n^eps.
Actual log c_1(g_eps): sum over p <= X of principal logs of the local factors, plus the tail
int_{eps log X}^inf B(u) du/u (prime density 1/(x log x); the O(p^-2) local remainder beyond X is below 1e-7).
Also prints C = 2|G_1| exp Re(b gamma + J_1) and |Gamma(z) e^{b gamma + J_1}| (see equation (21)).

Usage:        python3 -I thmD_check.py
Output:       the residuals and constants on stdout. Recorded output: thmD_check_log.txt.
Dependencies: numpy, mpmath.
Run time:     about 7 seconds.
"""
import mpmath as mp
import numpy as np

mp.mp.dps = 30
alpha = 2 * np.pi / np.log(10)
t = alpha
X = 10_000_000
sv = np.ones(X + 1, bool); sv[:2] = False
for i in range(2, int(X**0.5) + 1):
    if sv[i]:
        sv[i * i::i] = False
P = np.nonzero(sv)[0].astype(float)
A = 30
a = np.arange(1, A + 1)[None, :]
z = complex(mp.power(2, 1j * t))
b = z - 1
gam = float(mp.euler)

Pc = P[:, None]
loc0 = (1 - 1 / P) ** z * (1 + np.sum(np.exp(1j * t * np.log(a + 1.0)) * Pc ** (-a), axis=1))
logG = np.sum(np.log(loc0))
print("|G_1| =", abs(np.exp(logG)), " |G_1/Gamma(z)| =", abs(np.exp(logG)) * abs(complex(mp.rgamma(z))))


def B(u):
    """B(u) = (1 + e^{-u})^{i t} - 1."""
    return mp.power(1 + mp.e ** (-u), 1j * t) - 1


J = complex(mp.quad(lambda u: (B(u) - b) / u, [0, 1]) + mp.quad(lambda u: B(u) / u, [1, 10, 50, mp.inf]))
C = 2 * abs(np.exp(logG)) * np.exp((b * gam + J).real)
print("J_1 =", J, "  C = 2|G_1| exp Re(b gamma + J_1) =", C)
print("|Gamma(z) e^(b gamma + J_1)| =", abs(complex(mp.gamma(z))) * abs(np.exp(b * gam + J)))


def log_c(eps):
    """log c_1(g_eps): principal logs of the local factors over p <= X plus the integral tail."""
    pe = Pc ** (-eps)
    g = (1 - pe ** (a + 1)) / (1 - pe)       # g_eps(p^a) = sum_{j=0}^{a} p^{-j eps}
    loc = (1 - 1 / P) * (1 + np.sum(np.exp(1j * t * np.log(g)) * Pc ** (-a), axis=1))
    s = np.sum(np.log(loc))
    lo = eps * np.log(X)
    tail = complex(mp.quad(lambda u: B(u) / u, [lo, 1, 10, 50, mp.inf]))
    return s + tail


print(f"{'eps':>6} {'Re resid':>11} {'Im resid':>11} {'|resid|/eps':>12} {'|c1|/(C/2 eps^beta)-1':>22}")
beta = 1 - np.cos(alpha * np.log(2))
for eps in [0.2, 0.1, 0.05, 0.02, 0.01, 0.005]:
    act = log_c(eps)
    pred = logG + b * gam + J + b * np.log(1 / eps)
    r = act - pred
    r = complex(r.real, (r.imag + np.pi) % (2 * np.pi) - np.pi)
    print(f"{eps:6.3f} {r.real:11.6f} {r.imag:11.6f} {abs(r)/eps:12.5f} {np.exp(act.real)/(C/2*eps**beta)-1:22.5f}", flush=True)
