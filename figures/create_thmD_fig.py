#!/usr/bin/env python3
"""create_thmD_fig.py -- Figure 5 (fig:thmD), the amplitude of sigma_eps as eps -> 0 (Theorem D).

Paper: Figure 5, file fig5_thmD.pdf; Theorem D (thm:D), Theorem 6.1 (thm:limit0), Remark 6.4 (rem:regularization).

Solid:   the amplitude A_eps = 2|c1(g_eps)|/sqrt(1 + eps^2 xi^2) of sigma_eps, from the Euler product
         c1(g_eps) = prod_p (1 - 1/p) sum_a g_eps(p^a)^{i xi} p^{-a},  g_eps(p^a) = sum_{j<=a} p^{-j eps},
         over primes p <= X = 1e7, plus the tail int_{eps log X}^inf B(u) du/u for p > X
         (the method of tables/thmD_check.py; B(u) = (1 + e^{-u})^{i xi} - 1).
Dashed:  the leading term C eps^beta of Theorem D, C = 2|G_1| exp Re((z-1) gamma + J), beta = 1 - cos(2 pi log10 2).
Dotted:  the Gaussian prediction 2 exp(-xi^2 D_u^2 / 2)/sqrt(1 + eps^2 xi^2) of Supplement Proposition S6.3,
         with D_u^2 = sum_p log(1 + p^{-eps})^2 / p (primes p <= X, plus the tail int_{eps log X}^inf log(1+e^{-u})^2 du/u).
Printed: C, beta, the fitted log-log slopes of the exact and Gaussian curves on eps in [1e-3, 1e-2],
         and A_eps / (C eps^beta) at eps = 0.01 (Proposition 6.3 predicts 1 + eps Re A^(1), Re A^(1) = -1.26724).

Usage:        python3 -I create_thmD_fig.py OUTDIR
Output:       OUTDIR/fig5_thmD.pdf (deterministic bytes) and OUTDIR/fig5_thmD.png; numbers on stdout.
Dependencies: numpy, mpmath, matplotlib.
Run time:     under a minute.
"""
import math
import os
import sys

import mpmath as mp
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

mp.mp.dps = 30
XI = 2 * math.pi / math.log(10)
X = 10_000_000
C_EXACT = "#2a78d6"   # categorical slot 1, as in Figure 3
C_GAUSS = "#eb6834"   # categorical slot 2
INK = "#333333"
MUTED = "#8a8a8a"

plt.rcParams.update({
    "font.size": 11, "font.family": "serif", "axes.labelsize": 12,
    "xtick.labelsize": 10, "ytick.labelsize": 10, "legend.fontsize": 9.5,
    "savefig.dpi": 300, "savefig.bbox": "tight", "text.usetex": False,
})


def primes_upto(n):
    """Primes <= n by a sieve of Eratosthenes, as floats."""
    sv = np.ones(n + 1, bool)
    sv[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if sv[i]:
            sv[i * i::i] = False
    return np.nonzero(sv)[0].astype(float)


def B(u):
    """B(u) = (1 + e^{-u})^{i xi} - 1."""
    return mp.power(1 + mp.e ** (-u), 1j * XI) - 1


def constants(P):
    """G_1, J and C of Theorem D, as in tables/thmD_check.py."""
    z = complex(mp.power(2, 1j * XI))
    a = np.arange(1, 31)[None, :]
    loc0 = (1 - 1 / P) ** z * (1 + np.sum(np.exp(1j * XI * np.log(a + 1.0)) * P[:, None] ** (-a), axis=1))
    G1 = np.exp(np.sum(np.log(loc0)))
    J = complex(mp.quad(lambda u: (B(u) - (z - 1)) / u, [0, 1]) + mp.quad(lambda u: B(u) / u, [1, 10, 50, mp.inf]))
    C = 2 * abs(G1) * math.exp(((z - 1) * float(mp.euler) + J).real)
    return C


def log_c1(eps, Ps, Pl):
    """log c1(g_eps): small primes with 40 prime powers, large primes with 4, plus the integral tail."""
    total = 0j
    for P, A in ((Ps, 40), (Pl, 4)):
        a = np.arange(1, A + 1)[None, :]
        pe = P[:, None] ** (-eps)
        g = (1 - pe ** (a + 1)) / (1 - pe)
        loc = (1 - 1 / P) * (1 + np.sum(np.exp(1j * XI * np.log(g)) * P[:, None] ** (-a), axis=1))
        total += np.sum(np.log(loc))
    lo = eps * math.log(X)
    return total + complex(mp.quad(lambda u: B(u) / u, [lo, 1, 10, 50, mp.inf]))


def du2(eps, P):
    """D_u(sigma_eps)^2 = sum_p log(1 + p^{-eps})^2 / p, primes <= X plus the integral tail."""
    s = float(np.sum(np.log1p(P ** (-eps)) ** 2 / P))
    lo = eps * math.log(X)
    return s + float(mp.quad(lambda u: mp.log(1 + mp.e ** (-u)) ** 2 / u, [lo, 1, 10, 50, mp.inf]))


def main():
    """Compute the three curves of Figure 5 on 31 values of eps in [1e-3, 1], print the checks, save OUTDIR/fig5_thmD.*"""
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    P = primes_upto(X)
    Ps, Pl = P[P < 1000], P[P >= 1000]
    beta = 1 - math.cos(2 * math.pi * math.log10(2))
    C = constants(P)
    eps = np.logspace(-3, 0, 31)
    dil = np.sqrt(1 + eps ** 2 * XI ** 2)
    exact = np.array([2 * abs(np.exp(log_c1(e, Ps, Pl))) for e in eps]) / dil
    gauss = np.array([2 * math.exp(-XI ** 2 * du2(e, P) / 2) for e in eps]) / dil
    lead = C * eps ** beta
    sel = eps <= 1e-2
    s_exact = np.polyfit(np.log(eps[sel]), np.log(exact[sel]), 1)[0]
    s_gauss = np.polyfit(np.log(eps[sel]), np.log(gauss[sel]), 1)[0]
    i01 = int(np.argmin(abs(eps - 0.01)))
    print(f"C = {C:.6f}  beta = {beta:.6f}  (xi ln 2)^2/2 = {(XI * math.log(2)) ** 2 / 2:.6f}")
    print(f"log-log slope on [1e-3, 1e-2]: exact {s_exact:.4f}, Gaussian {s_gauss:.4f}")
    print(f"A_eps/(C eps^beta) at eps = {eps[i01]:.4f}: {exact[i01] / lead[i01]:.5f}"
          f"  (1 + eps Re A1 = {1 - 1.26724 * eps[i01]:.5f})")
    print(f"at eps = 1e-3: exact {exact[0]:.4e}, leading term {lead[0]:.4e}, Gaussian {gauss[0]:.4e}")

    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    ax.loglog(eps, exact, color=C_EXACT, lw=2,
              label=r"$A_\varepsilon$ of $\sigma_\varepsilon$ (Euler product)", zorder=3)
    ax.loglog(eps, lead, color=MUTED, lw=1.5, ls="--",
              label=rf"Theorem D: $C\varepsilon^{{\beta}}$, $\beta \approx {beta:.3f}$", zorder=2)
    ax.loglog(eps, gauss, color=C_GAUSS, lw=1.8, ls=":",
              label=rf"Gaussian prediction, slope $\approx {(XI * math.log(2)) ** 2 / 2:.3f}$", zorder=2)
    ax.set_xlabel(r"$\varepsilon$")
    ax.set_ylabel(r"oscillation amplitude $A_\varepsilon$")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(MUTED)
    ax.tick_params(colors=INK)
    ax.grid(axis="y", color="#e6e6e6", lw=0.8, which="major")
    ax.margins(x=0.02)
    ax.legend(frameon=False, loc="lower right")
    fig.savefig(os.path.join(out, "fig5_thmD.pdf"), metadata={"CreationDate": None})
    fig.savefig(os.path.join(out, "fig5_thmD.png"), dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()
