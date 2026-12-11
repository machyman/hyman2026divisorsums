#!/usr/bin/env python3
"""create_Ak_decay_fig.py -- Figure 3 (fig:Ak_decay_new), the bridge amplitude A_k against k.

Paper: Figure 3, file fig1_Ak_decay.pdf.

Curve:   A_k = 2|c1(g_k)|/sqrt(1 + k^2 xi^2) for real k in [1, 10], with the Euler product
         c1(g_k) = prod_p (1 - 1/p) sum_a g_k(p^a)^{i xi} p^{-a},  g_k(p^a) = sum_{j<=a} p^{-jk},
         over primes below 2e6 (the omitted tail changes |c1| by less than 1e-6 at k = 1).
Circles: 2|W_N(sigma_k)|, squares: 2|W_N(J_k)|, read from make_tables_output.json
         (N = 500,000 for k <= 6, N = 1,000,000 for k >= 7).
Dashed:  the asymptote ln 10 / (pi k).

Usage:        python3 -I create_Ak_decay_fig.py TABLES_JSON OUTDIR
Inputs:       TABLES_JSON, the output of tables/make_tables.py (a copy is tables/make_tables_output.json).
Output:       OUTDIR/fig1_Ak_decay.pdf (deterministic bytes), and the largest curve/circle mismatch on stdout.
Dependencies: numpy, matplotlib.
Run time:     about 7 minutes.
"""
import json
import math
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ALPHA = 2 * math.pi / math.log(10)
C_SIGMA = "#2a78d6"   # categorical slot 1
C_JORDAN = "#eb6834"  # categorical slot 2
INK = "#333333"
MUTED = "#8a8a8a"

plt.rcParams.update({
    "font.size": 11, "font.family": "serif", "axes.labelsize": 12,
    "xtick.labelsize": 10, "ytick.labelsize": 10, "legend.fontsize": 9.5,
    "savefig.dpi": 300, "savefig.bbox": "tight", "text.usetex": False,
})


def primes_below(n):
    """Return the primes below n as floats."""
    s = np.ones(n, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(float)


def amp_sigma(k, pf, amax=40):
    """Return A_k = 2|c1(g_k)|/sqrt(1 + k^2 xi^2) for sigma_k at real k (prime powers a < amax)."""
    tot = np.ones(len(pf), dtype=complex)
    for a in range(1, amax):
        g = sum(pf ** (-j * k) for j in range(a + 1))
        tot += np.exp(1j * ALPHA * np.log(g)) * pf ** (-a)
    mod = math.exp(float(np.sum(np.log(np.abs((1 - 1 / pf) * tot)))))
    return 2 * mod / math.sqrt(1 + k * k * ALPHA ** 2)


def main():
    """Draw the figure from TABLES_JSON (argv[1]) into OUTDIR (argv[2])."""
    data = json.load(open(sys.argv[1]))
    out = sys.argv[2]
    pf = primes_below(2_000_000)
    ks = np.linspace(1, 10, 91)
    curve = np.array([amp_sigma(k, pf) for k in ks])
    kint = np.arange(1, 11)
    ws = np.array([data["weyl"][f"sigma_{k}"]["twoW"] for k in kint])
    wj = np.array([data["weyl"]["phi" if k == 1 else f"J_{k}"]["twoW"] for k in kint])

    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    ax.plot(ks, curve, color=C_SIGMA, lw=2, label=r"bridge factorization, $\sigma_k$ (Euler product)", zorder=2)
    ax.plot(ks, math.log(10) / (math.pi * ks), color=MUTED, lw=1.5, ls="--",
            label=r"asymptote $\ln 10/(\pi k)$", zorder=1)
    ax.plot(kint, ws, "o", ms=8, color=C_SIGMA, mec="white", mew=1.5,
            label=r"$2|W_N|$ for $\sigma_k$ (Weyl sum)", zorder=4)
    ax.plot(kint, wj, "s", ms=8, mfc="none", mec=C_JORDAN, mew=2,
            label=r"$2|W_N|$ for $J_k$ (Weyl sum)", zorder=3)
    ax.annotate(r"$\varphi = J_1$", xy=(1, wj[0]), xytext=(1.55, 0.265), color=INK, fontsize=10,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=1))
    ax.set_xlabel(r"$k$")
    ax.set_ylabel(r"oscillation amplitude $A$")
    ax.set_xlim(0.6, 10.4)
    ax.set_ylim(0, 0.52)
    ax.set_xticks(kint)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(MUTED)
    ax.tick_params(colors=INK)
    ax.grid(axis="y", color="#e6e6e6", lw=0.8)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="upper right")
    fig.savefig(os.path.join(out, "fig1_Ak_decay.pdf"), metadata={"CreationDate": None})
    dev = np.max(np.abs(np.interp(kint, ks, curve) / ws - 1))
    print(f"max |curve/circle - 1| over k = 1..10: {dev:.2e}")


if __name__ == "__main__":
    main()
