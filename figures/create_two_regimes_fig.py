#!/usr/bin/env python3
"""create_two_regimes_fig.py -- Figure 4 (fig:two_regimes), the two regimes c = 1 and c = 2.

Paper: Figure 4, file fig_two_regimes.pdf.

(a) sigma(n), c = 1: frequency of leading digit 1 among sigma(1..N) in natural density (oscillates
    log-periodically, never settles) and in logarithmic density (weights 1/n; converges to Benford's 30.1%).
(b) d(n), c = 2: moduli |N^{-1} sum_{n<=N} d(n)^{i l xi}| for l = 1, 3, 10 (solid) against the leading
    Selberg-Delange term |G_l / Gamma(z_l)| (log N)^{Re z_l - 1}, z_l = 2^{i l xi} (dashed).

Usage:        python3 -I create_two_regimes_fig.py OUTDIR
Output:       OUTDIR/fig_two_regimes.pdf; the plotted values at N = 4e6 on stdout.
Dependencies: numpy, scipy, matplotlib.
Run time:     about 10 seconds.
"""
import math
import sys

import matplotlib
import numpy as np
from scipy.special import gamma as cgamma

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

plt.rcParams.update({'font.family': 'serif'})  # one font family across the figures

OUT = sys.argv[1] if len(sys.argv) > 1 else "."
N = 4_000_000
ALPHA = 2 * np.pi / np.log(10)

dcount = np.zeros(N + 1, dtype=np.int64)
sigma = np.zeros(N + 1, dtype=np.int64)
for d in range(1, N + 1):
    dcount[d::d] += 1
    sigma[d::d] += d
dcount, sigma = dcount[1:], sigma[1:]


def lead_digit(v):
    """Exact leading digit by integer division (floating log10 misreads powers of 10)."""
    v = v.copy()
    while (v >= 10).any():
        v = np.where(v >= 10, v // 10, v)
    return v


grid = np.unique(np.logspace(3, np.log10(N), 300).astype(int))

# (a) sigma digit-1 frequencies
is1 = (lead_digit(sigma) == 1).astype(np.float64)
w = 1.0 / np.arange(1, N + 1)
nat = np.cumsum(is1)[grid - 1] / grid * 100
logd = np.cumsum(is1 * w)[grid - 1] / np.cumsum(w)[grid - 1] * 100

# (b) d(n) modes and Selberg-Delange leading terms
LIM = 10**6
sv = np.ones(LIM, dtype=bool)
sv[:2] = False
for i in range(2, int(LIM**0.5) + 1):
    if sv[i]:
        sv[i * i::i] = False
P = np.nonzero(sv)[0].astype(np.float64)


def sd_const(ell):
    """Return |G_l/Gamma(z_l)| and z_l = 2^{i l xi} for the l-th digit mode of d(n)."""
    z = np.exp(1j * ell * ALPHA * np.log(2))
    tot = 0j
    for p in P[P < 3000]:
        s = sum(np.exp(1j * ell * ALPHA * np.log(a + 1)) * p ** (-a) for a in range(70))
        tot += z * np.log(1 - 1 / p) + np.log(s)
    big = P[P >= 3000]
    s = np.zeros(len(big), dtype=complex)
    for a in range(6):
        s += np.exp(1j * ell * ALPHA * np.log(a + 1)) * big ** (-a)
    tot += np.sum(z * np.log1p(-1 / big) + np.log(s))
    return abs(np.exp(tot) / cgamma(z)), z


L10d = np.log10(dcount.astype(np.float64))
colors = ["#1f77b4", "#d62728", "#2ca02c"]
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7, 6.2))

ax1.plot(grid, nat, color=colors[0], linewidth=0.9, label="natural density")
ax1.plot(grid, logd, color=colors[1], linewidth=0.9, label="logarithmic density")
ax1.axhline(100 * math.log10(2), color="#666666", linestyle="--", linewidth=1.0, label="Benford 30.1%")
ax1.set_xscale("log")
ax1.set_ylabel("digit-1 frequency of $\\sigma(n)$ (%)", fontsize=10)
ax1.set_title("(a) $c = 1$: the oscillation never settles in natural density", fontsize=10)
ax1.set_ylim(15, 54)  # headroom so the legend clears the peaks
ax1.legend(fontsize=8.5, loc="upper right", ncol=3)

print("N = 4e6 values:")
print(f"  sigma digit-1: natural {nat[-1]:.2f}%, logarithmic {logd[-1]:.2f}%")
for idx, ell in enumerate([1, 3, 10]):
    W = np.abs(np.cumsum(np.exp(2j * np.pi * ell * L10d))[grid - 1] / grid)
    K, z = sd_const(ell)
    pred = K * np.log(grid.astype(np.float64)) ** (z.real - 1)
    beta = 1 - z.real
    ax2.plot(grid, W, color=colors[idx], linewidth=0.9, label=f"$\\ell = {ell}$  ($\\beta_\\ell = {beta:.3g}$)")
    ax2.plot(grid, pred, color=colors[idx], linestyle="--", linewidth=0.9)
    print(f"  d(n) l={ell}: empirical {W[-1]:.4f}, Selberg-Delange {pred[-1]:.4f}, beta {beta:.4f}")
ax2.set_xscale("log")
ax2.set_yscale("log")
ax2.set_xlabel("$N$", fontsize=10)
ax2.set_ylabel("$|N^{-1}\\sum_{n\\leq N} d(n)^{i\\ell\\xi}|$", fontsize=10)
ax2.set_title("(b) $c = 2$: modes of $d(n)$ decay like $(\\log N)^{-\\beta_\\ell}$ (dashed: leading term)",
              fontsize=10)
ax2.legend(fontsize=8.5, loc="center right")  # off the l = 1 trace

plt.tight_layout()
plt.savefig(f"{OUT}/fig_two_regimes.pdf", bbox_inches="tight", dpi=300)
print(f"wrote {OUT}/fig_two_regimes.pdf")
