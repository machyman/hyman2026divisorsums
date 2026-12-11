"""create_limitlaw_fig.py -- Figure 2 (fig:limitlaw), the limit law of Theorem A.

Paper: Figure 2, file fig_limitlaw.pdf; Theorem A (thm:A) and Theorem 3.8 (thm:rotating).

(a) k = 1: the observed digit-1 frequency of sigma(n), n <= N, plotted against the rotation r_N = log10 N mod 1
    for N between 10^4 and 5*10^5 (3000 values, log-spaced), and the limit curve F_1(r) = nu_1([0, log10 2) - r)
    from the Fourier coefficients c_h(g_1)/(1 + i h xi), h <= 150.
(b) k = 1..10: D(nu_k) from the Fourier coefficients, the empirical discrepancy of {log10 sigma_k(n)}_{n <= 10^6},
    the wrapped-exponential value D(q_delta), delta = ln10/k, and ln10/(8k).
Euler products run over primes <= 2*10^5 with prime powers a <= 40, as in tables/thmA_check.py.
Palette: #1f77b4 and #d62728 (chosen to stay distinct under colour-vision deficiency) plus grey and black;
every series also differs by marker or line style. No random numbers.

Usage:        python3 -I create_limitlaw_fig.py OUTDIR
Output:       OUTDIR/fig_limitlaw.pdf, OUTDIR/fig_limitlaw_data.json (the plotted values) and
              OUTDIR/fig_limitlaw_preview.png; the ranges of F_1 and of the observed frequency on stdout.
Dependencies: numpy, matplotlib.
Run time:     about 35 seconds.
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({'font.family': 'serif'})
OUT = sys.argv[1]
alpha = 2 * np.pi / np.log(10)
X = 200_000
sv = np.ones(X + 1, bool); sv[:2] = False
for i in range(2, int(X**0.5) + 1):
    if sv[i]:
        sv[i * i::i] = False
P = np.nonzero(sv)[0].astype(float)
A, H = 40, 150
hs = np.arange(1, H + 1)


def coeffs(k):
    """Fourier coefficients c_h(g_k)/(1 + i k h xi) of nu_k, for the modes hs."""
    a = np.arange(1, A + 1)[None, :]
    p = P[:, None]
    g = (1 - p ** (-k * (a + 1))) / (1 - p ** (-k))
    c = np.array([np.prod((1 - 1 / P) * (1 + np.sum(np.exp(1j * h * alpha * np.log(g)) * p ** (-a), axis=1))) for h in hs])
    return c / (1 + 1j * k * hs * alpha)


def D_nu(ah):
    """Discrepancy D(nu) = max - min of F(u) - u on a grid, from the Fourier coefficients ah."""
    u = np.linspace(0, 1, 20001)[:, None]
    E = np.sum(2 * np.real(ah[None, :] * (1 - np.exp(-2j * np.pi * hs[None, :] * u)) / (2j * np.pi * hs[None, :])), axis=1)
    return float(E.max() - E.min())


def D_q(k):
    """Discrepancy D(q_delta) of the wrapped exponential, delta = ln 10 / k."""
    d = np.log(10) / k
    u = np.linspace(0, 1, 200001)
    return float(np.max(u - np.expm1(d * u) / np.expm1(d)))


def D_emp(k, N):
    """Empirical extreme discrepancy of {log10 sigma_k(n)}, n <= N."""
    s = np.zeros(N + 1)
    for d in range(1, N + 1):
        s[d::d] += float(d) ** (-k)
    n = np.arange(1, N + 1)
    y = np.sort(np.mod(k * np.log10(n) + np.log10(s[1:]), 1.0))
    i = np.arange(1, N + 1) / N
    return float(1.0 / N + np.max(i - y) - np.min(i - y))


# (a)
a1 = coeffs(1)
lo, hi = 0.0, np.log10(2.0)
ch = (np.exp(-2j * np.pi * hs * lo) - np.exp(-2j * np.pi * hs * hi)) / (2j * np.pi * hs)
r = np.linspace(0, 1, 2001)
phi = hi + 2 * np.real(np.sum(ch[None, :] * np.exp(2j * np.pi * hs[None, :] * r[:, None]) * a1[None, :], axis=1))
Nmax = 500_000
s = np.zeros(Nmax + 1)
for d in range(1, Nmax + 1):
    s[d::d] += d
lead = (s[1:] / 10 ** np.floor(np.log10(s[1:]))).astype(int)
f1 = np.cumsum(lead == 1) / np.arange(1, Nmax + 1)
Ns = np.unique(np.round(np.logspace(4, np.log10(Nmax), 3000)).astype(int))
rN = np.mod(np.log10(Ns), 1.0)
obs = f1[Ns - 1]

# (b)
ks = list(range(1, 11))
Dnu = [D_nu(coeffs(k)) for k in ks]
Demp = [D_emp(k, 1_000_000) for k in ks]
Dq = [D_q(k) for k in ks]
asym = [float(np.log(10) / (8 * k)) for k in ks]

json.dump({"phi1_min": float(phi.min()), "phi1_max": float(phi.max()),
           "obs_min": float(obs.min()), "obs_max": float(obs.max()),
           "k": ks, "D_nu": Dnu, "D_emp_N1e6": Demp, "D_q": Dq, "ln10_8k": asym},
          open(os.path.join(OUT, "fig_limitlaw_data.json"), "w"), indent=1)

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7, 6.6))
ax1.scatter(rN, 100 * obs, s=14, color="#1f77b4", alpha=0.35, linewidths=0, label="observed, $10^4 \\leq N \\leq 5 \\times 10^5$")
ax1.plot(r, 100 * phi, color="#d62728", linewidth=0.8, label="limit $F_1(r)$")
ax1.axhline(100 * np.log10(2), color="#666666", linestyle="--", linewidth=0.9, label="Benford 30.1%")
ax1.set_xlabel("rotation $r = \\log_{10} N$ modulo 1", fontsize=10)
ax1.set_ylabel("digit-1 frequency of $\\sigma(n)$ (%)", fontsize=10)
ax1.set_title("(a) The digit-1 frequency is a function of the rotation", fontsize=10)
ax1.set_xlim(0, 1)
ax1.set_ylim(15, 52)
ax1.legend(fontsize=8.5, loc="upper right", ncol=1, markerscale=1.2, framealpha=0.95)

ax2.plot(ks, asym, color="black", linestyle="--", linewidth=0.9, label="$\\ln 10/(8k)$")
ax2.plot(ks, Dq, color="#666666", linestyle=":", linewidth=1.2, marker="^", markersize=4, label="$D(q_\\delta)$, no arithmetic part")
ax2.plot(ks, Dnu, color="#d62728", linewidth=1.2, marker="o", markersize=5, label="limit $D(\\nu_{\\sigma_k})$")
ax2.plot(ks, Demp, linestyle="none", marker="s", markersize=8, markerfacecolor="none", markeredgecolor="#1f77b4",
         markeredgewidth=1.0, label="empirical $D_N(\\sigma_k)$, $N = 10^6$")
ax2.set_xscale("log")
ax2.set_yscale("log")
ax2.set_xticks(ks)
ax2.set_xticklabels([str(k) for k in ks])
ax2.minorticks_off()
yt = [0.03, 0.05, 0.1, 0.2, 0.3]
ax2.set_yticks(yt)
ax2.set_yticklabels([f"{v:g}" for v in yt])
ax2.set_xlabel("$k$", fontsize=10)
ax2.set_ylabel("discrepancy modulo 1", fontsize=10)
ax2.set_title("(b) The discrepancy converges, to $\\ln 10/(8k) + O(k^{-2})$", fontsize=10)
ax2.grid(True, which="major", color="#dddddd", linewidth=0.5)
ax2.legend(fontsize=8.5, loc="lower left")
plt.tight_layout()
plt.savefig(os.path.join(OUT, "fig_limitlaw.pdf"), bbox_inches="tight", dpi=300)
plt.savefig(os.path.join(OUT, "fig_limitlaw_preview.png"), bbox_inches="tight", dpi=110)
print("phi1 range", phi.min(), phi.max(), "obs range", obs.min(), obs.max())
for k, a, b, c, d in zip(ks, Dnu, Demp, Dq, asym):
    print(f"k={k:2d} D_nu={a:.5f} D_emp={b:.5f} D_q={c:.5f} ln10/8k={d:.5f}")
