#!/usr/bin/env python3
"""create_digit1_oscillation.py -- Figure 1 (fig:digit1_oscillation), the leading-digit-1 frequency of sigma(n).

Paper: Figure 1, file fig0_digit1_oscillation.pdf.

sigma(n) is computed exactly for n <= 500,000 by a divisor sieve.
Top panel:    the frequency of leading digit 1 among sigma(1), ..., sigma(N), for 800 log-spaced N from 500 to
              500,000; it oscillates and never settles.
Bottom panel: the modulus |W(N)| = |N^-1 sum_{n<=N} sigma(n)^{i xi}|, xi = 2 pi / ln 10, against the
              constant A_1/2 = |c1(g_1)|/sqrt(1 + xi^2), about 0.230, with |c1(g_1)| = 0.668877 from the
              Euler product.

Usage:        python3 -I create_digit1_oscillation.py
Inputs:       none.
Output:       fig0_digit1_oscillation.pdf and fig0_digit1_oscillation.png in this folder; progress and the
              range of |W(N)| on stdout.
Dependencies: numpy, matplotlib.
Run time:     about 2 seconds.
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import os

plt.rcParams.update({
    'font.size': 11,
    'font.family': 'serif',
    'axes.labelsize': 12,
    'axes.titlesize': 12,
    'xtick.labelsize': 10,
    'ytick.labelsize': 10,
    'legend.fontsize': 10,
    'figure.dpi': 300,
    'savefig.dpi': 300,
    'savefig.bbox': 'tight',
    'text.usetex': False,
})

# Compute sigma(n) via sieve
N_MAX = 500_000
print(f"Computing sigma(n) for n = 1 to {N_MAX:,}...")
sigma = np.zeros(N_MAX + 1, dtype=np.int64)
for d in range(1, N_MAX + 1):
    sigma[d::d] += d

# Extract leading digits
print("Extracting leading digits...")
leading = np.zeros(N_MAX + 1, dtype=np.int8)
for n in range(1, N_MAX + 1):
    v = int(sigma[n])
    while v >= 10:
        v //= 10
    leading[n] = v

# Compute digit-1 frequency at many N values
sample_N = np.logspace(np.log10(500), np.log10(N_MAX), 800).astype(int)
sample_N = np.unique(sample_N)

digit1_freq = np.zeros(len(sample_N))
for i, N in enumerate(sample_N):
    count1 = np.sum(leading[1:N+1] == 1)
    digit1_freq[i] = count1 / N

# Compute modulus |W(N)| for bottom panel
alpha = 2 * np.pi / np.log(10)
log_sigma = np.log(sigma[1:N_MAX+1].astype(np.float64))
exp_sigma = np.exp(1j * alpha * log_sigma)
cumsum = np.cumsum(exp_sigma)

# Theoretical amplitude
c1_g_mod = 0.668877  # |c1(g_1)| from the Euler product
sqrt_factor = np.sqrt(1 + alpha**2)
A_half = c1_g_mod / sqrt_factor  # ≈ 0.230

mod_W = np.zeros(len(sample_N))
for i, N in enumerate(sample_N):
    W = cumsum[N-1] / N
    mod_W[i] = abs(W)

print(f"A_1/2 (theoretical) = {A_half:.4f}")
print(f"|W(N)| range over sampled N: [{mod_W.min():.4f}, {mod_W.max():.4f}]")
print(f"|W(N)| for N >= 10000: [{mod_W[sample_N >= 10000].min():.4f}, "
      f"{mod_W[sample_N >= 10000].max():.4f}]")

# ============================================================
# Create the figure: two panels
# ============================================================
print("Creating figure...")

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7, 5.5),
                                 gridspec_kw={'height_ratios': [3, 2]},
                                 sharex=True)

# TOP PANEL: Digit-1 frequency oscillation
ax1.plot(sample_N, digit1_freq * 100, color='#2166ac', linewidth=1.2,
         label=r"Digit-1 frequency of $\sigma(n)$", zorder=3)
ax1.axhline(y=30.1, color='#666666', linestyle='--', linewidth=1.0,
            label="Benford prediction (30.1%)", zorder=2)
ax1.axhline(y=100/9, color='#999999', linestyle=':', linewidth=0.8,
            label="Uniform (11.1%)", zorder=2)

ax1.fill_between(sample_N, digit1_freq * 100, 30.1,
                  alpha=0.08, color='#2166ac', zorder=1)

ax1.set_ylabel('Digit-1 frequency (%)')
ax1.set_ylim(10, 58)  # headroom so the legend clears the peaks
ax1.set_yticks([10, 15, 20, 25, 30, 35, 40, 45])
ax1.legend(loc='upper right', fontsize=9, framealpha=0.95, ncol=1)
ax1.grid(True, alpha=0.2, linestyle='-', linewidth=0.5)

# In-panel annotation for the headline value at N=500K
ax1.annotate('18.8%', xy=(500000, 18.8), fontsize=9, color='#2166ac',
            ha='right', va='top', xytext=(-5, -8), textcoords='offset points',
            fontweight='bold')

# "Phase drifts" annotation, inside the panel.
# Place at upper-left interior, well inside axes; uses transAxes for safe placement.
ax1.text(0.04, 0.86, 'Phase\ndrifts', transform=ax1.transAxes,  # off the curve
         fontsize=9, color='#2166ac', fontstyle='italic',
         ha='left', va='center',
         bbox=dict(boxstyle='round,pad=0.4', facecolor='white',
                   edgecolor='#2166ac', alpha=0.92, linewidth=1.0))

# BOTTOM PANEL: Modulus stabilization (y-axis 0.22 to 0.24)
ax2.plot(sample_N, mod_W, color='#b2182b', linewidth=1.0,
         label=r"$|W(N)| = |\frac{1}{N}\sum \sigma(n)^{i\xi}|$", zorder=3)
ax2.axhline(y=A_half, color='#666666', linestyle='--', linewidth=1.2,
            label=r"$A_1/2 = |\hat{c}_1(g)|/\sqrt{1+\xi^2} \approx 0.230$",
            zorder=2)

ax2.set_xlabel(r'$N$')
ax2.set_ylabel(r'$|W(N)|$')
ax2.set_xscale('log')
ax2.set_ylim(0.225, 0.235)
ax2.set_yticks([0.225, 0.2275, 0.230, 0.2325, 0.235])
ax2.legend(loc='upper right', fontsize=9, framealpha=0.95)
ax2.grid(True, alpha=0.2, linestyle='-', linewidth=0.5)

# "Amplitude stabilizes" annotation, inside the panel.
ax2.text(0.04, 0.30, 'Amplitude\nstabilizes', transform=ax2.transAxes,
         fontsize=9, color='#b2182b', fontstyle='italic',
         ha='left', va='center',
         bbox=dict(boxstyle='round,pad=0.4', facecolor='white',
                   edgecolor='#b2182b', alpha=0.92, linewidth=1.0))

plt.tight_layout()

out_dir = os.path.dirname(os.path.abspath(__file__))
out_pdf = os.path.join(out_dir, 'fig0_digit1_oscillation.pdf')
out_png = os.path.join(out_dir, 'fig0_digit1_oscillation.png')
plt.savefig(out_pdf, format='pdf')
plt.savefig(out_png, format='png')
plt.close()
print(f"Figure saved: {out_pdf}")
print(f"Figure saved: {out_png}")
