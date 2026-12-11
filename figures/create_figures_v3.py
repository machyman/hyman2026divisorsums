#!/usr/bin/env python3
"""create_figures_v3.py -- Supplement Figure S2 (fig:sigma_oscillation), the significand density of sigma(n).

Paper: Supplement Figure S2, file fig2_sigma_oscillation.pdf.

sigma(n) is computed exactly for n <= N = 500,000 by a divisor sieve, and its significands are binned into
100 bins on [1, 10). The oscillatory model (1/(s ln 10))(1 + A cos(2 pi log10 s + phi)) is fitted by least
squares (differential evolution, seed 42) and drawn over the histogram with the Benford density 1/(s ln 10).
The script also prints the variance reduction of the fitted model relative to Benford and relative to the
best-fit generalized Benford density (1 - beta) s^{-beta}/(10^{1-beta} - 1).

Usage:        python3 -I create_figures_v3.py
Inputs:       none.
Output:       fig2_sigma_oscillation.pdf and fig2_sigma_oscillation.png in this folder; the fitted A and phi
              and the variance reductions on stdout.
Dependencies: numpy, scipy, matplotlib.
Run time:     about 2 seconds.
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import minimize_scalar, differential_evolution

plt.rcParams.update({
    'font.size': 11,
    'font.family': 'serif',
    'axes.labelsize': 12,
    'axes.titlesize': 12,
    'xtick.labelsize': 10,
    'ytick.labelsize': 10,
    'legend.fontsize': 10,
    'figure.figsize': (6, 4),
    'figure.dpi': 300,
    'savefig.dpi': 300,
    'savefig.bbox': 'tight',
    'text.usetex': False,
})

alpha = 2 * np.pi / np.log(10)

# ============================================================
# Compute sigma(n) and significand data
# ============================================================
N = 500_000
print(f"Computing sigma(n) for n = 1 to {N:,}...")
sigma = np.zeros(N + 1, dtype=np.int64)
for d in range(1, N + 1):
    sigma[d::d] += d

# Extract significands
import math
significands = np.zeros(N)
for i in range(1, N + 1):
    v = float(sigma[i])
    exp = math.floor(math.log10(v))
    significands[i-1] = v / (10.0**exp)

print("Significands computed.")

# ============================================================
# Fit oscillatory model at N=500K
# ============================================================
nbins = 100
bin_edges = np.linspace(1, 10, nbins + 1)
counts, _ = np.histogram(significands, bins=bin_edges)
bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
bin_width = 9.0 / nbins
empirical_density = counts / (N * bin_width)

benford_density = 1.0 / (bin_centers * np.log(10))

def model_density(s, A, phi):
    """Oscillatory significand density (1/(s ln 10))(1 + A cos(2 pi log10 s + phi))."""
    return (1.0 / (s * np.log(10))) * (1 + A * np.cos(2 * np.pi * np.log10(s) + phi))

def residual(params):
    """Squared error of the oscillatory model against the empirical histogram."""
    A, phi = params
    model = model_density(bin_centers, A, phi)
    return np.sum((empirical_density - model)**2)

result = differential_evolution(residual, [(0, 2), (-np.pi, np.pi)], seed=42, tol=1e-12)
A_fit, phi_fit = result.x
print(f"Fitted: A = {A_fit:.4f}, phi = {phi_fit:.4f} rad")

# ============================================================
# Variance reduction computation
# ============================================================
fitted_model = model_density(bin_centers, A_fit, phi_fit)
SS_total = np.sum((empirical_density - benford_density)**2)
SS_oscillatory = np.sum((empirical_density - fitted_model)**2)

# Best-fit GBL
def gbl_density(s, beta):
    """Generalized Benford density (1 - beta) s^{-beta}/(10^{1-beta} - 1) on [1, 10)."""
    if abs(beta - 1) < 1e-10:
        return 1.0 / (s * np.log(10))
    return (1 - beta) * s**(-beta) / (10**(1-beta) - 1)

def gbl_residual(beta):
    """Squared error of the generalized Benford density against the empirical histogram."""
    model = gbl_density(bin_centers, beta)
    return np.sum((empirical_density - model)**2)

gbl_result = minimize_scalar(gbl_residual, bounds=(0.01, 5.0), method='bounded')
beta_fit = gbl_result.x
gbl_fitted = gbl_density(bin_centers, beta_fit)
SS_gbl = np.sum((empirical_density - gbl_fitted)**2)

var_reduction_vs_benford = 1 - SS_oscillatory / SS_total
var_reduction_vs_gbl = 1 - SS_oscillatory / SS_gbl

print(f"\nVariance reduction (oscillatory vs Benford): {var_reduction_vs_benford*100:.1f}%")
print(f"Best-fit GBL beta: {beta_fit:.4f}")
print(f"Variance reduction (oscillatory vs GBL): {var_reduction_vs_gbl*100:.1f}%")
print(f"Manuscript claims: 95.8% (vs best-fit GBL)")

# ============================================================
# FIGURE S2: Oscillatory Significand Density
# ============================================================
print("\nGenerating Figure 2...")

s = np.linspace(1, 10, 500)
rho_benford = 1 / (s * np.log(10))
rho_fitted = model_density(s, A_fit, phi_fit)

fig, ax = plt.subplots(figsize=(6, 4))

# Empirical histogram
ax.bar(bin_centers, empirical_density, width=bin_width*0.85, 
       color='lightsteelblue', edgecolor='steelblue', linewidth=0.3,
       alpha=0.7, label='Empirical', zorder=2)

# Benford baseline
ax.plot(s, rho_benford, 'k--', linewidth=1.5, label="Benford's Law", alpha=0.7, zorder=3)

# Fitted oscillatory model
ax.plot(s, rho_fitted, 'b-', linewidth=2, label='Oscillatory model', zorder=4)

# Shaded region between model and Benford
ax.fill_between(s, rho_benford, rho_fitted, alpha=0.15, color='blue', zorder=1)

ax.set_xlabel(r'Significand $s$')
ax.set_ylabel(r'Density $\psi(s)$')
ax.set_xlim(1, 10)
ax.set_ylim(0.0, 0.65)
ax.legend(loc='upper right', framealpha=0.95)
ax.grid(True, alpha=0.3, linestyle='-', linewidth=0.5)

# Parameter annotation: placed in the central whitespace between the
# descending fitted curve and the upper-right legend, above the empirical bars.
params_text = (r'$A = 0.46$ (N-indep.)' + '\n' +
               r'$N = 500{,}000$')
ax.annotate(params_text, xy=(5.0, 0.32), fontsize=9,
            bbox=dict(boxstyle='round,pad=0.4', facecolor='lightyellow',
                      edgecolor='goldenrod', alpha=0.95, linewidth=0.8))

plt.tight_layout()
import os
out_dir = os.path.dirname(os.path.abspath(__file__))
plt.savefig(os.path.join(out_dir, 'fig2_sigma_oscillation.pdf'), format='pdf')
plt.savefig(os.path.join(out_dir, 'fig2_sigma_oscillation.png'), format='png')
plt.close()
print("Figure 2 saved: fig2_sigma_oscillation.pdf")

