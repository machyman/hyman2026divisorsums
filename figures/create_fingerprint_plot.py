#!/usr/bin/env python3
"""create_fingerprint_plot.py -- Supplement Figure S1 (fig:fingerprint), the digit fingerprint (D_u, L_f).

Paper: Supplement Figure S1, file fig_fingerprint.pdf.

Each function is a point (D_u, L_f): sigma_1, ..., sigma_6 (L_f > 0) and J_1 = phi, J_2, J_3 (L_f < 0). The
values are typed in from the output of compute_classification.py. Shading marks the two prime-bias classes,
a star marks the Benford limit at the origin, and an inset magnifies the sigma_3, ..., sigma_6 cluster near
the origin.

Usage:        python3 -I create_fingerprint_plot.py
Inputs:       none (the data are in the script).
Output:       fig_fingerprint.pdf and fig_fingerprint.png in this folder.
Dependencies: matplotlib, numpy.
Run time:     about a second.
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1.inset_locator import inset_axes, mark_inset
import os

plt.rcParams.update({
    'font.size': 11,
    'font.family': 'serif',
    'axes.labelsize': 12,
    'xtick.labelsize': 10,
    'ytick.labelsize': 10,
    'legend.fontsize': 9,
    'figure.dpi': 300,
    'savefig.dpi': 300,
    'savefig.bbox': 'tight',
    'text.usetex': False,
})

# Data from computation
sigma_k = {
    1: (0.3474, 0.38403),
    2: (0.1702, 0.15923),
    3: (0.0860, 0.07315),
    4: (0.0435, 0.03479),
    5: (0.0219, 0.01683),
    6: (0.0110, 0.00822),
}

jordan_k = {
    1: (0.5571, -0.58006),  # φ(n)
    2: (0.2154, -0.19603),
    3: (0.0970, -0.08150),
}

fig, ax = plt.subplots(figsize=(7, 6))

# ---- MAIN PANEL ----

# σ_k family
for k, (Du, Lf) in sigma_k.items():
    ax.plot(Du, Lf, 'o', color='#2166ac', markersize=7, zorder=5,
            markeredgecolor='white', markeredgewidth=0.8)

# σ_1, σ_2 labels in main panel (well-separated points)
ax.annotate(r'$\sigma_1$', xy=sigma_k[1], xytext=(10, 6),
            textcoords='offset points', fontsize=10, color='#2166ac')
ax.annotate(r'$\sigma_2$', xy=sigma_k[2], xytext=(10, 6),
            textcoords='offset points', fontsize=10, color='#2166ac')

# σ_3..σ_6 labels handled in the inset below.

# Progression line for σ_k
sigma_Du = [sigma_k[k][0] for k in range(1, 7)]
sigma_Lf = [sigma_k[k][1] for k in range(1, 7)]
ax.plot(sigma_Du, sigma_Lf, '-', color='#2166ac', alpha=0.3, linewidth=1, zorder=1)

# J_k family
for k, (Du, Lf) in jordan_k.items():
    ax.plot(Du, Lf, 's', color='#b2182b', markersize=7, zorder=5,
            markeredgecolor='white', markeredgewidth=0.8)

# J_k labels, all in the main panel
ax.annotate(r'$\varphi = J_1$', xy=jordan_k[1], xytext=(10, -4),
            textcoords='offset points', fontsize=10, color='#b2182b')
ax.annotate(r'$J_2$', xy=jordan_k[2], xytext=(10, 6),
            textcoords='offset points', fontsize=10, color='#b2182b')
ax.annotate(r'$J_3$', xy=jordan_k[3], xytext=(10, 6),
            textcoords='offset points', fontsize=10, color='#b2182b')

# Progression line for J_k
jordan_Du = [jordan_k[k][0] for k in range(1, 4)]
jordan_Lf = [jordan_k[k][1] for k in range(1, 4)]
ax.plot(jordan_Du, jordan_Lf, '-', color='#b2182b', alpha=0.3, linewidth=1, zorder=1)

# Benford limit star (main panel)
ax.plot(0, 0, '*', color='#444444', markersize=14, zorder=6,
        markeredgecolor='white', markeredgewidth=0.6)
ax.annotate('Benford limit\n$(k \\to \\infty)$', xy=(0, 0),
            xytext=(-2, -36), textcoords='offset points',
            fontsize=8.5, color='#444444', fontstyle='italic',
            ha='left', va='top',
            arrowprops=dict(arrowstyle='-', color='#888888',
                            lw=0.5, alpha=0.6))

# Main-panel axis styling
ax.axhline(y=0, color='#999999', linewidth=0.5, linestyle='-', zorder=0)
ax.axvline(x=0, color='#999999', linewidth=0.5, linestyle='-', zorder=0)

# Phase-class shaded regions
ax.fill_between([0, 0.7], 0, 0.6, alpha=0.04, color='#2166ac', zorder=0)
ax.fill_between([0, 0.7], -0.7, 0, alpha=0.04, color='#b2182b', zorder=0)

# Phase-class labels, in empty regions away from the inset (upper right)
ax.text(0.04, 0.46, '$\\mathcal{O}^+$ ($\\sigma_k$ family)', fontsize=9.5,
        color='#2166ac', alpha=0.75, ha='left', va='center',
        fontstyle='italic', fontweight='bold')
ax.text(0.56, -0.50, '$\\mathcal{O}^-$\n($J_k$ family)', fontsize=9.5,
        color='#b2182b', alpha=0.75, ha='center', va='center',
        fontstyle='italic', fontweight='bold')

ax.set_xlabel(r'Pretentious distance $\mathbb{D}_u$')
ax.set_ylabel(r'Logarithmic bias $L_f$')
ax.set_xlim(-0.05, 0.68)
ax.set_ylim(-0.72, 0.55)
ax.grid(True, alpha=0.15, linestyle='-', linewidth=0.5)

# ---- INSET ZOOM: σ_3..σ_6 cluster near origin ----
axins = inset_axes(ax, width="38%", height="32%",
                    bbox_to_anchor=(0, 0, 1, 1),
                    bbox_transform=ax.transAxes, loc='upper right',
                    borderpad=1.0)

# Replot σ_3..σ_6 in inset with staggered label offsets
inset_label_offsets = {
    3: (8, 6),     # upper-right
    4: (8, 6),     # upper-right
    5: (8, -12),   # lower-right of its own point
    6: (-16, 6),   # upper-left of its own point
}
for k in [3, 4, 5, 6]:
    Du, Lf = sigma_k[k]
    axins.plot(Du, Lf, 'o', color='#2166ac', markersize=7, zorder=5,
               markeredgecolor='white', markeredgewidth=0.8)
    off = inset_label_offsets[k]
    axins.annotate(f'$\\sigma_{{{k}}}$', xy=(Du, Lf), xytext=off,
                    textcoords='offset points', fontsize=9.5, color='#2166ac')

# Replot σ-progression line in inset
axins.plot(sigma_Du, sigma_Lf, '-', color='#2166ac', alpha=0.3, linewidth=1, zorder=1)

# Replot Benford limit at origin in inset
axins.plot(0, 0, '*', color='#444444', markersize=11, zorder=6,
            markeredgecolor='white', markeredgewidth=0.6)

# Inset axis limits: tight around the σ_3..σ_6 cluster and the origin
axins.set_xlim(-0.005, 0.105)
axins.set_ylim(-0.005, 0.10)
axins.set_xticks([0, 0.05, 0.10])
axins.set_yticks([0, 0.05, 0.10])
axins.tick_params(labelsize=8)
axins.grid(True, alpha=0.2, linestyle='-', linewidth=0.4)
axins.set_facecolor('#fafbfc')

# Connect inset to the region it zooms into (rectangle on main plot)
mark_inset(ax, axins, loc1=2, loc2=4, fc="none", ec='#666666',
            lw=0.6, alpha=0.7, ls='--')

# Inset title
axins.text(0.04, 0.96, r'Detail: $\sigma_3, \ldots, \sigma_6$', transform=axins.transAxes,
           fontsize=8, va='top', ha='left', color='#444444')  # inside the inset, off the frame

# ---- LEGEND ----
from matplotlib.lines import Line2D
legend_elements = [
    Line2D([0], [0], marker='o', color='w', markerfacecolor='#2166ac',
           markersize=8, markeredgecolor='white', label=r'$\sigma_k(n)$'),
    Line2D([0], [0], marker='s', color='w', markerfacecolor='#b2182b',
           markersize=8, markeredgecolor='white', label=r'$J_k(n)$'),
    Line2D([0], [0], marker='*', color='w', markerfacecolor='#444444',
           markersize=11, markeredgecolor='white', label='Benford limit'),
]
ax.legend(handles=legend_elements, loc='lower left', framealpha=0.95)

plt.tight_layout()

out_dir = os.path.dirname(os.path.abspath(__file__))
plt.savefig(os.path.join(out_dir, 'fig_fingerprint.pdf'), format='pdf')
plt.savefig(os.path.join(out_dir, 'fig_fingerprint.png'), format='png')
plt.close()
print("Fingerprint scatter plot saved (with inset zoom).")
