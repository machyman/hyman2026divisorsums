# Figures (`figures/`)

Part of [hyman2026divisorsums](../README.md), the code and certificates for *Leading Digits of Divisor Sums: Explicit Oscillations and the Diophantine Discrepancy of d(n)*.
Run these commands from inside this folder.

| Script | Output | Command |
|---|---|---|
| create_digit1_oscillation.py | Fig. 1 | `python3 create_digit1_oscillation.py` (writes beside the script) |
| create_limitlaw_fig.py | Fig. 2 | `python3 -I create_limitlaw_fig.py OUTDIR` |
| create_Ak_decay_fig.py | Fig. 3 | `python3 create_Ak_decay_fig.py ../tables/make_tables_output.json OUTDIR` |
| create_two_regimes_fig.py | Fig. 4 | `python3 create_two_regimes_fig.py OUTDIR` |
| create_thmD_fig.py | Fig. 5 | `python3 -I create_thmD_fig.py OUTDIR` |
| create_fingerprint_plot.py | Fig. S1 | `python3 create_fingerprint_plot.py` |
| create_figures_v3.py | Fig. S2 | `python3 create_figures_v3.py` |
| compute_classification.py | Table 5 | `python3 compute_classification.py` |

The PDFs in this folder are the figures as printed in v4_0_0. Figures 1, 2 and 4 and Supplement Figure S2 were redrawn for the notation change (axis and legend labels only); the others are unchanged since v3_1_0.
