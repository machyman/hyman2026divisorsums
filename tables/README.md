# Tables (`tables/`)

Part of [hyman2026divisorsums](../README.md), the code and certificates for *Leading Digits of Divisor Sums: Explicit Oscillations and the Diophantine Discrepancy of d(n)*.
Run these commands from inside this folder.

- `python3 make_tables.py OUTDIR` writes `make_tables_output.json`: every value in Table 4, Supplement
  Table S2, the moment table of Supplement Section S6, the phase comparisons of
  Section 7.2 and the second-digit maxima of Supplement Section S9.
- `python3 -I thmA_check.py`: Table 6 (limiting discrepancy of sigma_k) and the digit-1 limit points of
  sigma(n), with 2048 Fourier modes.
- `python3 -I thmD_check.py`: Table 3 and the constants of Theorem D.
- `python3 -I regularization_check.py OUTJSON`: the numerics after Corollary 6.2.
