# Other checks (`checks/`)

Part of [hyman2026divisorsums](../README.md), the code and certificates for *Leading Digits of Divisor Sums: Explicit Oscillations and the Diophantine Discrepancy of d(n)*.
Run these commands from inside this folder.

| Command | What it checks | Log |
|---|---|---|
| `python3 -I cert_A1_iv.py` | interval enclosure of A1 in Proposition 6.3: within 2.2e-8 of -1.2672368 + 1.3719147i | `cert_A1_iv_log.txt` |
| `python3 -I cert_phi1_iv.py` | ball-arithmetic enclosure of the digit-1 limit points of sigma(n) (Section 7.3): 0.1866 and 0.4258 lie within 2e-4 of the extreme limit points; planted faults rejected | `cert_phi1_iv_log.txt` |
| `python3 -I cert_A1.py` | floating-point evaluation of A1 with the primes below 2e8 and an a priori error bound | `cert_A1_log.txt` |
| `python3 -I check_A1.py` | an independent float evaluation of A1 (primes below 2e6) | `check_A1_log.txt` |
| `python3 -I check_tableS1.py` | Supplement Table S1: 40-digit values and their distance to the six-decimal rounding boundaries | `check_tableS1_log.txt` |
| `python3 -I second_digit_exact.py` | Supplement Section S9: second-digit maxima from exact integer prefixes, N = 4e6 | `second_digit_exact_log.txt` |
| `python3 -I recovery_interval_check.py` | the interval condition of Supplement Section S8, step (iv) | `recovery_interval_log.txt` |
| `python3 -I dioph3_check.py` | a numerical sanity check of the Diophantine lemma for theta = log10 2 | `dioph3_check_log.txt` |
| `python3 verify_s3.py` | an independent re-derivation of Table 4 entries, D_u(sigma_k), the Euler products c_l(g_k) and related quantities | (prints) |
| `python3 convergents.py` | the d(n) modes at the continued-fraction denominators of log10 2 and their Selberg-Delange leading terms (Table 2) | (prints) |
