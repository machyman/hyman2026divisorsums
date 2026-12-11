# Certificates (`certificates/`)

Part of [hyman2026divisorsums](../README.md), the code and certificates for *Leading Digits of Divisor Sums: Explicit Oscillations and the Diophantine Discrepancy of d(n)*.
Run these commands from inside this folder.

Each certificate prints PASS or FAIL for every inequality it checks and then runs planted faults
(tightened constants that are false), which it must reject. A failed inequality or an accepted fault gives a
non-zero exit status. Supplement Table S3 lists what each one certifies. Script headers cite
statements by their LaTeX labels (for example prop:monotonicity), which are stable across versions; a theorem
number in a header may refer to an earlier draft.

| Command | What it certifies | Logged result |
|---|---|---|
| `python3 -I certify.py certify_output.json` | Prop. prop:monotonicity for k <= 4 and its constants; the Gaussian bound (k <= 7 directly, k >= 8 by the stated bound); phase signs and the arg bound of Cor. 3.14 for k <= 6; bounds on the higher modes | ALL PASS, 6 planted faults rejected (`certify_log.txt`) |
| `python3 -I cert_dn.py` | constants for d(n) | ALL PASS, 2 planted faults rejected (`cert_dn_log.txt`) |
| `python3 -I cert_misc.py certify_output.json` | second-digit constants (Supplement), monotonicity for k >= 5, a constant of the main bound | ALL PASS, 2 planted faults rejected (`cert_misc_log.txt`) |
| `python3 -I cert_s7.py` | the Diophantine lemmas and bounds for d(n) and n^k d(n), Supplement Lemmas S7.3 and S7.5, partial quotients of log10 2 | ALL PASS, 6 planted faults rejected (`cert_s7_log.txt`) |
| `python3 -I cert_s29.py` | constants in the lemmas behind Theorem C, Theorem 5.10 (including 14.5640221 and 135.898431 in part (iv)) and Theorem D | 16/16 PASS, 5 planted faults rejected (`cert_s29_log.txt`) |
| `python3 -I cert_s30.py` | the bound 1.56 on the sum of local arguments in Cor. 3.14 for every real k >= 1; a float check that delta_N is largest at p = 2 | ALL PASS, 1 planted fault rejected (`cert_s30_log.txt`) |

Prime sums run over p <= 10^6 or 10^7 in intervals, with the tails over larger primes bounded by the
corresponding sums over all integers; each script states its tail bounds in its header.
