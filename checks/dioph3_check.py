"""dioph3_check.py -- numerical sanity check of Lemma 5.7 (the Diophantine sum, third form).

Paper: Lemma 5.7 (lem:dioph3). Its constants are certified separately, by interval arithmetic, in
certificates/cert_s29.py.

For theta = log10 2 and nu = 1, c = 1/44, the hypothesis ||h theta|| >= c h^{-nu} holds for all h < q_40
(the partial quotients a_1, ..., a_40 are at most 42, and the best-approximation bound gives
||h theta|| > 1/((a_{i+1}+2) h)); it is checked directly for h <= 10^6. The sum over h <= 10^6 is compared
with 21/Q^2, Q = floor((c sqrt(lambda))^{1/nu}); the omitted tail h > 10^6 is below 1e-6, far below 21/Q^2
in the range tested.

Usage:        python3 -I dioph3_check.py
Output:       the sums and the bound for each lambda on stdout. Recorded output: dioph3_check_log.txt.
Dependencies: numpy.
Run time:     under a second.
"""
import numpy as np

theta = np.log10(2.0)
h = np.arange(1, 1_000_001, dtype=np.float64)
d = np.abs(h * theta - np.round(h * theta))
c, nu = 1 / 44, 1.0
assert np.all(d >= c * h ** (-nu)), "hypothesis fails"
print("hypothesis ||h theta|| >= h^-1/44 holds for h <= 1e6; min ratio", (d * h).min() * 44)
for lam in [1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8]:
    Q = int(np.floor((c * np.sqrt(lam)) ** (1 / nu)))
    if Q < 1:
        continue
    S = np.sum(np.exp(-lam * d ** 2) / h ** 2)
    print(f"lambda={lam:8.0e} Q={Q:5d} sum={S:.3e} 21/Q^2={21/Q**2:.3e} ratio={S*Q**2/21:.3f}")
