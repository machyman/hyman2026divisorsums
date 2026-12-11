"""second_digit_exact.py -- the second-digit maxima of Supplement Section S9, recounted from exact
integer prefixes.

Paper: Supplement Section S9 and Proposition S9.1 (prop:second_digit). The same maxima come from
tables/make_tables.py in floating point; this script confirms them without logarithms.

sigma_k(n) is computed exactly in Python integers from a smallest-prime-factor sieve; the first two digits
are read from the decimal string, so no floating-point logarithm is involved. For k = 1, 2, 3 and N = 4e6 it
prints the largest |P(d2 | d1) - P_B(d2 | d1)| over all digit pairs, with the maximizing pair and its exact
count.

Usage:        python3 -I second_digit_exact.py [N]        (default N = 4e6)
Output:       one line per k on stdout. Recorded output: second_digit_exact_log.txt.
Dependencies: numpy.
Run time:     about 12 seconds.
"""
import math
import sys

import numpy as np

N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 4_000_000

spf = np.zeros(N + 1, dtype=np.int64)
for i in range(2, N + 1):
    if spf[i] == 0:
        spf[i::i][spf[i::i] == 0] = i
spf = spf.tolist()

for k in (1, 2, 3):
    sig = [0] * (N + 1)
    sig[1] = 1
    for n in range(2, N + 1):
        p = spf[n]
        m, pa = n, 1
        while m % p == 0:
            m //= p
            pa *= p
        # sigma_k(p^a) = (p^{k(a+1)} - 1)/(p^k - 1)
        pk = p ** k
        local = (pa ** k * pk - 1) // (pk - 1)
        sig[n] = sig[m] * local
    cnt = [[0] * 10 for _ in range(10)]
    for n in range(1, N + 1):
        s = str(sig[n])
        if len(s) == 1:  # one-digit values have significand d.0, so second digit 0
            s += "0"
        cnt[int(s[0])][int(s[1])] += 1
    worst = (0.0, None)
    for a in range(1, 10):
        tot = sum(cnt[a])
        for b in range(10):
            pb = math.log10(1 + 1 / (10 * a + b)) / math.log10(1 + 1 / a)
            dev = abs(cnt[a][b] / tot - pb)
            if dev > worst[0]:
                worst = (dev, (a, b, cnt[a][b], tot))
    print(f"k={k}: max deviation {worst[0]:.10f} at (d1, d2, count, total) = {worst[1]}")
