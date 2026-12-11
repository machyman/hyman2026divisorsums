"""certify.py -- interval-arithmetic certificates for the floating-point steps inside four proofs.

Paper: Proposition 3.11 (prop:monotonicity), Supplement Proposition S6.3 (prop:effective_bound, the
effective Gaussian bound), Corollary 3.14 (cor:phase_opposition) and Theorem 3.10 (thm:main). Listed in
Supplement Table S3. cert_misc.py reads the JSON file that this script writes.

Every number is an mpmath.iv interval (outward rounding, 80-bit working precision). Euler products
are evaluated in intervals over the primes p <= X, with
  * the prime-power series truncated at a_max(p) and its remainder sum_{a > a_max} p^{-a} = p^{-a_max}/(p-1)
    added to the real and imaginary parts as a symmetric interval, and
  * the primes p > X bounded by |L_p - 1| <= e_p := l*xi*p^{-(k+1)}/(1 - p^{-k}) (proof of
    Proposition 3.11, valid for sigma_k and J_k and every k >= 1), whence
        |log|L_p|| <= e_p/(1 - e_p),   |arg L_p| <= (pi/2) e_p,
    and sum_{p > X} e_p <= l*xi/(1 - X^{-k}) * sum_{n > X} n^{-(k+1)} <= l*xi/(1 - X^{-k}) * X^{-k}/k.

Certified statements (each printed with its interval and PASS/FAIL under the names C1 to C5):
  C1  Proposition 3.11, k <= 4: A_1 > A_2 > A_3 > A_4 > A_5 (A_k = 2|c1(g_k)|/sqrt(1+k^2 xi^2)).
  C2  Proposition 3.11 constants: xi/(1-2^-5) < 2.82; 2^6 P(6) < 1.093; 3*1.093 <= 3.28.
  C3  Proposition S6.3: |eps_k| <= 0.05 for k <= 7, eps_k = |c1(g_k)| exp(xi^2 Du(sigma_k)^2/2) - 1;
      and the k >= 8 bound: max(xi^2 P(17)/2, -log(1 - 3.28*2^-9)) < log(1.007).
  C4  Corollary 3.14: arg c1 < 0 for sigma_k, > 0 for J_k, and |arg c1| <= 1.56 < pi, k <= 6.
  C5  Theorem 3.10: ||E_k||_2 <= 0.18 for k = 1, 2 (modes l = 2..10 plus tail 2/(k^2 xi^2 * 10));
      min(0.18, 0.42/k) < A_k/sqrt(2) for k = 1..4; A_5/sqrt(2) > 0.49/5 via the k >= 5 bound.
Planted faults: tightened versions of these claims are false and must be rejected by the same comparisons.

Usage:        python3 -I certify.py OUTJSON [X]
Inputs:       X, the prime cutoff (default 20000).
Output:       PASS or FAIL lines on stdout and every interval in OUTJSON; exit status 1 on any failure.
              Recorded output: certify_log.txt and certify_output.json.
Dependencies: mpmath, numpy.
Run time:     about 1 minute.
"""
import json
import sys

import numpy as np
from mpmath import iv, mp

iv.prec = 80
mp.prec = 80
OUT = sys.argv[1]
X = int(sys.argv[2]) if len(sys.argv) > 2 else 20000

s = np.ones(X + 1, dtype=bool)
s[:2] = False
for i in range(2, int(X ** 0.5) + 1):
    if s[i]:
        s[i * i::i] = False
PRIMES = [int(p) for p in np.nonzero(s)[0]]

PI = iv.pi
ALPHA = 2 * PI / iv.log(10)
ONE = iv.mpf(1)
TWO = iv.mpf(2)


def sym(r):
    """Return the interval [-b, b], where b is the upper end of r."""
    return iv.mpf([-r.b, r.b])


def lng_sigma(p, a, k):
    """log g(p^a) for sigma_k: log((1 - p^{-k(a+1)})/(1 - p^{-k}))."""
    P = iv.mpf(p)
    return iv.log((ONE - P ** (-k * (a + 1))) / (ONE - P ** (-k)))


def lng_jordan(p, a, k):
    """log g(p^a) for J_k: log(1 - p^{-k}) when a >= 1, and 0 when a = 0."""
    P = iv.mpf(p)
    return iv.log(ONE - P ** (-k)) if a >= 1 else iv.mpf(0)


def local(p, k, ell, lng):
    """Interval enclosures of log|L_p| and arg L_p."""
    P = iv.mpf(p)
    amax = 1
    while float(p) ** (-amax) > 2.0 ** -75:
        amax += 1
    re, im = iv.mpf(1), iv.mpf(0)
    for a in range(1, amax + 1):
        th = ell * ALPHA * lng(p, a, k)
        w = P ** (-a)
        re += iv.cos(th) * w
        im += iv.sin(th) * w
    rem = P ** (-amax) / (P - 1)
    re += sym(rem)
    im += sym(rem)
    f = ONE - ONE / P
    logmod = iv.log(f * f * (re * re + im * im)) / 2
    arg = iv.atan2(im, re)
    return logmod, arg


def euler(k, ell, fam):
    """Enclose log|c_l(g)| and arg c_l(g) for sigma_k or J_k: primes p <= X plus the bounded tail."""
    lng = lng_sigma if fam == "sigma" else lng_jordan
    lm, ar = iv.mpf(0), iv.mpf(0)
    for p in PRIMES:
        a, b = local(p, k, ell, lng)
        lm += a
        ar += b
    XX = iv.mpf(X)
    T = ell * ALPHA / (ONE - XX ** (-k)) * XX ** (-k) / k
    emax = ell * ALPHA / (XX * XX) / (ONE - XX ** (-k))
    lm += sym(T / (ONE - emax))
    ar += sym(PI / 2 * T)
    return lm, ar


def Psum(sexp):
    """Enclose P(s) = sum_p p^{-s}: primes p <= X plus the tail bound X^{1-s}/(s-1)."""
    v = iv.mpf(0)
    for p in PRIMES:
        v += iv.mpf(p) ** (-sexp)
    XX = iv.mpf(X)
    return v + iv.mpf([0, (XX ** (1 - sexp) / (sexp - 1)).b])


def Du2_sigma(k):
    """Enclose Du(sigma_k)^2 = sum_p log(1 + p^{-k})^2 / p, with the primes beyond X bounded."""
    v = iv.mpf(0)
    for p in PRIMES:
        P = iv.mpf(p)
        v += iv.log(ONE + P ** (-k)) ** 2 / P
    XX = iv.mpf(X)
    return v + iv.mpf([0, (XX ** (-2 * k) / (2 * k)).b])


def I(x):
    """Return the end points of the interval x as two floats, for the JSON output."""
    return [float(x.a), float(x.b)]


res = {"X": X, "n_primes": len(PRIMES), "precision_bits": iv.prec, "checks": {}}
chk = res["checks"]


def record(name, ok, **data):
    """Store a named check in the output and print PASS or FAIL with its data."""
    chk[name] = dict(data, result="PASS" if ok else "FAIL")
    print(f"{name}: {'PASS' if ok else 'FAIL'} {data}")


# C1 and the A_k intervals
A, logc1, argc1 = {}, {}, {}
for k in range(1, 8):
    lm, ar = euler(k, 1, "sigma")
    logc1[k], argc1[("sigma", k)] = lm, ar
    A[k] = 2 * iv.exp(lm) / iv.sqrt(ONE + k * k * ALPHA ** 2)
res["A_sigma"] = {k: I(A[k]) for k in A}
ok = all(A[k].a > A[k + 1].b for k in range(1, 5))
record("C1_monotonicity_k_le_4", ok, A={k: I(A[k]) for k in range(1, 6)})

# C2 constants
c_a = ALPHA / (ONE - TWO ** -5)
p6 = 2 ** 6 * Psum(6)
record("C2_constants", bool(c_a.b < 2.82 and p6.b < 1.093 and 3 * 1.093 <= 3.28),
       alpha_over=I(c_a), two6P6=I(p6))

# C3 eps_k
eps = {}
for k in range(1, 8):
    e = iv.exp(logc1[k] + ALPHA ** 2 * Du2_sigma(k) / 2) - 1
    eps[k] = e
P17 = Psum(17)
hi8 = ALPHA ** 2 * P17 / 2
lo8 = -iv.log(ONE - iv.mpf("3.28") * TWO ** -9)
bound8 = iv.log(iv.mpf("1.007"))
ok = all(max(abs(eps[k].a), abs(eps[k].b)) <= 0.05 for k in eps) and hi8.b < bound8.a and lo8.b < bound8.a
record("C3_eps_k", ok, eps={k: I(eps[k]) for k in eps}, k_ge_8_upper=I(hi8), k_ge_8_lower=I(lo8),
       log_1007=I(bound8))

# C4 phase opposition
for k in range(1, 7):
    argc1[("jordan", k)] = euler(k, 1, "jordan")[1]
# phi_g = -arg c1 (manuscript convention): phi_g(sigma_k) < 0 < phi_g(J_k)  <=>  arg c1(sigma) > 0 > arg c1(J)
ok = all(argc1[("sigma", k)].a > 0 > argc1[("jordan", k)].b for k in range(1, 7)) and \
    all(max(abs(v.a), abs(v.b)) <= 1.56 for kk, v in argc1.items() if kk[1] <= 6)
record("C4_phase_opposition", ok,
       arg_sigma={k: I(argc1[("sigma", k)]) for k in range(1, 7)},
       arg_jordan={k: I(argc1[("jordan", k)]) for k in range(1, 7)})

# C5 eta norm
eta = {}
for k in (1, 2):
    ssum = iv.mpf(0)
    for ell in range(2, 11):
        lm, _ = euler(k, ell, "sigma")
        ssum += iv.exp(2 * lm) / (ONE + (k * ell * ALPHA) ** 2)
    tail = ONE / (k * k * ALPHA ** 2 * 10)
    eta[k] = iv.sqrt(2 * (ssum + iv.mpf([0, tail.b])))
cmp_ok = all(min(0.18, 0.42 / k) < (A[k] / iv.sqrt(TWO)).a for k in range(1, 5))
k5 = iv.sqrt(TWO) * (ONE - iv.mpf("3.28") * TWO ** -6) / iv.sqrt(ONE + 25 * ALPHA ** 2)
ok = all(eta[k].b <= 0.18 for k in eta) and cmp_ok and k5.a > 0.49 / 5
record("C5_eta_bound", ok, eta={k: I(eta[k]) for k in eta},
       A_over_sqrt2={k: I(A[k] / iv.sqrt(TWO)) for k in range(1, 5)}, k5_lower=I(k5))

# Planted-fault negative controls: each planted false claim must be rejected by the same comparisons.
neg = {
    "N1 A_5 > A_4": A[5].a > A[4].b,
    "N2 eps_1 <= 0.048 (true value 0.0482)": max(abs(eps[1].a), abs(eps[1].b)) <= 0.048,
    "N3 |arg c1(phi)| <= 1.558 (true 1.5590)": max(abs(argc1[("jordan", 1)].a), abs(argc1[("jordan", 1)].b)) <= 1.558,
    "N4 ||eta_1|| <= 0.15 (certified only <= 0.172)": eta[1].b <= 0.15,
    "N5 2^6 P(6) < 1.09 (true 1.0925)": p6.b < 1.09,
    "N6 arg c1(sigma_1) < 0 (sign flip)": argc1[("sigma", 1)].b < 0,
}
res["negative_controls"] = {k: ("REJECTED (control passes)" if not v else "ACCEPTED (control FAILS)") for k, v in neg.items()}
for k, v in res["negative_controls"].items():
    print(f"{k}: {v}")
json.dump(res, open(OUT, "w"), indent=1)
ok = all(v["result"] == "PASS" for v in chk.values()) and not any(neg.values())
print("ALL PASS" if ok else "SOME FAIL")
sys.exit(0 if ok else 1)
