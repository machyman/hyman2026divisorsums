"""thmA_check.py -- numerics for Theorem A and Theorem 3.8: Table 6 and the digit-1 limit points.

Paper: Theorem A (thm:A), Theorem 3.8 (thm:rotating), Table 6 (tab:limitD) and the digit-1 limit points of
Section 7.3 (subsec:limitD). The limit points are certified separately in checks/cert_phi1_iv.py.

(1) nu_k Fourier coefficients a_h = c_h(g_k)/(1 + i k h xi), c_h from Euler products (primes <= 2e5; a <= 40 for
    p < 1000, a <= 4 above, omitted terms < 1e-12), h <= H = 2048.
    D(nu_k) = max - min of F(u) - u on the grid u = j/2^16, F from the truncated Fourier series (by FFT).
    Truncation bound: since |a_h| <= 1/(k h xi), the omitted modes change F(u) - u on any arc by at most
    (2/(pi k xi)) sum_{h>H} h^-2 < 2/(pi k xi H), and max - min by at most twice that.
(2) Empirical extreme discrepancy of {log10 sigma_k(n)}, n <= N, at N = 2.5e5, 5e5, 1e6 (sigma_{-k} by divisor sieve).
(3) D(q_delta) of the wrapped exponential, delta = ln10/k, and ln10/(8k).
(4) k = 1: F_1(r) = nu_1([0, log10 2) - r); its min and max are the limit points of the digit-1 frequency of sigma(n);
    compared with the observed digit-1 frequency over 1e3 <= N <= 5e5.

Usage:        python3 -I thmA_check.py
Output:       the rows of Table 6 and the limit points on stdout. Recorded output: thmA_check_log.txt.
Dependencies: numpy.
Run time:     about 40 seconds.
"""
import numpy as np

alpha = 2 * np.pi / np.log(10)
X = 200_000
sv = np.ones(X + 1, bool); sv[:2] = False
for i in range(2, int(X**0.5) + 1):
    if sv[i]:
        sv[i * i::i] = False
P = np.nonzero(sv)[0].astype(float)
PS, PL = P[P < 1000][:, None], P[P >= 1000][:, None]
AS, AL = np.arange(1, 41)[None, :], np.arange(1, 5)[None, :]
H = 2048
NG = 2 ** 16


def logg(p, a, k):
    """log g_k(p^a), where g_k(p^a) = sum_{j<=a} p^{-jk}."""
    return np.log((1 - p ** (-k * (a + 1))) / (1 - p ** (-k)))  # g_k(p^a) = sum_{j<=a} p^{-jk}


def c_all(k):
    """c_h(g_k) for h = 1..H."""
    LS, WS = logg(PS, AS, k), PS ** (-AS)
    LL, WL = logg(PL, AL, k), PL ** (-AL)
    out = np.empty(H, complex)
    for h in range(1, H + 1):
        s1 = 1 + np.sum(np.exp(1j * h * alpha * LS) * WS, axis=1)
        s2 = 1 + np.sum(np.exp(1j * h * alpha * LL) * WL, axis=1)
        out[h - 1] = np.exp(np.sum(np.log((1 - 1 / PS[:, 0]) * s1)) + np.sum(np.log((1 - 1 / PL[:, 0]) * s2)))
    return out


def coeffs(k):
    """Fourier coefficients a_h = c_h(g_k)/(1 + i k h xi) for h = 1..H."""
    hs = np.arange(1, H + 1)
    return hs, c_all(k) / (1 + 1j * k * hs * alpha)


def tail_arc(k):
    """Per-arc bound on the change of F(u) - u from the omitted modes h > H."""
    h = np.arange(H + 1, 10 ** 7, dtype=float)
    return 2 / (np.pi * k * alpha) * (np.sum(1 / h ** 2) + 1 / 10 ** 7)


def D_nu(k, hs, ah):
    """D(nu_k) from the truncated Fourier series by FFT, with its truncation bound 2 tail_arc(k)."""
    b = np.zeros(NG, complex)
    b[hs] = ah / (2j * np.pi * hs)
    E = 2 * np.real(np.sum(b) - np.fft.fft(b))        # F(u_j) - u_j, u_j = j/NG
    return E.max() - E.min(), 2 * tail_arc(k)


def D_q(k):
    """Discrepancy D(q_delta) of the wrapped exponential, delta = ln 10 / k."""
    d = np.log(10) / k
    u = np.linspace(0, 1, 200001)
    F = np.expm1(d * u) / np.expm1(d)
    return np.max(u - F)


def emp(k, Ns):
    """Empirical extreme discrepancy of {log10 sigma_k(n)} at each N in Ns."""
    N = max(Ns)
    s = np.zeros(N + 1)
    for d in range(1, N + 1):
        s[d::d] += float(d) ** (-k)
    n = np.arange(1, N + 1)
    x = np.mod(k * np.log10(n) + np.log10(s[1:]), 1.0)
    out = []
    for M in Ns:
        y = np.sort(x[:M])
        i = np.arange(1, M + 1) / M
        out.append(1.0 / M + np.max(i - y) - np.min(i - y))
    return out


Ns = [250_000, 500_000, 1_000_000]
print(f"H = {H}, grid 2^16, primes <= {X}")
print(f"{'k':>2} {'D(nu_k)':>9} {'tail<=':>9} {'D(q_d)':>9} {'ln10/8k':>9}  empirical D_N at N = 2.5e5, 5e5, 1e6")
keep = {}
for k in range(1, 7):
    hs, ah = coeffs(k)
    keep[k] = (hs, ah)
    dn, tail = D_nu(k, hs, ah)
    print(f"{k:2d} {dn:9.5f} {tail:9.2e} {D_q(k):9.5f} {np.log(10)/(8*k):9.5f}  " + "  ".join(f"{v:.5f}" for v in emp(k, Ns)), flush=True)

# (4) digit-1 limit points for sigma(n)
hs, ah = keep[1]
th = np.log10(2.0)
b = np.zeros(NG, complex)
b[hs] = ah * (1 - np.exp(-2j * np.pi * hs * th)) / (2j * np.pi * hs)
phi = th + 2 * np.real(np.fft.ifft(b) * NG)              # F_1(r_j), r_j = j/NG
print(f"k=1: digit-1 limit points [min, max] of phi_1 = [{phi.min():.5f}, {phi.max():.5f}]; "
      f"truncation error per arc <= {tail_arc(1):.2e}")
N = 500_000
s = np.zeros(N + 1)
for d in range(1, N + 1):
    s[d::d] += d
lead = (s[1:] / 10 ** np.floor(np.log10(s[1:]))).astype(int)
f1 = np.cumsum(lead == 1) / np.arange(1, N + 1)
print(f"observed digit-1 frequency of sigma(n): 1e3 <= N <= 5e5: [{f1[999:].min():.4f}, {f1[999:].max():.4f}]; "
      f"1e4 <= N <= 5e5: [{f1[9999:].min():.4f}, {f1[9999:].max():.4f}]")
