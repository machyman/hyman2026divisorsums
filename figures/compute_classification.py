#!/usr/bin/env python3
"""compute_classification.py -- the digit invariants of Table 5 for sigma_k, phi, J_k and four boundary cases.

Paper: Table 5 (tab:classification), Section 4.3. The (D_u, L_f) pairs it prints are the data of Supplement
Figure S1, typed into create_fingerprint_plot.py.

For a multiplicative f with correction factor g(p) at primes, over the primes up to 10^7:
  D_u^2 = sum_p (log g(p))^2 / p    (the pretentious distance D_u),
  L_f   = sum_p log g(p) / p        (the logarithmic bias),
  A     = 2 exp(-xi^2 D_u^2 / 2) / sqrt(1 + k^2 xi^2)    (the Gaussian amplitude estimate),
and the prime-bias class O+ (L_f > 0.001), O- (L_f < -0.001) or neutral. sigma_k has g(p) = 1 + p^-k and J_k
has g(p) = 1 - p^-k. The rows for d(n), 2^omega(n), n! and p(n) are entered by hand, as in the table.

Usage:        python3 -I compute_classification.py
Inputs:       none.
Output:       the classification table and the scatter-plot data on stdout (no log file is kept).
Dependencies: numpy.
Run time:     about a second.
"""
import numpy as np
import math

def sieve_primes(N):
    """Return the primes up to N as floats (sieve of Eratosthenes)."""
    is_prime = np.ones(N+1, dtype=bool)
    is_prime[0] = is_prime[1] = False
    for p in range(2, int(N**0.5)+1):
        if is_prime[p]:
            is_prime[p*p::p] = False
    return np.where(is_prime)[0].astype(np.float64)

print("Generating primes...")
primes = sieve_primes(10_000_000)
print(f"Found {len(primes):,} primes up to {primes[-1]:.0f}")

alpha = 2 * math.pi / math.log(10)

def compute_invariants(name, g_p_values, k_growth=None, note=''):
    """Compute D_u, L_f from precomputed g(p) values."""
    log_gp = np.log(g_p_values)
    Du_sq = np.sum(log_gp**2 / primes)
    L_f = np.sum(log_gp / primes)
    Du = math.sqrt(Du_sq)
    
    # Amplitude from Gaussian approximation
    A_g = 2 * math.exp(-alpha**2 * Du_sq / 2)
    if k_growth is not None and k_growth > 0:
        A_f = A_g / math.sqrt(1 + k_growth**2 * alpha**2)
    else:
        A_f = A_g
    
    phase_class = "O+" if L_f > 0.001 else ("O-" if L_f < -0.001 else "~0")
    
    return {
        'name': name, 'Du': Du, 'Du_sq': Du_sq, 'L_f': L_f,
        'A_gauss': A_f, 'phase': phase_class, 'k': k_growth, 'note': note
    }

results = []

# σ_k(n): g(p) = 1 + p^{-k}
print("\nComputing σ_k family...")
for k in range(1, 11):
    gp = 1.0 + primes**(-k)
    r = compute_invariants(f"$\\sigma_{{{k}}}$", gp, k_growth=k)
    results.append(r)

# J_k(n): g(p) = 1 - p^{-k}
print("Computing J_k family...")
for k in range(1, 4):
    gp = 1.0 - primes**(-k)
    name = "$\\varphi$" if k == 1 else f"$J_{{{k}}}$"
    r = compute_invariants(name, gp, k_growth=k)
    results.append(r)

# Boundary cases (manual entries)
results.append({'name': '$d(n)$', 'Du': float('inf'), 'Du_sq': float('inf'),
    'L_f': float('inf'), 'A_gauss': None, 'phase': '---', 'k': 0,
    'note': '$\\zeta(1)$ diverges'})

results.append({'name': '$2^{\\omega(n)}$', 'Du': float('inf'), 'Du_sq': float('inf'),
    'L_f': None, 'A_gauss': None, 'phase': '---', 'k': None,
    'note': 'Sparse range'})

results.append({'name': '$n!$', 'Du': float('inf'), 'Du_sq': float('inf'),
    'L_f': None, 'A_gauss': 0.0, 'phase': '---', 'k': None,
    'note': 'Benford (Stirling)'})

results.append({'name': '$p(n)$', 'Du': float('inf'), 'Du_sq': float('inf'),
    'L_f': None, 'A_gauss': 0.0, 'phase': '---', 'k': None,
    'note': 'Benford (Hardy--Ram.)'})

# Print results
print("\n" + "="*95)
print("CLASSIFICATION TABLE")
print("="*95)
print(f"{'Function':>16}  {'D_u':>7}  {'D_u²':>9}  {'L_f':>9}  {'A(Gauss)':>9}  {'Class':>5}  {'k':>3}  Notes")
print("-"*95)

for r in results:
    Du_s = f"{r['Du']:.4f}" if r['Du'] < 100 else "$\\infty$"
    Du2_s = f"{r['Du_sq']:.5f}" if r['Du_sq'] < 100 else "$\\infty$"
    Lf_s = f"{r['L_f']:.5f}" if r['L_f'] is not None and r['L_f'] < 100 else "---"
    A_s = f"{r['A_gauss']:.4f}" if r['A_gauss'] is not None else "---"
    k_s = f"{r['k']}" if r['k'] is not None else "---"
    print(f"{r['name']:>16}  {Du_s:>7}  {Du2_s:>9}  {Lf_s:>9}  {A_s:>9}  {r['phase']:>5}  {k_s:>3}  {r.get('note','')}")

# Scatter plot data
print("\n\nSCATTER PLOT DATA (finite D_u only):")
print(f"{'Function':>16}  {'D_u':>8}  {'L_f':>10}")
for r in results:
    if r['Du'] < 100:
        print(f"{r['name']:>16}  {r['Du']:>8.4f}  {r['L_f']:>10.5f}")

