"""make_tables.py -- generator for the numerical tables of Section 7 and of the Supplement.

Paper (as named in the Data and Code Availability statement): every value in
  * Table 4 (tab:validation): Du, bridge amplitude, 2|W_N| range, bridge ratio, Gaussian error, class;
  * Supplement Table S2 (tab:recovery): identification of sigma_1..sigma_6 and J_1..J_6 from significands and N;
  * the moment table of Supplement Section S6: Du, S_3, S_4, delta_T, delta_E, Gaussian and fourth-order errors,
    and the values eps_k quoted there;
  * the phase comparisons of Section 7.2 (subsec:bridge_accuracy);
  * the second-digit maxima of Supplement Section S9 (Proposition S9.1);
  * the rate statement for sigma(n) after Proposition 3.6 (prop:finiteN), over 1e5 <= N <= 4e6.
Its output also supplies the circles and squares of Figure 3 (figures/create_Ak_decay_fig.py).

Method
  Euler products  c1(g) = prod_p (1 - 1/p) sum_{a>=0} g(p^a)^{i xi} p^{-a}, primes below 1.6e7, a < 40.
  Weyl sums       W_N(f) = (1/N) sum_{n<=N} f(n)^{i xi}, from exact sieves of the correction factor
                  g(n) = f(n)/n^k:  sigma_k: g(n) = sum_{d|n} d^{-k};  J_k: g(n) = prod_{p|n} (1 - p^{-k}).
                  f(n)^{i xi} = exp(i xi (k ln n + ln g(n))), so W_N depends only on the significands.

Usage:        python3 -I make_tables.py OUTDIR
Output:       OUTDIR/make_tables_output.json and a summary on stdout. A recorded copy of the JSON file is
              make_tables_output.json in this folder.
Dependencies: numpy.
Run time:     about 13 minutes; deterministic (no random numbers).
"""
import json
import math
import os
import sys

import numpy as np

ALPHA = 2 * math.pi / math.log(10)
PMAX = 16_000_000
N_MAIN = 500_000
N_LO = 10_000
N_SECOND = 4_000_000


def primes_below(n):
    """Return the primes below n."""
    s = np.ones(n, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


PR = primes_below(PMAX)
PF = PR.astype(float)


def g_sigma(k):
    """Return the map (p, a) -> g(p^a) = sum_{j<=a} p^{-jk}, the correction factor of sigma_k."""
    return lambda p, a: sum(p ** (-j * k) for j in range(a + 1))


def g_jordan(k):
    """Return the map (p, a) -> g(p^a) = 1 - p^{-k}, the correction factor of J_k."""
    return lambda p, a: 1 - p ** (-k)


def euler(gpa, freq=ALPHA, amax=40):
    """Return log c_hat (complex) over primes below PMAX, plus the per-prime parts needed for delta_T."""
    tot = np.ones(len(PF), dtype=complex)
    for a in range(1, amax):
        tot += np.exp(1j * freq * np.log(gpa(PF, a))) * PF ** (-a)
    return complex(np.sum(np.log((1 - 1 / PF) * tot)))


def euler_split(gpa, amax=40):
    """Split delta_E = sum_p [log|L_p| - Re u_p], u_p = (g(p)^{i xi} - 1)/p, into
    delta_N = sum_p [log|1 + u_p| - Re u_p]   (second-order part of the prime-value factor) and
    delta_P = sum_p [log|L_p| - log|1 + u_p|]  (the prime-power values g(p^a), a >= 2)."""
    tot = np.ones(len(PF), dtype=complex)
    for a in range(1, amax):
        tot += np.exp(1j * ALPHA * np.log(gpa(PF, a))) * PF ** (-a)
    Lp = (1 - 1 / PF) * tot
    u = (np.exp(1j * ALPHA * np.log(gpa(PF, 1))) - 1) / PF
    dN = np.log(np.abs(1 + u)) - u.real
    dP = np.log(np.abs(Lp)) - np.log(np.abs(1 + u))
    return {"deltaN": float(dN.sum()), "deltaP": float(dP.sum()), "deltaN_p2": float(dN[0]),
            "deltaP_p2": float(dP[0])}


def cumulants(gpa):
    """Prime-sum moments S_1..S_5, Du, L and delta_T of the correction factor gpa at primes."""
    h = np.log(gpa(PF, 1))
    out = {f"S{m}": float(np.sum(h ** m / PF)) for m in (1, 2, 3, 4, 5)}
    out["Du"] = math.sqrt(out["S2"])
    out["L"] = out["S1"]
    out["deltaT"] = float(np.sum((np.cos(ALPHA * h) - 1 + ALPHA ** 2 * h ** 2 / 2) / PF))
    return out


def euler_summary(gpa, k):
    """Euler product c1(g) with its Gaussian and fourth-order approximations and their errors."""
    lc = euler(gpa)
    cu = cumulants(gpa)
    mod = math.exp(lc.real)
    gauss = math.exp(-ALPHA ** 2 * cu["S2"] / 2)
    fourth = math.exp(-ALPHA ** 2 * cu["S2"] / 2 + ALPHA ** 4 * cu["S4"] / 24)
    delta = lc.real + ALPHA ** 2 * cu["S2"] / 2
    return dict(cu, **euler_split(gpa), k=k, chat_mod=mod, chat_arg=lc.imag,
                A=2 * mod / math.sqrt(1 + k * k * ALPHA ** 2),
                A_gauss=2 * gauss / math.sqrt(1 + k * k * ALPHA ** 2), eps=mod / gauss - 1,
                eps4=fourth / mod - 1, excess4=mod / fourth - 1, delta=delta, deltaE=delta - cu["deltaT"],
                phase_lin=-ALPHA * cu["L"], phase_ep=-lc.imag)


def sieve_g(fam, k, n):
    """Exact sieve of the correction factor g(m), m <= n, for sigma_k or J_k."""
    if fam == "sigma":
        g = np.zeros(n + 1)
        for d in range(1, n + 1):
            g[d::d] += d ** (-float(k))
    else:
        g = np.ones(n + 1)
        for p in PR[PR <= n]:
            g[p::p] *= 1 - float(p) ** (-k)
    return g


def weyl_partial(fam, k, n, freq=ALPHA):
    """Cumulative means W_N for N = 1..n (index N-1)."""
    g = sieve_g(fam, k, n)
    m = np.arange(1, n + 1, dtype=float)
    z = np.exp(1j * freq * (k * np.log(m) + np.log(g[1:])))
    return np.cumsum(z) / m


def name(fam, k):
    """Display name of sigma_k, phi or J_k."""
    if fam == "sigma":
        return f"sigma_{k}"
    return "phi" if k == 1 else f"J_{k}"


def wrap(x):
    """Wrap an angle into [-pi, pi)."""
    return (x + math.pi) % (2 * math.pi) - math.pi


def main():
    """Compute every table value and write OUTDIR/make_tables_output.json (OUTDIR = argv[1])."""
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    res = {"alpha": ALPHA, "pmax": PMAX, "n_primes": int(len(PR)), "N_main": N_MAIN}

    # Euler-product invariants for both families
    ep = {}
    for fam, gen in (("sigma", g_sigma), ("jordan", g_jordan)):
        for k in range(1, 11):
            ep[name(fam, k)] = euler_summary(gen(k), k)
    res["euler"] = ep

    # Weyl sums: validation rows, recovery and the figure circles
    weyl = {}
    for fam in ("sigma", "jordan"):
        for k in range(1, 11):
            nmax = N_MAIN if k <= 6 else 1_000_000
            W = weyl_partial(fam, k, nmax)
            nm = name(fam, k)
            two = 2 * np.abs(W)
            rec = {"N": nmax, "W_re": float(W[-1].real), "W_im": float(W[-1].imag),
                   "twoW": float(two[-1]), "ratio": ep[nm]["A"] / float(two[-1])}
            if k <= 6:
                rng = two[N_LO - 1:N_MAIN]
                rec["twoW_min"] = float(rng.min())
                rec["twoW_max"] = float(rng.max())
                rec["checkpoints"] = {str(N): [float(W[N - 1].real), float(W[N - 1].imag)]
                                      for N in (100_000, 200_000, 300_000, 400_000, 500_000)}
            weyl[nm] = rec
    res["weyl"] = weyl

    # Identification from significands and N (Supplement Table S2)
    cands = [("sigma", k) for k in range(1, 7)] + [("jordan", k) for k in range(1, 7)]
    rec_rows = []
    for fam, k in cands:
        nm = name(fam, k)
        row = {"truth": nm, "by_N": {}}
        for N_str, (wr, wi) in weyl[nm]["checkpoints"].items():
            N = int(N_str)
            Wh = complex(wr, wi)
            dists = []
            for cf, ck in cands:
                cn = name(cf, ck)
                c1 = ep[cn]["chat_mod"] * np.exp(1j * ep[cn]["chat_arg"])
                pred = c1 * np.exp(1j * ck * ALPHA * math.log(N)) / (1 + 1j * ck * ALPHA)
                dists.append((abs(Wh - pred), cn, ck))
            dists.sort()
            best_k = dists[0][2]
            phig = wrap(-np.angle(Wh) + best_k * ALPHA * math.log(N) - math.atan(best_k * ALPHA))
            row["by_N"][N_str] = {"pick": dists[0][1], "d1": dists[0][0], "d2": dists[1][0],
                                  "runner_up": dists[1][1], "phig": phig,
                                  "class": "O+" if phig < 0 else "O-",
                                  "Ahat": 2 * abs(Wh)}
        row["all_correct"] = all(v["pick"] == nm for v in row["by_N"].values())
        rec_rows.append(row)
    res["recovery"] = rec_rows

    # Second digit (Supplement Proposition S9.1), k = 1, 2, 3 at N = 4e6
    sec = {}
    lb = np.log10(np.arange(1, 10, dtype=float))
    for k in (1, 2, 3):
        g = sieve_g("sigma", k, N_SECOND)
        m = np.arange(1, N_SECOND + 1, dtype=float)
        u = (k * np.log10(m) + np.log10(g[1:])) % 1.0
        s = 10 ** u
        d1 = np.floor(s).astype(int)
        d2 = np.floor((s - d1) * 10 + 1e-12).astype(int)
        d2 = np.clip(d2, 0, 9)
        worst = 0.0
        for a in range(1, 10):
            sel = d1 == a
            cnt = np.bincount(d2[sel], minlength=10) / max(sel.sum(), 1)
            pb = np.log10(1 + 1 / (10 * a + np.arange(10))) / np.log10(1 + 1 / a)
            worst = max(worst, float(np.max(np.abs(cnt - pb))))
        sec[f"sigma_{k}"] = {"max_dev": worst, "ratio_to_A": worst / ep[f"sigma_{k}"]["A"]}
        if k == 1:
            # rate statement after Proposition 3.6 for sigma(n), over 1e5 <= N <= 4e6
            lim = ep["sigma_1"]["chat_mod"]
            cf = np.abs(np.cumsum(np.exp(1j * ALPHA * np.log(g[1:]))) / m)
            wn = math.sqrt(1 + ALPHA ** 2) * np.abs(np.cumsum(np.exp(1j * ALPHA * (np.log(m) + np.log(g[1:])))) / m)
            lo = 100_000 - 1
            res["sigma_rate"] = {
                "cf_mean_maxdev": float(np.max(np.abs(cf[lo:] - lim))),
                "weyl_scaled_maxdev": float(np.max(np.abs(wn[lo:] - lim))),
                "cf_mean_dev_at": {str(N): float(abs(cf[N - 1] - lim)) for N in (100_000, 1_000_000, 4_000_000)},
                "weyl_scaled_dev_at": {str(N): float(abs(wn[N - 1] - lim)) for N in (100_000, 1_000_000, 4_000_000)}}
    res["second_digit"] = sec
    res["recovery_phase_maxdev_allN"] = max(
        abs(v["phig"] - ep[r["truth"]]["phase_ep"]) for r in rec_rows for v in r["by_N"].values())

    path = os.path.join(out, "make_tables_output.json")
    with open(path, "w") as f:
        json.dump(res, f, indent=1, sort_keys=True)

    print(f"primes below {PMAX}: {len(PR)}")
    print("name      Du      L       |c1|      A       2|W_N|   ratio      range               eps     eps4   dT      dE")
    for nm, e in ep.items():
        w = weyl[nm]
        rng = f"[{w.get('twoW_min', float('nan')):.5f},{w.get('twoW_max', float('nan')):.5f}]"
        print(f"{nm:8s} {e['Du']:.4f} {e['L']:+.4f} {e['chat_mod']:.6f} {e['A']:.4f} {w['twoW']:.5f} "
              f"{w['ratio']:.6f} {rng} {100*e['eps']:6.3f}% {100*e['eps4']:+6.3f}% {e['deltaT']:.4f} {e['deltaE']:+.4f}")
    print("phases: name phase_lin phase_ep diff")
    for nm, e in ep.items():
        print(f"  {nm:8s} {e['phase_lin']:+.4f} {e['phase_ep']:+.4f} {e['phase_ep']-e['phase_lin']:+.4f}")
    print("recovery (pick at each N; phig at N = 5e5)")
    for r in rec_rows:
        last = r["by_N"]["500000"]
        picks = [v["pick"] for v in r["by_N"].values()]
        margins = [v["d2"] / v["d1"] for v in r["by_N"].values()]
        print(f"  {r['truth']:8s} Ahat={last['Ahat']:.4f} phig={last['phig']:+.4f} class={last['class']} "
              f"picks={picks} min margin={min(margins):.1f} correct={r['all_correct']}")
    print("second digit:", sec)


if __name__ == "__main__":
    main()
