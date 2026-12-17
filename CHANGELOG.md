# Changelog

## 2026-12-16 (manuscript v4_0_0)
- Manuscript v4_0_0: the abstract and the opening of the introduction lead with the theorems; the data
  statement names create_thmD_fig.py for Figure 5. Results, figures, numbers and code are unchanged.

## 2026-12-14 (manuscript v3_9_7)
- Manuscript v3_9_7 changes one word in the statement of Theorem 5.11(iv); figures and numbers are unchanged.
- figures/create_thmD_fig.py: a docstring for main(). The code is unchanged (identical syntax tree with
  docstrings removed), so fig5_thmD.pdf is unchanged.

## 2026-12-13 (Zenodo DOI; manuscript v3_9_6)
- Release v3.9.2 is archived on Zenodo: version DOI 10.5281/zenodo.25113401, concept DOI 10.5281/zenodo.25113400. The DOIs are in
  CITATION.cff, this README and the reader's site. Manuscript v3_9_6 prints the version DOI in its data
  statement and follows the Benford's Law Project notation guide v1.4.3 (ln for explicit numbers, and a
  few renamed symbols).
- New Figure 5 (Theorem D: the amplitude of sigma_eps as eps -> 0 against the leading term and the
  Gaussian approximation), drawn by figures/create_thmD_fig.py (under a minute; PDF bytes deterministic).
- Supplement Figure S2 has the y-axis label "Density" (was "Density psi(s)"); figures/create_figures_v3.py
  changes only that label. Other code, logs and figures are unchanged.

## 2026-12-11 (manuscript v3_9_2)
- Notation follows the notation guide (v1.1) of the Benford's Law project (from the book *Beyond Benford's Law*):
  the frequency 2 pi / ln 10 is now xi (was alpha), significand densities are psi, the logarithmic bias of
  sigma_k is L_k (was lambda_k), the digit-d limit function is F_d (was phi_d), the density remainder is E_k
  (was eta_k), and the first-order coefficient of Proposition 6.3 is A^(1) (was A_1). Script headers and
  comments use the new names. Code variables keep their names (ALPHA for xi), and the printed output is
  unchanged, so every log stays valid.
- Figures 1, 2 and 4 and Supplement Figure S2 redrawn with the new labels; the plotted values are unchanged.
- In the paper, the Fourier-mode index is ell except in the Erdos-Turan arguments of Section 5 and Supplement S7,
  and the logarithm rule is stated.
- README, the reader's site and CITATION.cff now follow the manuscript, including its shorter AI-assisted
  preparation statement.
- Every script now opens with a header in one form: purpose, the paper's statements by number and label,
  method, usage, inputs, outputs and recorded log, dependencies and run time. Statement numbers follow
  manuscript v3_9_2 (unchanged since v3_8_9); headers no longer use the former keys `hyman2026zeta` or `hyman2026leading`, and
  working notes were removed from headers and comments. Every function has a docstring. Run times were
  measured on a two-core machine; a laptop is usually faster.
- No code changed: with docstrings removed, each script parses to the same syntax tree as before, and every
  script reproduces its earlier output. The check names printed by `cert_s7.py`, `certify.py` and
  `cert_misc.py` keep their older tags; each header maps them to the current statement numbers.
- `checks/cert_A1_log.txt` is a fresh run. The previous log predated the tighter tail constant already in
  the code (tail bound 5.55e-8 rather than 7.57e-8; the value of A1 is unchanged).

## 2026-12-10 (manuscript v3_8_5)
- The repository is now `hyman2026divisorsums` (formerly `hyman2026leading`; GitHub redirects the old address). Script headers and logs written
  before this date use the former keys `hyman2026leading` or `hyman2026zeta`.
- New `docs/` folder: the reader's site at https://machyman.github.io/hyman2026divisorsums/ (GitHub Pages, built from `main`, folder `/docs`).
- `checks/cert_A1_iv.py` now tests 2.2e-8, the bound printed in Proposition 6.3; fresh log.
- This release also carries the v3_8_0 and v3_8_1 changes below, which were prepared but not pushed before.
  Figures and table scripts are unchanged since v3_2_2 (figures since v3_1_0).

## 2026-12-09 (manuscript v3_8_1)
- New `checks/cert_phi1_iv.py`: Arb ball arithmetic (python-flint) certifies the digit-1 limit points of sigma(n) in
  Section 7.3 (0.1866 and 0.4258 lie within 2e-4 of the extreme limit points). Log `checks/cert_phi1_iv_log.txt`.
- `requirements.txt` adds python-flint (used only by that script).

## 2026-12-05 (manuscript v3_8_0)
- `check.sh` now reports PASS or FAIL for each of the six certificates, runs all of them, and exits with status 1 if any
  fails. It still prints ALL CERTIFICATES PASSED on success. It runs in about one minute.
- Certificates: corrected exit codes (a failed inequality or an accepted planted fault now gives a non-zero status);
  `cert_s30.py` gained a planted fault; `cert_s29.py` also checks the constants 14.5640221 and 135.898431 of Theorem 5.10(iv).
  The logs are fresh runs of this code (`certificates/*_log.txt`; the v3_2_2 logs ended in `_s26`).
- New in `checks/`: `cert_A1_iv.py` (interval enclosure of A1), `cert_A1.py` (floating-point cross-check), `check_A1.py`,
  `check_tableS1.py` (Table S1 rounding) and `second_digit_exact.py` (Supplement second-digit maxima from exact integer
  prefixes), each with its log.
- New `tests/test_runner_fails.sh`: plants a false inequality in a copy and confirms that `check.sh` then fails.

## 2026-12-03 (manuscript v3_2_2)
- Repository created under the citation key hyman2026leading (formerly hyman2026zeta).
- Code and certificates are byte-identical to the archive built for manuscript v3_2_0; the figures are unchanged since v3_1_0.
- Added check.sh (runs every certificate; about one minute), requirements.txt, LICENSE, CITATION.cff.
