# Changelog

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
