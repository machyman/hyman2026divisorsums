---
layout: default
title: "Leading Digits of Divisor Sums: Explicit Oscillations and the Diophantine Discrepancy of d(n)"
---

# Leading Digits of Divisor Sums
### Explicit Oscillations and the Diophantine Discrepancy of $$d(n)$$

**James M. Hyman**, Department of Mathematics, Tulane University<br>
Manuscript version {{ site.manuscript_version }} ({{ site.manuscript_date }}) · arXiv:2612.00707 [math.NT]

[Article on arXiv](https://arxiv.org/abs/2612.00707) · [Reproduce the results](reproduce.md) · [Code on GitHub](https://github.com/machyman/hyman2026divisorsums) · [How to cite](#how-to-cite)

The arXiv listing may show an earlier version of the manuscript than the one named above.

## Abstract

Among the first 500,000 values of the sum-of-divisors function $$\sigma(n)$$, the leading digit 1 appears 18.8% of the time, against 30.1% under Benford's Law; among the first 150,000, 42%. We show that this oscillation is permanent, with an Euler-product amplitude, and that for the divisor function the rate of convergence to Benford's Law is a Diophantine property of $$\log_{10}2$$. For positive multiplicative $$f$$ with $$f(p) \sim p^k$$, $$k > 0$$ and $$\sum_p \lvert\log(f(p)/p^k)\rvert/p < \infty$$, as for the divisor power sums $$\sigma_k$$, the numbers $$\log_{10}f(n) - k\log_{10}N$$, $$n \leq N$$, modulo 1 have a classical limit law with Euler-product Fourier coefficients. No leading digit has a limiting frequency: for $$\sigma(n)$$ the limit points of the digit-1 frequency fill the interval from about $$0.1866$$ to $$0.4258$$. The discrepancy converges, and for $$\sigma_k$$ its limit is $$\ln 10/(8k) - (\ln 10)^3/(576k^3) + O(k^{-5})$$. With a leading constant, $$f(p) = c\,p^k e^{r(p)}$$ and $$r(p) \to 0$$, $$f$$ is Benford exactly when $$\log_{10}c$$ is irrational or $$\sum_p r(p)^2/p = \infty$$. The divisor function is Benford, but slowly: the supremum of the admissible powers of $$\log\log N$$ in its discrepancy is $$1/(2w)$$, and $$1/w$$ for $$n^k d(n)$$, where $$w + 1$$ is the irrationality exponent of $$\log_{10}2$$. The same holds for every $$f$$ with $$f(p) = c\,(1 + O(p^{-\vartheta}))$$, $$\vartheta > 0$$, and $$\log_{10}c$$ irrational, such as the generalized divisor functions, with $$\log_{10}c$$ in place of $$\log_{10}2$$. Unconditionally, the discrepancy of $$n^k d(n)$$ is $$O((\log\log N)^{-\gamma})$$ for every $$\gamma \leq 0.0686$$. As $$k \to 0$$, the amplitude of the first Fourier mode of the significands of $$\sigma_k$$ behaves like $$C k^{\beta}$$, with $$\beta = 1 - \cos(2\pi\log_{10}2) \approx 1.3152$$ and $$C$$ built from the first-mode Euler product of $$d(n)$$.

## Figure 1

![The frequency of leading digit 1 among sigma(1) to sigma(N), and the modulus of the first Weyl sum](assets/fig1_digit1_oscillation.png)

**Figure 1.** **Top:** The frequency of leading digit 1 among $$\sigma(1), \ldots, \sigma(N)$$ oscillates between 18% and 43% as $$N$$ varies, far from Benford's prediction of 30.1% (dashed). **Bottom:** The modulus of the Weyl sum $$\lvert W(N)\rvert = \lvert (1/N)\sum \sigma(n)^{i\alpha}\rvert$$ stabilizes rapidly to the theoretical value $$A_1/2 = \lvert\hat{c}_1(g)\rvert/\sqrt{1+\alpha^2} \approx 0.230$$ (dashed). The vertical axis of this panel is zoomed to $$[0.225, 0.235]$$, a window of about $$\pm 2\%$$ around that value. The contrast is the bridge factorization: the oscillation *amplitude* is $$N$$-independent and computable from an Euler product over primes, while the *phase* drifts with $$N$$, producing the dramatic digit-frequency swings in the top panel.

## Code and certificates

Every program named in the article and its Supplement is in the [repository](https://github.com/machyman/hyman2026divisorsums).
[`check.sh`](https://github.com/machyman/hyman2026divisorsums/blob/main/check.sh) runs the six interval-arithmetic certificates in about one minute and reports PASS or FAIL
for each. The [reproduction guide](reproduce.md) lists every script, what it produces or certifies, and its logged result.
Folders: [`certificates/`](https://github.com/machyman/hyman2026divisorsums/tree/main/certificates), [`checks/`](https://github.com/machyman/hyman2026divisorsums/tree/main/checks), [`tables/`](https://github.com/machyman/hyman2026divisorsums/tree/main/tables),
[`figures/`](https://github.com/machyman/hyman2026divisorsums/tree/main/figures), [`tests/`](https://github.com/machyman/hyman2026divisorsums/tree/main/tests). Changes: [`CHANGELOG.md`](https://github.com/machyman/hyman2026divisorsums/blob/main/CHANGELOG.md).

## AI-assisted preparation

During the preparation of this manuscript, the author used the AI assistant Claude (Anthropic) to check literature and citations against the sources and for prose editing. Several results began as proposals, with proof sketches, in an AI review by ChatGPT (OpenAI): Theorems A(ii)-(iii), B(i), C(i)-(ii), D, 5.10 and 5.11, Propositions 3.9 and 6.3 with the remarks on them in Supplement Section S11, Supplement Propositions S10.4 and S10.5 and Lemma S6.2, the characterization of Generalized Benford limit laws in Supplement Section S5, the comparison with circle walks and mod-Poisson convergence and the remark on c^omega(n) in Section 1.3, the error budget in Section 7.3, and the extension of the phase bound in Corollary 3.14 to real k. The author and Claude collaborated to write the proofs given here for these and several other results, and Claude checked them, where possible by computation and interval arithmetic, and wrote or revised the Python scripts that produce the tables and figures. ChatGPT, Gemini, DeepSeek, Kimi, GLM and Grok served as independent reviewers and cross-checked literature claims. ChatGPT also pointed to the bound of Luchin, Salikhov and Zolotukhina used in Theorem C, which Claude checked against the original article. The author directed the work, made every decision on what to state, prove and include, and takes full responsibility for the article.

This text follows the AI-Assisted Preparation statement in the article.

## How to cite

{% raw %}
```bibtex
@misc{hyman2026divisorsums,
  author        = {Hyman, James M.},
  title         = {Leading Digits of Divisor Sums: Explicit Oscillations and the Diophantine Discrepancy of d(n)},
  year          = {2026},
  eprint        = {2612.00707},
  archivePrefix = {arXiv},
  primaryClass  = {math.NT},
  url           = {https://arxiv.org/abs/2612.00707}
}
```
{% endraw %}

The repository's [`CITATION.cff`](https://github.com/machyman/hyman2026divisorsums/blob/main/CITATION.cff) carries the same metadata for citation tools.
MIT License ([`LICENSE`](https://github.com/machyman/hyman2026divisorsums/blob/main/LICENSE)).

{% include version.html %}
{% include katex.html %}
