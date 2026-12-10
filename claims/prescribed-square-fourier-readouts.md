---
id: prescribed-square-fourier-readouts
title: Bounded classical tests of a prescribed four-root Fourier measurement need no root
kind: theorem
status: audited
quantifier: "every semiprime of distinct odd primes, every prescribed unit square, and every efficiently evaluable bounded classical readout"
assumes: []
depends_on: []
superseded_by: null
tags: [fourier-sampling, prescribed-squares, classical-simulation, sparse-fourier]
---

Let $N=pq$ with $p,q$ distinct odd primes, let $a$ be a **promised unit square** modulo $N$, and let $R=\{x:x^2=a\bmod N\}$. No root, factor, or square test is supplied. Give each root an efficiently evaluable unit phase $z(x)$, and measure the additive Fourier transform of $\frac12\sum_{x\in R} z(x)|x\rangle$. For **any** polynomial-time real test $T(k)\in[-1,1]$ of the full output, a classical randomized algorithm estimates its mean to additive $\epsilon$ with failure probability $\beta$ in time polynomial in $\log N,1/\epsilon,\log(1/\beta)$ and the evaluation costs. This is an algorithm for arbitrary externally set centers, including centers never visited by the square-window sampler. It does not prepare their root states.

Use $e_N(v)=\exp(2\pi i v/N)$ and $\widehat T(h)=\mathbb E_k T(k)e_N(hk)$. Expanding the Born probability gives

$$\mathbb E_{\rm Born}T=\widehat T(0)+\frac14\sum_{h\ne0} C_a(h)\widehat T(h),\qquad C_a(h)=\sum_{x,y\in R:\ x-y=h}z(x)\overline{z(y)}.$$

The sum of $|C_a(h)|$ for $h\ne0$ is at most 12: there are twelve ordered off-diagonal pairs. List every coefficient of **the public test $T$**, not of the unknown Born density, of magnitude at least $\epsilon/12$. This is the chosen-query algorithm of [Akavia–Goldwasser–Safra, §1.1.4 and Theorem 5](../papers/akavia-goldwasser-safra.pdf), on the additive group with known generator 1 of known order $N$. Its weight threshold is the square of the magnitude threshold. The sign convention only negates the indices; for real $T$ the magnitudes are symmetric. Include 0 and deduplicate the polynomial list. Omitting the complement incurs error at most $\epsilon/4$ on its high-probability success event. Extra list entries do no harm.

For **each listed unit** $h$, equality of squares gives $h(x+y)=0\pmod N$, so the only possible pair is $(h/2,-h/2)$. It occurs exactly if $h^2=4a\pmod N$; both phase arguments are then known. For a listed nonzero nonunit, $\gcd(h,N)$ factors the semiprime. In that case compute all roots by prime-field square roots and CRT and count the pairs directly. There is no need to find a nonunit in order for the algorithm to work. Estimate the retained $\widehat T(h)$ by uniform frequency samples and bounded real and imaginary means, to error $\epsilon/12$ simultaneously with failure at most $\beta/2$, budgeting the remaining failure for the list. Because the normalized absolute coefficient mass including the diagonal is at most four, this plus ordinary precision rounding fits inside $\epsilon$. Randomized classical postprocessing can be handled by first sampling its coins, applying the deterministic-test construction, and averaging bounded clipped estimates. If the postprocessing has $d$ named outcomes, estimate their indicators to $O(\epsilon/d)$, clip and normalize; the resulting sampler has TV error $O(\epsilon)$, including failure after setting $\beta=O(\epsilon/d)$ per estimate. Alternatively fix the postprocessor's coins once per fresh measurement. A polynomial number of fresh such experiments with polynomial alphabets and parameters chosen from the earlier reported outcomes can be jointly simulated by summing the stepwise errors.

**Even after a tag measurement.** Suppose $c=f(x)$ is measured before the phases and $T(c,k)$ is the readout. The argument as written applies if the diagonal mean $\frac14\sum_{x\in R}\widehat T_{f(x)}(0)$ is separately available and there are only polynomially many tags: list each tag's own test, check the tag and phase on the recovered pairs. Without such access this extension is false as a blanket inference: choosing $f(x)=x$ is direct root readout. The theorem above has no intermediate measurement. For joint simulation with general tags on a sampled short center, see [[full-center-native-fourier-rounding]].

**Limit.** The cost is additive for a bounded readout, not relative to the probability of each individual word. Replacing $T$ by $N\mathbf1_{k=k_0}$ violates the norm bound. An arbitrary test of many uncompressed independent words is not a polynomial-alphabet readout of each word separately. In particular the theorem does not evaluate the signed amplitude $\tfrac14\sum_{x\in R}e_N(kx)$ on a chosen $k$, the [full-center prediction target](../log/2026-12-05-small-square-applications.md). [Finite checks against direct phased DFTs, including a case with no retained nonunit and one with a divisor witness](../checks/full_center_fourier_readouts.py).

Verified by the [cold readout review](../log/2026-12-06-full-center-wave.md#review-record); the proof uses the cited Fourier list-learning theorem as a published input.
