---
id: typical-long-shor-prefix
title: Nearly the full period bit length of a long Shor readout is classically simulable on balanced random semiprimes
kind: theorem
status: proved
quantifier: "every fixed integer b>=1; uniform distinct primes in (X,9X/8], a uniform unit base, X tending to infinity"
assumes: []
depends_on: [rounded-long-period-shor-sampler]
superseded_by: null
tags: [Shor, classical-sampling, average-case, multiplicative-order]
---

Give both experiments the same external input distribution: $N=pq$ for a uniformly chosen unordered pair of distinct primes in $(X,9X/8]$. Include $N$ and a publicly sampled uniform unit $g$ in the transcript. Take the ordinary dyadic Shor length $N^2\le Q<2N^2$ and the two Fourier work registers of [[rounded-long-period-shor-sampler]]. Let $n=\lceil\log_2 N\rceil$, $b\ge1$ fixed, and use the largest dyadic $T\le N/n^{8b}$ (or $T=1$). Output the $\log_2 T$ highest bits of $J$, and **both entire work frequencies**. The conditional procedure given $N,g$ of drawing three independent uniforms has joint TV $O_b((\log X)^{-b})$, averaged over these public inputs (equivalently, for the transcript including them). No order computation, tuple of bases or prime-dependent choice of $T$ is made. This retains $\log_2 N-O_b(\log\log N)$ high bits out of the approximately $2\log_2 N$ raw Shor bits. It does not say that the *remaining* bits can be sampled correctly.

**A typical-order estimate suffices.** Put $L=\log X$, $D=(p-1,q-1)$ and $E_p=(p-1)/\operatorname{ord}_p(g)$, likewise for $q$. One may sample independent primes first, conditioning on distinctness at a bounded factor in probability; the estimates for symmetric events then apply to unordered pairs. A random unit on the product gives uniform local units. For $s\le\sqrt X$, the prime number theorem and Brun–Titchmarsh give $\Pr_p[s\mid p-1]\ll1/\varphi(s)$ in the fixed interval. For $\sqrt X<s\le 9X/8$ the integer count gives $\Pr_p[s\mid p-1]\ll L/s$. If $s\mid p-1$, cyclicity gives $\Pr_g[s\mid E_p]=1/s$: in a discrete-log coordinate this is divisibility of a uniform exponent by $s$. The coordinate exists only in the proof.

A union bound over possible divisors $s>H$ (including the offending integer itself) now gives, for $1\le H\le\sqrt X$,

$$\Pr(D>H)\ll H^{-1/2}+L^2/\sqrt X,\qquad\Pr(E_p>H)\ll H^{-3/4}+L/\sqrt X.$$

Indeed use $\sum_{s>H}1/\varphi(s)^2\ll H^{-1/2}$ and $\sum_{s>H}1/(s\varphi(s))\ll H^{-3/4}$ for the short range, since $\varphi(s)\gg s^{3/4}$ (prime powers of any sufficiently large prime satisfy this with constant one). The long-range tails are bounded by $L^2\sum_{s>\sqrt X}s^{-2}$ and $L\sum_{s>\sqrt X}s^{-2}$. No independent-order hypothesis at the two primes is used in the lcm estimate.

Take $H=(\log_2(X^2))^{2b}\asymp_b n^{2b}$, with $H\le n^{2b}$. Off an $O_b(L^{-b})$ exceptional set all three indices are at most $H$, so

$$r=\operatorname{lcm}(\operatorname{ord}_p(g),\operatorname{ord}_q(g))\ge \frac{(p-1)(q-1)}{D E_p E_q}\ge\frac{N}{4 n^{6b}}.$$

Hence $9\sqrt{T/r}\le18n^{-b}$ there, and the distance is at most one on the exception. Apply [[rounded-long-period-shor-sampler]] to finish. The algorithm does not receive $X$. This is an average over both $N$ and $g$, not the same accuracy guarantee at every semiprime or every base. [Finite index and CRT checks](../checks/long_period_shor_bins.py).