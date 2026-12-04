---
id: cubic-intensity-heavy-divisor-frequencies
title: Four large Fourier coefficients of a complete cubic intensity reveal divisors
kind: lemma
status: proved
quantifier: "all N=pq with distinct primes greater than 3, per-input uniform-twist RMS accuracy 4-epsilon"
assumes: []
depends_on: []
superseded_by: null
tags: [quantum-inspired, exponential-sums, stationary-phase, fourier-recovery]
---

Let $e_m(z)=\exp(2\pi i z/m)$, $P(x)=x^3-3x$, and for $t\bmod N$ put

$$D(t)=\left|N^{-1}\sum_{x\bmod N^2}e_{N^2}(P(x)+Ntx)\right|^2.$$

Suppose a bounded classical function accessible at chosen $t$ estimates $D$ with RMS error $\le4-\epsilon$ on the uniform twists of this particular input, for known $0<\epsilon<4$. A randomized classical reduction finds a verified divisor in time polynomial in $\log N$, $1/\epsilon$ and the query cost. This is an **unweighted, one-variable polynomial** sum; it contains no Jacobi symbol or modular inversion. It does not assert that the estimate is computable. The fine input phase $1/N^2$ is exact; the *output* error is measured on the displayed scale.

**Exact spectrum.** Write $x=r+Ns$. The inner sum over $s\bmod N$ vanishes unless $3(r^2-1)=0\bmod N$, and otherwise equals $N$ times the $s=0$ term. Hence the complex amplitude is $\sum_{r\in R}a_re_N(tr)$, with $R=\{1,-1,u,-u\}$, $u$ a mixed CRT root of one, and $a_r=e_{N^2}(P(r))$. The phase is independent of the lift of $r$ and $a_{-r}=\overline{a_r}$. Consequently the normalized Fourier coefficient of $D$ at $k$ is $\sum_{r-r'=k}a_r\bar a_{r'}$. Its complete list of magnitudes is:

| Frequencies in $\mathbb Z/N$ | Magnitude | Gcd with $N$ |
|---|---:|---|
| $0$ | 4 | $N$ |
| $\pm(u-1),\ \pm(u+1)$ | 2 | $p$ or $q$ |
| $\pm2,\ \pm2u$ | 1 | 1 |

For example the two pairs at $u-1$ are $(u,1)$ and $(-1,-u)$, contributing the same phase. The CRT difference coordinates $0,2,-2$ are distinct at both primes. Thus none of the four gcd-bearing coefficients can disappear by cancellation. The discrete Fourier transform here uses the factor $1/N$ in its forward direction.

**Recovery and a barrier.** Clip the estimates to $[0,16]$. By Parseval the sum of squared coefficient errors over the four proper-gcd frequencies is at most $(4-\epsilon)^2$. At one of them the error is at most $2-\epsilon/2$, so the estimate has Fourier magnitude at least $\epsilon/2$ there. [Akavia–Goldwasser–Safra, Thm 5](../papers/akavia-goldwasser-safra.md) lists such frequencies with high probability on the known additive group $\mathbb Z/N$; test each gcd. A predictor with fresh independent internal randomness and the same joint RMS bound works by the same bounded expectation estimates in the decoder. The reduction needs query access, not just an unsolicited collection of uniform examples.

One attempted evaluator was to take finite differences of $P$ and use a complete **quadratic** sum for each shift $h$. Indeed, in $D$ the inner $x$-sum at fixed $h$ has phase $P(x+h)-P(x)$ of degree two. But its entire $t$ dependence is $e_N(th)$. Any fixed linear combination supported on unit shifts and shifts $0\bmod N$, even with arbitrary coefficients and arbitrarily many terms, has zero Fourier coefficient at all four proper-gcd frequencies. Its RMS error is at least $4$. Including an explicit shift with a proper gcd would already display a factor. This does not preclude factor-free *collective* summation or nonlinear transformations. [Cai–Chen–Lipton–Lu and Hiary](../papers/cubic-exponential-sums.md) give two precise transfer gaps. Compare the root phases in the [composite Salié notes](../papers/nielsen-interference-and-prefixes.md); the present use of differences of stationary roots produces a divisor directly from a **magnitude-only** cubic statistic.

[Direct full-period calculation and spectral checks](../checks/cubic_intensity_axes.py).

[[cubic-padding-error-threshold]] gives an alternative evaluator target: all chosen cubic readings can be taken at one smooth-padded modulus with absolute error $2^{\log m/\log\log m}$ on the mean-one scale.