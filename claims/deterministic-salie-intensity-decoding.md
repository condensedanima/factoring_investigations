---
id: deterministic-salie-intensity-decoding
title: Constant-accuracy Salié intensities at chosen scales suffice for deterministic splitting
kind: theorem
status: proved
quantifier: "every odd N with exactly two distinct prime divisors, including repeated prime factors; worst-case absolute error at most 1/100 on the queried units"
assumes: []
depends_on: []
superseded_by: null
tags: [Salie-sums, phase-retrieval, deterministic-reduction, interference, composite-moduli]
---

Put $e_N(a)=\exp(2\pi i a/N)$, $J=(\cdot/N)$ and define the public intensity

$$E_N(t)=\frac1{4N}\left|\sum_{x\in(\mathbb Z/N)^\times}J(x)e_N(t(x+x^{-1}))\right|^2.$$

There is a deterministic polynomial-bit reduction from finding a proper divisor to approximating $E_N(t)$ within **absolute error $1/100$** at $O(\log N)$ chosen unit inputs. Alternatively $O(\log^2 N)$ query locations can be fixed in advance. All are at most $N/256$. The approximation errors can be adversarial, and no phases, signs, group orders or exact evaluations are supplied. There is no fast evaluator in this theorem; it is an oracle reduction. Conversely, given the prime powers in $N$, the same unit-input intensities are efficiently computable by CRT.

**Starting identity and priority.** Write $N=P Q$ with $P,Q$ powers of different odd primes and take $u=1\bmod P$, $u=-1\bmod Q$. For unit $t$ substitution $x'=tx$ and the [classical Salié identity as derived by Nielsen](../papers/nielsen-interference-and-prefixes.md) give $\Sigma_N(t)=J(t)G_N\sum_{v^2=4t^2}e_N(v)$, with $|G_N|=\sqrt N$. The four roots are $\pm2t,\pm2tu$. Thus, setting $k=2u\bmod N$,

$$E_N(t)=(x_t+c_t)^2,\quad x_t=\cos(4\pi t/N),\quad c_t=\cos(2\pi tk/N).$$

Nielsen already gives a randomized reduction from *average-error signed* values of the underlying sum. His [dyadic quarter-window reduction](https://github.com/kasper0406/factoring-connection/blob/026856012f35175b6a5730ac8e74b467272e25d3/experiments/polylog_factoring_2026_11_27/nonadaptive-quarter.md) also credits Goldwasser–Micali–Tong for decoding *exact root-parity bits*. Here the data are noisy squared magnitudes at selected scales; the guarantee is pointwise, not on average.

**Recovering approximate cosines despite the square.** Handle $N<4096$ by trial division. Let $M=2^m$ be the largest power of two at most $N/512$, so $N/1024<M$. For $1\le t\le 2M$ take a gcd before querying; a nonunit already splits $N$. Otherwise set $\tilde c_t=\operatorname{clip}_{[-1,1]}(\sqrt{\max(0,\tilde E_N(t))}-x_t)$, and set $\tilde c_0=1$ without a query. Taking the square root costs at most $1/10$ error relative to $|x_t+c_t|$. If the latter absolute value reverses a negative sign, the extra error is at most $2(1-x_t)$ because $c_t\ge-1$. On this window $x_t\ge\cos(\pi/64)$, so together the errors are less than $0.103$; allow $\alpha=0.11$ for finite-precision arithmetic. Negative scales use evenness.

**Orienting the sine with one anchor.** Test $s=1,2,4,\ldots,M$ for $|\tilde c_s|\le0.62$. If no anchor passes then $k$ is within 171 of $0,N/2$ or $N$. Indeed, for $d=\operatorname{dist}(k/N,\tfrac12\mathbb Z)$, if $Md\ge1/6$, the first dyadic $s$ with $sd\ge1/6$ has $sd\in[1/6,1/3]$ (including $s=1$); hence $|c_s|\le1/2$ and it passes. Otherwise $Nd<N/(6M)<171$. In that case try the bounded lists of integers directly.

For a passing anchor, $|c_s|\le0.73$ so $|\sin(2\pi sk/N)|>0.68$. Its unknown sign $\sigma$ will be common to every scale. For each $t=2^i$, $0\le i\le m$, form the complex number

$$Z_t=\tilde c_t+\frac i2(\tilde c_{|t-s|}-\tilde c_{t+s}).$$

The exact imaginary part is $\sin(2\pi sk/N)\sin(2\pi tk/N)$. Thus $|Z_t-e_N(\sigma tk)|\le\sqrt{\alpha^2+(1-0.68+\alpha)^2}<0.45$. The argument in turns is within $\arcsin(0.45)/(2\pi)<1/12$ of $\sigma tk/N$ modulo one; use the looser bound $1/8$ for rounded angles.

**Unwrapping.** Start at $t=M$ and halve the angle successively, each time choosing the one of the two half-angles closest modulo one to the observation at the preceding scale. Before rounding, the correct choice is within $1/16+1/8<1/4$ of that observation; the wrong choice is half a turn away from the correct one. The inherited error halves at each step. Using rounding error at most $1/(1000N)$ per halving leaves final error at most $1/(8M)+2/(1000N)$ in turns. Enumerate integers within 256 of the final estimate times $N$ modulo $N$. For each candidate $k'$ test $v=2^{-1}k'\bmod N$ for $v^2=1$ and $v\ne\pm1$; $\gcd(v-1,N)$ is then proper. One of $\pm k$ is in the list. Standard rational trigonometric approximations to $O(\log N)$ bits suffice internally; that is **not** the requested oracle precision. Preselecting all pairwise absolute differences and sums of dyadic scales as well as the dyadic scales gives the nonadaptive variant.

[Finite checks](../checks/salie_echo_readout.py) compare direct sums with the closed form, test pointwise errors of both signs and exercise ambiguous cosines, nonunit probes and the no-anchor case. The query model and the tests do not construct the intensity evaluator.