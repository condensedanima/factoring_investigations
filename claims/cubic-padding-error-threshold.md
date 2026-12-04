---
id: cubic-padding-error-threshold
title: Square-modulus cubic readings at the log-two error endpoint suffice to split semiprimes
kind: lemma
status: proved
quantifier: "every N=pq with distinct primes p,q>3; randomized polynomial-time reduction with chosen unit coefficients at one constructed modulus"
assumes: []
depends_on: [cubic-intensity-heavy-divisor-frequencies]
superseded_by: null
tags: [cubic-interference, padding, precision, Gaussian-sums, Fourier-recovery]
---

Write $F(x)=x^3-3x$, $L(m)=\log m/\log\log m$ (natural logs). For squarefree $m$ coprime to 6 and a unit $a$, define the mean-one intensity

$$J_m(a)=2^{-\omega(m)}\left|m^{-1}\sum_{x\bmod m^2}e_{m^2}(aF(x))\right|^2.$$

Suppose a classical pointwise evaluator on chosen $(m,a)$ has absolute error at most $2^{L(m)}$. Then every $N=pq$, $p,q>3$ distinct, can be split in randomized polynomial bit time with that evaluator. No residue conditions on $p,q$. All queries use the same $O(n\log(n+1))$-bit padded modulus. For every fixed $c>\log 2$, the identically zero estimate satisfies the larger allowance $\exp(cL(m))$ on all sufficiently large $m$. Unlike the quartic signal in [[quartic-amplification-error-threshold]], the endpoint $c=\log 2$ is useful here. This is a reduction to aggregate evaluation, not an algorithm for it.

**Choosing local phases.** Summing over $x=r+ms$ retains precisely $r^2=1\bmod m$. Each such residue has a unique lift squaring to 1 modulo $m^2$, and stationary phase lets us use that lift in $F(r)=-2r\bmod m^2$. The remaining sum is the product of $2\cos(2\pi\,2a(m/l)^{-2}/l^2)$ at primes $l\mid m$; the inverse here is taken modulo $l^2$. Thus $J_m=\prod_l(1+\cos(2\pi\,4a(m/l)^{-2}/l^2))$. Its mean over unit $a\bmod m^2$ is 1: the local additive character has zero mean over units modulo $l^2$.

Set $n=\lceil\log_2 N\rceil$, $k=n$, and take the first $k$ primes $l\ge5$. Return any one dividing $N$; otherwise put $P=\prod l$, $m=NP$. To estimate the bounded $D(t)$ of [[cubic-intensity-heavy-divisor-frequencies]] on a chosen $t\bmod N$, construct $a$ by CRT on the **known** moduli $N^2$ and $l^2$:

$$a\equiv P^2(1-Nt/2)\bmod N^2,\qquad 4a\equiv(m/l)^2\bmod l^2\quad(l\mid P).$$

The divisions by 2 and 4 are modular, and $a$ is a unit. In the $N^2$ component the $P^{-2}$ in the additive character cancels $P^2$; on the lifted critical roots $-2(1-Nt/2)r=F(r)+Ntr\bmod N^2$. The local factors at padding primes all attain their largest possible unit reading independently of $t$. Consequently

$$J_m(a)=\tfrac14 D(t)\,G,\qquad G=\prod_{l\mid P}(1+\cos(2\pi/l^2))\ge C\,2^k,$$

where $C=\prod_{l\ge5\ \mathrm{prime}}\cos^2(\pi/l^2)>0$ since $\sum_{l\ge5}l^{-4}<\infty$. The repeated access to $a$, not just the fixed modulus $m$, is essential to this reduction.

**Why the gain beats the endpoint.** By the prime number theorem the $j$th padding prime is $(1+o(1))j\log j$. Summing its logarithm gives $\log P=k(\log k+\log\log k-1+o(1))$ (the $-1$ comes from $\log(k!)$). Since $\log N\le k\log 2$ and $L$ is eventually increasing, $k-L(m)\ge(1-\log 2+o(1))k/\log k\to\infty$. Thus $4\cdot2^{L(m)}/G=o(1)$. The value $G$ is computable to relative error $1/128$ in polynomial bit time from its displayed product. For large $N$, dividing the readings by this approximation and multiplying by 4, then clipping to $[0,16]$, gives pointwise error less than 1 (use $0\le D\le16$). Finite small sizes may use trial division; equivalently add more padding primes until an interval bound certifies $4\cdot2^{L(m)}/G<1/2$. The same primorial estimate guarantees termination at polynomial bit cost. The cited classical heavy-frequency reduction now returns a verified divisor with bounded error. Conversely $J_m(a)\le2^{\omega(m)}$, and the primorial lower bound implies $\omega(m)\le(1+o(1))L(m)$. This proves the zero-answer statement strictly above the endpoint.

[Direct finite check](../checks/cubic_intensity_axes.py) compares the original long sum and a padded sum on explicit unit coefficients, including twists zero and nonzero; it does not implement the missing fast evaluator.