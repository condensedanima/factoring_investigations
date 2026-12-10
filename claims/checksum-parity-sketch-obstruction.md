---
id: checksum-parity-sketch-obstruction
title: Few multiplicative aggregates cannot read the additive checksum even if they involve every pad
kind: obstruction
status: proved
quantifier: "every semiprime of the scalar checksum theorem, t=400 ceil(log2(2N)) pads and at most floor(t/1000) adaptive scalar product queries"
assumes: []
depends_on: [scalar-hidden-prime-checksum]
superseded_by: null
tags: [factoring, hidden-period, additive-encoding, Fourier-analysis, statistic-obstruction]
---

Use the scalar masks $W_{ij}$ of [[scalar-hidden-prime-checksum]]. Grant the factors, all public $K_i,a_{ij},\gamma_j$, the checksum and unlimited computation. Instead of exposing all $W_{ij}$, allow $d\le t/1000$ adaptive queries returning $\prod_{ij} W_{ij}^{b_{ij}}\bmod N$ for **arbitrary chosen integer exponents**. A query may involve every pad. The resulting laws on any two messages have exponentially small TV in $n=\lceil\log_2(2N)\rceil$ at $t=400n$. In particular a fixed handful of Jacobi products cannot be the needed window statistic. This is an access restriction, not a lower bound on general algorithms that see the full transcript. [[adaptive-partial-checksum-hiding]] separately permits more opened pads when each query touches only one.

First replace the inactive-prime part of the checksum by independent uniform, costing at most $\frac12\sqrt{N2^{-t}}$ even with the *entire* public transcript. Before observing the checksum and sign masks, write the selected-prime roots as $(-1)^{\sigma_i}z_i$ for any fixed representatives given their squares. Conditional on $K,a,\gamma$, the $\sigma_i$ are independent fair bits, by $u\mapsto\gamma_j/u$. Conditional on them, each selected-prime $W_{ij}$ is independently uniform on a square coset. Its sign as a bit is affine in $\sigma_i$ (any Boolean function of one bit is affine). The inactive-prime masks are independent of these signs and of the ideal checksum there.

Fix a query matrix, temporarily ignoring adaptivity. At the selected prime $r$ the product map on the full mask group $G=(\mathbb F_r^\times)^{t h}$ has image $J\subseteq(\mathbb F_r^\times)^d$, where $h$ is the number of shared $\gamma$'s. Conditional on pad signs its responses are uniform on a single coset of $J^2$, because the image of $G^2$ is exactly $J^2$. The coset coordinate in $J/J^2$ is affine in $\sigma$. Its rank is at most $d$: for a finite abelian $J$, $|J/J^2|=|J[2]|\le2^d$. Thus even the **full numerical** responses, not only their Jacobi symbols, restrict the pad bits to a uniform affine subspace of codimension at most $d$. This argument does not assume the visible Legendre signs of the product outputs span all the information.

For $j\ne0\bmod r$ put $\theta_i=2\pi j z_i/r$. The mean of $\sin^2(2\theta_i)$ is at least $1/2$ by summing the nontrivial character at $4j$ over the units. Therefore $\Pr(\sin^2(2\theta_i)\ge1/4)\ge1/3$. On that event $\max(|\cos\theta_i|,|\sin\theta_i|)\le c=\sqrt{(2+\sqrt3)/4}$. Except with probability at most $r e^{-t/24}$ over all squares, **every** $j\ne0$ has at least $t/6$ such pads. For any binary parity vector $v$, independence before opening then gives
\[
 \left|\mathbb E_{\sigma}(-1)^{v\cdot\sigma}\exp\left(\frac{2\pi i j}{r}\sum_i(-1)^{\sigma_i}z_i\right)\right|\le c^{t/6}:
\]
each coordinate contributes a cosine or a sine. This bound is simultaneous in all $v$; no union bound over an exponential family is being taken.

Conditioning uniform bits on an affine system of rank $k$ expands the conditional characteristic function into $2^k$ such signed expectations (the character expansion of its indicator, divided by $2^{-k}$). Thus the absolute value at every nonzero $j$ is at most $2^d c^{t/6}$, for every fixed feasible response. By Fourier inversion every conditional selected-prime checksum probability differs from $1/r$ by a *relative* error of at most $(r-1)2^d c^{t/6}$. Fix the observer's coins and the public data other than responses and checksum. At a given leaf its observed checksum and responses fix all its query exponents; the event is exactly that of the fixed product matrix giving that leaf's responses and the observed checksum. Its likelihood ratio to an independent-uniform-checksum experiment obeys the same pointwise bound. This justifies adaptive queries chosen using the checksum, without conditioning on favorable queried matrices. The total distance to that message-independent experiment is bounded by the sum of the inactive replacement error, the bad-square probability and the relative-error bound. All three are $e^{-\Omega(n)}$ with the stated constants, since $\log 2/400+\log 2/1000+(\log c)/6<0$.

[Exact product-coset and parity-conditioned signed-sum controls](../checks/checksum_parity_sketch.py).
