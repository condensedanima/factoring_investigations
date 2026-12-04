---
id: long-shor-prefix-recovery
title: Fixed-dimensional postprocessing recovers an order from slightly more than one input length of high Shor bits
kind: theorem
status: proved
quantifier: "every fixed k>=2, every sufficiently large N and unit g, k independent long-window Shor measurements"
assumes: []
depends_on: []
superseded_by: null
tags: [Shor, simultaneous-approximation, integer-programming, order-finding, precision-threshold]
---

Put $r=\operatorname{ord}_N(g)$ and take a power of two $N^2\le Q<2N^2$. Fix $k\ge2$. From $k$ independent samples of only the $\log_2 T$ **highest bits** of the ordinary Shor exponent output, with dyadic $24N^{1+1/k}\le T<48N^{1+1/k}$, a deterministic classical postprocessor returns $r$ with probability bounded below by a positive constant depending only on $k$. For all sufficiently large $N$, $T\mid Q$. It takes $\operatorname{poly}_k(\log N)$ time and receives neither the work outputs nor any size bound on $r$ other than $N$. The multirun simultaneous-approximation idea is [Seifert's](../papers/short-register-order-recovery.md); this is a direct proof for **rounding the long-window readout**, not a claim to have invented that tradeoff.

Tracing out the work register gives an exact uniform mixture over $0\le h<r$ of the phase-estimation amplitudes $D_h(j)=Q^{-1}\sum_{a<Q}e^{2\pi ia(j/Q-h/r)}$. This follows by character orthogonality modulo $r$ in the two-index density matrix. For each $h$ the nearest integer $j$ to $Qh/r$ (viewed circularly) occurs with probability at least $4/\pi^2$, by the geometric sum and $|\sin x|\ge2|x|/\pi$ for $|x|\le\pi/2$. Given a label $b_i=\lfloor Tj_i/Q\rfloor$, set $x_i=(2b_i+1)/(2T)$. On the nearest-label event $\|x_i-h_i/r\|_{\mathbb R/\mathbb Z}\le1/T$.

Find the smallest integer $1\le d\le N$ for which integers $m_i$ satisfy $|d x_i-m_i|\le d/T$ for every $i$, or report failure. This is a bounded rational integer program in $k+1$ variables and can be solved in polynomial time for fixed $k$ by Lenstra's theorem (bounds on $d$ already bound the $m_i$). Verify $g^d=1\bmod N$ before reporting a candidate. Verification alone only guarantees a multiple of $r$; the following separation gives equality with constant probability.

For uniformly independent $h_i$, $\Pr[\gcd(r,h_1,\dots,h_k)>1]\le\sum_{m\ge2}m^{-k}\le\pi^2/6-1$. Fix $d<r$ and set $m=r/(d,r)$. If $d$ were feasible and all nearest-label events occurred, then $\|d h_i/r\|\le2N/T$ for every $i$. Each $d h_i/r$ is uniform on the grid of denominator $m$. When $m<T/(2N)$, this forces $m\mid h_i$ for all $i$, incompatible with joint gcd one. Otherwise the fraction of grid points within $2N/T$ of an integer is at most $4N/T+1/m\le6N/T$. Summed over $d<r\le N$, the probability of any such latter obstruction is at most $N(6N/T)^k\le4^{-k}$. Thus a fraction at least $2-\pi^2/6-4^{-k}>0$ of the hidden numerator tuples have neither obstruction. Conditional on **each such tuple** the $k$ nearest-label events hold with probability $\ge(4/\pi^2)^k$. Then $r$ is feasible and no smaller $d$ is. No lattice-heuristic distribution or independence of the rounding errors was assumed.

Consequently an efficient classical sampler of these index prefixes to sufficiently small constant TV **for every** $N,g$ would give a randomized polynomial-time splitter by sampling bases, testing verified order candidates through their 2-part, and verifying every actual split. For odd nonsquare semiprimes a uniform base has distinct local order 2-valuations with probability at least $1/2$; the same proper-gcd test works for every order multiple on such a base. This implication does not provide the sampler or deterministic success on every input. In the other direction [[rounded-long-period-shor-sampler]] supplies the independent-uniform sampler at $T=o(r)$ even with the augmented quantum work readouts retained; it does **not** extend to the resolution here. [Finite rounding and proper-period controls](../checks/shor_prefix_decoding.py).