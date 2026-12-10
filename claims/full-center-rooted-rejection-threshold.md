---
id: full-center-rooted-rejection-threshold
title: One-root rejection has an explicit full-frequency error threshold beyond which it factors
kind: theorem
status: proved
quantifier: "distinct odd-prime semiprimes, phase-free retained square centers, efficient rooted proposals with chosen-frequency access to their acceptance rule"
assumes: []
depends_on: []
superseded_by: null
tags: [fourier-sampling, classical-simulation, total-variation, sparse-fourier]
---

Write $c(z)=\cos(2\pi z/N)$ and let $u$ denote the root of unity with opposite signs at the two prime factors. At a center with $w^2=ta$, the phase-free Born density, relative to uniform $k$, is $(c(wk)+c(uwk))^2$. The sampler using a uniform conditional root and frequency density $1+c(2wk)$ instead has conditional density $c(wk)^2+c(uwk)^2$ after averaging over the root. With a common center marginal its full-record TV distance is exactly

$$d_N=\mathbb E_{z\bmod N}|c(z)c(uz)|,\qquad d_N\longrightarrow 4/\pi^2\quad\text{as }\min(p,q)\to\infty.$$

Indeed $2c(z)c(uz)=c((1+u)z)+c((1-u)z)$ with the two cosine arguments uniform on independent prime grids. The limit is the integral of $|\cos x+\cos y|/2$ on the two-torus with normalized Haar measure. The variables $(x+y)/2,(x-y)/2$ modulo $\pi$ are independent Haar, giving $(2/\pi)^2$.

**Any improvement in the following model supplies a factor.** The challenger draws fresh private data $\sigma$ including a valid $(a,w)$, proposes uniform $k$, and accepts with efficiently queryable probability $b(\sigma,k)$. Let $\alpha$ be the unconditional acceptance rate. If the accepted *unrooted* $(a,k)$ is within $d_N-\eta$ of the phase-free Born target, factoring takes randomized time polynomial in $\log N,1/\alpha,1/\eta$ and the costs of sampling $\sigma$ and querying its accept bit. In this implication the proposal's center law and root orientation are arbitrary. It is essential to be able to set $k$ inside the acceptance procedure, not merely draw its final output.

To prove this, write $s(z)=\operatorname{sgn} c(z)$, $W(z)=s(z)s(uz)$. Replacing $w$ by any other root leaves $W(wk)$ unchanged, so it is a well-defined mathematical witness on the unrooted record. It attains the $2d_N$ expectation gap between Born and the sign-pair law for **any** common center marginal. The baseline expectation is $\mathbb E_z(1+c(2z))W(z)$, independent of that marginal. The TV hypothesis implies

$$\mathbb E_z F(z)W(z)\ge2\alpha\eta,\qquad F(z)=\mathbb E_\sigma b(\sigma,z/w)-\alpha(1+c(2z)).$$

A chosen query to $F$ is estimated by fresh rooted proposals, using also an independent ordinary accept bit for $\alpha$. Truncate the additive Fourier series of $s$ to $1\le |j|\le B$. Its omitted constant has absolute value $1/N$, and each nonzero coefficient has magnitude at most $1/|j|$ by the interval sum formula. Thus $\|s-s_B\|_2^2\le N^{-2}+2/B$, and $\|W-s_B(\cdot)s_B(u\cdot)\|_1\le 2\sqrt{N^{-2}+2/B}$ by Cauchy–Schwarz. Taking $B=\lceil128/(\alpha\eta)^2\rceil$ (inverse-polynomial lower bounds suffice), or trial dividing if $N\le2B+1$, preserves correlation at least $\alpha\eta$ since $|F|\le2$. The truncated product has Fourier $\ell^1$ bound $4(1+\log B)^2$, so some $h=i+ju$ with $1\le |i|,|j|\le B$ has $|\widehat F(h)|\ge\alpha\eta/[4(1+\log B)^2]$. Negating all frequencies is immaterial. Use [Akavia–Goldwasser–Safra, Theorem 5](../papers/akavia-goldwasser-safra.pdf) at the corresponding squared weight threshold. For noisy chosen queries, lazily cache a sufficiently accurate bounded empirical estimate at each new argument; a union bound with a per-argument error probability $\beta/N$ produces one consistent table at cost polynomial in $\log N,\log(1/\beta)$ and inverse precision. Try all $i,j$ on the polynomial list: $\gcd(j,N)>1$ gives a divisor or $(h-i)/j$ gives a candidate verified by squaring and comparing with $\pm1$. The successful candidate exposes a factor. No evaluation of $W$ occurs in the algorithm.

[Full proof, scalar sufficient statistic and scope for several records](../log/2026-12-06-joint-born-sampling.md). [Finite checks of conditional TV, the acceptance spectrum and scalar reconstruction](../checks/2026-12-06-joint-born-sampling.py). This threshold does not apply to opaque sample-only algorithms. For statistically accurate rounding rather than full-frequency rejection see [[full-center-native-fourier-rounding]].
