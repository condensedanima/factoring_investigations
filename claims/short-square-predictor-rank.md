---
id: short-square-predictor-rank
title: Low separation rank cannot predict the root Fourier phase across short centers
kind: obstruction
status: proved
quantifier: "every distribution on unit square centers of a distinct-odd-prime semiprime with exactly uniform conditional root"
assumes: []
depends_on: []
superseded_by: null
tags: [fourier-sampling, rank, prediction]
---

Let $N=pq$, let center $a$ have law $\mu$, let $s$ be a uniformly random root of $a$, and let $k$ be independently uniform modulo $N$. Suppose $P(a,k)$ is real, bounded in absolute value by 1, and has separation rank at most $d$: as a matrix on centers and frequencies it is a sum of at most $d$ outer products, with no computational restriction on their factors. Write $\mu_{(1)}\ge\mu_{(2)}\ge\cdots$ for the sorted masses. Then

$$\left|\mathbb E P(a,k)\cos(2\pi ks/N)\right|\le\frac12\left(\sum_{i\le d}\mu_{(i)}\right)^{1/2}.$$

Indeed $M_a(k)=\tfrac14\sum_{s^2=a}e^{2\pi i ks/N}$ is real. Under the normalized frequency inner product its squared norm is $1/4$ and distinct rows are orthogonal, since their four frequency supports are disjoint. In the input-weighted matrix $\sqrt{\mu(a)/N}\,M_a(k)$, the singular values are therefore $\sqrt{\mu(a)}/2$. The analogous matrix for $P$ has Frobenius norm at most one and rank at most $d$. Von Neumann's trace inequality and Cauchy–Schwarz give the bound.

For $L$ equiprobable centers it is $\sqrt{d/(4L)}$. With $L\asymp\sqrt N$, any inverse-polynomial correlation in the bit length requires rank $\sqrt N/(\log N)^{O(1)}$. The statement covers real-valued feature embeddings and is not a computational lower bound: succinctly computable matrices can have large rank. The full-center [prediction-to-factor calculation](../log/2026-12-05-small-square-applications.md) and [[short-square-fiber-fourier-pooling]] describe distinct uses of this phase.