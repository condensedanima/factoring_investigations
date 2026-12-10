---
id: cm-faltings-height-prony-factoring
title: Three CM Faltings heights recover every odd semiprime via an exact Prony identity
kind: theorem
status: proved
quantifier: "all odd squarefree integers N (explicitly 3 heights for semiprimes, 2k heights for k distinct prime factors), plus balanced Coppersmith threshold at (3/4 + epsilon) log_2 N bits for mixed heights"
assumes: []
depends_on: []
superseded_by: null
tags: ["Arakelov-geometry","Faltings-height","CM-elliptic-curves","Prony","factoring"]
---

Let $H(d)$ denote the stable Faltings height of an elliptic curve with CM by the imaginary quadratic order of discriminant $d<0$ (in the normalization $H(D_K)=-\tfrac12 L'(0,\chi)/L(0,\chi)-\tfrac14\log|D_K|$ for fundamental $D_K$). By the conductor formula of Nakkajima–Taguchi (Crelle 419, 1991), for a prime $r\nmid f$ and $\chi=(D_K/r)$,
$$H(D_K f^2 r^{2j})-H(D_K f^2 r^{2(j-1)})=\frac{\log r}{2}\left(1-\frac{1-\chi}{r-\chi}r^{-(j-1)}\right)\qquad(j\ge 1).$$

**1. Deterministic 3-height recovery for every odd semiprime.** For any odd squarefree $N=pq$, take the three public orders $O_j=\mathbb Z[N^j\sqrt{-N}]$ of discriminants $-4N^{2j+1}$ ($j=0,1,2$). Both $p$ and $q$ ramify in $\mathbb Q(\sqrt{-N})$ ($\chi=0$), and the fixed $2$-conductor (1 for $N\equiv 1\bmod 4$, 2 for $N\equiv 3\bmod 4$) cancels from increments. Put $h_j=H(-4N^{2j+1})$, $S_0=\log N$, and $S_j=\log N-2(h_j-h_{j-1})=\frac{\log p}{p^j}+\frac{\log q}{q^j}$ ($j\ge 1$). Since $1/p,1/q$ satisfy $Nx^2-(p+q)x+1=0$,
$$p+q=\frac{N S_2+S_0}{S_1}$$
holds **identically**. Knowing $(h_0,h_1,h_2)$ to absolute error $\le(100N^2)^{-1}$ ($2\log_2 N+O(1)$ fractional bits, without assuming balance) determines $p+q$ by rounding, factoring $N$ deterministically. For general odd squarefree $N=\prod_{i=1}^k r_i$, $2k$ heights $(h_0,\dots,h_{2k-1})$ define the Hankel moment system $S_j=\sum_{i=1}^k (\log r_i)/r_i^j$ whose Prony polynomial recovers all $r_i$.

**2. Mixed-height deficit and Coppersmith precision threshold.** For a unit $u$ with $(-u/N)=-1$, the public orders $O=\mathbb Z[\sqrt{-u}]$ and $O'=\mathbb Z[N\sqrt{-u}]$ (even when $u$ is not squarefree) satisfy
$$\tfrac12\log N-(h_F(O')-h_F(O))=\frac{\log r}{r+1},$$
where $r\mid N$ is the unique prime inert in $\mathbb Q(\sqrt{-u})$. On balanced semiprimes $r\asymp\sqrt N$, the trivial estimate $\tfrac12\log N$ already achieves $\tfrac12\log_2 N-\log_2\log N-O(1)$ fractional bits, whereas any evaluator achieving $(\frac34+\epsilon)\log_2 N$ absolute bits recovers $r$ within $N^{1/4-\epsilon}$ and factors $N$ via Coppersmith's univariate hidden-divisor algorithm. No polynomial-time algorithm to evaluate these CM heights is constructed here (the period trace for $h_j$ has $h(-4N)N^j$ summands).

[Full proof and perturbation analysis](../log/2026-12-09-arakelov-heights-attack.md); [independent PARI period-averaging controls](../checks/arakelov_heights_attack.py).
