---
id: cusp-primitivity-and-orbit-obstructions
title: Unprimitivized cusp sums and simultaneous Mayer generator compression miss the primitive cusp problem
kind: obstruction
status: proved
quantifier: "squarefree levels for the primitive identity and all levels for the generator orbit"
assumes: []
depends_on: ["semiprime-scattering-trace-readout"]
superseded_by: null
tags: ["scattering","Mayer-operator","Eisenstein-series"]
---

In the induced permutation module on $\mathbb P^1(\mathbb Z/N)$ the smallest subspace containing the infinity vector and invariant under both $ST$ and $ST^2$ is the full module. Invariance under their inverses follows by finite dimension and invertibility. They generate $S,T$ via $(ST)^{-1}(ST^2)=T$; transitivity then gives all basis vectors. At $N=pq$ the dimension is $(p+1)(q+1)$. This does not bound compression for one combined operator or a particular scalar resolvent.

For the lattice sum with $N\mid c$, dropping primitivity gives $2N^{-s}\zeta(2s)E_1(Nz,s)$. For squarefree $N$, Möbius inversion gives instead
$$E^N_\infty(z,s)=\frac{\sum_{h\mid N}\mu(N/h)(N/h)^{-2s}h^{-s}E_1(hz,s)}{\prod_{r\mid N}(1-r^{-2s})}.$$
Indeed writing $(c,d)=a(c',d')$ in the inclusion-exclusion terms leaves $N/\gcd(N,a)\mid c'$, and regrouping the $a$-sum gives the formula. At the Fricke fixed point $z=i/\sqrt N$, for $N=pq$ the four terms use just the two level-one values $E_1(i\sqrt N,s)$ and $E_1(i\sqrt{q/p},s)$ by modular inversion. The second argument and its coefficients still involve the individual primes. Recovering a factor by numerical inversion of that Fricke value was tested on small cases; no uniform bit bound for that inversion is asserted here.

For the direct series $\sum_k\varphi(Nk)(Nk)^{-2s}$, after the common $\varphi(N)$ is removed, the terms with $k<\min(p,q)$ agree with the public sequence $\varphi(k)$. This identifies where corrections to that series start, not a lower bound for analytic continuation algorithms. On $\Re s=0$ the individual terms fail to tend to zero. The purported naive vector resolvent source did not reproduce the target in the finite checks.

[Transfer note](../log/2026-12-09-gamma0-scattering-transfer.md#32-the-vector-representation), [primitive calculation](../log/2026-12-09-gamma0-scattering-analytic.md), [orbit checks](../checks/gamma0_scattering_transfer.py), [lattice checks](../checks/gamma0_scattering_analytic.py). Uses the normalization of [[semiprime-scattering-trace-readout]].
