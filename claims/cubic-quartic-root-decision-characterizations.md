---
id: cubic-quartic-root-decision-characterizations
title: Exact polynomial-time equivalences for cubic and quartic separable root decisions modulo arbitrary N, and Burnside limits on random single-field isolation
kind: theorem
status: proved
quantifier: "arbitrary composite odd modulus N (all prime-power multiplicities) for degree 3 and degree 4 separable monic polynomials with unit discriminant; degree-D number fields in the independent-prime Chebotarev model"
assumes: []
depends_on: ["cubic-square-class-quartic-compression","separable-root-decision-factoring"]
superseded_by: null
tags: ["separable-root-decision","cubic-residuosity","quartic-resolvent","Burnside-lemma","factoring"]
---

For monic polynomials with unit discriminant modulo an arbitrary composite integer $N$ (with small primes $\le C \log_2(2N)$ stripped by polynomial trial division; no squarefree or semiprime promise):
1. **Cubic root decision $\Longleftrightarrow$ norm-one quadratic torus cube residuosity.** Exact degree-$3$ separable root decision modulo $N$ is polynomial-time equivalent to deciding whether an element of the norm-one torus of an input quadratic étale algebra $E = R[\delta]/(\delta^2 - \Delta)$ is a cube in that norm-one torus (via $X^3 - 3b_0 X - 2c_0 \leftrightarrow w = (c_0 + \delta)/(c_0 - \delta)$, with $v = (x + 2\delta/(x^2 - b_0))/2$ satisfying $v \bar v = b_0, (v/\bar v)^3 = w$, and inverse $X^3 - 3X - \operatorname{Tr}(u)$).
2. **Quartic root decision $\Longleftrightarrow$ cubic étale square residuosity.** Exact degree-$4$ separable root decision modulo $N$ (including arbitrary $S_4$ quartics) is randomized polynomial-time Turing equivalent to deciding whether a unit $u$ is a square in an arbitrary input cubic étale algebra $C$ (via random depressed primitive presentation $X^4 + PX^2 + QX + R_0$ with unit $Q$ and resolvent $C = R[Y]/(Y^3 + 2PY^2 + (P^2 - 4R_0)Y - Q^2)$, and reverse quartic $X^4 - 2s_1 X^2 - 8 h_0 X + s_1^2 - 4 s_2$ after multiplying by $t = N_C(u)$ so $N_C(tu) = t^4$ and randomizing $u z^2$).
3. **Nonabelian splitting beyond fixed abelian menus.** Fixed bounded-degree nonabelian root data ($X^3 - 2$, group $S_3$) strictly separates primes indistinguishable by any fixed finite abelian character menu (e.g., $109$ vs $13$, both $\equiv 1 \pmod{12}$).
4. **Burnside/Chebotarev isolation bound (scoped).** For any degree-$D$ number field $F/\mathbb Q$, Burnside's lemma on its transitive Galois action gives Chebotarev density $\rho_{\mathrm{odd}} \ge \rho_1 \ge 1/D$ of primes with an odd-degree place (equality attained by regular cyclic $2$-groups). If $k$ primes are drawn *independently* in this density model, unique odd-degree isolation has probability $\le k e^{-(k-1)/D}$, forcing $D = \Omega(k / \log n)$ for inverse-polynomial success. This does *not* constrain arbitrary input-dependent fields $F(N)$, and an $n$-bit $N$ has at most $O(n/\log n)$ distinct prime factors.

[Full proofs](../log/2026-12-09-conic-degree-compression.md#what-burnside-does-and-does-not-imply); [Standalone verification on 328 cubics, 342 quartics, and 4 permutation groups](../checks/conic_degree_compression.py).
