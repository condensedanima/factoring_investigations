---
id: square-collision-needs-unit-witness
title: A signed square-collision equality accepts Jacobi-minus nonsquares without unit witnesses
kind: obstruction
status: proved
quantifier: "distinct odd semiprimes N, unit mu and 1<=u,w<N with unrestricted integer k"
assumes: []
depends_on: []
superseded_by: null
tags: ["quadratic-residuosity","sum-of-squares","factoring"]
---

The constraint $w^2-\mu u^2=kN$ is feasible exactly when $\mu$ is a square at at least one of the two primes. For a double nonsquare, a nonzero local $u$ is impossible at either prime; then $u=0\bmod N$, excluded. At a square prime choose $u=1$ and a square root for $w$, and set both zero at the other prime by CRT. The chosen representatives are nonzero and yield an integer $k$. Thus both Jacobi-minus classes have feasible nonunit witnesses; requiring $k\ge0$ can hide a witness but does not fix the problem. For example at $N=15$, $\mu=11$ the pair $(w,u)=(9,6)$ gives $k=-21$, and $(12,3)$ gives $k=3$, although $11$ is a nonsquare modulo 3.

The [finite SDP study](../log/2026-12-09-dense-sos-pzk.md#3-experiment-b-two-witness-collision-sparse-vs-dense) reports numerical false accepts even for double nonsquares. That is separate from the exact encoding error and gives no asymptotic degree bound. [Check](../checks/dense_sos_pzk.py).
