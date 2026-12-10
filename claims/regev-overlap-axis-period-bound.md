---
id: regev-overlap-axis-period-bound
title: Exact repeats or inverses expose a Regev axis only on a short powering orbit
kind: obstruction
status: proved
quantifier: "every finite abelian odd-order group, every K a power of two, any observed d>=1 consecutive powering levels"
assumes: []
depends_on: []
superseded_by: null
tags: [Regev, relation-lattices, powering-orbits, rank]
---

Put $T(x)=x^K$, an automorphism, and observe $T^j(x_i)$ for $0\le j<d$. Work over $\mathbb Q(X)$, the coefficient field for the level labels in the [pooled lift construction](../log/2026-12-04-regev-compressed-dual.md). For each observation $T^j(x_i)=T^\ell(x_h)^\sigma$, $\sigma\in\{1,-1\}$, include the column $X^j e_i-\sigma X^\ell e_h$. If an observed value is the identity, also include $e_i$. Join bases incident to the same column. In a connected component of $t$ bases these columns expose either **all** coordinate axes or **none**. In the first case the $T$-period of every base in the component is at most $\max(1,2t(d-1))$.

Indeed a vector in the left kernel satisfies $v_i=\sigma X^{\ell-j}v_h$. A spanning tree determines all coordinates from one. If a pin or an inconsistent cycle forces that initial coordinate to zero, the columns have full rank. Otherwise the kernel has dimension one and its generator is nonzero in every coordinate, so no coordinate axis is in its annihilator. A pin means period 1. Without a pin, an inconsistent fundamental cycle gives $T^\Delta(x_i)=x_i^\tau$ with $\tau=\pm1$ and $|\Delta|\le t(d-1)$ (self-loops included). If $\Delta=0$, inconsistency requires $\tau=-1$, forcing $x_i=1$ by odd order. Otherwise $T^{2|\Delta|}(x_i)=x_i$. Shifts and inversion preserve the period throughout the component.

This excludes only axes obtained from identity, repeat, and inverse edges. Relations multiplying unequal continued-fraction lifts do produce axes with no such edges; see the [actual powering orbits, certificate and check](../log/2026-12-04-pooled-regev-rank-wave.md). [Standalone verification](../checks/pooled_regev_rank.py).
