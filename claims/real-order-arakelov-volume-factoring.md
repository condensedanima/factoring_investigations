---
id: real-order-arakelov-volume-factoring
title: The nonmaximal Arakelov volume of Z[N sqrt 2] factors every odd semiprime in unconditional subexponential time
kind: theorem
status: proved
quantifier: "all sufficiently large odd distinct-prime semiprimes N = pq; unconditional Las Vegas L_N[1/2, O(1)] time"
assumes: []
depends_on: []
superseded_by: null
tags: ["Arakelov-geometry","Schoof","real-quadratic-orders","subexponential","factoring"]
---

Fix the real quadratic field $K=\mathbb Q(\sqrt 2)$ ($h_K=1$, $R_K=\log(1+\sqrt 2)$) and consider the **nonmaximal** order $O_N=\mathbb Z[N\sqrt 2]$ of discriminant $8N^2$. Its normalized Schoof Arakelov volume is the exact integer
$$W=\frac{h(O_N)R(O_N)}{\log(1+\sqrt 2)}=\#\big((\mathcal O_K/N\mathcal O_K)^\times/(\mathbb Z/N)^\times\big)=(p-\chi_8(p))(q-\chi_8(q)),$$
because the unit index $[\mathcal O_K^\times:O_N^\times]$ divides the class-number ratio and multiplies the regulator by the same factor ($-1$ lies in both unit groups). Putting $\chi=\chi_8(N)$ (public) and $U=N+\chi-W=\chi_8(q)p+\chi_8(p)q$ gives $(p+q)^2=U^2+2(1-\chi)N$ across all four splitting patterns, recovering $p,q$ deterministically from the single integer $W$.

Because the split primes of $D=2N^2$ outside $N$ are simply the primes $r\equiv\pm 1\pmod 8$ (density $1/2$ unconditionally by the prime number theorem mod $8$, independent of $N$ apart from at most two divisors), the tagged-principalization relation-collection routine applies uniformly on **every** sufficiently large odd semiprime (not merely on a density-one family) in unconditional expected time $L_N[1/2,O(1)]$, computing $W$ and splitting $N$. This matches rather than improves the $L_N[1/2,1]$ Lenstra–Pomerance baseline.

[Proof and PARI controls up to N=1022117](../log/2026-12-09-arakelov-heights-attack.md#5-schoofs-continuous-group-and-one-uniform-volume-algorithm); [checks](../checks/arakelov_heights_attack.py).
