---
id: seeded-cubic-local-sampling-factoring
title: Sampling primitive congruence roots on a publicly pointed smooth cubic exposes a factor
kind: theorem
status: proved
quantifier: "every fixed dimension in variables n=9+k >= 10, complementary trials for distinct-prime semiprimes rs coprime to 6"
assumes: []
depends_on: [smooth-cubic-point-search-factoring]
superseded_by: null
tags: [factoring, cubic-hypersurfaces, local-density, sampling]
---

Use the nine-variable $F=U(X)-NV(Y)-N^2V(Z)+N^3H$ of [[smooth-cubic-point-search-factoring]], where $H|_{Z=0}=0$. On a good complementary trial $N=rs$, the cubic norm $U$ is inert at $r$, split at $s$, and $V$ has the opposite types. For $e\ge1$ adjoin $k$ variables by $G=F-N^{3e}\sum W_i^3$. It is smooth and has the public point $(X,Y,Z;W)=(N^e\cdot1,0,0;1,0,\ldots)$. In ten variables a uniform primitive solution mod $N^{3e+1}$ reveals a proper factor with probability $>1-1/(3s^{6e})$; the seed never does. At $e=1$, sampling mod $N^4$ suffices. Bounded total variation error below $1/4$ still suffices for constant success; no sampling algorithm is claimed.

At each layer the inert norm forces $r\mid X$ coordinatewise. Test its content against $N$. If $s\mid X$ as well, successive reduction mod $s^2,s^3$ using the inert $V$ forces $s\mid Y,Z$. Test their contents. If still no split, all nine old coordinates are divisible by $N$ and one divides them by $N$, decreasing precision by three powers and repeating. Failure is therefore contained in the primitive chart $s^e\mid X,Y,Z$, $W\ne0\bmod s$. The public seed stays there. The CRT product of the finite primitive-root sets permits counting just the split-prime marginal because the inert implications hold on every solution.

Write $p=s$; normalize level-$a$ counts by $p^{-(8+k)a}$. The chart with exactly one zero in the three geometric split coordinates of $X\bmod p$ has mass $3(1-1/p)^2$ by nonsingular lifting and always reveals a factor. The possible-failure chart gets the scaling factor $p^{-9e+3e}=p^{-6e}$. Its remaining equation mod $p$ is $x_1x_2x_3=r^{3e}\sum W_i^3$, with six free coordinates. It is nonsingular even for zero target because $W$ is primitive and $p>3$. For $k=1$ the target is nonzero and the normalized mass is $p^{-6e}(1-1/p)^3$. For any fixed $k$, it is $<3p^{-6e}$: nonzero targets have $(p-1)^2$ triples, zero targets have $3p^2-3p+1$. These counts hold already at precision $3e+1$ after allowing the free digits lost in scaling. Comparing the disjoint revealing and possible-failure charts gives the bound stated for $k=1$ and failure $<p^{-6e}(1-1/p)^{-2}$ for general $k$. Each specified complementary orientation has probability at least $1/196$ under the public Shanks trial. A bad trial cannot forge a successful gcd.

[Exact counts and why one tangent at the seed does not simulate the sampler](../log/cubic-escape-wave.md#why-a-random-tangent-at-the-given-point-samples-the-wrong-chart); [finite primitive-chart controls](../checks/cubic_escape_wave.py). This replaces the height premise in [[ten-variable-cubic-height-factoring]] by a distributional premise, not by an unrestricted point oracle.
