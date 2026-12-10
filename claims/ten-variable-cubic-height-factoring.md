---
id: ten-variable-cubic-height-factoring
title: Minimum-height cubic point search in any fixed dimension n>=10 factors semiprimes, while unrestrained scalar padding escapes
kind: theorem
status: proved
quantifier: "every fixed n>=10, all odd distinct-prime semiprimes, and smooth cubics over Q"
assumes: []
depends_on: ["smooth-cubic-point-search-factoring"]
superseded_by: null
tags: ["cubic-hypersurfaces","height-bounds","factoring"]
---

Let $F$ be the smooth nine-variable cubic of [[smooth-cubic-point-search-factoring]], which has a rational witness of height $h_{\min}(F)\le N^{O(1)}$.
1. **Scalar padding escapes unrestricted solvers:** For every integer $e\ge 0$ and nonzero $c$ coprime to $N$, the smooth ten-variable cubic $G=F+cN^e W^3$ admits rational points with $W\ne 0$ and uninformative $\gcd(N,X)$ ($1$ when $e=0$, $N$ when $e\ge 1$), lifted from explicit local points via Browning–Heath-Brown's ten-variable congruence theorem.
2. **Approximate minimum-height search in any fixed $n=9+k\ge 10$ factors:** Let $b=\lceil k/9\rceil$ and fix smooth $\mathbb Q_2$-anisotropic cubic blocks $A_1,\ldots,A_b$ of sizes covering the $k$ added coordinates (e.g., three Shanks $a=0$ norm blocks with weights $1,2,4$ plus a mod-5 diagonalizing $8H_0$ lift). Put $G_C=F+\sum_{j=1}^b C^j A_j(W_j)$. For any target radius $B$, choosing $C>B^3\max(\|F\|_1,\max_j\|A_j\|_1,1)$ forces every integral zero of $G_C$ with sup height $\le B$ to satisfy $F=0$ mod $C$, hence $F=0$ over $\mathbb Z$, and iteratively $A_j(W_j)=0\implies W_j=0$ by anisotropy. Since $h_{\min}(G_C)\le h_{\min}(F)\le N^{O(1)}$, any randomized polynomial-bit oracle returning a point of height at most $h_{\min}(G)^d\operatorname{poly}(\operatorname{bitlength}G)$ (for any fixed $d$) factors semiprimes when queried at polynomial-bit $C$ (e.g., $C=2^{\lceil\log_2(2N)\rceil^2}$).
3. **Sharp coefficient-height boundary:** On this soluble-section family, a guarantee $h(P)\ll H(G_C)^\alpha$ for $\alpha<1/(3b)$ ($\alpha<1/3$ for $10\le n\le 18$) likewise forces $W=0$ and factors $N$. However, **no universal $\alpha<1/3$ bound can exist on all smooth cubics in $10\le n\le 18$ variables**: replacing $F$ by the fixed anisotropic nonary block $A$ produces a smooth, globally soluble (Heath-Brown) form $A+CW^3$ with every nonzero rational zero having $W\ne 0$ and height $\ge(C/\|A\|_1)^{1/3}$.

[Full proof](../log/2026-12-09-nine-var-smooth-cubic-points.md#padding-across-ten-variables); [checks](../checks/nine_var_smooth_cubic_points.py).
