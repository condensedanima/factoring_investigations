---
id: complementary-norm-valuation-lock
title: Every primitive zero of a complementary norm-block form splits the modulus
kind: lemma
status: proved
quantifier: "all distinct-prime semiprimes and complementary cyclic fields of common degree d>=2 with bases locally maximal at the input primes"
assumes: []
depends_on: []
superseded_by: null
tags: ["factoring","norm-forms","valuations"]
---

Let $N=sr$. Let $s$ split and $r$ be inert in $K$, with the reverse in $L$, both of degree $d$. Let $Y_j$ range over any subset of the basis coordinates of $L$. For $1\le k\le d-1$, every primitive integral representative of a rational projective zero of
$$\operatorname{Nm}_K X-\sum_{j=1}^kN^j\operatorname{Nm}_L Y_j+N^d H=0$$
has $\gcd(N,\operatorname{coeffs}X)=r$. Here $H$ is any integral homogeneous form of degree $d$.

Modulo $r$, the field norm forces $r\mid X$. If $s\mid X$, its norm vanishes modulo $s^d$. At stage $j$, all previous blocks also contribute zero modulo $s^{j+1}$, so reduction and division by $s^j$ force $s\mid\operatorname{Nm}_L Y_j$. The inert residue algebra is a field and the coordinate subspace injects into it, so $s\mid Y_j$. All coordinates would be divisible by $s$.

For odd $d$, if the cyclic fields also have disjoint finite ramification, the unrestricted $X,Y_1$ slice is soluble provided $H$ vanishes on it. By Dirichlet choose a prime $u\equiv s^{-1}$ modulo a thickening of the conductor of $K$, $u\equiv r$ modulo the analogous modulus for $L$, and $u\equiv1\pmod N$. The moduli are coprime; thicken so that an element congruent to 1 is a local $d$-th power at the ramified primes (Hensel at 1). Reciprocity shows that $u$ splits in both fields. The numbers $su$ in $K$ and $r/u$ in $L$ are local norms at ramified primes by construction, at the two primes supporting each by splitting, at all other finite primes by surjectivity on unramified units, and at infinity. Cyclic Hasse norm gives $\alpha,\beta$ with norms $su,r/u$, so $(\alpha,\beta^{-1},0,\ldots,0)$ is a point. With all $d$ blocks unrestricted the form has $d^2$ variables. This does not prove smoothness for general $d$, supply complementary fields for growing $d$, or bound point-finding complexity by degree. See [[smooth-cubic-point-search-factoring]] for a public cubic construction.

[Source](../log/2026-12-09-cubic-norm-shell-descent.md#complementary-fields-every-point-on-a-smooth-cubic-factors); [finite cubic controls](../checks/cubic_norm_shell_descent.py).
