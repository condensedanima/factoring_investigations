---
id: lemniscatic-cartier-coefficient-factoring
title: A public-index CM Cartier polynomial isolates the supersingular factor on N = 3 mod 4
kind: theorem
status: proved
quantifier: "all distinct-prime odd semiprimes N = pq = 3 mod 4 (p = 1 mod 4 ordinary, q = 3 mod 4 supersingular); plus precision-2 crystalline Tate-line Frobenius for all odd semiprimes"
assumes: []
depends_on: []
superseded_by: null
tags: ["Cartier-operator","p-adic-Hodge","Hasse-invariant","formal-groups","factoring"]
---

On the lemniscatic CM curve $E: y^2=x^3-x$, changing parameter $t=T/(1-AT)$ in the invariant differential $dt/\sqrt{1-t^4}$ defines the integral polynomials
$$B_m(A)=[T^{m-1}]\big((1-AT)^4-T^4\big)^{-1/2}=\sum_{j=1}^m\binom{m}{j}b_j A^{m-j}\qquad(b_{4v+1}=4^{-v}\binom{2v}{v},\text{ else }0).$$
For every odd prime $r$ and positive integer $s$, reducing $F=D^{-1/2}=D^{(r-1)/2}F^r$ mod $r$ (where $\deg_T D^{(r-1)/2}=2r-2<2r-1$) forces $r-1$ to be the unique surviving degree mod $r$, giving the Cartier factorization
$$B_{rs}(A)\equiv H_r\,B_s(A)^r\pmod r,\qquad H_r=b_r\bmod r.$$
For $N=pq\equiv 3\pmod 4$ ($p\equiv 1\pmod 4$ ordinary, $q\equiv 3\pmod 4$ supersingular), $H_q\equiv 0\pmod q$ while $H_p$ is a unit mod $p$ and $B_q(A)$ has leading term $q A^{q-1}\not\equiv 0\pmod p$. Thus $B_N(A)\equiv 0\pmod q$ identically as a polynomial in $A$, while $B_N(A)\not\equiv 0\pmod p$. Reducing $B_N(A)$ modulo a uniform random monic polynomial $h(A)$ of degree $d=\operatorname{bitlen}(N)+2$ over $\mathbb Z/N$ and taking the coefficient gcd with $N$ returns $q$ with probability at least $1/8$, without any balance assumption on $p,q$. Evaluating $B_N(A)\bmod(h,N)$ in $\operatorname{poly}(\log N)$ time remains open (its order-4 differential recurrence has pivot $2m$, non-invertible across $m\le N$ mod $N$, and finite formal jets of degree $<\min(p,q)$ do not see the height split).

Separately, on the crystalline Tate line $H^2(\mathbb P^1/W(\mathbb F_r))$ (or $\det H^1(E)$), the canonical primewise Frobenius scalar $c\in\mathbb Z/N^2$ satisfies $c\equiv p\pmod{p^2}$ and $c\equiv q\pmod{q^2}$, hence $N\mid c$ and $(c/N)^{-1}\bmod N = p+q$ literally as an integer for every odd semiprime $N=pq$.

[Full proof](../log/2026-12-09-padic-hodge-attack.md); [standalone finite controls](../checks/padic_hodge_attack.py).
