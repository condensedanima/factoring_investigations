---
id: two-twist-gauss-split
title: Two twisted quadratic interference intensities to constant absolute accuracy split a 1-mod-4 semiprime
kind: lemma
status: proved
quantifier: "every N = pq with distinct primes p,q both 1 mod 4, given any unit a with Jacobi(a,N) = -1 and the two specified approximations"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, gauss-sums, interference, quadratic-characters]
---

Set $e_m(t)=\exp(2\pi i t/m)$ and extend Jacobi by zero on nonunits. For a unit $v$ define $M(v)=\sum_{x\bmod N}(x/N)e_N(vx^2)$ and $Z(v)=|M(v)|^2/4$. Given a unit $a$ of Jacobi $-1$ and approximations to $Z(1)$ and $Z(a)$ each with absolute error at most $1/8$, recover a prime factor in deterministic polynomial bit time. This is an extraction theorem, **not** a way to evaluate the sums. The precision refers to the unnormalized $Z$.

**Local identity.** For $r\equiv1\pmod4$ prime, let $\lambda$ be its quadratic character and $\chi$ a quartic character with $\chi^2=\lambda$. Write $L_r(v)=\sum_x\lambda(x)e_r(vx^2)$. The weight over $x^2=y$ is $\chi(y)+\bar\chi(y)$: it is zero at 0 and on nonsquares, and equals $2\lambda(x)$ at a nonzero square. Hence for $v\ne0\bmod r$, $L_r(v)=A+\delta\bar A$, with $A=\bar\chi(v)G(\chi)$ and $\delta=\chi(-1)\in\{\pm1\}$, using $G(\bar\chi)=\delta\overline{G(\chi)}$.

The [Gauss–Jacobi identities](../papers/conrad-gauss-jacobi.md) give $|A|^2=r$ and $G(\chi)^2=J(\chi,\chi)G(\lambda)$, where $G(\lambda)=\pm\sqrt r$. Write $J(\chi,\chi)=u+iw$ with $u,w\in\mathbb Z$; $u^2+w^2=r$. Both coordinates are nonzero since the prime $r$ is not a square. Now $|L_r(v)|^2/2=r+\delta\operatorname{Re}(A^2)$ and $\bar\chi(v)^2=\lambda(v)$. Thus for a fixed signed choice $C_r=\pm u$, with $0<|C_r|<\sqrt r$,

$$|L_r(v)|^2/2=r+\lambda(v) C_r\sqrt r.$$

**Cancel one radical.** CRT factors $M(v)=L_p(vq^{-1}\bmod p)L_q(vp^{-1}\bmod q)$. Absorb the two fixed inverse-residue symbols into signed integers $u_p,u_q$ of the same sizes as $C_p,C_q$. Then

$$Z(v)=(p+(v/p)u_p\sqrt p)(q+(v/q)u_q\sqrt q).$$

Exactly one local Legendre symbol changes from $+1$ to $-1$ between $v=1$ and $v=a$. In $S=Z(1)+Z(a)-2N$ the mixed radical cancels, and $S$ is either $2q u_p\sqrt p$ or $2p u_q\sqrt q$. Therefore $K=S^2/(4N)$ is either $q u_p^2$ or $p u_q^2$. The other prime does not divide that integer, so $\gcd(K,N)$ is a prime factor.

**Precision and limits.** Since $|S|<2N$, the given errors change $S$ by at most $1/4$ and $K$ by at most $1/4+1/(64N)<1/2$. Round once, then take the gcd. Finding a negative-Jacobi twist is a separate deterministic task; the symbol is publicly testable. Under quadratic GRH a search through $n^6$ suffices for large $N$ (the character estimate in [[majority-order-relations-grh]], [note](majority-order-relations-grh.md)); the extraction itself assumes no GRH. If a prime factor is $3\pmod4$, its local $L_r$ vanishes by pairing $x$ with $-x$, so all unit twists here vanish. On the $1,1$ promise $Z(v)<4N$: the normalized intensity $|M(v)|^2/N^2=4Z(v)/N^2$ is at most $16/N$, and the proposed constant error on $Z$ asks for $O(N^{-2})$ absolute error on that intensity. Ordinary inverse-polynomial-in-$\log N$ precision does not meet the requirement. Nonvanishing alone is constant on the promise and does not give $K$.

**Finite check, separate from proof:** [five small fixed semiprimes](../checks/two_twist_interference.py), using the direct global sum rather than the local identity.