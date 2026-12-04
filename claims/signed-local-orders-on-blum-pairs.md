---
id: signed-local-orders-on-blum-pairs
title: One of the four neighboring orders suffices on 3,7-mod-8 semiprimes
kind: lemma
status: proved
quantifier: "every N=pq with p=3 mod 8 and q=7 mod 8 and supplied positive M divisible by any one of p-1,p+1,q-1,q+1"
assumes: [quadratic-Dirichlet-GRH]
depends_on: [one-prime-defect-polytime-grh]
superseded_by: null
tags: [factoring, norm-one-torus, conditional, order-certificates]
---

Let $p\equiv3\bmod8$, $q\equiv7\bmod8$, $N=pq$. If a positive, **unfactored** $M$ is divisible by any one of $p-1,p+1,q-1,q+1$, we can split $N$ deterministically in polynomial bit time under quadratic Dirichlet GRH. We do not need to know which prime or which sign. No size balance between $p,q$ is required. A polynomial residual defect at any one of these orders can be absorbed by multiplying $M$ by $K!$ as in [[one-prime-defect-polytime-grh]]. This extends the *supplied-input* reduction, not the construction of $M$. [Williams's $p+1$ method](https://doi.org/10.1090/S0025-5718-1982-0658227-7) is the classical norm-one-group antecedent.

**Three cases with fixed probes (no GRH).** Try the ordinary base 2. Its local 2-heights are 1 and 0, so if either minus order divides $M$, its Miller chain produces a divisor. For the $p+1$ case use the algebra $R_D=(\mathbb Z/N)[s]/(s^2-D)$ with $D=2$, $u=1+s$, $z=u/\bar u$, where the bar sends $s$ to $-s$. Below we show that the local order of $z$ has 2-height 2 at $p$ and 1 at $q$; the local group at $p$ has order $p+1$.

**Norm character.** For general $D=x^2+y^2$ coprime to $N$, take $u=x+s$ of norm $-y^2$, with $y$ a unit. Modulo an odd $r\mid N$, the norm-one group is cyclic of order $L_r=r-(D/r)$. In the split case $u=(u_1,u_2)$, and $z$ in the first coordinate is $u_1/u_2$, a square iff $u_1u_2$ is a square. In the inert case write $u=g^e$ for a generator of $\mathbb F_{r^2}^{\times}$. Then $z=(g^{1-r})^e$ in the norm-one group and $\operatorname{Nm}(u)=(g^{r+1})^e$ in $\mathbb F_r^{\times}$; both are squares iff $e$ is even. Since $p,q\equiv3\bmod4$, the norm $-y^2$ is a nonsquare at both. Hence $z$ has full local 2-height $v_2(L_r)$ at each prime. For $D=2$, it is inert at $p$ and split at $q$, giving the stated $2,1$.

**The $q+1$ case.** It is enough to try one $D=x^2+y^2$ nonsquare at $q$. Then $L_q=q+1$ has 2-height at least 3 and $L_p=p\pm1$ has height at most 2. Put $n=\lceil\log_2 N\rceil$, $B=n^6$. Trial division through $B$ handles small prime factors. There exists a prime $D\le B$, $D\equiv1\bmod4$, $(D/q)=-1$: the indicator on primes not dividing $2q$ is $(1+\chi_{-4})(1-\chi_q)/4$. The three nonprincipal characters involved are primitive quadratic (of conductor $4,q,4q$), so the GRH explicit-formula error $O(\sqrt B\log^2(4qB))=o(B)$ leaves positive weight. Every such $D$ is a sum of two positive squares; enumerate $x,y\le\sqrt B$, testing gcds, so neither solving a norm equation nor finding the target prime is an oracle. Sufficiently small $N$ can be handled by trial division as a finite fallback.

For each probe write $M=2^h m$, $m$ odd, and for $j=0,\ldots,h$ compute $z^{2^jm}=U_j+V_js$ and $\gcd(N,U_j-1,V_j)$. At the covered prime the final value is 1. If no proper gcd appears there must be a global identity by the last stage; but unequal local 2-heights force different *first* identity stages, a contradiction. Initial gcds handle any nonunits; stop at a proper divisor. The number of probes is polynomial in $n$, and exponentiation is polynomial in $n$ and the bit length of $M$. [[short-quadratic-norm-nonresidue]] gives a separately conjectural one-parameter replacement for the GRH step. [Finite check](../checks/small_norm_torus.py).
