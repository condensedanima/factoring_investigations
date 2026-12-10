---
id: compressed-theta-class-order
title: One compressed principal theta coefficient gives the exact order of a split prime class
kind: lemma
status: proved
quantifier: "N=pq congruent to 3 mod 4, distinct odd primes; every unramified split prime ell"
assumes: []
depends_on: []
superseded_by: null
tags: [theta-series, class-groups, order-finding, salie]
---

Let $\mathcal O$ have fundamental discriminant $-N$, and let $r_N(M)$ count its elements of norm $M$. For a split prime $\ell$, let $A$ be the class of either prime above $\ell$ and $e=\operatorname{ord}(A^2)$. Then

$$r_N(\ell^{2m})=2+4\lfloor m/e\rfloor \qquad (m\ge0).$$

Given the **exact** integer on the left for the single binary exponent $m=2N^2$, we can compute $\operatorname{ord}(A)$ in time polynomial in $\log N+\log\ell$ given the reduced form for $A$. Conversely its order computes the coefficient. Knowing the prime factorization of the *index* thus does not turn compressed theta evaluation into ordinary polynomially many form products. There is no assertion that this order problem is equivalent to factoring $N$.

**Proof.** The ideals of norm $\ell^{2m}$ are $\mathfrak l^j\bar{\mathfrak l}^{2m-j}$, $0\le j\le2m$. The principal ones are exactly those with $e\mid j-m$; each has two generators because the only units are $\pm1$. Count multiples of $e$ in $[-m,m]$. A reduced positive definite form satisfies $a\le L=\lfloor\sqrt{N/3}\rfloor$, $|b|\le a$, with $c$ uniquely determined by $a,b$; hence $e\le h(-N)\le L^2+2L\le N$ for $N\ge15$. For $m=2N^2$, put $Q=(r_N(\ell^{2m})-2)/4$. Then $m=eQ+s$, $0\le s<e\le N<Q$, so $e=\lfloor m/Q\rfloor$. Testing $A^e=1$ distinguishes order $e$ from order $2e$. By contrast, the first difference of adjacent even-power coefficients for $m\ge1$ is just $4\mathbf1_{A^{2m}=1}$, computable by binary powering. The compressed coefficient is a **count** of these indicators, not a single indicator.

**What one can compute now.** If $N=pq$ with $p\equiv3,q\equiv5\bmod8$, take $A=[2,1,(N+1)/8]$. Its order $d$ is even: a generator of $\mathfrak l^d$ would give $x^2+Ny^2=4\cdot2^d$, impossible at $p$ for odd $d$ since $(2/p)=-1$. For a polynomial bound $B$, raise $A$ to $E=\prod_{3\le h\le B,\ h\ {m prime}}h^{\lfloor\log_h N\rfloor}$ and square repeatedly at most $\lceil\log_2 N\rceil$ times. This uses only $N$. The chain contains a nonprincipal involution iff the odd part of $d$ is $B$-smooth. Its normalized reduced form $[a,b,c]$ has $b=a$ or $a=c$: equivalence to the inverse and uniqueness in the interior of the reduced domain force a boundary (the other case $b=0$ has even discriminant). When $b=a$ one has $N=a(4c-a)$; when $a=c$, $N=(2a-b)(2a+b)$. The principal class is excluded, and $a>1$, $|b|\le a\le c$ ensure both factors are nontrivial. The factors then give all unit-scale Salié intensities by [[salie-soft-log-primary-frequencies]]. This last factoring mechanism is classical Schnorr–Lenstra, **not** a direct evaluation of the interference on unrestricted $N$. At $N=119$ the class above $2$ has odd order 5, so evenness cannot be dropped outside the stated congruences.

[Derivation, coefficient sampling obstruction and examples](../log/2026-12-04-salie-analytic-construction.md); [standalone direct enumeration and form computation](../checks/salie_analytic_construction.py); [Lenstra–Pomerance, pp. 483–484](../papers/lenstra-pomerance.pdf).