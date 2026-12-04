---
id: global-etale-mark-cannot-separate
title: A global prime-to-characteristic torsion endomorphism has no fiber-selective annihilator on a connected base
kind: obstruction
status: proved
quantifier: "every connected base S, invertible prime ell, finite locally constant F_ell vector group scheme G over S and S-endomorphism of that vector group"
assumes: []
depends_on: []
superseded_by: null
tags: [abelian-schemes, etale-torsion, Frobenius, factoring]
---

Let $M$ be an $S$-linear-group morphism of the indicated finite étale group $G$ (in particular multiplication-compatible on $A[\ell]$ for an abelian scheme $A/S$). Its linear actions on any two geometric fibers are conjugate. Indeed the two fiber functors on finite étale $S$-schemes are naturally isomorphic ([Stacks, Theorem 58.6.2(2)](https://stacks.math.columbia.edu/tag/0BND)). Naturality intertwines $M$, addition and scalars. Hence for every $P\in\mathbb F_\ell[T]$ the rank of $P(M)$ is constant and $P(M)=0$ cannot hold on just one fiber. This concerns geometric torsion and global endomorphisms on a *connected* good-reduction base. It says nothing about arithmetic Frobenius elements which vary by closed point, or algorithms using other arithmetic of the fibers.

**Integer-factoring transfer gap.** In [Poonen, Hypothesis Z and Theorem 5.1](../papers/poonen-zeta-factoring.md), distinct fibers all live in the *same* known characteristic, with a single accessible powering operation. Over $\mathbb Z/pq$ the exponent needed for the two arithmetic Frobenii is different. The obstruction above rules out silently substituting a single endomorphism extending over a connected base just because its evaluation is public. In contrast, if an oracle really supplies the two local Frobenii on roots of unity, the following test is elementary. For primes $\ell\nmid N$, in the public free algebra $C=(\mathbb Z/N)[Z]/\Phi_\ell(Z)$ ask for the element that is $Z^p$ modulo $p$ and $Z^q$ modulo $q$. Try $j=1,\ldots,\ell-1$ and gcd-test the coefficients of the difference from $Z^j$. If $p\not\equiv q\bmod\ell$, one candidate is zero in precisely one component: a primitive $\ell$th root has distinct powers in each etale cyclotomic algebra. At least one such $\ell=O(\log N)$ exists by the prime number theorem/primorial bound; a tested prime dividing $N$ itself solves the problem. Conversely the factorization supplies these elements by CRT. This is an equivalence for a *specified* mixed-characteristic element, not for arbitrary matrices on torsion coordinate rings. Different characteristic polynomials alone need not give different minimal polynomials.