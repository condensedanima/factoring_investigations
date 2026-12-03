---
id: blum-partial-relation-parity
title: Jacobi parity decides whether partial relations can expose a mixed root on a Blum semiprime
kind: lemma
status: proved
quantifier: "all N = pq with distinct primes p and q both 3 mod 4; every list of units and exact relation rows"
assumes: []
depends_on: [partial-relations-primary-split]
superseded_by: null
tags: [factoring, jacobi, partial-relations, blum-semiprimes]
---

Use $f,R,U,H$ from [[partial-relations-primary-split]] ([lemma](partial-relations-primary-split.md)). Define the public bit vector $b$ by $(-1)^{b_i}=(a_i/N)$, the Jacobi symbol. Then $H=f(U)$ contains a square root of 1 other than $\pm1$ **if and only if** $b\cdot u=1\pmod 2$ for some $u\in U$. The test uses the integer span saturated *before* reduction modulo 2. Testing the original rows instead must always return zero, since they evaluate to 1.

**Proof.** By the Chinese remainder theorem a root has signs $(\pm1,\pm1)$ modulo $p,q$. Since $(-1/p)=(-1/q)=-1$, exactly the two mixed roots have Jacobi symbol $-1$. Conversely if $x=f(u)$ has symbol $-1$, its residues are a square at one prime and a nonsquare at the other. For either prime $t$, $v_2(t-1)=1$: a square has odd order, a nonsquare has twice an odd order. Raising $x$ to the odd part of **any** multiple of its order kills both odd parts and leaves the mixed signs. In a Smith basis $R=\bigoplus\mathbb Z s_i u_i$ there is such a basis vector $u_i$ whenever the parity test succeeds. The known $s_i$ is a multiple of $\operatorname{ord}_N f(u_i)$, so its odd part suffices. A gcd with the resulting root minus 1 gives a proper divisor. If the parity test fails then every word in $H$ has Jacobi $+1$, excluding both mixed roots. This converse does not exclude factors obtained by other gcds or from other words.

**One row.** For a nonzero exact relation $v$, let $c=\gcd_i|v_i|$ and $u=v/c$. Its rational line suffices precisely when $b\cdot u$ is odd. In that case $c$ is even and $f(u)^{c/2^{v_2(c)}}$ is a mixed root. Shortness of $v$ by itself does not predict this bit. Regev-style $f(v)^2=1$ can be included as $2v$ and then combined with other rows.

**Scope of the promise.** For primes $p,q\equiv1\pmod4$, even the mixed roots have Jacobi $+1$. One must not infer from a failed parity test there that no mixed root exists. Even under the Blum promise the index-two subgroup $\ker(\cdot/N)$ already has all the units of Jacobi $+1$ and no mixed roots: a large available subgroup alone proves nothing about the required bit.