---
id: fixed-square-probes-private-primes
title: Any fixed finite list of translated squares can miss every useful parity dependency
kind: obstruction
status: proved
quantifier: "each fixed finite list of nonzero integers x_i and positive integers k_i; infinitely many N = pq with p < q < 2p and p,q both 3 mod 4"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, square-congruences, private-primes]
---

Take the square relations $x_i^2\equiv F_i=x_i^2-k_iN\pmod N$ from any list fixed independently of $N$. For infinitely many balanced Blum semiprimes, **every** product of these rows that makes the integer right side a square gives matching roots up to a global sign. This holds even if someone supplies the complete prime factorizations of the $F_i$.

**Proof.** Group indices with the same rational value $x_i^2/k_i$. For each group $C$ take a representative $(x_C,k_C)$ and choose a distinct odd prime $r_C$ not dividing any $x_i,k_i$, nor any of the nonzero cross-differences $k_Dx_C^2-k_Cx_D^2$ between representatives. Prescribe $N\equiv (x_C^2+r_C)k_C^{-1}\pmod{r_C^2}$. This reduced residue forces $v_{r_C}(F_C)=1$ and $v_{r_C}(F_D)=0$ for $D\ne C$.

These simultaneous conditions hold for infinitely many $N=pq$ as specified: take $p\equiv1\pmod{r_C^2}$ and $q$ in the prescribed class for $N$ modulo each $r_C^2$, with $p,q\equiv3\pmod4$. CRT gives two fixed reduced progression classes. The prime number theorem in fixed arithmetic progressions supplies $p\in(X,5X/4)$ and $q\in(3X/2,2X)$ for all sufficiently large $X$. Both then avoid the fixed $x_i,k_i$.

Write $\gamma_i=x_i/x_C$ for $i\in C$. Exactly over the rationals, $F_i=\gamma_i^2 F_C$. For a product $\prod F_i^{t_i}$ to be square, its private valuations force $\sum_{i\in C}t_i=2h_C$ for each $C$. Its two rational roots are $\pm\prod_i\gamma_i^{t_i}\prod_C F_C^{h_C}$. Modulo $N$ these equal $\pm\prod_i x_i^{t_i}$, since $F_C\equiv x_C^2$. Denominators are units. No mixed root occurs.

This quantifier does **not** cover probes depending on $N$ or a list of length polynomial in $\log N$ growing with the input. In particular it says nothing against $x=\lceil\sqrt N\rceil+t$. It rules out a fixed menu of multipliers and roots, not the [adaptive character-lift target](blum-square-relations-rank.md).