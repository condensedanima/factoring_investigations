---
id: polynomial-exponent-menu-obstruction
title: Polynomial evaluations miss a large local order factor at both primes on a positive proportion of balanced inputs
kind: obstruction
status: proved
quantifier: "each polynomial-size length-dependent integer-polynomial menu, each fixed 0<a<b<1/2, and all sufficiently large dyadic X"
assumes: []
depends_on: []
superseded_by: null
tags: [order-certificates, shifted-primes, factoring, distribution]
---

Let $X=2^k$, $I=(X,9X/8]$, $p\in I$ prime $3\bmod8$, $q\in I$ prime $7\bmod8$, and $N=pq$. All these products have the same bit length $n=2k+1$. Let $F_n\in\mathbb Z[t]$ be nonzero, of degree and maximum coefficient **bit length** $n^{O(1)}$, chosen using $n$ but not $p,q$ or the remaining bits of $N$. On a positive fraction of these pairs each of $p-1,q-1$ has a prime divisor $r\in[X^a,X^b]$ which does **not** divide $F_n(N)$. The fraction is bounded away from zero independently of $n$ for fixed $0<a<b<1/2$. In particular, even allowing residual defects, both exceed any fixed polynomial in $n$. The prime witnesses may differ.

This covers the product of polynomially many nonzero polynomials of polynomial degree and coefficient bit length. It therefore also covers any positive candidate dividing the absolute value of that product on the selected inputs: trying every candidate does not help. Examples include products of $N^j-1$, $N^j+1$, shifted powers, smooth factorials of polynomial arguments, and $\binom Nj$ for polynomial $j$ via its numerator. It does not bound modular reductions, data-dependent high-complexity functions, or factoring algorithms in general. The test class is the one on which [[one-prime-defect-polytime-grh]] needs only the base 2 once a valid certificate exists.

**Shifted primes.** Exclude the primes dividing the content of $F_n$. The number excluded is polynomial in $n$, since the content divides a nonzero coefficient. For $c=3,7$ let $P_c$ be the primes in $I$ congruent to $c\bmod8$. For each remaining prime $r\in[X^a,X^b]$, mark $p\in P_c$ if $r\mid p-1$. This is one reduced class modulo $8r$. Sum over $r$: [Bombieri–Vinogradov, Theorem 17.1](https://kskedlaya.org/ant/chap-bombieri.html#T-bv), at both endpoints of $I$, gives the total von Mangoldt weight

$$\frac{|I|}{4}\sum_r\frac1{r-1}+o(X) = \frac{|I|}{4}\big(\log(b/a)+o(1)\big).$$

Here $8X^b<X^{1/2}(\log X)^{-B}$ eventually for any fixed $B$; the excluded reciprocal sum is $o(1)$, and the displayed prime reciprocal sum follows from Mertens' theorem for primes. Prime powers of exponent at least two contribute $O_a(\sqrt X\log^2 X)$ in total: each integer in $I$ is marked by at most $\log(9X/8)/(a\log X)$ prime divisors of one less than itself. Dividing by $(1+o(1))\log X$ gives $(\log(b/a)+o(1))|P_c|$ incidences. The same bounded multiplicity shows that a positive fraction of $P_c$ has a mark. Choose one $r(p)$ per marked prime for the proof; the algorithm is not told it.

**Eliminate the polynomial roots.** For a marked $p\in P_3$, $F_n(pq)\equiv F_n(q)\pmod{r(p)}$. At most $\deg F_n$ residue classes can vanish over this field. Uniformly in $p$, at most $\deg F_n\,(|I|/X^a+1)=o(|P_7|)$ possible $q$ are lost, even counting nonprimes. Interchange $p,q$ for the second bad set. The marked Cartesian product had positive relative size and the two losses together are $o(|P_3||P_7|)$. Both surviving witnesses divide the respective residual defects. This includes constant nonzero $F_n$; a menu containing the zero polynomial supplies no *positive* exponent through that entry.

**Scale and conditional extension.** For every fixed $0<\epsilon<1/4$ one can take $a$ just above $1/2-2\epsilon$, so both missed prime factors exceed $N^{1/4-\epsilon}$ on a positive fraction. Separately, **assuming Elliott–Halberstam** as stated in [Conjecture 17.2](https://kskedlaya.org/ant/chap-bombieri.html#conj-eh), the same proof permits $b<1$ and gives $N^{1/2-\epsilon}$ for any fixed $0<\epsilon<1/2$. No such level beyond $1/2$ is attributed to Dirichlet GRH.
