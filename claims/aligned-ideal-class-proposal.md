---
id: aligned-ideal-class-proposal
title: The same exact sampling weight for every class of different quadratic orders
kind: lemma
status: proved
quantifier: "every negative quadratic order discriminant D with |D| <= Y, including nonfundamental and even discriminants"
assumes: []
depends_on: [factored-ideal-class-smoothing]
superseded_by: null
tags: [class-groups, nonmaximal-orders, exact-sampling, ternary-forms]
---

Fix an integer $Y\ge4$, $Z=2^L\ge256Y^4$, a negative order discriminant $D$, $\delta=|D|\le Y$, and $1\le K\le Z/(64\lceil\sqrt\delta\rceil)$. A single proposal, using no factor of $D$, returns an explicit proper invertible class or fails. For **each** $c\in\operatorname{Pic}(O_D)$ its success mass is exactly
\[
 \Pr[c]=\frac{K\,P_Y}{18(L+1)ZY},\qquad P_Y=\#\{p\text{ prime}:Y<p\le2Y\}.
\]
The expected bit cost of one trial is polynomial in $L$. Crucially $P_Y$ is a *common* constant that need not be computed, and $K$ can be chosen separately on each call. Neither a class number, a conductor, a totient, nor a mixing limit is evaluated.

**One ideal per slot.** Use the factored hyperbola in [[factored-ideal-class-smoothing]] with cutoff $Z$: select a uniform block $j\in[0,L]$, independent uniform **factored** integers $u\in[2^j,2^{j+1})$, $v\in[1,2^{L-j}]$, reject $uv>Z$ and $\gcd(uv,D)>1$. Use [Kalai’s algorithm](https://www.microsoft.com/en-us/research/wp-content/uploads/2016/11/2003-Generating_Random_Factored_Numbers_Easily.pdf), not a factorer for a prescribed integer. At each split prime attach its two exponents to two oriented ideals in a fixed order; at each inert prime require equal exponents. Outside $D$ the order is locally maximal and unramified, so every integral ideal $J$ prime to $D$ of norm at most $Z$ gets raw mass $1/((L+1)Z)$, also when $D$ is nonfundamental. Hensel lifting only takes place at *known* prime factors of the proposed integers.

**Choose a box after seeing the class.** For the output class $c=[J]$, fix any deterministic reduced representative $B$ of $c^{-1}$, with norm form $F(x,y)=|\alpha|^2/\mathrm NB=ax^2+bxy+cy^2$ in its integral basis. Here the coefficient $c$ in $F$ is not the ideal class. We have $|b|\le a\le c$, $a\le\sqrt{\delta/3}$ and $c=(b^2+\delta)/(4a)\le\delta/(3a)$. All generators of $JB$ are computable by two-dimensional Gauss reduction: they are precisely its shortest vectors, each of norm $\mathrm N(JB)$, since it is a principal invertible ideal. Select one uniformly among the $w_D\in\{2,4,6\}$ generators, including at $D=-3,-4$. Conversely each nonzero point $\alpha\in B$ supplies the ideal $(\alpha)/B$; the condition prime to $D$ is exactly $\gcd(F(x,y),D)=1$.

Take $U,V$ the largest multiples of $\delta$ not exceeding respectively $\sqrt{Z/(8a)}$ and $\sqrt{Za/(8\delta)}$. They are at least half their respective upper bounds, so $UV\ge Z/(32\sqrt\delta)$. Keep pairs $1\le x\le U$, $1\le y\le V$. All have $F\le Z$ by $F\le 2ax^2+2cy^2$. Their prime-to-$D$ fraction is **exactly** $\varphi(\delta)/\delta$. At an odd $p\mid D$ a primitive discriminant-$D$ form has nonzero rank one modulo $p$ and hence $p$ zero pairs among $p^2$. At $2\mid D$ the nonzero mod-two form is a linear function on the two bits, since $b$ is even. CRT proves the count because both sides are full multiples of $\delta$; no factorization enters the computation. Thin by $K w_D/(6UV)\le1$. The raw mass per class is now $K\varphi(\delta)/(6(L+1)Z\delta)$.

**Remove the unknown totient.** Let $H=\lceil2Y/\delta\rceil$. Draw a uniform integer in $[1,H\delta]$ conditional on being prime to $\delta$, by gcd rejection. Require it to be prime and in $(Y,2Y]$, and pass a further coin of bias $H\delta/(3Y)$. Every prime in this band exceeds $\delta$, even when $\delta=Y$. The conditional interval consists of $H$ complete periods, so the combined bias is $P_Y\delta/(3Y\varphi(\delta))$. This cancels the mask without computing either $P_Y$ or $\varphi(\delta)$. The unit rejection costs at most $1+\log_2\delta$ expected draws, by ordering the distinct prime divisors. Primality can be certified in polynomial time.

**Normalized consequence.** On taking $Y=2\delta$, $L=O(\log Y)$ and maximal permitted $K$, repeated trials give the exactly uniform class. The expected proposal count is $O(\sqrt\delta\,(1+\log\delta)^2/h(D))$ by the prime number theorem. Under quadratic Dirichlet GRH this is polynomial in $\log\delta$ for every order: the order class-number formula gives $h(D)=w_D\sqrt\delta L(1,\chi_D)/(2\pi)$, and the primitive lower bound and the removed Euler factors give $L(1,\chi_D)\gg(1+\log\delta)^{-2}$. The *raw* equal-mass identity and its one-trial bit bound are unconditional. The raw normalizer, unlike an independently normalized random walk in each class group, makes proposals comparable across varying discriminants. It does not invert squaring in the class group.

[Arithmetic implementation and finite exact-mass controls](../checks/aligned_class_proposal.py).
