---
id: odd-order-factor-excluded-disk-count
title: Uniform class counts after excluding all primes of an odd modulus in a quadratic order
kind: lemma
status: proved
quantifier: "all odd N>=3, primes k>4 not dividing N with D=-kN equal to 1 mod 4, and all Z>=1"
assumes: []
depends_on: [factored-ideal-class-smoothing]
superseded_by: null
tags: [quadratic-orders, ideal-counting, genus-theory, geometry-of-numbers]
---

Put $g=2^{\omega(N)}$, $F=\varphi(N)/N$. In **each** proper ideal class of the order of discriminant $D=-kN$, the number of integral invertible ideals of norm $\le Z$ prime to $N$ is

$$\pi ZF/\sqrt{|D|}+O\big(g(1+\sqrt Z)\big).$$

The constant is absolute. The $\omega(N)$ signs $(\cdot/r)$ of norms coprime to $D$, $r\mid N$ prime, are independent genus coordinates, so squaring the class group has $g$ preimages per square class. These are the algebraic and disk-count steps of [[arbitrary-twist-square-window-dirichlet-grh]], with **no** assertion about primes in intervals and no analytic assumption.

Choose an integral invertible ideal $B$ in the inverse class, prime to $N$, by weak approximation at its prime ideals. The counted ideals are $(\alpha)/B$ for nonzero $\alpha\in B$ with $|\alpha|\le\sqrt{Z\operatorname{Norm} B}$, modulo the two units. There are no exceptional units since $k>4$ ramifies in the underlying imaginary quadratic field. Modulo every $r\mid N$, the order has a unique residue map to $\mathbb F_r$; its norm is the square of this reduction. This follows from the repeated root of the defining quadratic polynomial modulo $r$ and holds in nonmaximal orders, including when $v_r(N)$ is even. Since $B$ is prime to $r$, this residue map on $B$ is onto. For squarefree $d\mid N$ the joint kernel at its primes is an index-$d$ sublattice by CRT. Its covolume is $d\operatorname{Norm}(B)\sqrt{|D|}/2$ and its shortest nonzero vector has length at least $\sqrt{\operatorname{Norm} B}$, since $(\alpha)/B$ is an integral ideal. The planar disk estimate of [[factored-ideal-class-smoothing]] thus gives the area term $\pi Z/(d\sqrt{|D|})$ after division by two, with error $O(1+\sqrt Z)$. Inclusion-exclusion gives the count. No algorithm needs the representative $B$ or the factors.

For the genus statement use [Bosma–Stevenhagen, §3](../papers/bosma-stevenhagen.pdf) for odd discriminants. The characters of the primes dividing $D$ have one relation, the field-discriminant character; its coefficient at $k$ is nonzero since $v_k(D)=1$. Deleting this coordinate leaves all the $r\mid N$ signs independent. The norm-exclusion condition in the count only excludes $r\mid N$, not $k$; away from $N$ the order is maximal, including at $k$. Thus the factored-norm ideal proposal in [[factored-ideal-class-smoothing]] applies to all counted ideals. [Reduced-class and genus fixtures](../checks/short_square_rare_relations.py); [hyperbola counts and nonmaximal-order fixtures](../checks/square_window_sampling.py).
