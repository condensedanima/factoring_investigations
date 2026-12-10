---
id: tetrahedral-character-readout-bound
title: Multiplicative-character means on a tetrahedral stratum see at most its cyclic cubic quotient
kind: obstruction
status: proved
quantifier: "all primes r>29, multiplicative characters of any order m>1 on F_r, and nonzero rational functions of the scalar parameter"
assumes: []
depends_on: [tetrahedral-frobenius-rerandomization]
superseded_by: null
tags: [tetrahedral, Frobenius, character-sums, Weil-bound, obstruction]
---

Let $S_r(g)$ be the regular local scalar stratum of an $A_4$ conjugacy class from [[tetrahedral-frobenius-rerandomization]]. Fix a character $\chi$ of $\mathbb F_r^\times$ of exact order $m>1$. For $f\in\mathbb F_r(t)^\times$ write $d=\max(1,\deg f)$ and assign the score $\chi(f(t))=0$ at zeros and poles. For the uniform mean on $S_r(g)$ there is the following dichotomy, uniform in $m$ and $f$:

* If $f$ does not become an $m$-th power on the **geometric tetrahedral cover**, the mean is $O(d/\sqrt r)$ on each of the four strata.
* Otherwise, outside the zeros and poles the score is constant on a stratum and has the form $c\rho(g)$, with $|c|=1$ and $\rho:A_4\to\mu_m(\mathbb C)$ factoring through $A_4/V_4\simeq C_3$. Including the excluded scores costs $O(d/r)$ in the mean. In particular the identity and double-transposition means differ by $O(d/\sqrt r)$ in **both** cases. For a quadratic character every exceptional phase is independent of the class.

Here $\deg f$ is the degree of the map of projective lines (zero for a constant). To see the first assertion, take the twisted conic pencil for a scalar of the prescribed class. It gives a rational map $\pi_g:\mathbb P^1\to\mathbb P^1$ of degree twelve. Over the algebraic closure this is the fixed tetrahedral cover: in split coordinates put $a_i=\sqrt{b_i}\,w_i$; then $\sum a_i^2=0$ and $t'=\sum (a_i/a_{i+1})^2$ with cyclic indices. Sampling uniformly on the pencil after deleting at most fourteen directions yields the uniform stratum law irrespective of the constant fiber multiplicity. The rational function $f\circ\pi_g=A/B$ in reduced form has degree at most $12d$. On the affine parameter line the score is the character of the polynomial $A B^{m-1}$, including the assigned zeros. This polynomial is a geometric $m$-th power if and only if $A/B$ is, because their quotient is $B^m$. Its number of **distinct** roots is at most $24d$, regardless of $m$. [Weil's multiplicative bound, Theorem 3.1 in Kowalski's notes](https://people.math.ethz.ch/~kowalski/exponential-sums-elementary.pdf), bounds the full sum by $24d\sqrt r$ in the nonpower case. The point at infinity and the deletions cost at most 15 before normalization by at least $r-13$.

For the exception, work on the fixed cover $\pi:X\to\mathbb P^1$, with the constant geometric group $A_4$ defined over $\mathbb F_r$, and choose $h\in\overline{\mathbb F}_r(X)^\times$ with $h^m=f\circ\pi$. Each deck transformation $g$ gives $h(gP)/h(P)=\lambda(g)\in\mu_m$, independent of $P$. This is a character and kills $V_4=[A_4,A_4]$. Coefficient Frobenius sends $h$ to $c_0h$, $c_0\in\mu_m$, since $f\circ\pi$ is defined over $\mathbb F_r$. For a point above regular rational $t$ choose its Frobenius representative by $P^{(r)}=gP$. At any finite nonzero value,
\[
 f(t)^{(r-1)/m}=h(P)^{r-1}=c_0\lambda(g).
\]
Conjugating $g$ or changing the lift makes no difference. Compose with the identification of $\mu_m$ giving $\chi$ and average. There are at most $2d$ zero or pole values, and the stratum has size at least $(r-13)/12$, giving the exceptional error bound.

A cubic exception can actually occur. For $r\equiv1\pmod3$, choose $\omega\in\mathbb F_r$ primitive of order three. On the Shanks $x$-line the ratio $u=(x-\omega)/(x-\omega^2)$ obeys $u(Sx)=\omega^2u(x)$ for $Sx=-1/(1+x)$. Thus $u^3=(t-3\omega)/(t-3\omega^2)$: the zero and pole divisors agree and both sides tend to 1 at $x=\infty$. The cubic character of this degree-one rational function distinguishes the two oriented cycles. This refutes a bound claiming cancellation for all rational-function character scores on all four strata without exceptions. An arbitrary Boolean function of a field element, or even of a faithful high-order character's **full value**, need not have a small mean gap. The theorem bounds the complex mean of the specified score, not all such tests. For an observable that does distinguish the two classes in $V_4$, see [[tetrahedral-class-pair-entropy]].

[Finite controls for the nonexceptional and cubic cases](../checks/tetrahedral_class_pair_readout.py).
