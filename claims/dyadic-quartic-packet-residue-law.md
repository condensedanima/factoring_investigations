---
id: dyadic-quartic-packet-residue-law
title: Small rational congruences leave the full quartic packet conic at dyadic auxiliary primes
kind: obstruction
status: proved
quantifier: "each fixed d>0, sufficiently large n, balanced n-bit products of primes 5 modulo 8 in the specified intervals; conditional on rational residues modulo M"
assumes: []
depends_on: [untwisted-frobenius-packets, quartic-trace-ratio, untwisted-interference-decoding]
superseded_by: null
tags: [quartic-interference, Gaussian-primes, ray-classes, list-pruning]
---

Put $X=2^{(n-1)/2}$ and $Q=n^d$. Independently choose uniform primes $p,q\equiv5\pmod8$ from $(X,1.05X]$ and $(1.10X,1.15X]$, respectively. Then $N=pq$ has $n$ bits. Write $L_\ell=\ell-(-1/\ell)$ and let $b_\ell(t)$ be 4 if $t,1-t$ are both nonzero squares, 2 if $t=0$ or $1$, and 0 otherwise.

For every $0<\epsilon<1/2$ there is a $\delta>0$ such that the following holds uniformly for $M\le X^\delta$. Fix any $S$ of odd prime divisors of $M$ in $(Q,2Q]$, and condition on an admissible unit class $N\equiv a\pmod M$ with $(a/\ell)=-1$ for all $\ell\in S$. Then the packets of [[untwisted-frobenius-packets]] have joint law

$$\Pr[k_\ell=j_\ell\ (\ell\in S)\mid N\equiv a\pmod M]=(1+O(\epsilon))\prod_{\ell\in S}\frac{b_\ell(j_\ell/a)}{L_\ell}.$$

In particular zero-probability entries are impossible, and *every* allowed tuple occurs. The relative error can be taken $o(1)$ if $M=X^{o(1)}$. Admissibility at 2 means compatibility with products of two primes $5\bmod8$; every odd unit class is admissible. There is no GRH hypothesis.

**Count the Gaussian coordinates.** For a rational prime $r\equiv5\bmod8$, the two prime ideals above $r$ have unique primary generators congruent to $3+2i\bmod4$. Conversely, in these classes a prime ideal is not inert: the associates of an inert rational prime have a zero real or imaginary coordinate modulo 4. Count the two conjugate choices as two orientations throughout, an equal weight on every rational prime. For a primary generator $u+iw$, its real coordinate is odd and $u^2+w^2=r$. By [[quartic-trace-ratio]] and the identification of the odd coordinate in [[untwisted-interference-decoding]], the coefficient in the packet satisfies $C_r^2=u^2$. On a branch where $(r/\ell)=1$, $k_\ell/N=C_r^2/r\pmod\ell$.

Take the ray class field of $K=\mathbb Q(i)$ modulo the rational integer $m=\operatorname{lcm}(4,M)$. In [Thorner–Zaman, Thm 1.4, p. 3](../papers/thorner-zaman-chebotarev.md), choose the full abelian group for $H$. Every conductor norm is at most $m^2$, $[K:\mathbb Q]=2$ and $D_K=4$. For $z\asymp X$ the per-class count equals

$$\frac{D_\theta(z)}{|G|}(1+O(E)),\quad D_\theta(z)=\operatorname{Li}(z)-\theta\operatorname{Li}(z^\beta),\quad E\ll e^{-c\log X/\log(2m)}+e^{-c\sqrt{\log X}}.$$

Here $\theta=0$ if there is no exceptional zero, otherwise it is the value of the unique exceptional real character at the class and $\beta$ is its zero. Choosing $\delta$ small meets the theorem's lower bound $X\ge (16m^2)^{c_2}$ and makes $E$ as small as prescribed. The same relative error, up to a fixed constant, holds on either of our two intervals $[uX,vX]$. For the delicate sign $\theta=1$, $D'_1(z)=(1-z^{\beta-1})/\log z$ and $D_1(z)\le z(1-z^{\beta-1})/(\beta\log z)$. The derivative integrated across the interval bounds its increment below by a constant times $D_1(vX)$: $\beta\ge1/2$ and $(1-(vX)^{\beta-1})/(1-(uX)^{\beta-1})\le\log(vX)/\log(uX)$. The other signs follow directly from the logarithmic integral. The bound is relative before summing any classes.

**Why a possible exceptional zero does not select an angle.** The ray group is the invertible Gaussian residue group modulo $m$ divided by the four global units, since $\mathbb Z[i]$ is principal. Fixing the generator modulo 4 removes the unit ambiguity. Complex conjugation acts on the ray group; it preserves the $L$-function up to conjugating the character's argument on ideals of the same norm. Uniqueness makes the exceptional character invariant. It is therefore trivial on every $z/\bar z$. At each odd prime power dividing $m$, the norm of the quadratic residue algebra surjects onto rational units: use the split product or the finite-field norm at level one, then lift via the surjective trace at each digit. The fixed units are exactly the rational units. Counting image and kernel shows that $z\mapsto z/\bar z$ maps onto the norm-one kernel. Combine these preimages by CRT with $z=1$ at the 2-part. Thus two oriented residues with the same entire 2-part and the same odd rational norm give the same $\theta$ and the same main term. This cancellation is necessary; ignoring the exceptional term in an individual rational progression is not justified.

Condition first on the separate rational residues of $p,q$ and the full oriented 2-parts. At each odd prime power the angle is then uniform in its norm fiber up to the above common relative error. CRT gives the product law for any tuple, with one relative error per prime *window*, not one per auxiliary prime. Exactly one of $p,q$ is square modulo each eligible $\ell$. Divide that prime's Gaussian coordinates by a square root of its norm there. The result runs over the $L_\ell$ points of $x^2+y^2=1$: the kernel of norm on the split algebra has order $\ell-1$, on the field $\ell+1$. Projection to $x^2$ has fiber sizes $b_\ell$. Lifting a residue to a fixed norm modulo a higher power has equal-sized fibers by the same trace argument. The conditional law does not depend on which prime is selected. Sum the numerator and denominator over the refinements to obtain the formula claimed.

**Implication for candidate-specific tests.** For each $n,\ell,j$ allow membership of $j$ in a proposed list $A_\ell$ to be any function of $N\bmod m_{\ell,j}$ and these public indices, where $\operatorname{lcm}(4,\ell,m_{\ell,j})\le X^\delta$. There is no restriction on the product of the moduli used for *different* decisions. Condition on the residue for one decision at a time, and sum the one-coordinate estimate over $j$. Writing $E_\ell$ for eligibility gives

$$\Pr[E_\ell,\ k_\ell\in A_\ell]\le(1+O(\epsilon))\frac4{L_\ell}\,\mathbb E[\mathbf1_{E_\ell}|A_\ell|].$$

At $Q=n^6$, lists of size $\le Q/n^2$ therefore retain the packet on only $O(n^{-2})$ of **all** dyadic primes on average over these inputs. By Markov only an $O(n^{-2})$ fraction of the inputs can meet a fixed positive hit rate. For joint support take $M=\prod_{\ell\in S}\ell$: a small positive constant times $n/\log n$ auxiliary primes fits the bound for $d=6$. The order cannot be raised to $\omega(n/\log n)$ there: the number of allowed tuples is $\prod_{\ell\in S}(L_\ell/4+1)$ while there are only $2^n$ possible inputs. Compare [[quartic-slope-rational-residue-obstruction]], which fixes the auxiliary primes before sending $N$ to infinity.

A decision using other bits of $N$, an input-dependent modulus not covered by this conditioning, or a ranking using many candidates' scores jointly need not obey the bound. The result is about this input distribution and these local rules, not a lower bound for factoring.

[An explicit Gaussian quartic-symbol filter fails](../papers/sun-quartic-reciprocity.md) at $N=37\cdot409$, $\ell=11$, $j=2$. The [standalone check](../checks/quartic_reciprocity_filter.py) also verifies the fiber multiplicities at split and inert auxiliary primes; the frequency estimate above uses the prime ideal theorem, not this enumeration.