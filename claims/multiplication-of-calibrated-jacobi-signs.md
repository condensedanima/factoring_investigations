---
id: multiplication-of-calibrated-jacobi-signs
title: Calibrated signs at two square centers compose without either root
kind: theorem
status: proved
quantifier: "every product of two distinct odd primes, every unit b, and all unit center arguments, including nonsquares in the cocycle"
assumes: []
depends_on: [jacobi-calibrated-square-fiber-interference]
superseded_by: null
tags: [conics, Jacobi-symbol, cocycle, quantum-algorithms]
---

Write $J=(\cdot/N)$. At each unit $a$ fix a section $F_a(X)=U_a+V_aX$ of norm $b$ in $R[X]/(X^2-a)$, $R=\mathbb Z/N$, with $F_1(1)=1$, $F_1(-1)=b$. These are computable conics. For $x^2=a$, put $s_a(x)=J(F_a(x))$ as in [[jacobi-calibrated-square-fiber-interference]]. There is a computable normalized symmetric sign cocycle $C_b(a,c)$ on **all** units which satisfies

$$s_{ac}(xy)=C_b(a,c)s_a(x)s_c(y)\quad(x^2=a,\ y^2=c).$$

The inputs to $C_b$ are the three conics, not $x,y$. In the rank-four algebra $X^2=a,Y^2=c$ put $A=F_a(X),B=F_c(Y),H=F_{ac}(XY),P=ABH$. For the flips $i,j$ of $X,Y$ use $d_1=1,d_i=b/(AH),d_j=b/(BH),d_{ij}=b/(AB)$. Direct multiplication gives $g(P)/P=d_g^2$ and $d_{gh}=d_g g(d_h)$. Thus $Z=\sum_g d_g^{-1}g(t)$ satisfies $g(Z)=d_gZ$. A unit $Z$ exists among the four monomial traces and their six pairwise sums: modulo either prime each such trace is either zero on every geometric coordinate or nonzero everywhere, since the flips are transitive. The traces of the four monomials divided by their respective monomials sum to $4$ by orthogonality. If no single monomial works at both primes, add one supported at each. Then $r=P/Z^2$ is a base unit, well defined up to a base square, and $C_b=J(r)$. Evaluation proves the formula. Choosing different conics without carrying their section changes is not the stated operation.

For normalization set $Y=1,c=1$; for $c=a$ set $Y=X$. In the latter case the simultaneous flip transforms $Z(X,X)$ exactly as $F_a(X)$, so $C_b(a,a)=J(F_{a^2}(a))$ even for nonsquare $a$. For associativity use three formal radicals $X,Y,W$ of squares $a,c,d$. The explicit product

$$\frac{Z_{a,c}(X,Y)Z_{ac,d}(XY,W)F_{cd}(YW)}{Z_{c,d}(Y,W)Z_{a,cd}(X,YW)F_{ac}(XY)}$$

is fixed by all three flips by their displayed transformation rules. Its square is $r(c,d)r(a,cd)/(r(a,c)r(ac,d))$. The Jacobi symbol kills this scalar square. Symmetry is the exchange $X,Y$. This gives a group law $(a,u)(c,v)=(ac,uvC_b(a,c))$. If $J(b)=-1$, $b$ nonsquare at $r$ and square at $s$, its group is abstractly $C_{2(r-1)}\times C_{s-1}$: raising a lift of a local primitive generator to its full local order gives the local sign $(b/r)$ or $(b/s)$, by the diagonal formula and the normalized $F_1$. The central sign lies above scalar $1$, so this description does not itself split $N$.

For several $J(b_j)=1$ take all tags in parallel. Let $h_j=(1-(b_j/p))/2$, and $B$ be the tags above the identity. The intersection $E^2\cap B=\{0,h\}$ follows by squaring in the group: $x^2=1$ leaves only the four CRT roots, and the two mixed ones have tag $h$. A nonzero tag obtained by multiplying square samples with *retained* roots supplies a mixed root by multiplying those roots with the same exponents. The composition removes the changing signs between centers, but supplies no fast classical relation selector. [Full derivation, alternative torus presentation and the quantum decoder](../log/2026-12-07-shared-sign-decoder.md); [all-sign and fourfold fixtures](../checks/shared_sign_decoder_dec07.py).
