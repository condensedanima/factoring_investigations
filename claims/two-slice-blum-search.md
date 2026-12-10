---
id: two-slice-blum-search
title: Two feasible positive slices are the sharp threshold for finding a Blum padding witness under quadratic GRH
kind: theorem
status: proved
quantifier: "every distinct Blum semiprime N=pq and positive multiple of four h, with the width conditions stated separately"
assumes: []
depends_on: [fixed-ternary-blum-equivalence, class-first-gross-slot, constant-width-spinor-padding]
superseded_by: null
tags: [factoring, search, spinor-genus, large-coefficients]
---

Let $G=2x^2+2y^2+5z^2+2xz+2yz$, let $W=\lfloor N/\sqrt h\rfloor$, and ask for **one** solution of $G(x,y,z)+hw^2=N^2$, not a uniform sample. The input to each algorithm is only $N,h$. An unconditional expected polynomial-bit algorithm works for every $W\ge3$. With quadratic Dirichlet GRH the same algorithm works for every $W\ge2$. At $W=1$ the problem is already factoring-hard: there is a deterministic reduction for **every** Blum semiprime, even with $N/\sqrt h$ tending to two from below. This is a sharp search threshold under GRH, not an algorithm for factoring a general Blum semiprime.

**Hard side, unconditional.** Let $k$ be the largest even integer with $4(k^2+1)^2<3N^2$. Set $s=k^2+1$, $h=N^2-s^2$. Every prime dividing $s$ is $1\bmod4$, since $s$ is odd and $-1$ is a square modulo each. Thus $G=s^2$ is empty: by the primitive dyadic classification in [[fixed-ternary-blum-equivalence]], a point would require a divisor of $s$ congruent to $3\bmod4$. Since $N^2/4<h<N^2$, only $w=0,\pm1$ are geometrically possible, and both nonzero slices are empty. Every output factors $N$. Integer square roots compute $k$ in polynomial bit time. The even-integer spacing gives $s=(\sqrt3/2)N+O(\sqrt N)$, so $N/\sqrt h=2-O(N^{-1/2})$. More generally the same construction with any fixed smaller positive rational target ratio $s/N<\sqrt3/2$ gives hard examples in every open subinterval of $(1,2)$ for all large $N$.

**Constructive escape, conditional and unconditional cases distinguished.** First take gcds with $6,h$ and, when $N\mid h$, also $h/N$; use any proper divisor immediately. If a factor $p$ is found, one uniformly sampled four-square quaternion of norm $p$ suffices to give a scalar-multiple witness at $w=0$: its integral Hopf image has norm $p^2$, first entry odd and other two $2\bmod4$ (three of the four quaternion coordinates are odd). Invert the dyadic sublattice map and multiply by $N/p$. This is unconditional by [[uniform-integral-four-square-shell]]. Henceforth $p,q>3$. Write $a=\gcd(h,N)$, so $a=1$ or $N$, put $R=N^2/a$, $e=h/a$; $\gcd(e,R)=1$. For $i=1,2$ and also $3$ if feasible, put $m_i=N^2-i^2h=a r_i$. Every $m_i>0$ is $1\bmod4$; there is no zero endpoint since $4\mid h$ and $N$ is odd.

If $r_i,r_j$ are in the same rational squareclass for $i<j$, then $g=\gcd(r_i,r_j)$ divides $j^2-i^2$ ($j^2r_i-i^2r_j=(j^2-i^2)R$ and $r_i$ is prime to $R$). Here $r_i=gu^2,r_j=gv^2$ with $u,v$ obtained by integer square roots, and
\[
 (ju-iv)(ju+iv)=(j^2-i^2)R/g.
\]
Both factors are between $(j-i)\sqrt{R/g}$ and $(j+i)\sqrt{R/g}$, by concavity of $x\mapsto\sqrt{1-(e/R)x^2}$, or rationalizing the minus factor. If $a=N$, both are comparable to $\sqrt N$; for $N$ above an absolute constant they cannot be coprime to $N$ (they would divide $j^2-i^2$) or multiples of $N$, so a gcd splits. If $a=1$ and both original residuals are squares the same two gcds split $N$: both factors are comparable to $N$ and hence not coprime to it; if both were multiples of $N$ then $N\mid 2ju$, contrary to $0<u<N$ and $\gcd(N,2j)=1$. Bounded $N$ can instead be trial-divided. If $a=1$ and equal-class residuals are *nonsquares*, their common squarefree kernel divides $j^2-i^2\le8$, so their quadratic field is from a finite fixed list. Testing equal classes requires only gcd and two integer square roots, not a squarefree factorization.

For each remaining nonsquare $m_i$ use the ordinary three-square trial at **its own cap**, keep points in the dyadic lattice of $G$, and interleave one trial per available radius until any succeeds. By the theta identity in [[constant-width-spinor-padding]], one third of the ordinary points at each of these nonsquares belong to $G$. Under quadratic GRH the primitive class lower bound in [[unfactored-ternary-shell]] gives inverse-polylog success even if $m_i\ll N^2$. With two positive radii either a nonsquare exists or the two squares have already split $N$.

For the unconditional version take three radii. Two squares split as above, so otherwise at least two are nonsquares. Distinct squareclasses give distinct imaginary fields, hence at least one is not the single possible exceptional character at this input scale (see [[constant-width-spinor-padding]]). Equal nonsquare classes for $a=1$ give only fixed fields, whose primitive $L(1,\chi)$ are fixed positive numbers; multiplying by conductor Euler factors only costs a logarithm. For $a=N$ repeated classes already split. All raw trials have unconditional polynomial expected cost by [[class-first-gross-slot]], and at least one has inverse-polylog success. Neither the exceptional character nor the useful radius has to be identified. Local caps and giving up uniformity are both essential; the hard fibre can still have negligible *normalized* mass.

[Factor and point algorithms, including exact small-case controls](../checks/two_slice_blum.py). This theorem does not say that a witness generated on the easy side survives changing $h$: it can, and generally does, have $w\ne0$.
