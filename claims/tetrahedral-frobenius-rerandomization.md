---
id: tetrahedral-frobenius-rerandomization
title: One scalar can be rerandomized exactly within both hidden tetrahedral Frobenius classes
kind: theorem
status: proved
quantifier: "every N=pq for distinct primes greater than 29 and every t with t^2+3t+9 a unit modulo N"
assumes: []
depends_on: [cubic-square-class-quartic-compression, shanks-cubic-probe-rerandomization, fixed-conic-image-inversion-factors]
superseded_by: null
tags: [nonabelian-Frobenius, random-self-reduction, cubic-tori, quartics, modular-conics]
---

Given just $(N,t)$ there is an expected-polynomial-time sampler of $t'$ **uniform among all regular residues with the same tetrahedral Frobenius conjugacy class as $t$ at $p$, and the same one as $t$ at $q$**. The sampler neither knows those primes or classes nor calls an oracle or a modular conic solver. At a prime the four labels are: the quartic splits completely; it has type $(2,2)$; or it has type $(1,3)$ with either one of the two oriented Shanks translations. In particular this sampler preserves the hidden distinction between four roots and no roots, which rerandomizing only the cubic Frobenius would forget. It does not tell the caller which class was preserved.

**Public algorithm.** Take $A=R[X]/(X^3-tX^2-(t+3)X-1)$, $\sigma X=-1/(1+X)$, and set

$$b=1+X+X\sigma X=(1+X+X^2)/(1+X).$$

This is a unit: $X=-1$ is not a Shanks root, and a root of $1+X+X^2$ would be a fixed point of the deck transformation, excluded by the regularity assumption. One has $b=X\sigma b$ by the norm-one identity, and $\operatorname{Tr} b=0$ because $1+\sigma X+X\sigma X=0$. The twisted smooth conic $\operatorname{Tr}(bw^2)=0$ therefore **comes with the point $w=1$**. Sample a uniform projective direction through this point; take the second intersection (the tangent returns the starting point). This needs only addition, multiplication and unit tests. For a unit $w$ return $t'=\operatorname{Tr}(X(w/\sigma w)^2)$ if regular, otherwise resample. Use the uniform pencil and bounded rejection from [[cubic-square-class-quartic-compression]]. This is a scalar-to-scalar operation; the old input and all auxiliary coordinates can be discarded.

**Why the output is exactly uniform.** At a residue field write $U=A_r^\times/\mathbb F_r^\times$. The map $[d]\mapsto d/\sigma d$ identifies $U$ with $T_r$. Every admissible projective trace-zero unit $[b']$ in the class $[b]U^2$ has exactly $|U[2]|$ preimages under $[w]\mapsto[bw^2]$, all on the conic. Equivalently its ratio $x'=b'/\sigma b'$ must be in the square coset of $X$. A scalar $t'$ of the same cubic translation has three candidate ratios in $A_r$ by [[shanks-cubic-probe-rerandomization]]; they are cyclic translates. In the split case the deck fixes the trivial class in $T_r/T_r^2$ and cycles the other three. In the inert case the quotient is trivial. Thus the numbers of accepted local projective points over each scalar in the respective strata are

| Local class of the input | Points over each matching scalar | Points over a nonmatching scalar |
|---|---:|---:|
| Identity (four roots) | 12 | 0 |
| Double transposition (no roots) | 4 | 0 |
| Either specified 3-cycle class (one root) | 3 | 0 |

Specifically the counts are $3\cdot4$, $1\cdot4$, and $3\cdot1$. Conditioning is local, so CRT gives the exact sampler claim. Iterating once suffices; this is not a mixing-time estimate. An estimator of any function on these scalar inputs may consequently be averaged **within the two correct local classes** at a fixed modulus, not just over moduli or the aggregate cubic symbol.

**Why tetrahedral.** On the covering conic $a^2+b^2+c^2=0$, use $t=(a/b)^2+(b/c)^2+(c/a)^2$. Projective sign changes of $(a,b,c)$ form $V_4$ and cyclic coordinate permutations act on them by a 3-cycle. They are twelve distinct automorphisms preserving $t$. Away from the excluded points the degree is twelve: three orderings and four choices of radicals, as in [[fixed-conic-image-inversion-factors]]. Thus in characteristic $>3$ the geometric Galois group of this cover is $V_4\rtimes C_3=A_4$, constant and already defined over the ground field. Its action on the four quartic roots is the tetrahedral permutation action; the two order-three classes are distinguished by the $C_3$ quotient. The numbers in the table are their centralizer orders. The geometric principle of sampling Frobenius types via a twisted cover is classical (compare [Dèbes–Legrand, *Twisted covers and specializations*](https://arxiv.org/abs/1106.6154)); the formulas here give the implementation over an unfactored modulus and its exact fiber sizes. [Exhaustive local-class and projective-pencil controls](../checks/cubic_quartic_compression.py).