---
id: continuous-readouts-exact-quantum-codes
title: Exact quantum codes with a basis indistinguishable by arbitrary continuous readouts
kind: theorem
status: proved
quantifier: "all noise operator systems, all finite families of continuous real functions on the complex unit sphere, all requested code ranks"
assumes: []
depends_on: [all-ranks-quantum-turan]
superseded_by: null
tags: [coincidence-theorem, nonlinear-observables, quantum-information, equivariant-topology]
---

Let $S\subset M_n(\mathbb C)$ be a $d$-dimensional operator system, and $g:S^{2n-1}\to\mathbb R^b$ any continuous map. For $r=p^a\ge2$ a prime power, suppose
\[
             2n\ge (3d-1+b)(r-1)+1.
\]
There are orthonormal $v_1,\ldots,v_r$ whose complex span **exactly corrects** $S$ (i.e. $PSP=\mathbb CP$), and for which $g(v_1)=\cdots=g(v_r)$. The inputs to $g$ can be phase-sensitive unit vectors or the rays they represent. Equality of the additional readouts is a property of the chosen basis; it is not asserted on superpositions. The dimension cost is **additive in the numbers of noise observables and extra readouts**, not their product. For arbitrary $r$ it suffices to replace $r$ on the right by the least prime power at least $r$, which is $<2r$.

More generally one can require just the vanishing of the off-diagonal entries of $S$, taking an arbitrary map to $\mathbb R^m$ instead of the trace and nonlinear readouts together. The hypothesis then is $2n\ge(2d+m)(r-1)+1$. In particular this is a constrained coincidence theorem even for non-quadratic, non-additive, non-differentiable tests; there is no algebraic encoding assumption for the existence statement.

**Proof.** Take the space $F_r$ of ordered unit frames mutually orthogonal for every matrix in $S$. The fiber and Borel calculations of [[all-ranks-quantum-turan]] do not use the diagonal expectation map: for the regular slot action of $G=(\mathbb Z/p)^a$, the map $H^j(BG;\mathbb F_p)\to H^j(F_r/G;\mathbb F_p)$ is injective for $j\le 2(n-d(r-1))-1$. The mod-$p$ Euler class of the reduced regular representation $W$ has nonzero powers of every order on $BG$. Given $m$ continuous readouts, evaluate them on the frame slots and subtract the means. If $m>0$, this is a section of the $W^{\oplus m}$ bundle. Its Euler class is nonzero on the quotient when $m(r-1)\le2(n-d(r-1))-1$. Therefore the section has a zero. For $m=0$ choose an orthogonal frame greedily. Set the first $d-1$ readouts equal to the Hermitian diagonal expectations and append $g$, so the zero meets both requirements. For non-prime-power requested rank discard excess columns; a subspace of a code is a code.

**Why fixing a code first is less effective.** A code of dimension $h$ permits arbitrary orthogonal frames inside it. First obtaining such a code by [Zhang, Theorem 2.1](../papers/zhang-tough-error-models-v2.md), then imposing the nonlinear constraints by an ordinary orthogonal coincidence theorem on its sphere, with $h=O((b+1)r)$, costs $O(d(b+1)r)$ ambient dimensions. The proof above never fixes an intermediate code and costs $O((d+b)r)$ instead. The existence theorem in Zhang imposes only Hermitian expectations; a nonlinear $g$ has no traceless-compression matrix and no such variance identity. The special case of commuting $S$ is different: in a common eigenbasis take the vectors $v_j$ from disjoint faces of the probability simplex by taking coordinatewise square roots. Ordinary topological Tverberg applied to the combined readouts on that simplex then suffices. The argument above does not require commuting noise or a common eigenbasis.

**Order barrier.** When $b\le C d$, this $O_C(dr)$ bound has the right joint order uniformly in $d,r$. At $n=d(r-1)$, the $d$ orthogonal coordinate blocks of rank $r-1$ already admit no rank-$r$ exact code, even for constant $g$, by the block-rank argument. Even without requiring equal Hermitian diagonals, a generic Hermitian tuple has no qualifying $r$-frame if $2n<d(r-1)+2$ and the parameters admit a $d$-dimensional system. The real dimension of the manifold of ordered orthogonal complex lines is $2nr-r^2-r$. For each fixed frame, the vanishing off-diagonal conditions on each of $d-1$ arbitrary Hermitian matrices are $r(r-1)$ independent real linear conditions; choose the corresponding entries on the frame freely. The real semialgebraic incidence space therefore has dimension strictly smaller than the full tuple parameter space when the displayed strict inequality holds. These obstructions say nothing about necessity of the $br$ cost when $b/d$ tends to infinity.

For explicit polynomial readouts of fixed degree on the real and imaginary coordinates, the frame equations, norm constraint and equalities of readouts form a finite real polynomial system; one can compute exact real-algebraic representatives on rational input. There is no uniform bit-complexity claim for an arbitrary continuous function. No consequence for selecting the order in Shor's experiment has been shown.
