---
id: all-ranks-quantum-turan
title: The lower quantum Turán number has order n/k uniformly in the code dimension
kind: theorem
status: audited
quantifier: "all integers 1 <= k < n and all complex operator systems in M_n"
assumes: []
depends_on: []
superseded_by: null
tags: [quantum-information, operator-systems, equivariant-topology, compression]
---

Write $T^\downarrow(n,k)$ for the smallest complex dimension of an operator system in $M_n(\mathbb C)$ with no rank-$(k+1)$ scalar compression. Then
\[
 \left\lceil\frac{n/k+1}{3}\right\rceil\le T^\downarrow(n,k)\le\left\lceil\frac nk\right\rceil.
\]
If $k+1$ is a prime power, the lower bound improves to $\lceil(2n/k+1)/3\rceil$. Thus the conjectured order $n/k$ holds with **absolute constants simultaneously in both parameters**. The upper bound is [Weaver, Theorem 2.11](../papers/weaver-lower-quantum-turan.md). His general lower bound is of order $\sqrt{n/k}$; [Allen–Kornell, Theorems 2.4 and 2.7](../papers/allen-kornell-quantum-ramsey.md) obtain sharp values in a restricted range and other bounds effective for small operator dimension. The exact equality $T^\downarrow(n,k)=\lceil n/k\rceil$ is not claimed in general. The separate two-line argument [[rank-two-quantum-turan]] does give equality for $k=1$.

**Priority correction.** [Zhang, November 2026, Theorem 2.1](../papers/zhang-tough-error-models-v2.md) already proved $n\ge dr-1$ for arbitrary $d,r$ by a different method. Thus the all-ranks order of growth is not new. The frame-space proof below is independent and, unlike a variance calculation, also applies to arbitrary continuous tests on the frame vectors.

**Prime-power packing theorem.** Let $r=p^a\ge2$, with $p$ prime. Every complex operator system $\mathcal V$ of dimension $d$ in $M_n$ admits a rank-$r$ projection $P$ with $P\mathcal V P=\mathbb CP$ when
\[
                n>d(r-1)+(d-1)(r-1)/2.                 \tag{1}
\]
The threshold is linear both in code rank and in the dimension of the noise space. Use $I,A_1,\ldots,A_{d-1}$ as a Hermitian basis. The case $d=1$ just asks for $r$ orthonormal vectors, so assume $d\ge2$.

**Orthogonal frames with variable fiber dimension.** For $1\le j\le r$ let $F_j$ consist of ordered unit vectors $v_1,\ldots,v_j$ such that $v_s^*A v_t=0$ for all $s\ne t$ and $A\in\mathcal V$. These are compact semialgebraic spaces. Forgetting the last vector is a proper surjection: its fiber over a frame is the unit sphere in $(\sum_{s<j}\mathcal Vv_s)^\perp$, of complex dimension at least $n-d(j-1)$ before taking the sphere. The sphere has real dimension at least $s_0=2(n-d(r-1))-1$. Its dimension can jump, so this is **not** an appeal to a sphere-bundle exact sequence.

Over $\mathbb F_p$, $F_r$ is connected and $\widetilde H^i(F_r;\mathbb F_p)=0$ for $i<s_0$. Indeed $F_1=S^{2n-1}$ has this property. At each projection the fibers are spheres with vanishing reduced homology below $s_0$. [Begle, §3, Theorem 2](../papers/begle-vietoris-bicompact.md) gives an isomorphism on field homology in each such degree, and dualizing gives the cohomology statement: Vietoris and ordinary homology agree on these compact triangulable spaces. Equivalently, by proper base change the stalks of $R^q\pi_*\mathbb F_p$ are the cohomology of the fibers; $R^0$ is constant and $R^q=0$ for $0<q<s_0$. Leray gives the same isomorphisms. Induct on $j$.

**Equating all $r$ diagonal entries.** Identify the slots with $G=(\mathbb Z/p)^a$ and let $G$ translate them. Its action on $F_r$ is free since orthogonal unit vectors cannot coincide. Put $L=(r-1)(d-1)$. By (1), $s_0\ge L$. The edge map
\[
 H^L(BG;\mathbb F_p)\longrightarrow H^L(F_r/G;\mathbb F_p)
\]
is injective: use the Borel fibration with fiber $F_r$. On the cohomology spectral sequence the only possible sources of differentials into bidegree $(L,0)$ on pages $2$ through $L$ have fiber degrees between one and $L-1$. All vanish; higher pages have negative base degree for such sources. Nothing leaves that bidegree. The Borel construction computes quotient cohomology because the action is free.

Let $W=\mathbb R^G\ominus\mathbf 1$. The degree-$L$ mod-$p$ Euler class of $W^{\oplus(d-1)}$ over $BG$ is nonzero. For $p=2$ the reduced regular representation splits into the nontrivial real characters; its top Stiefel–Whitney class is the product of their nonzero linear forms in the polynomial ring $H^*(BG;\mathbb F_2)$. For odd $p$ the nontrivial complex characters come in conjugate pairs. Each pair gives an oriented real plane with mod-$p$ Euler class a nonzero degree-two linear form in the polynomial part of $H^*(BG;\mathbb F_p)=\Lambda(e_1,\ldots,e_a)\otimes\mathbb F_p[\beta e_1,\ldots,\beta e_a]$. Their product and its $(d-1)$st power are nonzero. These are characteristic classes of the actual slot representation, not just dimension counts.

For each $A_i$ take the vector $(v_j^*A_iv_j)_j$ and subtract its mean. Combining these $d-1$ vectors gives a $G$-equivariant map $F_r\to W^{\oplus(d-1)}$. If no point went to zero, the induced section of the associated bundle over $F_r/G$ would be nowhere zero. Its Euler class would vanish, contrary to the injection just proved. At a zero all the compressed diagonals are constant and all off-diagonals already vanish. The columns are orthonormal because $I\in\mathcal V$. Their complex span is the code. No genericity or perturbation assumption enters this proof.

**Arbitrary ranks and the obstruction.** To produce a code of rank $k+1$, use the least power of two $r\ge k+1$ and restrict a resulting code to a subspace. Since $r-1\le2k$, $n>(3d-1)k$ suffices. In fact one can use the least prime power at least $k+1$ in (1). For $k+1$ itself a prime power use it without rounding. Contraposition gives the displayed integer bounds. For completeness, decompose $\mathbb C^n$ into $\lceil n/k\rceil$ coordinate blocks of ranks at most $k$ and take the span of their orthogonal projections. Each projection compresses to a positive operator of rank at most $k$; on a rank-$(k+1)$ code it would have to be zero. Their sum is the identity. This proves the advertised upper bound in the same normalization.

**Obtaining a code.** For rational Hermitian input satisfying a sufficient threshold, restrict to any coordinate subspace of the first admissible size $m=\lfloor (3d-1)(r-1)/2\rfloor+1$ in (1); the compressed operator dimension can only decrease. With $J$ an $m\times r$ complex matrix of unknowns, impose $J^*J=I$ and the vanishing of all off-diagonal entries and diagonal differences of $J^*A_iJ$. There are $O(dr^2)$ real quadratic equations in $2mr=O(dr^2)$ real variables. Clear denominators, sum their squares, then apply [Grigoriev–Pasechnik, Theorem 1.2](../papers/grigoriev-pasechnik-quadratic-sampling.md) to that quadratic map and the degree-two outer sum of squares. It returns an exact real algebraic frame in $\exp(O(dr^2\log(2dr)))\,B^{O(1)}$ bit operations, where $B$ is the original explicit input length. Indeed both the number of coefficient operations and their bit lengths grow by at most $(2mr)^{O(dr^2)}$ times a polynomial in $B$. Pad with zero rows in the original space. For arbitrary requested rank use the larger prime-power construction then drop columns. This is not a polynomial bound for unbounded $d,r$, and not a factoring algorithm. The proof and the algorithm need no quantum oracle.

[Reproducible boundary, representation and variable-fiber controls](../checks/all_ranks_quantum_turan.py). The finite cases test the inputs to the topological argument, not the universal conclusion.
