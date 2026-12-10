# Common scalar compression by minimizing the traceless energy

Prior-art correction: the $dr-1$ bound below also appears in [*Tough error models*](https://yuxuanzhang1995.github.io/agentic-research/tough-error-models/), as identified by the parent; do not present it as new. [The boundary obstruction](2026-12-06-turan-hessian-obstruction.md) describes a separate result.

Let $A_1,\ldots,A_{d-1}$ be Hermitian on $\mathbb C^n$, with $d\ge2$ and $2\le r\le n$. If $n\ge dr-1$, these matrices have a common rank-$r$ scalar compression. No independence, general-position, or prime-power assumption is necessary. The conjectured threshold is $d(r-1)+1$, so the excess is only $d-2$, independent of $r$.

Choose an isometry $J:\mathbb C^r\to\mathbb C^n$ minimizing
\[
 f(J)=\sum_i\operatorname{tr}(D_i^2),\qquad B_i=J^*A_iJ,\quad D_i=B_i-\tfrac1r\operatorname{tr}(B_i)I_r.
\]
The Stiefel manifold is compact. Write $E=\operatorname{ran}(J)$, $Q=I-JJ^*$, and $C_i=QA_iJ$. For any $K:\mathbb C^r\to E^\perp$, the curve $(J+tK)(I+t^2K^*K)^{-1/2}$ has derivative $K$ at zero. The first variation is $4\operatorname{Re}\operatorname{tr}(K^*\sum_i C_iD_i)$. Hence $\sum_i C_iD_i=0$. Set $s=\operatorname{rank}(u\mapsto(D_i u)_i)$. If $f>0$, some $D_i$ is a nonzero traceless Hermitian matrix, so $s\ge2$. The stacked map $u\mapsto(D_i u)_i$ then gives $s$ independent complex kernel vectors of $[C_1\ \cdots\ C_{d-1}]$. In particular
\[
 \dim\big(E+\textstyle\sum_i A_i E\big)\le r+(d-1)r-s=dr-s.
\]

If $n>dr-s$, take a unit $w$ orthogonal to this whole span. Fix an orthonormal basis $e_1,\ldots,e_r$ and let $p_j=e_je_j^*$. Rotate $Je_j$ toward $w$ by $t$, keeping the other columns fixed; call the isometry $J_j(t)$. For $q_i=w^*A_iw$ and $M_j(t)=I+(\cos t-1)p_j$, the compressed matrix is exactly
\[
 B_{i,j}(t)=M_j(t)B_iM_j(t)+\sin^2(t)q_i p_j.
\]
Its $t^2$ coefficient is $q_ip_j-(p_jB_i+B_i p_j)/2$. Each $f(J_j(t))-f(J)$ has a nonnegative $t^2$ coefficient by minimality. Their sum has coefficient
\[
 2\sum_i\operatorname{tr}\big[D_i(q_iI-B_i)\big]=-2f(J).
\]
This contradiction proves the bound. The same $w$ for all $j$ is essential; one cannot simply choose $r$ separate vectors perpendicular to the other $r-1$ columns. For algebraic input the compact polynomial optimization is an exact construction by real quantifier elimination on the real and imaginary entries of $J$; no efficiency claim is needed.

**Exact Turán strips.** For $k=r-1$, if $dk+d-1\le n\le(d+1)k$, then $T^\downarrow(n,k)=d+1$. The lower bound follows by applying the theorem to systems of dimension at most $d$; Weaver's decomposition into $\lceil n/k\rceil$ orthogonal positive projections of rank at most $k$ gives the upper bound. This interval is nonempty whenever $k\ge d-1$, for arbitrarily large $d$. Only the first $d-2$ dimensions after $dk$ are lost in these strips. For $d=1$ scalar matrices compress on every subspace; the stated bound also gives the sharp $d=2$ threshold. Allen–Kornell already give the sharp system-dimension-three bound and the corresponding range of Turán values. Weaver's general sufficient ambient dimension grows as $d(d-1)(r-1)$, while the variational bound is $dr-1$.

The argument concerns genuine complex rank-$r$ orthogonal projections: $D_i$ are traceless Hermitian matrices, with $r-1$ real diagonal and $r(r-1)$ real off-diagonal components, all retained by the energy. If only real symmetric measurements and frames are used, the same real variation/rank argument yields a real orthogonal projection with the same bound. Vanishing of a projection of the expectation vectors to $\mathbb R^a$ alone imposes only the selected $a$ scalar-compression constraints (when applied to full compressed matrices) or diagonal equalities alone (when applied just to line expectations).

## A stronger corank test

The same minimum proves the slightly stronger bound
\[
                 n> dr-\lceil\sqrt d\rceil.
\]
At a positive minimum $C=[C_1\ \cdots\ C_m]$, $m=d-1$, must surject onto $E^\perp$ by the common-$w$ argument. Thus $g=\dim_{\mathbb C}L=dr-n$ for $L=\ker C$. Identify the frame's coordinate space with $\mathbb C^r$. Write $S=(\bigcap_i\ker D_i)^\perp$, $s=\dim S$, and let $\iota:S\hookrightarrow\mathbb C^r$ denote inclusion. Hermiticity and vanishing on $S^\perp$ give $D_i=\iota D_{i,S}\iota^*$, with $D_{i,S}$ traceless. The $s$-dimensional space $L_0=\{(D_i u)_i:u\in S\}$ lies in $L$; here $S$ is identified with its image.

Suppose $d>g^2$. There is a nonzero $a\in\mathbb R^m$ such that $(a_i\iota u)_i\in L^\perp$ for every $u\in S$. Against $L_0$, the sole matrix constraint is $\sum_i a_iD_{i,S}=0$, at most $s^2-1$ real equations. Extend a complex basis of $L_0$ to a basis of $L$. Against each added vector $\ell=(\ell_i)_i$ we need $\sum_i a_i\iota^*\ell_i=0$, at most $2s$ real equations. Altogether there are at most $s^2-1+2s(g-s)=g^2-(g-s)^2-1<m$ equations. Since $L^\perp=\operatorname{ran}C^*$, take $T:S\to E^\perp$ solving $C_i^*T=a_i\iota$; $T\ne0$.

For each Hermitian $H$ on $S$ let $K_H=\mathrm i T H\iota^*$. Along the normalized curve in the first-variation argument the linear term in $J(t)^*A_iJ(t)$ is zero, because $C_i^*K_H=\mathrm i a_i\iota H\iota^*$ is skew-Hermitian. Its quadratic coefficient is $K_H^*A_iK_H-(K_H^*K_H B_i+B_iK_H^*K_H)/2$. Sum the corresponding coefficients of $f$ over an orthonormal real Hilbert–Schmidt basis of Hermitian $H$ on $S$. The identity $\sum_H HMH=\operatorname{tr}(M)I_S$ follows using diagonal matrix units and the normalized real and imaginary Hermitian combinations for each off-diagonal pair. Therefore the $K_H^*A_iK_H$ terms vanish against $D_i$, while $\sum_H K_H^*K_H=\operatorname{tr}(T^*T)\iota\iota^*$. The sum of the quadratic coefficients equals $-2\operatorname{tr}(T^*T)f<0$, impossible at a minimum. It follows that positive error requires $g^2\ge d$. This refinement uses complex frames: the factors $\mathrm i H$ are skew-Hermitian test directions, even for real symmetric measurements.

For instance, the simple bound above gives $dr-1$; the stronger test gives $dr-2$ when $5\le d\le9$. Neither test proves the conjectured endpoint in general: at $n=d(r-1)+1$ the corank $g=d-1$ can already support the relations used in the argument.

## Direct approximate construction for \(n>dr\)

In this range the common normal $w$ exists for *every* frame, so one need not solve a global optimization problem. Put $M=4(r-1)\sum_i\|A_i\|_{\rm op}^2$, and return any frame if $M=0$. At a current frame with positive energy set $x=f/M\le1$; indeed $f\le r\sum_i\|A_i\|_{\rm op}^2$. Solve linear equations for a unit $w\perp E+\sum_i A_iE$. For each $j$ try the replacement $Je_j\mapsto\sqrt{1-x}\,Je_j+\sqrt{x}\,w$, leaving the other columns fixed. Keep the replacement with lowest energy.

Write $b_{ij}=(B_i)_{jj}$. In the $j$th replacement the off-diagonal entries incident to $j$ acquire the factor $\sqrt{1-x}$ and $b_{ij}$ increases by $x(q_i-b_{ij})$. Subtracting the new mean and summing the exact energy changes over all $r$ possible replacements gives
\[
 \sum_j(f_j-f)=-2xf+x^2(1-1/r)\sum_{i,j}(q_i-b_{ij})^2\le -2xf+x^2M .
\]
Thus the selected replacement satisfies $f_{\rm next}\le f-f^2/(rM)$. Either the algorithm hits an exact code or $1/f$ increases by at least $1/(rM)$ each step. In particular, $O(rM/\varepsilon^2)$ rotations suffice for $\sum_i\|J^*A_iJ-\operatorname{tr}(J^*A_iJ)I/r\|_F^2\le\varepsilon^2$. Any subsequential frame limit is an exact code. A known upper bound on the operator norms (for example the Frobenius norms) suffices to choose $M$. For the stronger dimension theorem, the proof only needs second-order stationarity; every second-order stationary frame is an exact code in that range.

## What the direct permutation test misses

For regular permutations of the $r$ columns of an orthonormal frame, the all-ones matrix minus the identity is a nonzero fixed element of $\operatorname{Herm}_0(r)$ for every $r>1$. Hence the sphere of the *full* centered compression representation has a constant equivariant map from the Stiefel manifold. An Euler-class obstruction for that action cannot force the simultaneous vanishing of the real diagonal differences and the complex off-diagonals. The reduced regular representation works for the real diagonal data *after* imposing all complex off-diagonal equations, as in the frame-fiber construction; applying a real projection only to expectation values never imposes those equations. More generally, the adjoint bundle $\operatorname{Herm}_0(\gamma_r)$ on the complex Grassmannian has zero ordinary Euler class: after pulling back to its splitting flag bundle, the $r$ line summands give a nonvanishing diagonal traceless section, and the splitting principle makes pullback injective. This observation does not exclude secondary obstructions or arguments on constrained frame loci. Putting lower-rank codes in orthogonal summands without matching their compression scalars likewise does not add their ranks: a single Hermitian observable acting by different scalars on the two summands suffices to disprove that inference.
