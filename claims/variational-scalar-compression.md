---
id: variational-scalar-compression
title: A traceless-compression minimum guarantees a code within one dimension of the diagonal bound
kind: theorem
status: audited
quantifier: "all complex Hermitian operator systems of dimension d>=2 on C^n, and all ranks 2<=r<=n"
assumes: []
depends_on: []
superseded_by: null
tags: [operator-systems, quantum-information, variational-methods, error-correction]
---

**Prior theorem.** [Zhang, Theorem 2.1 and Remark 2.2, November 2026](../papers/zhang-tough-error-models-v2.md), gives the threshold and the stationarity/rotation argument below. His Theorems 4.1 and 5.1 already give quantitative descent at $n\ge dr-1$; the direct bound below is for the more restrictive $n>dr$. Retained for the exact variation identity, not as a priority claim.

If $n\ge dr-1$, every complex operator system $S\subset M_n$ of dimension $d\ge2$ has an exact rank-$r$ code: $PSP=\mathbb CP$. In fact the sum of squared traceless compressions has **no positive local minimum** on the Grassmannian in this range. If $n>dr$, a descent step can be calculated at *any* frame, with an explicit iteration bound for approximate compression. The same proof works with real symmetric matrices and real code vectors.

Consequently for $2\le d\le n$ the least possible largest code rank, over all such $S$ of dimension $d$, is between $\lfloor(n+1)/d\rfloor$ and $\lceil n/d\rceil$. These integers differ by at most one. The upper bound is attained as an example by dephasing between $d$ coordinate blocks as evenly sized as possible: any code has nonzero scalar compression of some block projection, hence rank no greater than the largest block. In particular the **one-use minimax** is exactly $n/d$ whenever $d\mid n$, and exactly $(n+1)/d$ when $d\mid n+1$. This does not prove Weaver's exact answer for every remainder. The earlier group-action proof [[all-ranks-quantum-turan]] and the sharp two-line proof [[rank-two-quantum-turan]] are independent arguments. The variational bound in Weaver's notation is $T^\downarrow(n,k)\ge\lceil(n+2)/(k+1)\rceil$ for $1\le k<n$.

**Residual and first variation.** Choose a Hermitian basis $I,A_1,\ldots,A_{d-1}$ of $S$. For an isometry $J:\mathbb C^r\to\mathbb C^n$, write $P=JJ^*$ and set
\[
 C_i=J^*A_iJ,\quad \mu_i=r^{-1}\operatorname{tr}C_i,\quad B_i=C_i-\mu_i I,\quad E(J)=\sum_i\operatorname{tr}(B_i^2).
\]
This is a nonnegative smooth function of the plane. Zero means a code. At a local minimum its differential on a horizontal tangent $X$ with $J^*X=0$ is $4\Re\operatorname{tr}(X^*\sum_i A_iJ B_i)=0$. In particular
\[
 (I-P)\sum_i A_iJ B_i=0.
\]
The block-column matrix with block rows $B_i$ therefore maps into the kernel of the block-row matrix $[(I-P)A_1J\ \cdots\ (I-P)A_{d-1}J]$. If $E>0$, one $B_i$ is a nonzero traceless Hermitian matrix and has rank at least two. The kernel has dimension at least two, and $S\operatorname{im}J$ has dimension at most $r+(d-1)r-2=dr-2$. For $n\ge dr-1$ there is a unit vector $w\perp S\operatorname{im}J$. If $n>dr$ such a vector exists even away from a critical point.

**A decrease.** Fix this $w$, put $a_i=w^*A_iw$, and for each $j$ separately replace just $u_j=Je_j$ by $\sqrt{1-t}\,u_j+\sqrt t\,w$, $0\le t\le1$. Call the resulting isometry $J_j(t)$. Since $w$ is orthogonal to $u_h$ *and* $A_i u_h$ for all $h,i$, the $j$th diagonal of $C_i$ becomes $(1-t)C_{i,jj}+ta_i$ and its off-diagonal row and column acquire a factor of $\sqrt{1-t}$. Expanding $\operatorname{tr}(C_i^2)-(\operatorname{tr}C_i)^2/r$ gives the exact identity
\[
 \frac1r\sum_{j=1}^r E(J_j(t))=(1-2t/r)E(J)
    +\frac{1-1/r}{r}\,t^2\sum_{i,j}(a_i-C_{i,jj})^2.
\]
In the linear diagonal term the $a_i$ disappear because $\sum_j(C_{i,jj}-\mu_i)=0$. Thus when $E>0$ at least one perturbation decreases $E$ for every sufficiently small positive $t$, contradicting local minimality. Compactness supplies a minimizer; it has $E=0$.

**Quantitative construction above $dr$.** Normalize $\|A_i\|_{\mathrm{op}}\le1$, and set $s=d-1$. Then $E\le rs$ and the quadratic coefficient in the last formula is at most $4s$. Compute $w$ by linear algebra, set $t=E/(4rs)$, evaluate the $r$ candidate frames, and keep the least residual. At any nonzero step $E_{\rm next}\le E-E^2/(4r^2s)$. Either the next energy is zero, or $1/E$ increases by at least $1/(4r^2s)$. In at most $\lceil4r^2s/\epsilon^2\rceil$ steps the frame has $\|J^*A_iJ-\mu_iI\|_F\le\epsilon$ for all $i$. This counts **real-arithmetic steps** (linear solves and square roots on explicit input); it is not a bit bound polynomial in $\log(1/\epsilon)$, a bound on decoding fidelity, or an exact polynomial-time algorithm.

**Separate exact algorithm.** For rational input, apply the quadratic sampling procedure of [[all-ranks-quantum-turan]] after restricting to a coordinate space of size $dr-1$ when $n\ge dr-1$. The existence and descent statements above do not use that procedure.

[Exact first/second-variation and threshold controls](../checks/variational_scalar_compression.py). No modular input or factor-dependent observable appears in this theorem.
