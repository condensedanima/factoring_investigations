# The two-line fiber bound and the obstruction on ordered flags

Let $\mathcal V\subset M_n(\mathbb C)$ be a complex operator system of dimension $d$. Write $M=\mathbb{CP}^{n-1}$ and let $X_j\subset M^j$ consist of ordered lines $L_1,\ldots,L_j$ satisfying $L_i\perp\mathcal V L_k$ for $i\ne k$. The following argument allows arbitrary continuous tests on these lines, rather than just quadratic expectations.

For $r=p^a\ge2$, $h:M\to\mathbb R^m$ continuous, and
\[
 m(r-1)\le 2n-2d(r-2)-d-2,
\]
there are $(L_1,\ldots,L_r)\in X_r$ with $h(L_1)=\cdots=h(L_r)$. Taking the $d-1$ Hermitian expectations gives an anticlique whenever
\[
 2n\ge (3d-1)(r-1)-d+2.
\]
In particular every $d$-dimensional system has a rank-three anticlique for $n\ge\lceil5d/2\rceil$. This improves $3d-1$ for that rank when $d\ge4$, but gives $n\ge10$, not the conjectured $9$, at $d=4$. The [variational construction](2026-12-06-variational-quantum-turan.md) is stronger for quadratic tests and $r\ge4$; it does not cover arbitrary continuous $h$.

## Relative cohomology of the fibers

Project $X_j$ to $X_{j-2}$ by forgetting the last two lines. Above $b=(L_1,\ldots,L_{j-2})$, each remaining line lies in $K=(\sum_{i\le j-2}\mathcal V L_i)^\perp$, of complex dimension $k\ge n-d(j-2)$. The fiber $Z$ in $\mathbb P(K)^2$ imposes one further condition, $L_j\perp\mathcal V L_{j-1}$. Conjugate the second projective coordinate. Then $Z$ is the intersection of $d$ Segre hyperplanes (some equations may be redundant); use a Hermitian basis including $I$. It follows that
\[
 H^q(M^2,Z;\mathbb F_p)=0\qquad(q\le 2k-d-2).
\]
Indeed, the complement in $\mathbb P(K)^2$ is a union of at most $d$ affine opens. Every nonempty finite intersection is the complement of the zero divisor of a product of Segre sections, hence is smooth affine of complex dimension $2k-2$. By [Voisin, Theorems 1.22–1.23 and (1.9)](../papers/voisin-lefschetz-excerpt.pdf), affine CW dimension, the homological Mayer–Vietoris spectral sequence, and duality give the bound: the complement has no homology above $(2k-2)+(d-1)$. The pair $(M^2,\mathbb P(K)^2)$ has zero cohomology through $2k-1$ by the projective-space calculation. No smoothness of $Z$ is needed.

The maps to $X_{j-2}$ are proper maps of compact semialgebraic spaces. By proper base change, the degree-$q$ stalk of the derived relative direct image of $(X_{j-2}\times M^2,X_j)$ over $b$ is $H^q(M^2,Z;\mathbb F_p)$. This is the map-of-pairs form: apply base change to each member and take the shifted cone. Leray thus gives zero relative cohomology for this pair through $t_j=2n-2d(j-2)-d-2$. Starting with $X_0$ a point and $X_1=M$, Künneth and the exact sequence of the triple $X_j\subset X_{j-2}\times M^2\subset M^j$ give $H^q(M^j,X_j)=0$ through $t_j$ (when $t_j\ge0$).

For $G=(\mathbb Z/p)^a$ permuting coordinates regularly, the relative Borel spectral sequence gives injectivity $H_G^q(M^r)\to H_G^q(X_r)$ through $t_r$. The diagonal fixed point of $M^r$ splits off $H^*(BG;\mathbb F_p)$. Write $W$ for the reduced real regular representation. For $p=2$, its top Stiefel–Whitney class is the product of all nonzero linear forms in the degree-one polynomial generators. For odd $p$, its Euler class modulo $p$ is the product of the nonzero character forms in degree-two polynomial generators, one from each pair $\{\chi,-\chi\}$, since each such pair gives an oriented real two-plane. Both products and all their powers are nonzero. Thus $e(W)^m$ survives on $X_r$ in the stated range. The equivariant section given by the $h(L_i)$ minus their mean must vanish. Hermiticity and $I\in\mathcal V$ supply both off-diagonal zeros and ordinary orthogonality.

## A nonzero relative group in the sharp range

At $n=d(r-1)+1$, the pair-fiber bound stops at $t_r=d$. For $d=4$ this limit is genuine on one fiber for **every** $r\ge3$. Take $r-2$ mutually orthogonal four-dimensional blocks with bases $e_{i,0},\ldots,e_{i,3}$, and a five-dimensional residual block $K$. On each four-dimensional block let $A_j$ exchange $e_{i,0}$ and $e_{i,j}$ and kill the other coordinates ($1\le j\le3$). On $K$ use generic Hermitian $A_1,A_2,A_3$. For $L_i=\mathbb Ce_{i,0}$, the sum $\sum\mathcal V L_i$ is the full sum of the four-dimensional blocks. Thus the last pair runs over the smooth fourfold $Z$ cut by four $(1,1)$ equations in $\mathbb P^4\times\mathbb P^4$. Smoothness holds with the $I$ equation fixed: its incidence divisor is smooth, and successive unrestricted Segre hyperplanes satisfy Bertini; Hermitian tuples are Zariski dense.

With $x,y$ the two hyperplane classes, adjunction and Gauss–Bonnet give
\[
 \chi(Z)=[x^4y^4](1+x)^5(1+y)^5\frac{(x+y)^4}{(1+x+y)^4}
 =1010-4(1100)+10(800)-20(350)+35(70)=60.
\]
Lefschetz and duality give $b_0=b_8=1$, $b_2=b_6=2$, all odd Betti numbers zero, hence $b_4=54$, over any $\mathbb F_p$. The ambient $H^4(\mathbb P^4\times\mathbb P^4)$ has rank three and injects. Therefore $H^5((\mathbb P^4)^2,Z)$ has dimension $51$. This is also the fiber-relative group using $M^2$ instead, since the two ambient products agree in these degrees. The desired diagonal class has degree $3(r-1)\ge6$. Uniform stalk vanishing in that range is false. The calculation does not decide the global Leray differentials or the Euler class on $X_r$.

## Why the direct holomorphic flag construction stops

For direct Segre equations on a product of projective lines, the endpoints of each edge must have opposite choices of complex structure. A triangle cannot satisfy this. A homogeneous flag bundle does not remove the obstruction. Order the $r$ selected one-dimensional blocks and the unused block $C$ of positive dimension in any order, and let $P$ be the corresponding upper block parabolic. Suppose a $GL_n(\mathbb C)$-equivariant, complex-linear assignment from matrices to holomorphic sections of a homogeneous bundle tests exactly the vanishing of all selected off-diagonals on Hermitian matrices. At the coordinate flag the evaluation kernel $D\subset M_n$ must be $P$-stable under conjugation. Every Hermitian matrix supported between $C$ and a selected line has zero selected compression. Their complex span puts both $E_{ic}$ and $E_{ci}$ in $D$ for $c$ a coordinate in $C$.

When $r\ge3$, two selected lines $i,j$ lie on the same side of $C$. If $C$ precedes both, $E_{ci},E_{cj}\in\operatorname{Lie}(P)$. Bracketing with $E_{jc},E_{ic}\in D$ puts both $E_{ji}$ and $E_{ij}$ in $D$. If $C$ follows both, reverse all arrows. Thus the Hermitian $E_{ij}+E_{ji}$ is undetected, a contradiction. This rules out the homogeneous linear-section model, not a nonlinear flag construction.

For a single bipartite cut into an $a$-plane $U$ and a $b$-dimensional covector space $F\subset\operatorname{Ann}U$, the cross-section bundle $U^*\otimes F^*$ is globally generated on $Y=\mathrm{Fl}(a,n-b)$. Its natural projective evaluation on the dual bundle (or on any direct sum of copies) has maximum fiber dimension
\[
 c=(a-1)(n-a-1)+(b-1)(n-a-b).
\]
Indeed a tensor tuple determines its left and right supports, and the largest fiber has both supports of dimension one. Choose $U$ containing the left support in the annihilator of the right one, then $F$ containing the right support in $\operatorname{Ann}U$. Since $\dim Y-c=2n-a-b-1$, the unrefined Sommese range $\dim Y-c-(d-1)ab$ for the cross equations is negative for balanced large blocks at $n=d(a+b-1)+1$. Internal off-diagonals would still have to be imposed. A sharp proof along these lines would have to use more than maximum fiber dimension or the vanishing of all ordinary relative stalks.
