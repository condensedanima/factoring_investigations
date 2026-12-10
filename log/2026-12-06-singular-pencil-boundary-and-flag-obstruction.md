# A fixed pencil member: eight variables are hard, nine suffice after adjoining its radical

Put $P=H^4$, a fixed split rational quadratic space of dimension eight, in standard coordinates. Allow the second form $B$ to vary. In dimension eight, point search for smooth, rationally soluble pairs $(P,B)$ is factoring-hard. In dimension nine, point search for **every** smooth, real-soluble pair $(P\perp0,B)$ takes expected polynomial bit time without factoring. There is no condition on the reduction of $B$ at any prime. In particular $B$ can have arbitrary mixed terms involving the ninth coordinate. The first member is singular in the nine-variable theorem; the common projective intersection is smooth. This does not settle nine variables with a general nonsingular pencil member $P\perp\langle a\rangle$.

There are two extensions. The eight-dimensional quotient in the nine-variable result may instead be a variable three-fold Pfister form in tensor coordinates, with no split frame supplied. In dimension twelve, **every smooth, real-soluble simultaneously rationally diagonalizable pair** has a factor-free expected-polynomial-bit-time point algorithm, without an exhibited diagonalization, local data, or a condition on coefficient contents. The broader twelve-variable criterion is a rational simple determinant root whose regular part has at least four directions of each real sign.

## The radical provides the fifth direction

Here is the argument in both dimensions. Take a rational corank-one pencil member $A$, its radical $\mathbb Q r$, and any independent member $B$. We have $c=B(r,r)\ne0$: otherwise $[r]$ would be a singular common point. Set $M=r^{\perp_B}$. In $V=\mathbb Qr\oplus M$ the pair splits as
\[
 A=0\perp A_0,\qquad B=\langle c\rangle\perp B_0,
\]
with $A_0$ nonsingular. Projection along $r$ identifies any originally presented complement for $A$ isometrically with $M$.

Suppose we can construct a rational $A_0$-null four-plane $E_0$. There is a real $u\in M$ with $A_0(u)=0$ and $c B_0(u)<0$. Indeed write a real common point as $t r+u$. If $t\ne0$, then $B_0(u)=-ct^2$. If $t=0$, the vector $r$ is tangent to the affine common locus at that point: both polar pairings vanish. The two derivatives there are independent, so a real curve on the locus with tangent $r$ gives nearby points with $t\ne0$. The chosen $u$ is nonzero and extends to a real null four-plane of $A_0$ by Witt extension. The strict sign persists on nearby planes.

Move $E_0$ by a rational isometry of $A_0$ to such a sign neighborhood. For effectivity, parameterize isometries by words of at most $\dim M$ reflections. A real word reaches the target, by Witt extension and Cartan–Dieudonné. For its length, nonzero reflection denominators and the strict sign describe an open set of the free vector arguments (the sign can also be witnessed by four real plane coordinates). Fixed-dimensional real algebraic sampling finds an interior rational box of polynomial bit size, hence rational arguments; try the finitely many lengths. On $\mathbb Qr\oplus E$ the first form vanishes and the second is an indefinite quinary. Return a nonzero radical vector if the quinary is singular, and otherwise use the [five-variable algorithm](../claims/unconditional-five-variable-isotropy.md). All our dimensions are fixed. No finite-place approximation or discriminant factorization occurs.

The eight-variable hardness comparison uses the [masked smooth pencils](../claims/smooth-diagonal-quadric-systems-factoring.md). Their distinguished member comes with four explicit hyperbolic planes. Normalizing each pair to have unit cross pairing puts that member in the *same fixed* $P$ on every input; transform the other equation along with it. A point in the new coordinates takes a polynomial-bit linear map back to a point in the challenge. In dimension nine with the fixed $P\perp0$, its coordinate Lagrangian already supplies $E_0$. Thus the contrast holds with only $B$ variable on both sides.

### A Pfister quotient without a split frame, in nine variables

Write a displayed three-fold Pfister quotient, up to similarity, as
\[
 N_H(u)-dN_H(v),\qquad N_H=\langle1,-a,-b,ab\rangle,
\]
where $H=(a,b)_{\mathbb Q}$ is the quaternion algebra, and $abd\ne0$. Real solubility of the smooth pair forces the quotient to be indefinite. If $N_H$ is definite then $d>0$; otherwise $N_H$ has both signs. Hence $N_H\perp\langle-d\rangle$ is an indefinite nonsingular quinary. Use the five-variable algorithm once to find $(w,h)$ on it. For $h\ne0$, take $g=w/h$. If $h=0$ we have a rational null vector of $N_H$; split a hyperbolic pair by linear algebra and represent $d$ on it. In both cases $N_H(g)=d$. Now
\[
                    E_0=\{(gz,z):z\in H\}
\]
is a rational null four-plane, by multiplicativity of the quaternion norm. This includes division quaternion algebras: no zero divisor in $H$ is needed. For diagonal input, the tensor pattern up to coordinate squares can be found by trying the bounded list of permutations and testing rational squares by integer square roots. This is not an algorithm to recognize an unmarked Pfister presentation under arbitrary rational congruence.

### Twelve variables without any presentation

At the indicated rational root the regular quotient has rank eleven. Starting with at least four directions of each sign, the four successive residual ranks are $11,9,7,5$, each indefinite when used. The five-variable algorithm splits the required four planes. Rational roots can be found by factoring the bounded-degree determinant polynomial over $\mathbb Q$, which does not require factoring its integer coefficients; check infinity too. Test the real inertias by exact rational congruence.

For a smooth simultaneously rationally diagonalizable pair, all twelve determinant roots on the projective line are distinct and rational. Going from a regular form to its negative along a half-circle changes the positive index by one at each simple crossing. Hence there is a $(6,6)$ chamber and either boundary root has regular inertia $(5,6)$ or $(6,5)$. This proves the assertion for the whole diagonalizable class. It does not contradict the [twelve-variable local obstruction](2026-12-06-small-quadratic-pencils.md#local-obstruction-in-dimensions-twelve-and-eleven): that construction has no singular parameter even over its chosen local field.

## Making a real transverse compression in linear dimension

For the general system write $q=(Q_1,\ldots,Q_s)$, let $A_i$ be its symmetric matrices, $x$ a regular real common zero, and $R$ a lower bound on the rank of every nonzero complex pencil member. For $s\ge2$, $R\ge30s$ suffices to obtain a real frame on which $q$ is $\mu\operatorname{diag}(-\epsilon,1,1,1,1)$, $\mu_1=1$, with all $5s$ covectors independent and with a zero arbitrarily close to $x$. The point is to choose the transverse space through $x$ *after* the four positive directions. Orthogonalizing against $s+1$ preselected directions would impose up to $s(s+1)$ conditions.

Put $E_x=\operatorname{span}(A_i x)$, $T=\operatorname{ann}(E_x)$, $m=6s$. After changing the sign of $Q_1$, its positive index on $T$ is at least $R/2-s\ge m$. Choose a general real linear map $L:\mathbb R^m\to T$ such that $Q_1L$ (that is, $Q_1$ pulled back by $L$) is positive definite. We can require that the map
\[
 \mathbb C^s\otimes\mathbb C^m\longrightarrow V_{\mathbb C}^*/E_{x,\mathbb C},\qquad
 a\otimes b\longmapsto A_a Lb\bmod E_x
\]
have no nonzero tensor of rank at most four in its kernel. To see this, fix such a projective tensor of rank $k$, written $\sum_{j=1}^k a_j\otimes b_j$ with both lists independent. As $L$ varies, the $Lb_j$ vary independently in $T_{\mathbb C}$. Even one term has image rank at least $R-2s$: restriction of the domain to $T$ and passage to the quotient by $E_x$ each lose at most $s$. Thus the bad maps for this tensor have codimension at least $R-2s$. Projective tensors of rank at most four have dimension at most $4(s+m-4)-1<R-2s$, also when $s<4$ and $m\ge4$. Incidence gives a proper closed bad locus. Its real complement meets the open positivity condition. In particular for *any* independent real four vectors chosen inside $L(\mathbb R^m)$ their $4s$ covectors are independent modulo $E_x$.

For completeness, use the ordered-frame argument with $Q_1$ as Euclidean norm on this $m$-space. The compact space $F_j$ of ordered unit $j$-frames mutually orthogonal for all $s$ forms maps onto $F_{j-1}$. Each fiber is a sphere of dimension at least $m-s(j-1)-1$. For $1\le j\le4$, Vietoris–Begle, starting with $F_1=S^{m-1}$, gives connectedness and vanishing reduced mod-two cohomology through degree $3s-2$. The spaces are compact semialgebraic, so Čech and singular cohomology agree. The group $G=(\mathbb Z/2)^2$ acts freely on $F_4$ by regular permutations. Subtracting the mean from the four evaluations of each $Q_i$, $2\le i\le s$, gives a map to $s-1$ copies of the reduced regular real representation. Its Euler class over $BG$ is $(uv(u+v))^{s-1}\ne0$ in $\mathbb F_2[u,v]$. It remains nonzero over $F_4/G$ by the Borel spectral sequence and the above vanishing below its degree $3(s-1)$. The evaluation section must vanish somewhere. The resulting four vectors $w_j$ have the same $q$-value $\mu$ and have all the required cross pairings zero.

Their common perpendicular $K=\operatorname{ann}(\operatorname{span}_{ij}A_iw_j)$ contains $x$. By independence modulo $E_x$, $dq(x)|_K$ is onto. Take $x$ and preimages in $K$ of a basis of $\mathbb R^s$ to obtain the transverse $(s+1)$-space. On it solve $q(y)=-\epsilon\mu$ near $x$ by the submersion theorem. Independence of all $5s$ covectors at $(x,w_1,\ldots,w_4)$ persists at $(y,w_1,\ldots,w_4)$. The zero $y+\sqrt\epsilon\,w_1$ tends to $x$. This step is real, including when $q$ is rational. It does not produce a rational five-plane.

## Why better generic rank retention cannot make the old rational descent linear

The obstruction is over the algebraic closure, before any height or local condition. For a general ordered $s$-tuple of quadratic forms in $n$ variables, suppose some $r$ linearly independent combinations vanish identically on a $k$-space. Necessarily
\[
 r\binom{k+1}{2}\ \le\ k(n-k)+r(s-r). \tag{1}
\]
Indeed for a fixed space of combinations and a fixed $k$-plane the left side counts independent linear conditions on the original tuple. The two Grassmannians on the right are projective. If (1) fails the incidence image is a proper closed subset, not just a condition on a randomly chosen cut. This can be tested against smooth rational tuples with real points: that condition contains a nonempty Euclidean open set. For example take diagonal coefficient columns $(1,t_j,\ldots,t_j^{s-1})^t/\prod_{h\ne j}(t_j-t_h)$ at distinct rational $t_j$, $n\ge s+2$. Lagrange interpolation gives the regular common point $(1,\ldots,1)$, and the Vandermonde minors give geometric smoothness. Hence the real-soluble open set contains rational tuples outside the bad incidence image.

Follow the **fifth-vector child** in the [nested rational-frame descent](../claims/indefinite-compression-quadratic-hasse.md). At a step, the four prior vectors span a space on which the surviving equations vanish. The next subproblem lies in their simultaneous perpendicular for those equations. After $t$ steps the original tuple must admit a common null $4t$-space for a surviving $(s-t)$-dimensional space of combinations. All earlier and later blocks pair to zero for those forms, by nesting. The four-dimensional increments are independent even if one works in radical quotients and later chooses lifts: the accumulated old prefixes are in the common radical on the next ambient space; the new five-frame supports a *nonsingular* restriction of a current pencil member, and so cannot meet that radical. This argument needs no assumption of generic restrictions at intermediate steps.

Taking $k=4t$, $r=s-t$ in (1) gives
\[
                 n\ \ge\ 2t(s-t)+4t+(s-t)/4.
\]
In particular the branch down to $t=\lfloor s/2\rfloor$ already costs $s^2/2+O(s)$ variables on general systems. Favorable ranks of the individual perpendicular restrictions cannot cure this obstruction. A scheme that solves a special residual system early by a different arithmetic method need not construct the forbidden branch.

Nor can one remove a fixed fraction of the equations in a single linear cut and retain a linear number of variables: if $n\le Cs$ and $r\ge\delta s$, (1) gives $k\le C/\delta+\sqrt{(C/\delta)^2+2s}$. A product of a fixed number $b$ of separately affine-linear charts lying identically in the same subsystem has image dimension at most $bk$: fixing all but one block gives an affine linear space, whose linear span still lies on the homogeneous quadrics, and the differential ranks of the blocks add as an upper bound. This last observation neither bounds genuinely nonlinear charts nor excludes a number of blocks growing with $s$.
