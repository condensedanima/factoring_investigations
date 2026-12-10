# A strict positive minimum at the first unresolved three-observable boundary

At $d=4$, $r=3$, $n=9=4(r-1)+1$, the sum of squared Frobenius norms of the traceless compressions can have a strict **nonglobal** local minimum of positive value on the complex Grassmannian. A second coordinate plane in the same system is an exact anticlique. Thus no proof at this boundary can deduce that every local minimum of that energy is an anticlique.

The three Hermitian matrices have blocks $A_i=\left(\begin{smallmatrix}D_i&tC_i^*\\ tC_i&tF_i\end{smallmatrix}\right)$ with $t=2^{30}$ on $\mathbb C^3\oplus\mathbb C^6$. All Gaussian integer entries of $D_i,C_i,F_i$ are specified in [the exact certificate](../checks/turan_rank_three_strict_minimum.py). The three $D_i$ are real-linearly independent and traceless, so the resulting operator system has dimension four. Direct multiplication gives $\sum C_iD_i=0$ and $\sum\operatorname{tr}(D_i^2)=16$. Thus $E=\mathbb C^3\oplus0$ is stationary with positive variance.

In the lower summand $\mathbb C^6$, the first, second and fourth coordinate vectors span a second plane $E_{\rm good}$. Its three compressed matrices are exactly $217t I_3$, $264t I_3$, and $10t I_3$. The script checks these identities as well.

For $Z:\mathbb C^3\to\mathbb C^6$ the Grassmann chart $(I;uZ)(I+u^2 Z^*Z)^{-1/2}$ gives the quadratic coefficient
\[
 t^2\sum_i\|(C_i^*Z+Z^*C_i)_0\|_F^2+2t\sum_i\operatorname{tr}(F_iZD_iZ^*)-2\operatorname{tr}\bigl(Z(\textstyle\sum D_i^2)Z^*\bigr).
\]
The subscript denotes centering on the $3$-plane. In the 36 real coordinate directions $E_{ab},\mathrm iE_{ab}$, the linked script forms the integer Gram matrix of 18 times this coefficient. Realification doubles the Frobenius products; multiplying each centered first derivative by three clears its denominator. Fraction-free elimination gives strictly positive integers at every pivot, which are exactly the leading principal minors. This certifies positive definiteness by Sylvester's criterion. The result of the exact check was `n=9, rank=3, d=4, energy=16, positive leading minors=36` (SymPy 1.14.0). No numerical eigenvalue bound enters the certificate.

## A reduction with a spectator direction

In contrast, at $d=4$, $n=4r-3$, $r\ge4$, a positive stationary plane of active rank three cannot be a local minimum. Write $D_i$ for its centered compressed matrices, $S=(\bigcap_i\ker D_i)^\perp$ for their three-dimensional support, $K=S^\perp$ inside the plane, and $C_i$ for the three normal blocks. At a positive minimum the row matrix $C=[C_1\ C_2\ C_3]$ must surject onto $E^\perp$ by the common-normal rotation. Its kernel has dimension three and consists exactly of $((D_i u)_i:u\in S)$. Let $T=(C^*)^{-1}$ on its image. By the Au-Yeung–Poon convexity theorem for the joint numerical range of three Hermitian matrices in complex dimension at least three, a unit $x\in S$ satisfies $x^*D_i x=0$ for all $i$: the trace averages of an orthonormal basis are zero. Hence $D_1x,D_2x,D_3x\in x^\perp\cap S$ are complex-linearly dependent; take $a\ne0$ with $\sum_i a_iD_ix=0$. Fix a unit $e\in K$. Set
\[
 Y_i=a_i x e^*-\bar a_i e x^*,\qquad Z=T((Y_i)_i)
\]
(columnwise). The skew-Hermitian $Y_i$ obey $\sum D_iY_i=0$, so this lift exists and its centered first derivatives vanish. On $S$, $Z=w x^*$ where $w=T((-\bar a_i e)_i)\ne0$. Thus $Z D_iZ^*=0$ for all $i$, whereas $\operatorname{tr}(Z(\sum D_i^2)Z^*)=\|w\|^2\sum_i\|D_i x\|^2>0$. This gives strictly negative curvature. The unresolved support at $r\ge4$ has active rank two and one additional complex relation in $\ker C$.

For active rank two write the extra relation as $v=(a_i\oplus b_i)_{i=1}^3$, with $a_i\in S\cong\mathbb C^2$, $b_i\in K$. If the nonzero $b_i$ do not all lie on the same **real** line, or all $b_i=0$, the Hessian still has a negative direction. Choose a nonzero triple of quaternionic $2$-by-$2$ matrices $X_i$ satisfying $\sum ( \mathrm iD_i)X_i=0$ on $S$ and $\sum a_i^*X_i=0$. The quaternionic equation and the complex two-component row together impose at most eight real constraints on twelve coordinates. For each of the four standard quaternion units $u$ try
\[
 Y_{i,u}= X_i u\ \oplus\big(\operatorname{Re}(X_i u)I_K+K_{i,u}\big),\qquad K_{i,u}^*=-K_{i,u}.
\]
Here $\operatorname{Re}$ is quaternionic real part. The remaining column-lifting condition is $\sum K_{i,u}b_i=\sum \operatorname{Re}(X_i u)b_i$. It is automatic if all $b_i=0$. Otherwise the real annihilator of the map $(K_i)_i\mapsto\sum K_i b_i$ is $\bigcap_{i:b_i\ne0}\mathbb R b_i$: skew-Hermitian matrices send a fixed nonzero $b$ onto the real tangent hyperplane to its sphere at $b$. Under the stated hypothesis the map is onto. Now $Z_u=T((Y_{i,u})_i)$ has centered first variation zero, and on $S$ equals $H u$ for a fixed injection $H$ (any nonzero $X_i$ is invertible). The four quaternionic conjugations sum to zero on each traceless Hermitian $D_i$, so $\sum_u Z_uD_iZ_u^*=0$. The sum of the Hessian coefficients is strictly negative. Thus for $r\ge4$ a hypothetical positive minimum at the boundary needs the collinear nonzero spectator relation. The construction below realizes exactly that exceptional geometry with a semidefinite Hessian.

## The second-order obstruction occurs at every rank \(r\ge3\)

There are three-observable systems on $\mathbb C^{4r-3}$ for which a positive-variance $r$-plane has zero first variation and positive semidefinite Hessian. For the rank-three example above the Hessian is even positive definite. The following construction gives semidefiniteness uniformly in $r$.

Write $E=S\oplus K$ with $S=\mathbb C^2$, $\dim K=r-2\ge1$. Extend the three Pauli matrices $D_1=\sigma_x,D_2=\sigma_y,D_3=\sigma_z$ by zero on $K$. Fix unit $x_0\in S$ and $e\in K$. Inside $E^3$ take
\[
 L=\{(D_i x)_{i=1}^3:x\in S\}+\mathbb C(0,x_0,e).
\]
Its dimension is three. Let $N=L^\perp$, and take $C_i:E\to N$ to be coordinate insertion into slot $i$ followed by orthogonal projection onto $N$. In particular $[C_1\ C_2\ C_3]:E^3\to N$ is onto. Thus $C_i^*Z=Y_i$ reads out the $i$th coordinate of $Z:E\to N\subset E^3$. Let $\mathcal T$ consist of the $Z$ for which every $Y_i+Y_i^*$ is scalar. These are precisely the perturbations with zero centered linear variation. The relation $Z(E)\subset L^\perp$ says
\[
 \sum_iD_iY_i=0,\qquad x_0^*Y_2+e^*Y_3=0 .
\]

We claim that if finitely many $Z_p\in\mathcal T$ satisfy $\sum_p Z_pD_jZ_p^*=0$ for $j=1,2,3$, then $Z_p|_S=0$ for every $p$. Write $Y_{i,p}=C_i^*Z_p$. Fix a unit $b\in K$ and put $\ell_{i,p}=b^*Y_{i,p}|_S$. The scalar-Hermitian-part condition identifies the opposite off-diagonal block by adjoint and a minus sign. Applying the first relation at $b$ gives $\sum_iD_i\ell_{i,p}^*=0$. Also, applying $b^*C_i^*$ on the left and $C_k b$ on the right of the purported cancellation gives $\sum_p\ell_{i,p}D_j\ell_{k,p}^*=0$ for every $i,k,j$. Since the Pauli matrices span the traceless $2$-by-$2$ matrices over $\mathbb C$, every block $\sum_p\ell_{i,p}^*\ell_{k,p}$ is scalar. The positive matrix made from these blocks therefore has the form $G\otimes I_2$ and has range in $\ker[D_1\ D_2\ D_3]$ on $S^3$. Any nonzero $a\in\operatorname{ran}G$ would give $\sum a_iD_i=0$, impossible. Thus every $\ell_{i,p}$ vanishes. Varying $b$ kills all mixed $S,K$ blocks of every $Y_{i,p}$.

Set $H_i=Y_{i,p}|_S$, temporarily suppressing $p$. Write $H_i=(\alpha_i+\mathrm i\theta_i)I+\mathrm i\sum_j h_{ij}\sigma_j$ with real coefficients, using its scalar Hermitian part. In $\sum_i\sigma_i H_i=0$, the imaginary coefficient of $\sigma_k$ is $\theta_k$, by $\sigma_i\sigma_j=\delta_{ij}I+\mathrm i\sum_k\epsilon_{ijk}\sigma_k$. Hence $\theta_i=0$, and each $H_i$ lies in the standard quaternion algebra $\mathbb RI+\mathrm i\operatorname{span}_{\mathbb R}(\sigma_x,\sigma_y,\sigma_z)$. The second relation on $S$ gives $x_0^* H_2=0$. A nonzero quaternion is invertible, so $H_2=0$ and $H_1=-\sigma_x\sigma_zH_3$. The same relation on $K$ gives $e^*Y_{3,p}|_K=0$, forcing the scalar Hermitian part of $Y_{3,p}$ to vanish on all of $E$. In particular $H_3$ is traceless.

Now $\sum_p H_{3,p}\sigma_jH_{3,p}^*=0$ for every $j$. Multiply by $\sigma_j$, trace, and sum over $j$. The identity $\sum_{j=1}^3\sigma_j H\sigma_j=2\operatorname{tr}(H)I-H$ gives $-\sum_p\|H_{3,p}\|_F^2=0$. All three active blocks vanish, and since $C^*$ is injective it follows that $Z_p|_S=0$, as claimed.

For the construction of the lower-right blocks, put $U=\{Z|_S:Z\in\mathcal T\}$. If $U\ne0$, the compact convex hull of the tuples $(W\sigma_jW^*)_{j=1}^3$ over $W\in U$, $\|W\|_F=1$, does not contain zero, by the claim (absorb convex weights into the $Z_p$). Strict separation gives Hermitian $F_j$ on $N$ such that $\sum_j\operatorname{tr}(F_j W\sigma_jW^*)>0$ for every nonzero $W\in U$. If $U=0$, take $F_j=0$. Use physical matrices
\[
 A_i(t)=\begin{pmatrix}D_i&tC_i^*\\tC_i&tF_i\end{pmatrix}\quad\text{on }E\oplus N,\qquad n=r+(3r-3).
\]
The coordinate $E$ is stationary because $\sum C_iD_i=0$, and has energy six. Its Hessian quadratic coefficient has the form $t^2P+tQ-R$, with $P\ge0$, $\ker P=\mathcal T$, $Q(Z)=2\sum_i\operatorname{tr}(F_i ZD_i Z^*)$ and $R(Z)=2\operatorname{tr}(Z(\sum D_i^2)Z^*)$. Both $Q,R$ factor through $Z|_S$. Quotient out $\mathcal T\cap\{Z:Z|_S=0\}$, a common bilinear radical of $P,Q,R$. On the resulting space $Q$ is positive on the nonzero kernel of $P$. Thus $t^2P+tQ-R$ is positive definite there for all sufficiently large $t$: otherwise take unit counterexamples with $t\to\infty$, divide first by $t^2$ to put their limit in $\ker P$, then by $t$ and discard $tP\ge0$ to get $Q\le0$. On the original space this proves the asserted semidefiniteness. Choosing coordinate vectors $e,x_0$ gives algebraic data; rational Hermitian separating coefficients in a real algebraic basis and an integer $t$ can be found by enumeration and exact matrix-positivity tests. This obstruction concerns the Hessian at stationary planes, not the global minimum or Weaver's conjecture.

The separating $F_j$ can in fact be written down without solving any inequalities. In the decomposition $E^3=S^3\oplus K^3$, take the compression to $N$ of
\[
 F_j=\big(-|3\rangle\langle3|\otimes\sigma_j\big)\ \oplus\
       \big(9\,(\mathrm i\epsilon_{abj})_{a,b=1}^3\otimes I_K\big),
\]
where $\epsilon_{123}=1$ and $|3\rangle$ selects the third measurement slot. To verify this formula, fix $Z\in\mathcal T$, $W=Z|_S$, $H_i=P_SY_i|_S$, and $\eta^2=\sum_i\|P_K Y_i|_S\|_F^2$. The first summand contributes $\|H_3\|_F^2-2|\operatorname{tr}H_3|^2$ to $\sum_j\operatorname{tr}(F_j W\sigma_jW^*)$. The second contributes $9\eta^2$: for each spectator basis vector $b$ write $z_a=(b^*Y_a|_S)^*$ and use $\sum_a\sigma_a z_a=0$. The contraction before multiplying by nine is then
\[
 \sum_{a,c}z_c^*(\delta_{ca}I-\sigma_c\sigma_a)z_a
   =\sum_a\|z_a\|^2-\Big\|\sum_a\sigma_a z_a\Big\|^2 .
\]
As above all $H_i$ are quaternionic from $\sum_i\sigma_iH_i=0$, without needing mixed-block vanishing. In particular $\operatorname{tr}H_3=2\alpha_3$, twice the real scalar part of $Y_3$. The relation evaluated at $e$ gives $\alpha_3=-\operatorname{Re}(x_0^*Y_2e)=\operatorname{Re}(e^*Y_2x_0)$, so $|\alpha_3|\le\eta$. The full expression is at least $\|H_3\|_F^2+\eta^2$. If it vanishes then $\eta=0$, the restriction of the extra relation to $S$ gives $x_0^*H_2=0$, hence $H_2=0$, and $\sum_i\sigma_iH_i=0$ gives $H_1=0$. Thus $W=0$, proving strict positivity for every nonzero $W\in U$. Taking the first positive integer $t$ for which the Hessian is positive on the stated quotient now gives a finite construction with no separation step.
