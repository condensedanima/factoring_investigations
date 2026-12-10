# A dimension bound from the compression variance

Let $\mathcal V=\operatorname{span}_{\mathbb C}(I,A_1,\dots,A_m)$ with $A_i$ Hermitian, $d=m+1$, and $2\le k\le n$. If $n\ge dk-1$, then $\mathcal V$ has a rank-$k$ scalar compression. In particular the guaranteed rank differs from the conjectured $\lceil n/d\rceil$ by at most one, uniformly in both parameters. The case $d=1$ is immediate.

Choose a $k$-plane $E$ minimizing $F(E)=\sum_i\operatorname{tr}(C_i^2)$, where $C_i=A_i|_E^{\mathrm{comp}}-\alpha_i I_E$ and $\alpha_i=k^{-1}\operatorname{tr}(A_i|_E^{\mathrm{comp}})$. Let $P$ project onto $E$, and $B_i=(1-P)A_i|_E:E\to E^\perp$. Along the orthonormal graph frame $(I;tZ)(I+t^2 Z^*Z)^{-1/2}$, for $Z:E\to E^\perp$, the derivative of the uncentered compression is $B_i^*Z+Z^*B_i$. Since $C_i$ has trace zero, stationarity gives
\[
0=4\operatorname{Re}\operatorname{tr}\big((\textstyle\sum_i B_i C_i)^*Z\big)\quad\text{for all }Z,\qquad \sum_i B_i C_i=0.
\]
If $F>0$, at least one $C_i$ is nonzero. A nonzero traceless Hermitian matrix has rank at least two. The column map $u\mapsto(C_1u,\dots,C_mu)$ therefore has rank $r\ge2$. Its range lies in the kernel of the row map $B=(B_1\;\cdots\;B_m):E^{\oplus m}\to E^\perp$. Consequently $\dim(\mathcal V E)=k+\operatorname{rank}B\le dk-r\le dk-2$.

Take a unit vector $z\perp\mathcal V E$, possible under the asserted bound. Fix an orthonormal basis $e_1,\dots,e_k$ of $E$. For $1\le j\le k$ replace only $e_j$ by $\cos(t)e_j+\sin(t)z$, obtaining $E_j(t)$. Set $a_{ij}=e_j^*A_i e_j$, $b_i=z^*A_i z$, $a_{ij\ell}=e_j^*A_i e_\ell$. All cross terms with $z$ vanish. With $s=\sin^2t$, the compression diagonal changes only by $s(b_i-a_{ij})$ in position $j$, and the squared moduli of its off-diagonal entries in row or column $j$ acquire the factor $1-s$. Thus
\[
F(E_j(t))-F(E)=2s\sum_i\left[(a_{ij}-\alpha_i)(b_i-a_{ij})-\sum_{\ell\ne j}|a_{ij\ell}|^2\right]+s^2(1-1/k)\sum_i(b_i-a_{ij})^2.
\]
Summing the coefficients of $s$ over $j$ gives $-2F(E)$, since $\sum_j(a_{ij}-\alpha_i)=0$. A positive minimum has a descent direction, a contradiction.

For comparison, Weaver, Theorem 2.10, gives a sufficient bound quadratic in $d$ and linear in $k$; Allen–Kornell, Theorems 2.4 and 2.7, settle $d\le3$ and give other linear-in-$k$ bounds. For each $d$ block projections of ranks at most $k-1$ can already exclude a $k$-code at $n=d(k-1)$. The preceding first-variation and rotation argument gives the sharp leading coefficient $d$ for arbitrary $k$. In the strip $d(k-1)+1\le n\le dk-2$ it shows that at a hypothetical positive minimizer the row map $B$ must be onto and $2\le r\le dk-n$.

## A stronger bound using the full Hessian

Write $s=dk-n$. The same method rules out a positive minimum whenever $s^2\le m$ (with $s\ge0$), and also when $s=2$ and $m\ge2$. Thus for $d\ge3$ the sufficient bound is
\[
n\ge dk-\max\{2,\lfloor\sqrt{d-1}\rfloor\}.
\]
For $d=3$ this gives the sharp Allen–Kornell bound $3k-2$ by a different argument. For $d=4$ it leaves only $n=4k-3$ short of the conjecture.

Here is the Hessian argument. Subtract $\alpha_i I$ from $A_i$, and let $D_i$ be its centered lower-right block on $E^\perp$ (that is, the compression of $A_i-\alpha_i I$). Put $S=\sum_i C_i^2$ and $R=\operatorname{ran}S$, of dimension $r$. At a positive minimum the preceding rotation shows $B$ is onto. Its kernel $K$ has dimension $s$ and contains $C(E)=\{(C_i x)_i:x\in E\}$ of dimension $r$. Write $T=(B^*)^{-1}:K^\perp\to E^\perp$. For any $Z:E\to E^\perp$ with $(B_i^*Z+Z^*B_i)_0=0$ for all $i$, expansion of the graph frame above gives the coefficient of $t^2$ in $F$:
\[
2\sum_i\operatorname{tr}(D_i ZC_iZ^*)-2\operatorname{tr}(Z S Z^*).
\]
Indeed the quadratic coefficient in the $i$th compressed matrix is $Z^*D_iZ-\tfrac12(Z^*ZC_i+C_iZ^*Z)$. The square of the first derivative contributes zero after centering.

Extend a basis of $C(E)$ to one of $K$ by $v^1,\ldots,v^{s-r}$, where $v^\ell=(v_i^\ell)_{i=1}^m$. Seek $c\in\mathbb R^m$ such that
\[
\sum_i c_i C_i=0,\qquad \sum_i c_i P_R v_i^\ell=0\quad(1\le\ell\le s-r).
\]
These are at most $(r^2-1)+2r(s-r)=s^2-1-(s-r)^2$ real linear conditions. If $s^2\le m$ there is a nonzero solution. The conditions say $c\otimes R\subset K^\perp$. Let $L:R\to E^\perp$ be the injection $x\mapsto T(i c\otimes x)$. For each member $H$ of a Hilbert–Schmidt orthonormal Hermitian matrix basis on $R$, extend $H$ by zero on $R^\perp\cap E$ and take $Z_H=LH$. Then $B_i^* Z_H=i c_i H$, so all first derivatives vanish. The basis satisfies $\sum_H H X H=\operatorname{tr}(X)I_R$ (complex Hilbert–Schmidt completeness, or direct use of the diagonal and symmetric/skew off-diagonal matrix units). Thus $\sum_H Z_H C_i Z_H^*=0$ for every $i$, since $C_i$ is traceless on $R$. The sum of the negative terms is strictly negative: $S$ is positive definite on $R$ and $L$ injective. This contradicts minimality.

For $s=2$ one has $r=2$ and $K=C(E)$. Identify $R$ with $\mathbb C^2$ and the quaternions with their usual matrix representation in $M_2(\mathbb C)$. Here $iC_i|_R$ is a quaternion, and $Y+Y^*=2\operatorname{Re}(Y)I_2$ for quaternionic $Y$. For $m\ge2$ the single quaternionic equation $\sum_i (iC_i|_R)X_i=0$ has a nonzero solution $(X_i)\in\mathbb H^m$. For each standard quaternion unit $u\in\{1,\mathbf i,\mathbf j,\mathbf k\}$ define
\[
Y_{i,u}=(X_i u)\oplus\operatorname{Re}(X_i u)I_{E\ominus R},\qquad
Z_u=T((Y_{i,u})_i).
\]
This is well defined since $\sum_i C_iY_{i,u}=0$ and $K=C(E)$. Since $B_i^*Z_u=Y_{i,u}$, all centered first derivatives vanish. On $R$ one has $Z_u=L u$ with $Lx=T((X_i x)_i)$ injective, since any nonzero quaternion is invertible. The four conjugations by $u$ sum to zero on traceless Hermitian $2$-by-$2$ matrices, so $\sum_u Z_u C_i Z_u^*=0$. Again the Hessian sum is strictly negative. This covers the asserted extra case without assuming any rank-two anticlique theorem.

When the code rank itself is $k=2$, the same quaternionic variation works throughout $n>d$. There is then no $E\ominus R$ to extend over. Add the row constraints $\sum_i(v_i^\ell)^*X_i=0$ for $\ell=1,\ldots,s-2$ to the single quaternionic equation. Each costs at most four real dimensions, so the solution space in $\mathbb H^m$ has real dimension at least $4(m-s+1)>0$ because $s=2d-n\le m$. The constraints persist after right multiplication by each $u$, so the same Hessian contradiction gives an independent proof of the entire rank-two threshold without Lefschetz.

## Why interlacing alone misses the last $d=4$ dimension

For each $k\ge2$, start with the three Pauli matrices tensored with $I_{2k-1}$. Compress them to any complex hyperplane, obtaining $n=4k-3$. In every unit real direction the pencil still has eigenvalues $+1$ and $-1$ each with multiplicity at least $2k-2\ge k$. Its rank-$k$ interlacing body is the closed unit ball. The attainable rank-$k$ expectations are exactly the *sphere*. Indeed in the uncompressed ambient space write a code isometry in two blocks $X,Y$ of size $(2k-1)\times k$. The code conditions make their Gram matrix $[X\;Y]^*[X\;Y]=\rho\otimes I_k$ for a positive trace-one $2$-by-$2$ matrix $\rho$ with the prescribed Bloch vector (up to transpose conventions). The left side has rank at most $2k-1$, so $\rho$ must be pure. Every pure expectation survives restriction to the hyperplane: its product space $e\otimes\mathbb C^{2k-1}$ still intersects the hyperplane in dimension at least $2k-2$. Compare Li–Poon, Example 2.6, at ambient dimension $2k$ instead of the conjectured threshold. Thus a method fixing an interior point from interlacing cannot decide the missing case.