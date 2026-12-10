# A computable chart for logarithmic-precision compression

Here is a bit algorithm for a full-dimensional class of rational Hermitian tuples with both $d$ and $r$ unbounded at $n=dr$. On a second class, dense independent random symmetric sign matrices, it succeeds with probability $1-\exp(-\Omega(d))$ for rank two at $n=O(d)$. The second class has no planted solution. Neither statement applies to all tuples at these dimensions; in particular a positive definite observable cannot compress to the *specified* scalar zero. Scalar shifts can be removed before testing the chart.

## A right inverse in a graph chart

Write $s=d-1$, $m=n-r\ge sr$, and use the first $r$ coordinates as the top block:
\[
 A_i=\begin{pmatrix}B_i&C_i^*\\C_i&D_i\end{pmatrix},\qquad C=[C_1\ \cdots\ C_s].
\]
Suppose $\sigma=\sigma_{\min}(C)>0$ (smallest of its $sr$ column singular values). Take $R=C(C^*C)^{-1}$, so $C^*R=I$. For $Y(Z)=[I_r;Z]$ define
\[
 \Phi(Z)=-\tfrac12 R\,\operatorname{stack}_i(B_i+Z^*D_i Z).
\]
A fixed point solves $Y^*A_iY=0$ for every $i$: the $i$th block of $C^*Z$ is $-(B_i+Z^*D_i Z)/2$ and is Hermitian. Thus this linear inversion really solves all the cross terms, without a search for a stationary plane.

Use operator norm. Put $b=\|\operatorname{stack}B_i\|$ and $L=\|\operatorname{stack}D_i\|$. Then
\[
 \|\operatorname{stack}_i Z^*D_i W\|\le L\|Z\|\|W\|.
\]
This follows by applying the stack to each unit vector and summing squared column norms. Write $q=bL/\sigma^2$ and $\rho=b/\sigma$. If $b=0$, the coordinate plane already works. If $q\le1/2$, then on the radius-$\rho$ ball, $\|\Phi(Z)\|\le (1+q)\rho/2$ and $\Phi$ is $q$-Lipschitz by polarizing the quadratic difference. Banach's theorem gives a zero, and iteration from zero converges geometrically. This is an input test: the three required squared extremal eigenvalues are those of explicit rational Hermitian matrices. Strict inequality defines an open set at the minimal chart size $m=sr$. For arbitrary $r,s$, take $C=I_{sr}$ and any dense Hermitian top and bottom blocks scaled so $bL<1/2$; small perturbations of *every* block preserve the guarantee. No exact initial code, spectral gap at the unknown code, or commutativity assumption is required. The test only pertains to the chart used.

The output can be an exactly idempotent Gaussian-rational $P$ with $\|P A_iP\|_{\rm op}\le\epsilon$. Round the entries of each new $Z$ to dyadics with per-step matrix-norm error $\delta\le\rho/4$. Then all rounded iterates stay in the ball and, for the fixed point $Z_*$, satisfy $\|Z_k-Z_*\|\le2^{-k}\rho+2\delta$. If $M\ge\max_i\|A_i\|$, the graph Grams differ from their values at $Z_*$ by at most $2M(1+\rho)\|Z_k-Z_*\|$. The normalized compression has no greater norm since $Y^*Y\succeq I$. Choose $k$ and $\delta$ to make this bound at most $\epsilon$ and form $P=Y(Y^*Y)^{-1}Y^*$ exactly on the dyadic graph. For instance, take $\delta\le\epsilon/(8M(1+\rho))$ and $2^{-k}\rho\le\epsilon/(4M(1+\rho))$ for $M>0$. Entrywise mesh $\delta/(2\sqrt{mr})$ suffices over the complexes. Polynomial-bit upper and lower bounds on nonzero $b,\sigma$ follow from rational minors, or use eigenvalue isolation. $R$ is rational and computed once. Thus $k$, intermediate bit lengths and bit cost are polynomial in the explicit input and $\log(1/\epsilon)$; exact iteration without rounding would not establish that fact.

## Dense, unplanted rank-two inputs

Use real symmetric input and the Frobenius norm for $Z$. Keep $\sigma$ and $R$, but now let
\[
 b=(\textstyle\sum_i\|B_i\|_F^2)^{1/2},\qquad K=\sup_{\|u\|=\|v\|=1}\bigl(\textstyle\sum_i |u^t D_i v|^2\bigr)^{1/2}.
\]
For real $Z,W$, squaring and summing over their column pairs gives $\|\operatorname{stack}(Z^tD_iW)\|_F\le K\|Z\|_F\|W\|_F$. The preceding argument therefore works if $bK/\sigma^2\le1/2$. It does not require computing the tensor norm $K$: run the rounded iterations using the displayed fixed step bound with $b,\sigma$. The output can be verified by rational Gram inequalities. For arbitrary inputs the tensor-norm premise has not been made into an efficient test.

Let $r=2$, let $m\ge 2^{18}s$, and choose each upper-triangular entry of each $A_i$ independently and uniformly from $\{-1,1\}$, reflecting across the diagonal. Then $b=2\sqrt s$ exactly. With probability $1-\exp(-\Omega(m))$ one has both $\sigma\ge\sqrt m/2$ and $K\le17\sqrt m$. These imply $bK/\sigma^2\le136\sqrt{s/m}\le1/2$. In particular taking $m=2^{18}s$ gives an absolute linear dimension bound, with all coefficient bits bounded and no reduction to diagonal systems. On the successful event, $I,A_1,\ldots,A_s$ are linearly independent, since the block columns of $C$ are independent.

Here are elementary bounds for the probability claim. $C$ has $t=2s$ columns of independent signs. For fixed real unit $v$, a single coordinate $X$ of $Cv$ has $\mathbb E X^2=1$, $\mathbb E X^4\le3$. The inequality $e^{-y}\le1-y+y^2/2$ for $y\ge0$ gives $\mathbb E e^{-X^2/6}\le7/8$. Also $\mathbb E e^{aX}\le e^{a^2/2}$ by the product of coshes. Integrating this bound against an independent standard normal gives $\mathbb E e^{X^2/4}\le\sqrt2$. Chernoff bounds put $\|Cv\|^2$ between $m/2$ and $4m$ except on an event of probability at most $2e^{-m/20}$ (for the lower tail $\log(7/8)+1/12<-1/20$). Take a $1/16$-net of size $\le33^t$. Extension from the net gives $\|C\|\le(32/15)\sqrt m$, then $\sigma\ge(1/\sqrt2-2/15)\sqrt m>\sqrt m/2$. The union bound is exponentially small under the displayed $m/s$.

For fixed unit $u,v,c$ in dimensions $m,m,s$, the scalar $\sum c_i u^tD_i v$ is a sum of independent signs whose squared coefficients sum to at most two: on an off-diagonal entry use $(u_jv_k+u_kv_j)^2\le2(u_j^2v_k^2+u_k^2v_j^2)$. Its absolute tail beyond $a$ is at most $2e^{-a^2/4}$. On three $1/8$-nets, with product size at most $17^{2m+s}$, take $a=8\sqrt{m+s}$. Successive net extensions for the three variables give $K\le (8/7)^3a\le17\sqrt m$ except with exponentially small probability. The net is part of the proof only; the algorithm never enumerates it.

The random result uses a fixed rank and a large absolute aspect ratio. It does not address worst-case dense growing-$d$ inputs or provide a modular root. See the [arithmetic construction](2026-12-06-rational-scalar-compression.md) for exact projectors and the difference that the output field makes to factoring. [Rounded rational iteration control](../checks/chart_scalar_compression.py).
