# A polynomial-bit avoiding point in fourteen or more variables

Fix the number of homogeneous coordinates $n\ge 14$. In the no-factor alternative of the [coefficient test](cubic-escape-wave.md#a-coefficient-test-for-all-points-gcd-proposals), there is a primitive integral point $P$ with all the required valuation equalities and
\[
             \log(2\|P\|_\infty)\ll_n \log(2H(G))+\log N.
\]
Here $H$ is the maximum absolute coefficient. The readout degrees enter the small-prime cutoff, but not this height bound. The result gives neither a polynomial-time way to find $P$ nor a bound relative to the minimum height. It does not change the [minimum-height reduction](../claims/ten-variable-cubic-height-factoring.md).

## A cubic in a prescribed class

Let $f\in\mathbb Z[x_1,\ldots,x_n]$ be a homogeneous cubic smooth in projective space over $\overline{\mathbb Q}$. Let $m\ge1$, and let $b\bmod m$ be a vector class. At each prime $\ell\mid m$ suppose there is a primitive $x_\ell\in\mathbb Z_\ell^n$ with $f(x_\ell)=0$ and $x_\ell\equiv b\pmod{\ell^{v_\ell(m)}}$. Then there is a **nonzero integral** zero $y\equiv b\pmod m$ with
\[
                    \|y\|_\infty\ll_n (2H(f)m)^{A_n}
\]
for a constant $A_n$. No smooth reduction assumption is made, even at primes dividing $m$. Dividing $y$ by its content preserves the *projective* congruences, not necessarily the stated affine ones.

For $n\ge17$ this follows from van Ittersum's coefficient-uniform counting theorem and a local calculation. For $14\le n\le16$ we use estimates in [Christian Bernert, *Small solutions to homogeneous and inhomogeneous cubic equations*](https://arxiv.org/pdf/2310.02039). The latter is a transfer from the proof, **not** an application of Theorem 3 as stated. That theorem assumes $h(C)\ge14$ and nondegeneracy; in 14 variables even the first hypothesis is impossible. Moreover the homogenization of the translated equation below has a redundant variable. Theorem 4 bounds an unrestricted homogeneous zero and does not prescribe its residue.

Choose $|b_i|\le m$ and put
\[
 \phi(z)=m^{-1}f(b+mz),\qquad C(z)=m^2 f(z),\qquad K=2+H(\phi).
\]
The constant term is integral by the local assumptions; the other coefficients are integral by expansion. $C$ is the cubic part and $K\asymp_n 2+m^2 H(f)$.

**Finite places.** Use $\sigma_\ell=\lim_{k\to\infty}\ell^{-k(n-1)}\#\{\phi=0\bmod\ell^k\}$. At $\ell\nmid m$ the change of variables and the equation multiplier are units, so the local counts are exactly those of $f$. At $\ell\mid m$ with a regular prescribed residue, $\phi\bmod\ell$ is an affine linear polynomial with unit pivot, hence $\sigma_\ell=1$ exactly. This applies at either input prime in the avoiding-point problem, even for an arbitrarily deep prescription.

For the general class put $R=|\operatorname{Res}(\partial_1 f,\ldots,\partial_n f)|\ne0$, of coefficient degree $D_n=n2^{n-1}$. At any primitive $x_\ell$, some partial has valuation $e\le v_\ell(R)$: send the first basis vector to $x_\ell$ by a unimodular local change of variables in the partials. The resultant belongs to the ideal of their pure first-coordinate-square coefficients, since setting all those coefficients to zero gives a common zero. At a compatible lift of $\phi$ its gradient is exactly $\nabla f(x_\ell)$. Outside $m$ one can use any primitive local zero of $f$; these exist for $n\ge10$. Vary the $n-1$ nonpivot coordinates of the local zero of $\phi$ modulo $\ell^{2e+1}$, fixing their residues. Hensel's lemma supplies a pivot for each such tuple, giving $\sigma_\ell\ge\ell^{-(n-1)(2e+1)}$. Thus the primes dividing $R$ contribute at least $R^{-3(n-1)}$ in product. At the other sufficiently large primes outside $m$, the projective smooth hypersurface point bound gives primitive mass $1+O_n(\ell^{-(n-2)/2})$; the remaining bounded primes cost only a constant. Consequently
\[
         \mathfrak S(\phi)=\prod_\ell\sigma_\ell\gg_n K^{-T_0},
              \qquad T_0=3(n-1)D_n.
\]
This does not use the invariant of the homogenization of $\phi$ in Bernert's §6, which vanishes here.

### The published uniform asymptotic for $n\ge17$

[Van Ittersum, *Quantitative results on Diophantine equations in many variables*, Theorem 2.15, (24)](https://arxiv.org/pdf/1709.05126#page=14), applies directly to $\phi$ at right-hand side zero. For one cubic its rank parameter is $n/4$, since the affine gradient-zero locus of $C$ is the origin. The requirement is $n/4>4$. In a fixed box inside $[-1,1]^n$ his formula is
\[
 P^{n-3}\mathfrak S(\phi)J(C)+O_{n,\delta}\!\left(K^{1+n/8}P^{n-3-\delta}\right),
 \qquad 0<\delta<\frac{n-16}{n+16}.
\]
The affine smoothness assumption enters only in §3 of that paper, not in Theorem 2.15. In fact $\phi=0$ has a singular vertex at $z=-b/m$, so one must not apply his Theorem 1.1 or his strong approximation Theorem 3.11 to it.

For the real factor, use [his (28), Lemmas 3.6–3.7 and Corollary 3.8](https://arxiv.org/pdf/1709.05126#page=16) on the *projectively smooth leading form* $C$, as in his proof of Theorem 3.10. An odd form has a real zero on the unit sphere; scaling a sup-norm-one zero by $1/8$ puts it in the interior of the fixed box $[-1/4,1/4]^n$, changing gradient sizes by only a constant. Formula (28) bounds the projective chart certificates by $O_n(K^{6n2^{n-2}})$. Lemmas 3.6–3.7 then give $J(C)\gg_n K^{-U_n}$ with $U_n=(2n-3)6n2^{n-2}+n-1$. Together with the finite-place bound above, choosing $P=(c_nK)^{(T_0+U_n+2+n/8)/\delta}$ makes the count greater than one for $c_n$ large. At most one counted point can map to $y=0$. This proof in $n\ge17$ uses no part of Bernert's minor-arc argument.

### A slice using only least-point theorems for $n\ge18$

There is also a proof for arbitrary compatible affine classes that does not estimate local densities. By [Bernert, Theorem 4](https://arxiv.org/pdf/2310.02039#page=3), take a primitive $P$ on $f=0$ with $|P|\ll H(f)^{132484}$. Choose an integral covector $L$ so that $L(P)\ne0$, the hyperplane section $f|_{L=0}$ is smooth, and both $L(P)$ and $L(b)$ are units modulo $m$. To see the height cost, at each $\ell\mid m$ avoid the two linear hyperplanes orthogonal to $P$ and $b$. Two proper linear subspaces do not cover a vector space, even over $\mathbb F_2$. Lift these choices by CRT to one covector class modulo $m$. Over $\mathbb Q$, the forbidden tangent hyperplanes lie in the zero set of a nonzero polynomial of degree bounded in terms of $n$ alone: in the chart $L_1\ne0$ substitute $L_1x_1=-\sum_{i>1}L_i x_i$ and take the gradient resultant of the restricted cubic after clearing $L_1^3$. Bertini gives nonvanishing at a generic hyperplane. Include the factors $L_1L(P)$ and vary each covector coordinate within its class on a grid of size one more than the degree. This gives $|L|\ll_n m$. Divide its content, a unit modulo $m$, to make $L$ primitive.

Write $c=L(P)$ and choose $U\in\mathrm{GL}_n(\mathbb Z)$ with $LU=(0,\ldots,0,1)$. Successive two-column extended gcd operations give $|U|\ll_n(1+|L|)^{O_n(1)}$. At each $\ell\mid m$ the multiple $(c/L(x_\ell))x_\ell$ lies on the slice $L(x)=c$ and reduces to $s b$, where $s=c/L(b)\bmod m$ is a unit. In the coordinates $x=U(t,c)$ take the corresponding CRT class $t=r\bmod m$, with $|r|\le m$. The polynomial
\[
                  F(w)=f\bigl(U(r+mw,c)\bigr)
\]
has an integral local zero at every prime: the prescribed scaled point at $\ell\mid m$, and $P$ elsewhere. Its leading form is the smooth hyperplane section times $m^3$, and has a nonzero real zero. Its affine hypersurface is smooth too: a singular point would have $\nabla f(x)=\lambda L$; Euler's identity would give $\lambda c=0$, hence a singular point of the original form at $x\ne0$. Its coefficients are $(2H(f)m)^{O_n(1)}$ in size. Now [van Ittersum, Theorem 1.1](https://arxiv.org/pdf/1709.05126#page=3), applies as stated in $n-1\ge17$ variables, giving a point of polynomial numerical height. The resulting $x$ reduces to $s b$. Multiplying it by a positive integer at most $m$ congruent to $s^{-1}$ gives the **exact affine** class $b$; for $m=1$ no rescaling is needed. This alternative uses neither paper's minor-arc estimates separately.

### Transfer of Bernert's estimates for $n\ge14$

**Real box.** Bernert's [Lemma 5(b), pp. 11–12](https://arxiv.org/pdf/2310.02039#page=11), either gives a nonzero integral zero $w$ of $C$ with $|w|\ll_n K^{1/(n-2)}$, or gives a real zero $w$ of that size with $\max|\nabla C(w)|\gg_n K^{-1-4/(n-2)}$. In the integral case smoothness makes one integral derivative nonzero, so the second lower bound holds in both cases. For the leading-coefficient convention in that lemma, bounded interpolation on the grid $(1,v_2,\ldots,v_n)$ supplies a primitive direction with $|C(v)|\gg_n H(C)\asymp_n H(\phi)$, extendible to a bounded unimodular basis. A further bounded unimodular shear, permutation and sign change make two positive partials comparable to the largest at $w$: add or subtract the maximal coordinate direction to another basis direction. These changes are in $z$ and preserve the integral lattice.

Center the box $z_0+[-1,1]^n$ at $z_0=c_n K^{11/3}w$ in the new coordinates. As $1/(n-2)\le1/12$, we have $|z_0|\ll_n K^{15/4}$. The two partials are $\gg_n c_n^2 K^6$ there; their variation on the box is $O_n(c_nK^{19/4})$. Taking $c_n$ large gives the bounds of his Lemma 6 on the box, with the first partial dominating all partials up to a fixed factor. The pure second derivatives required in his Lemma 3 do not vanish identically: $D_v^2 C(x)=2\nabla C(v)\cdot x$ and $C$ is smooth. Lemma 4 and the calculation in Lemma 7 now give $I(u)\gg_n K^{-8.5}$ for $u\ge1$. In particular the small *homogeneous* zero in Lemma 5(b) is useful here as a real center, without treating it as an answer to the prescribed congruence.

**Analytic range and uniformity.** By [Lemma 1 and (2.1)](https://arxiv.org/pdf/2310.02039#page=5), a smooth $C$ is $\infty$-good for $n\ge14$: the Hessian-rank-$r$ locus has dimension at most $r$, hence contains $O_{n,\epsilon}(L^{r+\epsilon})$ integral vectors in a box of radius $L$. The constant is uniform since the rank loci have bounded degree. Lemma 11, and the tail estimate in the proof of Lemma 17, give for the complete sums of the **inhomogeneous** $\phi$
\[
 |A(q)|\ll_{n,\epsilon}K^{7/3}q^{-4/3+\epsilon},\qquad
 \left|\sum_{q\le P_0}A(q)-\mathfrak S(\phi)\right|
       \ll_{n,\epsilon}K^{7/3}P_0^{-1/3+\epsilon}.
\]
Absolute convergence justifies the Euler product used above by CRT and orthogonality. Thus $P_0\ge K^{4T_0+20}$ suffices for the truncated series to have the same lower bound. This replaces the local part of Bernert's Lemma 19.

In [§5 and §§7.2–7.3](https://arxiv.org/pdf/2310.02039#page=30), the Weyl and mean-square estimates use $\infty$-goodness, coefficient upper bounds and the real box just verified; the large first partial is used in (5.9), and the bilinear rank count in (5.14). There is no other $h$-invariant input to those estimates. In the conditions (M), (I), (m) collected in §8 take
\[
 T=T_0+2,\quad a=10^6(T+100),\quad P=K^a,\quad P_0=u=P^{1/100},\quad Q=P^{7/6}.
\]
Here is the exponent check. Temporarily putting $\log_P K=\epsilon=0$, the positive margins in the powers of $P$ on the two sides of the inequalities are

| Conditions in Bernert §8 | Margins, in order |
|---|---|
| (M1), (M2), (M3), (I1) | $3-3/100,\ 1-2/100,\ 1-4/100,\ 1-2/100$ |
| (m1), (m2), (m3) | $n-3-7/3,\ 8,\ 11-7/3$ |
| (m6), (m7), (m11) | $11/9-7/6=1/18,\ 7/6-15/13=1/78,\ 7/6-12/11=5/66$ |
| (m8), (m10), (m13) | $1,\ 1/100,\ 1/100$ |

Conditions (m4), (m5), (m9), (m12) and (S1)–(S4) are absent for $\psi=\infty$. The powers of $K$ in the displayed conditions are all less than $100(T+100)$, using $|z_0|\ll_n K^{15/4}$ in (M2). Restoring $\log_P K=1/a$ costs at most $10^{-4}$ of each margin. We also have $P_0\ge K^{4T_0+20}$. Choose $\epsilon>0$ small enough for the remaining margins and for $P^{O_n(\epsilon)}(\log P)^2\le K$ for large $K$.

More explicitly, Bernert's target (7.1) in these dyadic ranges is $\Sigma(R,\varphi)\ll P^{n-3}K^{-8.5-T-\epsilon}$. Summing as in §7.2, including its $O(Q^2)$ endpoint, gives a minor contribution $\ll_n P^{n-3}K^{-8.5-T_0-1}$. On the major arcs the two errors in §§3–4 relative to $P^{n-3}K^{-8.5-T_0}$ are controlled as follows: the replacement of $\phi(Pt)/P^3$ by $C(t)$ costs at most $O_n(u^2K^{17}/P)$ **relative to the main term** (the same truncated series multiplies both); the Riemann-sum error costs $O_n(P_0^3uK^{8.5+T_0}/P)$. Both are $O_n(K^{-1})$. Thus the minor term saves at least $P^{-1/a}$ relative to the lower bound for the main term. This is a coefficient-uniform estimate at the chosen scale, not an appeal to a fixed-form $o(1)$. For bounded $K$ one may increase the fixed constant in the height bound. A solution in the dilated box satisfies $|z|\ll_n P K^{15/4}$, so $y=b+mz$ has the asserted height. The box is away from zero and $P$ can be chosen large enough that $y\ne0$.

## Why first-power residues suffice for the readouts

Use the terminal model $g$ and integer substitution $T$ from the [avoiding-point proof, §§1–3](cubic-escape-wave.md#1-reach-a-model-with-a-common-type-of-component). At each input prime choose its residue on the nonlinear component with discriminant and all normalized determinant polynomials nonzero. Such a residue exists after the stated trial division: the exceptional degree is at most $D_*=6+3\sum_j\deg E_j+3n$, and the cutoff $4(C_n+3D_*+3)^2$ uses the bounded-degree Lang–Weil constant there. The residue has a unit $t$-partial. For **every** lift $u$ of its base coordinates, each readout's norm has its exact generic valuation, as the reduced normalized norm is nonzero at the residue. On each lifted branch the readout has at least its generic valuation by the divisibility in the completed étale algebra. The sum of these lower bounds, with residue degrees, is the norm valuation. Hence each is an equality, in particular for every integral point lifting the chosen root. This works simultaneously for the coordinates of $Tx$ and all nonidentically zero readouts. Their valuations can be large without forcing any further residue digits.

One can also quantify the older deep-precision argument. For a degree-$d$ readout $E$ (include $E=X_i$), write $a=g(v)$ for the unit leading coefficient in the monic coordinate chart. If $M_E$ is its multiplication matrix, then the entries of $a^d M_E$ have coefficient $\ell^1$-norm at most
\[
          \|E\|_1 [C_n(1+\|T\|_\infty)(2+H(g))]^d=:B_E.
\]
Indeed $a$ times the companion matrix is integral of norm $O_n(H(g))$, and substitution in $E$ costs at most $(C_n(1+\|T\|_\infty))^d$. The two-row minor content of the cleared matrix is at most $2B_E^2$. A common finite middle Smith exponent $s_E$ is bounded by the valuation of that content at each input prime, so $s_E\log N\le\log(2B_E^2)$. A choice $m=N^{1+\max_E s_E}$ therefore already has polynomial bit length. The residue argument improves this to $m=N$.

Take the CRT class modulo $N$ and apply the prescribed-class result to $g$ (including the bounded unimodular monic-coordinate change if used). Mapping the zero back by $T$ gives a nonzero vector. Its coordinate valuations ensure that its content has equal valuations at the two primes, so removing that content preserves all equalities for the homogeneous $E_j$. The strict minimization steps give $\log(2+\|T\|_\infty+H(g))\ll_n\log(2H(G))+\log N$. This proves the bound at the start.

For $10\le n\le13$ the local residue and bit estimates still apply. The missing step here is a uniform global point bound on these translates. Bernert's rank-count input (2.1) with its saving of 14 fails already at the rank-zero vector in those dimensions; the [Browning–Heath-Brown existence theorem](https://arxiv.org/abs/math/0611086) by itself gives no replacement size estimate.