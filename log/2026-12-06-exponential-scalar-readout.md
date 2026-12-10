# One unavoidable compression scalar of exponential degree, at Zhang's dimension

For every $t\ge4$ there is an integer symmetric $t\times t$ matrix $H$, with entries bounded by an absolute constant, having the following property. Let $r\ge2$, put $T=H\otimes I_{r-1}$, and take the rational operator system
\[
 S=\operatorname{span}_{\mathbb C}\{I,T,\ldots,T^{t-2}\},\qquad d=t-1,\quad n=t(r-1).
\]
Every complex rank-$r$ code has the **same scalar $\mu$ for $T$**. Its degree over $\mathbb Q$ is
\[
  [\mathbb Q(\mu):\mathbb Q]=
  \begin{cases}\binom{t}{\lfloor t/2\rfloor}&t\text{ odd},\\
  \frac12\binom{t}{t/2}&t\text{ even}.\end{cases}
\]
In particular **$r=d$ gives $n=dr-1$**, and $r=d+1$ gives $n=dr$. Both parameters are unbounded. Writing out the observables takes polynomially many bits in $t$ on these two sequences. An algorithm returning the conventional dense minimal polynomial of even this one scalar, or a common finite number field in the ordinary primitive-element format for the whole projector, cannot have polynomial output size. The obstruction holds for *every* code, regardless of complex phases or the method used to find it. Each instance nevertheless has an exact polynomial-size algebraic circuit for an orthonormal frame and a certified polynomial-bit $\log(1/\epsilon)$ approximation algorithm.

## Why more than two code columns do not evade the obstruction

Choose $H$ with distinct eigenvalues $\lambda_1<\cdots<\lambda_t$ and with characteristic polynomial $f$ of Galois group $S_t$. The construction below requires no search over large integer entries. Put $c_i=1/f'(\lambda_i)$. Lagrange interpolation, taking the leading coefficient for each monomial $x^k$, gives
\[
 \sum_i c_i\lambda_i^k=0\quad(0\le k\le t-2).
\]
These $t-1$ equations have one-dimensional kernel by Vandermonde rank. The signs of $c_i$ alternate. Put $A=\{i:c_i>0\}$ and $a=\sum_{i\in A}c_i=-\sum_{i\notin A}c_i>0$.

For a code isometry $J$, let $E_i$ be the eigenspace projection of $T$ and $R_i=J^*E_iJ$. They are positive semidefinite and singular: $\operatorname{rank}E_i=r-1<r$. Write $b_i=\operatorname{tr}R_i/r$. The moments of the traceless matrices $R_i-b_iI$ vanish through degree $t-2$, hence $R_i=b_i I+c_iD$ with a single traceless Hermitian $D$. If $D=0$, singularity gives $R_i=0$ for all $i$, contradicting $\sum R_i=I$. Let $l<0<h$ be its extreme eigenvalues. Positivity *and* singularity now determine $b_i$: it is $-lc_i$ on $A$ and $-hc_i$ on the complement. Thus $1=\sum b_i=(h-l)a$, and the scalar for $T^k$ must be
\[
 \mu_k=\sum_i b_i\lambda_i^k=\frac{\sum_{i\in A}c_i\lambda_i^k}{a},\qquad 0\le k\le t-2.
\]
This deduction uses no disjoint-support ansatz. We need only $\mu=\mu_1$.

## Degree of the first moment alone

The permutations preserving the unordered bipartition $\{A,A^c\}$ fix $\mu$: taking the complement changes both numerator and denominator by a minus sign. This partition stabilizer is maximal in $S_t$. Indeed it contains all transpositions within each part. A permutation outside the stabilizer sends some part to a set meeting both parts; conjugating a transposition of that part produces a cross-part transposition. Together these generate $S_t$.

The scalar is not rational. Otherwise swapping any $i\in A$ and $j\notin A$ gives the same scalar. The denominator after the swap is a Galois conjugate of $a$, hence nonzero. Subtracting the two numerator-minus-$\mu$-times-denominator identities gives $c_i(\lambda_i-\mu)=c_j(\lambda_j-\mu)$. These quantities would be the same on all $t$ indices. Their sum vanishes by the zeroth and first moment identities, so all would be zero, impossible for distinct roots. The stabilizer of $\mu$ is therefore exactly the partition stabilizer, and its index is the claimed binomial coefficient, divided by two exactly when the parts have equal sizes. Since $\mu=\operatorname{tr}(PT)/r$, the degree bound also applies to a common field containing any algebraic projector's entries.

## The ordinary Lie moment-map closure loses these codes

Flatten a frame to $\psi=\sum_j e_j\otimes u_j$. Scalar compression of $A$ asks for $\langle\psi,(X\otimes A)\psi\rangle=0$ for every traceless Hermitian $X$; transposition on the logical factor merely permutes the tests. Including $A=I$ enforces orthogonality and equal column lengths. These would be compact moment-map equations if their anti-Hermitian generators formed the required Lie algebra. On this family taking their Lie closure changes feasibility. Indeed
\[
 [\,iX\otimes T,\,iY\otimes T^{t-2}\,]=-[X,Y]\otimes T^{t-1}.
\]
The commutators of traceless Hermitian logical matrices span all traceless anti-Hermitian matrices (use the two-by-two matrix units or $[\mathfrak{su}(r),\mathfrak{su}(r)]=\mathfrak{su}(r)$). The closure therefore includes all the missing tests on $T^{t-1}$. Powers through $t-1$ span the spectral projections by interpolation. A closure zero would make every $R_i$ scalar, hence zero by its rank bound, although they sum to identity after normalizing a nonzero $\psi$. Thus the original feasible system and the moment map for its generated compact Lie algebra give opposite answers at $n=dr-1$. This rules out that replacement, not every possible construction using invariant theory or auxiliary variables.

## A short exact frame, and its bit cost

Find real unit eigenvectors $v_i$ of $H$. For $1\le j\le r-1$ take
\[
 u_j=\sum_{i\in A}\sqrt{c_i/a}\ v_i\otimes e_j,
 \qquad u_r=\sum_{i\notin A}\sqrt{-c_i/a}\ v_i\otimes e_1.
\]
They are orthonormal. The first $r-1$ have compression diagonals equal to $\mu_k$; the last has the same diagonal by the moment identities. Their off-diagonals vanish even when $r=2$. This constructs an exact code, rather than inferring its existence from Zhang.

Represent each $\lambda_i$ by $f$ and a rational isolating interval. A normalized $v_i$ is obtained from a column of $\operatorname{adj}(\lambda_i I-H)/f'(\lambda_i)$, the rank-one orthogonal spectral projector. Pick a diagonal at least $1/t$ (or its maximum), so the column norm is at least $1/\sqrt t$. Each column calculation up to normalization uses only $\mathbb Q(\lambda_i)$; compute $a$, weights, roots and vector sums as a circuit, not by adjoining all eigenvalues to one number field. These operations take polynomial time and produce a polynomial-size exact frame representation. Root separation bounds $|\lambda_i-\lambda_j|$ below by $2^{-\mathrm{poly}(t,\log(2+\|H\|))}$, and all roots lie in the spectral norm ball. Each $|c_i|$ is therefore bounded above and below by powers of two of polynomial exponent. The nonzero same-sign sum $a$ has the same bounds, as do the nonzero weights. The adjugate is a matrix of rational-input minors of degree $t-1$, with polynomial coefficient bit lengths. Dyadic root isolation and evaluation of these formulas to $\mathrm{poly}(B)+O(\log(1/\epsilon))$ bits give a frame within $\epsilon$ in Frobenius norm, where $B$ is the explicit input length. One can tighten the tolerance by $\mathrm{poly}(r)\max_k\|T^k\|$ to guarantee compression residual $\epsilon$. The frame is exactly orthonormal in its circuit representation; for an exactly idempotent approximate output use the projector of sufficiently close dyadic columns by rational linear algebra. Inputs presented as $T$ without the displayed tensor basis are also effective: compute the distinct spectral projections as polynomials in $T$ and orthonormalize $r-1$ independent columns in each eigenspace. Pivoted rational-field linear algebra and determinant bounds give the same polynomial logarithmic precision cost.

## Bounded-entry symmetric inputs with group $S_t$

Here is a polynomial expected-time construction, including for $t$ growing. Over $\mathbb F_3$ choose an irreducible polynomial of degree $t$. Over $\mathbb F_5$ choose a squarefree product with factor degrees $(t-1,1)$. Over $\mathbb F_7$ choose degrees $(2,t-2)$ for odd $t$, or $(2,t-3,1)$ for even $t$, with distinct factors including for $t=4$. One can sample monic irreducibles in expected polynomial time by Frobenius/gcd tests: the count in degree $k$ is $k^{-1}\sum_{e\mid k}\mu(e)p^{k/e}$, giving success $\gg 1/k$; the degree $k$ itself is small enough to trial-divide. Alternatively only existence is needed for the bit lower bound.

Every chosen squarefree polynomial $g$ is the characteristic polynomial of a **symmetric** matrix over its odd prime field. On the finite étale algebra $K=\mathbb F_p[x]/g$, multiplication by $x$ is self-adjoint for $G_b(u,v)=\operatorname{Tr}_{K/\mathbb F_p}(buv)$. The trace pairing is nondegenerate by separability. Changing the unit $b$ multiplies the determinant by its norm, which is onto $\mathbb F_p^\times$ on this product of finite fields. Pick $b$ making the determinant a nonzero square; uniform sampling has constant success since there are at most three factors. Such a symmetric pairing has an orthonormal basis: diagonalize, scale the square entries to one, and pair the nonsquares after scaling them to the same $\nu$. For a pair choose $a^2+c^2=1/\nu$; the sets of squares and of $1/\nu$ minus a square intersect by counting. The columns $(a,c),(-c,a)$ convert the pair to two units. Here $p\le7$. The multiplication matrix in this basis is symmetric.

Apply entrywise CRT to the three symmetric matrices, taking entries between $0$ and $104$, to obtain $H$. Its monic integer characteristic polynomial reduces to the three chosen polynomials. Each reduction is squarefree, so Frobenius at that prime acts on the distinct roots with cycles of the indicated factor degrees (the discriminant is a unit there). Irreducibility at $3$ gives transitivity. The $(t-1)$-cycle fixing one root at $5$ now gives two-transitivity. At $7$ an odd power of the element fixing all its odd-length cycles is a single transposition. Two-transitivity transports it to every pair, hence the Galois group is $S_t$. Real symmetry gives real roots, and squarefree reduction gives distinctness.

## Separate algebraic numbers do not suffice either

There is a second, polynomial-bit family on which some **individual entry** of every algebraic rank-$r$ projector, and some individual coordinate of every algebraic unit codeword, have exponential degree. This is stronger than the large degree of the sum $\operatorname{tr}(PT)/r$. Use $t=2k$ for odd $k\ge3$, the same three small-prime congruences, and a fourth, explicit congruence. Write $M_0=\binom{2k}{k}/2$. We will make the $M_0$ different conjugates of $\mu$ **linearly independent over $\mathbb Q$**.

Take a prime $p>4k2^k$ with $O(k+\log k)$ bits (sample in a dyadic interval and test primality). Put $b_i=i$ and $w_i=2^{i-1}$ for $1\le i<k$, $w_k=2^{k-1}-1$. For each $i$ take the two residues
\[
 x_{i,-}=b_i,\qquad x_{i,+}=b_i+p h_i,\qquad
 h_i=\left(w_i\prod_{j\ne i}(b_i-b_j)^2\right)^{-1}\pmod p.
\]
In addition to the three congruences above, impose $H\equiv\operatorname{diag}(x_{1,-},x_{1,+},\ldots,x_{k,-},x_{k,+})\bmod p^3$. CRT entries now need $O(k+\log k)$ bits. The group is still $S_t$. At each of the $2k$ displayed lifts the characteristic polynomial is zero modulo $p^3$ and its derivative has valuation one. The strong Hensel lemma gives an actual root congruent to that lift modulo $p^2$. The $2k$ classes are distinct modulo $p^2$, so fix this splitting-field embedding in $\mathbb Q_p$ and label the roots accordingly. For $c_{i,\pm}=1/f'(\lambda_{i,\pm})$ this gives
\[
 p c_{i,+}\equiv w_i,\qquad p c_{i,-}\equiv-w_i\pmod p.
\]

For any $k$-element subset $U$ define $S_U=\sum_U c_j$ and $N_U=\sum_U c_j\lambda_j$. None of the $S_U$ vanish: they are Galois conjugates of the positive denominator at the chosen real embedding. To compute $p S_U\bmod p$ give pair $i$ the coefficient $z_i=1$ for a positive-only selection, $-1$ for negative only, and zero for both or neither (the signs here label the two $p$-adic lifts). Then $pS_U\equiv\sum z_iw_i$. At least one $z_i$ is nonzero since $k$ is odd. The only vanishing patterns are $(1,\ldots,1,-1)$ and its negative: the sum is smaller than $p$ in absolute value, the first $k-1$ powers are superincreasing, and their sum is exactly $w_k$. These give one *unordered* complementary pair $U_*,U_*^c$. For $U_*$,
\[
 pN_{U_*}\equiv\sum_{i<k} w_i(b_i-b_k)\not\equiv0\pmod p,
\]
since the integer is negative of absolute value less than $p$. Exactly one of the $M_0$ conjugates $N_U/S_U$ therefore has negative valuation at this embedding. All the others are integral there.

Suppose there were a nonzero rational linear relation among the conjugates. Clear denominators and take primitive integer coefficients. One coefficient is a $p$-unit; send its term to the unique pole by a Galois permutation. In the permuted relation this term has negative valuation and all other terms are integral, a contradiction. This proves the asserted linear independence.

For algebraic numbers $\theta_1,\ldots,\theta_l$, the $\mathbb Q$-linear span of the conjugates of any rational linear combination has dimension at most $\sum_j [\mathbb Q(\theta_j):\mathbb Q]$: work in a common normal closure and span the conjugates of each summand separately. Thus some entry of every algebraic projector has degree at least $M_0/n^2$, by $\mu=\operatorname{tr}(PT)/r$. If an algebraic unit codeword $u$ has all coordinates of degree at most $D$, then each $\bar u_i u_j$ has degree at most $D^2$. From $\mu=u^*Tu$ we get $M_0\le n^2D^2$. For separate real/imaginary coordinate encodings use the same argument with at most $2n^2$ real products. At $r=d=2k-1$ these are exponential lower bounds in $d$, with polynomial-size explicit inputs at $n=dr-1$. In particular allowing a separate dense minimal polynomial for each frame coordinate does not rescue exact polynomial time in that format. The statement concerns a projector or normalized frame, not an arbitrary unnormalized basis represented by a circuit.

## Beyond the power family: a rank-two linear algorithm

Let $A_0=I,A_1,\ldots,A_{d-1}$ be rational Hermitian. Suppose their commutant contains a Hermitian $H$ with at least $d+1$ distinct eigenvalues. Then rank two is computable in expected polynomial bit time in the circuit format above and in polynomial bit time per successful sample to logarithmic precision. This includes **all commuting systems at their sharp threshold $n>d$**: their commutant contains a Hermitian matrix with simple spectrum in a simultaneous eigenbasis. The test also covers noncommuting systems with enough mutually reducing summands.

Find a rational Hermitian basis of the commutant by linear algebra over the real and imaginary parts. For a random integer combination $H$ of that basis the condition of at least $d+1$ eigenvalues can be tested by $\det(\operatorname{tr}H^{a+b})_{0\le a,b\le d}\ne0$. It is the Gram determinant of powers of a Hermitian matrix and has degree $d(d+1)$. Under the premise this polynomial is nonzero, so a grid of more than $2d(d+1)$ values per coefficient gives success probability at least one half by Schwartz–Zippel (sample a point, not the whole grid). Choose a rational $e$ so $e,He,\ldots,H^d e$ are independent. One may try $(1,z,\ldots,z^{n-1})^t$ at consecutive integers: for each nonzero eigenspace projection the vanishing of its product with this column excludes at most $n-1$ values, and there are at most $n$ eigenspaces. Test Krylov rank.

Solve the $d$ homogeneous **rational linear equations**
\[
       e^*A_i g(H)e=0\quad(0\le i<d),\qquad\deg g\le d,
\]
for a nonzero real rational polynomial $g$. The coefficients are real because $H$ commutes with each $A_i$; Krylov independence gives $g(H)e\ne0$. Set $u=\sqrt{g(H)_+}\,e$ and $v=\sqrt{(-g(H))_+}\,e$, where positive part is spectral. Their norms agree and are nonzero by the identity equation. The two spectral supports reduce all the observables, so all cross terms vanish. Also $u^*A_i u-v^*A_i v=e^*A_i g(H)e=0$. Normalize to get the frame. Isolate the distinct eigenvalues of $H$ by its squarefree characteristic polynomial; compute the spectral projectors, e.g. by $f_{\rm sf}(x)/((x-\lambda)f_{\rm sf}'(\lambda))$ evaluated at $H$. Sign-test $g(\lambda)$ separately in each root field. Root separation and field-element height bounds bound every nonzero $g(\lambda)$ and every nonzero component of $E_\lambda e$ away from zero by $2^{-\mathrm{poly}(B)}$. The common norm is a positive sum before square rooting, so no comparison of a difference of large sums of radicals is needed. This specifies a polynomial-size circuit and a polynomial-$\log(1/\epsilon)$ bit algorithm even for nonsplit rational commuting tuples. A scalar commutant on an irreducible dense input fails the hypothesis.

[Exact finite controls for the CRT family, the degree of the *first* moment and the commutant algorithm](../checks/exponential_scalar_readout.py). The field-degree obstruction is not hardness of numerical approximation or of integer factoring.
