# What survives projectivizing the orbit resultant

A marked resultant jet returns the isolated divisor, and three field elements suffice to merge *already evaluated* jets across either axis of an orbit rectangle. The ordinary first subresultant does not have this Leibniz law. Even the entire unmarked translation resultant can be identical for two different isolated divisors of the same integer.

There are obstructions on both sides of the promise. Off the collision locus, just two cofactor sites suffice to recover a relative Pochhammer product from the projective subresultant, and logarithmically many such queries compute a modular factorial. On genuine singleton inputs, a single low-degree rational function of the target product cannot act as the extractor: examples on balanced semiprimes require degree nearly the product of the two orbit lengths. Neither result is an arithmetic-circuit time lower bound. I found no new sub-square-root orbit evaluation or polynomial-time factorer.

## Isolation and the field

Let $D$ count *integers* dividing $N$ in $[2,\lfloor\sqrt N\rfloor]$, without multiplicity. Include the square root if it is integral. At the correct dyadic guess $D\le d<2D$, sample a prime $r$ uniformly in $[R,2R]$, $R=Cnd$, then sample a uniform residue $u$. A difference of two candidates has at most $n\log 2/\log R$ distinct prime divisors in this interval. There are $\gg R/\log R$ primes there for large $R$, by the prime number theorem. A union bound for **one fixed divisor** against the other $D-1$ divisors gives collision probability $O(nD/R)$. With $C$ sufficiently large the expected number of isolated divisors is at least $D/2$. Hence the unconditional probability of choosing a singleton bucket on this scale is at least $D/(4R)=\Omega(1/n)$. Simultaneous injectivity is unnecessary. Try all $O(n)$ scales; choosing just one uniformly costs another factor $O(n)$. Uniform integer sampling with primality testing and a polynomial cutoff costs at most a constant in success probability. Handle finitely many small bounds directly.

The first term of the bucket is $A=2+((u-2)\bmod r)$; intersect $A+r\mathbb Z_{\ge0}$ with the stated integer interval. Skip empty buckets. For nonempty $I$ one public choice is $J=[\lceil N/\max I\rceil,\lfloor N/\min I\rfloor]\cap\mathbb Z$. Pick a prime $\ell>\max(N,\max I\max J)$ by the same prime sampler. Thus $ab=N\bmod\ell$ iff $ab=N$ for every pair tested. All roots on either side are simple: the $a$ are distinct, and $b\mapsto N/b$ is injective in the field. Testing a lifted answer for membership and exact divisibility needs no oracle for empty buckets.

## The two minors and the failure of the proposed split

Work over $K=\mathbb F_\ell$. Write $m=|I|$, $s=|J|$, $y_b=N/b$, $\beta=\prod b$, $P=\prod_a(T-a)$, $Q=\beta\prod_b(T-y_b)$ and $q_a=Q(a)$. Use descending powers, Sylvester rows for $P$ first. For $k=1$ take the top $s-1$ multiples of $P$ and $m-1$ of $Q$ starting in degree $m+s-2$; the last retained column is respectively the coefficient of $T$ or $1$. This includes the one-sided degree-one endpoints if $m+s>2$. If $m=s=1$, the usual first minor is not defined; test the one pair directly.

Put $\Delta_a=\prod_{x\ne a}(x-a)=(-1)^{m-1}P'(a)$ and $H_a=\prod_{x\ne a}q_x$. The exact answer, with all leading coefficients, is
\[
 S(T)=\operatorname{Sres}_1(P,Q)=\sum_{a\in I}\frac{H_a}{\Delta_a}(T-a),\qquad
 \rho=-c_0/c_1=\frac{\sum_a aH_a/\Delta_a}{\sum_a H_a/\Delta_a}.
\]
Here $H_a=\beta^{m-1}\prod_{x\ne a,b}(x-y_b)$. Use homogeneous coordinates when $c_1=0$; a nonzero constant and the zero polynomial are different outcomes.

For $m=1,s\ge2$ the shifted rows of the monic linear $P$ give $S=P$ directly. Assume $m\ge2$ in the matrix derivation.

Proof: eliminate the monic $P$ rows. What remains is the coefficient matrix of $T^{m-2}Q,\ldots,Q$ reduced modulo $P$. In the evaluation basis this matrix factors as a truncated Vandermonde, $\operatorname{diag}(q_a)$, and an inverse Vandermonde. Cauchy–Binet makes each required minor a sum of squarefree monomials $H_a$. To find one coefficient set $q_a=0$ and the other evaluations to nonzero values, using interpolation independently of the nominal degree of $Q$. Every remaining row is divisible by $T-a$. Dividing these rows by $T-a$ gives the multiplication matrix of $(Q\bmod P)/(T-a)$ modulo $P/(T-a)$, with determinant $\prod_{x\ne a}q_x/(x-a)$. Restoring $T-a$ has a unit-triangular effect on the leading columns and gives the displayed linear polynomial. This argument determines the polynomial identity before specialization, including multiple zeros.

There is also a literal Bézout-matrix check. Let $B$ represent $(P(X)\bar Q(Y)-P(Y)\bar Q(X))/(X-Y)$ in increasing powers, $\bar Q=Q\bmod P$. With $V_{ai}=a^i$ one has $VBV^t=\operatorname{diag}(P'(a)q_a)$. Thus $\det B=(-1)^{m(m-1)/2}\prod q_a$. For $m\ge2$, $(\operatorname{adj}(B)_{00},\operatorname{adj}(B)_{10})=(-1)^{m(m-1)/2+m-1}(c_1,-c_0)$, first by inversion and then by polynomial identity. At a singleton the whole adjugate is a nonzero scalar multiple of $(1,a^*,\ldots)(1,a^*,\ldots)^t$. Its rank one describes the *output*, not the cost of computing an entry.

At a unique common root $\alpha$, only its summand survives. With $P_*=P/(T-\alpha)$ and $Q_*=Q/(T-\alpha)$,
\[
 S(T)=\operatorname{Res}(P_*,Q_*)(T-\alpha).
\]
At two or more hits $S=0$. With $P=P_1P_2$ and $\alpha$ in $P_1$, the scale from $S(P_1,Q)$ to $S(P,Q)$ is exactly
\[
 \operatorname{Res}(P_2,Q_*)=\frac{R_2}{\prod_{x\in I_2}(x-\alpha)},\qquad R_i=\operatorname{Res}(P_i,Q).
\]
The denominator is not a leading coefficient. If $Q=Q_1Q_2$ and $\alpha$ belongs to $Q_1$, the scale from $S(P,Q_1)$ is $\operatorname{Res}(P_*,Q_2)=\operatorname{Res}(P,Q_2)/Q_2(\alpha)$. With both splits and the hit in block $(1,1)$ the three additional factors are $\operatorname{Res}(P_1/(T-\alpha),Q_2)$, $\operatorname{Res}(P_2,Q_1/(T-\alpha))$ and $\operatorname{Res}(P_2,Q_2)$.

Projectively $R_2 S_1+R_1 S_2$ selects the correct child at a singleton. In general the $a$-summands of $R_2 S_1$ must each be divided by a *different* $\prod_{x\in I_2}(x-a)$, and likewise on the other child. Along the $Q$ split the two $H_a$ arrays multiply pointwise before summation. There is not even an arbitrary scalar linear-combination identity valid on all inputs. Take $N=765$, $I_1=(20,22)$, $I_2=(24,26)$, $J=(34,45)$. The monic cofactor polynomial has roots $45/2,17$. For each child $Q-\beta P_i$ is proportional to $T-23$. Both child resultants are nonzero. But $P_1P_2\bmod (Q/\beta)$ is a nonzero scalar times the remainder of $(T-23)^2$, whose value at 23 is $-(23-45/2)(23-17)=-3$. For a quadratic $Q$ the full subresultant is proportional to this remainder. So the parent lies outside the span of the children even on two progressions. The script gives the actual minors modulo 65537.

## Which jet recovers the root?

For a test polynomial $h$, the additive first variation is
\[
 D_h=[e]\operatorname{Res}(P,Q+eh)=\sum_a h(a)H_a.
\]
At a singleton, $D_1=H_\alpha\ne0$, $D_T=\alpha H_\alpha$; their ratio $\eta=D_T/D_1$ is exactly $\alpha$. In particular $D_1=\Delta_\alpha c_1$. These perturbed resultants do not give the projective subresultant off the singleton locus. One genuine single-variable computation packages both coefficients without cross terms:
\[
 \operatorname{Res}(P,Q+e^2+e^3 T)\equiv R+e^2D_1+e^3D_T\pmod{e^4}.
\]
Equivalently the coefficient of $e$ in $\operatorname{Res}(P,Q+e(T-X))$ is $D_T-XD_1$. A lone $D_T$ omits its normalization. In $\operatorname{Res}(P,Q(T+z)+wT)$ the $z,w$ derivatives at a singleton are $Q'(\alpha)D_1,\alpha D_1$, not $D_1,\alpha D_1$.

Across disjoint $I$ blocks, $(R,D_1,D_T)$ multiplies by the usual first-jet product rule. For a split on **either axis**, use the pairwise-marked product
\[
 G(z,w)=\prod_{a,b}(ab-N+z+wa).
\]
Its constant term and two derivatives obey $(R,U,V)(S,Z,W)=(RS,US+RZ,VS+RW)$. At a singleton $V/U=\alpha$. The first coordinate retains the zero test even after projectivizing. A unit sibling's derivative drops out at a singleton parent; selecting the nonunit child still requires information about the child blocks.

For the unmarked shift $F(z)=\prod_{a,b}(ab-N+bz)$, write $b^*=N/\alpha$ and $C=\prod_{(a,b)\ne(\alpha,b^*)}(ab-N)$. Then
\[
 F'(0)=b^*C,\qquad [z^2]F=F'(0)\sum_{(a,b)\ne(\alpha,b^*)}\frac b{ab-N}.
\]
The second coefficient sums *other* pairs. Replacing the shift by a dilation gives the useful *different* derivative $[z]\operatorname{Res}(P,Q((1+z)T))=\alpha F'(0)$.

In fact no function of $N,\ell$ and the unmarked polynomial $F$ alone always returns the indicated singleton. Set $N=1110$, $\ell=40559$, take the entire buckets $I=2+5[0,6]$ and $I'=3+5[0,6]$, and take $J=(222,555)$ and $J'=(185,370)$ respectively. The only divisors in the two buckets are 2 and 3. Both $I$ and the cofactor root set $\{2,5\}$ translate by one to get the second instance, so all pairwise differences agree. The ratio of the two leading factors is $(9/5)^7=1\bmod40559$. The two degree-14 polynomials are identical, with initial coefficients $(0,32845,33092)$. The public intervals distinguish the inputs; this refutes extraction from the pure jet, not the use of interval data in an algorithm.

## Exact transfers and their cost

For the length-$m$ product starting at $A$ with step $r$, the one-step shift ratio is $(T-A+r)/(T-A-(m-1)r)$, and $P_{2m}(T)=P_m(T)P_m(T-mr)$. In the reciprocal chart $Y=N/T$, $Q(T)/(-T)^s=\prod_b(Y-b)$ has the same law at the cofactor step. The second factor at a doubling asks for a *different evaluation*.

For fixed $J$, put $H(T)=Q(T)/\beta$ and $w_b(m)=\prod_{c\ne b}P_m(y_c)$. Interchanging the two polynomials in the minor formula yields
\[
 S_m(T)=(-1)^{m(s-1)}\beta^{m-1}\sum_b\frac{w_b(m)}{H'(y_b)}(T-y_b),\quad
 w_b(m+1)=w_b(m)\prod_{c\ne b}(y_c-A-mr).
\]
This is an exact width-$s$ diagonal transfer, including hits. With no hit, one may drop the common factor and update each channel by $1/(y_b-A-mr)$. Holonomicity for *fixed* $s$ does not give a polylogarithmic jump with growing $s$. For two sites the relative product $t_m=P_m(y)/P_m(z)$ obeys the genuine order-one hypergeometric rule $t_{m+1}=t_m(y-A-mr)/(z-A-mr)$. The projective root obeys its Möbius conjugate. Thus a short recurrence can coexist with a long product. If $s$ itself is small and only promised extraction matters, just try all $b\in J$.

There is a sharp linear interface calculation even with contiguous, not arbitrary, inputs. Fix a seam $A$ and take $h$ sites to its left and $t$ to its right, for $1\le h,t\le s$. Avoid $y_b$ on these sites. Write $P^-_h$ and $P^+_t$ for their respective monic products. Up to invertible row/column scalings, the matrix of the actual $c_1(h,t)$ is
\[
  (1/P^-_h(y_b))_{h,b}\;\operatorname{diag}(1/H'(y_b))\;(1/P^+_t(y_b))_{t,b}^{\mathsf T}.
\]
Both outside matrices are invertible. Multiply column $b$ by the longest product on its side. The remaining entries are monic polynomials of degrees $s-1,s-2,\ldots,0$ evaluated at the $s$ distinct $y_b$. This is a triangular basis change of a Vandermonde. The rank is exactly $s$. The $c_0$ table also has rank $s$ since its diagonal has the additional nonzero factors $-y_b$. No bilinear separated representation of these minors over that seam uses fewer than $s$ channels. This does not prove a rank lower bound for *every* representation of a quotient. The normalized quotients' seam ranks in the transcript are finite measurements.

A related loss of information occurs if one keeps just the current projective root of a generic prefix. Let $v_b=w_b/H'(y_b)$ and $\sum v_b\ne0$. Appending a variable site $x$ gives
\[
 \rho_{\rm next}(x)=x+\frac{\sum_b v_b}{\sum_b v_b/(y_b-x)}.
\]
The rational function $1/(\rho_{\rm next}(x)-x)$ determines *all* the normalized $v_b$ by its partial fractions. This is a statement about generic continuation data; a family of AP prefixes has only a few input parameters and is not an arbitrary $s$-tuple.

## Relative factorials remain in the projective answer

With two distinct roots $y,z$ of $Q$, pivot on its rows to get $S=(-1)^{m-1}\beta^{m-1}(P\bmod ((T-y)(T-z)))$. In particular
\[
 \rho=\frac{zP(y)-yP(z)}{P(y)-P(z)},\qquad [S(y):S(z)]=[P(y):P(z)].
\]
This continues across a root at infinity of the linear form. It packages a **relative** Pochhammer product, without its common scalar.

A black box giving the correct projective minor also on *coprime* rectangles computes modular factorials in the following range. For each $k$ take $I=\{2,4,\ldots,2k\}$, $y=2(k+1)$, $z=2(2k+1)$, $N=yz$, $J=\{y,z\}$. These are valid progression blocks and $\max I<\sqrt N$. No pair hits. For any prime $\ell>N$, $S(z)/S(y)=P(z)/P(y)=\binom{2k}{k}\bmod\ell$. Recursing $t\mapsto k=\lfloor t/2\rfloor$ gives $(2k)!=\binom{2k}{k}(k!)^2$ and one more public factor for odd $t$. There are $O(\log t)$ queries; it suffices that $\ell>4(\lfloor t/2\rfloor+1)(2\lfloor t/2\rfloor+1)$. No tiny-prime or equal-degree exception is needed. This reduction is *not* from factorials to a singleton-only oracle: all its queries are off promise. Classical baby-step/giant-step factorial evaluation costs $\widetilde O(\sqrt t)$ field operations; [Bostan–Yurkevich, introduction](../papers/bostan-yurkevich-q-factorial.pdf#page=3) distinguishes the ordinary and $q$-holonomic bounds. A matching unrestricted lower bound is not known here, nor is this automatically an upper bound for a rectangle with two growing dimensions.

Two exact degree/rank witnesses:

* Set $y=X/b,z=X/c$. If $bI,cI$ are disjoint modulo $\ell$, $P(X/b)/P(X/c)$ is reduced of degree $m$. Its strictly proper part at infinity has $m$ simple poles $t_i=ca_i$ with nonzero residues $v_i$. Its Laurent sequence is $s_k=\sum_i v_i t_i^k$, starting at the coefficient of $X^{-1}$. Its Hankel rank is $m$. For $\ell\equiv3\bmod4$ and $t_i$ pairwise distinct up to sign, the binary sections $(s_{2^e k+j})_k$, $0\le j<m\le2^e$, have rank exactly $m$ at that level. Their first $m$ columns factor through Vandermondes on $t_i$ and $t_i^{2^e}$; the latter are distinct because the power map has kernel $\{1,-1\}$. The characteristic-$\ell$ sections give the same fixed-level rank without a sign hypothesis. This is a projective **invariant obtained by evaluating the linear form at both roots**, not a claim that arbitrary nonlinear postprocessing preserves linear rank.
* For just one cofactor, $Q=b(T-y)$, the *additive jet* quotient is $\eta(y)=y-mP(y)/P'(y)$. This follows from $\sum_a1/(a-y)=-P'(y)/P(y)$ and extends rationally. $P$ is squarefree and $\ell>m$, so its reduced denominator is exactly $P'$ of degree $m-1$. Its strictly proper Laurent tail has Hankel rank $m-1$: for a reduced proper $U/V$ the coefficients satisfy the recurrence from $V$, and any shorter recurrence valid from the start would give a smaller annihilating denominator in the variable at infinity. This statement includes a pole at zero by counting the initial transient. The one-cofactor *subresultant* is proportional to $T-y$ for $m\ge2$; the two ratios are not interchangeable away from hits.

## Degree obstructions *on* the promise

The model in this section is one field-rational expression $U(X)/V(X)$ in the target integer $X=N\bmod\ell$, for fixed public blocks and field. Both degrees are bounded by $d$. Coefficients may depend arbitrarily on those blocks. Correctness is required only at the indicated unique hits. Integer division, a change of block depending on $N$, many algebraic branches or a high-degree straight-line program are not bounded by this model.

**Sharp two-cofactor bound.** Let $A$ have $m\ge2$ distinct nonzero points. Let $b,c$ be distinct nonzero cofactors with disjoint product sets $bA,cA$. On these $2m$ promised points require $U(ta)=aV(ta)$ for $t=b,c$. Put $F_t(X)=\prod_{a\in A}(X-ta)$. At $d\le m-1$, $tU-XV$ is a multiple $\lambda_t F_t$; both multipliers equal the coefficient of $X^m$ in $-XV$. If this is zero the two identities force $U=V=0$. Otherwise their constant terms require $F_b(0)/b=F_c(0)/c$, i.e. $b^{m-1}=c^{m-1}$. Thus in the usual case no nonzero pair of degree $<m$ even satisfies the homogeneous constraints. The displayed two-root formula attains $d=m$: after inserting $y=X/b,z=X/c$, cancel the factor $X$ in $P(X/b)-P(X/c)$ against the numerator; at the prescribed points the denominator is nonzero. In the exceptional case the two monic $F$ identities with multiplier 1 give $U=(F_b-F_c)/(b-c)$, $V=(bU-F_b)/X$, a degree-$m-1$ pair with no base point on the grid; degree $<m-1$ would force both multipliers zero. Taking $A$ in a short multiplicative interval and $b,c$ larger primes makes these genuine sole divisors in $A$.

**A nearly quadratic bound on balanced semiprimes.** There are length-$M$ progression blocks on both axes, of polynomial height in $M$, and an admissible prime $\ell$ of polynomial height, for which any single rational extractor valid on all singleton targets has $d=\Omega(M^2/\log^2 M)$. The test inputs for this statement are globally unique on the small-factor side, not just in one rectangle.

Here is the elementary interpolation argument. Over the reals take $v$ disjoint intervals, each containing $u\ge2$ distinct targets; prescribe a different constant value on each interval's targets. Any nonzero polynomial pair $(E,F)$ of maximum degree $D$ satisfying the homogeneous value equations has $3D-2\ge v(u-1)$ for $v\ge2$. Remove their gcd of degree $h$; at most $h$ test points are lost. If the reduced function is nonconstant, there are at least $v(u-1)-h$ disjoint open gaps between consecutive retained targets with equal endpoint values. Each contains a real pole or, by Rolle's theorem, a zero of $E_0'F_0-E_0F_0'$. There are at most $(D-h)+(2(D-h)-2)$ of these. If the reduced pair is constant, at least $(v-1)u$ common zeros are needed (or every target if the denominator is identically zero); that gives the claimed bound as well. In particular the conclusion concerns the rank of a *homogeneous* integer interpolation matrix, not just rational answers with good denominators.

For a realization put $H=M^4$, take a prime $r\asymp\log M$, and partition $[H,2H]$ into blocks of $rM$ consecutive integers and then residue classes mod $r$. By the prime number theorem some length-$M$ progression $I$ contains $u\gg M/\log M$ primes $a_i$. In $[8H,16H]$ do the same with step $s_0=16rM$: some length-$M$ progression $J$ has $v\gg M/\log M$ primes $b_j$. Discarding one partial block at each end costs $O(s_0 M)$ integers, negligible even against $H/\log H$. Each $X=a_i b_j$ is a balanced semiprime, $\max I\le\sqrt X<\min J$, and only $a_i$ divides $X$ in $I$. The $b_j$-clusters $[b_j\min a_i,b_j\max a_i]$ are disjoint: a gap in $b_j$ contributes at least $s_0 H$, exceeding $16H(r(M-1))$. If $U/V$ returns $a_i$, the pair $(XV,U)$ of degree at most $d+1$ returns the constant $b_j$ in each cluster. The preceding lemma gives $3(d+1)-2\ge v(u-1)$.

To transfer the lower bound to a public finite field, take an excluded degree $d$ a sufficiently small constant times $M^2/\log^2 M$. The integer matrix with rows $(X^k,-a_i X^k)_{0\le k\le d}$ has full column rank over $\mathbb R$. Some maximal minor $\delta$ is a nonzero integer with $\log|\delta|=O(M^4\log M)$ by Hadamard's bound. All but $O(M^4)$ primes of $[100H^2,200H^2]$ avoid $\delta$; the interval contains $\gg H^2/\log H$ primes. These primes exceed every product. Over each good field the same rank obstruction holds on the same honest singleton inputs. The step in $J$ is part of this construction; the theorem does not assert that every canonical covering interval realizes this example.

**A contiguous cofactor interval.** There is a related finite-field argument with $|I|=M$, $J$ a single ordinary interval of length $O(M\log M)$, and lower bound $d\ge M(M-1)/2$ on some honest inputs. Here the isolated divisors need not be prime. Fix $M\ge2$, $H=M^6$ (sufficiently large), a prime $\ell\in[100H^2,200H^2]$, and $M$ distinct cofactor primes $b_j$ in a single interval of length $O(M\log M)$ in $[8H,16H]$. Such an interval exists by partitioning and the prime number theorem. First use the symbolic progression $a_i=1+it$, $0\le i<M$, over $K(t)$.

Suppose a nonzero pair of degrees at most $d<M(M-1)/2$ solves the homogeneous extraction equations at all $X=b_j(1+it)$. Clear its $t$-denominators and remove a common power of $t$ so that the specialization $(U_0,V_0)$ at zero is nonzero. For each $j$ the monic product $\prod_i(X-b_j(1+it))$ divides $XV-b_jU$ over $K[t][X]$ by monic division. Thus $(X-b_j)^M$ divides $XV_0-b_jU_0$. The Wronskian $(XV_0)'U_0-XV_0U_0'$ has degree at most $2d$ and vanishes to order at least $M-1$ at each $b_j$. It is zero. A nonconstant rational function of degree less than $\ell$ has nonzero derivative in characteristic $\ell$, so $XV_0/U_0$ is constant if $U_0\ne0$. The wrong constant at $M-1$ or more nodes forces $\deg U_0\ge M(M-1)$. If $U_0=0$, all the node powers divide $XV_0$ and $b_j\ne0$. Both alternatives contradict the assumed degree.

Some maximal interpolation minor is therefore a nonzero polynomial in $t$ of degree at most $(2d+2)(d+1)=O(M^4)$. Use the largest excluded integer $d$ to cover the smaller ones. Choose a prime step $r\asymp\log M$ (a fixed positive step also works) and specialize $t=r/A_0$ with $H\le A_0\le2H$. These give more distinct field values than the minor has roots. Rescaling the target and the output by $A_0$ gives the actual integer progression $I=A_0+r[0,M-1]$. Its largest point is less than twice its smallest and is below every $b_j$. For $N=ab_j$, any other divisor $a'\in I$ would divide $a$, which is impossible. Also $\max I\le\sqrt N$. Thus public $J$ covers the unique cofactor for each of these inputs. This obstruction applies to the shifted blocks a uniform doubling method would evaluate. It is not a statement about a rational function with $N$-dependent branch tests.

## Pinned multiplication and the remaining algorithmic question

For an odd pinned $N$, exposing only the low $k$ bits gives the partial relation $xy=N\bmod 2^k$. On odd residue classes its matrix is the permutation $y=Nx^{-1}$, of rank $2^{k-1}$ over **every** field. A step-$r$ block of length at least $2^k$ for odd $r$ realizes every residue; the same holds on a sufficiently long contiguous cofactor interval. These statements remain true when the completed rectangular relation has a single nonzero entry. For $1009\cdot1013$, $r=3,u=1$ the script computes ranks through 128 while the sole full witness is 1009. This is a specified low-product-bit cut, not a lower bound on all contractions of a Fourier multiplication network.

[Shunia, Theorems 1–3 and Lemma 4](../papers/shunia-subexponential.pdf#page=3), and the [repo's transfer note](../papers/shunia-subexponential.md), distinguish parsimony from contraction width. Full factorization as stated there, followed by enumerating $\tau(N)=2^{O(n/\log n)}$ divisors, does recover the promised answer in $2^{O(n/\sqrt{\log n})}$ without forming any Pochhammer product. This already beats $\sqrt L$ when $L=2^{\Theta(n)}$, including the correct hash scale asymptotically ($D\le\tau(N)$). It is not a new orbit algorithm. Nor does a polynomial-time factorer by itself justify enumerating all divisors in polynomial time.

The explicit obstructions concern low-degree formulas, linear sections, the unmarked shift, and linear interfaces. Degree $M^2$ can in principle be reached by $O(\log M)$ multiplications, and the final zero-status/unique-witness state itself needs few bits. No unconditional $\Omega(\sqrt L)$ time bound, or exclusion of arbitrary Padé, branching-program or nonlinear algorithms, follows. A useful positive result would have to compute a marked collision or select a nonempty child from its *public endpoints* on the promised integer inputs, rather than evaluating both child products or extrapolating a bounded-order linear representation from the final nullity.

## Finite checks (not asymptotic proofs)

Run `python3 checks/subresultant_orbit_doubling.py`; [standalone source](../checks/subresultant_orbit_doubling.py). `00` denotes the zero projective pair. The full-cover cases use $\ell=1000000007$; the three small dyadic fixtures use 65537. `eta` is the additive-jet quotient, `rho` the subresultant quotient. For the large prefix tests $I_L=2+[0,L-1]$, $J=[65533,65545]$. None of these prefixes hits; after a singleton arrives, both quotients are identically its label until another hit and such a tail would be a misleading recurrence test. The dense tests use $L=1,\ldots,96$, the dyadic tests $L=2^k$, $0\le k\le14$. The polynomial-shift matrix has columns $x^i f_{j+k}$, $0\le j\le o$, $0\le i\le d$, with $x=L$ in the dense test and $x=k$ or $2^k$ in the dyadic test. Full rank excludes just the stated homogeneous recurrence ansatz. The Hankel tests similarly bound constant-recurrence/Padé order on the sampled data. The two hostile prime/composite controls have the same ranks.

Exact stdout:

```text
Python 3.14.8
N r:u D m s hits Rzero Sroot Jroot
3127 3:2 1 18 1505 [53] 1 53 53
10403 5:1 1 20 1631 [101] 1 101 101
10007 5:1 0 19 1563 [] 0 160496690 598898042
105 3:1 3 3 16 [7] 1 7 7
1155 11:4 7 3 244 [15] 1 15 15
1155 3:0 7 11 351 [3, 15, 21, 33] 1 00 00
121 3:2 1 4 50 [11] 1 11 11
hash N D R primes min-singletons mean-success-ppm (C=4)
3127 1 48 9 1 14540
10403 1 56 13 1 12340
105 3 112 19 3 18522
1155 7 352 56 7 13864
121 1 28 7 1 25936
direct Sylvester/jet comparisons 113
direct Bezout adjugate comparisons 90
split counterexample mod 65537 R1,S1,R2,S2,S,S(23): 47622 (3825, 43099) 64094 (16065, 23727) (3277, 16885) 26719
identical shift polynomials N=1110 ell=40559 roots=2,3 degree and first coefficients: 14 [0, 32845, 33092]
dyadic N=3127L=[1, 2, 4, 8, 16, 32]
  (c1,c0,rho,eta) [(1, 65513, 24, 24), (17320, 25590, 40524, 37945), (31542, 5669, 40481, 11642), (10266, 35435, 43324, 13139), (48750, 21165, 38374, 15333), (23314, 9561, 53, 53)]
dyadic N=10403L=[1, 2, 4, 8, 16, 32, 64]
  (c1,c0,rho,eta) [(1, 65499, 38, 38), (49259, 65177, 20050, 59394), (7930, 58380, 23381, 31440), (52738, 7604, 21481, 63090), (40884, 36337, 12876, 12460), (41300, 61703, 37161, 41658), (40848, 3183, 101, 101)]
dyadic N=10007L=[1, 2, 4, 8, 16, 32, 64]
  (c1,c0,rho,eta) [(1, 65501, 36, 36), (44568, 65227, 13955, 10791), (53744, 53160, 32748, 19103), (7775, 34599, 61967, 60111), (11870, 46526, 6997, 60218), (14445, 0, 0, 28899), (53127, 11709, 61329, 7500)]
ranks in field 2^61-1, columns=c1,c0,D1,DT,rho,eta
  N 4295229443
    L Hankel24 [24, 24, 24, 24, 24, 24]
    L shifts o3 d3 [16, 16, 16, 16, 16, 16]
    2^k Hankel7 [7, 7, 7, 7, 7, 7]
    2^k shifts o3 d2 in k [12, 12, 12, 12, 12, 12]
    2^k shifts o3 d2 in L [12, 12, 12, 12, 12, 12]
  N 4294967291
    L Hankel24 [24, 24, 24, 24, 24, 24]
    L shifts o3 d3 [16, 16, 16, 16, 16, 16]
    2^k Hankel7 [7, 7, 7, 7, 7, 7]
    2^k shifts o3 d2 in k [12, 12, 12, 12, 12, 12]
    2^k shifts o3 d2 in L [12, 12, 12, 12, 12, 12]
length m: Laurent-Hankel ranks (two-cofactor relative product, one-cofactor additive jet)
2 (2, 1)
4 (4, 3)
8 (8, 7)
16 (16, 15)
32 (32, 31)
binary Cartier-section ranks m=2,4,8,16,32: [2, 4, 8, 16, 32]
s: seam ranks (c1,c0,rho,eta)
2 [2, 2, 2, 2]
4 [4, 4, 4, 4]
8 [8, 8, 8, 8]
16 [16, 16, 16, 16]
promise interpolation m=24 ranks at d=22,23,24: [46, 48, 48]
separated RSA grid [1009, 1049, 1091, 1151, 1193, 1237, 1277, 1319] [4001, 4003, 4007, 4013, 4019, 4021, 4027, 4049] ranks at d=30,31,32: [62, 64, 64]
tight AP x cofactor primes ranks at d=27,31,32: [56, 64, 64]
93! mod 65537 via projective minors 29839 (k,C(2k,k)) [(46, 31096), (23, 50295), (11, 50062), (5, 252), (2, 6), (1, 2)]
low-bit interface singleton N=1022117 k=2..8 ranks=[2, 4, 8, 16, 32, 64, 128]
all exact checks passed
```
