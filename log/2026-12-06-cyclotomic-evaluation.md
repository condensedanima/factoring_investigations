# What an AKS coefficient or resultant gcd can factor

Let $N=pq$ with distinct odd primes, and $n=\lceil\log_2(2N)\rceil$. I did not find a way to obtain either of the local labels in the [anonymous Frobenius reconstruction](../claims/anonymous-large-prime-frobenius-factors-semiprimes.md) on general inputs. There is a factor algorithm for the inputs on which two natural classes of cyclotomic evaluations could give frequent gcds. The algorithm for balanced inputs does not even need the cyclotomic algebra. Its arithmetic hypotheses are explicit. On the other balanced inputs the small probability bound applies to a zero at *any one geometric component*, not just to equality of two coefficient vectors. This matters when an implementation tries to factor by inverting a discrepancy or taking its resultant.

## One high power, arbitrary products of conjugates

Suppose $X<p,q\le 2X$. Work in any presented rank-$h$ finite étale algebra over $\mathbb Z/N$. Choose rational functions $U(T),V(T)$ over that algebra. Assume numerator and denominator degrees at most $A,B$, respectively, by which I mean degree at most $A$ for each of the two polynomials presenting $U$, and at most $B$ for each presenting $V$. Take $A,B\ge1$. In each geometric component assume the displayed denominators are nonzero polynomials, $U$ is nonconstant, and $V$ is not identically zero. These hypotheses rule out an identically bad denominator introduced by the presentation. Coefficients need not be small; choose them before the independent uniform scalar shift $t\bmod N$. Consider

$$U(t)^N=V(t). \tag{1}$$

This includes $U=T+\zeta$ and products or ratios of shifts of conjugates on either side, including products taken for a norm. A test of a single component can be made without choosing it: take the gcd of the algebra norm of the cleared difference with $N$. A common gcd of *all* difference coefficients is a weaker event. Zeros of the displayed numerators and denominators add at most $O(h(A+B)/r)$ to the local probability at $r\mid N$.

Here is a factor search given just $N,A,B,h$ and a positive integer $K$. Its time is polynomial in these parameters and $n$. Take $L=\lceil 100hAK\rceil$, and $J=\operatorname{lcm}(1,\ldots,L)$.

1. For $|a|,|b|\le 2AB$ and $1\le c\le 2A^2$, find positive integer roots of $bZ^2+aZ-cN$. Test them by division into $N$; include the linear case.
2. For $e=\pm1$, $1\le d\le A$, $|a|\le B$, use the exponent $M=|deN-a|J$. If $M=0$ then $N\le B$, so trial division is already within the parameter bound. For $e=1$, sample a uniform scalar unit and run the one-prime order-multiple test below. For $e=-1$, use a random quadratic norm-one group instead.

Step 1 is deterministic. Step 2 succeeds with probability at least $1/4$ in one pass if any indicated $M$ is a multiple of $r-e$ for either $r\mid N$. Repeat independently to amplify. These are promises about small integer relations or divisors of stated integers, not about the output of a Frobenius query. If **neither arithmetic condition** holds, then for either $r\mid N$ the probability that (1) holds at even one component above $r$ is at most

$$ O\big(h(A+B)/\sqrt r\big)+1/(40K). \tag{2}$$

The big-O constant is absolute. Thus for polynomial $h,A,B,K$ and large balanced inputs a proper gcd with probability at least $1/K$ implies that the factor search works. This implication is not a lower bound on the incidence of either arithmetic condition.

**Proof of (2).** Write $s=N/r$. Fix a geometric embedding of the local algebra and let $P=U^{[r]}$ in that embedding, where brackets mean raising *coefficients* to $r$. Write $Q$ for the image of $V$. For $t\in\mathbb F_r$, (1) reads $P(t)^s=Q(t)$. Put $H=\lceil\sqrt r\rceil$. Two of $0,s,\ldots,Hs$ have residues in the same one of $H$ equal intervals modulo $r$, so there are integers

$$1\le u\le H,\qquad us=kr+w,\qquad |w|\le r/H,\qquad 0\le k\le 2H+1.$$

Only the last bound uses balance. At a solution away from zeros and poles,

$$ P(t)^w\,P^{[r]}(t)^k = Q(t)^u. \tag{3}$$

As a rational equation in $T$, (3) has at most $A(|w|+k)+Bu$ solutions unless it is an identity: clear denominators or sum the degrees as maps to the projective line. Consider the identity case. Let $D=\operatorname{div} P$, $D'=\operatorname{div}P^{[r]}$, and $E=\operatorname{div}Q$ be geometric zero/pole divisors on that line. We have $wD+kD'=uE$.

If $D,D'$ are independent over $\mathbb Q$, pick two places with a nonzero two-by-two determinant. Every valuation in the first two columns has absolute value at most $A$, and the corresponding valuations of $E$ are at most $B$. Cramer's rule writes $w/u=a/c$, $k/u=b/c$, with $1\le c\le2A^2$ and $|a|,|b|\le2AB$. Hence $cs=a+br$. This gives precisely the integer root in step 1. There is no need to find the two geometric places.

Otherwise $D'=eD$ for $e=\pm1$: coefficient Frobenius permutes the finite support through a finite orbit, and $D$ is nonzero. Consequently $P^{[r]}=C_1 P^e$. Also $E=(a/d)D$ with $|a|\le B$, $1\le d\le A$, by taking a single nonzero valuation of $P$ and reducing the fraction. Thus $Q^d=C_2P^a$; the two constants need not be computable. For every successful $t$, $y=P(t)$ satisfies

$$ y^{r-e}=C_1,\qquad y^{ds-a}=C_2.$$

There are at most $\gcd(r-e,ds-a)=\gcd(r-e,deN-a)$ such $y$ in the algebraic closure: divide any two solutions and use $er\equiv1\bmod(r-e)$. Each $y$ has at most $A$ preimages. If the step-2 exponent is not a multiple of $r-e$, then $(r-e)/\gcd(r-e,deN-a)>L$; otherwise that quotient divides $J$. This contributes at most $A(r+1)/(rL)$ to the probability per component. Summing over at most $h$ components proves (2), with room for the exceptional zeros already counted. Conditioning on independent choices of $U,V$ preserves the bound.

For the order-multiple test at $e=1$, put $z$ in the scalar unit group. At $e=-1$ choose a uniform unit $D_0$ and use $z=v/\bar v$ for a uniform unit of $(\mathbb Z/N)[\sqrt{D_0}]$. Local projections are independent, and division by conjugation is uniform on the local norm-one group: in the split quadratic algebra it is the ratio of two uniform units, and in the field it has kernel the scalars and image of order $r+1$. With probability $1/2$, $D_0$ is nonsquare at the target prime, giving the required cyclic group of order $r+1$. Both possible groups at the other prime are cyclic of even order. If $M$ kills the first entire group but not the other, then $z^M=1$ in the first alone with probability at least $1/2$. If it kills both, test $z^{M/2^j}-1$ for $0\le j\le v_2(M)$. The 2-adic valuation of the order of a uniform element in any even cyclic group has each atom at most $1/2$, so the two independent valuations differ with probability at least $1/2$. Use the common gcd of the difference coefficients and $N$ at each test. A proper gcd in sampling units is also a factor. This proves the stated success bound, including the plus-one case without GRH.

For example, if $U=(T+\theta)^2$ and $V=(T+\sigma\theta)^{11}(T+\sigma^2\theta)^3$, the equality holds in a fiber where Frobenius is $\sigma$ and $2s=11+3r$. At $N=15857$ the public quadratic $3Z^2+11Z-2N$ has discriminant $617^2$ and root $101$. The class is a small rational relation between the two primes; the algebra is not needed to exploit it. A ratio $(T+\theta)/(T+\theta^{[r]})$ with the two shifts exchanged by Frobenius illustrates why $r+1$, not just $r-1$, occurs in the dependent-divisor case.

## Large prime-degree torsors, without balance

There is a separate bound at the degrees $h>n^2$ in the [anonymous decoder](../claims/anonymous-large-prime-frobenius-factors-semiprimes.md). It does not require $p$ and $q$ to be comparable. Let $A$ be a cyclic $C_h$-torsor with generator $S$, for prime $h$, and let $\theta$ have pairwise distinct geometric conjugates in both fibers. For a public group-ring word $B=\sum_{j=0}^{h-1}b_jS^j$, put $B_1=\sum|b_j|<N$. On units use exponent notation $B(z)=\prod_j(S^jz)^{b_j}$. Compare

$$z^N=B(z),\qquad z=t+\theta. \tag{4}$$

For every nonzero candidate translation $v\bmod h$, construct an integer polynomial $F_v$ from $N,h,B,v$, with no local field or factor supplied. Find its integer roots and test them against $N$. Unless this procedure already produces a divisor, at an inert prime $r\mid N$ **at most $C h$ scalar shifts** satisfy (4), for an absolute $C$. Testing one geometric component at such a prime is enough to impose the equality in the whole local field.

Here are the construction and the bound. In $\mathbb Z[S]/(S^h-1)$ put $P=S^v$, $Q=S^{-v}B$. Let $m=\lceil2\sqrt h\rceil$ and form the $h$-row integer matrix with columns $P^iQ^j$, $0\le i,j\le m$, in the standard basis. A small nonzero integer vector in its kernel gives $f(P,Q)=0$ of bidegree at most $(m,m)$. In detail, there are $k=(m+1)^2$ columns and their sup norms are at most $W=\max(1,B_1)^m$. Coefficient boxes $\{0,\ldots,H\}^k$ map into at most $(2kWH+1)^h$ outputs. Taking $H=\lceil 2(4kW)^{h/(k-h)}\rceil$ gives a collision. Compute an integral kernel basis by Hermite or Smith form, then LLL: its first vector is within $2^{(k-1)/2}$ of the shortest in Euclidean norm. Consequently

$$\log\|f\|_1=O(h+\sqrt h\log\max(2,B_1)+\log h).$$

As long as $XY-N$ divides $f$, divide it out in $\mathbb Z[X,Y]$. The quotient is still a relation: $PQ-N=B-N$ is invertible over $\mathbb Q[S]/(S^h-1)$ since at every complex $h$th root of unity $|B(S)|\le B_1<N$. Division does not worsen the height, since $\|(XY-N)g\|_1\ge(N-1)\|g\|_1$. Therefore $F_v(Z)=Z^m f(Z,N/Z)$ is a **nonzero** integer polynomial of degree at most $2m$. This division is essential: a relation supported on the public hyperbola by itself says nothing, as in the [MFCS counterexample](../claims/frobenius-dependency-hyperbola-counterexample.md). Matrix sizes, bit lengths, LLL, and univariate rational factorization all have polynomial cost in $h,n$.

At an inert $r$ use its actual $v\ne0$ in the analysis. On every successful $z$, $z^r=P(z)$ and $z^s=Q(z)$, $s=N/r$, because Frobenius acts as $S^v$ and all the deck words commute. These equations hold on its conjugates as well. Thus $z^{f(r,s)}=1$. If $f(r,s)=0$, $F_v$ already yielded $r$. Otherwise all successful shifts generate a subgroup of the cyclic field unit group of size at most $|f(r,s)|\le\|f\|_1 N^m$. If there are $a$ successful scalar shifts, the products of up to $h-1$ factors $T+t$ from these shifts, with repetition allowed, give $\binom{a+h-1}{h-1}$ distinct elements at $T=\theta$. Unique polynomial factorization distinguishes the products, and $\theta$ has degree $h$. We get

$$a\le (h-1)(\|f\|_1 N^m)^{1/(h-1)}=O(h),$$

using $h>n^2$ and $B_1<N$. This is the shifted-product count behind AKS, with a computable relation for a product of deck conjugates rather than a single deck substitution. No statement about the distribution of the hidden primes is used.

At a split $r$ the $h$ values $\lambda_j$ of $S^j\theta$ at a fixed component are distinct scalars. If some $b_j\ne0$ for $j\ne0$, choose $1\le u\le\lceil\sqrt r\rceil$ with $uN\equiv w\bmod(r-1)$ and $|w|\le 2\sqrt r$ by the same pigeonhole argument. The single-component equation implies

$$(t+\lambda_0)^w=\prod_j(t+\lambda_j)^{u b_j}.$$

It is not a rational identity: take the valuation at $-\lambda_j$ for a nonzero off-diagonal coefficient. At most $O((1+B_1)\sqrt r)$ shifts solve it at this component, aside from poles or zeros of inputs. The union over components is still negligible for polynomial $h,B_1$ once primes through a sufficiently large polynomial cutoff are removed. If all off-diagonal coefficients vanish, the equation is the scalar order test $z^{N-b_0}=1$. At a split prime at most $h(1+\gcd(r-1,N-b_0))$ shifts hit any component. The step-2 scalar algorithm with $|N-b_0|\operatorname{lcm}(1,\dots,\lceil100hK\rceil)$ covers its inverse-$K$ regime. Thus (4), including its norm/failed-inversion version, has an explicit factor-or-few-shifts alternative at these degrees on *unbalanced* inputs too. This is not a bound for a sum of several unrelated $N$th powers.

## The additive AKS test on random algebra elements

There is also an all-sizes result for a sum that cannot be put into (1). Sample $x$ uniformly from a rank-$h$ finite étale algebra and try to invert

$$ (1+x)^N-1-x^N. \tag{5}$$

Testing its norm or its whole coefficient vector are two versions. The same local test results from two independent uniform inputs $x,y$ after division by $y$ where $y$ is a unit. For a random *scalar* shift plus a fixed nonzero cyclotomic element it applies at split components, where division by that element preserves uniformity on the field. It makes no uniformity assertion for the resulting one-dimensional line in a proper extension.

The following algorithm does not sample (5). Given $K\ge2$ put $k=2^{14}hK$. Trial-divide through $k^{1600}$. For $1\le f\le h$ and $1\le m\le k^{1600}$, test the integer roots of these polynomials against $N$:

$$Z(Z^f-1)-mN,\qquad
  Z(1+Z^d+\cdots+Z^{f-d})-mN\quad(d\mid f,\ 1\le d<f). \tag{6}$$

Finally use the scalar order-multiple test with $(N-1)\operatorname{lcm}(1,\ldots,\lceil k^2\rceil)$. If (5) has probability $\ge 1/K$ of vanishing at *any* geometric component of either hidden prime, this search returns a factor with probability at least $1/2$. The deterministic polynomial tests and the scalar exponent refer to arithmetic conditions on the original input. No statistics or factoring oracle are used, and the exponent 1600 is only a generous explicit constant. The proof gives a restriction on where a proposed algorithm based on (5) can work.

Fix a component $\mathbb F_L$, $L=r^f$, and $s=N/r$. The projected input is uniform there. Removing the $r$-Frobenius from both sides gives $(1+x)^s=1+x^s$. After trial division, the two values $x=0,-1$ are negligible. A union bound over at most $2h$ components shows that one has nonexceptional success fraction at least $\delta=1/(4hK)$. There are two useful multiplicative groups $G$, written in a ring with coordinatewise arithmetic:

* If $s\nmid L-1$, take $G=\{(x,x^s):x\in\mathbb F_L^\times\}$ in $\mathbb F_L^2$. Both coordinate projections are bijections. The overlap of $G$ with its translate by $(1,1)$ is at least $\delta |G|$.
* If $s\mid L-1$, take $G=(\mathbb F_L^\times)^s$ in $\mathbb F_L$, of order $(L-1)/s$ because $s$ is prime. At a success, both $x^s$ and $1+x^s$ are in $G$, and $x^s$ on nonzero inputs is uniform on $G$. Thus the overlap with its translate by 1 is at least $\delta |G|$.

Here are details of the approximate-field argument, including the quantitative losses. Write $M=|G|$, and write $1$ for the multiplicative identity in either ambient ring. In both cases every nonzero difference of two elements of $G$ is a **unit of the ambient ring**; in the graph case this uses bijectivity of the second projection. It is the reason to treat the nonpermutation case separately.

1. In the bipartite graph on two copies of $G$ join $a,b$ when $a-b\in G$. Both sides have constant degree $\rho M$ with $\rho\ge\delta$, by multiplication by elements of $G$ and the translation overlap (also $-G=G$ here). Call a left pair bad if it has fewer than $\delta^2 M/64$ common neighbors. The expected number of ordered bad pairs in the neighborhood of a uniform right vertex is at most $\delta^2 M^2/64$. Pick a neighborhood $A_0$ with at most this many. Delete left vertices having more than $|A_0|/4$ bad partners in $A_0$. The remaining $A$ has $|A|\ge\delta M/2$. For any $a,b\in A$ at least $|A_0|/2$ vertices $c\in A_0$ form good pairs with both. This gives at least $(\delta M/2)(\delta^2M/64)^2$ four-edge paths from $a$ to $b$. Their four difference labels in $G$ determine the path given $a$, and their alternating sum is $a-b$. Picking one pair per difference and counting at most $M^4$ label quadruples gives $|A-A|\le8192\,\delta^{-5} M$. In particular $|A|\ge M/k$ and $|A-A|\le k^7 |A|$.

2. Put $I_g=A\cap gA$. The $g$ for which $|I_g|\ge |A|^2/(2M)$ account for at least half the pairs in $A^2$, by counting their ratios. Fix $a_0\in A$ for which at least half of $a\in A$ have such a ratio $a/a_0$ and let $C$ be those ratios. Then $|C|\ge |A|/2\ge M/k^2$. For each $c\in C$, the additive triangle inequality for sets gives $|A-cA|\le|A-I_c||I_c-cA|/|I_c|\le 2k^{15}|A|$. As $C\subseteq A/a_0$, with $B_0=k^{16}$ we have

   $$ |C-C|\le B_0 |C|,\qquad |C-cC|\le B_0|C|\quad(c\in C).$$

3. Put $D=C-C$. Every $cC$ above is covered by $B_0$ translates of $D$: take a maximal disjoint packing of translates of $C$ inside $C-cC$. We use $|iC-jC|\le B_0^{i+j}|C|$ for nonnegative integers $i,j$. For a short proof, choose nonempty $Y\subset C$ minimizing $b=|Y-C|/|Y|\le B_0$. For every finite set $E$, $|Y-C+E|\le b|Y+E|$: order the translates $Y+e$ and let $Y_e$ be the points of $Y$ newly included at $e$. The new part of $Y-C+e$ has size at most $|Y-C|-|(Y\setminus Y_e)-C|\le b|Y_e|$. Iterate and apply the triangle inequality through $Y$. The triangle inequality itself follows by encoding a representative of each difference $a-b$, together with an intermediate $y$, by $(a-y,y-b)$.

   Say $z$ has bound $j$ if $zC$ has a cover by $B_0^j$ translates of $D$. The elements of $C$ have bound 1. From bounds $a,b$ for $x,y$ one gets $a+b+5$ for $x\pm y$, $2a+b+5$ for $xy$, and $a+3$ for the inverse of a unit $x$. For the first two statements use $D+D$ covered by $B_0^5$ translates of $D$, by packing and $|C+2D|\le B_0^5|C|$; for the product use $xD=xC-xC$. For the inverse pack using $|C-x^{-1}C|=|xC-C|\le B_0^{a+3}|C|$. Negating a multiplier costs nothing.

4. If $|C|\le B_0^{96}$, then $M\le k^{1538}$. Otherwise form

   $$ R=\{(c_1-c_2)/(c_3-c_4):c_i\in C,\ c_3\ne c_4\}. $$

   Every denominator is a unit. Members of $R$ have bound at most 29; differences and products of two members have bound at most 92. For any of these $z$, $|C+zC|\le B_0^{95}|C|<|C|^2$. A collision in $c+zc'$ expresses $z$ as one of the displayed ratios, so it lies in $R$. Thus $R$ is a finite subring with $1$. Its nonzero elements are units in the ambient ring; their positive powers give their inverses in $R$. In particular $R$ is a field, and $C$ lies in an affine copy $c_0+(c_1-c_0)R$. These estimates are independent of $f$ and $r$.

In the permutation case $M=L-1$. The small-$M$ exit gives a small $r$. Otherwise both projections of $R$ are injective, and $|R|\ge|C|\ge (L-1)/k^2>\sqrt L$ in the large-$C$ case. No proper subfield is this large. Hence $R$ is the graph of a field automorphism $x\mapsto x^{r^j}$. The affine copy containing $C$ has equation $y=a x^{r^j}+b$ with $a\ne0$. If $b\ne0$, multiplying by elements of $G$ produces $M$ distinct such graphs (the constant terms differ), each containing at least $|C|$ points of $G$. Two distinct graphs with this fixed $j$ share at most one point. Counting pairs gives $M\binom{|C|}{2}\le\binom M2$, impossible since $M\le k^2|C|$ and $|C|>B_0^{96}$. Thus $b=0$. At least $|C|$ nonzero inputs solve $x^{s-r^j}=a$, which forces

$$ (L-1)/\gcd(L-1,s-r^j)\le k^2. $$

Since $r-1\mid L-1$ and $s-r^j\equiv N-1\bmod(r-1)$, the stated scalar exponent kills $\mathbb F_r^\times$.

In the nonpermutation case small $M$ gives $r^f-1=sM$, exactly the first polynomial in (6). For large $C$, $R$ is a subfield of $\mathbb F_L$. If $R=\mathbb F_L$, some $z\in R$ satisfies $|C+zC|\ge\min(|C|^2,L)/2$: the mean over $z$ of the number of ordered collisions is at most $|C|^2+|C|^4/L$, and Cauchy–Schwarz gives the assertion. Step 4 bounds every such sum by $B_0^{95}|C|$, so $L\le2B_0^{95}M$ and $s=(L-1)/M$ is small enough for trial division.

Finally let $R=\mathbb F_{r^d}$ be proper. If the affine line $b+aR$ containing $C$ does not pass through zero, its stabilizer in $\mathbb F_L^\times$ is trivial: preserving its direction requires a multiplier in $R^\times$, and $(g-1)b\in aR$ then forces $g=1$. Its $M$ translates by multiplication with $G$ therefore give the same impossible pair count as above, since two distinct affine $R$-lines meet at most once. If it passes through zero, $|G\cap R^\times|\ge |C|$ by intersecting $G$ with the coset $aR^\times$. The image of $G$ in $\mathbb F_L^\times/R^\times$ has order $c\le k^2$. As $G$ has index $s$, the order $(r^f-1)/(r^d-1)$ of that quotient divides $sc$. If it divides $c$ then $r$ is small; otherwise it is $sm$ with $m\le c$, because $s$ is prime. This is the second polynomial in (6). No hypothesis about a random cofactor or a random local Frobenius enters the argument.

## Hasse jets, lifts, and symbol checks

For a small cyclotomic thickening put $R=\mathbb Z/N$, $w=X^m-1$, and work modulo $w^e$, with $\gcd(m,N)=1$ and $e<\min(p,q)$. There is a unique $1+O(w)$ solution of $u^m=1+w$ (successive coefficients use only $m^{-1}$). Put $Y=X/u$; the ring in these coordinates is $R[Y,w]/(Y^m-1,w^e)$. For any polynomial $g$, write $g(X)=a+b$ with $a=g(Y)$ and $w\mid b$. The integer binomials $\binom Nj$ are multiples of $N$ for $1\le j<e$, because $j$ is a unit modulo $N$. Hence $g(X)^N=a^N$ in the thickening: all these jets are determined by the ordinary evaluation. Even the first divided lift is explicit. Use the same coordinates over $\mathbb Z/N^2$, subtract $a^N$, and divide by $N$; modulo $N$ the answer is

$$\sum_{j=1}^{e-1}\frac{(-1)^{j-1}}j\, a^{N-j}b^j,$$

since $\binom Nj/N=\binom{N-1}{j-1}/j$. If $a$ is a unit this is $a^N$ times the truncated logarithm of $1+b/a$. In contrast the first nonzero Hasse coefficient of $(1+T)^N-1$ modulo $N$ is at index $\min(p,q)$: this follows by expanding in characteristic $r$ as $(1+T^r)^{N/r}$. A low-order thickening does not compute that index. The coordinate calculation concerns nilpotent jets, not all functions of higher numerical digits.

For units of a finite étale lift modulo $N^k$, powering by a multiple of $N^{k-1}$ kills the local principal-unit kernels at both primes. Such outputs are the unique prime-to-residue-characteristic lifts of their reductions in each unramified component (their Teichmüller representatives). Equality of two such powers in a component is therefore equivalent to equality of their residue-field values, extending the [scalar saturated-gcd observation](../claims/saturated-power-lift-no-split.md). An algebraic Fermat quotient formed by exact division of the discrepancy in (1) or (4) requires the discrepancy already to vanish at the corresponding prime. The estimates above bound that gate. They do not cover arbitrary additive expressions in separately lifted Teichmüller values.

A global power residue symbol cannot compare a guessed Frobenius with an ordinary power by taking their multiplicative ratio. In a Galois field containing $\mu_m$, suppose $\sigma_b(\zeta_m)=\zeta_m^b$ and all symbols are unramified on the unit being tested. For the invariant ideal $(N)$, equivariance gives $(\sigma_b x/(N))_m=\sigma_b((x/(N))_m)=(x/(N))_m^b$, so $(x^b/\sigma_bx\,/\,(N))_m=1$ identically. This holds for a Gauss or Jacobi element $x$ as for any other unit at $(N)$. It is consistent with the [aggregate symbol calibration](../claims/random-frobenius-power-symbol-calibration.md); it does not evaluate symbols at one selected prime ideal. Coupled products of precomputed Gauss conjugates can be coefficients in (1), but computing a new nonlinear or incomplete character sum is a different operation.

These searches do not improve the [stated unconditional randomized $L_N[1/3,105]$ bound](../papers/cogentic-randomized.md). What is excluded is frequent *exact* local vanishing in the specified tests on inputs the explicit arithmetic searches miss. A fixed exceptional shift, a nonzero-valued statistical readout, or a general sum of separately powered rational functions is outside that conclusion. In particular (5) uses the specific translation by 1 on a uniform field element.
