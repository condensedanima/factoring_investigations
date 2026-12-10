# Multiplying calibrated Jacobi signs without either root

Let $R=\mathbb Z/N$, $N=pq$ for distinct odd primes, $G=R^\times$, and $J=(\cdot/N)$. A square-center sample supplies $a=x^2$ and one root $x$. Fix a unit $b$. At each unit $a$, square or not, choose $F_a(X)=U_a+V_aX$ of norm $b$ in $R[X]/(X^2-a)$. The [Adleman–Estes–McCurley algorithm](https://doi.org/10.1090/S0025-5718-1987-0866095-8) finds such a point without a root of $a$. Use $F_1(1)=1$, $F_1(-1)=b$. For a root $x^2=a$ write $s_a(x)=J(F_a(x))$, with $b$ understood. The [single-center calibration](../claims/jacobi-calibrated-square-fiber-interference.md) identifies its change on flipping one local sign as $(b/r)$ at the flipped prime $r$.

There is a stronger operation on actual classical data: from $a,c,ac$ and their conics, compute a sign $C_b(a,c)$ with

$$s_{ac}(xy)=C_b(a,c)s_a(x)s_c(y) \qquad (x^2=a,\;y^2=c).$$

Neither root nor a Fourier sample enters the computation. The multiplier extends to an associative normalized symmetric cocycle on **all** units. Thus even when no representatives are supplied, $(a,\sigma)(c,\tau)=(ac,\sigma\tau C_b(a,c))$ is explicit abelian group arithmetic in two coordinates. Sections must be consistent: cache the conics classically. For a reversible circuit requiring one section on exponentially many labels, fix a public list of independent random tapes for the solver. A polynomial time cap at a constant multiple of a uniform expected-time bound gives at least constant success per label; verify the norm. With $O(\log N+\log(m/\epsilon))$ tapes, a union bound gives simultaneous success on all labels and $m$ discriminants except with probability $\epsilon$. No exponential table is constructed. Compute the first verified answer on demand and uncompute workspace.

## A scalar from four formal branches

In $K=R[X,Y]/(X^2-a,Y^2-c)$ put $A=F_a(X)$, $B=F_c(Y)$, $D=F_{ac}(XY)$ and $P=ABD$. Let $i,j$ flip $X,Y$, respectively. Set

$$d_i=b/(AD),\qquad d_j=b/(BD),\qquad d_{ij}=b/(AB),\qquad d_1=1.$$

These are units. For $g\in\langle i,j\rangle$, $gP/P=d_g^2$. Also $d_i i(d_i)=d_j j(d_j)=1$ and $d_i i(d_j)=d_j j(d_i)=d_{ij}$, so $d_{gh}=d_g g(d_h)$. The twisted trace $Z(t)=\sum_g d_g^{-1}g(t)$ satisfies $gZ=d_g Z$. Find a unit value $Z$ and return

$$r(a,c)=P/Z^2\in R^\times,\qquad C_b(a,c)=J(r(a,c)).$$

The fixed ring is $R$ by the monomial basis and odd characteristic. Any two unit choices for $Z$ differ by a scalar; hence the unit square class of $r(a,c)$ is canonical for the chosen conics. Evaluating at roots proves the displayed fusion formula.

Ten unit tests suffice, including for repeated radicands and $p=3$. Try the four twisted traces of $1,X,Y,XY$, then their six pairwise sums. Modulo either prime there are four geometric branches, permuted regularly by the flips, so an equivariant $Z$ is either zero on every branch or nonzero on all of them. At least one of the four traces is nonzero there: divide each by its own monomial and sum; character orthogonality gives $4$. If the two primes share a successful monomial, take it. Otherwise the sum of one successful at each prime is a unit. Inversion and unit tests use rank-four arithmetic, with no factor supplied. This proof is independent of the choice of a uniform distribution on centers.

Symmetry follows by exchanging $X,Y$. Substituting $Y=1$ when $c=1$ shows $Z(X,1)/F_a(X)$ is fixed by the remaining flip, hence scalar; $r(a,1)$ is a square. On the diagonal $c=a$ substitute $Y=X$. The simultaneous flip sends $Z(X,X)$ to $bZ(X,X)/F_a(X)^2$, precisely the multiplier of $F_a(X)$ under conjugation. The quotient is scalar. In particular

$$C_b(a,a)=J(F_{a^2}(a))\tag{1}$$

for **every** unit $a$, including nonsquares. The diagonal reuses a public root $a$ of $a^2$ and does not test whether $a$ is square.

For associativity introduce $W^2=d$ and use three sign flips. Abbreviate $Z_{a,c}=Z(X,Y)$ and evaluate all other displayed witnesses at their indicated monomials. The unit

$$L=\frac{Z_{a,c}(X,Y)Z_{ac,d}(XY,W)}{Z_{c,d}(Y,W)Z_{a,cd}(X,YW)}\frac{F_{cd}(YW)}{F_{ac}(XY)}$$

is scalar. For the $X$ flip the witness ratio changes by $b/F_{ac}(XY)^2$, canceled by the last ratio. For $Y$ the change is $F_{cd}(YW)^2/F_{ac}(XY)^2$; for $W$ it is $F_{cd}(YW)^2/b$. The last ratio cancels these too. Squaring gives $L^2=r(c,d)r(a,cd)/(r(a,c)r(ac,d))$. This proves the cocycle identity before applying $J$, not just on squares. The group inverse follows using $C_b(a,a^{-1})$.

Trying the other diagonal does not give an independent square-root certificate. If $Z(X,X)=F_a(X)s$ with $s$ scalar, the single $Y$ flip gives $Z(X,-X)=b s/F_{a^2}(a)$ exactly. The ratio of the two candidate square roots from these specializations is $+1$ even before the Jacobi symbol is taken.

## The double cover and its selected prime

Let $E_b$ denote the group just constructed, and $k=(1,-1)$ its kernel generator over $G$. By (1), $(x,\sigma)^2=\Theta_b(x):=(x^2,J(F_{x^2}(x)))$. In particular $\Theta_b$ is a homomorphism. To identify the abstract group, take a primitive generator $g_r$ at one prime $r$ and $1$ at the other, for the proof only. Its $(r-1)/2$ power has base residue $-1$ at $r$, $+1$ at the other prime. Equation (1) and $F_1(\pm1)$ therefore give for either lift

$$\widetilde g_r^{\,r-1}=(1,(b/r)).$$

The two generator lifts commute; these relations together with $k^2=1$ present $E_b$, since they give normal forms of cardinality $2|G|$. If $J(b)=-1$ and $r$ is the nonsquare prime, $s$ the other, the group is $C_{2(r-1)}\times C_{s-1}$. Its public central involution can be identified with the involution of the *enlarged* $r$-component. It projects to $1\bmod N$, so taking its scalar gcd gives nothing. The public $(-1,+1)$ has order four in this case and also projects only to $\pm1$ under powering. A square root of a uniformly generated tagged square is stronger: a retained input root and any returned root differ by a uniform element of $\ker\Theta_b$, now of size two. Its nonidentity member flips only the square prime. Thus solving those square roots splits $N$ with conditional probability $1/2$. The group law does not supply them.

A second presentation uses the fixed algebra $S_b=R[\sqrt b]$ and $T_b=\ker(\operatorname{Nm}:S_b^\times\to G)$. The torus sign

$$\kappa_2(w/\bar w)=J(\operatorname{Nm}w)$$

is well-defined, since two representatives differ by a scalar. It is computable on $t\in T_b$: try $w=v+t\bar v$ until it is a unit. The two basis elements and their sum suffice by the same two-prime argument. This also proves Hilbert 90 here. Norms onto $G$ are surjective (or use the conic solver). Then $S_b^\times/\ker\kappa_2$, with the kernel taken *inside* $T_b$, has the same extension presentation: at $r$ split, the norm map is the product on two copies of $\mathbb F_r^\times$ and splits; at $r$ inert the full unit group is cyclic, giving a cyclic quotient of order $2(r-1)$ locally. The global character multiplies the two local signs, identifying the two kernel involutions. Pick a norm section $W_a$ of each $a$; its tag multiplication correction is $\kappa_2(W_aW_c/W_{ac})$. This gives a second polynomial-time presentation without the rank-four computation. Equal extension classes alone need not identify the tags of arbitrary chosen sections.

## What many centers now decode

For $m$ positive-Jacobi units $b_j$, take the same base residue and all $m$ sign coordinates. In binary notation let $E=G\times\mathbb F_2^m$ with the componentwise correction above, $B=\{1\}\times\mathbb F_2^m$, and $h_j=(1-(b_j/p))/2=(1-(b_j/q))/2$. Then

$$E^2=\{\Theta(x):x\in G\},\qquad E^2\cap B=\{(1,0),(1,h)\}.\tag{2}$$

Indeed (1) identifies squares, and $x^2=1$ restricts to four roots; the global-sign pair gives zero, the mixed pair gives $h$. This is an exact common-vector description including $h=0$. Rooted classical data at uniform unit squares already give uniform samples from $E^2$: draw $x$ uniformly and compute $\Theta(x)$. At short centers the group law remains valid, but the earlier [window sampler](../claims/full-center-native-fourier-rounding.md) does not give uniform samples from this subgroup. The construction needs neither that sampler nor a Born source.

For a multiplicative cancellation algorithm, retain the seed root for every classical generator. Any word in these tagged samples whose first coordinate is $1$ and whose tag is nonzero yields both $h$ and a factor: the same word in the retained roots is a mixed root of $1$. Arbitrary inverses, products and multiplicities cost only modular exponentiation once the word is known. This restricts the proposed cancellation method, not all passive decoders. Knowing $h$ without such a word provides QR bits, not this gcd witness.

There is a quantum decoder from the public input and independent classical generator samples. Draw $k=2\lceil\log_2 N\rceil+\lambda$ uniform generators $t_i=\Theta(x_i)$. They generate $E^2$ except with probability at most $|G|2^{-k}$: every proper subgroup lies in a maximal subgroup, and there are fewer than $|G|$ maximal subgroups of an abelian group of order at most $|G|$, by counting their nontrivial prime-order annihilating characters. Quantum order finding gives $o_i=\operatorname{ord}(t_i)$. Evaluate the homomorphism from the known abelian group $\prod_i C_{o_i}\times\mathbb F_2^m$ given by $(z,e)\mapsto(1,e)\prod_i t_i^{z_i}$. Measure its output and Fourier-measure the input. Every shot is uniform on the annihilator of the kernel, by plain character orthogonality. Polynomially many such samples generate the annihilator by the same maximal-subgroup bound; use the standard integer linear congruences (Smith/Hermite normal form) to recover the kernel from these characters. Its projection to the last $m$ coordinates is exactly the right side of (2) in binary coordinates. Adequate-precision QFTs on the *known* cyclic orders suffice. The circuit supplies $h$ or certifies zero with bounded error, without getting mixed roots or prescribed-center Born samples as an input. The two operations not supplied by the classical generator are order finding and correlated annihilator sampling. The usual implementation is not a shortcut to classical factoring: $\operatorname{ord}(x_i)\mid 2o_i$ because $\ker\Theta$ has exponent two. A verified order multiple for a random unit already gives the usual gcd splitting trial (success at least $1/2$ for two distinct odd primes). Recovering an actual nonzero projected relation, rather than just its projection, gives the mixed root directly.

## A computable fourfold refinement at discriminant $-1$

Put $S=R[i]$, $T=\ker\operatorname{Nm}$, and $K(w)=(w/(N))_4\in\mu_4$, the **Gaussian** quartic Jacobi symbol at the entire rational ideal $(N)$. [Sun, §2, Lemmas 2.1–2.4](../papers/sun-quartic-reciprocity.pdf#page=3) give the reciprocity and supplementary laws and $K(w)^2=J(\operatorname{Nm}w)$. Euclidean reduction in $\mathbb Z[i]$ evaluates $K$ without factoring $N$. For a scalar unit $c$, $K(c)=1$. At a split rational prime the two conjugate quartic values on $c$ cancel; at an inert prime $r\equiv3\pmod4$ the exponent $(r^2-1)/4$ is a multiple of $r-1$. Consequently

$$\kappa_4(t)=K(w),\qquad w/\bar w=t,$$

is a computable character on $T$, independent of the Hilbert-90 choice. Its square is precisely $\kappa_2$. Also $K(\bar w)=K(w)^{-1}$, so $K(t)=\kappa_4(t)^2$: merely taking the ordinary symbol of $t$ would lose one bit. At either local prime $\kappa_4$ has order four, since its square is the nontrivial quadratic torus character. Norm sections now give a fourfold cover with correction $\kappa_4(W_aW_c/W_{ac})$; reducing tags by squaring gives the double cover in the fixed-algebra presentation. At a split prime the local group is $C_{r-1}\times C_4$, and at an inert prime it is $C_{4(r-1)}$, as before by splitting of the norm or cyclicity of the field unit group. For one prime of each type the global group is $C_{4(r-1)}\times C_{s-1}$, $r$ the inert prime. If a canonical base section is needed choose $W_1=1$.

For $b=-1$ this symbol also removes the original conic's nuisance sign at every square center. Take $U^2-aV^2=-1$ with $V$ a unit. Then $z=Vx$ satisfies $z^2=1+U^2$, and $z+U$ is a unit. [Sun, Lemma 2.9](../papers/sun-quartic-reciprocity.pdf#page=5) gives

$$s_a(x)=\gamma(a)J(x),\qquad \gamma(a)=J(V)\,K(1+iU).$$

In fact $(z+U-i)^2=-2i(z+U)(1+iU)$, $\operatorname{Nm}(z+U-i)=2z(z+U)$, and $K(i)=i^{(N^2-1)/4}=J(2)$, which prove the formula from $K^2=J\circ\operatorname{Nm}$. If $V$ is a nonunit, a proper gcd already splits $N$. One may instead multiply the conic by a random norm-one $w/\bar w$ in the square-center algebra, correcting its sign by the public $J(\operatorname{Nm}w)$. The resulting conic is uniform; at $r\ge5$ at most two of the $r-1$ local points have $V=0$, and at $r=3$ none do for norm $-1$. Thus the unit test has constant success. The correction works also for the *original* conic. This covers $b=-1$ times an explicit square by scaling. The remaining character $J(x)$ is itself classically evaluable on a retained root. It does not tell whether its value changes on the unobserved mixed root at that center.

In the norm presentation the Gaussian double cover even has the following direct model: $w\mapsto(\operatorname{Nm}w,K(w))$ has image $\{(a,\omega)\in G\times\mu_4:\omega^2=J(a)\}$ and kernel $\ker\kappa_2$ inside $T$. Indeed $K(t)=\kappa_2(t)$ on $T$, and multiplying by an element of either torus sign selects either permitted $\omega$. The group law in these coordinates is ordinary componentwise multiplication.

This refinement can manipulate a kernel element living in the enlarged cyclic factor. Its four powers all project to scalar $1$. On an individual local torus of order $r-(-1/r)$, a homomorphic eighth-order refinement of this fourth-order character cannot exist when $r\equiv3,5\pmod8$: the order has 2-part exactly four, so every homomorphism to $\mu_8$ has square of order at most two there. Even the fourth-order version for a general discriminant $b$ cannot refine the quadratic sign on a local torus with $v_2(r-(b/r))=1$. These statements concern the indicated tower of characters, not all higher covers. On the scalar Gaussian inputs the complete quartic symbol remains identically $1$; on a prescribed norm section $W_a$, changing the section by a torus element of either quadratic sign changes $K(W_a)$ by that sign. Neither supplies the individual $(a/r)$.

There is a wider failure of the proposed scalar selector. For any $m>2$, a scalar unit $c$ has full $m$-th power residue symbol $1$ against the rational ideal $(N)$ in $\mathbb Z[\zeta_m]$, provided $(m,N)=(c,N)=1$. This holds separately above each rational prime $r\mid N$. Complex conjugation pairs the prime ideals above $r$ unless it belongs to the Frobenius subgroup $\langle r\bmod m\rangle$ (the irreducible factors correspond to the Frobenius orbits on primitive $m$-th roots). A conjugate pair contributes inverse values on a scalar. Otherwise the residue degree $f=\operatorname{ord}_m r$ is even and $r^{f/2}\equiv-1\bmod m$. The local power-symbol exponent $(r^f-1)/m$ is then a multiple of $r-1$, so it kills $c\in\mathbb F_r^\times$. A nonrational numerator, or a proper selection of prime ideals, is a different input. The Gaussian four-cover uses a nonrational Hilbert-90 representative for exactly this reason.

For the Gaussian mixed case there is a stronger check on that last suggestion. Let $N=rs$, $r$ inert and $s$ split in $\mathbb Z[i]$. A divisor ideal of $(N)$ can have a nontrivial quartic value on a scalar only if it includes exactly one of the two primes above $s$. Its norm is then $s$ or $sr^2$, according as the inert prime is absent or present. Either integer norm splits $N$ immediately (in the latter case divide by $N$). An explicit Gaussian ideal is given by a rank-two integer lattice, whose index computes the norm. This concerns divisor ideals of the squarefree rational modulus; a full symbol on a nonrational numerator has no such implication.

[Standalone exact fixture](../checks/shared_sign_decoder_dec07.py), run under CPython 3.14.8 with no dependencies. The composite inputs are $15,21,35,65$; the local double-cover orders also use $r=17$. It checks tag fusion on rooted products, associators including nonsquare labels, all four local square-class patterns, the diagonal, mixed kernels and the Gaussian four-cover. It compares the factor-free quartic reciprocity algorithm to direct prime-field/extension-field exponentiation over all Gaussian units in these examples. Output: `sign fusion, local covers, Gaussian four-cover: OK`. No classical extraction of a generic factor or of the unrestricted vector $h$ from samples alone follows from (2).
