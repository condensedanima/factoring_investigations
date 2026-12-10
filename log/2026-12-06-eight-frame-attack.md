# A primitive graph frame already gives the hidden root

Put $a=kN$, $b=M=P_1P_2$ and $q=\langle1,-b,a,-ab\rangle$. For the eight-variable pair in the question, **any graph chart with three-minor coefficient content $C$ such that $N\nmid C$ gives a proper divisor of $N$ or a square root of $b\bmod N$, in deterministic polynomial bit time**. This holds for either component, for every choice of split pencil member, and after any rational lattice change supplied with its map to the input. The extractor reads coefficients of the frame itself. It uses neither a common-point algorithm nor a lower bound on the prime divisors of the odd modulus $N$.

The bound is attained. Without the private root there is an explicit chart with $C=N$, using only the accepted primes. Given the private root there is one with $C=1$ and a *specified* three-minor equal to $-1$. Its frame reveals the root. These statements concern the [integral graph algorithm](2026-12-06-small-quadratic-pencils.md#an-unfactored-bad-reduction-modulus-and-a-checkable-factor-free-class); they do not rule out a factoring algorithm that constructs a better frame from the public data.

## The pencil and the rank-three test

Write $c=(1,-b,a,-ab)$. The two forms are
\[
 F=\sum_{i=1}^4 c_i\big((1-iN^2)x_i^2+iN^2y_i^2\big),\qquad
 G=\sum_{i=1}^4 c_i\big(iN^2x_i^2+(1-iN^2)y_i^2\big).
\]
The member $A=F-G$ is diagonal with blocks $D,-D$, where $D_{ii}=c_i(1-2iN^2)$. The eigenvalues of $A^{-1}(F+G)$ are the eight distinct numbers $\pm(1-2iN^2)^{-1}$. None of its eigenlines is $A$-null, so no common projective point has dependent gradients. On $y=x$ both restrictions equal $q$. Its ternary part is the soluble [sampled conic](../claims/fixed-witt-space-factoring-hardness.md). Thus the pair is smooth and soluble, and the split member does not require a root to exhibit.

Here is a test on **one** rational four-plane. Suppose its parametrization $V$ and a quaternary form are given in the same parameters, with the restrictions of $F,G$ both proportional to that form. Clear a *single* denominator in the whole $8\times4$ matrix $V$ and divide its entries by their common gcd. Call the resulting integer matrix $U$. Take a primitive integral symmetric Gram matrix $H$ for the quaternary up to scalar. Suppose $H$ has rank at least three modulo every $p\mid N$. Then
\[
 U^t F U=d_F H,\qquad U^t G U=d_G H,\qquad d_F,d_G\in\mathbb Z.
\]
Integrality follows from primitivity of the entries of $H$; a multiplier may be zero. Clearing a different denominator in each column without changing $H$ would not justify these identities.

Test the entries of $U$ against $N$ by gcd. Unless one splits $N$, each is a unit or is $0\bmod N$, and at least one is a unit. Suppose a unit occurs in the $x$ block and write its four coordinate rows as $L_i$. Modulo $N$ one has the matrix identity
\[
 d_F H\equiv L_1^t L_1-b L_2^t L_2.
\]
The right side has rank at most two over every residue field. Thus $\gcd(d_F,N)$ cannot be 1. If it is not a proper divisor then $N\mid d_F$. A unit entry of $L_2$ now gives a root by dividing the corresponding entry of $L_1$ by it. In fact $L_1=rL_2\bmod N$ as rows, by the off-diagonal entries of this same identity. If $L_2=0\bmod N$, each entry of $L_1$ has square zero modulo $N$ and cannot be a unit; the gcd tests give $L_1=0\bmod N$.

In this latter case the squares from the first pair disappear modulo $N^2$. The perturbation was deliberately a multiple of $N^2$, so dividing by $N$ gives
\[
 (d_F/N) H\equiv k(L_3^t L_3-b L_4^t L_4)\pmod N.
\]
The same rank and gcd tests apply, since $k$ is a unit. This time $L_4$ must have a unit entry, or the entire chosen block would vanish. For a unit in the $y$ block use $G$ instead. The tests use the **full** modulus, including prime powers. In particular the proof never infers $N\mid z$ from $N\mid z^2$ without a gcd test.

The same two reductions with $d_F=d_G=0$ recover a factor or root from any primitive common point. For unrestricted point search the private root $v$ is uniform conditional on the public $(k,P_1,P_2)$ by the [coupled prime sampler](../claims/prescribed-square-prime-pair-compression.md). Any independently obtained root $r$ therefore splits $N$ by $\gcd(r-v,N)$ with probability $1-2^{1-\omega(N)}$. Prime powers and primes are handled separately in the factoring reduction.

## Reading the frame without specializing its graph

For any supplied split member, take the graph basis $e_i+\sum_j K_{ij} f_j$, $K$ skew. Use the chart's integral Gram matrix for the other member. Let $C$ be the gcd of the coefficients of all its polynomial three-minors, as in the primitive-chart criterion. A proper $\gcd(C,N)$ is already an answer. Otherwise $N\nmid C$ implies $\gcd(C,N)=1$.

Apply the one-plane argument with the six skew parameters $K$ left indeterminate. Clear one denominator and divide one integer content across **all coefficients** of the physical graph matrix $U(K)$; its entries are affine linear. Likewise make the integral restricted Gram matrix $H(K)$ primitive in its coefficients. It has rank at least three over $\mathbb F_p(K)$ for every $p\mid N$, since some three-minor was nonzero as a polynomial modulo $p$. Removing the integer content preserves this property. The two restrictions are still *constant integer* multiples $d_FH(K),d_GH(K)$: express $F,G$ in the two pencil members, drop the member identically zero on the graph, and use the coefficient primitivity. No pencil parameter needs to be a unit at a hidden prime.

Test all coefficients of $U(K)$ against $N$. In the absence of a proper factor they are units or zero modulo $N$, with at least one unit. The rank tests on $d_F$ and, where necessary, $d_F/N$ now take place over $\mathbb F_p(K)$; they use exactly the same two outer-product identities. To read a root from a polynomial row $L_2(K)$, pick a unit coefficient in one entry, say the coefficient of $K_j$. The coefficient of $K_j^2$ in the corresponding diagonal identity equates the square of the matching $L_1$ coefficient to $b$ times its square. For a constant coefficient use the constant term instead. If $L_2$ vanishes coefficientwise modulo $N$, these same pure-square and constant terms show that $L_1$ does too unless a gcd splits $N$. The second pair and the $y$ block work verbatim. In particular one never needs a nonzero specialization over a small residue field. All polynomial degrees and the number of coefficients are bounded absolutely.

More is true of an exposed leading pair: $L_1(K)=rL_2(K)\bmod N$ as polynomial rows. In the entry used to read $r$, the mixed coefficients of its square give proportionality of *all* affine coefficients, since $2$ and the selected coefficient are units. Call the corresponding entry of $L_2$ the polynomial $f$. Multiplication by $f$ is injective over $(\mathbb Z/N)[K]$: at each $p^e\Vert N$, reduce a product modulo $p$ and induct on $e$, using $f\ne0\bmod p$. The off-diagonal entries now give the row identity by cancellation. Thus changing the skew parameters cannot switch this sign on any integral substitution with unit second coordinate. The same holds for an exposed second pair. This statement is before dividing a physical point by a common nonunit content; it does not assert that all rational common points have the same orientation.

This also covers an attempt to saturate or minimize a restricted form after sampling: if the new model has the stated ternary rank, use its new rational coordinate map in the one-plane test. If the model is only asserted isometric and no map back to the input is known, its rational point is not yet a point of the input either.

For a frame chosen with help from $v$, let $r$ be the root read by this test on accepted frames where no divisor was returned. The exact remaining condition for the comparison to split is $[v]\ne[r]$, with $[u]=\{u,-u\}$. For example, if conditional on the public data and the frame no such class has mass above $1-\epsilon$, comparison succeeds with probability at least $\epsilon$. Hiding the one global sign buys nothing. An algorithm giving $N\nmid C$ from the public data alone with inverse-polynomial probability would already factor the sampled moduli; it need not run the geometric sieve or construct a rational common point.

## Exact contents, with and without the private orientation

Let $m\mid a$ and $n\mid b$. Supply roots $r^2\equiv b\pmod m$ and $h^2\equiv-a\pmod n$ (the modulus 1 imposes no condition). Put $d=mn$, $s=ab/d$. Use the lattice of $x$ satisfying
\[
 x_1\equiv r x_2\pmod m,\qquad x_1\equiv h x_3\pmod n .
\]
Here $(m,n)=1$. Choose $\alpha\equiv r\pmod m$, $\alpha\equiv0\pmod n$, and $\beta\equiv0\pmod m$, $\beta\equiv h\pmod n$. Its basis $P$ is given by $x_1=dz_1+\alpha z_2+\beta z_3$, $x_i=z_i$ for $i=2,3,4$. In this basis $q/d$ has integral Gram matrix
\[
 H=\begin{pmatrix}
 d&\alpha&\beta&0\\
 \alpha&(\alpha^2-b)/d&\alpha\beta/d&0\\
 \beta&\alpha\beta/d&(\beta^2+a)/d&0\\
 0&0&0&-s
 \end{pmatrix}.
\]
The leading ternary determinant is $(-ab)d^2/d^3=-s$. Every other three-minor is zero or a multiple of the last entry $-s$. Thus the gcd on this one plane is exactly $s$.

It is also exactly $s$ for an entire integral graph. Use $A=F-G$, $B=(F+G)/(2d)$ and block columns $e=\binom{P}{P}$, $f=\binom{R}{-R}$, where $R=D^{-1}P^{-t}/2$. Then $e^t A f=I$, the two $A$-diagonal blocks vanish, $e^t B e=H$ and $e^t B f=0$. The opposite restriction $f^tBf$ is nonsingular since it represents $q(Rz)/d$. Choose a positive integer $T$ divisible by $s$ and by every denominator in $f^t B f$. Replace $(e,f,B)$ by $(e/T,Tf,T^2B)$. The new opposite $B$ block is $T^4 f^t B f$, integral and zero modulo $s$. The full graph restriction therefore equals $H$ modulo $s$ **coefficientwise**. Its three-minors are all zero modulo $s$, while the leading minor at $K=0$ is exactly $-s$. This proves $C=s$. Negating one coordinate of $y$ throughout changes the component (the two initial planes meet in dimension three) and leaves the entire calculation unchanged. All CRTs and fixed-rank changes have polynomial bit size.

* Take $m=k$, $n=b$. The root modulo $k$ is trivial, also when $k=2$; the accepted primes give $h$ by two prime-field square roots and CRT. This deterministic, $v$-independent chart has $C=N$. Publishing $h$ does not affect root hiding, since it can be chosen from $(k,P_1,P_2,N)$ alone.
* Take $m=a$, using $v\bmod N$ and the trivial parity lift if $k=2$. Even with $n=1$ one gets $C=b$, coprime to $N$, without knowing the factors of $b$. With $n=b$ one gets $C=1$ and a constant term $-1$ in the leading three-minor. On the initial plane $x_1\equiv v x_2\pmod N$ identically. The ratio of entries in column 2 of $P$ already reads $v$.

There are valid common-point outputs returning precisely that same orientation. In the $m=a,n=b$ model fix $z_4=0$. Its ternary $H_3$ is isotropic by the sampled conic and has determinant $-1$. The [positive-majorant LLL argument](../claims/unconditional-five-variable-isotropy.md) finds a primitive integral zero $u$ in polynomial bit time: either its first short vector is null, or the reduced Gram matrix belongs to a bounded finite set of isotropic ternaries. Form $z=H_3(Y)u-2 H_3(u,Y)Y$. For each odd $p\mid N$, the second coordinate $z_2(Y)$ is a nonzero polynomial over $\mathbb F_p$. Indeed the smooth conic has $p+1$ points, at most two on $z_2=0$; choose one off that line other than $u$. Its pairing with $u$ is nonzero, since a nonsingular ternary cannot contain a null two-plane, so using it for $Y$ proves the assertion. Uniform $Y\bmod N$ has $\gcd(z_2,N)=1$ with probability at least $\prod_{p\mid N}(1-2/p)$, inverse-polynomial in the bit length (for example order the prime divisors increasingly and use $p_j\ge j+2$). For an accepted $Y$, the point $x=y=P(z,0)$ has $x_2$ a unit and $x_1/x_2\equiv v\pmod N$, also after primitive normalization. No point oracle is obliged to return a different sign pattern on a frame that disclosed $v$.

## What the prime 2 obstructs

No primitive integral member $s_0F+t_0G$ on the **original** lattice is integrally $H^4$ over $\mathbb Z_2$. Modulo 2 its $x_1,y_1$ diagonal entries are $t_0,s_0$, so the lattice has an odd norm. A unit multiple stays odd, and multiplying by a nonunit precludes a unit Gram determinant. The rational graph algorithm is allowed to change lattice; this parity test does not invalidate the rooted $C=1$ chart.

There is a sharp bound for the supplied member. If the reduction of a primitive member has $R_0$ odd diagonal entries, then an integral unit-paired $H^j$ requires $2j\le R_0-2$. Indeed the nondegenerate quotient modulo 2 is the dot product on $\mathbb F_2^{R_0}$. The even-norm hyperplane is orthogonal to the all-ones vector; since $R_0$ is even this vector spans its radical. An integral $H^j$ gives a nondegenerate alternating subspace of that hyperplane. For both parameters odd, $R_0=8$ if $k=1$ and $R_0=4$ if $k=2$; with just one odd parameter these ranks halve. For $F-G$ the bounds of **three** and **one** planes are attained. Write $l=4$ or $2$ for the number of unit $D_{ii}$ and take $e_i=X_i+Y_i$, $w_i=X_i/D_{ii}+X_l$, $i<l$, using coordinate vectors. The $e_i$ are null with $A(e_i,w_j)=\delta_{ij}$ and $A(w_i,w_i)=1/D_{ii}+D_{ll}$ even. Subtract combinations of the $e_j$ from the $w_i$ to kill their Gram matrix: its diagonal can be halved and its off-diagonal entries placed on one side of a triangular matrix. This splits $H^{l-1}$ over $\mathbb Z_2$ without claiming a fourth integral plane.

The [exact finite controls](../checks/eight_frame_attack.py) passed on $(N,k)=(77,1)$ and $(539,2)$ with Python 3.14.8 and SymPy 1.14.0. They exercise both components, the full-modulus second-pair exit and the contents $N$, $N/7$, $b$, and $1$. The second modulus contains $7^2$. The content and extraction proofs do not use the distribution of these fixtures.
