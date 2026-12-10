# A seeded cubic whose primitive local measure gives the factor

There is a public rational point on the cubic below, independent of the factorization. Returning it costs polynomial bit time and never passes the extraction test. In contrast, a uniform primitive congruence root modulo **just $N^4$** passes with probability at least $1-1/(3s^6)$ in ten variables, where $s$ is the unknown split prime. This gives a sampler reduction without a height hypothesis. It does not implement the sampler. A second result below tests new bad-prime constructions: in ten or more variables one can compile an all-rational-points extraction by a specified list of polynomial gcd tests into a point-free coefficient calculation.

## The seeded family and the finite experiment

Use the [complementary Shanks construction](../claims/smooth-cubic-point-search-factoring.md). On its good trials $N=rs$, $r,s\ge5$ are distinct primes, $K$ is inert at $r$ and split at $s$, and $L$ has the opposite types. The chosen orders are étale at $N$. Write $U=\operatorname{Nm}_K$, $V=\operatorname{Nm}_L$ in the power bases and use the nine-variable smooth form
\[
 F=U(X)-NV(Y)-N^2V(Z)+N^3H(X,Y,Z),\qquad H|_{Z=0}=0.
\]
For every fixed $k\ge1$ and integer $e\ge1$ query the smooth $(9+k)$-variable cubic
\[
 G_e=F-N^{3e} A(W),\qquad A(W)=\sum_{i=1}^k W_i^3.
\]
Its blocks have no common nonzero gradient zero over characteristic zero. The known point is $X=N^e\cdot1$, $Y=Z=0$, $W=(1,0,\ldots,0)$. Even a solver seeing the ordered coefficients alone can read $N$ from the scalar $Y$ cube. On this family an unrestricted point promise asks for something easier than producing a well-distributed point. On the whole class of smooth cubics in $n\ge10$, Heath-Brown gives unconditional rational solubility, not a polynomial-bit search algorithm. The [earlier padding result](../claims/ten-variable-cubic-height-factoring.md) used minimum-relative height to exclude escapes; here the seed is a deliberate escape.

Take $m=3e+1$. Sample uniformly among the solutions of $G_e=0\bmod N^m$ with $\gcd(N,\text{all coordinates})=1$. This finite distribution makes no assertion about which residues lift. CRT gives the product of the uniform primitive root distributions at $r^m$ and $s^m$. The same bounds below hold for the primitive $p$-adic density (Leray measure on the integral cone, normalized to total mass one). For rational outputs it suffices to approximate the specified split-prime marginal after primitive normalization; multiplying a primitive residue by a unit does not change the test. No independence of global marginals is then needed.

At layer $j=0,\ldots,e-1$, the equation, after previous exact divisions, is $F(X,Y,Z)-N^{3(e-j)}A(W)=0$. For residue outputs the known precision at this layer is at least $N^{m-3j}$. The inert norm forces $r\mid X$ coordinatewise. Test the content of $X$ against $N$. If $s\mid X$ also, reducing successively modulo $s^2,s^3$ and using the inert norm $V$ forces $s\mid Y,Z$. Test their contents against $N$. Either some test gives a factor or all nine coordinates are divisible by $N$; divide the nine by $N$ and continue. These divisions are well-defined to the required next precision on any integer representatives. No factor in $e$ layers requires $s^e\mid X,Y,Z$, with $W$ nonzero modulo $s$ by primitivity. For $e=1$ the first test alone reveals whenever $X\not\equiv0\bmod s$.

Put $p=s$. Normalize counts at level $h$ by $p^{-(8+k)h}$. The residues with exactly one of the three split $X$ coordinates zero and both others nonzero are regular. They have normalized mass
\[
                         M_{\rm simple}=3(1-1/p)^2
\]
at every level. On the possible-failure chart scale all nine old coordinates by $p^e$ and divide the equation by $p^{3e}$. The measure factor is $p^{-9e+3e}=p^{-6e}$. The reduced equation modulo $p$ is
\[
                 x_1x_2x_3=r^{3e}A(W),\quad W\ne0,
\]
with six free coordinates. It is regular even at a zero target: some $W$-derivative is a unit. If $z=\#\{W\in\mathbb F_p^k\setminus\{0\}:A(W)=0\}$, the exact normalized mass of this chart is
\[
 M_{\rm deep}=p^{-6e}\frac{(p^k-1-z)(p-1)^2+z(3p^2-3p+1)}{p^{k+2}}.
\]
Both formulas also hold at any finite $h\ge3e+1$. Indeed, after scaling, the nine new variables range modulo $p^{h-e}$ and $W$ modulo $p^h$. Their equation has precision $h-3e$; counting the free extra digits contributes exactly the same $p^{-6e}$ to the normalized count. The initial simple chart is disjoint from the deep chart. Other charts can only improve the lower bound $M_{\rm simple}/(M_{\rm simple}+M_{\rm deep})$ for success: failure is contained in the deep chart, not in their union.

For $k=1$, $z=0$, so $M_{\rm deep}=p^{-6e}(1-1/p)^3$ and failure has probability $<1/(3p^{6e})$. For every $k$, $M_{\rm deep}<3p^{-6e}$, giving failure $<p^{-6e}(1-1/p)^{-2}$. A sampler at total variation distance at most $1/4$ still has constant success. Trial-divide $2,3$, handle squares, and repeat the public field choices; even one specified orientation occurs with probability at least $1/196$. A bad field trial cannot make a verified gcd spurious. With $e=1$ all modulus and form coefficients have $O_k(\log N)$ bits. A uniform sampler of primitive congruence roots on these **publicly seeded** inputs therefore suffices for randomized polynomial-time semiprime factoring. This is not a consequence of a circle-method asymptotic, nor have we shown it follows from a polynomial-time oracle for any rational point on all smooth cubics.

## Why a random tangent at the given point samples the wrong chart

Let $P$ be the displayed seed, and let $d$ be an integral tangent direction. Write $G_e(P+\lambda d)=\lambda^2 L_2(d)+\lambda^3 G_e(d)$. Where defined, the residual intersection has coordinates $G_e(d)P-L_2(d)d$. The coefficient $L_2(d)$ is divisible by $N^e$: the old cubic Hessian is linear in the old part of $P$, and the padding coefficient contains $N^{3e}$. Consequently all nine old output coordinates are divisible by $N^e$ before primitive normalization. Its first padding coordinate reduces to $U(d_X)\bmod N$.

The linear tangent equation, divided by $N^{2e}$, reduces to $\operatorname{Tr}_K d_X=0\bmod N$. Its scalar $X$ pivot is exactly $3$. One can sample all other coordinates uniformly modulo $N$ in a denominator-cleared integral tangent frame (multiply the free coordinates by $3$ before back substitution). This gives a uniform trace-zero $X$ at each input prime. At $r$ its norm vanishes only at zero, a fraction $1/r^2$. At $s$ the product vanishes on three distinct lines in the trace-zero plane, a fraction $(3s-2)/s^2$. Except on their union, the first padding coordinate is a unit at both primes, the residual intersection is defined, and primitive normalization preserves the deep divisibility at both places. The $e$-layer test then fails. Thus its success for this explicit public one-tangent sampler is at most $1/r^2+(3s-2)/s^2$, versus near one for the local measure. The estimate does not cover arbitrary nonuniform tangent directions or arithmetic postprocessing of the full point.

## A coefficient test for all-points gcd proposals

Fix $n\ge10$. Input a geometrically smooth homogeneous cubic $G\in\mathbb Z[x_1,\ldots,x_n]$, $N=pq$ for distinct primes, and an explicit list of homogeneous integral polynomials $E_j$ in its coordinates. The list length, total degrees and coefficient bit lengths must be polynomial in the input bit length; in particular this is not a succinct circuit model for polynomials of exponential degree. There is a deterministic polynomial-bit procedure with the following alternative:

* It returns a proper divisor of $N$ without querying any point solver.
* There is a primitive integral point $P$ on $G=0$ such that for each $j$, either $E_j(P)=0$ or $v_p(E_j(P))=v_q(E_j(P))$.

The procedure need not find the point in the second case. The conclusion applies simultaneously to block contents, to fixed homogeneous numerators and denominators, and to stripping whole powers of $N$ before taking any of these gcds. It does not cover arbitrary numeric tests on the answer, an extractor specific to short points, or a general adaptive integer algorithm. The approximation theorem used below does **not** prove a polynomial bit bound for this avoiding point. In particular this is a criterion for proposed *all-rational-points* reductions, not an unconditional black-box separation for polynomial-output solvers.

### 1. Reach a model with a common type of component

Remove small factors by trial division. In particular take $p,q>3$; a polynomial cutoff for the specialization below is specified there. Over either residue field, the essential number $d$ of variables of the cubic equals the rank of its directional-derivative map $v\mapsto D_vG$ into quadrics: a vanishing partial removes a variable in characteristic $>3$. Perform Gaussian elimination simultaneously modulo $N$. A nonzero nonunit pivot already gives a factor. Otherwise the same pivots construct a basis change with determinant prime to $N$ placing all essential variables first at both primes. Lift its entries to integers of size $O(N)$. If $d\le3$, scale the first $d$ coordinates by $N$ and divide the resulting equation by $N$. This is integral; the case $d=0$ removes common content. Repeat.

The nonzero homogeneous gradient resultant has coefficient degree $h=n2^{n-1}$. Under substitution $T$ it scales by $(\det T)^{3h/n}$; a scalar denominator $N$ divides it by $N^h$. Thus each step decreases its valuation at each input prime by $(n-3d)2^{n-1}>0$. There are $O_n(1+\log(2H(G))/\log N)$ steps. Intermediate coefficients and the accumulated matrix $T$ gain $O_n(\log N)$ bits per step. Only a numerical bound on the initial resultant is needed. This is where [strict minimization](../claims/cubic-strict-minimization-factoring.md) changes at ten: the public $d=3$ move, neutral for nine, is now strict.

Write $g$ for the terminal model, so $G(Tx)$ is a nonzero scalar times $g(x)$. At each input prime its essential dimension is at least four. Over the algebraic closure a product of three linear forms has essential dimension at most three. Therefore $\bar g$ is either geometrically integral of degree three, or a linear times a geometrically irreducible quadratic, both simple. There is a **unique nonlinear geometric component**, defined over the residue field and of degree at least two. The two primes need not have the same factorization type.

### 2. Read its generic valuation without knowing the primes

Choose a vector $v=(1,v_2,\ldots,v_n)$ with $g(v)$ a unit mod $N$, or factor $N$ in trying. The grid $v_i=0,1,2,3$ suffices since the dehomogenized cubic is nonzero at each prime. Put $x_1=t$, $x_i=v_i t+u_i$ for $i>1$, and divide by $g(v)$ to make $g$ monic in $t$. All denominators here are units at $N$. At either prime each geometric factor has its full total degree as its $t$-degree, since the product of the leading coefficients is nonzero. The $t$-discriminant $\delta(u)$ is nonzero modulo each prime by squarefreeness and characteristic $>3$.

For each $E_j(Tx)$, and each individual coordinate of $Tx$, form its multiplication matrix $M$ in the rank-three algebra with basis $1,t,t^2$, reducing modulo $g$. Include the just-made linear change in $x$. If the reduced polynomial is zero over $\mathbb Q(u)$, the readout vanishes identically. Otherwise $\det M\ne0$: the smooth characteristic-zero cubic is geometrically irreducible, so its monic polynomial is irreducible over $\mathbb Q(u)$. Let $c_i$ be the integer gcd of all coefficients of all $i$-rowed minors of $M$, after clearing denominators prime to $N$. If the two valuations of some $c_i$ differ, divide by all whole powers of $N$ and take a gcd. Otherwise the following generic quantity agrees at the two primes:
\[
                         v(c_2)-v(c_1).
\]

Here is why it denotes the valuation on the nonlinear component. Give $\mathbb Q_p(u)$ the Gauss valuation (minimum coefficient valuation on polynomials) and complete. The monic cubic has separable squarefree reduction over $\mathbb F_p(u)$, either one field of degree three or fields of degrees one and two. Its integral algebra over this complete DVR is consequently a product of unramified extension rings of those degrees. In each ring multiplication by the readout is a unit times a scalar $p^{a_i}$. Its three Smith exponents are the $a_i$ repeated with their respective residue degrees. The **middle** exponent is the one on the nonlinear component, including when the linear branch has a smaller or a larger valuation. The determinantal-divisor formula for the middle exponent is exactly $v(c_2)-v(c_1)$. Polynomial arithmetic, the three-by-three minors and their contents take polynomial bit time for fixed $n$; reducing a polynomial of degree $D$ uses $O(D)$ substitutions of a monic cubic and only polynomially many monomials. No factorization over an unknown residue field is part of the algorithm.

### 3. Realize the common valuations at both bad primes

This step concerns actual specializations, not just the height of a symbolic norm. Fix $p$. Work over the $p$-adic completion of the coefficient ring $\mathbb Z_p[u,\delta^{-1}]$. Modulo $p$, the algebra of the monic cubic splits into its distinct factors over this ring, since their resultants divide the discriminant up to units. Each factor ring is a domain modulo $p$, embedded in its fraction field over $\mathbb F_p(u)$. The idempotents lift uniquely in the completed algebra. If the generic valuation on a factor is $a$, the readout in its lifted factor is divisible by $p^a$ already over the localized completed ring: generic vanishing modulo $p$ is vanishing in that domain, so divide by $p$ and iterate. This gives a lower bound $a$ at **every** specialized root on that branch away from $\delta=0$.

For each nonidentically zero tested readout, also avoid the zero set of the reduction of $p^{-v_p(\det M)}\det M(u)$. These are nonzero polynomials. At a remaining residue of $u$, the specialized norm has exactly the generic valuation. It is the product of the three specialized readout values on the roots, counted over an unramified splitting field. Each root already has at least its branch's generic valuation, so every one has equality. This argument handles large valuations without a degree bound for symbolic Hensel factors.

There is a rational residue on the nonlinear component satisfying all the avoidances when $p$ is sufficiently large. The component is an absolutely irreducible affine hypersurface of degree at most three, with at least $p^{n-1}-C_n p^{n-3/2}$ points by the uniform bounded-degree Lang–Weil estimate. The exceptional polynomial in $u$ has degree $D_*\le6+3\sum_j\deg(E_j)+3n$, including the coordinates: the discriminant has degree six and a homogeneous degree-$d$ readout has norm of degree at most $3d$. Its zero set in the $u$-space has at most $D_*p^{n-2}$ points and each fibre has at most three points. Trial division up to $4(C_n+3D_*+3)^2$ suffices, using any fixed effective Lang–Weil constant for degree at most three in $n$ variables. This handles small primes rather than assuming that generic open sets have rational residues over every finite field. At a chosen residue $\partial_tg$ is a unit; Hensel gives an integral local point. Repeat at $q$.

Choose precision high enough to preserve every finite valuation and the nonzero coordinate at each place. CRT gives one simultaneous integral congruence class $b\bmod N^h$ for the terminal model. Apply [Browning–Heath-Brown, *Integral points on cubic hypersurfaces*, Theorem 1](https://arxiv.org/abs/math/0611086) to $g(b+N^h z)$. Its leading cubic is smooth in $n\ge10$ variables. Our local points handle $p,q$. At other primes the translation and scalar are invertible locally and the homogeneous cone has points; even nonsingular local points exist there by smoothness and the ten-variable solubility theorem. The congruence theorem gives an integral zero in the designated class. Mapping it by $T$ gives a nonzero vector on the original cubic. The coordinate tests imply equal $p,q$-valuations of the integer content of this vector. Removing the content therefore preserves equality of valuations for each homogeneous readout. No bound for the new global height is inferred from this construction.

## Several generic queries do not descend to the hard nonary section

There is also a function-field version, distinct from the coefficient algorithm. It applies to **generic points**, not to adaptive machine queries on explicit integers. Let $k=\mathbb Q(t)$ with the $t$-adic DVR. Use any two fixed cyclic cubic fields $K,L$ over $\mathbb Q$ and the nonary form
\[
 U_K(X)-tU_L(Y)-t^2U_L(Z)+t^3H,
\]
with cubic $H$ integral at $t=0$. One can keep the section $Z=0$ and ensure geometric smoothness: take $H$ constant in $t$, equal to the difference between the smooth Hadamard model at $t=1$ from the [section construction](2026-12-09-cubic-norm-shell-descent.md#make-the-cubic-smooth-without-changing-the-extraction) and the first three terms at $t=1$. The specialization at $1$ is smooth.

After any finite tower of free rational parameters, generic points on arbitrary smooth cubics in at least ten variables over the preceding field, and finite extensions of degree prime to three, this nonary form still has index three. Start with $v(t)=1$ and both constant cubics fields over the residue field. For free parameters use the Gauss extension. For a generic-cubic step run the essential-variable normalization over the current DVR at its uniformizer. Its strict resultant-valuation decrease gives a model with a simple geometrically integral nonlinear component. The local ring of the total-space model at that component's generic point is a DVR with the same uniformizer: in the ambient regular scheme the special fibre is generically reduced there, and the local ring modulo the uniformizer is a field. Its residue function field is regular over the old residue field. Thus both cyclic cubic fields stay fields. For a finite extension of degree prime to three choose a place with $ef$ prime to three (the local-degree sum, with residue characteristic zero). The two constant residue cubics stay fields under this residue extension; $v(t)$ is multiplied by $e$ and stays nonzero modulo three.

At the resulting valuation normalize a proposed point to be primitive, and write $a,b,c$ for the minimum valuations of its three coordinate blocks. Because the residue norm blocks are field norms, the norm-term valuations are $3a$, $v(t)+3b$, $2v(t)+3c$. Their residues mod three are distinct; their minimum is at most $2v(t)$, below the perturbation. Thus no point exists, even after a further extension of degree prime to three. A rational line section gives a zero-cycle of degree three, proving index exactly three. This cubic analogue of the [quinary index obstruction](../claims/generic-quinary-oracles-preserve-masked-index.md) rules out a generic rational parametrization or finite generic descent of that kind. It does not contradict the rational solubility at complementary integer specializations, and does not preclude methods using bit operations, arithmetic branching, or a distribution of explicit answers.

## Finite controls

Run `python3 checks/cubic_escape_wave.py`. At $N=35$ the script constructs the smooth model for Shanks parameters $(1,65)$ with auxiliary prime $11$, checks the seed, and counts the scaled $X,W$ lifts modulo $25$ for every $Y\bmod5$. The second padding coordinate tests primitive $W$ with zero target. At $N=65$ it uses the smooth cubic $x_0^3+N^2x_0\sum u_i^2+N^4\sum u_i^3$. Scaling $x_0=Nt$ and removing $N^3$ gives $t^3+tS+NC$ with $S=\sum u_i^2$, $C=\sum u_i^3$. This is smooth: at a putative critical point each $u_i$ is $0$ or $-2t/(3N)$, and the $t$-derivative forces $t=0$. Modulo both primes it has linear component $t=0$ and nonlinear component $Q=t^2+S=0$. The script computes the polynomial minor contents, then Hensel-lifts all three roots at $S=C=1$ and checks their individual valuations.

Observed output (Python 3.14.8, SymPy 1.14.0):

```text
N=35, e=1: scaled X,W lifts per Y mod 25=8000; bad mass=64/1953125; simple mass=48/25; success >= 234375/234379
N=35, e=2: scaled X,W lifts per Y mod 25=8000; bad mass=64/30517578125; simple mass=48/25; success >= 3662109375/3662109379
N=35, k=2, e=1: nonzero W at zero target=4; scaled X,W lifts per Y mod 25=352500
N=65, t: Smith exponents=(0, 0, 1), nonlinear component=0
N=65, Q: Smith exponents=(0, 1, 1), nonlinear component=1
N=65, tQ: Smith exponents=(1, 1, 1), nonlinear component=1
N=65, 65²Q: Smith exponents=(2, 3, 3), nonlinear component=3
N=65, Q²: Smith exponents=(0, 2, 2), nonlinear component=2
N=65, Q+5t: common-minor test returns 5
```
