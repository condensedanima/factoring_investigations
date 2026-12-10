# A square-norm word for a projective matrix over an unfactored ring

Sardari's two-square search starts after a modular square root has fixed the residue classes of its first two coordinates. Reversing the search gives a quantitative obstruction. At a uniform Gaussian torus target modulo an odd semiprime $N$, even an exhaustive search of all complementary norms $J\le N^{1-\delta}$ reaches only $N^{-\delta+o(1)}$ of the targets for a polynomial menu of word norms $M\le N^C$. This allows complete factorizations on both sides for free. The exponent bound does not cover a $J$ that saves only one bit. There is also an exact height threshold: a rational unit quaternion that is scalar modulo $N=pq$ with different local signs has integral norm denominator at least $(p^2+q^2)/2$, with equality attainable.

The [oriented binary norms](../claims/crt-oriented-norm-square-classes.md) get their signs at auxiliary primes with known factorizations. Here the missing sign is at $p$ or $q$. The [CM correspondence calculation](2026-12-05-modular-correspondences.md) distinguishes local labels from a public procedure for choosing them. The distinction already matters for matrices of size two.

## The part of a projective word that yields the factor

Let $R=\mathbb Z/N$, where $p,q$ are distinct odd primes, and $n=\operatorname{bitlength}(N)$. In this note projectivizing means quotienting by **all** scalar units. The image of $\mathrm{SL}_2(R)$ in $\mathrm{PGL}_2(R)$ is its quotient by $\mu_2(R)$ of size four. Quotienting by just $\{\pm I\}$ leaves an extra bit in the input. The two conventions agree at a prime.

On the chart where the upper left entry of a sampled determinant-one matrix $A$ is a unit $a$, publish only

$$B=a^{-1}A=\begin{pmatrix}1&b\\ c&bc+t\end{pmatrix},\qquad t=a^{-2}.$$

One can sample this chart directly with uniform $a\in R^\times$ and independent uniform $b,c\in R$. It is exactly the conditional law for uniform $A$, by the displayed parametrization; the chart has mass $\prod_{r=p,q}r/(r+1)$. A nonzero nonunit pivot gives a divisor. Conditional on $B$, $a$ is uniform on its four possibilities. The navigator must not receive $a$ or the sampler's coins.

If $W$ represents $[B]$ and has determinant $m^2$ with $m$ a known unit modulo $N$, then $W=\lambda B$ in $R$ and $u=m/\lambda$ satisfies $u^2=t$. Here $\lambda=W_{11}$; on any chart one can instead read the scalar matrix $WB^{-1}$. This applies to quaternion words under a norm-to-determinant identification. A projective word suffices if its letters have evaluable matrix representatives with known square product determinant. No integer reconstruction of the product is necessary. Comparison with the sampler's $a^{-1}$ splits with probability exactly $1/2$ conditional on success: two of four ratios are mixed. If the navigator succeeds on an $\epsilon$ fraction of uniform chart inputs, the same success probability applies to extracting a root of **any** given unit square $t_0$: set $t=s^2t_0$ for uniform $s\in R^\times$, choose $b,c$ independently, and divide the returned root by $s$.

Public determinant-one shears reduce $B$ to $\operatorname{diag}(1,t)$ by subtracting $c$ times row one from row two, then $b$ times column one from column two. They do not solve the last diagonal. Sending the actual determinant-one $A$ to a lift algorithm instead gives the algorithm a preferred orientation. Returning that same orientation, regardless of how complicated the word is, yields no factor.

## An explicit lift with a strictly smaller auxiliary

Take the centered integer $D\equiv t\pmod N$, $|D|\le (N-1)/2$, and integral representatives of $b,c$. The integer matrix with rows $(1,b),(c,bc+D)$ represents $[B]$ and has determinant exactly $D$. Thus the indefinite split norm *can* be made strictly shorter in bits on every chart input. Even with the complete factorization of $|D|$, the known modular root of $D$ belongs to the sampler. Factoring its determinant into letters does not give modular roots for those letters: at $N=77$, $D=15=3\cdot5$ is a square, but neither prime is a square modulo 7. If $D$ is an integer square the lift works; this occurs on $O(N^{-1/2})$ of uniform chart inputs.

There is a reason that pooling polynomially many such factorizations fails. For $L\le n^A$ independent chart draws, their signed rational determinant classes are all linearly independent with probability $1-O_{A,K}(n^{-K})$ for every fixed $K$. To see this, each centered $D$ has point probabilities at most $4/\varphi(N)=O(1/N)$. Pick $y=n^B$ with $B>2A+K+2$. The chance that two draws share any prime $\ell>y$ is $O(L^2\sum_{j>y}j^{-2})=O(L^2/y)$, since $\Pr(\ell\mid D)=O(1/\ell)$. A nonzero integer whose squarefree part has no prime above $y$ has absolute value $h^2v$ with $v$ $y$-smooth. For $s=1-1/(2B)>1/2$, the number of such integers up to $N$ in magnitude is at most

$$2N^s\zeta(2s)\prod_{\ell\le y}(1-\ell^{-s})^{-1}=N^{1-1/(2B)+o(1)}.$$

The log Euler product is $O_B(\sum_{j\le y}j^{-s})=O_B(\sqrt n)$. A union bound now gives every row a prime of odd valuation private to it. No choice of an odd exponent on any row can make their product a rational square. If only even exponents are used, the corresponding product of the modular roots agrees up to global sign with the integer/rational root. This bound concerns multiplicative combinations of these sampled determinants, not arbitrary uses of their factorizations or adaptive changes of chart. By contrast, a word algorithm whose outputs always belonged to a list of $L$ rational norm square classes would not need roots of those classes in advance: two successful independent hidden-lift draws in the same class yield two roots of the same class, and comparing them splits with probability $1/2$. Testing whether their integer norm product is square suffices. The centered-determinant construction fails to concentrate in such a list.

## Where the normalization enters the sphere search

[Sardari, *Complexity of strong approximation on the sphere*](https://arxiv.org/pdf/1703.02709), §1.2, (1.7)–(1.8), gives the quaternion-to-path correspondence. For his navigation the level is a **prime** $q\equiv1\pmod4$, with fixed prime generator norm $\ell\equiv1\pmod4$ and $q$ a square modulo $\ell$. The matrix formula uses square roots of $-1$ and $\ell$ in the prime field. Theorems 1.2 and 1.5 assume integer factoring and Conjecture 1.1; Theorem 1.10 solves the sphere problem with two zero coordinates and *specified* congruence residues. In the general-vertex decomposition, Lemma 3.4 explicitly takes finite-field square roots as well. None of these is a composite-level projective normalization theorem. To separate the main difficulty from constructing a Hamilton-to-matrix isomorphism over $R$, work directly in quaternion coordinates, or grant the isomorphism. In particular we do not assume that $-1$ has a root modulo every $N$.

Consider a torus target $[a:b:0:0]$, with $d=a^2+b^2$ a square unit in $R$, and try the usual even word norm $M=\ell^{2j}=m^2$, coprime to $2N$. Write $Q(x)=\sum_{i=0}^3x_i^2$. A candidate lift satisfies

$$Q(x)=M,\qquad (x_0,x_1)\equiv\lambda(a,b)\pmod N,\qquad x_2,x_3\equiv0\pmod{2N}.$$

Hence $\lambda^2d=M\pmod N$. Given one such $\lambda$, choose parity-correct residues $(r_0,r_1)\equiv\lambda(a,b)\pmod N$, $r_0$ odd and $r_1$ even. The integer $k_0=(M-r_0^2-r_1^2)/(4N)$ exists. Put $x_i=r_i+2Nu_i$ for $i=0,1$. Sardari's affine lattice and its residual two-square test (§3.1, (3.1)–(3.3)) become

$$r_0u_0+r_1u_1\equiv k_0\pmod N,\qquad
J=\frac{k_0-r_0u_0-r_1u_1}{N}-u_0^2-u_1^2=u_2^2+u_3^2.$$

Now factoring $J$, or recognizing a prime $J\equiv1\pmod4$ and representing it, makes sense. Before the normalization the public ratio $[a:b]$ specifies the homogeneous **direction** of the lattice normal, not its translated coset. A uniformly guessed unit scale satisfies the necessary congruence with probability $4/\varphi(N)$, even before imposing it modulo $N^2$. The four scalars are not a publicly indexed four-entry list. If one uses the sampler's known norm-one lift and takes scale $\pm m$, the resulting path is prescribed to have that same global sign class. Taking an odd length with a fixed nonsquare rational norm twist changes the right-hand side of the scale equation; it does not linearize it.

One can also try leaving $m$ variable and first choosing the factor $e=m-x_0$ of $m^2-x_0^2$. On the chart $(a,b)=(1,t')$, the sphere equation and $x_1\equiv t'x_0$ then imply

$$t' x_1^2-2e x_1-t'e^2\equiv0\pmod N.$$

Its discriminant is $4e^2(1+t'^2)$. Choosing or fully factoring a small unit $e$ leaves the original discriminant class. A proper nonunit $e$ already splits $N$.

## Running the search in reverse

The projective image $T_N$ of the Gaussian norm-one torus has

$$|T_N|=\frac{(p-\chi_p(-1))(q-\chi_q(-1))}{4}\asymp N.$$

Locally the norm-one group has order $r-\chi_r(-1)$ by the split algebra or the finite-field norm, and projectivization removes two signs. This distribution is public: if $z$ is uniform among units of $R[i]$ (sample coefficients and test the gcd of the norm), $z/\bar z$ is uniform in the norm-one group. Locally the kernel is the scalar units, so the image has the stated order. Project to forget the signs.

At two primes $1\bmod4$, grant a root $\iota^2=-1\bmod N$, as in the split matrix model. Then the shear-reduced vertex $\operatorname{diag}(1,t)$ corresponds to $[a:b]=[(1+t)/2:(1-t)/(2\iota)]$, with $a^2+b^2=t$. As $t$ runs over the unit squares, this parametrizes $T_N$ bijectively. Thus in this case a uniform full matrix on the unit chart gives exactly the torus distribution after shearing. Independently, for a uniform *full* projective Hamilton target, any polynomial menu $M\le N^{3-\delta}$ covers fraction $N^{-\delta+o(1)}$: the number of vectors of norm $M$ is at most $M^{1+o(1)}$ by summing $r_2(k)r_2(M-k)$, and there are $\asymp N^3$ targets. The complementary-$J$ estimate below uses the two-coordinate torus.

For a given $M$ try $J$ *first*, represent it by two squares, then factor and represent

$$K=M-4N^2J=x_0^2+x_1^2>0.$$

Every representation gives a projective direction to compare to the target. It can work: at $N=221$, $M=5^{10}$, the vector $(2929,458,442,884)$ has $J=5$. But for each $J$ there are at most $r_2(K)\le4\tau(K)$ directions, including all Gaussian factor choices. They are determined before seeing the target once $N,M,J$ are fixed.

Fix $C$ and allow $L=\operatorname{poly}(n)$ norms $M\le N^C$, with the menu determined by $N$ and any randomness independent of the target. This includes all lengths $O(\log N)$ for a fixed generator norm. The eventual choice among the menu, which $J$ to use, and how to factor the integers may depend arbitrarily on the target. The fraction of $T_N$ admitting *any* word in this search with $J\le V$ and $K\le B$ is at most

$$\frac{L N^{o(1)}}{|T_N|}\min\left(1+V,\ 1+\frac{B}{4N^2}\right).$$

Indeed $K$ ranges over one progression modulo $4N^2$ and each admissible $J$ determines $K$; the elementary divisor bound gives $\tau(K)=N^{o(1)}$ uniformly for $K\le N^C$. Dropping non-backtracking and parity restrictions can only increase the count. Consequences:

* For any fixed $0<\delta<1$, $J\le N^{1-\delta}$ reaches at most $N^{-\delta+o(1)}$ of the targets, even if the search knows which $J$ to use. Likewise for $K\le N^{3-\delta}$, and hence for $M\le N^{3-\delta}$. If the proposed smaller integer to factor is **$K$** with fewer than $n$ bits, there is at most one $K$ per norm, giving fraction $N^{-1+o(1)}$.
* Trying polynomially many $J$'s fixed independently of the target gives fraction $N^{-1+o(1)}$ even when they are large. The same holds for uniform blind $J$ independent of the target per attempt. Granting both factorizations and skipping the cost of listing the representations does not improve coverage.
* An increasing-radius enumeration of *all* projective lattice points $(x_0,x_1)\equiv\lambda(a,b)\bmod N$ also has a cost. Except on $N^{-\delta+o(1)}$ of the targets it has no hit with $x_0^2+x_1^2\le B=N^{3-\delta}$. A square of side $\sqrt{B/2}$ fits in this disk. Each complete $2N$-by-$2N$ tile contains $\varphi(N)$ pairs with unit scale and the required odd/even parities. There are $\gg B/N^2$ such tiles for fixed $\delta<1$. The enumeration must pass $\gg B/N=N^{2-\delta}$ candidates before success on those inputs. This is not a lower bound on methods that find the right translated lattice without enumerating the projective one.

These bounds do not exclude $J$ just below $2^{n-1}$ chosen in a useful way *from the target*, or a norm $M$ adaptively chosen outside the stated menu. Existence or abundance of prime residuals for **specified** residue classes would do nothing to locate that $J$. Also, $b>1$ recursive calls per node that each save only one bit give a $b$-ary tree of depth up to $n$, not a polynomial bound. With a fixed fractional bit contraction and a constant number of calls this bookkeeping would instead be polynomial; the coverage estimate rules out that contraction for a typical target in this search. A primality-only subroutine has no recursion cost, but its input still has to be located.

## Short representatives and the exact height of a mixed scalar

One scale-free approach is to reduce the lattice of all integral vectors in the published projective direction. In a Gaussian plane it has index $N$; Gauss reduction can give a vector of squared length at most $2N/\sqrt3$. If two vectors $v,w$ are in the same projective direction modulo $N$, every $2$-by-$2$ minor of $(v,w)$ is a multiple of $N$. When $\|v\|\|w\|<N$ all minors vanish over the integers. Thus *all* candidates of norm strictly below $N$ on one line are rationally proportional, in any dimension. Factoring their norms cannot supply a second short orientation. In the Gaussian plane only $O(\sqrt N)$ projective directions can have a positive integer-square norm below $N$: a primitive Pythagorean triple has hypotenuse $\le\sqrt N$ and comes from a coprime pair $(u,v)$ with $u^2+v^2\le2\sqrt N$, including axes separately. This gives probability $O(N^{-1/2})$ on $T_N$. In four Hamilton coordinates even an arbitrary norm below $N$ gives only $O(N^2)$ integer vectors against $|\mathrm{SL}_2(R)|/4\asymp N^3$ projective targets. This last count grants a splitting of the quaternion algebra modulo $N$; at each odd prime it is a matrix algebra.

There is a sharper statement for a closed quaternion word. Suppose

$$z=a+N(bi+cj+dk),\qquad Q(z)=h^2,\qquad h>0,\quad\gcd(h,N)=1.$$

If $z/h$ is scalar with opposite signs at $p,q$, then $h\ge(p^2+q^2)/2$. In fact $|a|<h$ and

$$(h-a)(h+a)=N^2(b^2+c^2+d^2).$$

Exactly one of $h-a,h+a$ is divisible by $p$ and that factor is divisible by $p^2$. The mixed sign puts $q^2$ in the other positive factor. Adding gives the bound. Set $a=(q^2-p^2)/2$, $h=(p^2+q^2)/2$ and $(b,c,d)=(1,0,0)$ for equality. This is a height witness using the hidden primes, not an algorithm for finding $h$. If a denominator is cleared nonprimitively, the bound still holds; it applies also to the reduced integral denominator. The proof works with any number of perpendicular square coordinates divisible by $N$.

For example, if two integral quaternion lifts in the same projective class have norms $K_1,K_2$ in the same rational square class, their first times the conjugate of the second is scalar mod $N$ with $h=\sqrt{K_1K_2}$. A mixed return requires $\sqrt{K_1K_2}\ge(p^2+q^2)/2\ge N$. Two strictly shorter norms cannot do this, even with every factorization supplied. For a mixed even-length LPS return of generator norm $\ell$ the word length must be at least $2\log_\ell((p^2+q^2)/2)$. The unrestricted height equality does not assert a word of exactly that length for fixed $\ell$. In the equality example the perpendicular residual is just one square; knowing that small residual is compatible with a mixed solution still leaves the factorization $(h-a)(h+a)=N^2$ to find.

### Does the identity avoid having to normalize a random target?

For a noncentral rational return ($b,c,d$ not all zero) with the **same** local sign, $N^2$ divides just one of $h-a,h+a$. Both are positive, so $h\ge(N^2+1)/2$. Equality occurs at $a=(N^2-1)/2$, $(b,c,d)=(1,0,0)$. Consequently **every** noncentral scalar return below this second threshold splits $N$. For a semiprime the least height among *all* noncentral returns is exactly $(p^2+q^2)/2$, since this is smaller than $(N^2+1)/2$. Merely solving at the known scale $+h$ or $-h$ cannot produce a short noncentral loop in this interval.

Try instead to find a loop by searching complementary norms at the identity. Here the direction is fixed so the preceding random-target count does not apply. Write $J=b^2+c^2+d^2>0$. For specified $(h,J)$ one integer square test on $h^2-N^2J$ finds $|a|$ if it exists; no factorization of $J$ is needed for finding the divisor. The mixed return implies, after assigning the primes and signs,

$$h-a=p^2 u,\qquad h+a=q^2 v,\qquad uv=J,\qquad 2h=p^2u+q^2v.$$

There is a separate balanced-input bound. Let $p,q\in[X,2X]$ be distinct primes and allow a menu of $L=(\log X)^{O(1)}$ heights $h\le X^A$ fixed independently of the prime pair (including the powers of a fixed letter prime of this size). The choice *from* the menu may depend on $N$. Among pairs admitting a mixed hit with $J\le V$, exchange the primes if necessary to get $u\le\sqrt V$. For fixed $h,p,u$, the positive integer $2h-p^2u\le2X^A$ has $O_A(1)$ window primes whose **squares** divide it. Thus at most $O_A(L\,\pi(2X)(1+\sqrt V))$ ordered pairs hit. For $J\le N^{1-\delta}$ this is fraction $X^{-\delta+o(1)}$, even allowing all such $J$ and any number of perpendicular coordinates. If $J$ is restricted instead to a polynomial menu of positive integers $J\le X^{O(1)}$ fixed before the prime pair, $u$ has at most $\tau(J)=X^{o(1)}$ choices per entry; the bound becomes $X^{-1+o(1)}$ in relative density. This leaves open an adaptively chosen height outside the menu or a $J$ saving only a few bits. An exact minimum-height oracle would reveal $(p+q)^2=2h+2N$, but the height identity supplies no such evaluator.

## Changing the rank or the projective encoding

Adding **four perpendicular squares** removes the residual representation problem altogether. Here is an unconditional construction testing what remains. Use $\nu=2$ or $4$ active coordinates $a_i$ with $d=\sum_i a_i^2$ a unit square modulo $N$. Fix a small odd prime $\ell\nmid N$, let $m$ be its first power at least $4N^2$, and set $M=m^2$. Seek a vector of norm $M$ in $\nu+4$ coordinates reducing to $[\boldsymbol a:0:0:0:0]$, with the last four divisible by $2N$. If a root $u^2=d\bmod N$ is supplied, set $\lambda=m/u$. Lift $\lambda a_i$ to $|r_i|\le N$, first coordinate odd and the rest even. Then $k_0=(M-\sum r_i^2)/(4N)$ is integral. Take centered $v_i\equiv k_0 M^{-1}r_i\bmod N$. Now $\sum r_i v_i\equiv k_0\bmod N$, the $x_i=r_i+2Nv_i$ satisfy $|x_i|\le N^2$, and

$$J=(M-\textstyle\sum x_i^2)/(4N^2)$$

is a nonnegative integer of $O(n)$ bits. Write $J=\sum_{j=1}^4 w_j^2$ and append the coordinates $2Nw_j$. [Pollack and Treviño, *Finding the four squares in Lagrange's theorem*, §1](https://www.pollack-math.net/finding4squares.pdf), give an unconditional randomized expected polynomial-bit-time four-square algorithm. No factoring, guess about primes, or branching on $J$ is needed. Conversely **every** successful vector gives $\lambda=(\sum a_i x_i)/d\bmod N$ and the root $m/\lambda$. Thus even for the rank-eight sphere with arbitrary full quaternion input the residual arithmetic can be made free of factoring, but normalization is still necessary. This is a sphere lift, not an octonion word decomposition. If the four perpendicular coordinates are allowed to be nonzero mod $N$, the same four-square completion works on unrelated inputs, and its output no longer has the required projective class. Also, with only two active coordinates the reverse count above is unchanged by adding any number of perpendicular squares: the bound already allowed *every* integer $J$.

In rank $d$, a lift of $[B]$ with a known $d$th power determinant $m^d$ satisfies $\lambda^d\det B=m^d$. Given a uniform hidden determinant-one lift, its ratio to another such lift is uniform in the product of cyclic scalar groups of orders $g_p=\gcd(d,p-1)$, $g_q=\gcd(d,q-1)$. Testing $\gcd(z^k-1,N)$ for $k\mid d$ separates exactly the pairs whose local orders differ, a fraction

$$1-\frac{1}{g_p g_q}\sum_{e\mid\gcd(g_p,g_q)}\varphi(e)^2.$$

For even $d$, the local two-adic order heights each have maximum atom $1/2$, hence differ with probability at least $1/2$. Only $k=2^j d_{\rm odd}$ for $0\le j\le v_2(d)$ are needed for this test. For odd $d$, primes $p,q\equiv-1\pmod d$ have trivial kernels, so even perfect normalization supplies no comparison bit there. If only one prime has a nontrivial kernel the method can split, but it still has to extract a $d$th root. This describes the scalar comparison, not the difficulty of all higher-rank group problems.

A different higher-rank map really does avoid square roots: conjugation $X\mapsto BXB^{-1}$ on traceless two-by-two matrices defines a determinant-one rank-three matrix independently of the representative. Both local signs act identically on it, so it gives the same answer for all four lifts. In general, unit-valued homogeneous forms of degrees $d_1,\dots,d_k$ whose normalized values are given specify powers $\lambda^{d_i}$. Bézout combines these to $\lambda^{\gcd(d_i)}$; the remaining ambiguity is exactly the corresponding roots of unity. Adding an odd-degree normalized coordinate to even-degree data to remove the square root distinguishes the two signs, so that coordinate cannot itself be invariant under the original projectivization.

For one quantitative limit on rational formulas, return to the chart $(t,b,c)$ above. Allow an arbitrary input-dependent choice from $L$ rational expressions $f/g$ over $R$ of degrees at most $D$ fixed before drawing the chart; this includes arbitrary tests for choosing a chart expression. The probability any defined expression squares to $t$ is at most

$$L\prod_{r=p,q}\min\left(1,\frac{2(2D+1)}{r-1}\right).$$

Locally $f^2-tg^2$ is not identically zero if $g$ is not the zero polynomial, by its $t$-adic valuation in the rational function field. A zero denominator cannot give a defined value. The polynomial zero bound on a product grid costs at most the total degree divided by the smallest coordinate set: $t$ ranges over $(r-1)/2$ squares, while $b,c$ range over the whole field. For a fixed candidate the two local events are independent by CRT; take a union bound. In particular polynomially many formulas of polylogarithmic degree cover only $N^{-1+o(1)}$ on balanced inputs. Binary powering can make the degree large, and arbitrary target-dependent integer factorization outputs need not come from such a list. This is not a general computational lower bound.

## Finite controls

[Standalone check](../checks/projective_norm_lift_dec05.py), run with `python3 checks/projective_norm_lift_dec05.py`, standard library, CPython 3.14.8. It found the four roots $13,20,57,64$ of 15 modulo 77 and checked the split fraction for every choice of lift. Of the 48 Gaussian torus targets modulo 221, 38 had a representative of norm below 221; only 6 had a square one. No target had two different primitive integral directions in that range. Reverse enumeration at $M=5^{10}$ reached 23 targets with LPS parity and primitivity; only 2 occurred with $J\le4$. The $J=5$ witness above has scales $22,56,165,199$ on the chart with first coordinate 1. The first mixed scalar heights at $N=15,65,77,87$ were respectively $17,97,85,425$. The general-rank order test gave $1/2,0,2/3,4/9,5/8$ for $(N,d)=(77,2),(55,3),(77,3),(91,3),(65,4)$. These enumerations test the equations, not an asymptotic factoring algorithm.

The rank-six and rank-eight controls use $N=35$, $m=3^8$, active coordinates $(5,7)$ and $(-1,1,1,1)$. They complete and invert all four possible normalizations for each input. In the first example neither active coordinate is a unit; the dot-product formulas do not need to invert one.

Exhaustive divisibility screens at $N=15,35$ also put the first noncentral *global*-sign return at heights $113,613$, respectively, with residual $J=1$ at both endpoints.
