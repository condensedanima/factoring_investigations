# Which prescribed multiquadratic norms can be lifted together?

Let $R=\mathbb Z/N$ for any odd $N>1$. We can solve and sample a system of arbitrarily many compatible relative norm equations on **one element** of a multiquadratic $R$-algebra. The test is linear algebra on the requested involutions. If every dependency among them has even length, a single ordinary binary norm solve suffices. If some dependency has odd length, recovering a lift of *random compatible data* factors $N$ when it has at least two distinct primes. The cost statements are polynomial in the explicit algebra rank and $\log N$, not in the logarithm of the rank.

The prime-window construction gives a short integer certificate for the binary norm subroutine under quadratic Dirichlet GRH. The subroutine itself is older and unconditional. Neither the simultaneous solver nor its classification assumes GRH.

## Inputs and the parity test

Take arbitrary units $d_1,\ldots,d_s\in R$, $s\ge1$, and write

$$K=R[z_1,\ldots,z_s]/(z_i^2-d_i:1\le i\le s),\qquad D=2^s.$$

Use the full rank-$D$ algebra on its squarefree monomial basis, even if some $d_i$ are squares, repeated, or dependent. The group $G=\mathbb F_2^s$ changes signs: $g(z_i)=(-1)^{g_i}z_i$. A spanning set $S\subset G\setminus\{0\}$ and elements $a_g\in K^\times$ are public. The requested equations are

$$N_g(X):=Xg(X)=a_g\quad(g\in S),\qquad X\in K^\times.\tag{1}$$

Reject an $a_g$ not fixed by $g$. Unit tests use the gcd with $N$ of the determinant of multiplication; invert a unit by that matrix or by multiplying conjugates. All calculations have polynomial bit cost in $D,\log N,|S|$.

Select a basis $I\subseteq S$. Let $\chi:G\to\mathbb F_2$ be the unique linear functional equal to 1 on $I$. First consider $\chi(g)=1$ for every $g\in S$. This is equivalent to every $\mathbb F_2$-dependency on $S$ having even support: consistency is exactly the existence of a linear functional taking value 1 on all the given vectors. Put $H=\ker\chi$. If $\chi(g)=\sum c_i g_i$, put $\eta=\prod_{i:c_i=1} z_i$ and $b=\eta^2=\prod_{i:c_i=1}d_i$. The monomial basis and the fact that 2 is invertible give

$$K^G=R,\qquad K^H=E=R[\eta]\cong R[Y]/(Y^2-b).$$

Every $g\notin H$ acts by conjugation on $E$. No roots of the $d_i$ in $R$ are needed.

## Exact compatibility, construction and running time

For $i\in I$ define $T_i(z)=a_i/i(z)$ on units, where $i$ denotes the group element, not an index of a coordinate of $K$. Each $T_i$ is an involution. Two of them commute precisely when

$$a_i j(a_i)=a_j i(a_j),\tag{2}$$

since $T_iT_j(z)=(a_i/i(a_j))\,ij(z)$. Equation (2) is necessary for a common fixed point. Check it for every pair in $I$. If the tests pass, compose the $T_i$ to get an action $T_h$ of $G$ on the units. With $c_h=T_h(1)$,

$$T_h(z)=c_h(hz)^{(-1)^{\chi(h)}}.$$

The $D$ coefficients $c_h$ are computed, for example, by adjoining one basis index $i$ at a time and setting $c_{i+h}=a_i/i(c_h)$ for earlier $h$. For each extra $g\in S$ test $a_g=c_g$. This test is necessary: the basis word and the prescribed map have the same $1/g(z)$ part. Pairwise tests alone can miss an inconsistent redundant constraint. The following construction proves sufficiency.

For $h\in H$ the map $T_h(z)=c_h h(z)$ extends to an additive map on all of $K$. Choose $u\in K$ by independent uniform coefficients in $R$ and form

$$L=\sum_{h\in H}c_hh(u).\tag{3}$$

Then $T_h(L)=L$ for every $h\in H$. Retry if $L$ is not a unit. To bound the retries, fix any prime $r\mid N$. Over $\overline{\mathbb F}_r$ the algebra has $D$ distinct coordinates (all sign assignments to the nonzero radicals), permuted regularly by $G$. For any coordinate $\xi$, $\sum_{h\in H}\xi(c_h)(\xi h)(u)$ is a nonzero linear functional: the evaluations $\xi h$ are distinct coordinate projections, and the coefficients are nonzero. It cannot vanish on the entire $\mathbb F_r$-basis, so on uniform inputs modulo $r$ its zero probability is at most $1/r$. Zeros occur on whole $H$-orbits by $L=c_hh(L)$. There are just two such orbits. Thus the failure probability at $r$ is at most $2/r$, independently of $D$. Reductions of the uniform inputs at the distinct primes are independent; repeated prime factors do not change the unit test. Ordering $r_1<\cdots<r_u$ gives $r_j\ge2j+1$, so the success probability is at least

$$\prod_{r\mid N}(1-2/r)\ \ge\ \prod_{j=1}^{u}\frac{2j-1}{2j+1}=\frac{1}{2u+1},\quad u=\omega(N).$$

Fix $i\in I$ and compute $c=T_i(L)/L=a_i/(L i(L))$. This is a **rational unit**. Indeed, for $h\in H$, commutation gives $T_h(T_i(L))=T_i(L)$; applying $T_h$ to $cL$ then gives $h(c)=c$. And $T_i^2(L)=L$ gives $i(c)=c$. These automorphisms generate $G$. Solve the single modular conic

$$v_0^2-bv_1^2=c\pmod N.\tag{4}$$

Set $v=v_0+v_1\eta$ and $X=Lv$. Each odd $g$ acts on $v$ by conjugation and $T_g(L)=T_i(L)=cL$, so $T_g(Lv)=cL/g(v)=Lv$. This gives all of (1) on the *original*, possibly repeated-prime modulus. The affine norm in (4), with unit radicand and target and odd $N$, is solvable by the published algorithms below; no other search oracle enters.

All solutions differ from $X$ by exactly the group $E^1=\{u\in E^\times:u\bar u=1\}$. In the homogeneous equations $g(Y)=Y^{-1}$ for each basis element, every even word fixes $Y$, forcing $Y\in E^1$; the converse follows for the whole odd set $S$. For an exactly uniform solution multiply $X$ by $s/\bar s$ for uniform $s\in E^\times$. This map has kernel $R^\times$ and image $E^1$. To check its image, the norm $E^\times\to R^\times$ is onto: modulo each $r\mid N$ one has a split pair or a quadratic finite field, both with surjective norm. From $r^k$ to $r^{k+1}$ correct an error $1+cr^k$ by the scalar multiplier $1+(c/2)r^k$. Compare cardinalities and use CRT. Sampling $s$ costs at most the inverse of $\prod_{r\mid N}(1-1/r)^2$, polynomial in $\log N$. In particular no approximation in a prime-center base sampler survives this last step.

## The first odd dependency

Whether or not the full $S$ passes the parity test, run the construction on $I$ alone. Reject failure of (2). Let its result be $X_0$, so all its solutions are $X_0v$, $v\in E^1$. An extra odd $g$ imposes just the equality $a_g=N_g(X_0)$. For **every** extra even $g$ the sole condition is

$$v^2=a_g/N_g(X_0),\tag{5}$$

because $g$ fixes all of $E$. The right-hand sides must coincide in $E^1$. Thus one even direction among the extras changes the remaining problem from norm representation to one norm-one square root. Counting constraints would give the wrong test: arbitrarily many odd directions can be prescribed.

For promised soluble (5) one can reduce this last step to one ordinary modular square root. Rotate its right-hand side by a uniform square $s^2$, $s\in E^1$, writing the result as $A+B\eta$. Retry until $(A+1)/2$ is a unit. At $r$ the bad case is exactly $A+B\eta=-1$: $A=-1$ and norm one force $B=0$ in the residue field of the rational coefficients. At $r\ge5$ this costs at most $2/(r-1)$ because the local norm-one group is cyclic of order $r\pm1$. At $r=3$ the split group has only the identity square; in the inert group the bad probability is at most $1/2$. The product of success bounds costs polynomially many trials, by ordering the primes as above. Given $x^2=(A+1)/2$, the element $x+(B/(2x))\eta$ has square $A+B\eta$ and norm 1; divide it by $s$. All divisions here are by certified units.

Conversely, on an odd dependency the homogeneous kernel of the **whole** system is $R[2]=\{r\in R^\times:r^2=1\}$, embedded as scalars. Indeed it is $(E^1)[2]$ by (5); for such a $v$, $v^{-1}=v=\bar v$ implies $v\in R$. Equivalently, multiplying the sign actions around any odd word with product 1 forces $v=v^{-1}$, after which every generator fixes $v$.

Draw a hidden uniform $X\in K^\times$ and give only $(N_g(X))_{g\in S}$ to a solver. These data are uniform on the image, since the norm map is a group homomorphism. Conditional on them, $X$ is uniform on a coset of $R[2]$. Whenever the solver returns a valid $X'$, $X'/X$ is a uniform scalar root of one even if the solver used its own coins. Its signs at the distinct prime powers are independent. Therefore $\gcd(X'/X-1,N)$ splits $N$ with conditional probability $1-2^{1-\omega(N)}$. This applies to success on any fraction of fresh compatible assignments, not just to an all-input solver. To generate the uniform challenge when $D$ varies, trial divide first to $4D\lceil\log_2(2N)\rceil$. If this has not split a modulus with at least two prime factors, a uniform coefficient vector is a unit with probability at least $3/4$: at most $D$ residue-coordinate tests per $r$, each failing with probability at most $1/r$. Reject nonunits. This avoids an exponential rejection cost at a small split prime. Conversely, knowledge of the factors solves (5) by local roots and CRT, or by the scalar formula above.

## What the two prime centers add

Here is a direct construction of the base conic $P^2-dQ^2=t\pmod N$ using [the arbitrary-twist sampler](../claims/arbitrary-twist-square-window-dirichlet-grh.md). It illustrates why a modular conic can be easier than a modular square root. It does not improve the known unconditional complexity of that binary problem.

Write $H_0=\lfloor\sqrt N\rfloor$. Obtain distinct primes $\ell,m\in(H_0/2,H_0]$ with masks $u^2=d\ell$, $v^2=tm\pmod N$, requiring $\ell,m\equiv1\pmod8$ and $(\ell/m)=1$. These public rejections have bounded expected overhead under quadratic Dirichlet GRH on all sufficiently large odd inputs. In the theorem's prime-count expansion the characters at 8 and at the new prime $\ell\nmid N$ are independent of those prescribed at the odd primes of $N$. The total prime-count error is $O(\sqrt{H_0}\log^2(8N\ell H_0))$, whereas the main term is $\gg H_0/(2^{\omega(N)}\log H_0)$ even after these fixed additional sign conditions. The prime-label pointwise estimate permits the rejections. This procedure does not prescribe a particular center.

Compute $a^2=\ell\pmod m$, $b^2=m\pmod\ell$ in the known prime fields; quadratic reciprocity gives the second symbol. Impose on $(x,y,z)\in\mathbb Z^3$ the four congruences

$$x=ay\pmod m,\quad x=bz\pmod\ell,\quad x=y\pmod2,\quad z=0\pmod2.$$

They have index $4\ell m$ and force $F=x^2-\ell y^2-mz^2$ to vanish modulo $4\ell m$. In the metric $B=x^2+\ell y^2+m z^2$ the covolume is $4(\ell m)^{3/2}$. The ball of radius $2\sqrt{\ell m}$ has volume $(32\pi/3)(\ell m)^{3/2}>8\operatorname{covol}$. Minkowski's theorem on a slightly smaller ball gives a nonzero vector with $B<4\ell m$. Compute a shortest vector by fixed-dimensional lattice reduction and enumeration on this integral Gram matrix. Now $|F|<4\ell m$ forces $F=0$. Divide out the ordinary integer content. This yields the extra size certificate

$$x^2=\ell y^2+m z^2,\qquad x^2<2\ell m,\quad 0<y^2<2m,\quad 0<z^2<2\ell.$$

Here $B=2x^2$ on the cone; neither $y$ nor $z$ can vanish since both coefficients are nonsquare primes. If $z$ is a unit modulo $N$, put $P=xt/(vz)$ and $Q=(u/d)yt/(vz)$. If $z$ is a nonunit it already gives a proper gcd for large $N$, but an affine solution need not rely on splitting. For the primitive point $U=(x,y,z)$ replace it modulo $N$ by $V=F(s)U-2B_F(U,s)s$ for a uniform $s\in R^3$, with $B_F$ the symmetric bilinear form of $F$. Then $F(V)=0$. Its last coordinate is a nonzero quadratic polynomial modulo each $r\mid N$: if $z\ne0$ its $s_1^2$ coefficient is $z$, and if $z=0$ one of $x,\ell y$ is nonzero by primitivity. Retry until the last coordinate is a unit, at the same success bound $\prod(1-2/r)$ as in (3), and apply the affine formulas to $V$. Finite smaller moduli may use the published base algorithm or dovetail exact enumeration. The two masks rescale the variables; this proof does not extract a new root of either individual prime at $N$.

## Prior scope and checks

* [Pollard–Schnorr, *An efficient solution of the congruence*](https://doi.org/10.1109/TIT.1987.1057350), [local PDF](../papers/pollard-schnorr-modular-conic.pdf): Theorem 2, p. 705, gives expected $O((\log N)^2\lceil\log\log|k|\rceil)$ arithmetic operations on $O(\log N)$-bit integers in its nontrivial parameter range, for unit $k,m$ and odd modulus, under GRH (the cited prime estimate in §V uses a quadratic-field zeta function). Theorem 4, p. 707, gives the quadratic-integer coefficient extension. These theorems seek a solution rather than a uniform one; uniformity from the norm-one action is elementary.
* [Adleman–Estes–McCurley, *Solving bivariate quadratic congruences in random polynomial time*, pp. 17–28](https://doi.org/10.1090/S0025-5718-1987-0866095-8), remove GRH. The unit case here satisfies their nonsingularity condition: the affine polynomial $x^2-b y^2-c$ has ternary determinant $8bc$ in the doubled Hessian convention. [Estes–Adleman–Kompella–McCurley–Miller](https://www.cs.cmu.edu/~glmiller/Publications/EstesAKMM.pdf), [local copy](../papers/estes-adleman-kompella-mccurley-miller-modular-conics.pdf), Problems I–IV and Theorems 1–3, pp. 2–4, explicitly reduce the **exact** norm equation over quadratic integer coefficients to the rational problem when $\gcd(N,\operatorname{Nm}(KM))=1$. Their temporary rational scalar in Problem III is removed in Problem IV. We do not claim the quadratic-coefficient solver as new.
* [Dwilewicz–Mináč–Schultz–Swallow, *Hilbert 90 for biquadratic extensions*, Theorems 2 and 4](https://arxiv.org/pdf/math/0510154), discuss compatible coboundaries and norm groups over fields. Above, we prescribe the *norms* at a family of involutions over an unfactored finite ring. Direct construction (3) avoids decomposing that ring, including at primes where two integer radicands define the same residue class.

[Standalone exact check](../checks/2026-12-06-prime-center-descent.py), run with `python3 checks/2026-12-06-prime-center-descent.py`, CPython 3.14.8, standard library. At $N=77$ the radicands are $3,6,-1$ and the prescribed flip masks are $1,2,4,7$. The check constructs a lift using just the targets, verifies every one of the 80 predicted completions, then adds flip 3. Its 20 possible values give fibers of size four, with scalar ratios $1,34,43,76$ on the planted one. Negating just the flip-7 target passes **every** pairwise compatibility test but fails the redundant-direction test. A repeated-prime fixture solves prescribed opposite norms $2,-2\pmod{49}$, where the naive sum of the two targets vanishes. The two-prime fixture uses $N=101\cdot113$ and $47^2=73\cdot3^2+97\cdot4^2$, testing all mask orientations. The final independent arithmetic control applies the quadratic-coefficient scalar/swap method twice to one nonscalar input; it is not needed for the spanning-set theorem.

The transfer gap is specific. The [paired-ideal construction](2026-12-05-paired-ideal-coupling.md) controls two reductions of a common element. In the unramified finite algebra considered here, compatible constraints on the even-dependency side leave a whole quadratic norm-one fiber that we can sample. Giving an independently prescribed odd closing relation instead leaves the hidden scalar square root. Prescribing the closure from the lift just constructed keeps the planted sign. This does not prohibit other class-group, Rédei-symbol or real-distance computations, or a general recursive descent; the correction in the [norm-descent log](2026-12-05-recursive-norm-inventor.md) still applies. No prediction of the full-center Fourier statistic or unconditional factor of an arbitrary input follows from the solver.
