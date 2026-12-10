# A mixed-height Cartier coefficient and two sparse Witt coordinates

For every odd semiprime $N\equiv3\pmod4$ with distinct factors, two ordinary big-Witt coordinates, both at index **$N$**, of the fixed rational functions
\[
 Z(T)=\frac{1-3T}{(1-T)(1-2T)},\qquad Z(T)^6
\]
recover the prime $p\equiv1\pmod4$ deterministically. The coefficient ring is the **known** ring $\mathbb Z/5^k$ with $k=O(\log N)$. For arbitrary distinct odd primes there is a randomized version at the single auxiliary prime 2. Neither reduction requires an oracle at a hidden index. The unresolved operation is reading the sparse **Witt coordinate**, not raising a rational function to a power or reading its ordinary coefficient or ghost.

On the elliptic curve itself there is a second public-index test. One coefficient of a quadratic algebraic series, evaluated in a random algebra of rank $O(\log N)$ over $\mathbb Z/N$, is zero at the supersingular prime and survives at the ordinary prime with probability at least $1/8$. This holds even for unbalanced primes. I do not have a polynomial-bit-time algorithm for extracting that coefficient or either sparse Witt coordinate. The [existing separable-root reduction](../claims/separable-root-decision-factoring.md) takes Boolean root decisions; none is used in the reductions here. The [composite Hecke calculation](2026-12-08-composite-hecke-construction.md) distinguishes a normalized sampler from an unnormalized coefficient. Here one must likewise specify *which* coefficient an algorithm returns.

## What precision two would already give

Write $R_k=\mathbb Z/N^k\simeq\mathbb Z/p^k\times\mathbb Z/q^k$. On the crystalline Tate line $H^2(\mathbb P^1/W(\mathbb F_r))$, pullback by the absolute $r$-Frobenius multiplies the hyperplane class by $r$: the inverse image of a hyperplane has degree $r$. Witt Frobenius on $W(\mathbb F_r)=\mathbb Z_r$ is the identity. Thus the scalar is independent of the basis. The determinant on $H^1$ of a good elliptic curve gives the same Tate line by cup product. Suppose a procedure outputs even just this **componentwise** scalar $c$ in $R_2$. Then
\[
 c\equiv p\pmod{p^2},\quad c\equiv q\pmod{q^2},\qquad
 (c/N)^{-1}\bmod N=p+q.
\]
Indeed $c$ is divisible by $N$; its quotient is $1/q\bmod p$ and $1/p\bmod q$. The least positive inverse is the actual sum since $p+q<N$. At $N=35$ the scalar is $105$, giving $3^{-1}\bmod35=12$. Conversely the factors construct $c$ by CRT. This equivalence holds also when both elliptic reductions have the same type; it needs no elliptic curve at all. The public generator $N$ gives the same ideal in $R_2$ as $c$, but generally a different generator. Pulling a coordinate back by $X\mapsto X^N$ has degree $N$ on both fibers, not degrees $p,q$.

For the mixed curve, a matrix of local crystalline Frobenii *modulo* $N$ also suffices: its trace is nonzero at the ordinary prime and zero at the supersingular one. A projector onto the ordinary unit-root subspace, interpreted as zero on the other fiber, would give the same factor by the gcd of its entries with $N$. Knowing the multiset of heights or Newton polygons gives neither matrix. Also, the stipulated CM curve is genuinely available over $\mathbb Q$ for $j=1728$. One cannot just pick an arbitrary quadratic discriminant of Jacobi symbol $-1$ and assume a rational CM $j$; rational CM $j$ requires a class-number-one order.

## Keeping the Hasse invariant at the public index

Take $E:y^2=x^3-x$, $p\equiv1\pmod4$ ordinary, $q\equiv3\pmod4$ supersingular. At infinity use $x=t^{-2}$, $y=-t^{-3}\sqrt{1-t^4}$, so $-x/y=t+O(t^5)$ and $dx/(2y)=dt/\sqrt{1-t^4}$. Put $t=T/(1-AT)$. For any odd modulus there are well-defined polynomials
\[
 B_m(A)=[T^{m-1}]D(T)^{-1/2},\qquad D(T)=(1-AT)^4-T^4.
\]
In fact, with $b_{4v+1}=4^{-v}\binom{2v}{v}$ and other $b_j=0$,
\[
 B_m(A)=\sum_{j=1}^m\binom mj b_j A^{m-j}.
\]
This follows by substituting in $\sum b_j t^{j-1}dt$: the denominator of its $j$th summand becomes $(1-AT)^{j+1}$. In particular $B_q(A)$ has leading term $qA^{q-1}$, nonzero modulo $p$. Without the change of parameter $B_N(0)=0$ over **both** primes, since $N\equiv3\pmod4$.

In characteristic $r$ write $F=D^{-1/2}=D^{(r-1)/2}F^r$. The polynomial in front of $F^r$ has degree at most $2r-2$; $r-1$ is its only possible exponent congruent to $-1$ modulo $r$. It follows that
\[
 B_{rs}(A)=H_r B_s(A)^r\pmod r,\qquad H_r=B_r(A)=b_r\pmod r.
\]
The last equality follows from the binomial formula at $m=r$. Thus $H_r$ is zero for $r\equiv3\pmod4$ and a unit for $r\equiv1\pmod4$ (the top of the binomial is $(r-1)/2<r$). This is Cartier on the invariant differential, here proved by coefficient extraction without a Frobenius oracle. In particular $B_N(A)$ is identically zero modulo $q$ and is a nonzero polynomial modulo $p$.

Here is a bounded-rank evaluation test. Put $n=\operatorname{bitlen}N$, $d=n+2$. Draw a uniform monic $h(A)$ of degree $d$ over $\mathbb Z/N$; ask for $B_N(A)\bmod(h,N)$ in the power basis. Take the gcd of $N$ and all its coefficients. It is either $q$ or $N$. Over $\mathbb F_p$, for $d/2<j\le d$ there are at least $p^j/(2j)$ monic irreducibles of degree $j$: at most $\sum_{i\le j/2}p^i\le p^j/2$ elements of $\mathbb F_{p^j}$ lie in proper subfields. At most $(q-1)/j$ irreducibles of this degree divide $B_q$. Each other one divides random $h$ with probability $p^{-j}$, and these events over all $j>d/2$ are disjoint. Since $p\ge5$ and $p^{d/2}\ge5(\sqrt5)^n>4N$, the success probability is at least $\sum_{d/2<j\le d}1/(4j)\ge1/8$. A single such factor of $h$ ensures $h\nmid B_q^p$. No irreducibility test over the composite ring, and no point counting, is required to set up or recognize success. The randomness addresses the possible vanishing of $B_q(a)$ on the base field; a nonzero polynomial of degree $q-1$ need not survive a scalar substitution when $q>p$.

### Which algorithms give the coefficient?

The curve, parameter change and finite algebra take polynomial bit cost. Dense extraction via $DF^2=1$ works without any division except by 2, but even storing the first $N$ coefficients takes $N$ slots. The order-four differential recurrence from $2DF'+D'F=0$ has leading pivot $2m$ at $[T^m]F$. A matrix-factorial algorithm that inverts all these pivots cannot be applied unchanged over $\mathbb Z/N$. Fast product trees can aggregate transitions; a square-root dependence on a numerical prime, a cutoff covering that prime, or the index is still exponential in its bit length on balanced inputs. This is not a lower bound on all coefficient algorithms. The [central binomial filter](2026-12-08-binomial-factor-filter.md) also distinguished a single high coefficient from sums in a short folded ring. Here the mixed-height identity, the random shift algebra, and the constant success bound hold without a balance condition.

For a specified characteristic $r$, Cartier sections use exponents $rj-1$; the displayed identity illustrates exactly which index one must section. A Dwork or Monsky-Washnitzer Frobenius lift uses a map reducing to the $r$th power. At characteristic $p$, a public $N$th power still has a $q$th power left over. On $\mathbb F_p[X]$ the substitution $X\mapsto X^N$ is not $X\mapsto X^p$. Even on constants $a\mapsto a^N$ need not be additive (at $N=35$, $2^{35}\not\equiv2\bmod5$). Knowing the Gauss-Manin connection or a Picard-Fuchs differential equation in characteristic zero does not specify that local Frobenius. An average-over-primes remainder tree still needs its numerical prime range or its selected moduli. A CM calculation with *known* $p$ can use the split Gaussian Frobenius; it does not construct the two primewise Frobenii from $N$.

Finite formal jets are cheaper, but the height difference is absent there. For $D_0<\min(p,q)$ all $1,\ldots,D_0$ are units. The truncated formal logarithm $\sum_{j\le D_0} b_jt^j/j$ is a strict coordinate taking the formal addition law to ordinary addition through degree $D_0$, with an inverse obtained by series reversion. The identities hold over the localized integers before reduction. The same coordinate works on any ideal with $I^{D_0+1}=0$, in particular on $(N)\subset R_k$ for $k\le D_0+1$. Evaluating scalar multiples or the formal logarithm (a local primitive for the differential) there therefore does not by itself read a height. In characteristic $r$ the first degree of the nonzero $[r]$-series is $r$ at height one, $r^2$ at height two. Multiplication by the other prime is an invertible change of parameter on this fiber. The independent Jacobi-quartic addition-law check gives first degrees **5 and 49** for $[35](T)$ at 5 and 7. Igusa or canonical-subgroup data specify the residue characteristic in the level or kernel: the connected part of $E[r]$ has rank $r$ in the ordinary fiber and $r^2$ in the supersingular one. Serre-Tate's ordinary deformation coordinate presupposes the ordinary part. The fact that the ordinary CM lift already exists does not select that CRT component. Quadratic isogeny walks over a known finite field can ask which outgoing edges are rational; over the mixed base this already requires a relative root test, not just evaluation of the modular polynomial.

## Ordinary big-Witt coordinates over a known auxiliary prime

Use the convention
\[
 Z(T)=\prod_{m\ge1}(1-a_mT^m)^{-1},\qquad
 g_j=[T^j]TZ'/Z=\sum_{d\mid j}d\,a_d^{j/d}.
\]
For rational input of degree $e$, a ghost at binary $j$ is easy: the difference of the power sums of reciprocal poles and zeros is computable by binary powering in rank at most $e$. Also $Z^c$ has ghosts $c g_j$. By contrast $a_m$ is not the Taylor coefficient $[T^m]Z$. Assume $g_1=0$ and that both hidden primes are units in the auxiliary coefficient ring $S=\mathbb Z/\ell^k$. Then $a_1=0$, $a_r=g_r/r$ at each prime index, and
\[
 U(Z):=g_N-Na_N=p a_p^q+q a_q^p. \tag{1}
\]
If one prime coordinate is a unit and the other is divisible by $\ell$, say $a_q$ is the unit, strip primes through $k$ first. Equation (1) now gives $U(Z)=q a_q^p$ in $S$, hence
\[
 \frac{U(Z^c)}{U(Z)}=c^p\pmod{\ell^k}. \tag{2}
\]
All the local statements here concern ordinary integers at the auxiliary prime; neither hidden prime is the coefficient characteristic. For $(\ell,c)=(5,6)$ or $(2,5)$ the order of $c$ in $S^\times$ is respectively $5^{k-1}$ or $2^{k-2}$ for $k$ large enough. Indeed $v_\ell(c^{\ell^j}-1)=v_\ell(c-1)+j$ by binomial expansion, also for $\ell=2$ since $4\mid c-1$. Recover the exponent one base-$\ell$ digit at a time, testing each of the $\ell$ possible next digits one precision digit higher. Once the order exceeds $N$ the residue is the integer prime itself.

For the fixed $Z$ at the start, $g_j=1+2^j-3^j$. Modulo five this is $0$ at primes $1\bmod4$, $2$ at primes $3\bmod4$. If $5\mid N$, the gcd already splits it; otherwise take the least $k$ with $5^{k-1}>N$. This proves the deterministic two-coordinate reduction. The auxiliary ghost's zero/unit pattern matches the two heights; it is a period-four congruence, not a theorem identifying this Witt vector with $H^1(E)$. With the factors in hand, (1) computes each of the two requested Witt coordinates in polynomial bit time by inverting $N$ in $S$.

For **all distinct odd primes**, let $k=n+2$ and choose a prime $e$ between $2n+4$ and $2(2n+4)$ (Bertrand). Take a uniform monic irreducible polynomial $P$ of degree $e$ over $\mathbb F_2$; random selection and the finite-field irreducibility test have expected polynomial bit cost. Put $Q(T)=T^eP(1/T)$, lifting its coefficients to 0 and 1. Use
\[
 Z_\alpha(T)=\frac{1+Q_1T}{Q(T)}\pmod{2^k},\qquad Q_1=[T]Q.
\]
Again $g_1=0$. If $\alpha$ is a root of $P$, then $g_p-g_q\bmod2=\operatorname{Tr}_{\mathbb F_{2^e}/\mathbb F_2}(\alpha^p+\alpha^q)$: the numerator contributes the same residue to both ghosts. For uniform $x\in\mathbb F_{2^e}$ the Artin-Schreier character-sum bound gives
\[
 \left|\sum_x(-1)^{\operatorname{Tr}(x^p+x^q)}\right|\le(\max(p,q)-1)2^{e/2}.
\]
Specifically $y^2+y=x^p+x^q$ has a single pole of odd order $D=\max(p,q)$, so it is geometrically connected, has genus $(D-1)/2$ by Artin-Schreier Riemann-Hurwitz, and has one rational point above infinity. Counting its affine fibers and applying the Hasse-Weil bound gives the inequality. The chance the traces differ is at least $1/2-(D-1)/(2\cdot2^{e/2})>3/8$. Restricting $x$ to full degree does not lower this probability: $e$ is prime and both $x\in\mathbb F_2$ have zero difference. The event is constant on each size-$e$ Frobenius orbit, so the same bound holds sampling irreducible polynomials. No field of numerical size $2^e$ is enumerated.

Use $Z_\alpha$ and $Z_\alpha^5$. If $U$ is even, retry; if odd, exactly one term of (1) is odd, since $p,q$ are odd. Equation (2) and $2^{k-2}=2^n>N$ recover its cofactor. This is a Las Vegas reduction with at most $8/3$ expected trials after small-prime stripping. Only the two coordinate calls can cost more than polynomial arithmetic in $n$. In the reverse direction all the divisors required by (1) are known given $p,q$.

### Why Witt, delta or prismatic notation does not yet implement the call

At truncation $1,\ldots,L<\min(p,q)$ over $\mathbb Z/N^k$ the ghost map is an explicit triangular isomorphism: its diagonal $1,2,\ldots,L$ is invertible. This observation is about those finite jets, not an impossibility theorem for calculations with succinct inputs. At the divisor-closed truncation of $N$ there are only four indices, but the two interior ones are the unknown primes. With $g_1=0$, their missing contributions are precisely the right-hand side of (1). The Adams/big-Witt Frobenius $F_N$ shifts ghosts by $g_j(F_NZ)=g_{Nj}(Z)$; taking its first ghost gives $g_N$, which (1) subtracts off. The known auxiliary $\ell$-typical component likewise reads ghosts at powers of $\ell$; it is not the original big-Witt coordinate at $N$. Dense factor peeling of the series computes $a_N$ without any divisors but uses $N$ positions in the control.

For a prime $r$, a delta operation orients a lift by $\phi(x)=x^r+r\delta(x)$. In general $((a+b)^N-a^N-b^N)/N$ is not even an integer (take $a=b=1$, $N=35$). The $N$-adic completion does split as two prime-adic completions, but replacing the two orientations or their divided Frobenii by the single ideal $(N)$ loses exactly the unit visible on the Tate line above. A computation in the product of the two crystalline prisms that actually returned their arithmetic Frobenius would be sufficient; specifying it by the CRT definition does not construct the scalar without the factors.

## Euler exponents and imprimitive special values

There is a different coordinate of a much simpler rational series. For integral $b\ge2$ write $(1-bT)^{-1}=\prod_{m\ge1}(1-T^m)^{-L_m(b)}$. Classifying length-$m$ words by least period, or comparing log derivatives, gives $mL_m(b)=\sum_{d\mid m}\mu(d)b^{m/d}$. Thus $L_m$ counts primitive necklaces. The *ordinary big-Witt* coordinates of that same series are $a_1=b$ and $a_m=0$ for all $m>1$.

For $b=2$ and $N=pq$, $NL_N(2)=2^N-2^p-2^q+2$. For each odd small prime $h$ request $L_N(2)\bmod(2^h-1)$. Subtraction leaves $2^{p\bmod h}+2^{q\bmod h}$ cyclically: distinct binary positions give the two residues; a single bit at $v$ means equal positions $v-1\bmod h$. There is no all-bits wrap for distinct positions because $h\ge3$. Their **sum** is unambiguous. Take successive odd primes until their product exceeds $N$ (largest $O(\log N)$ by the prime number theorem); CRT recovers $p+q$. Even for arbitrary $N>1$, putting $b=1+2^n$, $n=\operatorname{bitlen}N$, gives
\[
 NL_N(b)\equiv 2^n\sum_{d\mid N}\mu(d)N/d=2^n\varphi(N)\pmod{2^{2n}},
\]
since the constant Möbius sum vanishes. These are sparse primitive-period readouts, not algorithms for computing them. Binary powering computes $b^N$ immediately; it does not perform the Möbius inversion.

The principal Dirichlet character modulo $N$ gives a related exact boundary at weight two: $-12\,L(-1,\mathbf1_N)=(1-p)(1-q)=\varphi(N)$ by the Euler factors of $\zeta(-1)=-1/12$. A known-auxiliary-prime interpolation that returns this **imprimitive** value at sufficient precision (after accounting for its specified auxiliary Euler factor) suffices. It cannot simply use the value of the primitive trivial character. Equivalently $6N\sum_{(a,N)=1,\,1\le a\le N}B_2(a/N)=\varphi(N)$; a dense unit sum does not meet the binary time bound. At low even weight $m$, von Staudt-Clausen puts a hidden prime $r$ in the denominator of $B_m$ only if $r-1\mid m$, so small $m$ does not detect a large $r$. At the public $m=N-1$, the condition at $p$ is $p-1\mid q-1$, not ordinarity. The denominator gcd is 1 at $N=35$ and 7 at $N=91$. Kummer interpolation at $r$ compares weights in classes modulo $(r-1)r^a$; $N-1$ is not a common weight period. I found no Katz period, syntomic regulator or eigencurve calculation supplying the omitted local Euler factors or the divided Tate scalar from the public base alone.

[Standalone Python control](../checks/padic_hodge_attack.py): `python3 checks/padic_hodge_attack.py`, CPython 3.14.8, standard library. The actual Witt-coordinate controls expand and peel rational functions, never using $p,q$ for a queried coordinate. The fixed 5-adic calls recover $13,17,29$ at $N=91,187,551$; the random dyadic calls recover $17,19,19$ at $N=221,323,437$. The CM control checks the polynomial identity coefficient by coefficient against direct square roots and point-count traces, and returned the supersingular gcd on all six fixtures ($15,35,91,235,187,247$). These small dense calculations verify the distinction between the proposed sparse outputs. They do not make the extraction subroutines fast.
