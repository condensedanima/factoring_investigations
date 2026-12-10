# Factoring with a prescribed cofactor in a binary norm

Starting from a partial relation containing an unfactored integer $c$, the algorithm below cancels that particular $c$ on its next probe. Its replacement is at most $2\sqrt{N/3}$, even when the auxiliary CRT modulus is much larger. On a 111-bit rough Blum semiprime it obtained a mixed root after 96,560 probes. A control that started afresh each time also factored this input, in 92,098 probes. The experiments support the norm construction, not a claim that recycling is faster.

One specialization has an unconditional count. A dyadic square divisor in the norm lets us split $\gg X^{3/2}/\log^2 X$ distinct Blum semiprimes in $(X,9X/8]^2$ (here and below the interval specifies the two primes). We can require a gap of order $X$, several large prime factors on each of the four neighbors, and no square hit in any of a large set of ordinary windows about $\sqrt{kN}$. The factorer receives only $N$. This is a congruence-restricted Fermat method, not a positive-density or worst-case polynomial factoring theorem.

## A counted family, including a separation from ordinary windows

Let $n$ be the bit length of the odd nonsquare $N$. Put $t=2^{\lceil n/4\rceil}$. Compute **all** roots of $N$ modulo $t^2$: starting at $1\bmod2$, retain the successful lifts $r,r+2^j$ at each doubling of the modulus $2^j$. At most four survive at any level (for odd units the kernel of squaring modulo $2^j$ has size at most four). For each final root try the integers $m$ in its class with $\sqrt N<m\le2\sqrt N$. There is at most one per root since $t^2>\sqrt N$. Test if $(m^2-N)/t^2=y^2$. If so, verify the factors $m-ty,m+ty$ by multiplication and size. There is no modular square-root computation at an unknown prime.

If $N=pq$, $p<q<2p$, and $2t\mid q-p$, the midpoint $m=(p+q)/2$ lies in the search interval and passes precisely this test with $y=(q-p)/(2t)$. A useful tradeoff uses a fixed integer $e\ge0$ and

$$t=2^{\max(1,\lceil n/4\rceil-e\lfloor\log_2 n\rfloor)}\asymp_e N^{1/4}/n^e.$$

There are $O_e(n^{2e})$ integer square tests plus $O(n)$ lifting operations. The congruence on $p,q$ is a sufficient class condition, not extra input.

**Count.** Fix $b\ge1$, $0<\theta<1/(4b)$ and $e\ge0$ as above. For all sufficiently large $X$, this algorithm splits

$$\gg_{b,\theta,e} X^{3/2}(\log X)^{e-2}$$

distinct $N=pq$, $X<p<q\le9X/8$, $p\equiv q\equiv3\pmod4$, with $q-p\ge\delta_{b,\theta,e}X$. Each of $p-1,p+1,q-1,q+1$ has at least $b$ distinct prime divisors $>X^\theta$. In particular the factors of $N$ themselves exceed $n^6$.

To see the neighbor condition without assuming a distribution at moduli of size $\sqrt X$, first mark individual primes. Choose $\theta<\alpha<1/(4b)$. Mark $b$ distinct primes from $(X^\theta,X^\alpha]$ on each of $p-1,p+1$, all $2b$ marks distinct; also prescribe $p\equiv3\bmod4$. For each tuple this is one reduced residue modulo $4\prod\ell\le4X^{2b\alpha}\le X^{1/2-\epsilon}$. [Bombieri–Vinogradov, Theorem 17.1](https://kskedlaya.org/ant/chap-bombieri.html#T-bv), at both endpoints, bounds the sum of the errors by $O_{b,H}(X/\log^H X)$ for fixed $H$. A modulus is used at most $(2b)!$ times. The sum of the reciprocal totients is bounded below by a constant: $\sum_{X^\theta<\ell\le X^\alpha}1/(\ell-1)\to\log(\alpha/\theta)$ and repeated marks cost $o(1)$. The total von Mangoldt weight is therefore $\gg X$. Any one integer in the interval admits $O_{b,\theta}(1)$ tuples since its neighbors have only $O_\theta(1)$ prime divisors $>X^\theta$. Prime powers of exponent at least two cost $O_{b,\theta}(\sqrt X\log^2 X)$ in total. Thus there are $S\gg_{b,\theta}X/\log X$ distinct marked primes. This uses the marking argument of the [four-neighbor count](../claims/balanced-rough-four-neighbor-factoring.md), but not its extra small prime or its bucketing by a common divisor of $p-1$ and $q-1$.

Let $A$ be twice the largest $t$ for bit lengths of integers in $(X^2,(9X/8)^2]$. Then $A\asymp_e\sqrt X/(\log X)^e$, and $2t(N)\mid A$ for every product under consideration. Put the marked primes into their residue classes modulo $A$. Cauchy–Schwarz gives at least $(S^2/A-S)/2\gg X^2/(A\log^2 X)$ unordered pairs in the same class. Their products are distinct. No theorem about primes in a prescribed class modulo $A$ is needed for this lower bound. To discard gaps less than $\delta X$, the interval Brun–Titchmarsh bound at length $\delta X>A$ gives $O(\delta X/[\varphi(A)\log(\delta X/A)])=O(\delta X/(A\log X))$ partners per prime, uniformly for all large $X$ at fixed $\delta>0$. Here $\varphi(A)=A/2$. There are $O(X/\log X)$ starting primes, so a sufficiently small fixed $\delta$ leaves a constant fraction of the lower count.

The near-square exclusion holds on the same family. Fix $0<\eta<2/7$. Remove any $N$ having $x^2-kN=y^2$ for $1\le k\le X^\eta$ and $|x-\sqrt{kN}|\le X^\eta$. Such a hit has $0\le y\ll X^{1/2+3\eta/4}$. The positive factors $x-y,x+y$ of $kN$ are both $<pq$, so one contains $p$, the other $q$ ($k<p,q$). Thus $|up-vq|\ll X^{1/2+3\eta/4}$ for positive $uv=k$, after exchanging the two assignments if necessary. At fixed $p,u,v$, the condition $q\equiv p\bmod A$ leaves $O(1+X^{3\eta/4}(\log X)^e)$ integer partners. There are $O(X^\eta\log X)$ ordered $(u,v)$ with $uv\le X^\eta$. The exclusion costs $X^{1+7\eta/4+o(1)}=o(X^{3/2}(\log X)^{e-2})$ pairs. It rules out a single square hit, not a square product of several rows. The selected midpoint can be far from $\sqrt N$; the CRT chooses it from a long interval using only a few representatives. The [previous window obstruction](2026-12-04-sealed-exponent-relations.md#a-check-against-another-structured-row-generator) did not count its intersection with this sparse congruence family.

## Recycling an arbitrary opaque block

Fix the sign and the primes $\le B$ as an integer base. A partial state consists of a positive unit $c$, a signed squarefree monomial $F$ on that base, a modular unit $x$, and an integer $h$ satisfying

$$ x^2\equiv cF\pmod N,\qquad h^2\equiv N\pmod c.$$

Start with $(c,F,x,h)=(1,1,1,0)$. For each child choose distinct small odd primes at which $N$ is a nonzero square. Trial remainders find their roots; Hensel lifting computes roots at their powers. Take $s$ supported there and coprime to $c$, put $M=cs^2>2\sqrt N$, and choose $r^2\equiv N\bmod M$ by CRT, retaining $h\bmod c$. No factorization of $c$ is required. A gcd with $N$ that is proper is already a result.

Use Lagrange–Gauss reduction on the lattice $X\equiv rY\bmod M$ with squared length $X^2+NY^2$. Starting from $(M,0),(r,1)$, retain a reduced vector $(X,Y)$ and its basis companion $(Z,W)$ with determinant $\pm M$. If $L=X^2+NY^2$, the companion has squared length at least $L$ and their inner product has absolute value at most $L/2$. The Gram determinant $NM^2$ is at least $3L^2/4$. Consequently

$$R=(X^2-NY^2)/M\in\mathbb Z\setminus\{0\},\qquad |R|\le\gamma\sqrt N,\quad \gamma=2/\sqrt3.$$

The nonsquare assumption excludes zero. $Y=0$ would require $L\ge M^2$, impossible at this $M$. The integer $h'=(XZ-NYW)/M$ satisfies $(h')^2\equiv N\bmod |R|$ by the determinant identity $(XZ-NYW)^2-(X^2-NY^2)(Z^2-NW^2)=NM^2$. In particular no inverse of $Y$ modulo the new cofactor is needed. The modular row is

$$ (xX/(cs))^2\equiv F R\pmod N.$$

The old $c$ is gone. Trial-divide $R$ through $B$, write $R=bUy^2$ with $U$ a signed base monomial and $b$ the remaining positive block; absorb $b$ into $y^2$ if it is itself a perfect square. Remove known square factors from $FU$ and divide the modular root by their roots and by $y$. The new state has one outstanding $b\le\gamma\sqrt N$ and knows $h'\bmod b$. Neither a smooth $R$ nor a repeated $b$ is needed to take this step. When $b=1$, or two states have the same $b$, binary elimination gives a row on the factor base alone. Carry the normalized modular root through elimination; at zero parity it squares to 1. Only a proper gcd counts as a successful dependency. Unequal composite blocks might share factors; the implementation makes no use of those extra cancellations.

The [check](../checks/adaptive_regev_construction.py) tries three children per state. Each chooses three distinct primes among the first $n$ split odd primes $\le B$ (or all if fewer); it starts $s$ as their product and multiplies by the first until $cs^2\ge2(\lfloor\sqrt N\rfloor+1)$. The three CRT orientations use independent fair bits. It records all three rows and continues from the child with the smallest $b$, restarting at 1 if a child closes. With fewer than three split primes it returns no sampler result. For bounded $B,T$ it uses at most $T$ reductions, $M=O(\sqrt N B^6)$, a parity vector of length at most $B+1$ in each stored row, and polynomial bit time in $n,B,T$. Two-dimensional reduction uses $O(\log M+\log N)$ size-reductions: after a swap, if the new first squared length is at least half the old one, the next nearest-integer quotient is zero or $\pm1$ and no further swap is needed. These bounds do not give a success probability at polynomial $B,T$.

## How many square classes can a CRT branch actually make?

There is a count that excludes rational rescalings and repeated roots up to global sign. Use state 1. Choose $k\ge1$ distinct odd split primes $\ell_i$ and even prime powers $P_i=\ell_i^{2a_i}$; $M=\prod_iP_i=s^2$. Suppose $M>2\sqrt N$, $16M<3N$ and $\sqrt{\gamma M/\sqrt N}<\min_i P_i$. Enumerate the $2^{k-1}$ assignments of root signs modulo the $P_i$ up to simultaneous negation. Either single-row or two-row square tests find a proper factor, or the signed $R$'s represent **$2^{k-1}$ distinct nonidentity classes in $\mathbb Q^\times/(\mathbb Q^\times)^2$**. In the second case the binary rank of the integer square classes is at least $k$. This rank is not a modular order or a guarantee of a useful longer dependency.

Reduction gives $0<|Y|<\min P_i$; $X=0$ would force $M\mid Y$. Test $\gcd(X,N)$. If $R=u^2>0$, then $X^2\equiv s^2u^2\bmod N$ but $|X|\ne su$ as $Y\ne0$. Moreover $|X|+su\le2\sqrt{\gamma M\sqrt N}<N$. Thus $X/(su)$ is mixed. If two signed classes agree, write $R_i=d u_i^2$, $R_j=d u_j^2$ with $d$ signed squarefree. This notation is for the proof: the test is just whether $R_iR_j$ is a positive square. Their product root modulo $N$ is $X_iX_j/(M\sqrt{R_iR_j})$. A global sign would imply $X_i u_j\equiv\pm X_j u_i\bmod N$. Since $u_i,u_j\le\sqrt{\gamma\sqrt N}$, the sum of the absolute cross-products is at most $2\gamma\sqrt{MN}<N$. We would have equality up to sign over the integers. Substituting in the norm equations gives $|Y_i|/u_i=|Y_j|/u_j$. Thus the two lattice vectors have the same primitive integer direction up to global sign and reflection of one coordinate. The integer content of either vector is at most its $|Y|<P_j$ for every block $j$. On dividing out the content, its direction $(a,b)$ still satisfies $a\equiv rb\bmod\ell_j$ for every $j$. Primitivity forces $b\not\equiv0\bmod\ell_j$. The CRT sign choices therefore agree at all primes up to the one global reflection. That is precisely the duplicate assignment we did not enumerate.

For an explicit scale, take the first $k$ odd primes with $k=\lceil A_0\log_2\log_2 X\rceil+1$ and fixed $A_0>0$. Among the Blum primes in $(X,9X/8]$ group equal Legendre profiles at these primes. Another Cauchy–Schwarz count gives $\gg_{A_0} X^2/(\log X)^{2+A_0}$ semiprimes split at all $k$. The profile is used only to count inputs; the algorithm tests $N$ at the public primes. Start with all $a_i=1$ (product $\exp(O(k\log k))=o(\sqrt N)$) and raise the exponent of the smallest prime, 3, by two at a time to cross $2(\lfloor\sqrt N\rfloor+1)$. Then $M<18(\sqrt N+1)$ and the three height conditions hold for large $X$. Equivalently choose $k$ in the algorithm from the bit length, with an $O(1)$ adjustment on a dyadic shell; the same lower count follows by requiring the largest such $k$ to split. This gives polynomially many genuine square classes or a factor on a counted class. Pooling independent classes by itself does not factor the second alternative.

## Finite checks and controls

CPython 3.14.8, SymPy 1.14.0. In the size ladder, `Random(0xA7CF0000 + 1000*bits + fixture)` selects two starts independently in $[2^{\text{bits}-1},2^{\text{bits}})$, then takes the next primes $3\bmod4$, rejecting equality. The routine checks $\min(p,q)>n^6$; the factoring code takes only their product. All primes in the 79–111-bit input ladder are below $2^{64}$. The probe seed is 0, $B=\lfloor n^2/3\rfloor$, $T=4n^2$ unless marked. `first` targets the first child rather than the smallest remaining cofactor. `reset` generates each triple from state 1 with the same supply of CRT primes. `cf` processes convergents of $\sqrt N$ with the same residual-block pairing and elimination; its signed norms are the classical continued-fraction factoring rows. Equal numbers of probes are not equal CPU times.

| Prime bits, fixture | $n$ | Adaptive | First | Reset | CF | Adaptive proper divisor |
|---|---:|---:|---:|---:|---:|---:|
| 40, 0 | 79 | 7,278 | 7,415 | 5,184 | 8,679 | 823497919903 |
| 40, 1 | 80 | 8,400 | 8,816 | 8,346 | 11,731 | 1056971322287 |
| 48, 0 | 96 | 25,129 | 23,591 | 23,293 | 30,510 | 193007462677387 |
| 48, 1 | 96 | 33,910 | 31,929 | 31,044 | miss | 255635714207959 |
| 52, 0 | 103 | 30,366 | 30,951 | 29,131 | 39,370 | 2341791174416719 |
| 52, 1 | 103 | miss | miss | miss | miss | none |
| 56, 0 | 111 | miss | not run | miss | miss | none |
| 56, 0, $T=12n^2$ | 111 | 96,560 | not run | 92,098 | 126,971 | 39103649271352927 |

At 111 bits the first 49,284 adaptive probes gave 85 full rows and 40 same-block pairs. All 125 were independent on the small signed base. At the larger budget 96,023 of the 96,560 probes explicitly targeted a block $c>1$. There were 178 full rows and 137 same-block pairs, rank 313, one globally signed dependency and one split. The root was $636862867289762623754687715659006$ modulo $1630421726222043978054768807870353$. The reset run found 2,321 dependencies by its split, of which 2,320 were trivial. It reached a factor sooner despite these repetitions. No timing or asymptotic advantage over a fresh norm sample follows. The dyadic class screen with $e=0$ found no factor on any of the seven unconditioned fixtures.

For the planted control take $h\ge\lceil\sqrt N\rceil$ first with $d=h^2-N$ nonsquare. Use $d v_i^2$ and the known roots $(-1)^i h v_i$ for cycling small primes $v_i$. All rows have one signed square class and every even combination gives only a global sign. On the four 79–96-bit fixtures there was exactly one opaque bucket, $T-1$ trivial dependencies, no factor. In the 256-bit independent shell check, the nine primes were $3,5,13,17,19,23,31,43,47$; testing every one of 256 rows and all pairs gave 256 nonidentity, pairwise distinct signed square classes and no divisor.

The separate counted-class fixtures impose $p\equiv q$ at the required dyadic modulus and use disjoint subintervals for the primes. They check the theorem's arithmetic rather than its frequency. At $N=188732404911526572765616655398597822873$ ($n=128$), $t=2^{32}$, the third candidate gave $(m,y)=(14004379344994441787,632949834)$ and factor $11285880507955812923$. At $N=52375308898445668989882411087953666651695560579673009884324398510819838594617$ ($n=255$), the fourth candidate gave $175679804877347643144599604599380175531$. The last two 128-bit-prime fixtures (counted or independent) use SymPy's probable-prime test above $2^{64}$; their row and divisor checks are exact regardless of those primality labels.

Reproduction from the repository root:

```sh
python3 checks/adaptive_regev_construction.py --bits 40 48 --fixtures 0 1
python3 checks/adaptive_regev_construction.py --bits 52 --fixtures 0 1 --modes adaptive first reset cf dyadic
python3 checks/adaptive_regev_construction.py --bits 56 --modes adaptive reset cf dyadic
python3 checks/adaptive_regev_construction.py --bits 56 --steps 147852 --modes adaptive reset cf
python3 checks/adaptive_regev_construction.py --bits 128 --modes shell dyadic
python3 checks/adaptive_regev_construction.py --bits 64 128 --matched --modes dyadic
python3 checks/adaptive_regev_construction.py --modulus 188732404911526572765616655398597822873 --modes dyadic
```

These are signed square congruences, not samples from a Regev dual lattice. The [pooled ladder](2026-12-04-pooled-regev-rank-wave.md) used gcd refinement to discover large-block coincidences after the fact; here the CRT specifies one before each reduction. Using binary norms, smooth values, partial relations, Gauss reduction and Fermat's difference of squares is classical. For other uses of quadratic forms and multiplicative relations see [Lenstra–Pomerance, Theorem 10.5](../papers/lenstra-pomerance.md) and [Stange, Theorem 3.2](../papers/stange-multiplicative-relations.md). The distinction from those algorithms is the specified cofactor replacement, the counted restricted shell, and what the controls establish about these variants. No improvement to a general factoring exponent is claimed.
