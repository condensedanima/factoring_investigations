# One lifted factor-sum per CRT block

A deterministic algorithm on $N$ alone splits $\gg X^{10/7}/(\log X)^2$ distinct products $N=pq$, $X<p<q\le 2X$, for every sufficiently large $X$. It tests one integer square per auxiliary modulus and never enumerates either factor's residues. On the counted family $q-p\gg X$. Even for its **public, correct multiplier** $R$, ordinary Fermat iteration on $NR$ needs $\Theta(B^2)$ increments before its first split, where $B=X^{2/7+o(1)}$. The algorithm skips those increments. The matching upper exponent for this block schedule is $10/7$, so it does not cover an inverse-polylogarithmic fraction of the shell. The count is not a running-time exponent or a new record for the size of a polynomial-time factorable class.

A second schedule of the same size gives $X^{3/2-o(1)}$ separated successes. Its multiplier and the number of skipped Fermat steps grow faster than every polynomial in the bit length, though not as powers of $X$. Both schedules can require an unfactored semiprime multiplier and roughness of all four neighboring orders. The first schedule gives the stronger power-sized exclusion (5) below.

## The square test and its converse

Let $1<B<\min(p,q)$ and $(B,N)=1$, and let $R=N\bmod B$ be the least nonnegative residue. Write the unknowns as $p=aB+u$ and $q=bB+v$, $0<u,v<B$. Suppose $uv=R$ as integers. Then $pv$ and $qu$ multiply to $NR$, and their sum obeys the stronger congruence

$$S=pv+qu=N+R-abB^2\equiv N+R\pmod{B^2}. \tag{1}$$

The product $uv$ supplies the multiplier without supplying $u$ or $v$. Put $T=\lceil\sqrt{4NR}\rceil$ and $s=T+((N+R-T)\bmod B^2)$. Test $s^2-4NR=d^2$. On a hit take the proper gcd, if any, of $N$ with either $(s\pm d)/2$. The quantities have integral parity. Equivalently the algorithm takes the first candidate sum in (1) above the real minimum. It splits whenever

$$uv=R,\qquad (\sqrt{pv}-\sqrt{qu})^2<B^2. \tag{2}$$

This is an **if and only if** for distinct prime factors, even for a prime-power or nonsquarefree $B$. If a gcd splits, the two roots can be written $pv',qu'$ with $u'v'=R$: neither $p$ nor $q$ divides $R<\min(p,q)$. Equation (1) for the observed sum implies $B^2\mid(p-u')(q-v')$, and $pq\equiv u'v'\pmod B$. At $\ell^e\Vert B$ the latter gives $p(q-v')\equiv-v'(p-u')\pmod{\ell^e}$ with both multipliers units. If one difference has valuation less than $e$, both have the same valuation less than $e$, contradicting the divisibility by $\ell^{2e}$. Thus $p\equiv u'$, $q\equiv v'\pmod B$. Since $u',v'\le R<B$, they are the canonical residues $u,v$. The choice of $s$ gives exactly the strict real inequality in (2). In particular the converse does not assume that two independent square roots chose the same CRT signs.

For a dyadic CRT rectangle on which $ab\equiv N\pmod Q$ implies $ab=N$, intersect the two resulting orderings with the two prescribed intervals. This extracts a witness, or decides the rectangle once a semiprime has split. Failure of the test alone does **not** certify an empty rectangle. The modulus $B$ can be a block of independent auxiliary primes; append small primes until $Q>N$ if a full network is desired. Equation (1) uses the exact integer product on the rectangle; it does not assume $B^2\mid Q$.

The elementary polynomial lift would read the three coefficients of $(aZ+u)(bZ+v)$ at $Z=B$ and factor the quadratic. It works with boundedly many possible carries in **both** lower coefficients. Here only $uv$ has zero carry. The middle carry $\lfloor(av+bu)/B\rfloor$ can be exponentially large in the input bits. Formula (1) and the minimum of the factor-sum recover it without trying its possible values, even when the high-limb product $ab$ is unknown.

## Uniform choice of blocks

Let $n=\operatorname{bitlength}N$. Start at each of the first $n$ odd primes. From that start take the longest consecutive product $B\le N^{1/7}$, and also try the product with its last prime omitted. Skip $B=1$; check $\gcd(B,N)$ first. The first $2n+1$ odd primes suffice, since fewer than $n$ primes can occur in one block. A sliding product generates the $O(n)$ tests. All primes, integer square roots and gcds have polynomial bit cost.

For the count there is a single successful **schedule choice**, not a different advice modulus for every $N$. In the first $\lfloor\log_2 X\rfloor$ odd primes, partition greedily into disjoint maximal blocks of product at most $X^{2/7}$ and drop the incomplete last block. Every retained $B$ lies between $X^{2/7}/\operatorname{polylog}X$ and $X^{2/7}$; the next prime is $O(\log X\log\log X)$. A block has $O(\log X/\log\log X)$ primes by the factorial lower bound for their product, so the number of coprime retained blocks tends to infinity. Each is tried on **every** $N\in[X^2,4X^2]$. The threshold increases by at most $4^{1/7}<3$, so the largest product below the new threshold either stays put or gains one prime.

Apply [Alford–Granville–Pomerance, Theorem 2.1, p. 712](../papers/alford-granville-pomerance.pdf#page=10) with $A=3>12/5$, $\epsilon=1/20$, $\delta=1/42$, $x=2X$, and $y=X,2X$. Their exponent $1/A-\delta=13/42>2/7$ meets both modulus restrictions at both endpoints. The same bounded exceptional list applies throughout; its entries exceed $\log x$. Each entry divides at most one of the pairwise coprime blocks. Thus at least one retained $B$ gives, uniformly for **every** reduced class $r$,

$$\#\{X<p\le2X:p\equiv r\pmod B\}\asymp \frac{X}{\varphi(B)\log X}. \tag{3}$$

Indeed the difference in prime weights is at least $(1-3\epsilon)X/\varphi(B)$. The algorithm does not find the exception list or use a prime-counting oracle. The weaker cumulative lower bound in (0.3) of that paper would not justify (3) by octave subtraction.

## Counting the joint hits

Fix this $B$. Set $U=\lfloor\sqrt B/8\rfloor$ and keep primes in (3) whose canonical residue is odd and belongs to $[U,2U]$. There are $\asymp U\varphi(B)/B$ such reduced classes: inclusion-exclusion at $2B$ has error $O(2^{\omega(B)+1})=B^{o(1)}$, whereas $B/\varphi(B)\le 1+\omega(B)$. Write $P\asymp XU/(B\log X)$ for the number of kept primes. Odd residues ensure that the ordinary Fermat midpoint of the scaled factors is an integer.

Bucket each prime $p$ with residue $u$ by the real number $p/u$, in intervals of length

$$L=\frac{B\sqrt{XU}}{16U^2},\qquad K=\frac{\sqrt{XU}}B.$$

There are $O(K)$ buckets since $p/u\in[X/(2U),2X/U]$. Cauchy–Schwarz gives $\gg P^2/K$ ordered pairs in common buckets. For such a pair $uv\le4U^2<B$, so $uv=R$; moreover

$$D=|pv-qu|\le 4U^2 L=\tfrac14 B\sqrt{XU},\qquad
 S-2\sqrt{NR}=\frac{D^2}{(\sqrt{pv}+\sqrt{qu})^2}\le B^2/64. \tag{4}$$

The buckets only count witnesses. The factoring program never generates them. The lower bound $P^2/K\asymp X^{3/2}/(B^{1/4}\log^2 X)$ is at least a constant times $X^{10/7}/\log^2 X$.

The following deletions preserve a constant fraction. For fixed $p,u,v$ the bucket condition puts $q$ in an interval of length $O(X/K)$ in the class $v\bmod B$. Interval Brun–Titchmarsh bounds the count by $O(X/(K\varphi(B)\log X))$, since $(X/K)/B=\sqrt{X/U}$ is a fixed positive power of $X$ up to logarithmic factors.

* If $|p-q|\le\eta X$, (4) gives $|1-v/u|\le\eta+1/(4K)$. The restricted $v$ interval has $O(\eta U\varphi(B)/B)$ odd units for fixed $\eta>0$ and large $X$, by the same inclusion-exclusion. These pairs cost $O(\eta P^2/K)$.
* If $S-2\sqrt{NR}\le c B^2$, then $D\ll\sqrt c B\sqrt{XU}$. The $q$ interval for each $v$ has length $O(\sqrt c X/K)$, hence these pairs cost $O(\sqrt c P^2/K)$. Choose $\eta,c$ small absolute constants. We retain $q-p\gg X$ after ordering and $S-2\sqrt{NR}\asymp B^2$.
* For $H=(\log X)^4$, at most $O(U^2/H)$ candidate pairs $u,v$ have $\gcd(u,v)>H$, by summing the squared counts of multiples in $[1,2U]$. Even counting integers costs $O((X/B)(X/(KB))U^2/H)=o(P^2/K)$ pairs. The remaining reduced residue ratio has denominator at least $U/H=X^{1/7-o(1)}$.

Every surviving unordered prime pair gives a distinct $N$. Different pairs in this argument do not share a product merely because they fell in the same bucket.

The family can be separated from two easier sources of factors:

1. Instead of taking every odd unit $u$ in the band, take only **primes** $u\in[U,2U]$. These exceed the prime divisors of $B$. Their number is $\asymp U/\log U$. Equation (3) now gives $P'\asymp XU/(\varphi(B)\log X\log U)$. The Cauchy–Schwarz count is $\gg (P')^2/K\gg X^{10/7}/(\log X)^4$. The small-gap deletion still costs $O(\eta(P')^2/K)$: the restricted $v$ interval has $O(\eta U/\log U)$ primes by interval Brun–Titchmarsh at modulus one. The small-defect deletion is unchanged with $P'$ in place of $P$. After removing small gaps, $|u-v|\gg U$ by (4); the two prime residues are distinct and coprime. Thus **the successful multiplier $R$ is itself an unfactored balanced semiprime**, not a smooth number or a supplied pair of weights. Recovering $p,q$ recovers its prime factors by taking their residues. Even plain Fermat on $R$ alone would take $\Theta(U)$ increments. No general lower bound for factoring $R$ is implied.
2. For any fixed integer $b_0\ge1$, both counts survive requiring at least $b_0$ distinct prime divisors $>X^\theta$ in **each** of $p-1,p+1,q-1,q+1$, where $\theta=1/(336b_0)$. To see this, strengthen (3) to a lower bound on such individually marked primes in every used class. From the mark primes in $(X^\theta,X^{2\theta}]$ remove all divisors of the boundedly many AGP exceptions of size at most $(2X)^{13/42}$, at most $O(\log X)$ primes. For any $2b_0$ distinct remaining marks assign $b_0$ to each sign. Their product $J$ is at most $X^{1/84}$ and $BJ\le X^{25/84}$. At both octave endpoints this meets the same AGP restrictions. No exception divides $BJ$: relevant exceptions are coprime to $J$ and do not divide $B$. Impose the two signs and the original class by CRT. Summing (3) at modulus $BJ$ over these choices gives $\gg_{b_0}X/(\varphi(B)\log X)$ prime-mark incidences per original class: the reciprocal $(\ell-1)^{-1}$ mass tends to $\log 2$ by Mertens, and repeats or excluded primes cost $o(1)$. Each $p$ has only $O_{b_0}(1)$ choices of marks by size. The bucket lower bound therefore still applies, and all deletion upper bounds remain valid. One may also remove $q\equiv\pm p\bmod 2^h$ for a sufficiently large **fixed** $h$: the $q$ count per $v$ uses at most two reduced classes modulo $2^hB$ in the same length $O(X/K)$, saving a factor $\varphi(2^h)$ up to constants. This rules out a long shared or complementary dyadic suffix on the same products.

## Two square-search controls

First, an earlier square hit in the usual Fermat search on the **same** odd integer $NR$ cannot bypass the pair in (4). If $x'y'=NR$ and $x'+y'\le S$, the positive factors lie between $\min(pv,qu)$ and $\max(pv,qu)$; both are less than $N$. They must split $p,q$ and have the form $pi,qj$ with $ij=R$. Now $j\le4U$ and $|pi-qj|\le D$. Therefore

$$|iu-jv|\le (u+j)D/p\le \tfrac32 B U^{3/2}/\sqrt X<1$$

by $U\le\sqrt B/8$ and $B\le X^{2/7}$. The integer on the left vanishes. With $ij=uv$ this forces $i=v,j=u$. Thus the first Fermat midpoint on $NR$ is $S/2$, $\Theta(B^2)$ increments beyond $\lceil\sqrt{NR}\rceil$ on the retained family, not merely that far from the start for one selected representation. Ordinary Fermat on $N$ itself takes $\Theta(X)$ increments there.

Second, fix $\epsilon>0$. No positive integer $k\le X^{2/7-\epsilon}$ gives *any* integer square hit

$$x^2-kN=y^2,\qquad \sqrt{kN}\le x\le \sqrt{kN}+X^{4/7} \tag{5}$$

on the retained family for sufficiently large $X$. In fact $x\pm|y|\asymp X\sqrt k$ and both are less than $N$, so they are $ip,jq$ in some order, $ij=k$ and $i,j\asymp\sqrt k$. Here $|ip-jq|=2|y|\ll X^{1/2}k^{1/4}X^{2/7}$ by (5). Combining this with (4),

$$|iu-jv|\le u\,|ip-jq|/p+jD/p
 \ll X^{1/7-1/2+2/7} k^{1/4}
       + X^{-2/7+o(1)}U\sqrt k=o(1).$$

The second term uses $D/(pu)\ll 1/K=X^{-2/7+o(1)}$. The first saves $X^{-\epsilon/4}$, the second $X^{-\epsilon/2+o(1)}$. But $i/j=v/u$ would make $j\ge U/H=X^{1/7-o(1)}$, contradicting $j\ll X^{1/7-\epsilon/2}$. This exclusion concerns single square hits. It is not a lower bound on group-collision or smooth-relation methods.

## Coverage and relation to other methods

For a fixed $B=X^{2/7+o(1)}$, the converse to (2) bounds **all** successful balanced products, not just those in the buckets. Since $B=o(\sqrt X)$, (2) gives $\sqrt v\le\sqrt{2u}+B/\sqrt X$ and the reverse inequality with $u,v$ exchanged. Thus $u\asymp v$, $u,v\ll\sqrt B$. There are $O(X/B)$ integers $p$ per $u$ and $O(u)$ possible $v$. Each $q$ lies within $O(B\sqrt{X/u})$ of $pv/u$ in one residue class, giving $O(\sqrt{X/u})$ choices. Summing over $u\ll\sqrt B$ bounds the number by $O(X^{3/2}B^{-1/4})$. Across the entire shell the prime-block menu contains only $\operatorname{polylog}X$ distinct products, all of size $X^{2/7+o(1)}$ (the predecessor loses at most one polylogarithmic prime). The gcd preprocessing cannot hit these shell primes. The total is at most $X^{10/7+o(1)}$, compared with $\asymp X^2/\log^2 X$ balanced prime products.

For the additional schedule (`--both-scales`), also take the last block below $2^{\lfloor\sqrt n\rfloor}$ and its predecessor at each start. Across the shell the new threshold changes by at most a factor two for large $X$. Use the least threshold in the shell when making the proof-only disjoint blocks; the public square test covers them all. Here $B=\exp(\Theta(\sqrt{\log X}))=X^{o(1)}$ even after the possible polylogarithmic undershoot. Equations (3) and (4), the counts and the deletions still apply: $U$ exceeds every fixed power of $\log X$, and $X/(KB)=\sqrt{X/U}$ is large enough for interval Brun–Titchmarsh. The raw and prime-residual counts are both $X^{3/2-o(1)}$. The first Fermat split on $NR$ still costs $\Theta(B^2)$ increments since $B<X^{2/7}$. In (5) one can now exclude every $k\le B^{1-\epsilon}$ with any fixed window $X^\tau$, $\tau<1$: the two errors in $|iu-jv|$ are $O(B^{1/2}X^{(\tau-1)/2}k^{1/4}+B^{5/4}X^{-1/2}\sqrt k)=o(1)$, while the reduced denominator exceeds $\sqrt k$ by a superpolylogarithmic factor. This includes all polylogarithmic multipliers. The converse count $O(X^{3/2}B^{-1/4})$ holds unchanged here, so the total for **both** schedules is at most $X^{3/2+o(1)}$.

[Harvey–Hittmeir, Proposition 3.3 and Algorithm 4.3](../papers/harvey-hittmeir.pdf#page=5) already use a modulus-squared constraint on a factor sum. Their coefficients are computed per real chart and per guessed factor residue. [Stănică–Mulder–Hittmeir, Lemma 3.2 and Theorem 5.1](../papers/sieve-covering-and-large-orders.md) instead describe the local images of $ax+N/x$ and of several such traces. Here the coefficients $u,v$ are unknown even after the successful block has been chosen. Their product and the correct *one* lifted sum are public on the family. Neither a modular-hyperbola point-count bound nor an assumed ability to list the divisors of $R$ is used. The [earlier shared-suffix method](../claims/dyadic-midpoint-rough-semiprimes.md) uses the midpoint of $N$ and a long common suffix of $p,q$; (1) constructs a common residue for *scaled* factors of $NR$ without such a suffix. The [compact-infrastructure weight-pair construction](2026-12-07-compact_infrastructure.md) already gives a larger raw success count for a different weighted-square mechanism. Neither the $N^{1/5+o(1)}$ deterministic hyperbola algorithms nor the [subexponential factoring baselines](../papers/lenstra-pomerance.md) are improved on unrestricted inputs.

There is also a simple reason not to build a generic two-range solver by emitting locally feasible prefixes. For any partial prime product $d$ at most both interval lengths and prime to $N$, **all $\varphi(d)$** pairs $(r,N/r\bmod d)$ have lifts in $I\times J$ satisfying the product modulo $d$. The two intervals each contain all residue classes. On balanced rectangles one can reach $d=N^{1/2-o(1)}$ by multiplying small primes before either interval rules out a class. This applies to the literal extendibility test at modulus $d$, even when the true rectangle is empty, and not to algorithms that retain full equality or use succinct arithmetic. The square-sum method avoids these prefixes. Its restricted multiplier condition, quantified above, is why it does not contract arbitrary rectangles. The [one-range rank obstruction](../claims/crt-one-range-rectangle-obstruction.md) and [root-mode enumeration theorem](../claims/openai-root-mode-loop-tightness.md) do not assert this restriction for other methods.

## Reproducible checks

[`python3 checks/joint_box_wave.py`](../checks/joint_box_wave.py) uses integer arithmetic and the standard library. Python 3.14.8 reported:

```text
complete small certificate: 32711 (semiprime, radix) pairs, 4811 hits
prefix of modulus 105: all 48 unit states pass; exact rectangle empty
265-bit public split: 5620147479468403009459606420210717591501 * 9830894069603782968913799252414640799201
B=100280245065, R=2743200871, residues=39601,69271, middle carry=77428062463038376476609
ordinary Fermat increments on NR=4910218529536825823; on N=292414120773847143075337015844359525518
683-bit public split and residual factorization: 556851101946606581654359643 = 17838178990183 * 31216813232621
381-bit second-scale-only split; residual = 67 * 113
```

The exhaustive cases use every pair of the first 42 odd primes, all $2\le B<\min(65,p)$ coprime to $N$, and compare the actual gcd test against (2). The empty real-overlapping rectangle uses $N=1000003$, $I=[650,900]$, $J=[\lceil N/900\rceil,\lfloor N/650\rfloor]$. The 265-bit case passes only $N$ to the splitter; it separately checks oriented singleton boxes and a negative box. To construct the fixture, take $X=2^{132}$ and the maximal initial odd-prime product $B\le X^{2/7}$. For $U=\lfloor\sqrt B/8\rfloor$ let $u$ be the first odd unit $\ge U$ and $v$ the first odd integer $\ge\lfloor 7U/4\rfloor$ prime to $Bu$. Take the first prime $p\equiv u\pmod B$ at or above $X+\lfloor X/31\rfloor$. Put $z=\lfloor B/32\rfloor$ and take the first prime $q\equiv v\pmod B$ at or above $\lfloor(pv+2z\lfloor\sqrt{pv}\rfloor+z^2)/u\rfloor$. Both prime tests were certified by PARI 2.19.0 `isprime`. The fixture was selected to exercise a large nonzero carry, not to estimate a success rate.

The second fixture uses the same generator at $X=2^{341}$ with $u,v$ the first primes at or above $U,\lfloor7U/4\rfloor$, respectively. PARI 2.19.0 certified all four primes. The checked splitter receives the 683-bit $N$ alone; it needs neither the 89-bit semiprime residual's factors nor a trial division of it.

The last fixture uses the second threshold at $X=2^{190}$ and the prime-residue generator just described. The power-only schedule misses that input. The second schedule finds the certified primes from $N$.
