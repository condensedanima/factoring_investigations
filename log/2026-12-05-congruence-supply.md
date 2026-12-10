# All short rational lifts: one mixed-root construction and a density-one obstruction

At $N=209$, the first dyadically promoted power of $6$ has two lifts whose product is $(1/24)^2$. They split $209$ although no combination of the principal convergents does. One can enumerate the **complete** list of reduced lifts $A/B$ with $|A|B\le N$ in polynomial time.

There is a limit to this construction on random balanced RSA inputs. For independent uniform unit anchors and a public menu of power products, with overwhelming probability **each lift has its own prime of odd valuation**. This holds simultaneously for every lift of every word, including several lifts of the same word. The menu can contain subexponentially many words, subject to the bounds below. Thus neither gcd refinement nor trees of partial relations can extract a square product from these data. For a ladder with widely spaced dyadic exponents the proof gives a different conclusion: a mixed-root dependency needs a large shared divisor between two *distant levels of the same anchor*. It does not rule out that event.

## Completing the Euclidean list

For a unit $0<z<N$ write $A=Bz-hN$, $B>0$. Keep primitive $h/B$ with $0<|A|B\le N$. A nonunit $B<N$ gives a proper gcd; for a unit $B$, primitivity is equivalent to $\gcd(A,B)=1$. This includes **every** reduced rational of the stated height representing $z$, since its congruence determines $h$. Necessarily $B<N$ for a unit lift.

Take consecutive ordinary convergents $p/q,p'/q'$ to $z/N$ with $q\le B<q'$ (use the last convergent of denominator $1$ in case of a tie). Set $d=hq-Bp$. The convergent estimate gives

$$|d|\le q/B+B/q'<2.$$

If $d=0$, primitivity gives the principal convergent itself. If $d=\pm1$, then $B(1-B/q')\le q$. Hence $q\le B\le 2q$ or $q'-2q\le B<q'$, according as $B\le q'/2$ or $B>q'/2$. In each interval intersected with $[q,q')$, solve $pB\equiv-d\pmod q$. There are at most three candidates per interval and sign, also for $q=1$. Recover $h=(Bp+d)/q$ and test the original inequality. There are $O(\log N)$ convergents. This is an $O(\log N)$ candidate list per label, not a scan of denominators up to $N$. After returning any proper gcd, use [gcd refinement and square extraction](../claims/unfiltered-square-probe-kernel.md) to obtain the whole signed binary kernel. For signed rationals include the sign row and use the parity of the valuations of $|A|B$. For a positive-square product $Y^2$, compare its positive rational root $Y$ with the product of the known modular roots. Testing a basis suffices: deleting two copies of a column changes the comparison by at most the global sign of that column.

For the actual first promotion $n=8$, $a=6$, $N=209$, one gets $x=a^{128}=169\pmod N$, $z=x^2=137\pmod N$. The principal lifts are

$$137,\;-72,\;65/2,\;-7/3,\;2/29,\;-1/90.$$

They have no nonempty square dependency: the primes $137,13,7,29$ force four coefficients to zero; among the last two candidates, $5$ forces the coefficient of $-1/90$ to zero, and $-72$ is not a square. The complete list adds $-5/32,-3/61,1/119$. No singleton splits. But $(-5/32)(-1/90)=1/24^2$, so $24x^2\equiv153\pmod {209}$ and $\gcd(153-1,209)=19$. This is one level, not a return on a short multiplicative orbit. [Standalone check](../checks/congruence_supply_dec05.py), run with CPython 3.14.8, standard library: `python3 checks/congruence_supply_dec05.py`. It exhausts all 392 unit labels at $15,35,77,143,209$ to check the enumeration, and returns `([(-5, 32), (-1, 90)], 153, 19)` on the promoted fixture. The finite success is not the evidence for the following asymptotic estimate.

## Distribution and quantitative obstruction

Choose $N=pq$ uniformly from the products $X<p<q\le2X$ of primes. Write $H=4X^2$, $S=\sqrt{\log H\log\log H}$, $L=\exp(S)$; unspecified logs are natural. There are $\asymp H/(\log H)^2$ such moduli by the prime number theorem, and $N,\varphi(N)\asymp H$ throughout the shell. The same counts, up to constants, apply when both primes are $3\bmod4$.

Choose independent uniform units $a_1,\ldots,a_h\bmod N$. A menu consists of $T$ nonzero vectors $w\in\mathbb Z^h$, $\|w\|_\infty\le E$, and supplies

$$x_w=\prod_i a_i^{w_i},\qquad z_w=x_w^2\pmod N.$$

The menu may depend on $N$ but must be fixed before seeing the anchors; one may select any sublist or any lifts after seeing them. Identify repeated words and identify $w$ with $-w$ by inverting its lifts and its supplied root. This only removes definitional identities: the two complete lists are reciprocal, including the real signs. Orient the remaining words so their first nonzero coordinate is positive.

**Theorem.** Suppose $E=L^{o(1)}$, $T\le L^{c+o(1)}$, $0\le c<1/2$. Choose $b>2c$ with $c<1/(2b)$, and put $Y=L^b$. Except with probability $O(L^{-\epsilon})$ for some $\epsilon>0$, there is no nonunit denominator in the construction, and the following holds for all the unit columns at once. Every distinct tagged lift $V=A/B$ has a prime $\ell>Y$ with odd valuation in $|A|B$, dividing the height of **no other** tagged lift. With polynomially many words one can take $b=1/\sqrt2$ and bound the exception by $L^{-1/\sqrt2+o(1)}$.

Consequently the absolute rational valuation columns are independent over $\mathbb Q$. They are also independent modulo squares *after discarding all primes at most $Y$ and all signs*. These conclusions exclude order relations from the rational kernel as well as mixed-root relations from the binary kernel. Taking powers, multiplying partials, or reusing a leaf in a tree does not help: any product equal to a square times a $Y$-smooth rational must use every original column with even total multiplicity. The resulting square comparison for even multiplicities alone is a global sign. This does not exclude relations using additional, independently rooted columns outside the list. Markov's inequality gives a density-one set of balanced moduli on which the conditional probability of an exception over the anchors is $O(L^{-\epsilon/2})$. No assumption about smoothness or about the prime factors of $p\pm1,q\pm1$ enters the theorem.

The independent-square control in [the compressed-dual note](2026-12-04-regev-compressed-dual.md#why-random-representatives-do-not-justify-the-hypothesis) allows one lift per participating level and holds for each specified Blum modulus. Taking coordinate words here allows *all* lifts, unconditionally on a density-one set of moduli. Non-coordinate words are correlated, not fresh random labels. The bound $E=L^{o(1)}$ includes $2^{O(\sqrt{\log N})}$, as in the finite-window regime of [learned-word calibration](../claims/regev-learned-word-calibration.md). It does not include every polynomial-bit dictionary exponent allowed by the calibration algorithm.

### Counting one lift and one repeated prime

Write $h(V)=|A|B$ for a reduced rational. Let $M$ count signed pairs with $h(V)\le H$ for which every prime above $Y$ has even valuation in $h(V)$. Forgetting coprimality can only increase the count. For $3/4\le\sigma<1$, summing the divisor function over the admissible products gives

$$M\le 2H^\sigma\prod_{\ell\le Y}(1-\ell^{-\sigma})^{-2}\prod_{\ell>Y}\frac{1+\ell^{-2\sigma}}{(1-\ell^{-2\sigma})^2},$$

where the products run over primes. The second product is bounded uniformly. For $t=1-\sigma$, convexity on $[0,\log Y]$ gives

$$\sum_{\ell\le Y}(\ell^t-1)/\ell\le \frac{Y^t-1}{\log Y}\sum_{\ell\le Y}\frac{\log\ell}{\ell}=O(Y^t).$$

Here $\sum_{\ell\le y}\log\ell/\ell=O(\log y)$ follows, for example, by counting the prime powers in $\lfloor y\rfloor!$; partial summation also gives $\sum_{\ell\le y}1/\ell=O(\log\log(3y))$. Put $t=(\log\log H)/(2\log Y)$, so $Y^t=\sqrt{\log H}$. The Euler products have log $o(S)$, whence

$$M/H\le L^{-1/(2b)+o(1)}.\tag{1}$$

The divisor-function weight matters here: taking the maximum divisor count per possible height would lose the claimed scale.

For each prime $\ell$ the number of signed pairs of height at most $H$ with $\ell\mid |A|B$ is $O(H(1+\log H)/\ell)$, by summing separately over $\ell\mid A$ and $\ell\mid B$. Thus the total number $J$ of ordered pairs of rationals in this height range sharing *any* prime above $Y$ satisfies

$$J\ll H^2(1+\log H)^2/Y.\tag{2}$$

This counts all orientations, including a numerator sharing a prime with another denominator. The cutoff is for the proof; the algorithm need not factor the heights or test smoothness.

### Why pooling, including within a level, does not defeat (2)

At fixed $N$ a single specified $z_w$ hits a prescribed unit with probability $O(E^2/H)$. Condition on the anchors except one with nonzero coordinate: the equation for that anchor has at most $2E$ roots at either prime. Equation (1) therefore costs $O(TE^2)L^{-1/(2b)+o(1)}$ for the entire menu. A nonunit denominator in a primitive approximation of height at most $N$ also costs little. If $p\mid B$, then $p\mid A$; writing $A=pA'$, $B=pB'$ gives $0<|A'|B'\le q/p<2$. Thus $B'=1$, $A'=\pm1$, $z_w\equiv\pm1\pmod q$. Interchanging $p,q$ if necessary bounds the probability by $O(TE/X)$.

For two words independent over $\mathbb Q$, take a nonzero two-coordinate minor and condition on all other anchors. The corresponding matrix of doubled exponents has determinant $D$ with $0<|D|\le8E^2$. The adjugate determines the $D$th powers of both remaining anchors from the two labels. Each such equation has at most $D^2$ roots modulo $N$, so the label pair hits any prescribed pair with probability $O(E^8/H^2)$. Equation (2) bounds all large-prime reuse between these two cells.

For proportional words, including *two different lifts within one cell*, let $tu=sv$ with positive coprime $s,t\le E$. If $A/B$ is from $u$ and $C/D'$ from $v$, then $N$ divides the integer

$$F=A^t(D')^s-C^sB^t.\tag{3}$$

If $F\ne0$, its absolute value is at most $2H^{s+t}$. It has $O(E)$ distinct prime divisors in $(X,2X]$, hence at most $O(E^2)$ balanced RSA divisors in our shell. Even if the menu varies with $N$, there are at most $O(E^2)$ choices of $(s,t)$, giving $O(E^4)$ possible moduli per fixed pair of lifts from nonzero resultants. For each such modulus the single-label hit already costs $O(E^2/H)$. Dividing by the number of moduli and using (2) bounds the probability for this pair of menu positions by $O(E^6(1+\log H)^4/Y)$. For a single cell, (3) is simply the nonzero determinant $AD'-BC$. This step uses the RSA average, not independence of two representatives of the same residue.

If $F=0$ with $s=t=1$, it is the very same rational in the same oriented word, not a second column. Otherwise $\max(s,t)\ge2$. By taking absolute values and ordinary rational valuations, $|A/B|=U^s$, $|C/D'|=U^t$ for a positive rational $U$. Its height is at most $\sqrt H$. At fixed $N,s,t$ there are $O(\sqrt H\log H)$ such $U$, and one of the two signed label conditions costs $O(E^2/H)$ for each candidate. This contributes $O(E^2\log H/\sqrt H)$ per word pair. In particular an exact rational power coincidence cannot be counted as a generic modular gain.

Summing the pair bounds over at most $T^2$ positions gives exponents $2c-b$ for reuse and $c-1/(2b)$ for (1), both negative. The exceptional probability for rational powers or nonunit denominators is smaller. Off the exceptional set, each column has an odd prime above $Y$ by (1), and no other column contains it by (2) and (3). This proves the theorem.

## What survives the actual dyadic promotions

Here the absolute exponents need not be small. Draw polynomially many independent uniform unit seeds. At each seed $a_i$ allow polynomially many prescribed labels $a_i^{2^{j}}$ with $j\ge1$, with modular root $a_i^{2^{j-1}}$; the bit positions can depend on $N$, not on the sampled seeds. Remove exact repeats of the *same* exponent at a seed. This includes the public spacing pattern $P K^k$ in the compressed-dual note with randomized seeds in place of the prescribed primes.

Let $U=H^{1/\log\log H}$ and $Y=U^4$. For every fixed $A>0$, except with probability $O_A((\log H)^{-A})$ on balanced RSA and the seeds, a mixed-root square dependency among the complete lists requires **two lifts from the same seed at distinct levels** with

$$2^{|j-k|}>U,\qquad \gcd(h(V_j),h(V_k))>Y.\tag{4}$$

In fact a prime above $Y$ has odd valuation in both selected heights. The same necessary gcd condition holds for a nonzero exact rational valuation relation. The gcd in (4) is directly testable without finding that prime. One can replace $H$ by the public $N$ in (4): they differ by a factor at most four; the power margin $U^2/Y$ below absorbs the resulting $U^{o(1)}$ factors. Rounding the cutoffs to nearby dyadic powers works as well.

To prove this, first take Blum pairs. Every level is a uniform square at fixed $N$ since dyadic powering permutes the odd-order square subgroup; different seeds remain independent. At other balanced pairs discard moduli with $2^{v_2(p-1)}$ or $2^{v_2(q-1)}$ exceeding $(\log H)^D$. Counting integers $1$ modulo the smallest dyadic power above this threshold bounds the fraction of discarded prime choices by $O((\log H)^{1-D})$. On the remaining moduli the probability of any one target at any level is $O((\log H)^{2D}/H)$, uniformly even when the bit positions are enormous. For distinct seeds multiply the bounds. The one-prime bound also excludes the nonunit denominators as before.

With this new $Y$, apply the same Euler product with $t=K\log\log H/\log H$. Then $Y^t=e^{4K}$, a constant for each fixed $K$. The log of the Euler product is at most $C\log\log H+O_K(1)$ with $C$ independent of $K$ by the convexity estimate. Hence $M/H\ll_K(\log H)^{-K+C}$. This beats any specified polynomial after choosing $K$; there is no hypothesis on smooth values. Equation (2) rules out divisors above $Y$ shared between different seeds. For two lifts from one level use (3) with $t=s=1$. For two levels of one seed with $2^{|j-k|}\le U$, use (3) with this dyadic relative degree and the other degree $1$. There are $O(\log U)$ possible dyadic degrees even if the schedule depends on $N$; each nonzero resultant has $O(U^2)$ balanced divisors. The contribution from (2), after normalizing the RSA average and using the one-label hit, is at most $(\log H)^{O_D(1)}U^2/Y$ for polynomially many positions. The exact-power case still requires a lift from $O(\sqrt H\log H)$ candidates. Choose $D$ and then $K$ large enough for the prescribed $A$ and menu size. Each lift now has an odd prime above $Y$; a dependency must cancel that prime, and the only surviving pair type is (4).

In particular a polynomial number of squarings confined, within each seed, to a block of $\lfloor\log_2 U\rfloor$ consecutive bit-position differences cannot supply a useful dependency this way on a positive-density set of random balanced inputs. The block may start at an arbitrarily high bit. For the **widely spaced** ladder the resultant in (3) has degree $K^{|j-k|}$, not bit length $\log K^{|j-k|}$. Counting its balanced divisors by size then no longer pays for (2). Nor is a prime from the fixed small-base menu a uniform anchor. These are two separate limitations; this argument does not refute the stated pooled-rank hypothesis.

## Relation to index calculus and the stopping point

The obstruction occurs before saturation. In [Stange, Algorithm 2.2, Hypothesis 3.1 and Theorem 3.2](../papers/stange-multiplicative-relations.pdf#page=4), enough relation columns give a rational kernel; the sublattice-generation hypothesis then concerns the index of the recovered order lattice. The paper discusses the $L_N[1/2,O(1)]$ relation search and a number-field variant at exponent $1/3$ on pp. 1–2. In a quadratic sieve, the rows are $x^2-N$ with a known modular root; a shared large prime can cancel in a pair or a cycle before the parity solve. Here even after *all* small-prime rows are erased, the remaining valuation matrix already has full column rank in the stated distribution. The proof rules out arbitrary cofactor cycles on those columns, not just completely smooth rows. The constant $1/2$ above is an exclusion range for this menu model, not a sharp saturation threshold or a lower bound for QS, the number field sieve, or factoring. For comparison, [Lenstra–Pomerance, Theorem 10.5](../papers/lenstra-pomerance.md) is a rigorous expected $L_N[1/2,1]$ **algorithm** using quadratic forms, not an assertion that these lift lists have that runtime or yield usable rows there.

The surviving arithmetic question for random seeds is whether the far-level power map forces the gcd in (4) for a positive fraction of balanced moduli and then yields an actual parity dependency with mixed sign. Finding such a gcd alone would not prove the latter. Conditioning the next label on an observed cofactor, as in [the adaptive norm construction](2026-12-04-adaptive-regev-construction.md#recycling-an-arbitrary-opaque-block), also changes the distribution and escapes the theorem. Completing a Euclidean list or doing more linear algebra on a fixed collection does not. I have no positive-density supply of the required far-level divisors or mixed relations.
