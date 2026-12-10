# Splitting balanced products from six noisy CRT residues

[Implementation and fixtures](../checks/direct_factor_construction.py). The only factoring input is $N$. The default makes at most six reductions of rank ten. For every sufficiently large $X$ it splits $X^{4/3-o(1)}$ distinct products of primes $X<p<q\le 2X$. The factors can be separated by a fixed multiple of $X$. Every one of the six public residues can be wrong on a positive fraction of its modulus, measured by log weight, for **both** factors. No good coordinate is identified for the algorithm. This is a sparse family, not a polynomial algorithm for unrestricted semiprimes.

## Six predictions computed from the product

Group the successive primes $3\bmod 4$ into triples. Let $M$ be the shortest product of complete triples with $M^8\ge N^3$. The prime number theorem in this fixed progression puts the last prime at $O(\log N)$, so $M=N^{3/8+o(1)}$. Trial division suffices to build the triples. Check the primes against $N$ if $\gcd(M,N)>1$.

For a unit $x$ at one such prime $\ell$, write $x=(-1)^s h$, where $(-1)^s=(x/\ell)$ and $h$ is a square. This uses $(-1/\ell)=-1$; the square subgroup has odd order. On a triple, pack the three sign bits in $\mathbb F_8=\mathbb F_2[t]/(t^3+t+1)$, in increasing prime order. The automorphism $\tau$ multiplies the packed sign by $t$ and fixes the three odd-order components. Apply it independently on each triple.

For every $j=1,\ldots,6$, $x\mapsto x\tau^j(x)$ is a permutation. Its actions are multiplication by $1+t^j\ne0$ on signs and squaring on the odd components. Invert it on $N$ by dividing the sign by $1+t^j$ and raising each odd component to $(\ell+1)/4$. The CRT gives one residue $a_j\bmod M$. In particular, if $q=\tau^j(p)$ modulo some product of **whole** triples, then $a_j=p$ there. At any individual coordinate where $a_j=p$ one necessarily has $q\equiv\pm p\pmod\ell$: $\tau^j$ preserves the odd component. Partial agreements within erroneous triples are harmless.

## Using the divisor constraint while correcting errors

Here is the finite guarantee used in the check. It applies to any coprime $N,M$ and any public $a\bmod M$, not just the six residues. Let $C$ and $R$ be the center and upper half-width of the integer interval $[\lfloor\sqrt{N/2}\rfloor,\lfloor\sqrt{2N}\rfloor]$, rounded as in the code. A factor $r$ in the interval has $|r-C|\le R$. Write $G=\gcd(M,r-a)$ **in the analysis only**. Choose public integers $0\le u,v\le d$ and put $h=d+1$. The algorithm returns a proper factor whenever, for one such $r$ and one tried $a$,

$$
 \sqrt h\,2^{d/4}R^{d/2}
 \left(N^{u(u+1)/2}M^{v(v+1)/2}\right)^{1/h}<r^uG^v. \tag{1}
$$

Compute $w=N(aN^{-1}\bmod M)$ and set $F(z)=z+C-w$. At $z=r-C$, $F(z)$ is divisible by $rG$: $r\mid N$, $G\mid M$, and $(N,M)=1$. Take the $d+1$ rows of scaled coefficients (column $k$ has scale $R^k$) of

$$
 N^{(u-i)_+}M^{(v-i)_+}F(z)^i,\qquad 0\le i\le d.
$$

Every row evaluates to a multiple of $r^uG^v$ at the desired argument before column scaling. Reducing lower coefficients modulo $N^uM^v$ preserves this property. The matrix stays triangular with determinant $R^{d(d+1)/2}N^{u(u+1)/2}M^{v(v+1)/2}$. LLL gives a nonzero polynomial $H$ whose scaled coefficient norm is at most $2^{d/4}$ times the determinant to the power $1/h$. Cauchy–Schwarz bounds $|H(r-C)|$ by $\sqrt h$ times that norm. Under (1) it must be zero. The implementation lists integer roots by exact closed-interval real-root counts and bisection into disjoint integer ranges. At most $2d$ children per level need testing, over $O(\log N)$ levels. It returns only a verified divisor. No factorization of the constant coefficient is used.

For the default $(d,u,v)=(9,5,8)$, $r=N^{1/2+o(1)}$, $G=N^{1/3+o(1)}$ suffice: the two sides of (1) are $N^{51/10+o(1)}$ and $N^{31/6+o(1)}$. More generally, if $M=N^{\alpha+o(1)}$, $G=N^{\gamma+o(1)}$ with $0<\gamma\le\alpha$, the limiting sufficient condition is $\gamma>\sqrt\alpha/2$. Divide the logarithm of (1) by $d\log N$ and take $u/d\to1/2$, $v/d\to\gamma/\alpha$; the limiting log margin is $(1/4+\gamma^2/\alpha-1/2)/2$. For each fixed strict margin, constants $d,u,v$ suffice for all large inputs. They can be chosen from an advertised target agreement, not measured from a factor. All rows have polynomial bit length, and the degree, number of coordinates and bit lengths account for the cost. With the divisor information disabled ($u=0$), the same optimization needs $\gamma>\sqrt{\alpha/2}$, a factor $\sqrt2$ larger **in log agreement**. At $\alpha=3/8$ even $G=M$ leaves many integers in the balanced interval with the same CRT word: $M=o(\sqrt N)$. This is a comparison of sufficient bounds and ambiguity without divisibility, not a lower bound on other factoring algorithms.

## Why prime pairs satisfy a noisy prediction

Write $P=\pi(2X)-\pi(X)\sim X/\log X$. Let $M_-$ and $M_+$ be the prefix products obtained with inputs $X^2$ and $4X^2$ (round endpoints if necessary). They sandwich every $M(N)$ in the shell, with $M_\pm=X^{3/4+o(1)}$. Choose a product $G$ of whole triples of $M_-$ with $G=X^{2/3+o(1)}$, for example a prefix ending at this threshold. The machine does not use $X$ or $G$. We give a choice below that avoids preset searches for the intact coordinates.

If $G$ has $k$ triples, the seven-cycle action on its units has exactly

$$ \frac{\varphi(G)}7(1+6/8^k) $$

orbits. All six nonidentity powers fix precisely the all-zero packed signs, a fraction $8^{-k}$ of the units. Here $k\to\infty$. Take any set of $S\ge0.97P$ primes in the shell. Cauchy–Schwarz on the orbit occupancies counts at least $(7-o(1))S^2/\varphi(G)$ ordered pairs in a common orbit. The interval Brun–Titchmarsh inequality bounds the occupancy of **one residue** by

$$ \frac{2X}{\varphi(G)\log(X/G)}=(6+o(1))\frac{P}{\varphi(G)}. $$

So pairs having the same residue, including the diagonal, cost at most $(6+o(1))SP/\varphi(G)$. The coefficient $7$ matters: a positive multiple of $P^2/\varphi(G)$ remains. On every remaining pair some $1\le j\le6$ has $q=\tau^j(p)\pmod G$, and (1) applies. Divide by two to discard ordering. This proves the asserted lower bound for distinct products without a prime-equidistribution assumption at modulus $G$.

The count allows all of the following exclusions simultaneously:

* For any fixed $b\ge1$, each of $p-1,p+1,q-1,q+1$ can have at least $b$ distinct prime divisors exceeding $X^\theta$, for some fixed $\theta=\theta(b)>0$. To choose $S$, count the marks $X^\theta<\ell\le X^{1/5}$ in each $r\pm1$ for a random shell prime $r$. The mean tends to $m=\log((1/5)/\theta)$. Its variance is at most $m+o(1)$: Bombieri–Vinogradov handles the first moments at $\ell$ and the second factorial moments at $\ell_1\ell_2\le X^{2/5}$, each product occurring twice. The main terms for distinct primes are $1/((\ell_1-1)(\ell_2-1))$. Taking $m=64(b+1)$ and using Chebyshev twice leaves $S\ge0.97P$ for all large $X$. No independence of the two neighbors is needed. For the progression theorem compare the [dyadic shared-suffix proof](../claims/dyadic-midpoint-rough-semiprimes.md) and [Bombieri–Vinogradov, Theorem 17.1](https://kskedlaya.org/ant/chap-bombieri.html#T-bv).
* Remove $|p-q|<10^{-3}X$. For fixed $p$ and one of the six possible residues of $q\bmod G$, Brun–Titchmarsh on a length $2\cdot10^{-3}X$ interval costs at most $(12\cdot10^{-3}+o(1))P/\varphi(G)$. Six such intervals per $p$ leave a positive constant in the preceding count. Ordinary Fermat now takes $\Omega(X)$ square tests. One can also delete all $|ip-jq|\le X^{3/4}$ for $1\le i,j\le X^{1/16}$: before requiring $q$ prime, there are $O(X^{1+1/8}(1+X^{3/4}/G))=X^{29/24+o(1)}$ possibilities. And if $2^{\lceil(\log_2 X)/4\rceil}$ divides either $q-p$ or $q+p$, CRT costs $O(X(1+X/(GX^{1/4})))=X^{13/12+o(1)}$ pairs. This removes the long common dyadic suffix, including its negative-sign variant.
* Let $V=\gcd(M_+,(p-q)(p+q))$. Remove $V\ge X^{2/3+1/48}$. For each divisor $D\mid M_+$ above that threshold, $D\mid (p-q)(p+q)$ gives at most $2^{\omega(D)}$ classes for $q\bmod D$ at each $p$. Summing costs at most $X(1+X^{1-2/3-1/48})3^{\omega(M_+)}=X^{4/3-1/48+o(1)}$; the number of primes in $M_+$ is $O(\log X/\log\log X)$. On every retained pair, no direction can be correct on more than $(11/12+o(1))\log M$ weight, for either factor. Some direction is correct on at least $(8/9+o(1))\log M$. Thus an exact CRT prediction on all of $M$ really does fail here.

There is also a separation from trying a preset polynomial number of intact subproducts. Fix any $(\log X)^{O(1)}$ divisors $D\mid M_+$ of size at least $X^{0.49}$, before seeing the product. This includes prefixes large enough for standard quarter-of-$\log N$ factor reconstruction. In the proof choose $G$ by retaining each triple of $M_-$ independently with probability $8/9$. With positive probability $G=X^{2/3+o(1)}$ and $D/(D,G)\ge X^{1/40}$ for **every** listed $D$. Indeed the omitted log weight has expectation at least $(\log D)/9$, and each independent summand is bounded by $O(\log\log X)$; the sum of squared ranges is $O(\log X\log\log X)$. Hoeffding's inequality bounds the probability of dipping below half that expectation by $\exp(-\Omega(\log X/\log\log X))$. The same inequality gives $\log G=(8/9)\log M_-+o(\log X)$ with probability tending to one (use deviation $(\log X)^{2/3}$).

Fix such a $G$ and run the same orbit count. For a listed $D$ to be intact even up to arbitrary local signs, $q\equiv\pm p$ is necessary at every prime of $E=D/(D,G)$. CRT with the seven orbit classes gives at most $7\cdot 2^{\omega(E)}(1+X/(GE))$ choices of $q$ per $p$. All listed $D$ together discard at most $X^{4/3-1/40+o(1)}+X^{1+o(1)}$ pairs. The decoder still splits $X^{4/3-o(1)}$ products on which none of those subproducts is intact. This comparison includes arbitrary preassigned local orientations, not schedules that choose their subproducts after inspecting $N$.

## Closest methods and finite runs

This is the lattice interpolation of [Guruswami–Sahai–Sudan, §3, Theorem 3](../papers/guruswami-sahai-sudan.pdf), with the Coppersmith observation that $r\mid N$ supplies vanishing modulo an unknown divisor. One can view the $N$ weight as a zero-residue report at both hidden prime coordinates, of which one is necessarily correct; their contribution to the lattice is computable as a power of $N$. We do not claim a new LLL or list-decoding theorem. [Coppersmith, §11](../papers/coppersmith-small-solutions.pdf) treats supplied partial information on a factor. Here the six words come from $N$ itself, and the prime-pair count survives missing coordinates. The [specified-window construction](../claims/one-pad-fixed-window-false-positive.md) instead uses a root modulo all of $N$ with a supplied origin. [Harvey–Hittmeir, Proposition 3.3](../papers/harvey-hittmeir.pdf) covers a guessed exact residue and interval by a linear form in $p,q$. [Stănică–Mulder–Hittmeir, Lemma 3.2 and Theorem 5.1](../papers/stanica-mulder-hittmeir.pdf) sieve residues of such linear forms, and [Stănică, Theorem 3.13](../papers/stanica.pdf) gives an all-input secondary-factor improvement. Our search does not reduce their worst-case exponent. The existing [dyadic midpoint family](../claims/dyadic-midpoint-rough-semiprimes.md) has a larger lower bound on its own inputs; the dyadic exclusion above distinguishes the present class.

`python3 checks/direct_factor_construction.py` ran in 4.34 seconds here (CPython 3.14.8, fpylll 0.6.4, cypari2 2.2.6, PARI 2.19). The hostile 181-bit product returned no factor. The check also covered a proper gcd when $N\mid M$, the prime $N=7$, endpoint and repeated integer roots, and all units at the first triple for all six maps. On the positive fixtures, $G$ below is the *observed* agreement of the returned factor, not an input:

| bits | $(d,u,v)$ | $j$ | $\log G/\log M$ | ordinary Fermat square tests |
|---:|:---:|---:|---:|---:|
| 181 | $(9,5,8)$ | 2 | 0.8212 | 36,341,289,994,122,089,145,088,225 |
| 253 | $(9,5,8)$ | 3 | 0.8598 | 2,497,350,801,943,412,673,664,341,238,626,975,517 |
| 359 | $(18,9,15)$ | 2 | 0.8171 | 22,494,136,281,959,288,586,503,057,449,708,310,228,682,054,691,278,545 |

Each split satisfied the exact integer form of (1). The same residues and degree with $u=0$ missed each product. The degree-nine solver missed the 359-bit case before the higher-degree call succeeded. The Fermat column is the exact count $(p+q)/2-\lfloor\sqrt N\rfloor$, not a timed loop. The fixtures establish arithmetic behavior; they do not estimate a success rate for random semiprimes.
