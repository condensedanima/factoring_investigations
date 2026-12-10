# Factoring from two partial smooth divisors of the Fermat midpoint

[The splitter](../checks/short_log_constructive.py) takes only an odd integer $N$. It uses at most two rank-12 LLL reductions and 23 midpoint square tests. It split four semiprimes of 225 to 641 bits. On the 385-bit input the primes have ratio greater than $7/5$; ordinary Fermat needs $1.51\times10^{56}$ square tests. Giving a progression search the true smooth divisor of the half-totient still leaves $890926545393621777$ tests. Neither lattice with one of its two congruences removed found a factor.

There is an unconditional count. In every sufficiently large dyadic prime interval $(X,9X/8]$, the same machine splits at least $X^{3/4-o(1)}$ distinct Blum semiprimes with prime gap $\Theta(X)$, and at least $X^{51/40-o(1)}$ with gap $\Theta(X^{5/8})$. On these sets even augmenting the usual smooth $p-1$ exponent by $N^2-1$ has success probability $O(X^{-1/50})$ per uniform unit base. An arbitrary balanced semiprime need not satisfy the lattice bound.

## The two congruences

For $N=pq$ with distinct odd primes $p<q$, write $c=(p+q)/2$, $\delta=(q-p)/2$, $C=\lceil\sqrt N\rceil$, and $w=c-C$. This is the offset of the [Ekerå–Håstad short logarithm](../papers/ekera-hastad.md): $d=c-1$ and every unit satisfies $g^{(N-1)/2}=g^d$. The algorithm uses the following integer polynomials instead of trying to orient group elements:

$$L(Y)=Y+C-(N+1)/2,\qquad F(Y)=(Y+C)^2-N.$$

At the desired integer, $L(w)=-\varphi(N)/2$ and $F(w)=\delta^2$. Choose coprime public odd integers $P,Q>1$ and a search radius $B$. In the proof only, put

$$J=\gcd(P,\varphi(N)/2),\qquad H=\gcd(Q,\delta).$$

No test for membership of an individual prime in $J$ or $H$ is required. The two invariants give different information on the *same* small integer: $J\mid L(w)$ and $H^2\mid F(w)$.

Here is the exact sufficient condition used by the check. Take dimension $k=12$, weights $t=10,u=5$, and

$$\Delta=B^{k(k-1)/2}P^{t(t+1)/2}Q^{2u(u+1)}.$$

If $0\le w\le B$ and

$$J^t H^{2u}>\sqrt{k}\,2^{(k-1)/4}\Delta^{1/k},\tag{1}$$

the algorithm returns a proper divisor. More generally the argument also works for $0\le t<k$ and $0\le 2u\le k$. Equation (1) is a sufficient input-class condition, not a publicly known lower bound on $J$ or $H$. The output and failure are both decided in polynomial bit time without either divisor.

For each $0\le i<k$ take $e=\min(i,t)$ and $h=\min(\lfloor i/2\rfloor,u)$. Form a monic degree-$i$ polynomial $A_i$ by coefficientwise CRT:

$$A_i\equiv Y^{i-e}L^e\pmod {P^e},\qquad A_i\equiv Y^{i-2h}F^h\pmod {Q^{2h}}.$$

A modulus one imposes no restriction. Multiply $A_i$ by $P^{t-e}Q^{2(u-h)}$. Its value at $w$ is a multiple of $J^tH^{2u}$, since the two divisors are coprime. Use these coefficient rows, scaling column $j$ by $B^j$. The basis is triangular and has determinant $\Delta$: the positive exponents $u-\lfloor i/2\rfloor$ occur twice each. LLL gives a nonzero scaled row of norm at most $2^{(k-1)/4}\Delta^{1/k}$. Unscale to $R(Y)$. For $w\le B$, Cauchy–Schwarz bounds $|R(w)|$ by $\sqrt k$ times this norm, so (1) forces $R(w)=0$ over the integers. Every integer root is checked by exact multiplication of the two proposed factors.

For root listing the code bisects the integer interval using the sign variation $V(a)$ of $R(a),R'(a),\ldots$, ignoring zeros. The Budan–Fourier bound counts roots of $(a,b]$ with multiplicity by at most $V(a)-V(b)$; the implementation tests zero separately. Indeed, at a zero block of consecutive derivatives their signs on the left alternate according to their distances to the first nonzero derivative. On the right they all have its sign. Ignoring zero entries at the boundary gives the right-hand variation. Variation therefore never increases, and at a zero of $R$ drops by at least its multiplicity. At most $k-1$ intervals survive per depth, including when there are nonintegral or multiple real roots. This costs $O(k^3\log(2B))$ integer operations. At fixed weights all matrix entries and all these integer evaluations have $O(\log N)$ bits in the schedules below. Each reduction gives at most eleven distinct candidate midpoints.

For comparison, with only the linear data even a supplied exact $J$ gives $1+\lfloor w/J\rfloor$ tests in the ascending midpoint progression. With only the quadratic data, a supplied squarefree odd $H$ yields exactly $2^{\omega(H)}$ roots of $N$ modulo $H^2$ when $\gcd(H,N)=1$: every active prime sees $p\equiv q\not\equiv0$ and its two roots lift. This counts explicit root enumeration, not all possible algorithms. For the one-channel versions of (1), even *complete* agreement $J=P$ or $H=Q$ cannot certify $B\ge P$ or $B\ge Q$, respectively. This follows directly from the displayed determinant (in the quadratic case the nonnegative exponent excess at $B=Q$ is $[(k-2u)(k-2u-1)+2u]/(2k)$).

## Public schedule and counted inputs

Let $Z=2^{\lfloor\log_2 N/2\rfloor}$, so $Z\le\sqrt N<2Z$. Split the odd primes alternately into two sequences starting with 3 in the first, 5 in the second. From initial segments form products $U$ and $Q$, stopping separately at the thresholds below; put $P=U^2$. A selected prime dividing $N$ already gives a divisor. The largest selected prime is $O(\log N)$: the sums of $\log r$ on the two alternating initial segments differ by at most $O(\log r_{\max})$, and the full sum satisfies the prime number theorem. Overshoot changes each product by only a polylogarithmic factor.

| Attempt | Stop $U,Q$ at | $B$ in code | Sufficient counted gap scale $Y$ |
|---|---|---|---|
| Narrow | $Z^{1/10},Z^{1/5}$ | $2^{\lceil(\log_2 Z)/4\rceil}$ | $X^{5/8}$ |
| Wide | $Z^{1/3},Z^{2/3}$ | $\max(1,\lfloor Z/8\rfloor)$ | $X$ |

On every balanced input $q\le2p$, the wide interval contains $w$ because $c/\sqrt N\le3/(2\sqrt2)$; agreement is still needed. For dyadic $X$ and $X<p<q\le9X/8$ one has $Z=X$. In the narrow class $q-p\le Y$ implies $w\le Y^2/(8X)$. Write $S\mid U$, $T\mid Q$ for divisors used to count inputs, with sizes $S=X^{\sigma+o(1)}$, $T=X^{\tau+o(1)}$. Use $(\sigma,\tau)=(7/80,7/40)$ for the narrow attempt and $(5/16,5/8)$ for the wide one. Initial products reach these sizes; removing a bounded number of their primes costs $X^{o(1)}$. Neither divisor goes to the machine.

Select primes $p\equiv1\pmod S$, pair them in the same class modulo $T$, and require $q-p\le Y$. Then $J\ge S^2$ since $S$ is odd and $H\ge T$. The base-$X$ logarithms of the two sides of (1), with $o(1)$ errors, are at least $7/2$ against $79/24$ (narrow) and at least $25/2$ against $107/9$ (wide), using the displayed upper bound for the right side. Both inequalities have fixed slack. On counted pairs below, $w=\Theta(X^{1/4})$ or $\Theta(X)$ respectively, whereas $P,Q=X^{1/5+o(1)}$ or $X^{2/3+o(1)}$. The supplied-$J$ progression alone therefore needs at least $X^{1/20-o(1)}$ or $X^{1/3-o(1)}$ tests, and $\omega(H)\ge\omega(T)\gg\log X/\log\log X$.

To count primes with rough neighbors, take distinct marks $r_-,r_+$ in $(X^{1/50},X^{1/32}]$. Impose $p\equiv3\pmod4$, $p\equiv1\pmod{S r_-}$, $p\equiv-1\pmod{r_+}$. This is one reduced class modulo $4S r_-r_+\le X^{3/8+o(1)}$. [Alford–Granville–Pomerance, Theorem 2.1, p. 712](../papers/agp-shifted-prime-count.md), with fixed distribution exponent strictly between $3/8$ and $5/12$, gives $\gg X/[\varphi(S)(r_--1)(r_+-1)\log X]$ primes in the stated interval at nonexceptional moduli. In detail, use their relative error $1/100$ at $X$ and $9X/8$ and subtract their prime-weight bounds. Remove one odd prime from the eligible pools for each of the boundedly many exceptional divisors that can divide any such modulus; each divisor exceeds $\log X$. This removes only $O(1)$ primes from $S$ and the mark pool. The sum of the reciprocal weights of distinct mark pairs stays bounded below by Mertens' theorem, and a prime can occur in only $O(1)$ marked pairs. We obtain $K\gg X/[\varphi(S)\log X]$ distinct eligible primes.

The hidden divisors can be made exact. Start $S,T$ with the indicated *prefixes* of their pools. The unused suffix primes are between fixed positive multiples of $\log X$, so their total reciprocal mass is $O(1/\log\log X)$. When removing an exceptional divisor, take its largest odd prime: if the divisor can enter our modulus, its odd part is squarefree and the divisor exceeds $\log X$, so that prime tends to infinity. The bounded number of extra deletions still leaves $\sum_{r\mid UQ/(ST)}1/(r-1)=o(1)$. Discard eligible primes congruent to 1 modulo any $r\mid U/S$. Brun–Titchmarsh at modulus $Sr$ bounds this deletion by $O(X/[\varphi(S)\log X])\sum_{r\mid U/S}1/(r-1)=o(K)$. Thus $J=S^2$ for every pair formed from the remaining primes.

Bucket those primes by their unit residue modulo $T$ and by an integer interval of length $\lceil Y\rceil$. There are $O(X\varphi(T)/Y)$ buckets. The mean occupancy grows as a positive power since $Y/(ST)=X^{29/80+o(1)}$ or $X^{1/16+o(1)}$, respectively. Cauchy–Schwarz leaves $\gg K^2Y/[X\varphi(T)]$ unordered distinct pairs. To remove pairs with $q-p\le\eta Y$, fix $p$. Its partner lies in one residue modulo $ST$. The interval Brun–Titchmarsh inequality bounds the count by $O(\eta Y/[\varphi(ST)\log X])$ for every fixed $\eta>0$ and sufficiently large $X$, with uniform implied constant once $\log(\eta Y/ST)\gg\log X$. Relative to the lower pair count this costs $O(\eta X/[K\varphi(S)\log X])=O(\eta)$. Choose a small fixed $\eta$. The resulting gaps are $\Theta(Y)$, so the stated lower bounds on $w$ follow from $c-\sqrt N=\delta^2/(c+\sqrt N)$.

Discard also pairs with $q\equiv p\bmod r$ for any $r\mid UQ/(ST)$. At fixed $p,r$ the interval Brun–Titchmarsh bound is $O(Y/[\varphi(ST)(r-1)\log X])$, since $STr$ remains a fixed power below $Y$. Dividing by the preceding pair count and summing these errors costs $o(1)$ of the pairs. Now $\gcd(\delta,UQ)=ST$, in particular $H=T$. Simply folding *all* these primes into the quadratic constraint loses the guarantee. For a squarefree ambient $D$ and $\rho=\log\gcd(D,\delta)/\log D$, the quadratic-only determinant inequality requires $\log_D B<\rho^2$: at rank $k$, its upper bound before the LLL constants is $4u(k\rho-u-1)/(k(k-1))\le\rho^2$ by completing the square (if $k\rho<1$ the numerator is nonpositive). For $D=UQ$ this certifiable radius is at most $X^{147/640+o(1)}$ in the narrow class and $X^{225/256+o(1)}$ in the wide class, strictly short of $w$ in both. This is a comparison to the determinant guarantee, not a lower bound on univariate factoring algorithms.

Finally discard pairs sharing any prime $r>X^{1/50}$ between $p^2-1$ and $q^2-1$. Each $p$ has $O(1)$ such possible primes. For each, the extra congruence $q\equiv\pm1\bmod r$ permits $O(1+Y/(ST X^{1/50}))$ integer partners. Their total is $o(K^2Y/[X\varphi(T)])$. The same argument discards gaps divisible by $2^{\lceil(\log_2 X)/100\rceil}$, so a long shared binary suffix is unnecessary. The surviving distinct products number at least $X^{1+\log_X Y-2\sigma-\tau-o(1)}$, giving the two exponents stated at the top.

On each survivor, each of $p\pm1,q\pm1$ has a marked prime $r>X^{1/50}$ missing from $N^2-1$. In particular if $r\mid p-1$, then $p\equiv1$ but $q\not\equiv\pm1\pmod r$. For $M=(N^2-1)\operatorname{lcm}(1,\ldots,\lfloor(\log N)^A\rfloor)$ with any fixed $A$, the fraction of bases in $\mathbb F_p^\times$ killed by $M$ is $\gcd(M,p-1)/(p-1)\le1/r$. Sum at the two primes. This bounds the probability of any nontrivial gcd in the ordinary stage-one power chain as well, since each tested exponent divides $M$. It is a uniform-random-base bound, not a lower bound on every chosen-base method. All counts here concern special families, not a positive fraction of semiprimes.

## Reproduction and prior work

Run `python3 checks/short_log_constructive.py` (CPython 3.14.8, fpylll 0.6.4, PARI 2.19.0 via cypari2). The final run printed `ALL PASS`. For a single integer use `python3 checks/short_log_constructive.py N`. The fixture generator constructs primes in congruence classes with PARI `isprime`; the splitter receives only their product. On the examples different left primes are allocated to different neighbors, so the experiment does not require the common $S$ used in the counting proof. Every right-pool prime sees $N$ as a nonzero square, including the deliberately wrong positions. All four inputs had $J<P$, $H<Q$, $w>\max(P,Q)$ and passed (1) with the stated constants.

| Bits | Attempt | Exact ascending Fermat tests | Tests if given exact $J$ | Single-channel runs |
|---:|---|---:|---:|---|
| 225 | narrow | 130151663 | 44 | both missed |
| 417 | narrow | 2183563455705968 | 3455 | both missed |
| 641 | narrow | 586145851934365661423265 | 5541334 | both missed |
| 385 | wide | 150651441233574826593017987681164228166923617649347469435 | 890926545393621777 | both missed |

The 385-bit split was

```
61934267821574593472790938195934227643364913043855329476937191638035422442973771524688743606695483942783461374913049
= 6473261164617514537705657842685441397444241300345773767859
* 9567707257062924697570978245329907510378934513523086097411
```

The script prints every input and factor. It checks the first 4096 Fermat positions, then computes the exact full counts from the verified midpoint; it does not run those enormous loops. Both ordinary stage one with bound 4096 and its $N^2-1$ augmentation gave gcd 1 at bases 2, 3, 5, 7, 11 on every fixture. Hostile checks cover a prime input, an unbalanced input outside both windows, a pool prime dividing $N$, a zero-offset factorization, and repeated or nonintegral roots of the listing polynomial.

The [generator-aware analysis](generator-aware-power-window.md) left its sign statistic open. This construction does not estimate a sign. The [short-log divisor list](../claims/short-log-divisor-list.md) requires the true divisor as input; the [additive gap search](../claims/additive-half-gap-collision-search.md) uses a sumset description. Neither asks for simultaneous partial divisibility of $L(w)$ and $F(w)$. The [dyadic midpoint algorithm](../claims/dyadic-midpoint-rough-semiprimes.md) enumerates at most four roots at a power of two; the many odd prime factors here give exponentially many sign choices in their count. Small-root lattices and weighted CRT interpolation themselves are classical; see [Coppersmith](../papers/coppersmith-small-solutions.md) and [Guruswami–Sahai–Sudan](../papers/guruswami-sahai-sudan.md). The contribution here is the pair of public constraints on the short exponent, the explicit N-only splitter and its counted comparisons. I do not claim a new general lattice-decoding theorem or an improvement to unrestricted factoring.
