# Square remainders at hidden large multipliers on balanced semiprimes

A deterministic algorithm, given only $N$, splits $\Theta(X^{3/2}/\log X)$ distinct products of two primes in $I=(X,9X/8]$ in every sufficiently large window. The upper bound counts *all* its successes there. The algorithm tests for square remainders at the ordinary convergents of $\sqrt N$ with denominator at most $N^{1/5}$. This is the single-square case of classical continued-fraction factoring (CFRAC). The result here is a count and a separation from other sufficient conditions, not a new general factorization algorithm.

The same lower count holds after all of the following restrictions. Write $n=\operatorname{bitlength}(N)$. Fix an admissible length-dependent menu as in [the square-root menu model](../claims/sqrt-exponent-menu-obstruction.md), a function $w(n)\to\infty$, an integer $b_0\ge1$ and $0<\theta<1/(4b_0)$. Also fix $\kappa,\tau\ge0$ with $3\kappa+2\tau<2$.

* Both primes are $3\bmod4$, $q-p\ge cX$ and $v_2(q-p)\le C$ for constants independent of $X$. Each of $p-1,p+1,q-1,q+1$ has at least $b_0$ different prime factors $>X^\theta$.
* Let $F_*$ be the product of the prescribed values $F_{j,n}(N,\lfloor\sqrt{k_j N}\rfloor)$. For $s=p,q$ and $h=s-1,s+1,s^2+s+1$, one has $\gcd(h,|F_*|)\le n^{w(n)}$. For every positive $M\mid |F_*|$, both actual orders $\operatorname{ord}_s(2^M)$ exceed $c\sqrt X/n^{w(n)+1}$. The menu can include $N-1$, $N^3-1$, the smooth cofactor exponent, and the scalar norms of the prescribed cubic deck words.
* No integers $k,x,y$ satisfy $1\le k\le X^\kappa$, $|x-\sqrt{kN}|\le X^\tau$ and $x^2-kN=y^2$. Thus the CF witness recovers a square multiplier outside this range without enumerating the multipliers. For example $\kappa=3/5$, $\tau=1/20$ is allowed.

There is a further choice concerning the fixed three-term cubic graph. For any $1\le G=X^{o(1)}$ the proof gives $\gg X^{3/2}/(G\log X)$ products with all the preceding restrictions and mixed unit-conditioned Jacobi-sign TV $O(1/G)$ in either orientation. With $G=\exp((\log\log X)^2)$ this is $X^{3/2-o(1)}$ successes with graph gap smaller than every inverse polynomial in $n$. The full $\Theta$ count takes $G=1$ and makes no useful sign-bias assertion.

## Public algorithm and its certificate

Handle squares by integer square root. On a nonsquare form consecutive convergents $x/t$ of $\sqrt N$ until $t^5>N$. For each nonnegative $R=x^2-Nt^2$ test whether $R=e^2$. Return $\gcd(x-e,N)$ only when proper. The complete-quotient recurrence starts with $m=0,d=1,a=\lfloor\sqrt N\rfloor$; after using the digit $a$ replace $m$ by $da-m$, $d$ by $(N-m^2)/d$, and $a$ by $\lfloor(\lfloor\sqrt N\rfloor+m)/d\rfloor$. This is integer arithmetic throughout. The denominators grow at least as fast as Fibonacci numbers, so the test costs $O(n)$ continued-fraction steps and polynomial bit time, including the first digit beyond the cutoff.

The certificate in the lower bound is a pair of coprime odd integers $a,b$ smaller than either prime, with $ab\le N^{1/5}$ and

$$|a^2p-b^2q|\le H,\qquad H=\lfloor\sqrt X/G\rfloor.$$

Set $x=(a^2p+b^2q)/2$, $t=ab$, $e=|a^2p-b^2q|/2$. Then $x^2-Nt^2=e^2$, and $\gcd(x,t)=1$: reducing $2x$ at a prime dividing $a$ leaves $b^2q$, and conversely. Since $t^2|x/t-\sqrt N|=e^2/(x/t+\sqrt N)<1/2$, Legendre's criterion puts $x/t$ among the ordinary convergents. One of $x\pm e$ is $a^2p$, the other $b^2q$. The prime labels and the square weights are only used in this proof.

## Count by pairing prime multiples of squares

Choose fixed exponents

$$\kappa/4<\alpha_0<\alpha_1<\min\{1/5,(2-\kappa-2\tau)/8\}.$$

They exist because $3\kappa+2\tau<2$. Write $\mathcal P$ for any subset of the primes in $I$ having at least $c_0 X/\log X$ elements. We construct the required subset below. For each dyadic $U\in[X^{\alpha_0},X^{\alpha_1}]$ put the rows $A^2p$, $p\in\mathcal P$, $A$ odd in $[U,2U)$, into bins of width $H$. The rows are distinct by unique factorization. There are $S\gg U X/\log X$ rows and $O(XU^2/H)$ bins. Cauchy–Schwarz, after removing the diagonal, gives $\gg XH/\log^2 X$ ordered collisions, since $H/(U\log X)\to\infty$. A collision satisfies $|A^2p-B^2q|<H$. For fixed $p,A,B$ its possible $q$ lie in an interval centered at $A^2p/B^2$ of length $\asymp L=H/U^2$. Uniformly in these octaves $L$ exceeds a fixed positive power of $X$; Brun–Titchmarsh at modulus one bounds the prime partners by $O(L/\log X)$. All constants below are uniform over the octaves.

Three deletions can be made before counting distinct products. For $\gcd(A,B)>D$ sum over common divisors $d>D$: at most $O(U^2/d^2)$ multiplier pairs use each $d\le2U$. The loss is $O(XH/(D\log^2 X))$. For $|q-p|\le\delta X$, the center formula forces $|A-B|\ll\delta U+1$, so the loss is $O((\delta+U^{-1})XH/\log^2 X)$. This in particular removes repeated primes. Finally, to exclude $q\equiv p\pmod{2^s}$, use the interval Brun–Titchmarsh bound at this fixed modulus: $O(L/(\varphi(2^s)\log X))$ prime partners for each $p,A,B$. Choose $D$ and $s$ sufficiently large and $\delta$ sufficiently small (all fixed). A constant fraction of collisions remains. This gives the separation from [long shared dyadic suffixes](../claims/dyadic-midpoint-rough-semiprimes.md).

Write $a=A/d,b=B/d$ for $d=\gcd(A,B)\le D$. These reduced multipliers supply the certificate, since $ab\le4X^{2\alpha_1}<N^{1/5}$. A single ordered pair $p,q$ has at most one reduced slope across *all* the octaves. Indeed

$$|a/b-\sqrt{q/p}|\ll H/(Xb^2).$$

Two distinct reduced fractions with $b\le b'$ differ by at least $1/(bb')$. This would force $b'/b\gg X/H$, whereas the available denominator ratio is $O(D X^{\alpha_1-\alpha_0})$. A fixed slope occurs for at most $D$ choices of its common multiplier, with bounded octave multiplicity. Summing over $\asymp\log X$ octaves, then forgetting the order of $p,q$, therefore counts $\gg XH/\log X$ different products. The same argument allows an $o(XH/\log^2 X)$ further deletion per octave.

## Why ordinary smaller multipliers fail

If $x^2-kN=y^2$ in the stated $k,x$ window, then $0\le |y|\ll X^{(1+\tau)/2} k^{1/4}$ and $x\pm|y|\asymp X\sqrt k$: here $\tau<1$. Both positive factors are smaller than $N$, and $k<p,q$; one contains $p$ and the other $q$. Thus $ij=k$, $i,j\asymp\sqrt k$ and $|ip-jq|\ll X^{(1+\tau)/2+\kappa/4}$. The reduced square weights give

$$b^2(ip-jq)=(ib^2-ja^2)p+j(a^2p-b^2q).$$

The integer $ib^2-ja^2$ cannot vanish: that would require $a^2\mid i$, $b^2\mid j$, but $a,b\gg X^{\alpha_0}$ and $i,j\ll X^{\kappa/2}$. The second term is $O(X^{(1+\kappa)/2})=o(X)$. Hence $|ip-jq|\gg X^{1-2\alpha_1}$, contradicting the choice of $\alpha_1$. In contrast to the earlier shared-suffix count, this argument allows $1/2\le\kappa<2/3$ when $\tau$ is small enough.

## Four rough neighbors and the menu on a thin set

Start with a positive proportion of primes $p\in I$, $p\equiv3\bmod4$, having $b_0$ prime factors $>X^\theta$ on *each* of $p-1,p+1$. For completeness choose $\theta<\gamma<1/(4b_0)$ and $2b_0$ distinct prime marks in $(X^\theta,X^\gamma]$. Prescribe $p\equiv1$ at half the marks and $p\equiv-1$ at the rest. The moduli (including 4) are below $X^{1/2-\epsilon}$, each appears $O_{b_0}(1)$ times, and the sum of reciprocal totients is bounded below by Mertens' theorem. [Bombieri–Vinogradov at both endpoints](https://kskedlaya.org/ant/chap-bombieri.html#T-bv) gives total prime weight $\gg X$. Each prime or prime power in the window admits only $O_{b_0,\theta}(1)$ markings, so powers of exponent at least two contribute $O_{b_0,\theta}(\sqrt X\log^2 X)$. This is the marking argument of [the dyadic midpoint count](../claims/dyadic-midpoint-rough-semiprimes.md); it requires no short-interval theorem for marked primes.

Write $Y=n^B$ with a sufficiently large fixed $B$ selected below. Take the union of the menus for the at most two bit lengths in the window, and use the smaller threshold $n^{w(n)}$ and the larger $Y$ if necessary. Equivalently, in the estimates $n\asymp\log X$ stands for either length. We may decrease $w$ to at most $\log n$.

For $h(p)=p-1,p+1,p^2+p+1$, the mean over window primes of $\log\prod_{r\le Y}r^{v_r(h(p))}$ is $O(\log Y)$. Each prime-power congruence $h(p)=0$ has at most two roots: for the quadratic they are simple except at 3, where no root lifts to 9. For $r^j\le X^{1/3}$ sum Brun–Titchmarsh against $\log r$, using $\sum_{r\le Y}\log r\sum_{j\ge1}1/\varphi(r^j)\ll\log Y$. For the first power crossing $X^{1/3}$ there are $O(X^{2/3}+1)$ possible integers per $r$; even charging $O(\log X)$ each leaves mean $o(1)$. By Markov, omit $o(X/\log X)$ primes to bound all three smooth parts by $n^{w(n)}$. There are only $n^{O(1)}$ prime factors of the contents of the specified nonzero polynomials. Omit primes $p$ where some such $r>Y$ divides $h(p)$; the cost is $O(n^{O(1)}(X/Y+1))=o(X/\log X)$ by choice of $B$. Also omit primes with $\operatorname{ord}_p(2)\le\sqrt X/n$: they divide $\prod_{j\le\sqrt X/n}(2^j-1)$, whose logarithm is $O(X/n^2)$. These deletions leave a set $\mathcal P$ of the size used in the pairing argument.

The density-one result for a full Cartesian product of primes [does not by itself transfer](../claims/density-one-neighbor-menu-defect.md) to these sparse collisions. The needed short-interval estimate follows from the variation of their slopes. Fix $p\in\mathcal P$, one $r>Y$ dividing any $h(p)$, and an entry $F(N,\lfloor\sqrt{kN}\rfloor)$ of degree at most $D_0=\max(1,\deg F)$. The polynomial $P(Z,V)=F(pZ,V)$ is nonzero modulo $r$ since $r\nmid p$ and the content is nonzero modulo $r$.

For each multiplier pair, put $q_0=pA^2/B^2$ (here $B$ denotes the row multiplier rather than the cutoff exponent) and $\lambda=\sqrt k B/(2A)$. Uniformly on its possible partner interval,

$$\sqrt{kpq}=\beta+\lambda q+O(\sqrt k L^2/X),$$

by Taylor expansion at $q_0\asymp X$. The error is less than 1 for large $X$, as $U\ge X^{\alpha_0}$ and $k\le n^{O(1)}$. Take $T=\lceil n^J\rceil$. Dirichlet approximation gives a reduced $s/t$ with $1\le t\le T$ and $|t\lambda-s|\le1/T$. On $q=tj+c$, partition the consecutive $j$ at the changes of $\lfloor\beta+\lambda c+(t\lambda-s)j\rfloor$. Over all $c\bmod t$ there are $O(t+L/T)$ blocks: the affine function changes by at most $1/T$ per step. On each block the graph of $V=\lfloor\sqrt{kpq}\rfloor$ lies in at most three lines $V=sj+d$ because the Taylor error is less than 1.

Choose $Y> 10(1+\max_j\sqrt{k_j}) T^2$ for the whole menu. Unless a line of slope $s/t$ is a component of $P$ modulo $r$, on a block of $K$ consecutive $j$ there are at most $3D_0(K/r+1)$ possible zeros. Indeed the substitutions $Z=tj+c,V=sj+d$ give nonzero univariate polynomials; $t$ is a unit modulo $r$. The resulting bound over this interval is $O(D_0(L/r+T+L/T))$ and counts integers, not just primes.

A nonzero plane polynomial of degree $D_0$ has at most $D_0$ slopes of affine line factors. Among the possible reduced rationals ($t\le T$, $|s|\le(1+\max\sqrt{k_j})T$), distinct ones give distinct slopes modulo $r$: their nonzero cross-difference has magnitude less than $r$. For each of the at most $D_0$ bad rational slopes $\rho$, the condition $|\sqrt k B/(2A)-\rho|\le1/T$ allows only $O(U/T+1)$ values of $B$ per $A$. Hence at most $O(D_0(U^2/T+U))$ multiplier pairs have a bad approximant; count their $O(L)$ possible partners without any sieve.

There are $O(n)$ choices of $r$ per $p$ and a polynomial-size menu. Combining the last two bounds costs at most

$$O\!\left(n^{C_0}[H/Y+U^2 T+H/T+H/U]\right)$$

bad row collisions per $p$ per octave. Here $C_0$ depends on the menu bounds but not on $J$ or the choice of $Y$. Choose $J>C_0+3$ and then choose the fixed exponent of $Y$ sufficiently large for all preceding requirements. Since $U^2/H\le X^{2\alpha_1-1/2+o(1)}$, this is $o(H/\log X)$. The same holds on reversing $p,q$ and $A,B$. After multiplying by $O(X/\log X)$ starts these losses are negligible in each octave. All surviving gcds divide the respective small-prime parts, as claimed. Dividing $\operatorname{ord}_p(2)$ by its gcd with $M$ gives the actual-order bound. The products $F_*$ on these inputs are nonzero since, for instance, $p-1$ has a large prime mark missed by every entry.

For a cubic deck word $a+b\sigma$ (coefficients evaluated at $N$ and one indicated rounded root), its scalar norm is $a^2-ab+b^2$ and is nonzero as an integer polynomial unless both coefficients vanish identically. Include the norm as a menu entry. The index of its image is at most $\gcd(s^2+s+1,|F_*|)$ in the cyclic inert group and at most $\gcd(s-1,|F_*|)^2$ in the split group. This includes the scalar exponent sufficient conditions of [the crossed-cubic](../claims/crossed-cubic-power-factorer.md) and [single-power](../claims/cubic-torus-public-exponent-factorer.md) constructions. These bounds concern the stated menus and full local groups, not every use of an elliptic curve or torus.

## Fixed graph and the limits of the transfer

At a split $p$ take the multiplier $h=b^2$. Then $|b^2q-a^2(p-1)|\le H+a^2$, so the graph's short-relation length is $O(H+U^2)=O(H)$. At a split $q$ interchange $a,b$ and $p,q$. The [absolute split estimate](split-graph-analysis.md) bounds the unit-conditioned sign distance in [the three-term graph](../claims/three-term-torus-graph-obstruction.md) by a constant times the short-relation length divided by the square root of the split prime. This proves $O(1/G)$ for both orientations. It does not estimate an arbitrary tuned graph or predict a classical simulation of quantum order finding.

There is an elementary matching upper bound for the specified fifth-root cutoff. Every successful primitive convergent $x/t$ has $e^2=x^2-Nt^2\ll\sqrt N\ll X$ by the convergent approximation inequality. Also $\gcd(x,e)=1$: a common prime would divide $t$ or $N$, and in the latter case $N$ squarefree forces it to divide $t$ as well, contrary to $\gcd(x,t)=1$. The two numbers $x\pm e$ therefore have common divisor $h=1$ or 2, with $h=2$ exactly for even $t$. After dividing each by $h$ they are coprime and their product is $N(t/h)^2$. Both are less than $N$ because $x+e\ll X t+\sqrt X\ll X^{7/5}$. Since $t<p,q$, the two numbers must be $p a^2$ and $q b^2$ in some order. Hence $ab=t/h$, $a,b$ are comparable (as $x-e\asymp x+e$), and $|a^2p-b^2q|\ll\sqrt X$.

Group these weights in $O(\log X)$ dyadic ranges $a,b\asymp U\ll X^{1/5}$. There are $O(U^2)$ weight pairs per range. At each $p$ their partner intervals have length $O(\sqrt X/U^2)$; applying Brun–Titchmarsh in an enclosing interval of this size gives $O(\sqrt X/(U^2\log X))$ primes since $U\ll X^{1/5}$. This costs $O(X^{3/2}/\log^2 X)$ per range and proves the upper bound. In particular the algorithm succeeds on a fraction $\Theta(\log X/\sqrt X)$ of the balanced inputs in the window. The proof does not rule out later convergents or dependencies among several nonsquare remainders. Getting such a dependency in polynomially many public steps on arbitrary balanced inputs is precisely the part for which this argument gives no guarantee.

[Standalone arithmetic controls](../checks/balanced_order_construction_round.py), run with CPython 3.14.8, standard library only. The first line exhausts the odd prime pairs in $[11,257]$ with $p<q\le4p$, checking both parity branches of the converse and every qualifying reduced square slope. The second is a fixed balanced Blum pair (true weights $35,33$); the fifth-root cutoff finds just one square remainder, at denominator $1155$. The negative control is $101\cdot211$. These checks concern the elementary arithmetic, not the counting bounds or the sign law.

```
small primes: 962 pairs, 196 hits, 174 odd and 22 even denominators, 90 forced slopes
hidden slope: N=2812251866892509, (x,t,e,g)=(61250422829, 1155, 2246, 56244647); no hit for 21311
```
