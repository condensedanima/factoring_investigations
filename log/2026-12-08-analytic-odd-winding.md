# Finding odd-winding intervals from order class numbers

There is a classical selector that covers an odd winding on **every composite input** under quadratic Dirichlet GRH. It uses a longer prime sum to narrow the search, not an oracle for a high-precision $L$-value. The resulting bit bound is $N^{1/5}(\log N)^{O(1)}$, not polynomial in the bit length. The fifth-root exponent has historical precedent in quadratic fields. The Blum case also gives unconditional lower bounds for the accuracy of short prime sums and an exact obstruction to a geometric-series acceleration.

## A class-number multiple, including in nonmaximal orders

Use the [short twist list](../claims/short-twists-force-mixed-pell.md) and the [paired winding search](2026-12-08-paired-winding-windows.md). The first gives a divisor or at least one useful $D=tN$ among polynomially many candidates, $t\le(\log(2N))^{O(1)}$. In that order $O=\mathbb Z[\sqrt D]$ the least norm-one unit is mixed at primes of $N$ and norm $-1$ is impossible. Its discriminant is $\Delta=4D$, whether or not $D$ is squarefree. The ordinary class number $h=|\operatorname{Pic}(O)|$ and the conventional regulator $R$ satisfy

$$H:=\sqrt D\,L(1,\chi_\Delta)=hR,\qquad \chi_\Delta(n)=(\Delta/n). \tag{A}$$

For clarity, write $\Delta=f^2\Delta_0$ with $\Delta_0$ fundamental **in the proof only**. The field class number formula is $h_K R_K=\sqrt{\Delta_0}L(1,\chi_{\Delta_0})/2$. The order class-number sequence maps $\mathcal O_K^\times$ into $(\mathcal O_K/f\mathcal O_K)^\times/(\mathbb Z/f)^\times$ with kernel $O^\times$; its cokernel is the kernel of the surjection $\operatorname{Pic}(O)\to\operatorname{Pic}(\mathcal O_K)$. The finite group has order $f\prod_{r\mid f}(1-\chi_{\Delta_0}(r)/r)$ by counting units in each split, inert or ramified prime-power quotient. The unit index is $R/R_K$, including when a norm-minus-one field unit does not belong to $O$. Multiplication gives (A), with the omitted Euler factors precisely those of the public imprimitive character. Compare [Castagnos–Joux–Laguillaumie–Nguyen, §2.1, (2)](../papers/castagnos-joux-laguillaumie-nguyen.pdf#page=5) for prime conductor.

There is no need to compute $h$ or its 2-part. Try $H/2^j$ for $0\le j\le\operatorname{bitlen}(4D)$. In the useful order $R$ is the norm-one regulator, and at $j=v_2(h)$ the center is an **odd** multiple of it. This index is in range: periodicity gives $L(1,\chi_\Delta)\le 2+\log\Delta$, and $R\ge\log\sqrt D$ for a nontrivial integral Pell unit. This removes the parity restriction on a class-number period; it does not compute any proper-conductor character.

For a cutoff $Y\ge2$, form the public sum

$$S_Y=\sum_{r^k\le Y}\chi_\Delta(r)^k\left(\frac{1}{k r^k}-\frac{\log r}{Y\log Y}\right),\qquad \widehat H=\sqrt D\exp S_Y.$$

Here $r$ runs over primes. Under quadratic Dirichlet GRH, the [smoothed log-$L$ estimate from Lamzouri–Li–Soundararajan, Lemmas 2.3, 2.5](grh-proof-mechanism-wave.md#computational-meaning-of-1), gives

$$|\log L(1,\chi_\Delta)-S_Y|\ll \frac{\log(2\Delta Y)}{\sqrt Y\log Y}+\frac{\log(2\Delta)}Y. \tag{B}$$

Apply the primitive estimate first. At a masked prime $r\mid f$, the sum of $1/(k r^k)$ over $r^k>Y$ is at most $2/Y$, and the total removed smoothing term for $r^k\le Y$ is at most $1/Y$. There are $O(\log(2\Delta))$ such primes. The algorithm never identifies them. For $(\log(2\Delta))^4\le Y\le\Delta$ the log error is $o(1)$ at large $\Delta$. The harmonic bound above converts it to $|\widehat H-H|\ll\sqrt D(\log(2\Delta))^2/\sqrt Y$. Sieving and evaluating the sum cost $Y(\log(2\Delta))^{O(1)}$ bit operations. Taking $O(\log(2\Delta)+\log Y)$ guard bits with a sufficiently large constant makes numerical error in the center less than one, even after multiplying by $\sqrt D$.

One schedule needs no constant from (B). Double an integer budget $B$ starting at $2$. For each available twist take $Y=B$ and center one paired window at $\widehat H/(2^j\omega)$ for each $j$ above. The explicit increment $\omega=\log((u+\sqrt D)/(u-\sqrt D))$ is bounded away from zero; calculate it to the same guard precision. Use $B$ baby positions per window, with integer start chosen to center its width $B^2\operatorname{bitlen}(D)$ (clip the start at zero). Run the short-twist prime sieve up to the lesser of its prescribed cutoff and $2B+1$; precheck even inputs and perfect powers. For the useful field all required primes have been admitted by a polylogarithmic budget. When $B$ is at least a sufficiently large fixed log-power times

$$1+D^{1/5} 2^{-2v_2(h)/5},$$

the window at the correct $j$ contains $H/(2^j\omega)$: its radius grows as $B^2\operatorname{bitlen}(D)$ and the center error is $O(1+\sqrt D(\log(2\Delta))^2/(2^j\sqrt B))$. The [paired search](2026-12-08-paired-winding-windows.md) then splits $N$. The cost per round is $B(\log(2N))^{O(1)}$, including all twists and divisions; summing gives the stated fifth-root bound. Direct trial division at $B\ge\lfloor\sqrt N\rfloor$ can ensure termination independently of GRH. For Blum inputs one may instead use $3T$ below and skip the dyadic list.

Schoof, *Quadratic fields and factorization* (1982), already obtained GRH fifth-root factoring by quadratic-field methods; [Castagnos et al., pp. 3–4](../papers/castagnos-joux-laguillaumie-nguyen.pdf#page=3) specifically describe his real-quadratic regulator approximation. [Harvey–Hittmeir, Theorem 1.1](../papers/harvey-hittmeir.pdf#page=1), achieve the same main exponent **unconditionally** for general inputs. The calculation here identifies the public centers and precision needed by the masked norm-matching algorithm. Choosing $Y$ polynomial in the bit length makes only the center calculation polynomial, not the guaranteed search.

## The prescribed Blum center

Let $N=pq$ with distinct $p,q\equiv3\pmod4$, $L=\operatorname{bitlen}(N)$, $K=\mathbb Q(\sqrt N)$ and $\chi=(\cdot/N)$. Use the [period products](2026-12-08-blum-period-unit-residue.md) $U_\pm$ and write $T=-\log U_+=\sqrt N L(1,\chi)/2$. The ramified residues of $U_+$ have opposite signs. An interval of width $O(\log N)$ about $3T$ suffices for the integral-order [winding readout](2026-12-07-compact_infrastructure_binary.md), since $U_+^3\in\mathbb Z[\sqrt N]$ is still mixed.

There is a regularization for which the character-dependent log is computable to **additive** $2^{-b}$ in classical polynomial time. Its individual factors can even keep the prescribed residues. But no multiplicative combination of the regularized factors on a common integer-base power sequence, even with arbitrary rational normalization, gives a nonrational unit. Separately, on balanced Blum inputs, short character sums and the usual smoothed Euler products have an actual mean-square error much larger than the width required for $T$. The lower bounds below do not assume GRH.

## A computable log and the missing ideal

For an integer $c\ge2$ put $P_\delta(c)=\prod_{\chi(a)=\delta}(c-\zeta_N^a)$, with $1\le a<N$ and $\delta=\pm1$. These positive algebraic integers are conjugate over $\mathbb Q$; their product is $\Phi_N(c)$. They are the same [Gauss–Dirichlet factors studied by Brent, §§2.2, 3.1](https://maths-people.anu.edu.au/~brent/pd/rpb135.pdf), now evaluated off the unit circle. Pairing conjugates and using the real quadratic Gauss sum gives

$$\log\frac{P_+(c)}{P_-(c)}=-\sqrt N\sum_{j\ge1}\frac{\chi(j)}{jc^j}. \tag{1}$$

After $J$ terms the absolute error is at most $\sqrt N c^{-J}/(c-1)$. Thus $O(L+b)$ Jacobi symbols and polynomial-bit arithmetic suffice, with no factors as input. This differs from an inverse-polylog estimate of $L(1,\chi)$.

Take $c=N+1$. At both ramified primes each $P_\delta(c)$ reduces to the original mixed residue: term by term $c-\zeta^a\equiv1-\zeta^a$. Nevertheless their ratio reduces to $1$ at both, and (1) is at distance at most $1/\sqrt N$ from **zero**. It misses every odd-regulator window of radius $(\log N)/8$ for large $N$: a nontrivial positive norm-one unit $u>1$ in the maximal order satisfies $u-u^{-1}=b'\sqrt N$ for a positive integer $b'$. A norm $-1$ unit is impossible modulo $p$, where $-1$ is nonsquare. The uncentered log has different information. Writing $d=\varphi(N)/2$, one has $|\log P_\delta(c)-d\log c|\le d/(c-1)\le1/2$. Computing that log to error $(\log c)/4$ would already recover $d$ by rounding, hence $p+q=N+1-2d$. Formula (1) canceled precisely that common degree.

In fact, fix **any** integer $c\ge2$, possibly depending on $N$. For all sufficiently large Blum $N$, the only algebraic units of the form

$$s\prod_{a\in S}P_+(c^a)^{m_a}P_-(c^a)^{n_a},\qquad s\in\mathbb Q^\times,\quad S\subset\mathbb Z_{>0}\text{ finite},\quad m_a,n_a\in\mathbb Z,$$

are $\pm1$. To prove this, absorb pairs of equal exponents into the rational scalar. Take the largest $a$ with $m_a\ne n_a$. A prime $r$ with $\operatorname{ord}_r(c)=aN$ splits completely in $\mathbb Q(\zeta_N)$, and $c^a\bmod r$ is a primitive $N$th root. At the prime given by $\zeta_N\mapsto c^a$, exactly the term indexed by $1$ vanishes in $P_+(c^a)$; $P_-(c^a)$ is a unit there. At the conjugate prime of $K$ the valuations switch. No $P_\pm(c^j)$ for $j<a$ can contribute, since $r\nmid c^{jN}-1$. The two valuations of $s$ agree. A unit would therefore require $m_a=n_a$, a contradiction.

Here is the needed primitive divisor argument without a search or an exceptional-case assumption. For $h=aN$ large, Möbius inversion gives $\Phi_h(c)\ge c^{\varphi(h)}\prod_{d\ge1}(1-2^{-d})>2^{\varphi(h)}/4>h$, since $\varphi(h)^2/h\ge1/2$ by the prime-power formula. The product bound follows by removing $d=1$ and using $\prod_{d\ge2}(1-2^{-d})>1-\sum_{d\ge2}2^{-d}$. The prime 2 cannot divide $\Phi_h(c)$: if $c$ is odd use $\Phi_h(1)=1$ since $h$ has at least two distinct odd prime divisors; if $c$ is even use its constant coefficient. For odd $r\mid\Phi_h(c)$ with $t=\operatorname{ord}_r(c)<h$, one has $t\mid h$. Set $h=tv$. Lifting the exponent and inverting over $d\mid v$ gives $v_r(\Phi_h(c))=\sum_{d\mid v}\mu(v/d)v_r(d)$, which is one for a positive power $v$ of $r$ and zero otherwise. All such factors together divide $h$. A remaining prime has order $h$. This proof allows arbitrary exponents in the proposed combination. It does not cover addition gates or several multiplicatively independent bases.

## Adding a conductor

Let $f=Nm$, $m>1$, $(m,N)=1$, and $\theta(a)=\chi(a)\psi(a)$ on $(\mathbb Z/f)^\times$, with $\psi$ a quadratic or trivial character modulo $m$. In either $\theta$-sign product of $1-\zeta_f^a$, reduction at $p$ leaves a primitive $qm$th root. Each unit $b\bmod qm$ has $(p-1)/2$ lifts of each sign regardless of $\psi(b)$. The residue is

$$\Phi_{qm}(1)^{(p-1)/2}=1,$$

because $qm$ has two distinct prime divisors. Both residues at $q$ are likewise $1$. Thus genuine quadratic cross-twists of this full product with a new conductor prime have lost the mixed sign before any numerical approximation. This does not apply to all elliptic units or to taking unspecified roots of the products.

For an imprimitive lift of $\chi$ there is also a global formula. At any level $f$ divisible by $N$, the sign-$\delta$ product over *units* modulo $f$ is

$$U_+^{\,\delta\prod_{r\mid f,\ r\nmid N}(1-\chi(r))} \qquad(r\text{ prime}).$$

At level $fr$, multiplying $1-\zeta_{fr}^a$ over every lift of $b\bmod f$ gives $1-\zeta_f^b$. If $r\nmid f$, exclude the unique multiple of $r$, dividing by $1-\zeta_f^{r^{-1}b}$; if $r\mid f$, all lifts of a unit are units. This proves the formula by induction. Raising conductor exponents over existing primes leaves the period unchanged; a new prime kills it or gives an even power. By comparison, the [Huard–Kaplan–Williams genus formula, Theorems 10.1–10.2](../papers/grh-mechanism-genus-periods.md), retains *proper-conductor* characters in an imaginary quadratic genus average. It does not identify these full real-quadratic products with a genus selected from public small twists.

Halving the Galois orbit is a genuine exception to a naive parity argument about ratios. For odd $a>1$ with $\chi(a)=-1$, the real cyclotomic unit $v_a=\zeta_N^{(1-a)/2}(1-\zeta_N^a)/(1-\zeta_N)$ has norm $\pm U_+^{-1}$ from $\mathbb Q(\zeta_N)^+$ to $K$: squaring that norm gives its norm from the full field, namely $U_+^{-2}$. The phase drops out in pairs. The element inside the norm has a short circuit, but the norm still has degree $\varphi(N)/4$. Its log-sine ratio removes the singularity at $1$ and introduces zeros at the other $a$th roots; the geometric convergence of (1) does not follow.

## How far short character data miss the prescribed center

Fix $A>0$, take $y=\lfloor L^A\rfloor$, $X=2^{(L-1)/2}$, and sample distinct primes $p,q\equiv3\pmod4$ uniformly without replacement from $[X,5X/4]$. Every $pq$ in this experiment has bit length $L$. Write $F(N)=L(1,\chi_N)$ and use RMS on this probability space. The following two bounds hold for all sufficiently large $L$:

* Every real linear estimator $P(N)=\sum_{j\le y}b_j\chi_N(j)$, with arbitrary coefficients fixed on this bit-length block, satisfies $\|F-P\|_2\gg_A y^{-1/2}$. This includes signed sums after any fixed public character twists of the coefficients. A fixed-degree polynomial of degree $k$ in these samples reduces by multiplicativity to the same statement with cutoff $y^k$.
* For any weights $0\le w_{r,k}\le1$ fixed on this block, let $E_w(N)=\exp(\sum_{r\le y}\sum_{k\ge1} w_{r,k}\chi_N(r)^k/(kr^k))$ over primes $r$. Then $\|F-E_w\|_2\gg_A (y\log y)^{-1/2}$. This includes the sharp Euler product and the exponential of the [smoothed log-Euler estimator](grh-proof-mechanism-wave.md#computational-meaning-of-1). An inverse-polynomial fraction of pairs have absolute error $\gg_A(y\log y)^{-1/2}$.

The key inequality keeps the sign of the *long* tail. Let $M\asymp X/\log X$ count primes in the band (prime number theorem modulo 4). For any $t$, put $u_p=(t/p)$ and $Z_t=\chi_N(t)$. Then

$$\mathbb E Z_t=\frac{(\sum_p u_p)^2-\sum_p u_p^2}{M(M-1)}\ \ge -\frac1{M-1}. \tag{2}$$

Take $H=\lfloor X^6\rfloor$. Periodicity gives $F=\sum_{j\le H}Z_j/j+O(N/H)$ uniformly. For every squarefree $d\le2y$, $Z_d^2=1$ since $d<X$. Keeping $j=d$ and using (2) on $dj$ in every other term gives

$$\langle F,Z_d\rangle\ge 1/d-O(\log H/M+X^{-4}). \tag{3}$$

For distinct positive squarefree $d,e\le2y$, $|\langle Z_d,Z_e\rangle|\ll_{A,B}L^{-B}$ for any fixed $B$. Indeed $(de/p)$ is a nonprincipal even character of the prime variable, of conductor at most $4de$ after removing the square part; its twist by $\chi_{-4}$ is odd and nonprincipal. Siegel–Walfisz at these polylogarithmic moduli bounds the prime mean on the $3\bmod4$ band, then the equality in (2) removes the diagonal. No uniform effective threshold is needed here. Thus every Gram submatrix for these $Z_d$ has diagonal $1$ and row sum of off-diagonal absolute values $o(1)$.

Collect the coefficients in $P$ by squarefree kernel; no primes in the band divide $j\le y$. If $\|F-P\|_2<1$, then $\|P\|_2=O(L)$ by the trivial truncated harmonic bound. The Gram lower bound shows the collected coefficients have $\ell^1$ norm $O(L\sqrt y)$. For each squarefree $d\in(y,2y]$, then, $|\langle P,Z_d\rangle|=o(1/y)$, whereas (3) is $\gg1/y$. There are $\gg y$ such $d$ (even a union bound on multiples of squares suffices). The Gram upper bound gives $\sum_d|\langle F-P,Z_d\rangle|^2\le(1+o(1))\|F-P\|_2^2$, proving the first assertion. The case $\|F-P\|_2\ge1$ is immediate.

For the second, expand $E_w=\sum_j c_j Z_j/j$. Each local formal series $\exp(\sum_{k\ge1}w_{r,k}z^k/k)$ is coefficientwise between zero and $(1-z)^{-1}$, so $0\le c_j\le1$ and $c_j=0$ unless $j$ is $y$-smooth. With $s=1/(2(A+1))$ the absolute tail past $H$ is at most

$$H^{-s}\prod_{r\le y}(1-r^{-1+s})^{-1}\le H^{-s}\exp(O_A(y^s))\ll X^{-c_A}$$

for some $c_A>0$. The product estimate follows by summing $j^{-1+s}$ over integers $j\le y$. Now $F-E_w$ has truncated coefficients $(1-c_j)/j\ge0$. At every prime $d\in(y,2y]$ we have $c_d=0$, so (2) again gives $\langle F-E_w,Z_d\rangle\ge1/d-o(1/y)$. Bessel's bound on these $\gg y/\log y$ prime directions proves the claimed RMS. Even **one** omitted prime proves a worst-case lower bound $\gg1/y$ without Siegel–Walfisz. Finally $|F|+|E_w|=O(L)$ by their harmonic truncations, so the RMS bound forces probability $\gg_A1/(L^2y\log y)$ of an error at least a small constant times $(y\log y)^{-1/2}$.

Multiplying by $\sqrt N/2\asymp X$ turns these into errors for $T$. For the Euler estimator some balanced inputs of every sufficiently large bit length miss $T$ by $\gg_A X/\sqrt{y\log y}$, larger than **any** fixed polynomial in $L$. This is compatible with the inverse-polylog precision obtained under GRH by [Lamzouri–Li–Soundararajan, Lemmas 2.3, 2.5](https://arxiv.org/pdf/1309.3595#page=7). [Heath-Brown, Theorem 1](../papers/heath-brown-quadratic-large-sieve.pdf#page=3), gives a quadratic large-sieve *upper* bound over squarefree moduli. Here the lower bound uses a positive square at a specified omitted coefficient and the two-prime structure in (2). It concerns the prescribed unwrapped center, not the probability of hitting some other odd winding. It does not bound adaptive coefficients depending on $N$, general nonlinear processing, or modular-symbol algorithms.

### At the fifth-root cutoff

Under the **same GRH assumption as the selector**, the exponent in its uncertainty for the prescribed Blum center is sharp up to logarithms. Keep the balanced prime band and fix $0<\beta<1/2$. Take $y=\lfloor X^{2\beta}\rfloor\asymp N^\beta$ constant on the band. Write $E=\exp S_y$ for the smoothed estimator using the primitive Blum character. Then

$$\|F-E\|_2\gg_\beta \frac{1}{(1+\log\log X)\sqrt{y\log y}}. \tag{4}$$

For this range work with $\log F$ rather than $F$, so the sum of the absolute coefficients at $\sigma=1+X^{-4}$ is just $\log\zeta(\sigma)=O(\log X)$. Freeze the weights of $S_y$ and use $r^{-k\sigma}$ instead of $r^{-k}$ in its weighted prime-power series. The change is $O(X^{-4}(\log y)^2)$ by summing $(\sigma-1)\log r/(r-1)$. Replacing $\log F$ by $\log L(\sigma,\chi_N)$ costs $O(X^{-4}(\log X)^2(1+\log\log X))$: periodic partial summation after $N$ bounds $|L'(s,\chi_N)|\ll(\log N)^2$ for $1\le s\le2$, and the [GRH lower bound on $L(1,\chi_N)$](../papers/grh-mechanism-genus-periods.md) bounds the denominator. At $\sigma$, the discrepancy has nonnegative weights $(1-w_{r,k})/(kr^{k\sigma})$ multiplying $Z_{r^k}$. At each prime $d\in(y,2y]$ its correlation with $Z_d$ is at least $d^{-\sigma}-O(\log X/M)$ by (2). Including both shifts still leaves $\gg1/y$ for every such $d$.

For distinct primes $d,e$ in this interval, the GRH prime-character estimate $\sum_{p\le x}\psi(p)\log p\ll\sqrt{x}\log^2(2x\,\operatorname{cond}\psi)$, applied to the nonprincipal quadratic character of $de$ and its $-4$ twist, bounds their prime means on the band by $X^{-1/2}(\log X)^{O(1)}$. Equation (2) **squares** the mean before subtracting the diagonal. Hence the sum of the absolute off-diagonal Gram entries in each row is $O(yX^{-1}(\log X)^{O(1)})=o(1)$. Bessel gives $\|\log F-\log E\|_2\gg (y\log y)^{-1/2}$. The primitive version of (B) makes the log difference uniformly $o(1)$ at this cutoff; $F\gg1/(1+\log\log X)$ then proves (4).

At $\beta=1/5$ this gives inputs of every sufficiently large bit length on which $\sqrt N E/2$ misses $T$ by $N^{2/5}/(\log N)^{O(1)}$. Thus one cannot improve the fifth-root tradeoff merely by proving a power-smaller **uniform error for this center**. This is not a lower bound on search time, and makes no assertion about other units near an inaccurate center.

[Independent check](../checks/analytic_odd_winding.py), run as `python3 checks/analytic_odd_winding.py` with Python 3.14.8 and SymPy 1.14.0: 48 literal products in characteristic $p$ or $q$ checked the mixed and trivial residues, including primitive and imprimitive lifts at 5 and 8. Six real evaluations from conjugate pairs agreed with (1); for $N=21,c=2$ the primitive primes $337,5419,92737,1429$ separated the two factors at $a=1,2,3,4$ respectively. The script also checked (2)'s identity on 500 integers, including ramified ones. None of the asymptotic estimates depends on these controls.

The same script accepts `N` to run the unplanted public search; `python3 checks/analytic_odd_winding.py 100160063` returned `10009`. Four separate width-one-baby controls used a prime-sum center with cutoff 256. Independent primitive log-sine sums with Euler masks and expanded Pell units located the correct dyadic division at $j=1$ in each case. The window split $105,357,525,585$ by $3,17,3,13$, respectively (three seed gcds and one giant gcd). In the last case the maximal field $\mathbb Q(\sqrt{65})$ has the norm-negative unit $8+\sqrt{65}$ while the order $\mathbb Z[\sqrt{585}]$ has none. These checks test parity, the order conductor, and coverage, not GRH or the fifth-root complexity.
