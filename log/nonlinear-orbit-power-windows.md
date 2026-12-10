# Reading an exponent window through a short rational lift

On a distinct odd semiprime $N=pq$, a classifier may use the **entire recovered numerator** to decide which denominator interval to inspect. Even if this rule depends on the particular generator and its training data, its gap on adjacent exponent windows of length $H$ is $O_\epsilon(N^{15/16+\epsilon}/H)$ at the square-root reconstruction scale. The bound holds for each generator. A stricter two-sided rectangle rule gives exponent $7/8$. Both bounds concern the unconditional score, including reconstruction failures.

For uniform distinct primes in $[X,2X]$ and a uniform factor-separating base, no order promise is needed: at $H\ge r/\mathrm{poly}(\log N)$ the expected largest gap in these two models is at most $X^{-1/8+o(1)}$ and $X^{-1/4+o(1)}$, respectively, for polylogarithmically many gates.

A comparison which powers *both* lift coordinates escapes this argument. For that specific test, a useful gap would force a low-harmonic Dirichlet character to correlate with a threshold of the actual powers $g^{dv}$ on a nearly square-root-length interval in $v$. The finite measurements below do not establish such a correlation.

## The two decisions

Let $[u]_N$ denote the least nonnegative representative. Given a unit $y$, find a primitive pair
\[
 a\equiv by\pmod N,\quad 0<|a|\le A,\quad 1\le b\le B,\quad 2AB<N.
\]
Two such pairs have determinant divisible by $N$ and of absolute value less than $N$, hence coincide. Both entries are units: a prime of $N$ dividing either would divide both. Writing $a=by-hN$ gives $|y/N-h/b|<1/(2b^2)$ for $y=[y]_N$, with $(h,b)=1$. Thus it suffices to try the ordinary continued-fraction convergents, including $0/1$. This takes polynomial bit time. The exponent, the order and the factors are not used.

Set $A=B=L=\lfloor\sqrt{(N-1)/2}\rfloor$. On a successful reconstruction put $u=[g^{|a|}]_N$, $v=[g^b]_N$. The row carry returns $1_{Nb+Lu\ge NL}$; it returns zero on failure. This uses the entire numerator to set a generator-dependent threshold for the denominator. The two-power comparison uses $F(y)=\operatorname{sgn}(v-u)$ on success and zero on failure; its bounded classifier is $(1+F)/2$. Inversion exchanges $|a|$ and $b$ and preserves success, so $F(y^{-1})=-F(y)$. This symmetry does not guarantee a low sine harmonic. Both decisions use at most two modular exponentiations in addition to the lift.

## A bound uniform in the generator and threshold policy

Write $T$ for a test with a constant value $t_0$ on failure and $0\le T\le1$. On successful lifts suppose $T-t_0$ satisfies either of the following conditions:

* For each signed numerator $a$, the weight is constant on each of at most $K$ disjoint denominator arithmetic progressions and zero elsewhere. Every step is coprime to $N$. All weights, progressions and steps may depend arbitrarily on $a$ and $g$. Intervals are step-one progressions.
* The weight is constant on each of at most $K$ disjoint products of two such arithmetic progressions in the signed box, and zero elsewhere.

The absolute difference between the means of $T(c(g^x)^k)$ on **any two intervals of $H$ consecutive exponents** satisfies
\[
 |\Delta|\ll_\epsilon\frac{\sqrt K\log(2N)}{H}
 \begin{cases}
 A\sqrt B\,N^{3/16+\epsilon} &\text{(each row)},\\
 \sqrt{AB}\,N^{3/8+\epsilon}\log(2N)&\text{(products)}.
 \end{cases}                                                     \tag{1}
\]
Here $c$ is any unit and $k$ any fixed integer. They and the rule may be chosen after training but are fixed when the work value is tested. The bound also holds on averaging over such rules. It does not allow choosing a different transform of $y$ after inspecting its denominator. A transform intended as a polynomial-time algorithm must of course have a polynomial-bit specification. One can interchange numerator and denominator in the row argument (splitting the numerator sign if needed).

To see the scale in (1), let $G=(\mathbb Z/N)^\times$, and put $S(\chi)=\sum_{z\in G}(T(z)-t_0)\overline{\chi(z)}$. Extend Dirichlet characters by zero at nonunits. For nonprincipal $\chi$ and any progression of $U\ge1$ terms of step prime to $N$,
\[
 \left|\sum_{z\text{ in progression}}\chi(z)\right|\ll_\epsilon \sqrt U\,N^{3/16+\epsilon}.           \tag{2}
\]
An invertible step reduces to a unit multiple of a translated interval. For primitive characters use [Burgess, moment parameter 2](https://doi.org/10.1112/plms/s3-13.1.524); the [primitive inequality on p. 1](https://arxiv.org/pdf/2511.17778v2#page=1) also states the cubefree case needed here. For conductor $p$ or $q$, remove multiples of the other prime by subtraction; both resulting primitive sums have length at most $U$. Full periods may be removed. No hypothesis on the size of $U$ relative to the conductor is needed.

By uniqueness, $S(\chi)$ is the sum over primitive pairs of their weights times $\overline{\chi(a)}\chi(b)$. Expand coprimality with $\sum_{d\mid(a,b)}\mu(d)$. Ignore $d$ not prime to $N$ and write $(a,b)=(di,dj)$. Restricting a progression to multiples of $d$ and dividing by $d$ preserves the progression condition: its new step is the old step divided by its gcd with $d$. In a fixed row the nonempty progressions are disjoint and have total length at most $B/d$. By (2) and Cauchy–Schwarz their weighted sum costs $O_\epsilon(N^{3/16+\epsilon}\sqrt{KB/d})$. There are at most $2A/d$ rows, and $\sum d^{-3/2}<\infty$. For the product rule, apply (2) in both coordinates. After division the cells have total cardinality at most $2AB/d^2$, so the sum of the square roots of their cardinalities is at most $\sqrt{2KAB}/d$. Sum over $d\le\min(A,B)$, taking half the indicated $\epsilon$ in each Burgess bound. This proves the respective bounds for $|S(\chi)|$ before the common factor $\log(2N)/H$.

For clarity about the subgroup index, put $h=g^k$, $r'=\operatorname{ord}(h)$ and let $M_0$ bound those nonprincipal sums. Every character $\theta$ on $\langle h\rangle$ extends to $G$. For nontrivial $\theta$, orthogonality gives
\[
 \sum_{z\in\langle h\rangle}(T(cz)-t_0)\overline{\theta(z)}
 =\frac1{[G:\langle h\rangle]}\sum_{\chi|_{\langle h\rangle}=\theta}\chi(c) S(\chi).
\]
Thus every nonconstant **normalized** orbit coefficient has magnitude at most $M_0/r'$. The interval transform at $1\le j<r'$ has unnormalized magnitude at most $r'/(2\min(j,r'-j))$. The constant terms cancel between equal-length windows. Summing gives $O(M_0\log(2r')/H)$, also when a window includes several periods. For $r'=1$ the gap is zero.

At $A=B=L$, $H\asymp r=\operatorname{ord}(g)$ and $K=\mathrm{poly}(\log N)$, (1) gives a power saving as soon as $r\ge N^{15/16+\delta}$ for the row rule, or $r\ge N^{7/8+\delta}$ for the product rule, for any fixed $\delta>0$. If $r=N^{1-o(1)}$, an inverse-polynomial-in-$\log N$ gap would require $K\ge N^{1/8-o(1)}$ in the row model or $K\ge N^{1/4-o(1)}$ in the product model. For example the whole numerator and $O(\log\log N)$ leading or trailing bits of the denominator do not suffice, even with an arbitrary joint lookup on those data. This is a statement about progressions, not the number of arbitrary bits of advice about $b$.

The event itself is not sparse. With the square cutoff its mass on uniform units is
\[
 \frac{2L^2}{N\zeta(2)}\prod_{\ell\mid N,\ \ell\text{ prime}}\frac{\ell}{\ell+1}
 +O\!\left(\frac{L\log(2L)}{\varphi(N)}\right).
\]
Indeed the unit count up to $z$ is $z\varphi(N)/N+O(4)$. Square this count at $z=L/d$, sum with $2\mu(d)$ for $(d,N)=1$, and bound the tail of the Euler product series by $O(1/L)$. The same mass on a full orbit differs by $O_\epsilon(N^{7/8+\epsilon}/r)$, from the trivial $\theta$ in the extension formula after separating the principal character. In particular the success density stays bounded below on near-full-order orbits.

### Averaging on bases that actually split

Choose a uniform ordered pair of distinct primes $p,q\in[X,2X]$, then a uniform unit $g$ conditional on $\gcd(g^{r/2}-1,N)$ giving a proper factor with $r$ even. For every fixed $C$, let $K,r/H\le(\log N)^C$. At $A=B=L$, (1) gives
\[
 \mathbb E_{p,q}\mathbb E_{g\mid\mathrm{split}}\sup|\Delta|\ \le\
 \begin{cases}
 X^{-1/8+o(1)}&\text{(each row)},\\
 X^{-1/4+o(1)}&\text{(products)}.
 \end{cases}
\]
The supremum may include the rules, admissible widths, starts, $c$ and $k$. In particular the proportion of such input/base pairs with an inverse-polynomial-in-$\log N$ gap satisfies the same respective upper bounds by Markov.

Indeed, put $m_p=p-1$, $m_q=q-1$ and let $I_p=m_p/\operatorname{ord}_p(g)$ and $I_q=m_q/\operatorname{ord}_q(g)$. On an unconditioned uniform unit the indices are independent; $I_p$ has the law of $\gcd(z,m_p)$ for uniform $z\bmod m_p$. Hence $\mathbb E I_p=\sum_{d\mid m_p}\varphi(d)/d\le\tau(m_p)$, and likewise at $q$. Since $r$ is the lcm of the two orders,
\[
 \mathbb E_g[N/r]\le\frac{N}{m_pm_q}\gcd(m_p,m_q)\tau(m_p)\tau(m_q).
\]
The independent local order 2-valuations each have largest atom at most $1/2$: in a cyclic group of even order the top 2-valuation has mass $1/2$ and every other has mass at most that. Unequal valuations split, so conditioning costs at most two for every fixed pair.

Over all the distinct prime pairs the **sum** of the gcds is at most $\sum_{d\le2X}\varphi(d)\lfloor2X/d\rfloor^2=O(X^2\log X)$, by counting even the nonprime integers before adding the weights. There are $\asymp X^2/\log^2 X$ pairs by the prime number theorem. The average gcd is therefore $O(\log^3 X)$, and $\tau(m_p)\tau(m_q)=X^{o(1)}$ by the divisor bound. This proves $\mathbb E_{p,q}\mathbb E_{g\mid\mathrm{split}}[N/r]=X^{o(1)}$. In (1) the remaining factors are $N^{-1/16+o(1)}$ or $N^{-1/8+o(1)}$, times $N/r$, with $N\asymp X^2$. This average result does not exclude a strategy that constructs rare low-order bases rather than sampling units.

### Difference from a generator-blind linear family

The row result is pointwise even for a family which cannot be uniformly approximated by the translates of a fixed polynomial-dimensional subspace. Here is a polynomial-time example on any orbit of $r=N^{1-o(1)}$ elements. On a hit use a sign $s(|a|)$; on failure use zero. For the full family let $s(u)=(-1)^{P(\operatorname{bits}(u))}$ for all binary multilinear polynomials $P$ of degree at most five. This costs $O((\log N)^5)$ bits and arithmetic operations to specify and evaluate. These are one-progression row scores, after rescaling to $[0,1]$.

With random independent coefficient bits the signs are six-wise independent: at any $m\le6$ distinct bit strings one can isolate each of them by a product of $m-1$ coordinate literals, one distinguishing it from each other string. Write $R_u$ for the disjoint orbit rows with recovered $|a|=u$. Each has mass at most $w=2L/r$, and their total mass, the squared norm of the score in normalized $L^2$ of the orbit, is at least a constant $c>0$ by the preceding count. Against any fixed unit vector $v$, the inner product is a signed sum with squared coefficient norm at most $w$: apply Cauchy–Schwarz on each $R_u$. Expanding the sixth moment (only even multiplicities survive) bounds it by $O(w^3)$. For a dimension-$m$ subspace and all $r$ cyclic translates, the chance that any projection has squared norm $\ge c/2$ is $O_c(rm^4w^3)$, by testing the $rm$ translated basis vectors at threshold $\sqrt{c/(2m)}$. This is $N^{-1/2+o(1)}$ for $m=\mathrm{poly}(\log N)$. Thus no such subspace with arbitrary translations approximates the whole efficient family to $o(1)$ RMS error. The rescaled scores cost at most one extra constant direction. This comparison is about the family; it does not assert a dimension lower bound for the single two-power comparison.

## What a successful two-power comparison would require

The denominator gate for $F$ is an interval in the ordering by $[g^b]_N$, not by $b$. Suppose $(1+F)/2$ has adjacent-window gap $\eta>0$ for $2H\le r$. Put $R=r/H$, $J=\lceil8R^2/\eta^2\rceil$ and $\tau=\eta/[4R(1+\log J)]$. The [low-harmonic part of the window theorem](../claims/weak-power-window-test-recovers-order.md) gives some signed $1\le |j|\le J$, nonzero modulo $r$, of normalized magnitude at least $\tau$ (an exponent translation only changes phases). The extension formula at $c=1$ yields a character $\chi$ modulo $N$ with $\chi(g)=e^{2\pi i j/r}$ and $|\sum_{z\in G}F(z)\overline{\chi(z)}|\ge2r\tau$. This character must be even, since $F(-z)=F(z)$.

Set $\rho=r\tau/L^2$ and $M_d=\lfloor L/d\rfloor$. There must be $d\le\min(L,\lceil6/\rho\rceil)$, $(d,N)=1$, and a threshold $0\le t<N$ with
\[
 \frac1{M_d}\left|\sum_{v=1}^{M_d}\chi(v)\,1_{[g^{dv}]_N\le t}\right|\ \ge\ \rho/10.                    \tag{3}
\]
To check this, write $D_d$ for the maximum absolute numerator on the left. Expand coprimality as before. For a fixed $|a|=di$, the inner sign in the sum over $b=dv$ is $1-1_{[g^{dv}]\le[g^{di}]}-1_{[g^{dv}]<[g^{di}]}$, so its character sum is at most $3D_d$. Including both numerator signs yields the upper bound $6\sum_{d:(d,N)=1}M_dD_d$. Terms with $d>D=\lceil6/\rho\rceil$ contribute at most $6L^2/D\le\rho L^2$. Since the total is at least $2\rho L^2$ and $6\sum M_d^2\le6\zeta(2)L^2<10L^2$, (3) follows.

For $r\ge N/\mathrm{poly}(\log N)$, $R=O(1)$ and inverse-polynomial $\eta$, (3) needs inverse-polynomial correlation at $d=\mathrm{poly}(\log N)$ and $M_d\asymp\sqrt N/d$. The ungated normalized sum is only $N^{-1/16+o(1)}$ by (2). If $r/J>\max(p-1,q-1)$, the witness must even have conductor $N$, since its value at $g$ has order at least $r/|j|$. The character and factorization in this implication are analytical witnesses, not efficient inputs to a classifier. Neither (2) nor the finite data bound the gated sum in (3).

## Disjoint exponent windows

[Standalone control](../checks/nonlinear_orbit_power_windows.py), run with CPython 3.14.8, seed `301743621465`. For bit parameters $s=6,8,9,16,22$, take the first prime $p\ge2^s$, $p\equiv1\pmod4$, and the first prime $q\ge3\cdot2^{s-1}$ with $q\equiv3\pmod4$ and $(p-1,q-1)=2$. For each, take the CRT base from the least primitive roots $(u_p,u_q^t)$ for **both** $t=1,2$. Both bases have $r=(p-1)(q-1)/2$ and $\gcd(g^{r/2}-1,N)=q$; the script checks the order and split. No input was chosen by its scores. The known orders set the diagnostic width, the largest dyadic $H\le r/4$; they are not passed to the decisions.

The first signed differences compare $[0,H)$ with $[H,2H)$; the fresh pair compares $[2H,3H)$ with $[3H,4H)$. All four are disjoint modulo $r$. No sign or threshold was fitted. At the three smaller sizes the measurements are exact population counts. Otherwise each window uses $m=2048$ fixed-seed draws without replacement. The three columns in each tuple are numerators for the box-hit gap, row-carry gap, and two-power gap, with respective denominators $m,m,2m$. The hit column is the number of successful reconstructions out of $4m$; **all** observations enter every score.

| $p,q$ | $t$ | $H$ | $m$ | hits | first | fresh |
|---|---:|---:|---:|---:|---:|---:|
| 73, 107 | 1 | 512 | 512 | 1272 | 9, 3, 2 | 1, 35, 7 |
| 73, 107 | 2 | 512 | 512 | 1287 | 35, 22, 6 | −30, −29, −4 |
| 257, 419 | 1 | 8192 | 8192 | 20039 | −10, −8, 187 | 35, −14, 87 |
| 257, 419 | 2 | 8192 | 8192 | 20074 | −62, 0, 1 | 20, 52, 36 |
| 521, 787 | 1 | 32768 | 32768 | 79810 | 40, 69, −495 | 90, 152, −64 |
| 521, 787 | 2 | 32768 | 32768 | 80104 | 260, 246, −167 | −72, 212, −212 |
| 65537, 98323 | 1 | 536870912 | 2048 | 4910 | −15, −16, 1 | −13, −7, −47 |
| 65537, 98323 | 2 | 536870912 | 2048 | 5033 | 43, 48, −15 | −6, −19, 54 |
| 4194329, 6291487 | 1 | 2199023255552 | 2048 | 5059 | 39, 32, 25 | −56, −36, 0 |
| 4194329, 6291487 | 2 | 2199023255552 | 2048 | 4911 | 42, 5, 0 | 15, −16, 55 |

For comparison the maximum standard error of a difference of two $[0,1]$ means with independent uniform samples of this size is $1/\sqrt{2m}=1/64$. None of the sampled two-power gaps exceeds that benchmark. Exact gaps at the smaller sizes include both signs. A real low harmonic need not keep its sign at a different offset, and finite gaps establish no asymptotic rate. The row obstacle and the necessary mixed correlation follow from the sums above, not from the control.

The genuinely joint test here is the comparison of the two powered lift coordinates; (1) does not bound its rows in the ordering by $[g^b]_N$. Its fresh gaps on the two larger moduli, retaining both separating bases in their prescribed order, were $(-47,54)/4096$ and $(0,55)/4096$. None of those four bases reproduced a strictly nonzero sign in both the first and the fresh pair. Thus the candidate survives the analytic obstruction, but the larger controls give no reproducible sign prediction. No other joint gate was selected from these data.
