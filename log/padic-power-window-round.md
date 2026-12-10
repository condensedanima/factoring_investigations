# Power windows at a lifted modulus

Let the input be the ordinary work value $y=[g^x]_N$, where $[u]_m\in[0,m)$ denotes the least residue. Write $r=\operatorname{ord}_N(g)$. The [window recovery theorem](../claims/weak-power-window-test-recovers-order.md) needs a gap on two exponent intervals of length $H$, with $r/H$ and the reciprocal gap both polynomial in $\log N$.

For squarefree $N$ with a bounded number of prime factors, no bit of the higher digit of $[y^{eN}]_{N^2}$ has such a gap when $H\ge N^\delta$ for fixed $\delta>0$. This holds uniformly in the public exponent $e$, even if powering kills an entire local orbit. For an **unsaturated** reading on odd semiprimes, every bit of the genuine self-product carry $\lfloor [uy+c]_N^2/N\rfloor$ has gap $O(N^{7/8}\log^4(2N)/H)$. These estimates compare the windows; neither window has to resemble uniform residues. Genuine Fermat quotients on their domains give a separate factor-or-rare alternative. There is a positive decoder on principal units, but they give no nonidentity base at a squarefree modulus.

## A bound without large local order assumptions

Fix $K,C,\delta>0$. Let $Q\le X^K$ have at most $C$ prime factors counted with multiplicity. Suppose that for every $p^v\Vert Q$,
\[
\operatorname{ord}_{p^v}(b)=\operatorname{ord}_p(b)
\]
for a unit $b$. Call this the local order condition. For any two intervals $I,I'$ of the same integer length $H\ge X^\delta$ and any function $F$ on $\mathbb Z/Q$,
\[
\left|\mathbb E_{x\in I}F(b^x)-\mathbb E_{x\in I'}F(b^x)\right|
\ll_{K,C,\delta} \|\widehat F\|_1 X^{-c(K,C,\delta)},\qquad c(K,C,\delta)>0.
\]
The Fourier transform is additive, normalized by $1/Q$. In particular the statement applies to the original squarefree modulus, where the local order condition is automatic.

Proof. It suffices to take $F(z)=e_Q(az)$, with $e_Q(t)=\exp(2\pi i t/Q)$. Cancel $\gcd(a,Q)$ from the character and write $D$ for its conductor. The condition passes to $D$ and to powers of $b$. A constant character contributes zero. Induct on the number of distinct primes in $D$.

If every $p\mid D$ has $\operatorname{ord}_p(b)>X^{\delta/4}$, remove the same number of whole periods from each interval. The two remainders have common length $L<\operatorname{ord}_D(b)$. If $L<X^{\delta/2}$ their normalized contribution is at most $2X^{-\delta/2}$. Otherwise apply [Bourgain–Chang, Corollary 4.5, (4.18)–(4.19), p. 42](../papers/bourgain-chang-subgroups.pdf) with modulus $D$, primitive additive frequency and parameter $\delta/(8K)$. Both $L$ and every required local order exceed $D^{\delta/(8K)}$; changing the starting point multiplies the frequency by a unit. Each remaining sum is $O(L^{1-\epsilon})$, hence contributes $O(X^{-\epsilon\delta/2})$ after division by $H$. We use the corollary on an actual interval of powers, not an exponent-twisted completion of a subgroup sum.

Otherwise take $p^v\Vert D$ with $d=\operatorname{ord}_p(b)\le X^{\delta/4}$. In each row $x=j\bmod d$, the $p^v$ component of $b^x$ is constant by the local order condition. CRT splits off the same constant phase in both intervals. The remaining character is an additive character modulo $D/p^v$ on $b^j(b^d)^t$, $x=j+dt$. The two row counts differ by at most one. Discard unmatched endpoints for total error at most $2d/H$, and apply the induction hypothesis to the two matched intervals in $t$. Their length is at least $\lfloor H/d\rfloor\ge X^{\delta/2}$ for large $X$. If $D/p^v=1$ they agree exactly. Summing with the row lengths as weights proves the estimate. The depth is at most $C$, so the exponent stays positive. This step is why a power-sized *global* window suffices even when a projection is tiny. The stated local order condition cannot simply be dropped: $b=1+p$ modulo $p^2$ gives $b^x=1+px\pmod{p^2}$.

## Which public readings this covers

Take squarefree $N$, fixed $k$, $Q=N^k$, and $s=eN^{k-1}$. The map $y\mapsto y^s\bmod Q$ is a homomorphism on the actual residue classes modulo $N$: the kernel of reduction from units modulo $Q$ to units modulo $N$ has size $N^{k-1}$. At $p^k\Vert Q$, powering by $s$ kills the $p$-part of the local unit group, so $b=g^s\bmod Q$ satisfies the local order condition. On input $y$ the test evaluates $z=[y^s]_Q=[b^x]_Q$ by ordinary modular powering. The cost is polynomial in $\log N$ when $\log(2+|e|)$ is. This addresses numerical higher digits left open by the [saturated gcd identity](../claims/saturated-power-lift-no-split.md).

In fact **every** homomorphism $\rho:\langle g\rangle_N\longrightarrow(\mathbb Z/N^k)^\times$ has the condition if $\gcd(r,N)=1$: the kernel of local reduction at $p$ is a $p$-group. This includes any odd semiprime $N=pq$ with $p<q<2p$, since $p\nmid q-1$ and $q\nmid p-1$. This is a bound on numerical readings of the image, not a construction of arbitrary homomorphisms.

* An interval of $[z]_Q$ has Fourier $\ell^1$ norm $O(\log(2Q))$ by the geometric series. Its affine pullback $z\mapsto az+c\bmod Q$ costs no more, even for a nonunit $a$. This includes thresholds of the high base-$N$ digit. A bit $\lfloor[z]_Q/D_0\rfloor\bmod2$ is an interval test modulo $2D_0$ on the ordinary representative. Each character $\exp(2\pi i h[z]_Q/(2D_0))$ has additive Fourier norm $O(\log(2Q))$ on $\mathbb Z/Q$, again by the geometric series in distance order. The bit thus costs $O(\log^2(2Q))$ (it is constant for $D_0\ge Q$). Use $D_0=N^{k-1}2^j$ for any binary bit of the high digit; no divisibility by $Q$ is needed.
* The carry from adding $[az+c]_Q$ and $[a'z+c']_Q$ equals the sum of their normalized representatives minus $[(a+a')z+c+c']_Q/Q$. Each sawtooth has Fourier norm $O(\log(2Q))$ by averaging interval indicators. This includes carries between two CRT idempotent multiples, even granting those factor-dependent coefficients to the test.
* Products multiply the Fourier norm bounds. An arbitrary decision tree of depth $B$ on these yes/no readings is a sum of at most $2^B$ products of at most $B$ masks or their complements. Even adaptive choices of affine parameters within the tree leave a power saving for $B=o(\log N/\log\log N)$. The masks must read the **same** $z$ (its public multiplicative translates are affine multiples). No bound here covers arbitrary joint computations on different powers or on the full binary representation.

## A genuine unsaturated multiplication carry

Let $N=pq$ be an odd semiprime with distinct primes. Set $z=[u y+v]_N$, allowing arbitrary $u,v$. For any integer $h$ and residue $c$, take the ordinary quotient
\[
C(y)=\left\lfloor\frac{z[hz+c]_N}{N}\right\rfloor .
\]
Every binary bit of $C(y)$ has window gap
\[
\ll (1+|h|)N^{7/8}\log^5(2N)/H.
\]
For the square ($h=1,c=0$) one logarithm drops. This is a bound on the numerical carry in multiplying *canonical* residues. It gives a power saving for $H\ge N^{7/8+\eta}$ and $|h|$ polynomial in $\log N$. In particular it covers squaring after arbitrary public affine recoding and the product of two copies with the same slope and different offsets.

First, the gap of $e_N(Ay+By^2)$ on any two equal-length exponent intervals is $O(N^{3/4}\log(2N)/H)$, or $O(\sqrt N\log(2N)/H)$ for $B=0$. Cancel $\gcd(A,B,N)$ from the phase. At the resulting conductor $D>1$, the coefficients are not both zero at any remaining prime. Complete the interval on the orbit of $g\bmod D$, removing common whole periods first. As in the Jacobi completion, every complete exponent Fourier sum is an average over extensions of the orbit character to all units; CRT factors each extension sum into local sums. At an odd prime $p$, a nonconstant linear phase against any multiplicative character $\psi$ costs at most $\sqrt p$ by the Gauss sum formula. For a nonzero quadratic coefficient $\beta$ take
\[
S=\sum_{t\ne0}\psi(t)e_p(\alpha t+\beta t^2),\qquad
|S|^2=\sum_{w\ne0}\psi(w)\sum_{t\ne0}e_p(\alpha(w-1)t+\beta(w^2-1)t^2).
\]
For $w\ne\pm1$ completing the square bounds the inner sum by $\sqrt p+1$; the other two cost at most $p$ each. Thus $|S|\le2p^{3/4}$. Multiply over the at most two primes and pay $O(\log(2N))$ for interval completion. At $D=1$ the two averages agree. This handles imprimitive frequencies and short local orbits without a balance assumption.

For bit $j$, put $m=2^{j+1}$. The bit asks whether $C(y)\bmod m$ is in $[m/2,m)$. Take $m\le2N$, since larger bits are zero. Partition $z\in[0,N)$ at the at most $|h|$ changes in $k=\lfloor(hz+c)/N\rfloor$, using $c\in[0,N)$. On each resulting interval the ordinary product equals $P(z)=hz^2+(c-kN)z$.

If $m\le N^{1/4}$, let $\bar N=N^{-1}\pmod m$. The exact carry identity is
\[
e_m(t C(y))=e_m(t\bar N P(z))\,e_m(-t\bar N [P(z)]_N).
\]
The first factor is a bounded function modulo $m$ of the ordinary $z$, hence its Fourier norm there is at most $\sqrt m$ by Parseval. Each resulting character of $[z]_N$ has norm $O(\log(2N))$ on $\mathbb Z/N$. Expand the second factor as a function of $[P(z)]_N$; its Fourier norm on $\mathbb Z/N$ is also $O(\log(2N))$ since it is an ordinary linear phase on representatives. The piece indicator costs $O(\log(2N))$ and the half-interval on $\mathbb Z/m$ costs $O(\log(2m))$. Every resulting phase is $e_N(Ay+By^2)$ times a constant, using $z\equiv uy+v\pmod N$. Thus the small-$m$ bound is $O((1+|h|)\sqrt m\,N^{3/4}\log^5(2N)/H)$. A square has only one piece and needs no piece indicator.

If $m>N^{1/4}$, the bit as a function of $z$ has $J=O((1+|h|)(1+N/m))$ cyclic jumps: each piece has at most two monotone portions of $P$, with $0\le P<N^2$, and $\lfloor 2P/(mN)\rfloor$ changes at most $1+2N/m$ times on one such portion. A $0,1$ sequence on $\mathbb Z/N$ with $J$ jumps has Fourier norm $O(1+\sqrt J\log(2N))$. To see this, on a dyadic band $L\le |a|\le\min(2L,N/2)$ choose $s=\lfloor N/(4L)\rfloor$ for $L\le N/8$ and $s=1$ otherwise. Then $|e_N(as)-1|\gg1$. Translating the sequence by $s$ changes at most $Js$ entries. Parseval bounds the squared Fourier mass in that band by $O(Js/N)=O(J/L)$, and Cauchy–Schwarz bounds its absolute mass by $O(\sqrt J)$. Apply the linear phase gap bound after the affine pullback to $y$. At $m>N^{1/4}$ this gives $O(\sqrt{1+|h|}\,N^{7/8}\log^2(2N)/H)$, proving the assertion. For $h$ of order $N$, as can occur for two unrelated affine reads, the stated estimate gives no saving.

There is still a low-bit bound for **unrelated** affine coordinates $z_1=[u_1y+v_1]_N,z_2=[u_2y+v_2]_N$, with arbitrary coefficients, including CRT idempotents. Put $P(y)=(u_1y+v_1)(u_2y+v_2)$ and $C=\lfloor z_1z_2/N\rfloor$. The carry identity now has factors $e_m(t\bar N z_1z_2)$ and $e_m(-t\bar N[P(y)]_N)$. The first is a bounded function on $(\mathbb Z/m)^2$, with Fourier norm at most $m$ by Parseval. Each coordinate character costs $O(\log(2N))$ on the actual affine residue; expanding the second factor leaves the same quadratic phases as before. The gap of bit $j$ is therefore $O(2^{j+1} N^{3/4}\log^5(2N)/H)$. At $H=N^{1-o(1)}$ this excludes the bottom $(1/4-\eta)\log_2 N$ bits for every fixed $\eta>0$ even at arbitrary relative slope. It does not exclude the upper bits there.

## Reciprocal symbols and genuine Fermat quotients

Let $N=pq$ be an odd semiprime. Put $D_N=(-1)^{(N-1)/2}N$. For **any** positive odd denominator $v(y)\equiv uy+c\pmod N$, quadratic reciprocity gives $(D_N/v(y))=((uy+c)/N)$, regardless of which lift the denominator uses. If $u,c$ are units, the absolute window gap of the sign, scoring zero as $0$, is $O(\sqrt N\log(2r)/H)$. Indeed, after the unit change $uy+c=u(y+t)$, extend an exponent character of $\langle g\rangle$ to the unit group and average all its extensions. The complete orbit Fourier sum is an average of products of two local Jacobi sums, each bounded by the square root of its prime. Completing either exponent interval costs $O(\log(2r))$, as in the [orbit-completion proof](../claims/shor-coin-shifted-jacobi-obstruction.md). That sum bound does not need an odd order. Here take $2H\le r$. For $c=0$ only $(g/N)^x$ remains, up to a constant; its gap is at most $2/H$. A nonzero nonunit $u$ or $c$ modulo $N$ already gives a divisor. An identically zero slope gives a constant.

For unsigned numerator $N\equiv3\pmod4$ one must keep the sign $(-1)^{(v-1)/2}$. Choosing the odd representative of $uy\bmod N$ in $[1,2N)$ makes this a mask of $[uy]_N\bmod4$. It has norm $O(\log(2N))$; splitting the two exponent intervals by parity removes $(g/N)^x$, and the preceding squarefree bound applies in each row to $g^2$. If a rule can choose the lift freely, replacing $v$ by $v+2N$ flips that sign without changing the residue. A denominator rule using such a bit can re-encode an arbitrary existing predicate. The reciprocity calculation does not bound that predicate.

For a public exponent $E\ge1$, the integer Fermat quotient $(y^E-1)/N\bmod N$ is defined only when $y^E=1\bmod N$. It is efficiently computed there using $y^E\bmod N^2$. Put $d=\operatorname{ord}_N(g^E)$. The gate opens exactly for $d\mid x$, on a fraction at most $1/d+1/H$ in either window. A $[0,1]$-valued test constant off the gate, with *arbitrary* processing on it, has gap no larger than that fraction: for common off-gate value $a$ and upper bound $f$ on the two fractions, both expectations lie in $[a-af,a+(1-a)f]$. Thus for gap $\epsilon\ge 2/H$, enumerate $j\le\lceil2/\epsilon\rceil$ until $g^{jE}=1$. This gives an order multiple without running the quotient test. On any semiprime base with unequal local order 2-adic valuations, halving that multiple down to the last nonidentity power gives a nontrivial square root of 1 and a factor. There is no guarantee of a split on the other bases.

For $E=N-1$, exactly $D^2$ bases pass already at $x=1$, with $D=\gcd(p-1,q-1)$: the two local groups of roots both have size $D$. Of these bases the proportion with unequal local order 2-adic valuations is $2(1-4^{-v_2(D)})/3\ge1/2$, by counting pairs of elements in the two cyclic 2-parts. They admit the direct order-multiple split with $N-1$. This count does not assume a distribution on the primes.

## Exact positive class and the missing digit

At an arbitrary modulus $M$, all bases with $g\equiv1\pmod{\operatorname{rad}M}$ have a public polynomial-time decoder for the entire exponent modulo the order. The class is recognizable without the factorization: $(g-1)^{\lceil\log_2 M\rceil}=0\bmod M$. Given $Y=h^x$, start with $h=g$. While $h\ne1$, set $d=\gcd(h-1,M)$ and $t=\gcd(d,M/d)$. Here $t>1$: some prime has a deficient valuation in $d$ and every prime of $M$ divides $d$. Since $dt\mid M$ and $t\mid d$,
\[
Y\equiv1+(h-1)x\pmod{dt},\qquad
x\equiv ((Y-1)/d)\,((h-1)/d)^{-1}\pmod t.
\]
The inverse exists since $(h-1)/d$ is coprime to $M/d$. Save the least digit $j$ and replace $(h,Y)$ by $(h^t,Yh^{-j})$ modulo $M$. The remaining exponent is $(x-j)/t$. Applying the congruence at the order shows that $t\mid\operatorname{ord}_M(h)$, so the order drops by exactly $t$. The new gcd with $M$ of $h^t-1$ is at least $dt$. After at most $\log_2 M$ rounds the product of the radices is the exact order and the digits give $x$ modulo it, including for even $M$. This predicts the window perfectly for $2H\le r$.

There are $M/\operatorname{rad}M$ such bases, a fraction $1/\varphi(\operatorname{rad}M)$ of the units. Each nonidentity member already gives a proper divisor via $\gcd(g-1,M)$. At squarefree $M$ there are none besides $1$. More generally, if $a=\operatorname{ord}_{\operatorname{rad}M}(g)$ is bounded by a public polynomial in $\log M$, scan for the first principal $g^a$ with the same nilpotence test. Scan $0\le j<a$ for the unique principal $Yg^{-j}$; its logarithm to base $g^a$ gives the remaining quotient. At squarefree $M$ this extension is just enumeration of a small order.

One extra **correlated** higher residue would compute the logarithm even in the squarefree case. Take $b=(1+N)g^N\bmod N^2$. For the actual work value $y$,
\[
b^x (y^N)^{-1}=1+Nx\pmod{N^2}.
\]
A supplied $b^x$ would therefore recover $x$ itself in $[0,r)$ since $r<N$. The tag cannot be a homomorphism of $y$: at $x=r$ one has $y=1$ but $b^r=1+Nr\not\equiv1\pmod{N^2}$. Supplying that lift for canonical exponents is exactly as strong as supplying their discrete logarithm. Unsaturated powers of a canonical representative need separate analysis: replacing $y$ by $y+uN$ changes its $E$-th power by $uNEy^{E-1}\bmod N^2$. The self-product proof handles $E=2$; for example $[y^{N+1}]_{N^2}$ remains outside both estimates. It should not be identified with the correlated tag. None of these results bounds arbitrary functions of the work value or windows of subpower length on general semiprimes.

[Finite controls: principal decoding, Fermat gates, reciprocity, product carries, and correlated versus saturated lifts](../checks/padic_power_window_round.py). They test the algebra, not the asymptotic power savings.
