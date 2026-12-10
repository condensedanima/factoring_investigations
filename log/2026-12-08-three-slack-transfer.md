# Three unrestricted squares: an Exact Cover reduction and a fixed-dimensional sampler

For a variable number of prefix coordinates, even **finding** a point on
\[
  \sum_{i=1}^s a_i x_i^2+y_1^2+y_2^2+y_3^2=m
\]
is NP-hard. No coordinate classes are needed. A polynomial-size instance for a composite integer $N$ has a nonempty shell, and **every** point supplies a proper factor of $N$. A second instance has a public point but a uniform sample factors $N$ with probability at least $1/2$. Both can have odd target and all three free coordinates nonzero in every solution.

For **each fixed $s$**, there is a conditional positive result: a uniform sampler, including an empty-shell test, for arbitrary positive binary coefficients and arbitrary given linear coordinate classes on the prefix. It uses the raw three-square sampler and the representation lower bound in the question. In particular this covers all five-variable forms with two arbitrary prefix coordinates and three unrestricted unit coordinates. The running-time exponent of the construction below depends on $s$; the hardness reduction uses growing $s$.

The [prefix sampler](../checks/three_slack_transfer.py) takes a raw ternary routine as an argument. Its finite controls exercise the local progressions and both encodings of Exact Cover without needing that routine.

## Encoding Exact Cover

Let $0,\ldots,d-1$ be a nonempty universe and $S_1,\ldots,S_s$ a list of nonempty subsets. Choose a positive $U$ represented by three squares (one may fix $U=3$). Put
\[
 W_j=U16^{2d-j}-16^j,\quad R=U16^d,\quad
 m=R+\sum_{j=0}^{d-1} W_j,\qquad a_i=\sum_{j\in S_i}W_j.
\]
All $a_i>1$, all moduli are $1$, and $m\equiv15\pmod{16}$. Each number has $O(d+\log(d+1)+\log(2+U))$ bits. The same proof works with $R=0$ and the $W_j$ unchanged.

For an arbitrary integer prefix let $c_j=\sum_{i:j\in S_i}x_i^2$. Its residual is $n=R+\sum_j(1-c_j)W_j$. If every $c_j=1$, nonempty sets force every selected $x_i$ to be $\pm1$ and the selected sets form an exact cover. Conversely an exact cover, with either sign for each selected coordinate, gives $n=R$.

Otherwise take the *first* $j$ with $c_j\ne1$.

* If $c_j\ge2$, then $n\le R-W_j+\sum_{k>j}W_k<0$. Indeed, $R+\sum_{k>j}W_k\le U\sum_{t=d}^{2d-j-1}16^t<U16^{2d-j}/15<W_j$. No bound on the later cover counts is needed.
* If $c_j=0$, then $n\equiv-16^j\pmod{16^{j+1}}$. Both $R$ and every later $W_k$ vanish modulo $16^{j+1}$. If $n\ge0$ it is positive and has the form $4^{2j}(8b+7)$, which is not a sum of three squares.

Thus every shell point encodes an exact cover, and every exact cover lifts. At $R=U16^d$ the suffixes are exactly $4^d$ times the ternary shell at $U$: divisibility of a sum of three squares by $4$ forces each coordinate even. In particular, $U=3v^2$ for any odd $v$ has a public suffix and forces all three scaled-back coordinates odd, as their squares sum to $3\bmod8$. At $R=0$ the suffix is zero. In either version a covering family of size $t$ has exactly $2^t$ signed lifts per suffix. Existence is in NP since positivity bounds the bit length of each coordinate by $O(1+\log(2+m))$.

### Unit coefficients and a common linear modulus

The same reduction works on the ordinary sphere with just three unconstrained coordinates. Replace the weighted prefix by unit terms $z_i^2$, each with a prescribed class modulo the **same power of two**. Take the least $q=2^{2\lambda-1}>2m$ with $\lambda\ge2$, put $K=2q=4^\lambda$, and prescribe $z_i\equiv r_i=q/2-a_i\pmod q$. The new target is
\[
 m_{\rm lin}=\sum_i r_i^2+Km.
\]
The least-energy choice is $r_i>0$. Its only other affordable neighbor is $r_i-q$, whose excess energy is $2qa_i=Ka_i$. Indeed, the two next neighbors $r_i+q,r_i-2q$ have excesses $2q(q-a_i),\,2q(q+2a_i)$, each greater than the entire excess budget $Km$ since $a_i\le m$ and $q>2m$. All farther neighbors cost more. Thus each coordinate is a binary selector. The suffix residual divided by $K$ is exactly $m-\sum_{i\ {\rm selected}}a_i$. Multiplication by $K$ preserves ternary solubility and the representation count by coordinate rescaling. Now every exact cover has precisely $r_3(R)$ lifts, even without a promise on its cardinality. One may choose an odd $m_{\rm lin}$: insert a forced singleton set on a new element at position $0$, placing all old elements later. Its weight is the only odd $a_i$, so exactly one $r_i$ is odd. All new numbers have polynomial bit length.

### A witness-preserving reduction from factoring

Here are the details so that the reduction does not require uniformity, empty-shell calls on promised composites, or a search-to-decision oracle. Build the Boolean circuit for $uv=N$, $2\le u,v<N$, with $\lceil\log_2(N+1)\rceil$ bits for each factor. Use an exact double-width product, a fixed-output constraint, and bounded-fan-in gates. The usual binary long multiplication and comparisons have polynomial size. Regard each gate as a constraint on its incident wire bits, including its output bit. Unary constraints fix constants and prescribed outputs.

Give each wire $v$ and each constraint $g$ its own element $U_v,U_g$. Give each incidence $(v,g)$ two elements $I_{vg0},I_{vg1}$. For each bit $b$ make the set $\{U_v\}\cup\{I_{vgb}:g\ni v\}$. For each satisfying local tuple $t$ at $g$ make the set $\{U_g\}\cup\{I_{vg,1-t(v)}:v\in g\}$. The $U$ elements select exactly one bit per wire and one tuple per constraint. The two selected sets at an incidence cover its tokens exactly once precisely when the wire bit equals the tuple bit. This gives a bijection between exact covers and satisfying wire assignments, with polynomially many elements and sets. All covers have the same number of selected sets. The same construction for an arbitrary Boolean circuit proves NP-hardness of shell existence, hence NP-completeness together with the certificate bound above.

Read $u$ from the signs-ignored support of **any** returned shell point. For every composite $N$ this gives a proper factor on the first call, including for every odd semiprime. Recursing on the factors yields a complete factorization; a prime is identified by the empty-shell answer, or separately by primality testing. There are $O(\log N)$ calls and the explicit binary shell input has size polynomial in $\log N$. A sampler only promised on nonempty instances also suffices if primality is tested before calling it. Unlike the [five-variable one-free reduction](../claims/one-free-coordinate-shell-factors.md), this uses growing dimension and does not need mixed square roots to have appreciable sample mass.

For a sampling reduction with a public point, add a selector bit $b$. Accept either $b=1$ and the factor predicate, or $(b,u,v)=(0,0,0)$. Deterministic gates give one complete wire assignment per accepted input. In particular the $b=0$ branch gives exactly one cover, which one can evaluate and lift before factoring. All covers have the same number of shell lifts, since each selects one set per wire and per constraint and admits the same suffixes. An exactly uniform sample chooses the factor branch with probability $F/(F+1)$, where $F$ is the number of ordered proper factorizations of $N$. This is at least $1/2$ for any composite and exactly $2/3$ for a product of two distinct primes. Finding an arbitrary point in this version requires no oracle.

The obstruction used here is at $2$ and at the real place. At an odd prime $p$ there are $a,b$ such that $a^2+b^2=-1\pmod p$: the squares and $-1$ minus the squares each have $(p+1)/2$ elements. One of $a,b$ is a unit, so the solution lifts to $p^e$ keeping the third coordinate $1$. The Chinese remainder theorem gives a ternary zero modulo every odd $N$ with third coordinate $1$. Odd-modulus vanishing of the ternary norm does not force its three coordinates to vanish modulo that modulus.

## Sampling with a fixed number of prefix coordinates

Assume an exact raw ternary proposal with per-point probability $p(A)$ on each shell $0\le u\le A$ at a dyadic bound $A$. It may fail. We use $p(A)^{-1}\ll\sqrt A\,L^{O(1)}$ for all bounds in one instance, where $L=1+\lceil\log_2(2+m)\rceil$, and exact computable ratios between these probabilities (a common unknown factor cancels). For example one can use rates proportional to $2^{-\lceil j/2\rceil}$ for $A=2^j$ with a common inverse-polylogarithmic factor. If necessary, implement the dummy raw event for $u=0$ by asking for $u=1$ and a particular one of its six outputs. Assume polynomial expected bit cost for one raw proposal and the GRH lower bound, for positive $4\nmid u$, $u\not\equiv7\pmod8$,
\[
 r_3(u)\ \ge\ r_3^*(u)\ \gg\frac{\sqrt{u}}{(\log(2u))^C}.
\]
For positive $n$ write $u(n)=n/4^{\lfloor v_2(n)/2\rfloor}$; for $n=0$ put $u(0)=0$. Scaling the three coordinates gives a bijection from the shell at $u(n)$ to the shell at $n$. Legendre's three-square theorem determines emptiness without GRH. The case $m=0$ only requires checking whether each prefix class contains zero. For $s=0$ use the normalized ternary proposal after this same reduction. Assume $m,s\ge1$ below.

### Progressions and their first seven points

For each coordinate $x\equiv r\pmod q$ make a singleton for $x=0$ if allowed. For each sign, partition nonzero $x$ by $v=v_2(x)$ and $|x|/2^v\equiv1$ or $3\pmod4$. Only $0\le v\le\lfloor\log_2\sqrt{m/a}\rfloor$ can occur in a solution. Intersect with the given class by the generalized Chinese remainder theorem, discarding incompatible pairs. In a given sign the magnitudes in the intersection form a ray
\[
 z_0+Qd,\quad d=0,1,\ldots,\qquad Q=\operatorname{lcm}(q,2^{v+2}),\quad z_0>0.
\]
Here $z_0$ is the least positive representative for that signed class of magnitudes. Split off $d=0,\ldots,6$ as individual singletons and leave $d\ge7$ as one part. A cell $T$ chooses one part per coordinate. The cells are disjoint and contain all feasible prefixes. Their number is at most $(1+32L)^s$.

Call a coordinate on a tail $d\ge7$ movable. Its squared-energy differences satisfy, for any two different ray indices,
\[
 v_2\!\big(a[(z_0+Qd)^2-(z_0+Qd')^2]\big)
 =h_i+v_2(d-d'),\qquad h_i=v_2(a)+v_2(Q)+v+1.
\]
Indeed $2z_0+Q(d+d')$ has valuation exactly $v+1$. In particular, for fixed $d\ge7$, the eight inward changes $d\mapsto d-\ell$, $0\le\ell\le7$, give all eight residues modulo $8$ after dividing the energy change by $2^{h_i}$. Differences for two distinct $\ell$ in this range are nonzero modulo $8$ after that division.

Let $M$ be $m$ minus the energies of the cell minima, using $d=7$ on each tail. Discard $M<0$. If $M=0$ there is only one feasible prefix in this cell. With no movable coordinate there is also just one prefix: discard it if its residual is forbidden. For these singleton proposals use the one-point prefix box, with $A_T$ the least power of two at least $\max(1,u(M))$.

For $M>0$ and at least one movable coordinate put $h=\min_i h_i$ over those coordinates and $e=\min(h,v_2(M))$. Every residual in the cell is $M\pmod{2^h}$. Discard the cell if
\[
 e\text{ is even},\qquad h\ge e+3,\qquad M/2^e\equiv7\pmod8.
\]
In this case zero is impossible, and every nonnegative residual has the forbidden class. For all remaining movable cells use the least dyadic $A_T\ge 2M/2^e$. A positive feasible residual has $v_2(n)\ge e$ and $u(n)\le2n/2^e\le A_T$.

### Prefix boxes and exact probabilities

Let $C_T$ allow each movable coordinate independently as far out from $d=7$ as **its own** excess energy is at most $M$. It includes all feasible prefixes in the cell. If $z=z_0+7Q$, the additional index runs from zero through
\[
 D_i=\left\lfloor\frac{\lfloor\sqrt{z^2+\lfloor M/a_i\rfloor}\rfloor-z}{Q}\right\rfloor.
\]
The box size is the product of $D_i+1$ over movable coordinates; both counting and uniform sampling use just integer arithmetic. One can afford a box in place of the tighter [four-square prefix table](2026-12-08-many-square-sampler.md#four-free-directions-in-a-diagonal-form) because $s$ is fixed.

Select a retained cell proportionally to $|C_T|/p(A_T)$ and sample a uniform member. Reject negative or forbidden residuals. At any other residual $n$ run one raw proposal for $u(n)$ with bound $A_T$ and rescale on success. Restart the **whole** trial on failure. With $Z=\sum_T |C_T|/p(A_T)$, each full solution has probability exactly $1/Z$ per trial, since its prefix belongs to one cell. Only ratios of the $p(A_T)$ enter the selection. Computable dyadic scales of polynomial bit length suffice; no approximation to a square root or a class-number ratio enters a Bernoulli draw.

### Nonemptiness and expected cost

From any prefix of a retained movable box replace every additional index $t=d-7$ by $\lfloor t/(2s)\rfloor$. The excess energy is an increasing convex quadratic in $t$ vanishing at zero, so the new total excess is at most $sM/(2s)=M/2$. The residual $n$ is at least $M/2$, and every movable coordinate still has seven inward steps available.

Choose a fixed coordinate realizing $h$. Modulo $2^{h+3}$ its eight inward steps give all residues congruent to $n$ modulo $2^h$. One gives a residual $n'\ge n$ with $v_2(n')=e$ which is a sum of three squares. To check this, if $e=h$, arrange $n'/2^e\equiv1\pmod8$. If $e<h$, all odd parts have valuation removed exactly at $e$. Odd $e$ always works; for even $e$ an odd part other than $7\pmod8$ suffices. With $h-e=1$ or $2$ one can choose such an odd part, and with $h-e\ge3$ the discard test already verified it. The adjusted prefix may be in a different cell, but it still lies in the prescribed original classes. In particular *any* retained box certifies that the **whole** instance is nonempty. Every actual solution survives the cell discards. Having no retained boxes is an exact empty-shell test and does not use GRH.

Across all boxes this map has at most $8s(2s)^s$ preimages of a given final prefix, plus one for the identity map on singleton proposals. Indeed, choose the adjusted coordinate and the step $\ell$; its sign, valuation and odd residue recover its ray and spacing from the final coordinate. Undoing the step recovers the contracted prefix, which determines its original cell. Each of the $s$ contractions then has at most $2s$ possible inputs. For the final residual,
\[
 u(n')\ge n'/2^e\ge M/(2\,2^e),\qquad A_T\le4M/2^e.
\]
Thus $p(A_T)^{-1}\ll L^{O(1)}r_3(n')$ by the assumed primitive lower bound. On singleton proposals the same inequality follows from $A_T\le2\max(1,u(M))$ and $r_3(0)=1$. Sum over box members, with the preceding preimage bound. If $S$ is the total number of full solutions, then
\[
 Z\ \ll\big(1+8s(2s)^s\big)L^{O(1)} S.
\]
The expected number of trials is $Z/S$. Counts, weights, CRT progressions and bit lengths of individual indices are polynomial in the binary input length for fixed $s$. Enumerating $(1+32L)^s$ cells and performing the mixture draws therefore takes expected polynomial bit time for every fixed prefix dimension. No prime factorization of a coefficient, modulus or target is used.
