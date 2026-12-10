# Refactoring one Hecke product and the obstruction at three factors

One can sample an exact factorization of a *specified* Hurwitz quaternion into two quaternions of prescribed norms, without factoring either norm. This gives an exact coin for a ratio of Hecke degrees. A three-factor law does better on paper: fix **any actual** norm-$N$ quaternion $A$, $N=pq$ with $p,q$ distinct odd primes. Among uniform triples of norm-$N$ factors of $NA$, a single quaternion gcd splits $N$ with probability

$$\frac12-\frac{1}{2(2p+1)(2q+1)}.$$

The two-factor algorithm can refresh either adjacent pair in this triple **without rejection**. Nevertheless, starting with no mixed gcd, even a schedule chosen from the full integer quaternions has probability at most $t(p+q)/((p+1)(q+1))$ of producing a mixed end gcd in $t$ such updates. The two different locations for a backtrack have comparable mass at each prime; the difficulty is changing that location at just one of them. I do not get a polynomial-time factorer.

The Hopf projection also gives an exact sampler of **all** signed, ordered integer triples of norm $m^2$ for every $m\ge1$, including imprimitive triples and without factoring $m$. Its primitive fibers have four elements. This distinguishes the arithmetic actually supplied by an integral lift from a putative extra root at a hidden prime.

## A prescribed two-factor product

Write $H$ for the Hurwitz order, $S_m$ for its shell of reduced norm $m$, and $U=S_1$, of size 24. Use the factor-free uniform index-$h$ sublattice sampler and the left-ideal generator construction of the [composite Hecke calculation](2026-12-08-composite-hecke-construction.md), with column HNF for arbitrary $h$ as in the shared construction. All integers specified as algorithm inputs below are in binary.

Given $C\in S_{ab}$ and $a,b$ odd, we want $C=D B$ with $B\in S_a$, $D\in S_b$. Put $s=ab$. Under the split matrix presentation of $H/sH$, lift the row span of $C$ to a lattice $K$ between $s\mathbb Z^2$ and $\mathbb Z^2$. Indeed $HC$ contains $sH$ and consists modulo $s$ of the matrices with both rows in this span. Since $[H:HC]=s^2$, we have $[\mathbb Z^2:K]=s$. The desired left ideals $HB$ correspond exactly to the index-$a$ superlattices of $K$ in $\mathbb Z^2$. A generator $B$ of any one has norm $a$ and $D=C\bar B/a$ is integral.

Take Smith coordinates so that $K=\operatorname{diag}(s_1,s_2)\mathbb Z^2$, $s_1\mid s_2$, $s_1s_2=s$. Set

$$c=(a,s_2),\qquad u_0=a/c,\qquad h=(a,s_1)/u_0=(a,b,s_1).$$

In these coordinates **every** permitted superlattice, exactly once, is

$$\operatorname{diag}(u_0,c/h)\,L,\qquad [\mathbb Z^2:L]=h. \tag{1}$$

To see this, write its column HNF as $((u,j),(0,a/u))$, with $0\le j<u$ (the displayed pairs here are its rows). Containment of the two Smith columns requires $u\mid s_1$, $a/u\mid s_2$ and $u\mid j s_2/(a/u)$. The first two say $u=u_0 e$, $e\mid h$. Since $(u_0,s_2/c)=1$, the last says $j=u_0 k$, $0\le k<e$. This is precisely (1). For the other expression for $h$, at a prime with $v(s_1)=B_0\le A_0=v(s_2)$ and $v(a)=i$, its valuation is $\min(i,B_0)-\max(0,i-A_0)=\min(i,A_0+B_0-i,B_0)$.

Sample $L$ uniformly at index $h$, undo the Smith transformation and lift the rows back to $H$. Take a shortest vector of this four-dimensional left ideal and multiply it on the left by an independent uniform unit. This gives a uniform ordered pair $(D,B)$ conditional on the *precise integer quaternion* $C$, not just its reduction, since $D$ is determined by $B$ and every intermediate ideal has 24 generators. There are $24\sigma(h)$ pairs. The algorithm never evaluates $\sigma(h)$; the Smith operations, row congruences and fixed-dimensional SVP have polynomial bit cost. In particular $a,b$ may be chosen after seeing $C$, provided their product is its norm.

The same algorithm handles even norms. With $\pi=1+i$, write $C=C_0\pi^{j+k}$ where $v_2(b)=j$, $v_2(a)=k$. An even-norm Hurwitz element is integral (four odd squares sum to 4 modulo 8 in doubled coordinates), and multiplying it by $\bar\pi/2$ gives another Hurwitz element by parity. Conjugation by $\pi$ preserves $H$. For a split $C_0=D_0 B_0$ at the odd norms, return $D=D_0\pi^j$, $B=(\pi^{-j}B_0\pi^j)\pi^k$. Stripping the powers of $\pi$ in reverse gives the inverse bijection.

## A degree ratio one can actually sample

Choose independent uniform $D\in S_b$, $B\in S_a$. Form $C=DB$ and use (1) to resample $C=D'B'$ at those norms. Accept when $HB'=HB$ (equivalently $B'\bar B/a\in U$). Given $C$, the acceptance probability is $1/\sigma(h)$. This cancels the fiber size $24\sigma(h)$ of multiplication. For odd indices,

$$\Pr[\mathrm{accept}]=\frac{\sigma(ab)}{\sigma(a)\sigma(b)},\qquad C\mid\mathrm{accept}\text{ is uniform in }S_{ab}. \tag{2}$$

For even indices use the odd parts inside $\sigma$. Thus (2) is a classical exact coin and also couples a product to a single shell. It is not a binary expansion or an exact rational evaluation of its probability. If $r^i\Vert a$, $r^j\Vert b$ with $i,j\ge1$, write $s_i=1+r+\cdots+r^i$. The loss in the local coin is

$$1-\frac{s_{i+j}}{s_i s_j}=r\frac{s_{i-1}s_{j-1}}{s_i s_j}<\frac1r.$$

This holds at arbitrary depths, not just for squarefree indices. Erasing the $p,q$ local factors of the ratio changes the bias by less than $1/p+1/q$, also if there are other prime factors. This comparison concerns the coins, not an algorithm reading all the quaternions that implement them.

For $a=b=N$, the small correction can be seen on $C$ itself. Set $d=(N,2C_0,2C_1,2C_2,2C_3)$ using its ordinary quaternion coordinates. At $r\mid N$ there is one norm-$r$ intermediate ideal if $C\notin rH$, and $r+1$ if $C\in rH$: locally the quotient has invariants $(1,r^2)$ or $(r,r)$. Thus $h=d$. Under the *single* uniform shell $S_{N^2}$ the probability of $C\in rH$ is $1/(r^2+r+1)$; only one of the local index-$r^2$ lattices is $r\mathbb Z_r^2$. Under the product of two independent $S_N$ it is $1/(r+1)$: the image of the right factor must be the kernel of the left factor. The local shape events in both counts factor by CRT. Prescribing an imprimitive endpoint at **both** primes just gives $C=Nu$, $u\in U$. All $HB$ occur, with the usual uniform norm-$N$ law under resplitting. A prescribed $C$ imprimitive at exactly one has already given the factor $d$.

## Two possible locations for a cancellation

Fix $A\in S_N$, not necessarily random, integral, or invertible in any coordinate chart. Demand

$$D E B=NA,\qquad D,E,B\in S_N. \tag{3}$$

Given the outside elements $B,D$, the only possible middle is $E=\bar D A\bar B/N$, of norm $N$. Work modulo $r=p,q$. Each of $A,B,D$ has rank one, and conjugation is the matrix adjugate. Define

$$X_r=[\ker B_r=\ker A_r],\qquad Y_r=[\operatorname{im}D_r=\operatorname{im}A_r].$$

Then $E$ is integral if and only if $X_r\lor Y_r$ at **each** prime. Indeed $\operatorname{im}\bar B_r=\ker B_r$. Its image under $A_r$ is zero if $X_r$ holds and otherwise is precisely $\operatorname{im} A_r$. The kernel of $\bar D_r$ is $\operatorname{im}D_r$. Divisibility by odd $N$ in $H$ has no additional dyadic condition.

Left units on $B$ and right units on $D$ decorate each pair of end lines in exactly $24^2$ ways. At $r$, there are $r+1$ permitted pairs with $X_r$ and $r$ without $X_r$; in the latter case $Y_r$ is forced. All these choices glue, since the two ends are sampled as separate norm-$N$ ideals and the displayed formula then gives $E$. In the uniform law of (3), $X_p,X_q$ are independent, with $\Pr(X_r)=(r+1)/(2r+1)$. The product of the primes supporting $X$ is just

$$d_X=\gcd(N,\text{four doubled coordinates of }A\bar B).$$

It is also the norm of a common right gcd of $A,B$: the rows of $HA+HB$ have local index $r$ precisely for the same kernel. Likewise $d_Y$ is the gcd from $\bar D A$. There are $(2p+1)(2q+1)$ permissible end pairs apart from units, and $2pq+p+q$ have $1<d_X<N$. This proves the probability in the opening. The total includes $2pq$ pairs in which **neither** matching condition holds globally, one condition at each prime with neither local overlap. Using $N^2$ as the endpoint of four norm-$N$ factors gives the same three-factor bridge after fixing the first factor $A_1$: the remaining product is $N\bar A_1$.

One can generate valid triples cheaply. Make $B=uA$, then choose any $D$; or make $D=Au$, then choose any $B$. Even the union of these two charts misses the $2pq$ pairs just counted. Independently sampling both end shells and testing $E$ instead gives the right uniform law but accepts only

$$\frac{(2p+1)(2q+1)}{(p+1)^2(q+1)^2}.$$

Choose one end uniformly and use the prescribed two-factor sampler on the rest: this always completes the product, but retains the wrong first-end marginal. For example the correct weight of the line of $B$ is proportional to $\prod_{r:X_r}(r+1)$. Uniform $B$ has $\Pr(X_r)=1/(r+1)$, before any completion. If one wants to use raw HNF success to supply the missing weight, the index for the remaining two factors is $h=d_X$. Its raw success is $\sigma(h)/(Lh)$, not $\sigma(h)/L$. The factor $h$ varies across the four profiles. Multiplying by $h/N$ corrects it at inverse-norm cost.

There is a quantitative failure even if **both** of the end marginals are refreshed repeatedly. Start with $d_X,d_Y\in\{1,N\}$, e.g. $B=D=A$, $E=\bar A$. Perform an exact uniform refactorization of either adjacent pair keeping its product fixed, choosing the pair after any inspection of past outputs. Until the first proper end gcd, on holding $D$ fixed either $Y$ holds nowhere (so the fresh $X$ is forced everywhere), or $Y$ holds everywhere (so $B$'s line is fresh uniform at both primes). This follows directly from (3), or from refactoring $\bar D A$ by (1). In the latter case the chance of a proper $d_X$ is exactly

$$\eta=\frac{p+q}{(p+1)(q+1)}.$$

Holding $B$ fixed gives the same alternatives for $Y$. A union bound at the first proper gcd proves the $t\eta$ bound. In particular the total variation distance to the uniform triple law is at least $(2pq+p+q)/((2p+1)(2q+1))-t\eta$. It takes order $\min(p,q)$ such moves even to remove this obstruction to constant-accuracy sampling. Forcing backtracks at both primes, inspecting the first returned quaternion, and sampling a full conditional two-factor fiber therefore do not suffice for this method. The bound is on these two end gcds; it is not a complexity lower bound for factoring by other uses of the transcript.

There is a related test for a *simultaneous* algebraic construction of the two end lines. After fixing the entire history, including $A$, let their two wedges with the target lines be polynomials $f,g$ of total degree $\le d$ in fresh uniform coordinates over $\mathbb Z/N$. This includes rational charts where the denominators are units, by using their numerators and testing denominators separately. If a wedge is identically zero at just one prime, a random evaluation and gcd already split with probability at least $1-d/\min(p,q)$. In the absence of such an identity, a wedge identically zero at both primes forces a global chart; the other wedge has proper zero support with probability at most $d/p+d/q$ unless it too vanishes identically. If neither vanishes identically, $fg$ is a nonzero polynomial over each field. The root bound and CRT give raw probability at most $4d^2/N$ of a valid triple. This applies to polynomially many charts of polynomial degree with new parameters. It does not apply to modular powers of exponential degree or arbitrary functions of the integer output of SVP. A different nonlocal construction of (3) is not excluded.

## What the Hopf fiber supplies

Let $m$ be odd and send $Q\in S_m$ to the pure quaternion $v=Qi\bar Q=(x,y,z)\in\mathbb Z^3$, of squared length $m^2$. For **any** such vector let $g=\gcd(x,y,z)>0$. The fiber has size

$$\#\{Q\in S_m:Qi\bar Q=v\}=r_2(g), \tag{4}$$

where $r_2(g)=\#\{z\in\mathbb Z[i]: z\bar z=g\}$, possibly zero. In particular primitive fibers have four elements, not four independent choices of local signs.

Here $g\mid m$. Write $w=v/g$, $t=m/g$. Exactly one coordinate of $w$ is odd, by reduction modulo 4. Conjugating by a Hurwitz unit cyclically permuting the axes, put that coordinate in position $x$. Work first on $w=(x,y,z)$ itself. The first coordinate of the Hopf image of a half-integral quaternion is even: in doubled coordinates its numerator is the difference of two sums of two odd squares, hence divisible by 8 before division by 4. Thus integer lifts are necessary on this chart. For $Q=a+bi+cj+dk$, the spinor $s=(a+bi,c-di)^t$ satisfies

$$ ss^*=M(w,t):=\frac12\begin{pmatrix}t+x&-z+iy\\-z-iy&t-x\end{pmatrix}.$$

Conversely this identity gives both the desired norm and the Hopf vector. The matrix on the right is integral Hermitian positive semidefinite of rank one. Let $s_0$ generate the saturation of its image line in $\mathbb Z[i]^2$ (divide a nonzero column by its Gaussian gcd). Then $M=\lambda s_0s_0^*$ with $\lambda$ a positive rational, by rank one and the diagonal entries. The entries of $s_0s_0^*$ generate the unit ideal, so $\lambda\in\mathbb Z$. No rational prime divides all entries of $M$: an odd one would divide $x,y,z$, and its trace $t$ is odd. Hence $\lambda=1$. For the original target the matrix is $gM$; its integral spinors are exactly $c_0s_0$ with $c_0\in\mathbb Z[i]$, $c_0\bar c_0=g$. Undo the rotation. This proves (4) and gives a polynomial-bit-time inverse on a primitive fiber. Its lifts differ only by the four Gaussian units on the **right**. In particular a primitive Hopf point is not a way to regenerate an independently oriented second norm-$m$ factor.

One can count the primitive points without a class number. For $r^e\Vert m$ put $\chi_r=(-1/r)$, $s_e=\sigma(r^e)$ and $s_{-1}=0$. Of the $s_e$ local row lattices, $s_{e-2}$ (zero when $e=1$) are contained in $r\mathbb Z_r^2$. On the other $r^{e-1}(r+1)$, $Q_r$ has rank one and its kernel line is uniformly distributed by the $\mathrm{GL}_2(\mathbb Z_r)$ action. The Hopf vector vanishes modulo $r$ exactly when this line is stable under $i$, since $\operatorname{im}\bar Q_r=\ker Q_r$. There are $1+\chi_r$ stable lines. Thus precisely $r^{e-1}(r-\chi_r)$ row lattices give a nonvanishing vector locally. The local choices are independent in the uniform row-lattice count, and left units do not affect primitivity. Dividing by the four lifts gives

$$P(m):=\#\{v\in\mathbb Z^3:v\cdot v=m^2,\ \gcd(v)=1\}=6\prod_{r^e\Vert m}r^{e-1}(r-\chi_r). \tag{5}$$

In particular at the proposed quaternion index $m=N^2$ the probability of divisibility of the Hopf vector by $r\mid N$ is $(1+(1+\chi_r)r)/(1+r+r^2)$. The direct quaternion shell does not sample all imprimitive Hopf targets: for an inert $r$, an odd $r$-valuation of $g$ makes (4) zero.

To obtain the **entire** ternary square shell, take a common dyadic block count $L=1+\lfloor\log_2 m\rfloor$. Propose $d\le m$ with raw mass $1/(Ld)$ and require $d\mid m$. To realize this law, choose a dyadic block $[2^j,2^{j+1})$ uniformly, choose its integer uniformly and accept that integer $d$ with probability $2^j/d$, discarding overflow. At $t=m/d$, use one raw Hurwitz trial with this same $L$, *without* the additional $t/m$ normalization: each $Q\in S_t$ has raw mass $1/(24Lt)$. Keep its Hopf image only if primitive and return $dQi\bar Q$. A target of content $d$ now has four contributing quaternions, so its raw mass is exactly $1/(6L^2m)$, independent of $d$. Summing (5) over $t\mid m$ gives at least $6m$ targets: locally $1+(r-\chi_r)(1+r+\cdots+r^{e-1})\ge r^e$. Thus at most $L^2$ trials are needed on average, with polynomial bit cost. For an even radius $2^a m$ rescale the odd-radius answer by $2^a$: divisibility of three squares' sum by 4 forces all three coordinates even. The construction covers every positive radius, not every nonsquare squared length.

For the full uniform sphere of radius $N=pq$, the content includes $r$ with probability $1/(r+1-\chi_r)$ independently at $p,q$, by (5) and the content decomposition. That is still an inverse-prime event. Conversely, trying to condition a norm-$N^2$ quaternion to project to $N^2i$ asks for a Gaussian integer of norm $N^2$ by (4). If both primes split in $\mathbb Z[i]$, this fiber has $4\cdot 3^2$ elements, compared with $24\sigma(N^2)$ in the quaternion shell. A deliberately chosen point $N$ in the fiber does not sample the split Gaussian prime exponents. On a Blum input all Gaussian solutions in this particular fiber are unit multiples of $N$.

## Primary sources and checks

[Ellenberg, Michel and Venkatesh, *Linnik's ergodic method and the distribution of integer points on spheres*, Props. 2.3 and 2.5, Thms. 1.8 and 1.10](https://www.epfl.ch/labs/tan/wp-content/uploads/2018/10/pointsonspheres.pdf). Proposition 2.3 gives the transitive class action for admissible squarefree $d>3$ and identifies its stabilizer; Proposition 2.5 finds precisely two integral moves among $r+1$ rotations for a split $r>3$. Theorem 1.8 bounds the *fraction* of residue targets with large deviation for $q^2\le d^{1/2-\nu}$, under their coprimality and $d\equiv\pm1\pmod5$ assumptions. Theorem 1.10 concerns pairs $(x,[\mathfrak a]x)$ reduced at a fixed $q$ when the primitive ideal norm grows but is at most $d^{1/2-\epsilon}$. Neither theorem samples a prescribed path conditional on its full product. In particular $d=N^2$ and a test at a prime dividing $N$ are not their good squarefree, coprime-level experiment. The class inverse from [the genus transport calculation](2026-12-06-genus-root-transport.md) needs supplied endpoints and does not give the missing three-factor marginal. This is also distinct from [repeating a prime-ideal completion](2026-12-08-near-prime-bridge.md): here a repeated quaternion endpoint is easy to arrange; the two local locations of its cancellation carry the information.

[Sardari, *Complexity of strong approximation on the sphere*, §1.2 and Theorems 1.2, 1.5, 1.7](https://arxiv.org/pdf/1703.02709#page=4). The free reduced words in the $r+1$ explicitly known LPS quaternion generators give a literal uniform sampler of reduced tree paths at fixed **known prime** $r$: choose the first letter uniformly, then uniformly omit the inverse of the last. Section 1.2 identifies their classes with primitive prime-power quaternions in its parity convention, up to sign/scaling; Theorem 1.7 relates paths to sphere solutions with a specified projective reduction. A uniform unconditioned word does not sample paths to a specified endpoint. The navigation algorithms there take prime level and assume factoring and Conjecture 1.1. They find paths, without claiming a uniform bridge law.

[Lebowitz-Lockard and Pomerance, *Generating random factored Gaussian integers, easily*, §5, Algorithm 4 and Theorem 3](../papers/lebowitz-lockard-pomerance-gaussian.pdf#page=6) give the relevant exact **fiber** distribution: at each split $r^a$ choose its Gaussian prime exponent uniformly in $[0,a]$. Section 5 explicitly assumes the factorization of the prescribed norm. The full algorithm instead produces its own factored norm and is uniform in a disk sector, not a prescribed unfactored circle. [Pollack and Schorn, Theorems 3', 4](../papers/pollack-schorn-three-squares.pdf#page=8) find a three-square representation under ERH or from a factored input; their ternary reduction has no assertion of uniformity. These are different distribution and input guarantees. No priority claim for the square-radius parametrization or counts is needed here.

[Standalone finite control](../checks/shell_to_factor.py), run with `python3 checks/shell_to_factor.py` (CPython 3.14.8, standard library). It compared (1) against all index-$a$ superlattices in 41 cases, and found 9,672 norm-225 quaternion endpoints from 13,824 paths with unit multiples of the rightmost factor identified, checking every multiplicity. For $N=15,35,77$ the counts (permissible end pairs, proper $d_X$, neither global chart) were $(77,38,30),(165,82,70),(345,172,154)$; the last used a trace-zero $A$. The code computed the integral middle and multiplied all three quaternions, without splitting either end line to test membership. It compared (4) and the content-unfolded support with direct enumeration at odd radii $1,5,9,15,21,25,65,77$; at 65 and 77 the respective (primitive, all) ternary counts were $(288,390)$ and $(576,702)$. The probability bounds above come from the fiber counts, not from these finite examples.
