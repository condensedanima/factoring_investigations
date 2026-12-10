# AdelicQuantumDescent: one hidden $\mu_2$-torsor behind the conic tests, and five routes that close on it

I did not get a factor extraction or a polynomial-time algorithm out of the conic Hadamard tests. Every crossover in the three input files is the same object: a $\mu_2$-torsor over $\mathbb Z/N$ whose triviality is public (a Jacobi symbol) and whose point is not. I pushed five constructions with different mechanisms. One gave a general obstruction for uniform samplers, one a parity statement for quadrics over $\mathbb Z/N$, one an exact cubic, one a correction of a lemma I had wrong, one an exact orbit count for a small-field norm equation. None opens.

Tags: (derived) means the argument is written here; (checked) means the standalone script below verifies the finite statement; (inference) means I believe it and did not prove it.

Inputs read: [class-quantum-collision](2026-12-06-class-quantum-collision.md), [genus-root-transport](2026-12-06-genus-root-transport.md), [indefinite-compression-quadratic-hasse](../claims/indefinite-compression-quadratic-hasse.md). I did not re-read the Adleman–Estes–McCurley notes; where I need a conic solver over $\mathbb Z/N$ I take it from the first input. I did not spawn scouts.

## 1. The wall

Write SQROOT($d$) for: given a unit $d$ with $(d/N)=1$ that is a square at both hidden primes, find $y$ with $y^2=d$. The following are equivalent to it, each for a $d$ of that kind.

1. A unit witness at zero displacement for $s=v_0^2$ (first input). It is $(v/u)^2=s$.
2. A nontrivial idempotent of $A_d=(\mathbb Z/N)[T]/(T^2-d)$, or an eigenvector $Tv=cv$ with $v$ regular: then $c^2=d$. (First input for the idempotent.)
3. A $\mathbb Z/N$-line on the smooth quadric surface $x^2-dy^2=zw$ (derived, checked D). For $P_0=(0:0:1:0)$ a line $\{P_0+tV\}$ lies on the surface iff $Q(P_0+tV)=t^2(v_1^2-dv_2^2-v_3v_4)-tv_4$ vanishes identically, that is $v_4=0$ and $v_1^2=dv_2^2$. A line not through $P_0$ meets $\{w=0\}$ in a point with $x^2=dy^2$, unless it lies in $\{w=0\}$ and is one of the two asymptotes.
4. A maximal isotropic $3$-space for $d|x|^2=|y|^2$ (derived, checked E). Its column matrix $T$ satisfies $T^tT=dI$, so $(\det T)^2=d^3$ and $(\det T/d)^2=d$; conversely $v_3=\pm(v_1\times v_2)/\sqrt d$ builds one.
5. A half of $C=S^2$ in $\operatorname{Pic}(\mathcal O_{-kN})$ through the root of the leading coefficient, and an integral border of determinant $-1$ (second input).

### 1.1 Signs in the genus-log conic

Let $D=-n\equiv5\bmod 8$ be fundamental and $C=(a,b,c)$ a class with $(a,2n)=1$. From $4aF(x,y)=(2ax+by)^2+ny^2$ one gets $(F(x,y)/\ell)=(a/\ell)$ for each $\ell\mid n$ and primitive $(x,y)$. With the genus characters $(a/p^*)$ for $D\equiv1\bmod4$, $C$ lies in the principal genus iff $a$ is a square mod $n$. I checked the convention on $D=-7$: the principal form represents $11\equiv3\bmod4$ and $(11/7)=+1$. Every $\ell\mid n$ is $3$ or $7\bmod8$, so $(-a/\ell)=-1$: $-a$ is a nonresidue at every prime of $n$. (derived)

The border identity of the second input, $a\delta=n(az-u^2)-(av-bu)^2$, gives $(av-bu)^2\equiv-a\delta\bmod n$. So $\delta=+1$ is impossible and $\delta=-1$ asks for $\sqrt a$. For $\delta=-1$ the conic $n(az-u^2)-(av-bu)^2=-a$ has $\mathbb Q_\ell$-points at each $\ell\mid n$, but they need not be integral: for any $u\in\mathbb Q_\ell$ and any $W$ with $W^2\equiv a\bmod\ell$, the value $z=(u^2+(W^2+a)/n)/a$ works. Among points with $u$ integral, $z$ is integral only when $W\equiv\sqrt a\bmod\ell^2$, a fraction $1/\ell$. (derived for this parametrization; I did not check the place $2$.) This is where [indefinite compression](../claims/indefinite-compression-quadratic-hasse.md) stops. It prescribes the real place and nothing else, and the local points at the hidden primes are the ones that cannot be named.

### 1.2 What a phased test can carry

For equal marks and a public $z$, the mean in (2) of the first input is

$$\frac1{4|H|}\sum_x z(x)\bigl(1+\chi(x)\bigr)\bigl(1+\chi(sx+t)\bigr),$$

over units, with $\chi$ the Legendre symbol at the selected prime. The first summand is public. The other three are the correlations of $z$ with $\chi(x)$, with $\chi(sx+t)$, and with $\chi(s)\cdot\chi\bigl(x(x+t/s)\bigr)$. An estimate of one phased test to polynomial precision is a polynomial-size correlation of $z$ with one of these three functions. So polynomial-scale information from phased tests is a predictor of the Legendre symbol along a linear, affine or split-or-nonsplit hyperbolic reparametrisation. The repo already records that such a predictor decides residuosity ([[quartic-conic-sign-prediction]], [[local-residue-factoring-frontier]]). This reduces the phased side to a known problem; it is not a lower bound. (derived)

### 1.3 No-go for uniform samplers and polynomial readouts

Proposition. Let $X$ be a variety over $\mathbb Z/N$ ($N=pq$) and let a sampler output $X\in X(\mathbb Z/N)$ with law within total variation $\eta$ of a product $\mu_p\otimes\mu_q$, where $\mu_p$ and $\mu_q$ have density at most $\rho$ against the uniform probability on $X(\mathbb F_p)$ and $X(\mathbb F_q)$. For public polynomials $f_i$ of degree at most $\Delta$ that do not vanish on a component,

$$\Pr\bigl[\gcd(f_i(X),N)\ \text{proper for some } i\bigr]\ \le\ \rho\,\Delta\,\deg X\sum_i\Bigl(\frac1p+\frac1q\Bigr)\cdot c_X+\eta,$$

with $c_X$ an absolute constant ($1$ for affine space, $2$ for a conic). Proof: over a field, Schwartz–Zippel gives $\Pr_p[f\equiv0]\le\rho\Delta/p$ in affine space and Bézout gives at most $2\Delta$ points on a smooth conic of $p+1$ points; for a product law the splitting event is $\Pr_p[f=0]\,(1-\Pr_q[f=0])$. (proved; the conic case is checked G: largest observed fractions $2/(p+1)$ and $4/(p+1)$ at degree $1$ and $2$.)

Every witness sampler in the first input is uniform on its unit locus (proved there by CRT), so $\rho=1$. No polynomial readout of polynomially many sampled conic points factors with probability above $O(\Delta/p)$. The factor-bearing fiber is exactly where no uniform sampler exists. A sampler that factors must concentrate density at least $p/\mathrm{poly}$ on a set that is thin at one prime; the incidence constructions produce such sets only as the torsor points of §1. (The last sentence is inference.) The proposition does not cover adaptive readouts or readouts of the sampler's internal coins, and it does not cover phases (§1.2).

## 2. Five constructions

### A. Parity of quadrics over $\mathbb Z/N$ (Clifford picture)

Let $Q\subset\mathbb P^{m+1}$ be smooth over $\mathbb Z/N$ and $P$ a smooth point. The tangent hyperplane section is a cone over a smooth quadric $Q^{m-2}\subset\mathbb P^{m-1}$, and the maximal isotropic subspaces through $P$ are the cones over those of $Q^{m-2}$. The problem descends $m\mapsto m-2$ until it reaches a conic ($m$ odd) or a pair of points ($m$ even). (derived for the recursion; the cases $m=2,4$ are §1 items 3, 4; $m\ge5$ is inference from the geometry.)

For $m$ odd a maximal subspace through $P$ is found in expected polynomial time, granted a conic solver over $\mathbb Z/N$. For $m$ even the residual pair of points is cut out by a binary quadratic form; it has a $\mathbb Z/N$-point iff its discriminant is a square at both primes, which a Jacobi symbol decides, and finding the point is SQROOT. So maximal subspaces are easy on quadrics of odd dimension and are the torsor on quadrics of even dimension.

The crossover attempt was to put the surface $S$ inside a quadric threefold and use the threefold's lines. The lines through $P$ on $Q^3$ form a conic $C_P$, which is samplable. The two lines of the tangent-plane section of $S$ are $C_P\cap L$ for a line $L$: the binary quadratic again. A connected Fano variety has no hidden choice; the two components in the even case are the hidden choice. (derived)

### B. Kummer chain: two squares are genus $0$, three are genus $1$

Two rooted squares at distance $t$ give the conic $v^2-su^2=tw^2$. Three rooted squares in arithmetic progression, $\beta^2-\alpha^2=\gamma^2-\beta^2=1$, give with $c=\gamma-\beta$ and $d=\beta-\alpha$:

$$\gamma=\frac{c+c^{-1}}2,\qquad \beta=\frac{c^{-1}-c}2=\frac{d^{-1}+d}2,\qquad \alpha=\frac{d^{-1}-d}2,$$

so the condition on $\beta$ is

$$d-c=c\,d\,(c+d).$$

Conversely $(c,d)\mapsto(\alpha,\beta,\gamma)$ is a bijection from the affine solutions other than $(0,0)$ onto the rooted triples. The cubic is smooth for $p\equiv3\bmod4$ (a singular point needs $d=-c$ and $c^2=-1$), it has three points at infinity, and $(0,0)$ is a flex with tangent $d=c$ because $F(c,c)=-2c^3$. Its projective point count is $p+1$ at $p=3,7,11,\dots,127$: trace zero, as for $y^2=x^3-x$ over $p\equiv3\bmod4$. I did not prove the curves are isomorphic. For these $p$ every affine point other than $(0,0)$ has $c,d$ units ($c=\pm1$ forces $d^2=-1$, and $d^2=-1$ forces $c^2=1$). (derived, checked A)

So an affine $\mathbb Z/N$-point of this cubic, other than the flex, is a rooted three-square progression. The only known $\mathbb Z/N$-point is the flex. This is the genus-$1$ regime; I have no point finder and no reduction to factoring. I stopped here on the instruction to conclude.

### C. Automorphic and Hecke side

1. The quaternion transport of the second input is ideal arithmetic when the ideal is public. The recovered class is that of $K\cap q_0^{-1}\mathcal H$, the class of $I$. The sphere supplies a sampler of classes $v\mapsto E_v$, not a new operation. (derived from the input's own computation.)
2. Price of a half. If $\operatorname{ord}(C)$ is odd, every odd multiple $M$ of it gives the half $C^{(M+1)/2}$. If $\operatorname{ord}(C)$ is even no exponent works, since $2e\equiv1$ has no solution modulo an even order. The halves of $C$ are a coset of $G[2]$. (checked F)
3. Correction. I first wrote that the odd part of $h(D)$ gives a half of every square. That is false. At $D=-259$ the group is cyclic of order $4$ (forms $(1,1,65),(5,\pm1,13),(7,7,11)$); the square $(7,7,11)$ has order $2$ and the odd part $M=1$ returns $C$ itself. In the ten discriminants of check F the odd part fails on $1,1,5,1$ of the squares at $n=259,1131,27347,2755$ and works elsewhere. A square has odd order iff its $2$-primary part is trivial, which genus theory does not see. An exact class number buys a half on part of the inputs only; the rest needs the $2$-Sylow structure.
4. Fiber statistic, reproduced: over all pairs $(S,H)$ with $H^2=S^2$, exactly half give an ambiguous $SH^{-1}$ with a label $d$ and $1<\gcd(d,N)<N$. For $k=1$ this is $4/8$; for $k$ prime the ambiguous class of $k$ never splits, giving $40/80$ at $n=4403$. (checked F, agreeing with the input's $1/2$ and $2/4$.)

### D. Transfer to odd torsion is inert

Let $N\equiv2\bmod3$ with $p\equiv1$, $q\equiv2\bmod3$, and let $D$ be a Jacobi-negative mark. Elements $z$ of order $3$ in $A_D^\times(\mathbb Z/N)$ solve $z^2+z+1=0$. They exist iff $D$ is a residue at $p$. The Jacobi symbol of $-3/(4D)$ is $+1$ in both cases, so the public symbol does not reveal existence. When they exist there are eight. Four are scalar mod $p$ and nonscalar mod $q$; writing $z=x+yT$ these have $y\equiv0\bmod p$, so $\gcd(y,N)=p$ outright. The other four have $x=-1/2$, $y$ a unit and $y^2=-3/(4D)$, which is SQROOT of a public square; mixed pairs of these $y$ give proper gcds. (derived, checked C on $11$ moduli with $18$ to $26$ marks each) The same happens for every $\mu_\ell$ in place of $\mu_3$ (inference).

### E. Heights: a small real quadratic field

Take $D$ small with both primes splitting in $\mathbb Q(\sqrt D)$, say $D=2$ and $p,q\equiv\pm1\bmod8$. Then $N$ is a norm from $\mathbb Z[\sqrt2]$. If $\alpha=x+y\sqrt2$ has norm $N$ and $\beta=a+b\sqrt2$ is an algebraic integer of norm $1$, then $\alpha\beta$ is again a solution and

$$x'y-xy'=b\,(Dy^2-x^2)\equiv0\bmod N,$$

so a unit preserves $x/y\bmod N$. The solutions with $y>0$ fall into exactly four orbits under $\langle 3+2\sqrt2\rangle$, represented by those with $\sqrt N\le x+y\sqrt2<\sqrt N(3+2\sqrt2)$. Their roots $x/y\bmod N$ are four distinct elements in two pairs $\{\pm r_g\}$, $\{\pm r_m\}$, and two roots from different pairs give $\gcd(r-r',N)\in\{p,q\}$. The orbit count is because each of the four ideals of norm $N$ is narrowly principal and its generators of norm $N$ form one orbit. (derived, checked B on $16$ moduli up to $105481$: always four balanced solutions, four roots, cross gcd $17,7,23,\dots$)

One solution gives one root of $2\bmod N$ and no factor. The representatives have $x$ between $1.01$ and $1.14$ times $\sqrt N$ in the sample, so enumerating them is exponential. A polynomial-time solver for $x^2-2y^2=N$ would factor $N$ with probability at least $1/2$ per two draws from different pairs. I have no such solver. This is the classical representation setting, with $N$ a norm rather than a discriminant.

## 3. Summary

| Route | Mechanism | Where it closes | Check |
|---|---|---|---|
| A | Clifford/spinor, parity of quadrics | even dimension is the torsor; odd has no hidden choice | D, E |
| B | Kummer chain, $2$ vs $3$ squares | cubic with only a flex known | A |
| C | class group, odd exponents | odd part of $h$ is not enough; 2-Sylow needed | F |
| D | $\mu_3$ in $A_D$ | reduces to $\mu_2$ or an immediate gcd | C |
| E | integral heights, $x^2-2y^2=N$ | four orbits of size about $\sqrt N$ | B |

## 4. Standard hypotheses

None of GRH, the quasi-Riemann hypothesis, or BSD moves any of these walls. Each is an algebraic $\mu_2$-torsor over $\mathbb Z/N$ whose triviality is already public. Analytic hypotheses affect the samplers of regular objects (sphere points, primes in progressions), which are available and fall under §1.3. I found no natural hypothesis that turns a crossover into a polynomial-time factoring algorithm, and I rejected the only candidates that would, since they say that a sampler returns a factor with noticeable probability.

## 5. Probes if this is resumed

1. The cubic $d-c=cd(c+d)$ over $\mathbb Z/N$: is there any known point finder for this specific curve, and is a point finder for it equivalent to factoring? It has trace zero at every tested $p\equiv3\bmod4$; an isomorphism with $y^2=x^3-x$ would place it among curves with a $2$-isogeny chain over $\mathbb Q$.
2. For a square class of even order, is the $2$-Sylow structure of $\operatorname{Cl}(-kN)$ computable from public data? Rédei symbols need quartic residue symbols at the hidden primes; a short literature check would settle whether item C.3 has a public repair.

## 6. Check

[checks/2026-12-06-adelic-quantum-descent.py](../checks/2026-12-06-adelic-quantum-descent.py), CPython 3.14.8, standard library, about $16$ seconds:

`python3 checks/2026-12-06-adelic-quantum-descent.py`

A: the cubic, Hasse bound, the bijection with rooted progressions, $p\le127$. B: four balanced solutions and two root pairs, $N\le105481$. C: order-$3$ elements of $A_D$, existence and the two kinds. D: the line-containment criterion on random directions and the line count, $p\le41$. E: all column triples for $d|x|^2=|y|^2$, $p=5,7,11$: count $2p(p^2-1)$ iff $d$ is a square, and $(\det T/d)^2=d$. F: form composition validated on known class groups, then ten discriminants $-kN$ with the multipliers of the second input: fiber is a coset of $G[2]$, the exponent rule works iff the order is odd, label identities, and the $1/2$ split statistic. G: Bézout for degree $1$ and $2$ readouts on regular conics, $p\le53$. H: equation (4) and the proper-gcd mass (1) of the first input reproduced at $N=77,133,209,253,299$.

The finite checks are not proofs of the general statements.
