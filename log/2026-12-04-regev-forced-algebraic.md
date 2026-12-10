# Forced algebraic relations: four mechanisms and where each one becomes a tautology

I tried to force a Regev-type square relation on the [pooled Euclidean lifts](2026-12-04-pooled-regev-rank-wave.md) without assuming the [rank hypothesis](2026-12-04-regev-compressed-dual.md#pooling-different-generators-before-eliminating-the-integer-factors). Four mechanisms were invented, each with a different mathematical engine: reversal of the base choice, an algebraic ring, descent on rough cofactors, and restricted denominator widths. **None forces a useful relation with an independent root on general input.** Each one dies at an exact, checkable tautology, and I calculate those below. The ring mechanism is the only one that forces, by design and without a smoothness event, a short relation that is not a rational identity, so I pushed it through: it gives one *root class*, and on every input the whole difficulty is exactly the second class. All finite statements come from [one script](../checks/regev_forced_algebraic.py); nothing here is a claim note.

## The test a forced relation must pass

Write cells $c$ with exponent words $e_c(X)\in\mathbb Z[X]^s$, so the residue is $z_c\equiv\prod_i a_i^{P\,e_{c,i}(K)}$. A lift is $L=A/B$ with $zB\equiv A$. A kernel word $w$ of the valuation matrix has tag $v(w)=\sum_c w_c e_c$. The relation is *forced* when some construction guarantees $\prod_c L_c^{w_c}\in\{\pm1\}$ in $\mathbb Q$. It is *useful* only if both hold:

1. **Nonzero information.** After substituting every definition of every constructed cell into the original bases, the exponent word $v(w)(K)$ is not in $R$, the lattice of rational relations among the given representatives of the bases ($R=0$ for distinct prime bases).
2. **Independent root.** In the binary variant the integer root $Y$ of $\prod L_c^{t_c}=Y^2$ and the modular root $X$ are computed by routes that share no identity. If a single integer identity produces both, they agree at every prime up to a global sign and the root is $\pm1$ locally everywhere.

There are five ways to fail, and every mechanism below fails through one of them.

| Type | Statement | Where it appears |
|---|---|---|
| T1 rational | $\prod L^{w}\in\{\pm1\}$ follows from a relation that holds in $\mathbb Q$, and $v(w)(X)\in R\otimes\mathbb Q(X)$; true for every $N$ | reversal, any level |
| T2 definitional | a constructed cell $C$ satisfies its defining congruence; substitution gives exponent $0$ | descent, products of lifts |
| T3 zero tag | $v(w)=0$ | already recorded in the pooled note ("one must keep $J$") |
| T4 global sign | the forced root of unity is $\pm1$ at every prime because one identity determines both roots | ring, one representation |
| T5 size | total height $<N$: the product of lifts is again a lift of the product cell, which was defined to be that product | any "forced small numerator" |

T5 is the general form of the observation in the pooled note that reciprocal lifts expose no axis. If $\prod |A_c|^{w_c^+}\prod B_c^{|w_c^-|}$ and its partner are both below $N$, then the identity is equivalent to the definition of the product cell, so it is T2.

## Mechanism 1: reversal of the base choice

**Reframing.** Choose nonzero rationals $L_1,\dots,L_m$ of small height that satisfy a designed relation, and define the bases as their residues $b_i\equiv L_i\pmod N$. At level 0 the lift is designed, so relations exist without any smoothness event.

**Arithmetic, two ways of inserting the designed lifts.**

*Appended at exponent 1.* With $L=(6/35,\,35/143,\,143/6)$ the designed relation is $L_1L_2L_3=1$. Taking the three designed lifts as columns gives $\operatorname{rank}V=2$, $\operatorname{rank}\binom VJ=3$, gain $1$, and $\prod b_i\equiv1\pmod N$ at $N=10403$ and at $N=110197$. The gain equals $\dim R_L$, the rational relation lattice of the $L_i$.

*Inside the pooled schedule.* The pooled level 0 is $a^{2^n}$, not $a$. Running the unchanged pooled test ([`pooled_regev_rank.analyze`](../checks/pooled_regev_rank.py), $s=d=3$, same $K$) on the three reversal bases gives:

| input | prime bases: columns/rankV (pooled note) | reversal bases: columns/rankV | kernel words whose tag lies in $\operatorname{span}\{(1,1,1)\}$ | after appending the designed exponent-1 cells |
|---|---|---|---|---|
| $N=110197$ | 96/77 | 87/80 | 1 of 7 | nullity $7\to8$, tautological $1\to2$ |
| $N=1590833$ | 110/109 | 117/116 | 1 of 1 | nullity $1\to2$, tautological $1\to2$ |

None of the designed lifts is a convergent of a pooled cell, because the first promotion destroys the rational structure of the base. At the 21-bit input the single kernel word that the pooled test reports is a ghost of the designed base relation: its exponent word has three equal coordinates.

**Why the apparent win is a tautology.** Let $R_L=\{w:\prod L_i^{w_i}\in\{\pm1\}\}$. Every $w\in R_L$ is a kernel vector of the appended columns and its word holds for every modulus coprime to the heights, so condition 1 fails: $v(w)=w\in R$. The same happens at any level: a kernel word whose tag $v(X)$ lies in $R\otimes\mathbb Q(X)$ states $\prod b_i^{v_i(K)}=1$, which follows from the rational relation among the bases and carries no information about $N$. The informative gain is therefore

$$\dim\ker_{\mathbb Q}V-\dim\bigl(\ker_{\mathbb Q}V\cap\{w: v(w)\in R\otimes\mathbb Q(X)\}\bigr),$$

and the pooled rank test must be read modulo this intersection whenever the bases are not independent units. With distinct prime bases $R=0$ and nothing changes.


**Where information could re-enter.** Only through a kernel word whose tag is outside $R\otimes\mathbb Q(X)$: lifts of powers of designed bases that happen to share prime factors. That is a smooth return on a designed base, the [one-seed construction](../claims/one-seed-smooth-return-factorer.md) again, and the table shows it does not happen at the 21-bit input. At $N=110197$ it does happen by small-modulus coincidence: six of the seven kernel words survive the correction, and each evaluates to a verified simultaneous order relation on the three bases at the actual $K$. All six have the global root ($\prod b_i^{Pv_i(K)}=1\bmod N$), so the corrected gain is nonzero and still gives no mixed root there. Reversal adds no forcing in either case.

## Mechanism 2: an algebraic ring (selected)

**Reframing.** Work in the quadratic order $\mathcal O=\mathbb Z[s]$, $s^2=-D$. A known primitive solution of $N\mid x^2+Dy^2$ is a factorization of a multiple of $N$ in $\mathcal O$. It forces a short relation on the bases $(x,y,-D)$ with word $(2,-2,-1)$:
$$r:=xy^{-1}\bmod N,\qquad r^2\equiv-D,\qquad x^2\equiv(-D)\,y^2\pmod N.$$
This word is not rational: $x^2/(-Dy^2)\ne\pm1$ in $\mathbb Q$. It is the only one of the four mechanisms that produces a non-rational short relation with no smoothness event.

**Why it still fails: T4.** The relation says the unit $u=r^2(-D)^{-1}$ equals $1$ modulo $N$ *at every prime*. A split needs a mixed root, i.e. a second root class. Everything algebraic that starts from the first representation stays inside its class:

*Powers.* For $m\ge1$ write $(x+ys)^m=X_m+Y_ms$. Since $X_m-rY_m$ is a polynomial in $x$ vanishing at $x=ry$, $X_m\equiv rY_m\pmod N$. Whenever $Y_m$ is a unit the composed root is $r$ again. The squaring composition $(x^2-Dy^2,\,2xy)$ is the case checked in the script.

*Composition with a second representation.* Let $u^2+Dv^2\equiv0$, root $s=uv^{-1}$. Using $D\equiv-r^2$,
$$(x+ys)(u+vs):\quad c_0=xu-Dyv\equiv yv\,r(s+r),\qquad c_1=xv+yu\equiv yv\,(s+r),$$
and for $(x+ys)(u-vs)$ both coordinates are $\equiv yv\,(\cdot)(s-r)$. So the composite is imprimitive at exactly the primes where $r\equiv\mp s$, and its coordinate gcds return $\gcd(r\pm s,N)$ and nothing else. Composition never yields a third class.

*Lattice descent.* For $D=1,2$ the order is norm-Euclidean. The Euclidean gcd of $N$ and $r+s$ generates the ideal $(N,r+s)$, whose index is $N$ (the quotient is $\mathbb Z/N$ through $s\mapsto-r$). It has norm $N$, so it is another representation of $N$ *in the class of $r$*. Gauss reduction of the ideal lattice cannot leave the class either: the lattice $\{a\equiv rb\pmod N\}$ is the class.

**Arithmetic.**

| $D$ | $N$ | first class $(x,y)$, $r$ | second class $(u,v)$, $s$ | $\gcd(N,r-s)$ | composite coordinate gcds | Euclidean gcd norm |
|---|---|---|---|---|---|---|
| 1 | $53357=229\cdot233$ | $(211,94)$, 27816 | $(179,146)$, 42029 | 233 | $(229,229)$ | $53357=N$ |
| 2 | $47897=211\cdot227$ | $(123,128)$, 28814 | $(87,142)$, 10457 | 211 | $(227,227)$ | $47897=N$ |
| 1 | $65536^2+1=F_5$ | $(65536,1)$, $r=m$ | $(62264,20449)$, s | $\gcd(N,r+s)=641$ | — | $N$ |

The last row is the infinite class $N=m^2+1$: the relation $m^2\equiv-1$ is forced and short for every $m$, and for $F_5$ every algebraic step stays in the class of $m$. The second representation, found here by brute force, splits $F_5$ into $641$ and $6700417$.

**Pushed-through statement.** On the class of inputs carrying a computable primitive representation $N\mid x^2+Dy^2$:

* A short certified Regev-type relation exists and costs one inversion (the word $(2,-2,-1)$).
* The forced relation alone never splits $N$: its root is $1$ at every prime. A second root class does: if $s^2\equiv-D$ and $s\not\equiv\pm r\pmod N$, then at each prime exactly one of $r\equiv s$, $r\equiv-s$ holds, the two primes differ, and one of $\gcd(r-s,N)$, $\gcd(r+s,N)$ is a proper factor. In the table the split gcds are $233$, $211$, $641$.
* Powers, compositions with the same representation, and Euclidean or lattice descent in a norm-Euclidean order produce roots in $\{r\}$-class only. So the independent root is not a technicality that a better algebraic identity removes; it is the entire residual problem.

**Scope.** This is a complete answer for the ring mechanism and a negative one. On $N=m^2+1$ the residual problem is a second sum-of-two-squares representation of a Fermat-type number.

## Mechanism 3: descent on rough cofactors

**Reframing.** Lift $z\equiv A/B$ and split by trial division only: $A=s\cdot r_a$, $B=s'\cdot r_b$ with $s,s'$ $Y$-smooth and $r_a,r_b$ rough. Define the cell
$$C:=z\,r_b\,r_a^{-1}\equiv s/s'\pmod N,$$
whose lift is smooth by construction. This is the natural descent: a forced smooth cell from any lift with two rough cofactors.

**Why the apparent win is a tautology: T2.** In block columns $(L,C,r_a,r_b)$ the valuations are $L=(s,-s',1,-1)$, $C=(s,-s',0,0)$, $r_a=(0,0,1,0)$, $r_b=(0,0,0,1)$. The kernel always contains the line $(1,-1,-1,1)$, which is the definition of $C$; in the instance below it is exactly this line. Substituting $C=z\,r_b/r_a$ and $z=a^P$, the exponent of $a$ in $z\,r_b\,C^{-1}r_a^{-1}$ is $P-P=0$.

**Arithmetic.** $N=1590833=1543\cdot1031$, $a=42883069$, $z=a^{2^{21}}$: lift $|A|=1192=8\cdot149$, $B=371=7\cdot53$; forced cell $C\equiv8/7$; block rank of $[L,C,r_a,r_b]$ is $3$, nullity $1$. At $N=77,10403,110197$ with $Y=50$ no convergent of the tested residue has two rough cofactors above $50$.

**Where information could re-enter.** A second relation in which $r_a$ or $r_b$ occurs: a collision of rough cofactors between different cells. For random cofactors of size $\rho$ and $m$ cells the expected number of collisions is about $m^2/\rho$, the birthday bound of the large-prime variant of index calculus. Nothing forces a collision.

## Mechanism 4: restricted denominator widths

**Reframing.** Keep only lifts with $1\le B\le W$, so the denominator is automatically $W$-smooth and only the numerator $|A|\le N/(2B)$ has to be smooth. The near-square windows are $W=1$.

**Counting obstruction (proved).** Let $C(W,Y)$ be the unit classes with a lift $B\le W$, $\gcd(B,N)=1$, and $Y$-smooth numerator. Each class comes from a pair $(A,B)$ with $|A|\le N$, so
$$|C(W,Y)|\le 2W\,\Psi(N,Y),\qquad \frac{|C(W,Y)|}{\varphi(N)}\le \frac{2W\Psi(N,Y)}{\varphi(N)}.$$
For $Y\le(\log N)^{A'}$ and $W=(\log N)^C$, Rankin's bound as computed in the [general-constructions note](2026-12-04-general-smooth-return-constructions.md) gives $\Psi(N,Y)\le N^{1-1/(2A')+o(1)}$, hence a fraction at most $(\log N)^{C+o(1)}N^{-1/(2A')+o(1)}\to0$. No polynomial-size deterministic schedule can be guaranteed to land in $C(W,Y)$. This kills width restriction at polynomial parameters; it does not merely decline to assume a hypothesis.

**Census.** All unit classes, exact counts.

| $N$ | $Y$ | $W$ | width-restricted classes | bound $2W\Psi(N,Y)$ | unrestricted two-sided smooth lifts |
|---|---|---|---|---|---|
| 10403 | 7 | 1 | 684/10200 = 0.0671 | 688 (0.07 N) | 3253/10200 = 0.3189 |
| 10403 | 7 | 4 | 1056/10200 = 0.1035 | 2752 (0.26 N) | same |
| 10403 | 13 | 4 | 2338/10200 = 0.2292 | 5968 (0.57 N) | 6507/10200 = 0.6379 |
| 110197 | 13 | 1 | 3828/109516 = 0.0350 | 3834 (0.03 N) | 32037/109516 = 0.2925 |
| 110197 | 13 | 6 | 7162/109516 = 0.0654 | 23004 (0.21 N) | same |

At $W=1$ the bound is sharp to within six classes, and widening by a factor $4$ to $6$ recovers much less than a factor $4$ to $6$. Restricted widths cover strictly less than unrestricted convergents at the same smoothness cutoff; they concentrate the difficulty into one private rough denominator per column (T5 in the other direction: a small numerator forces a large denominator that no other column shares).

## What is established, what is speculation, and what is prior

**Proved here (main-agent derivations, not audited).** The five failure types T1–T5 and their use in the four mechanisms; the corrected gain formula modulo $R$; the three algebraic statements about powers, compositions and the Euclidean gcd in a norm-Euclidean order; the kernel of the rough-cofactor descent; the width counting bound. The finite tables are checks of these statements on the listed inputs, not evidence for any asymptotic claim.

**Not established.** That the second root class can be forced on any class beyond inputs that already carry two representations; that cofactor collisions or width restriction ever beat the stated bounds. I found no mechanism among these four that produces a mixed root from public data on general input.

**Prior.** Rational linear algebra on multiplicative relations is [Stange](../papers/stange-multiplicative-relations.md); gcd refinement into coprime blocks is [Bernstein](../papers/regev.md). The zero-tag tautology T3 and the reciprocal-lift case of T5 are in the [pooled note](2026-12-04-regev-compressed-dual.md). The Rankin computation is quoted from the workspace. The large-prime variant of index calculus and the classical theory of representations by binary quadratic forms (a second representation splits by a gcd; the Gaussian Euclidean algorithm turns a square root of $-1$ modulo a *prime* into a representation) are not from this workspace: I did not verify a primary source for either here, so treat both attributions as unverified. [INFERENCE] The Fermat-number illustration is folklore. The [near-square private-prime obstruction](../claims/fixed-square-probes-private-primes.md) is the $W=1$ case in a different form: there the private prime sits in the numerator, here in the denominator.

**Reproduction.** `python3 checks/regev_forced_algebraic.py`, CPython 3.14.8, standard library; section 5 also imports SymPy 1.14.0 through `checks/pooled_regev_rank.py`. About five seconds. Complete stdout:

```text
CPython 3.14.8
== 1. reversal of base choice ==
N=10403 rankV=2 rank[V;J]=3 gain=1 prod bases^w mod N=1 (1 for every N: tautology)
N=110197 rankV=2 rank[V;J]=3 gain=1 prod bases^w mod N=1 (1 for every N: tautology)
integer relation lattice R = {(w): prod L_i^w_i = +-1} has dim 1; the gain equals dim R.
== 2. algebraic ring ==
D=1 N=53357 (x,y)=(211,94) r=27816; second k=1 (u,v)=(179,146) s=42029; sqrt-composition root==r: True; gcd(N,r-s)=233; composite coords gcds=(229,229); Euclidean gcd norm=53357 (factors [229, 233])
D=2 N=47897 (x,y)=(123,128) r=28814; second k=1 (u,v)=(87,142) s=10457; sqrt-composition root==r: True; gcd(N,r-s)=211; composite coords gcds=(227,227); Euclidean gcd norm=47897 (factors [211, 227])
N=m^2+1 with m=65536: forced root r=m, r^2+1=0 mod N holds: True; other class (u,v)=(62264,20449); gcd(N,r-s)=6700417, gcd(N,r+s)=641; Euclidean gcd(N, r+i) norm=4294967297 (= N: same class)
== 3. descent on rough cofactors ==
N=110197 a=12068831: no lift with two coprime rough cofactors at Y=50
N=10403 a=2: no lift with two coprime rough cofactors at Y=50
N=77 a=2: no lift with two coprime rough cofactors at Y=50
N=1590833 a=42883069 lift |A|=1192 B=371 smooth s=8 s'=7 rough ra=149 rb=53; block rank of [L,C,ra,rb]=3, nullity 1; kernel word (1,-1,-1,1) is the definition C=z*rb/ra; exponent of a after substitution: 0
== 4. restricted denominator widths ==
N=10403 Y=7 W=1: width-restricted classes 684/10200 = 0.0671; bound 2W*Psi(N,Y)=688 (0.07 N); unrestricted two-sided smooth lifts 3253/10200 = 0.3189
N=10403 Y=7 W=4: width-restricted classes 1056/10200 = 0.1035; bound 2W*Psi(N,Y)=2752 (0.26 N); unrestricted two-sided smooth lifts 3253/10200 = 0.3189
N=10403 Y=13 W=4: width-restricted classes 2338/10200 = 0.2292; bound 2W*Psi(N,Y)=5968 (0.57 N); unrestricted two-sided smooth lifts 6507/10200 = 0.6379
N=110197 Y=13 W=1: width-restricted classes 3828/109516 = 0.0350; bound 2W*Psi(N,Y)=3834 (0.03 N); unrestricted two-sided smooth lifts 32037/109516 = 0.2925
N=110197 Y=13 W=6: width-restricted classes 7162/109516 = 0.0654; bound 2W*Psi(N,Y)=23004 (0.21 N); unrestricted two-sided smooth lifts 32037/109516 = 0.2925
== 5. reversal bases inside the pooled rank test ==
SymPy 1.14.0
reversal-b8 N=110197 n=17 k=27918 distinct=9/9 O=0:- raw=9/9/0/0/-/- CF=87/80/27/3/-/012
  designed lifts among pooled level-0 convergents: 0 (level 0 is a^(2^n), not a); pooled CF columns/rankV=87/80; prime-base reference columns/rankV/core/rankC=96/77/43/3; tautological (T1) words: 1 of 7; with the three designed exponent-1 cells appended: nullity 7 -> 8, T1 words 1 -> 2; word (1,1,1) is 1 mod N for every N
reversal-b10 N=1590833 n=21 k=35193 distinct=9/9 O=0:- raw=9/9/0/0/-/- CF=117/116/13/1/-/-
  designed lifts among pooled level-0 convergents: 0 (level 0 is a^(2^n), not a); pooled CF columns/rankV=117/116; prime-base reference columns/rankV/core/rankC=110/109/22/1; tautological (T1) words: 1 of 1; with the three designed exponent-1 cells appended: nullity 1 -> 2, T1 words 1 -> 2; word (1,1,1) is 1 mod N for every N
== 6. evaluation of the reversal kernel words at N=110197 ==
words N=110197 n=17 k=27918 distinct=9/9 O=0:- raw=9/9/0/0/-/- CF=87/80/27/3/-/012
  word 0: surviving; prod b_i^(P v_i(K)) == 1 mod N: True; gcd(g-1,N)=110197; max|coefficient|=57
  word 1: surviving; prod b_i^(P v_i(K)) == 1 mod N: True; gcd(g-1,N)=110197; max|coefficient|=109
  word 2: surviving; prod b_i^(P v_i(K)) == 1 mod N: True; gcd(g-1,N)=110197; max|coefficient|=301
  word 3: surviving; prod b_i^(P v_i(K)) == 1 mod N: True; gcd(g-1,N)=110197; max|coefficient|=4
  word 4: surviving; prod b_i^(P v_i(K)) == 1 mod N: True; gcd(g-1,N)=110197; max|coefficient|=18
  word 5: ghost (T1); prod b_i^(P v_i(K)) == 1 mod N: True; gcd(g-1,N)=110197; max|coefficient|=1
  word 6: surviving; prod b_i^(P v_i(K)) == 1 mod N: True; gcd(g-1,N)=110197; max|coefficient|=170
```

## Highest-information next probes

1. **Second class from a different engine.** On $N=m^2+1$ the first root class is free. Any mechanism producing a *different* square root of $-1$ there splits a Fermat-type number. A cheap test: does any near-square or continued-fraction window on $m^2+1$ produce a representation outside the class of $m$ for a family of $m$? A negative answer on a small family rules out the whole "two engines" idea for the ring mechanism.
2. **The six surviving words at $N=110197$ (done; finite observation).** With reversal bases that input has seven kernel words; one is the ghost. Each of the other six evaluates to $1$ modulo $N$ at the actual $K=2^{27918}$, with largest coefficient $4$ to $301$. They are verified simultaneous order relations on three composite bases, and every one has the global root: $\gcd(g-1,N)=N$. So the corrected gain is nonzero there and still produces no mixed root. The same prime-base input gave a split in the pooled note, so this says nothing about reversal in general; it says a nonzero corrected gain is necessary and not sufficient.
