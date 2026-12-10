# What a smaller-instance oracle buys in the oriented-norm descent

Scope: [crt-oriented-norm-square-classes](../claims/crt-oriented-norm-square-classes.md), [congruence supply](2026-12-05-congruence-supply.md), and Main's twisted rows $X^2+kNY^2=LA$, $(X/v)^2\equiv tA\pmod N$, $t=L/v^2$. Question: can an algorithm for strictly smaller auxiliaries be turned into factoring $N$ through a contracting recurrence?

**Correction after branch review.** No contracting recurrence was constructed. **A general impossibility claim is not established.** The numbered conclusions and their original arguments are retained below as scratch; use the qualifications here rather than treating them as theorems.

- Lemma 1 is false for its quantified choice of $s$: $c=5,h=3,s=8$ gives $N=769,X=33,M=64$; $(-31,1)$ is shorter. Its *existential* parent observation is repairable: take $s$ a power of two with $M=s^2\ge100c$; the first eligible odd $X$ lies below $\sqrt{2cM}+2c<M/2$. Then $v=0,|v|=1,|v|\ge2$ are separated by the displayed elementary norm comparisons. Constructing some parent for a chosen child says nothing about factoring a fixed parent from its children.
- Lemma 2(i) holds in a lattice that **keeps** the known congruence. It does not require an algorithm to use such a lattice. The norm argument in (ii) needs $t$ nonsquare as an ordinary integer. The same-genus calculation of §5 fixes a pair of Legendre symbols, not an entire ideal class across orientations or a computational lower bound.
- The assertion in §3 that all dependencies are pair collisions is false in a square-class group (e.g. the classes of $2,3,6$). The rank of 16 particular rows and the independent-uniform collision model are not lower bounds for other rows.
- Proposition 4's raw equation does not imply $NY^2<MA$, nor does a congruence with a root depending on $N$ give two *fixed* residue classes while $N$ varies. Unreduced Pell multiples contradict its stated raw-equation bound. For the actual modulus schedule **and its positive short-vector bound**, the replacement [[oriented-short-child-height-count]] proves at most $Z^{1-\delta+o(1)}$ exceptional inputs, for every fixed $0<\delta<1/2$. This does not exclude a recursion using ordinary half-length children.

**Original branch conclusion (withdrawn as stated):** “no contracting recurrence exists in this family, and the reason is structural, not a matter of supply.”

1. The child instance is *generic* (Lemma 1). Every pair $(c,h)$ with $h^2\equiv N\pmod c$ is produced by a public parent, and $h$ is a public function of $(N,X,M)$. A recursive call on it is a generic factoring call at bit length $\tfrac n2+O(1)$: **smaller-number factorization, not a recursive return.**
2. Descent at a child *preserves its orientation* (Lemma 2). Every row of every lattice that keeps $c$ in its modulus satisfies $X\equiv hY\pmod c$, so it re-reads the same root of $t=N\bmod c$. The only escape is a prime $q\mid c$ dividing $Y$, impossible for $q>\gamma\sqrt t$ and of probability $\approx1/q$ otherwise.
3. A factorization oracle for all children leaves the matrix at **full column rank** (Section 3a: $T$ rows, rank $T$). Dependencies are class collisions; their rate is $\Theta((\log X)/X)$ per pair with $X=\gamma\sqrt N$, so $\Theta(N^{1/4}/\sqrt{\log N})$ rows are needed, while the construction's supply of distinct certified rows from primes $\le n/32$ is $N^{0.023+o(1)}$.
4. Children of bit length $\le(\tfrac12-\delta)n$ exist only on a **density-zero near-square family** (Proposition 4: at most $Z^{1-2\delta+1/32+o(1)}$ integers $N\le Z$). So the step $T(n)\to T((\tfrac12-\delta)n)$ is unavailable on almost every input.
5. Twisted rows (Main's): the two independent orientations give two children in the *same genus*, equal to the genus of the public modulus $L$; the mask $v$ is a public unit and $t=L/v^2$ only transports the class of $t$. **No orientation or ideal label is produced**, and there is no extraction beyond a class collision (Section 5).

Status: Lemmas 1, 2, 5 and Proposition 4 are derivations written here and checked only by the finite script; not audited. Collision-rate and return-probability models are heuristics compared with counts. Nothing here is a claim file.

## Two notions

* **Small-number descent (SD):** a step that outputs explicit integers $c_i<N$, bit length $\le(1-\delta)n$, such that factoring the $c_i$ suffices to factor $N$.
* **Recursive return (RR):** a uniform procedure with $T(n)=\operatorname{poly}(n)+\sum_i T(n_i)$, $n_i\le(1-\delta)n$, constant branching, the children being *derived* instances whose solution feeds back.

SD holds trivially here (Lemma 1) and is worthless (item 3). RR fails through items 2, 4, 5.

## 1. The child instance is generic

**Lemma 1.** Let $c>1$ be odd, $h$ a unit mod $c$, $s$ even with $\gcd(s,c)=1$ and $M=s^2\ge10c$. Let $X$ be the least integer with $X\equiv h\pmod c$, $X$ odd, $\gcd(X,s)=1$, $X^2\ge2cM$. Put $N=X^2-cM$. Then $N$ is odd, $N\equiv X^2\pmod M$, $N\equiv h^2\pmod c$, and $(X,1)$ is the shortest vector of $\{u\equiv Xv\pmod M\}$ for $u^2+Nv^2$, with $X^2+N\le\gamma M\sqrt N$.

*Proof.* Vectors with $v=0$ have length $\ge M>2X$. For $v=\pm1$ the elements are $\pm X+jM$, all longer than $X$. For $|v|\ge2$ the length is $\ge4N\ge X^2+N$ because $N\ge cM$ and $X^2=N+cM\le2N$. The last inequality is the script's assertion on all 1,592 instances. $\square$

So the row returned from $N$ with modulus $M$ has child $R=c$ and the determinant identity delivers a root of $N\bmod c$. Conversely every child of every row is $(X^2-NY^2)/M$ with root computable from public data. Nothing distinguishes reachable children from arbitrary odd integers: the recursive call is generic factoring at half length.

```
exhaustive: children (c,h) tested=1192, parent row returned child c with a root of N mod c: 1192
sampled: c=100160063 bits(c)=27 bits(N)=65 agree=200/200; child and root are functions of (N,X,M): c=(X^2-N)/M, h=X mod c
sampled: c=1000036000099 bits(c)=40 bits(N)=88 agree=200/200; child and root are functions of (N,X,M): c=(X^2-N)/M, h=X mod c
```

## 2. Descent at a child preserves the orientation

Write a child state as $(c,t,h)$: $t=N\bmod c$, $h^2\equiv t\pmod c$. A descent step at $c$ must keep $c$ in its modulus, because the only root of $t$ mod $c$ we hold is $h$ globally. So every lattice is $\{X\equiv rY\pmod{cs^2}\}$ with $r\equiv h\pmod c$.

**Lemma 2.** For every vector of such a lattice: (i) $X\equiv hY\pmod c$, so if $\gcd(Y,c)=1$ the row re-reads the root $X/Y\equiv h$; (ii) if $q\mid\gcd(Y,c)$ is prime then $(X,Y)=q(X',Y')$ with $(X',Y')$ in the lattice of modulus $M'/q$, hence $X^2+tY^2\ge qM'$, which the reduced vector ($\le\gamma M'\sqrt t$) forbids when $q>\gamma\sqrt t$.

*Proof.* (i) is the congruence. (ii) $X\equiv hY\pmod q$ and $q\mid Y$ give $q\mid X$; then $q(X',Y')\in L\iff X'\equiv rY'\pmod{M'/q}$, and $X'^2-tY'^2=(M'/q)A'$ with $A'\ne0$ since $t$ is nonsquare. $\square$

A return to $c$ therefore needs a prime $q\mid c$ with $q\le\gamma\sqrt t$ dividing $Y$, and then $\gcd(Y,c)$ already splits $c$. Splitting $c$ gives the parent one relation $x^2\equiv McF$ over a base enlarged by the primes of $c$: one new rank and new private letters, the situation of the supply theorem.

```
c=10403 bits=14 rows=1728 (30 children h, 2^6 orientations each; 2 square targets skipped): root recovered mod c equals h in 1727/1727; root of t mod |A| certified in 1727/1727; shared prime gcd(Y,c)>1: 1 (model rows*sum 1/q over q|c, q<=gamma sqrt t: 6.3); |A|/sqrt(t) min/median/max=0.010/0.252/1.108
c=53357 bits=16 rows=1920 (30 children h, 2^6 orientations each; 0 square targets skipped): root recovered mod c equals h in 1920/1920; root of t mod |A| certified in 1920/1920; shared prime gcd(Y,c)>1: 0 (model rows*sum 1/q over q|c, q<=gamma sqrt t: 3.1); |A|/sqrt(t) min/median/max=0.004/0.270/1.112
c=100160063 bits=27 rows=1920 (30 children h, 2^6 orientations each; 0 square targets skipped): root recovered mod c equals h in 1920/1920; root of t mod |A| certified in 1920/1920; shared prime gcd(Y,c)>1: 0 (model rows*sum 1/q over q|c, q<=gamma sqrt t: 0.0); |A|/sqrt(t) min/median/max=0.000/0.275/1.120
```

The $1/q$ model over-predicts ($1$ seen against $6.3$): orientations sharing a target $t$ are strongly correlated, so the effective sample is about thirty, not $1728$. The mechanism, not the constant, is the point: no row of a child-level descent carries a second orientation at a prime of $c$.

A second route fails for a trivial reason: the construction at modulus $c$ with target $t$ (a square modulus $s'^2\le3c/16$ not containing $c$) is the original algorithm at bit length $\tfrac n2$ and never uses $h$. It is a generic call on $c$.

## 3. A factorization oracle for the children

With every child factored, the only dependencies are equal signed square classes; they split $N$ (the claim's collision argument). Their rate for children uniform in $\pm[1,X]$ is size-biased: $\Pr(\text{class }d)=\lfloor\sqrt{X/d}\rfloor/(2X)$, so a pair collides with probability $\frac1{4X}\sum_{d\le X,\ d\ \text{squarefree}}1/d\asymp\frac{\log X}{4X}$. That needs $\Theta(\sqrt{X/\log X})=\Theta(N^{1/4}/\sqrt{\log N})$ rows. Children are automatically quadratic residues mod $N$ ($u^2\equiv R$), so the accessible classes form a hidden subset of index at most four: a constant factor only.

Supply against demand. With $y=n/32$ there are $k\asymp n/(64\log n)$ split primes and $2^{k-1}$ orientations; allowing every square modulus of exponent bound $0.44n/\log_2\ell$ and $M\le3N/16$ gives at most $(0.3n)^k=N^{1/44+o(1)}$ distinct rows. [The exponent: $k\log_2(0.3n)\approx n/44$.] Demand is $N^{1/4}$.

Section 3a runs the claim's regime (modulus just above $2\sqrt N$) at $n=128$ with every child factored. Section 3b is a contrast outside the certificate range ($M\gg N$ at $n=40$): there $|Y|$ is large, the children follow $|A|\approx\gamma\sqrt N\,u^2$ with $u$ uniform (first decile $0.281$ against $0.10$), and genuine class collisions are thirteen times the uniform model. That is a polylogarithmic gain in the rate, still $N^{1/4+o(1)}$ rows. The thirteen collisions with parallel primitive directions all keep the global root, as the certificate argument predicts; $611$ non-parallel collisions also keep it there, because $|X|\gg N$ removes the integer-equality bound.

```
3a claim regime (modulus just above 2 sqrt N): N=128 bits, split primes<=31: k=5, all orientations T=16, M/(2 sqrt N)=20.82 (<= l_1^2=121); children fully factored: distinct signed classes=16, class collisions=0, signed-class rank=16 of 16; largest child=63 bits
   row pairs sharing one prime > B, observed / model C(T,2)*2/(B log B): B=100: 1/0.5; B=1000: 0/0.0; B=10000: 0/0.0
3b contrast, oversized modulus: N=40 bits, k=14, T=8192, log2(M/sqrt N)=129.3; deciles of |A|/(gamma sqrt N)=[0.281, 0.175, 0.138, 0.109, 0.095, 0.076, 0.057, 0.045, 0.02, 0.003]; class collisions=1166 (uniform-child model 89), by kind {'parallel/global': 13, 'parallel/split': 0, 'other/global': 611, 'other/split': 542}; imprimitive rows (X,Y)=g(X',Y'), g>1: 2965; distinct classes=7026 of 8192
```

## 4. Contracting children are a near-square event

**Proposition 4.** Fix $\delta>0$ and $y=n/32$. The number of $N\in(Z/2,Z]$ admitting a row $X^2-NY^2=MA$ with $Y\ne0$, $2\sqrt N<M\le3N/16$, $M$ $y$-smooth, and $0<|A|\le Z^{1/2-\delta}$ is at most $Z^{1-2\delta+1/32+o(1)}$.

*Sketch.* Here $NY^2<MA\le0.19N^{3/2-\delta}$, so $|Y|\le0.43Z^{1/4-\delta/2}$. For fixed $(M,A,Y)$ the integer $X$ ranges over an interval of length at most $(\sqrt Z/2)|Y|$ (from $X^2\in[MA+NY^2,2MA+2NY^2]$ with $N\in(Z/2,Z]$), and must lie in one of two classes mod $M\ge2\sqrt N$: at most $2+0.71|Y|$ choices. Summing over $|Y|$ gives $O(Z^{1/2-\delta})$, over $A$ another $Z^{1/2-\delta}$, over $M$ the count $\Psi(Z,y)=Z^{1/32+o(1)}$. Integrality of $N=(X^2-MA)/Y^2$ and the quadratic-residue condition on $M$ were ignored. For general $y=(\log Z)^C$ the bound is $Z^{1-2\delta+o(1)}$. $\square$

So for fixed $\delta>1/64$ almost no input has a child shorter than $(\tfrac12-\delta)n$ bits: a step $T(n)\to T((\tfrac12-\delta)n)$ has nothing to recurse on. The size of the child is pinned by the discriminant through the Minkowski constant of the positive majorant, not by anything public a recursion could shrink: with $M=c\sqrt N$, $2<c\le2\ell_1^2$, one has $|Y|\le\sqrt{\gamma c}$ and $R=(X^2-N)/M$ running essentially uniformly over $[1,(\gamma/2-1/c)\sqrt N]$; for the positive form of Section 5 the child is a reduced form of discriminant $-4kN$.

The census makes the mechanism visible. A short child needs $X^2-NY^2$ small against $NY^2$, so $X/Y$ is a near-convergent of $\sqrt N$ and the residual must carry a square divisor $\ge2\sqrt N/\gamma$ built from public primes: a Fermat–Lehman event. With $Y=1$, $J$ probes $X=\lceil\sqrt N\rceil+j$ and moduli $3^{2a}$:

```
Y=1 probes X=ceil(sqrt N)+j, j<=J=60; modulus must be an even power of 3 with 2 sqrt N/gamma < M <= 3N/16 and child A=(X^2-N)/M <= gamma sqrt N - 2N/M; 30000 odd nonsquare N per window
Z=1000000: fraction of N with such a row, observed / model 1-exp(-E): delta=0.0: 0.00890/0.01011; delta=0.2: 0.00890/0.01011; largest child seen=17 (2J*sqrt(Z)/(2 sqrt(Z)/gamma)=139)
Z=10000000: fraction of N with such a row, observed / model 1-exp(-E): delta=0.0: 0.00863/0.01011; delta=0.2: 0.00863/0.01011; largest child seen=56 (2J*sqrt(Z)/(2 sqrt(Z)/gamma)=139)
Z=100000000: fraction of N with such a row, observed / model 1-exp(-E): delta=0.0: 0.00107/0.00113; delta=0.2: 0.00107/0.00113; largest child seen=19 (2J*sqrt(Z)/(2 sqrt(Z)/gamma)=139)
```

Observed fractions match $1-e^{-E}$ with $E=\sum_a\mathrm{window}_a/3^{2a}$: two root classes mod $3^{2a}$, halved for $(N/3)=1$. Every admissible row had a child of at most $56$: once a near-square residual carries a square factor above $2\sqrt N/\gamma$, the child $A\le2J\gamma$ is tiny automatically. The density falls like $J/\sqrt Z$ (with a jump whenever $\sqrt Z$ outgrows a power of $9$), and the $\delta=0.2$ column equals the $\delta=0$ column.

## 5. Twisted rows: the label of the child is the label of the modulus

Take $L=P_1P_2$ with roots $\pm r_i$ of $-kN$ mod $P_i$, $2\sqrt{kN}<L\le3N/16$, and a public unit $v$; set $t=L/v^2$. The four orientation pairs give two rows up to global sign, with children $A_\pm$.

**Lemma 5.** (a) $(X/v)^2\equiv tA\pmod N$: every child class is $t^{-1}$ times a *known* square class. (b) The identity $X^2+kNY^2=LA$ is form composition: the class of $[A,2h'',\cdot]$ in $\mathrm{Cl}(-4kN)$ is the inverse of the class of $[L,2r,\cdot]$. Hence $(A/p)(L/p)=(A/q)(L/q)=+1$ whenever coprime: the child's genus is the public modulus's genus, independent of orientation. (c) Two twisted children of one modulus collide iff $A_+A_-=w^2$ is a rational square, and then $(X_+X_-)^2\equiv(Lw)^2\pmod N$, so $\gcd(X_+X_-\mp Lw,\,N)$ splits or is global exactly as for untwisted rows.

*Consequences.* The twist transports a hidden class $t$ but contributes no independent root: a dependency mixing two unknown-root twists needs a root of $t_1t_2$. Coupling orientation labels at $(P_1,P_2)$ only chooses between $A_+$ and $A_-$, both in the same genus. When $P_1\not\equiv P_2\pmod4$ (so $(L/N)=-1$) the children are public reduced forms in the nonprincipal genus; extracting the ambiguous class from one is a discrete logarithm in $\mathrm{Cl}(-4kN)$, for which no smaller-instance shortcut is known. Reciprocity enters only as hidden bits $(d/p),(d/q)$: a class $d$ can occur on a row only if the conic $X^2-NY^2=dMv^2$ is solvable, which forces $(d/p)=(d/q)=1$ (visible trivially from $u^2\equiv R$). [The conic reading is an inference.]

The dichotomy for the sampler: certificates need $L\le3N/16$. In that range both candidate primes are near $\sqrt N$, and a uniform partner residue lands on a prime in a window of that size with probability $\approx(\log N)^{-1}N^{-1/2}$; in the range where prime labels cost $\approx1/n$ per draw ($P_i$ of $n$ bits) one has $L\approx N^2$ and the integer-equality certificate is gone, leaving a heuristic one-half split per collision among $\asymp N^{1/4}$ required rows. [Inference from the two ranges; the sampler itself was not run.]

```
N=14075352413 L=5953*5927=35283431 Jacobi(t,N)=-1: children A for the four orientation pairs=[75663, 107863, 107863, 75663]; distinct=2, prime=0/4; (A/p)(L/p)=(A/q)(L/q)=+1 in 4/4 coprime children; hidden (t/p),(t/q)=(-1,1)
N=4957989073 L=5987*5981=35808247 Jacobi(t,N)=-1: children A for the four orientation pairs=[61102, 63919, 63919, 61102]; distinct=2, prime=0/4; (A/p)(L/p)=(A/q)(L/q)=+1 in 4/4 coprime children; hidden (t/p),(t/q)=(1,-1)
N=63314879669 L=5987*5939=35556793 Jacobi(t,N)=1: children A for the four orientation pairs=[71577, 7326, 7326, 71577]; distinct=2, prime=0/4; (A/p)(L/p)=(A/q)(L/q)=+1 in 4/4 coprime children; hidden (t/p),(t/q)=(-1,-1)
```

Each modulus gives two children (the global sign identifies the pairs), none prime in twelve draws at this scale, and the genus identity held in every coprime child. Here $L$ is chosen from public split primes and $t$ is then defined from a public unit, so the rows exhibit the arithmetic; they are not a run of the prime-label sampler.

## Designs considered, with their killer test

| Design | Mechanism | Where it dies | Test |
|---|---|---|---|
| Same-orientation descent | keep $c$ in the modulus | Lemma 2: $X\equiv hY\pmod c$ always | Section 2: $0$ returns on rough $c$ |
| Oracle for children | relation collection on factored children | full column rank; rate $(\log X)/X$ | Section 3a |
| Large modulus for short children | $M$ up to $3N/16$ | children stay $\asymp\sqrt N$ (Prop. 4) | Section 4 |
| Mask twist | $t=L/v^2$ | label equals modulus label (Lemma 5) | Section 5 |
| Higher-dimensional forms | $(X_i,Y_i)_{i\le d}\equiv rY$ mod $M$ | Minkowski: $Q_{\min}\le(4d!/\pi^d)^{1/d}M\sqrt{kN}$, constant $\ge4/\pi$ for all $d$; no shrink [derived, untested] | $d=2$ numeric |
| Pell / real quadratic | residuals $p^2-Nq^2$ | same near-square family (Prop. 4); indefinite forms have no shrinking geometry | residuals census |
| Pell-orbit second point | a second small point on $X^2-NY^2=dMv^2$ | other points are $X+v\sqrt{dM}$ times units $\varepsilon^k$, $\varepsilon$ large | compute $\varepsilon$ for small $dM$ |
| Class number as auxiliary | $h(-4kN)$ has $\tfrac n2+O(1)$ bits; given it, a $2$-Sylow generator factors $N$ | no relation to class numbers of smaller discriminants | none cheap |

## Checks

[checks/recursive_norm_inventor_dec05.py](../checks/recursive_norm_inventor_dec05.py): `python3 checks/recursive_norm_inventor_dec05.py`, about 3.3 s. CPython 3.14.8, standard library only (trial division, Miller–Rabin with twelve bases, Brent's Pollard rho in section 3a). Asserts every row and root identity it reports. `p`, `q` in sections 3–5 are probable primes.

## Highest-information next probes

1. **Rule out a proposed child return in one line.** Write down the lattice used at the child and check whether it can avoid $X\equiv hY\pmod c$. If it cannot, the child's own descent is orientation-blind by construction.
2. **Oversized-modulus collision rate at scale.** The $u^2$ law (Section 3b) is a checkable effect. Measure non-parallel collisions inside the certificate range, $M\approx3N/16$ at $n=64,80,96$, where every such collision is a certified split; a rate $\asymp(\log X)^2/X$ confirms a polylog gain only.
