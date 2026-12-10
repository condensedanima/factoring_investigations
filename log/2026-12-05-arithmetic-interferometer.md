# Arithmetic interferometer: can a public circuit manufacture a CRT relation?

Scratch log, 2026-12-05 (branch `ArithmeticInterferometer`). Inputs read: [[regev-learned-word-calibration]] and [the quantum simulation wave](2026-12-04-quantum-simulation-wave.md). Checks: [arithmetic_interferometer_dec05.py](../checks/arithmetic_interferometer_dec05.py), Python 3.14.8, standard library, seed 20261205, one second.

**Verdict.** Every mechanism I examined ends in one of three walls, and I did not find a fourth. A base-change-compatible circuit splits $N$ only through a zero of its local function in one fiber and not the other; in Regev's multiplicative submodel that probability is an explicit $\gcd(k,p-1)/(p-1)$-type count (Section 1). The arithmetic-geometry, reciprocity and automorphism readings are all compatible, hence symmetric except for torsion events (Section 2, two exact controls). Two mechanisms were worked to a computable rule and an estimate: the **Lucas–Kummer binomial probe** (hidden congruence $\binom{t}{k}\equiv\binom{t\bmod r}{k}\pmod r$, Section 4) and the **two-sided digit sieve** (a cube-root lemma: CRT digits that are small in *both* fibers are recoverable from $R$ alone, Section 5). Neither supplies a relation at noticeable rate. The first is dominated by its linear member, which is Coppersmith's quarter-of-the-bits window. The second needs an event of probability at most $D^2N^{-1/3}$ for a compatible map of torus degree $D$. Nothing here factors a new family in polynomial time, and no condition equivalent to a factor oracle is used.

## 0. Premise, and how it is challenged

A Regev-type relation is $\prod_i g_i^{e_i}=w$ with $w^2\equiv1$, $w\not\equiv\pm1$. Equivalently, a public unit $R$ and a *known* integer $u$ with $R-u\equiv0$ in exactly one fiber give $\gcd(R-u,N)=p$. Two models of "public arithmetic circuit":

* **Compatible.** A straight-line program over $\mathbb Z/N$: ring operations, integer constants, powers with public exponents, inversion on units. Its output reduced at $r\in\{p,q\}$ depends only on the $r$-fiber of its input. Modular power circuits, Regev's $G(u)$, substitutions $T\mapsto T^N$, reciprocity symbols of integers and cyclotomic resultants all live here.
* **Integer-part.** Compatible gates plus canonical representatives, comparisons, parity, division with remainder by public integers, and branching on those.

The challenge to the premise: in the compatible model a CRT relation is never an interference effect between the fibers, because the fibers do not interact (Theorem 1). It is a property of one prime alone, witnessed by a random point. In the integer-part model the only new object is an integer-valued quantity that must land on the hidden progression $p\mathbb Z$ (Section 6). So "a relation without smooth values" asks for a local zero set, or a landing event, that is large at $p$ and small at $q$ with the asymmetry named by public data. That is the wall.

## 1. Fiber independence: the interferometer has no interference

**Theorem 1 (compatible circuits).** Let $C$ be a compatible straight-line program with $h$ inputs, run on uniform units $a\in(\mathbb Z/N)^{*h}$, $N=pq$. Write $F_r$ for the same program over $\mathbb F_r$. Then $F(a)\bmod r=F_r(a\bmod r)$, and for
$$z_r:=\Pr_{x\in(\mathbb F_r^*)^h}[F_r(x)=0],\qquad
\Pr_a\bigl[1<\gcd(F(a),N)<N\bigr]=z_p(1-z_q)+z_q(1-z_p).$$
*Proof.* Every gate commutes with the reduction $\mathbb Z/N\to\mathbb F_r$; a unit stays a unit. The two projections of a uniform unit are independent and uniform. $\square$

So the split rate is a function of two *single-prime* numbers. Nothing about the pair $(p,q)$ enters except through how each prime changes the local function (its constants reduce mod $r$; exponents act mod $r-1$).

**Corollary 1 (multiplicative submodel, exact).** For $F(a)=a^k-c$ with $k\ge1$ and a public unit $c$,
$$z_r=\begin{cases}\gcd(k,r-1)/(r-1),& c^{(r-1)/\gcd(k,r-1)}\equiv1\pmod r,\\ 0,&\text{otherwise.}\end{cases}$$
More generally a Laurent polynomial of torus degree $D$ has $z_r\le D/(r-1)$ when $r-1>D$ (Schwartz–Zippel on the torus), with equality-type behavior only for binomials $x^\beta-c$, whose zero set is a coset of $\mu_{\gcd(\beta,r-1)}$.

*Check, Section 1.* Exhaustive enumeration over all units agrees exactly in six instances, including $1024$, $1212$ and $476$ proper gcds when the public exponent shares a factor with $r-1$ and $c$ is a residue. Those are the torsion cases; the other three give $0$.

**Consequence (Wall 1: torsion or negligible).** For a program of polynomial size, a noticeable $z_r$ requires a zero set of multiplicity at least $N^{1/4}$ in one fiber only. For algebraic maps that means a binomial factor $x^\beta-c$, hence a subgroup $\mu_K$ with $K\mid r-1$: the exponent menus of [[polynomial-exponent-menu-obstruction]] and [[sqrt-exponent-menu-obstruction]], which miss a large prime factor of both $p-1$ and $q-1$ on a positive fraction of balanced inputs. I state the general form as a conjecture, not a theorem.
> **Conjecture (torsion or negligible, trinomial form).** For $x^A+cx^B+d$ over $\mathbb F_r$ put $K=\gcd(A,B)$ and $K'=\gcd(K,r-1)$. Its number of roots in $\mathbb F_r^*$ is at most $K'\,A/K$: after $y=x^K$ each root of the reduced trinomial has at most $K'$ lifts, and the reduced trinomial has degree $A/K$. That bound is the torsion term $K'$ times a degree. The claim is that for $K'\le r^{o(1)}$ the count is $r^{o(1)}$: a reduced trinomial of large degree does not have many roots.
> *Check, Section 6.* $A\le60$, $c,d\in\{\pm1,\pm3\}$, $r\in\{101,251,499\}$: every trinomial with more roots than the best one with $K'=1$ has $K'>1$. Maxima: $20$ (at $K'=20$) against $5$; $10$ ($K'=10$) against $6$; $12$ ($K'=6$) against $7$. The bound $K'A/K$ is proved; the $r^{o(1)}$ part is evidence only.

## 2. The three lenses are symmetric: two exact controls

*Arithmetic geometry and automorphisms.* For cyclotomic $\Phi_k$ and $2\le k\le12$,
$$\gcd\bigl(N,\operatorname{Res}(x^N-x,\Phi_k)\bigr)\in\{1,N\},\qquad\text{and it is }N\iff k\mid N-1.$$
A common root over $\mathbb F_p$ is a primitive $k$-th root $\zeta$ with $\zeta^{N-1}=1$; the condition at $q$ is the same integer condition. *Check, Section 4:* $132$ pairs $(N,k)$, $50$ with $k\mid N-1$, no proper gcd. For general $B$ the map $T\mapsto T^N$ is $(t^p)^q$ at $p$, not Frobenius, and the counting bound is already in [modular correspondences](2026-12-05-modular-correspondences.md). [[global-etale-mark-cannot-separate]] gives the same conclusion for prime-to-characteristic endomorphisms.

*Torsion (automorphisms of a public small group).* Put $w=a^{(N-1)/2}\bmod N$. Since $N-1=q(p-1)+(q-1)$,
$$w\equiv a^{(q-1)/2}(a/p)\equiv a^{(s-2)/2}\pmod p,\qquad w\equiv a^{(s-2)/2}\pmod q,\qquad s=p+q,$$
the identity in the Ekerå–Håstad row of the wave table. *Check, Section 5:* verified on $200$ random pairs. The local orders $r_r=\operatorname{ord}_r(a)/\gcd(\operatorname{ord}_r(a),(s-2)/2)$ differed in $200/200$ cases (median of the larger one $326$ at $500<p,q<1000$).
A split needs a public $M$ with $r_p\mid M$, $r_q\nmid M$; the menu $(N-1)/d$, $d\le16$, split $33/200$ at this size, which is a small-modulus artifact, since $r_p\asymp p$. At $N=77$, $a=2$: $w=25$, $\operatorname{ord}_{77}w=15$, $\gcd(25^5-1,77)=11$. This is the $p-1$ method in torsion language.

*Reciprocity.* Every public symbol is a product of local symbols: Jacobi, cubic or quartic Jacobi symbols, Hilbert symbols at $N$. The product is symmetric; the individual factors are the factorization. I found nothing new and did not pursue it.

## 3. Five mechanisms, each with a different engine

| # | Engine | Reframing | Why it might dodge the wall | Load-bearing crux | Fastest killer |
|---|---|---|---|---|---|
| A | Combinatorics (compatible) | $F=\binom{t}{k}$: the local value is an explicit function of $t\bmod r$, not just zero or nonzero | A public guess $u$ can match one fiber by *size* | $u_r=\binom{t\bmod r}{k}$ is small only if $t\bmod r$ is | Rate $2\lvert L\rvert/\min(p,q)$: Section 4 |
| B | Lattice duality (tool) | Use that *both* digits of $R$ are small: one linear congruence in $(u_p+u_q,\,u_pu_q)$ | Recovery up to $N^{1/3}$ beats one-sided $N^{1/4}$ | Symmetric smallness is rarer than one-sided | Lemma B, checked; supply bound below |
| C | Integer-part circuits | Predicates only choose a branch; integer-valued multipliers must land on $p\mathbb Z$ | Breaks base-change compatibility | Landing probability is $1/p$ unless the output concentrates | Section 6 |
| D | Frobenius and correspondences | $T\mapsto T^N$ on a public algebra | Looks like an arithmetic-geometric asymmetry | It is $(t^p)^q$ at $p$: symmetric up to torsion | [Sibling count](2026-12-05-modular-correspondences.md); Section 2 |
| E | Torsion of a public small group | $w=a^{(N-1)/2}$ has different local orders | The orders *always* differ | No public asymmetric multiple of $r_p$ | Section 2; $33/200$ at $p<10^3$, negligible after |

The speculative item with the largest upside is the Conjecture of Section 1: if it fails, there is a compatible map with a large structured zero set that is not a torsion coset, and that is a new kind of relation supply.

## 4. Worked mechanism A: the Lucas–Kummer binomial probe

**Rule $\mathcal B_k(t;L)$.** Input $N$, a public integer $t\in[0,N)$, $k\ge1$, a finite public list $L\subset\mathbb Z$. Compute
$$R=\prod_{i=1}^{k}(t-k+i)\,i^{-1}\bmod N;$$
if some $i$ is not invertible, return $\gcd(i,N)$. For $s\in L$ test $\gcd(R-s,N)$.

**Proposition A.** If $k<\min(p,q)$ then $R\equiv\binom{t}{k}\pmod N$, and for $r\in\{p,q\}$
$$R\bmod r=\binom{t\bmod r}{k}\bmod r.$$
Hence $\gcd(R-s,N)$ is a proper divisor iff exactly one of $s\equiv\binom{t\bmod p}{k}\pmod p$ and $s\equiv\binom{t\bmod q}{k}\pmod q$ holds. For uniform $t$,
$$\Pr[\text{split}]=\frac1N\#\{(a,b)\in[0,p)\times[0,q):\ S_p(a)\neq S_q(b)\},\qquad S_r(x)=\{s\in L:\ s\equiv\tbinom{x}{k}\pmod r\}.$$
*Proof.* For $0\le i<k$ the factor $(t-i)/(k-i)$ depends on $t\bmod r$ only, as $1\le k-i\le k<r$. If $t\bmod r\ge k$ the product is $\binom{t\bmod r}{k}$; if not, one factor vanishes and so does $\binom{t\bmod r}{k}$. The gcd statement is the definition of a zero in exactly one fiber. The digits of a uniform $t$ are independent. $\square$

*Check, Section 2.* The local identity and the gcd criterion hold on eight random instances with $k\in\{1,2,3,5,8\}$. Rates over $40000$ samples, predicted by the formula versus observed: $k=1$, $L=\{0,\dots,5\}$, $N=163\cdot193$: $0.0666$ / $0.0679$; $k=1$, $m=20$, $N=199\cdot251$: $0.1799$ / $0.1802$; $k=2$, $s\le10$, $N=233\cdot229$: $0.1649$ / $0.1640$; $k=3$, $s\le20$, $N=257\cdot229$: $0.2908$ / $0.2927$. With a short unwrapped list the rate is about $2\lvert L\rvert/\min(p,q)$.

**Small local values.** The digit $\binom{t\bmod r}{k}$ is a small integer iff $t\bmod r\le m_k(U):=\max\{m:\binom{m}{k}\le U\}\le(k!\,U)^{1/k}+k$. Then:
* One-sided recovery by Coppersmith's small-root-modulo-a-divisor method applied to $x-R$ finds $u_p$ once $\binom{t\bmod p}{k}\le N^{\beta^2}$, $\beta=\log_Np$ [known theorem, cited from memory]. Success per random $t$ is $m_k(N^{\beta^2})/\min(p,q)$.
* Two-sided recovery (Lemma B) needs both digits at most $U\le(N/8)^{1/3}$; success per random $t$ is at most $m_k(U)^2/N$.

For $k=1$, $m_1(U)=U$: one-sided is about $2N^{-1/4}$ and two-sided about $N^{-1/3}$ on balanced inputs. For $k\ge2$, $m_k(N^{1/4})\le\sqrt2\,N^{1/8}$, so one-sided is at most $\sqrt2\,N^{-3/8}$ and two-sided at most $2N^{-1/3}$.

**Counterexample.** The binomial family is dominated by its linear member. For $k=1$ the rule is "some multiple of $p$ lies within $\lvert L\rvert$ of $t$", and with Coppersmith's bound it is exactly the window of [known high bits of a factor]. No combinatorial hidden congruence is needed to reach it, and none reaches further. The same holds for any compatible $F$: a small local value is a Coppersmith window, and enlarging the small-value regime is Wall 1.

## 5. Worked mechanism B: the two-sided digit sieve

**Lemma B (two-sided recovery).** Let $N=pq$, $p<q$, and $R\in[1,N)$ with digits $u_p=R\bmod p$, $u_q=R\bmod q$.
1. If $0\le u_p,u_q\le U$, $U<p$ and $u_p\ne u_q$, then $\gcd(R-u_p,N)=p$.
2. $(s_0,m_0)=(u_p+u_q,\,u_pu_q)$ satisfies $Rs-m\equiv R^2\pmod N$, $0\le s\le2U$, $0\le m\le U^2$.
3. If $u_p\ne u_q$, it is the only pair in that box whose quadratic $x^2-sx+m$ has two roots in $[0,U]$.
4. If $u_p=u_q=u$, then $R=u$, and the box contains the pairs $(u+v',\,uv')$ for $v'\ne u$; none of them splits.
5. **Rule $\mathcal T_U(R)$.** Enumerate the lattice $\Lambda_R=\{(s,y):\ Rs-y\equiv R^2\pmod N\}$ inside $[0,2U]\times[0,U^2]$, after Lagrange reduction of the scaled basis $(1/2U,\,R/U^2)$, $(0,\,N/U^2)$. For each point with roots $0\le u<v\le U$ output $\gcd(R-u,N)$ when it is proper. The rule is sound, runs in polynomial time when $8U^3\le N$, and succeeds iff both digits lie in $[0,U]$ and differ.

*Proof.* (1) and (2) are expansions. (3) Let $u,v$ be roots. Then $N\mid(R-u)(R-v)$. If $p\mid R-u$, then $u\equiv u_p\pmod p$ and $0\le u\le U<p$ forces $u=u_p$; if $p\mid R-v$ then $v=u_p$. The same holds at $q$. As $u_p\ne u_q$ the pair is $\{u_p,u_q\}$. (4) For $x=u$ or $y=u$ the integer $(u-x)(u-y)$ has absolute value below $N$, and $\gcd(R-v',N)$ divides $|v'-u|$. (5) Soundness is (1). The box has area $2U^3$ against a lattice of determinant $N$; the scaled determinant is $N/2U^3\ge4$ when $8U^3\le N$, so a reduced basis enumerates the box in polynomial time. $\square$

*Check, Section 3.* With $U=\lfloor(N/8)^{1/3}\rfloor$ and $2000<p,q<4000$: $40$ planted instances recovered and split, lattice enumeration identical to brute force, at most $4$ raw candidates per instance. A one-sided digit ($u_q=q-2$) is silent. Equal digits produce candidates and no split.

**Consequence (small-value criterion).** Any public procedure, compatible or not, that outputs an $R$ whose two CRT digits are at most $(N/8)^{1/3}$ and distinct is a CRT-relation generator. The supply is the problem. For a compatible $F$ of torus degree $D$ and uniform $t$, each target value has at most $D$ preimages per fiber, so
$$\Pr[\text{both digits}\le U]\le\frac{D^2(U+1)^2}{N}\le D^2N^{-1/3}\quad\text{at }U=(N/8)^{1/3},$$
while one-sided recovery with Coppersmith's $N^{1/4}$ has probability at most $2D(N^{1/4}+1)/\min(p,q)$, about $2DN^{-1/4}$ on balanced inputs. One-sided is the better supply; both are negligible for polynomial $D$. The cube-root lemma would matter only for a map designed to have small local values in both fibers, which is Wall 1 again. I did not find the lemma in the record (searches: two-sided, cube root, CRT digits, implicit factoring); it may be folklore in the Coppersmith literature.

## 6. Integer-part circuits: predicates only choose, values must land

**Proposition C (normal form).** Every integer-part circuit computes
$$F=\sum_{b=1}^{B}\mathbf 1_{\beta_b(a)}\;c_b(a)\;F_b(a),$$
with disjoint predicates $\beta_b$, integer-valued $c_b$, and compatible $F_b$. In a fiber $r$: $c_bF_b\equiv0\pmod r$ iff $c_b\equiv0\pmod r$ or $F_b\equiv0\pmod r$.
*Proof.* Induction on gates. Ring gates add and multiply compatible factors. A representative, a comparison or a division with remainder either refines the partition (a condition) or produces an integer that multiplies the integer-valued factor. $\square$

**Lemma (branching adds nothing).** With $z_{r,b}=\Pr[F_b\equiv0\pmod r]$ and $x_{r,b}=\Pr[c_b\equiv0\pmod r]$,
$$\Pr[1<\gcd(F,N)<N]\;\le\;4B\max_{b,\,r}\{z_{r,b}+x_{r,b}\}.$$
*Proof.* The event is a disjoint union over $b$. On branch $b$ it needs $c_bF_b\equiv0$ in one fiber and $\ne0$ in the other; its probability is at most $\Pr[c_bF_b\equiv0\pmod r]\le z_{r,b}+x_{r,b}$ for that $r$. Sum over the two orientations and the branches. $\square$

Size information (parity, comparisons, quotients) can therefore only select among branches. The split rate is the worst single-fiber zero rate of a compatible function plus a **landing rate**.

**Landing barrier.** Let $c$ be integer-valued with values in $[0,X)$ and $\max_v\Pr[c=v]\le 2/M$. Then
$$\Pr[c\equiv0\pmod p]\le 2\lceil X/p\rceil/M.$$
A landing rate of $N^{-1/4}$ with $X\le N$ needs $M\lesssim N^{3/4}$ on balanced inputs: the output must concentrate on a vanishing fraction of its range, and not on a public set, since for a public support $\{v_j\}$ the split is the direct hunt $\gcd(N,v_j)$, a named property. The concentrated landings I know are Fermat's ($c(a)=a^2\bmod N$ with $a$ near $\sqrt N$, landing after subtracting a square), Lehman's and McKee's; all are exponential. I did not find a new one.

## 7. What this means for a Regev-type relation

Regev needs $w$ with $w^2\equiv1$, $w\not\equiv\pm1$. Both worked rules return a proper gcd, which is stronger. Neither runs at a noticeable rate on inputs without a named property, and the named properties they can reach ($p-1$ or $p+1$ divisors in a public menu, a factor within $N^{1/4}$ of a public integer, a public integer with both small CRT digits) are the classical ones. The learned-word calibration of [[regev-learned-word-calibration]] is the same statement in its own terms: the fraction of fresh square labels a dictionary can cover is at most $4m^2|\mathcal D|/\varphi(N)$.

One point of the premise survives. A CRT relation from a compatible circuit is a *single-prime* event. So the question "can public arithmetic name a property of $p$ that it cannot name for $q$" is exactly the question, and every lens I tried names symmetric properties.

## 8. Stop condition, cracks, and first probes

**Stop condition (met).** Every branch ends in a wall with an estimate:
* compatible circuits: torsion or negligible (exact in the multiplicative submodel; menu obstruction on record);
* one-sided size: Coppersmith's $N^{1/4}$; the Lucas–Kummer family attains it only at $k=1$;
* two-sided size: cube-root lemma; supply at most $D^2N^{-1/3}$;
* integer-part circuits: branching adds nothing; landing needs concentration.

No CRT relation at noticeable rate was constructed and no new family is factored in polynomial time.

**Cracks, ordered by information per hour.**
1. *Extend the trinomial search.* The saved check stops at $A\le60$ and $r\le499$. Push $A$ up to $r$ and add a fourth term: a reduced trinomial ($K'=1$) with $r^{1/2+\epsilon}$ roots would falsify the Conjecture and be a new supply. Cost: minutes.
2. *Optimality of $N^{1/3}$ in Lemma B.* [INFERENCE] It matches the bilinear modular threshold I remember; I did not check it against a source. A better two-sided recovery would enlarge the small-value criterion.
3. *A map with small local values in both fibers.* The degree bound rules out polynomial maps; power maps give small values only on torsion. I have no candidate.

## Check record
`python3 checks/arithmetic_interferometer_dec05.py` (Python 3.14.8, standard library, about four seconds). Expected final line `all assertions passed`, with:
* Section 1: six instances, observed equals predicted ($0/0$, $1024/1024$, $0/0$, $0/0$, $1212/1212$, $476/476$);
* Section 2: eight instances with the local identity; rates $0.0666/0.0679$, $0.1799/0.1802$, $0.1649/0.1640$, $0.2908/0.2927$;
* Section 3: $40$ planted instances recovered, raw candidates at most $4$;
* Section 4: $132$ pairs, $50$ with $k\mid N-1$;
* Section 5: $N=77$ values as above; $200/200$ differing local orders; menu $33/200$.
* Section 6: bound $K'A/K$ verified on $15473$, $16279$ and $14896$ soluble trinomials; maxima with a torsion factor against torsion-free: $20/5$, $10/6$, $12/7$.

The script computes only with $p,q<4000$; the asymptotic statements are proofs, not extrapolations.
