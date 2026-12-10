# Pooled Euclidean lifts: two factorizations and a repeat-only obstruction

On the public powering orbits for $N=110197$, three bases together expose all three coordinate axes. No base alone exposes its axis at the same spacing, even with every convergent. More strongly, **every** choice of one lift per base and level gives linearly independent valuation columns. There are 1,277,248,896 such choices. The pooled relations split $110197=263\cdot419$. A second orbit, at $N=1590833$, exposes **no** axis but gives a mixed root of 1. On rough 81-bit and 101-bit inputs with the same number of bases and levels, every valuation column can be eliminated by a private factor, so the entire rational kernel is zero.

These are finite separations for a reduced schedule. The only general results here concern how to rule out one-lift dependencies and how much pure overlap can explain. They give no lower bound on the number of exposed axes on arbitrary moduli.

## Inputs and exact rank tests

I used the [pooled construction](2026-12-04-regev-compressed-dual.md#pooling-different-generators-before-eliminating-the-integer-factors) literally in the spacing and powering, with fewer bases and levels. In the size ladder, $p$ and $q$ are the first primes $3\bmod4$ strictly above $2^b$ and $3\cdot2^{b-1}$, respectively; $N=pq$ and $b\in\{5,6,7,8,9,10,11,12,20,40,50\}$. Let $n=\lceil\log_2N\rceil$. Take the **first three** primes $n^6/2<a\le n^6$ and $d=3$ levels. With $s$ the actual number of bases,

$$
P=2^n,\quad M=4sd(n+2),\quad H=(M(n+1))^M,\quad K=2^k=\min\{2^t:2^t>s!(dMH)^s+2\}.
$$

The script computes $z_{i0}=a_i^P\bmod N$ and $z_{i,j+1}=z_{ij}^K\bmod N$ by public modular powering. It never uses $p,q$ or an order to accelerate this step. A *cell* is a pair $(i,j)$. The raw lift is $z_{ij}/1$. The full list uses every ordinary convergent $h/B$ of $z_{ij}/N$ with $B<N$, taking $L=A/B=(Bz_{ij}-hN)/B$, including $0/1$ as a convergent. A nonunit $B$ stops the orbit test with its gcd; the output gives $(i,j,\text{convergent index},B,\gcd(B,N))$. None of the rank comparisons changes $K$, including the two-base sublists on the three-base orbit.

For the full schedule, $s$ is **all** dyadic primes and $d=n^c$. Already at $n=17,c=1$ that means $s=722917,d=17$, versus $s=d=3$ here. The favorable small moduli also fail the roughness assumption $P^-(N)>n^6$. The $b=40,50$ examples satisfy it. Recomputing the prescribed $K$ for larger $s$ or $d$ changes the orbit itself. The results below do not bound the literal schedule in either direction.

The check refines the integers $|A|,B$ into pairwise coprime blocks by repeated gcd splits. Thus $V$, their matrix of signed valuations in $|L|$, has the same rational kernel as prime valuations, without factoring its entries. For an integer vector $w$ in this kernel, set

$$
c_w(X)_i=\sum_{h} w_h\,1_{i(h)=i}\,X^{j(h)}.
$$

The matrix $C$ has these columns for any integral basis of the **rational** kernel. Write $r=\operatorname{rank}_{\mathbb Q(X)}C$. Axis $i$ is present iff deleting row $i$ drops $r$, by projection of the column space. Every minor has degree at most $s(d-1)$. Its rank, and each row-deletion rank, is therefore exactly the maximum at $s(d-1)+1$ distinct rational test points. Full rank at a single point already suffices. This is not random specialization. The height argument in the pooled construction gives the same ranks at the actual $K$: one may use a bounded Cramer basis for that argument because changing rational kernel basis applies a constant invertible map on the right. The modular certificates below also evaluate at the actual $K$.

## Ruling out every one-lift choice

A private nonzero valuation row, supported at only one column, forces that coefficient to vanish in every rational dependence. Delete the column and repeat. `core` counts survivors of this operation; a nonempty core can still have independent columns. If a relation may use at most one lift per cell, there is a stronger deletion: whenever all remaining occurrences of a block lie in one cell, delete **every** column containing it. Any admissible dependence using one such column would leave its valuation uncancelled. Both deletions work for arbitrary nonzero integer coefficients, not just coefficients one or parity.

For an exhaustive selector test, the script applies the cell deletion, finds the rational kernel of the survivors, and discards every coordinate zero on a kernel basis. If any cell still contributes several possible columns, branch on keeping one of them. A dependence omitting that cell survives any branch; one using it survives the branch for its unique choice. The same argument preserves all the relations of any *fixed* selector along some branch. Once the remaining supported columns have distinct cells, their whole kernel is admissible and they extend to a full selector. This proves both the maximum rank/axis count for any fixed choice and the span over all choices. This search is a finite check, with no claimed polynomial worst-case cost.

At $N=110197$ the nine cells have $7,12,7,17,11,8,12,11,11$ lifts. The deletion and branching finish in 574 distinct states: no selector has even a **tag-zero** valuation dependency. The 96 full columns have rank 77; their 19-dimensional kernel maps onto all three axes. In fact every pair of bases already exposes its own two axes. The nine residues are distinct even up to inversion. This gain requires both pooling bases and using several lifts in a cell within a relation. At $N=411601$ the distinction is different: no fixed one-lift selector exposes an axis, but the span over relations from *different* selectors already has rank three. A comparison against just the raw representative would miss the difference between these two inputs.

## Two modular certificates

For $N=110197$, number the bases from zero. Two signed products of Euclidean lifts are exactly $+1$ in $\mathbb Q$. Their selected convergents and exponents are in `CERT` in the [check](../checks/pooled_regev_rank.py). I found the short vectors by LLL (fpylll 0.6.4); the standalone verification uses exact fraction multiplication, not LLL. In coordinates $(0,2)$ their tag columns are

$$
B(X)=\begin{pmatrix}
2X-4 & 2X^2-2X+2\\
3X^2+3X & -3X-3
\end{pmatrix}.
$$

Both words in $(a_0^P,a_2^P)$ evaluate to 1 modulo $N$ at $K=2^{27918}$. By the adjugate, $D=|\det B(K)|=6(K^4+K^2-2)$ gives $a_2^{PD}=1\bmod N$. The check uses the construction's $E=2PD$: it has 111693 bits and $v_2(E)=20$. For $a_2=12068831$ one obtains $a_2^{E/2^{20}}=60754\bmod N$. Its square is 1; the gcds of $60754-1$ and $60754+1$ with $N$ are 263 and 419.

At $N=1590833$, the full 110-column matrix instead has a **one-dimensional** rational kernel; again no one-lift selector has any dependence. Its integral kernel generator gives a signed rational product of 1. The three rows of its polynomial tag column $v(X)$, in ascending powers, are $(-907,72,220)$, $(-518,590,132)$ and $(-960,-2906,1726)$. They span no coordinate axis. At $K=2^{35193}$ the three tag entries have gcd 1. The unit $u=\prod_i a_i^{v_i(K)}$ satisfies $u^P=1$. Modulo each Blum prime its order therefore divides 2. Here $(u/N)=-1$, so its local signs differ, as in the [partial-relation parity lemma](../claims/blum-partial-relation-parity.md). Direct powering gives $u=1137192$, $u^2=1\bmod1590833$ and gcds 1543 and 1031. A rank-only count of exposed axes calls this a failure.

## How much can repeats and inverse overlaps explain?

The following gives an exact baseline, rather than just counting duplicate columns. Let $x_i=a_i^P$ and $T(x)=x^K$. The $x_i$ belong to the odd-order subgroup of the unit group ($P$ kills its entire 2-part), and $T$ is invertible there. Work over $F=\mathbb Q(X)$. Put an edge between bases $i,h$ for each observed $z_{ij}=z_{h\ell}^{\sigma}$, $\sigma\in\{1,-1\}$, giving the tag column $X^je_i-\sigma X^\ell e_h$. Pin a vertex with $z_{ij}=1$ by adding $e_i$. Multiple occurrences in one residue/inverse class need only be linked to its first occurrence.

These columns span exactly the contributions of a unit lift, two identical absolute lifts, or two reciprocal absolute lifts. For equal residues, take the two raw lifts. For inverse residues $z,u$, the penultimate convergent of $z/N$ has remainder $\pm1$ by the determinant identity and denominator $B<N/2$ since the last partial quotient is at least two and $N$ is odd. Thus $B=\min(u,N-u)$. The list at $u$ has a denominator-one lift of absolute value $B$: take $0/1$ if $u<N/2$, otherwise $1/1$. These two absolute lifts are reciprocal. Conversely equal or reciprocal absolute lifts imply the corresponding residues agree or are inverse up to a global real sign. The negative sign is impossible in the odd-order subgroup. An absolute lift of 1 likewise comes from residue 1, whose raw lift is 1. This statement concerns exact copies and reciprocals, not every possible multiplicative dependency.

On a connected component with $t$ vertices, the left-kernel equations are $f_i=\sigma X^{\ell-j} f_h$. Propagate the value at one vertex along a spanning tree. If there is no pin and every cycle has sign product $+1$ and shift sum zero, there is one free value and a nonzero left-kernel vector nonzero at **every** vertex. The overlap columns have rank $t-1$ and expose no axis there. Otherwise the inconsistent cycle or the pin forces every value to zero: the rank is $t$ and all its axes are exposed. This proves the `O` rank and axis test in the check.

It also bounds the orbit length for *pure-overlap* axis gains. With no pin, an inconsistent fundamental cycle gives $T^\Delta(x)=x^{\pm1}$ with $|\Delta|\le t(d-1)$ (a tree path and one edge form a cycle of length at most $t$). If $\Delta=0$ and the sign is negative, $x=1$, which would be pinned. Otherwise the $T$-period divides $2|\Delta|$, or $|\Delta|$ for positive sign. All vertices in the component have the same $T$-period, being shifts or inverses of one another. Thus pure overlap cannot expose an axis on an orbit of period $>2t(d-1)$ unless pinned. The many-lift examples above use none of these overlaps.

The controls use the same public powering code. At $N=77,s=1,d=2$, the residue 25 repeats and its two identical lift lists explain the entire kernel. At $N=25212949,s=2,d=3$, take $a$ as the first dyadic prime and set the **control** second base to $a^K\bmod N$ or its inverse (no primality restriction on that base). Two observed cells overlap up to the indicated orientation. Either control has overlap rank one and no exposed axis. With the inverse shift the raw matrix has full column rank while the full lists have nullity 26; all their tag information still lies on the single predicted line.

Independent-square controls use `Random(seed)`, seeds 0 through 7 separately at each modulus, row-major cells. Draw $t$ uniformly by `randrange(1,N)` with rejection until $\gcd(t,N)=1$, then use $t^2\bmod N$. These nine labels are not powers of a common ladder per base, so their tag ranks certify **no** order multiples. At the favorable size all eight controls also reach rank three. At the 81-bit size all eight have zero kernel. The observed small-integer ranks alone do not distinguish an orbit effect from ordinary integer-factor collisions. What the orbit supplies in the favorable cases is the verified modular interpretation.

## Reproduction

From the repository root, run `python3 checks/pooled_regev_rank.py`. The check uses CPython and SymPy (gmpy2 2.3.2 was installed for this run). Here is the complete stdout. `-` means no axes, `012` means axes 0, 1, 2, and the selector `union` combines the images from all choices.

```text
CPython 3.14.8 SymPy 1.14.0
k=log2(K); distinct=residues/inverse-classes; O=overlap-rank:axes; raw,CF=columns/rankV/core/rankC/individual-axes/pooled-axes
b5 N=2537 n=12 k=19203 distinct=9/9 O=0:- raw=9/9/4/0/-/- CF=54/30/40/3/2/012
b6 N=6901 n=13 k=20907 distinct=9/9 O=0:- raw=9/9/0/0/-/- CF=78/47/56/3/1/012
b7 N=26069 n=15 k=24376 distinct=9/9 O=0:- raw=9/9/0/0/-/- CF=gcd(2,0,6,131,131)
b8 N=110197 n=17 k=27918 distinct=9/9 O=0:- raw=9/9/0/0/-/- CF=96/77/43/3/-/012
  selectors=1277248896 states=574 any-dependence=0 best-rank/axes=0/0 union=0:-
  same-k pairs (nullV/rankC/axes) 01:3/2/01 02:9/2/02 12:6/2/12
certificate bases=[12068803, 12068809, 12068831] residues=[7929, 101905, 14668, 67389, 100907, 40003, 65759, 6627, 98112]
certificate signed=[1, 1] modular=[1, 1] Ebits=111693 v2=20 a2^E=1 root=60754 gcds=(263, 419)
b9 N=411601 n=19 k=31526 distinct=9/9 O=0:- raw=9/9/2/0/-/- CF=102/90/39/3/-/012
  selectors=1972027200 states=79 any-dependence=1 best-rank/axes=1/0 union=3:012
b10 N=1590833 n=21 k=35193 distinct=9/9 O=0:- raw=9/9/0/0/-/- CF=110/109/22/1/-/-
  selectors=5621616000 states=1 any-dependence=0 best-rank/axes=0/0 union=0:-
  line bases=[42883069, 42883073, 42883081] coeffs=[[-907, 72, 220], [-518, 590, 132], [-960, -2906, 1726]] gcd(v)=1 Jacobi=-1 root=1137192 gcds=(1543, 1031)
b11 N=6351977 n=23 k=38914 distinct=9/9 O=0:- raw=9/9/0/0/-/- CF=129/129/20/0/-/-
b12 N=25212949 n=25 k=42685 distinct=9/9 O=0:- raw=9/9/0/0/-/- CF=144/144/0/0/-/-
b20 N=1649285791793 n=41 k=74290 distinct=9/9 O=0:- raw=9/9/0/0/-/- CF=233/233/0/0/-/-
b40 N=1813388729537942238790877 n=81 k=160521 distinct=9/9 O=0:- raw=9/9/0/0/-/- CF=426/426/0/0/-/-
b50 N=1901475900342530438679637266901 n=101 k=206158 distinct=9/9 O=0:- raw=9/9/0/0/-/- CF=519/519/0/0/-/-
repeat N=77 n=7 k=668 distinct=1/1 O=1:0 raw=2/1/2/1/0/0 CF=6/3/6/1/0/0
shift N=25212949 n=25 k=18220 distinct=4/4 O=1:- raw=6/4/4/1/-/- CF=81/55/55/1/-/-
inverse-shift N=25212949 n=25 k=18220 distinct=6/4 O=1:- raw=6/6/0/0/-/- CF=80/54/55/1/-/-
random-square b8 seeds=0..7 nullV/rankC/axes: 18/3/012 16/3/012 21/3/012 8/3/012 11/3/012 10/3/012 19/3/012 13/3/012
random-square b10 seeds=0..7 nullV/rankC/axes: 8/3/012 2/2/- 3/1/- 8/3/012 5/3/012 3/1/- 0/0/- 4/3/012
random-square b40 seeds=0..7 nullV/rankC/axes: 0/0/- 0/0/- 0/0/- 0/0/- 0/0/- 0/0/- 0/0/- 0/0/-
literal n=17 c=1 s=722917 d=17; tested s=3 d=3
```
