# Two rational pivot tiers below the common-base barrier

The public pivot need not remove all rational primes above the final base in one step. Let the first pivot leave primes up to a slightly larger bound. A second pivot removes these primes directly, trying several fields at a point only after the rational value passes. This gives a public budget below GNFS: with row exponent $A=.92$, the two pivot tiers cost at most $L_N[1/3,1.921+o(1)]$. The example leaves room for square certification and for a private/main row budget of $1.002$ at total coefficient $1.922$. The public construction alone does not establish a factoring bound. Its input is a supply of rows with a sealed root, not the unmarked dependencies of a multiple-polynomial NFS.

Write $H=(\log N)^{1/3}(\log\log N)^{2/3}$, $W=(\log N)^{2/3}(\log\log N)^{1/3}$ and $L[t]=\exp((t+o(1))H)$. All probabilistic transfers from [KeyBreak III](../papers/keybreak-multilevel.pdf) retain its Dirichlet GRH hypothesis (including RH). The input branch below is odd, has at least two distinct prime divisors and is $Y_0$-rough. As in III, a verified proper gcd during setup is already success.

## What the original public inequalities cost

[III, Definition 7.1 and Lemma 7.2, pp. 11–12](../papers/keybreak-multilevel.pdf#page=12) put $P=C-A$. The auxiliary terminal conditions alone give

$$2e\ge A+s,\qquad 3As\ge 2/d+de,\qquad s\le P.$$

Here and below $d$ in a coefficient formula is the constant multiplying $(\log N/\log\log N)^{1/3}$ in a field degree. Elimination yields $3AP\ge 2/d+dC/2\ge 2\sqrt C$. Hence $C\ge G=(64/9)^{1/3}=1.922999427\ldots$. This is the exact infimum of the *relaxed public terminal inequalities*: take $A=P=G/2$, $s=P$, $e=G/2$, $d_u=2/\sqrt G$. For the simultaneous main inequalities use $d_m=\sqrt{2/G}$, $a=1/2$ and $x$ with $a/x\le(2-\sqrt2)\sqrt G$. These equalities do not give a finite positive-margin schedule. III's Theorem 1.2 adds its two private completions and has the different coefficient $1.9431365\ldots$.

Even unequal bases do not suffice if each fixed-field search still receives only $P$. With rational bound $a_r\le A$, algebraic bound $b\le A$, parent coefficient at least $b$ and child at most $b$, the terminal estimate implies $3s\ge 1/(d a_r)+1/(d b)+d/2+ds/(2b)$. Replacing both bounds by $A$ recovers the inequality above. Prescribing the same pair $(p,s)$ as a root in a different field cannot cancel a previously selected ideal: the two parity coordinates belong to different field summands.

A different matrix bound would also matter. If $M$ is the public matrix and $T$ the private rows, their image modulo the public span has rank $\operatorname{rank}[M;T]-\operatorname{rank}M$. Bounding *this* quantity by $D$ suffices for the $8D$ marked-row argument. Counting arbitrary excess public rows gives no such bound: arbitrarily many public relations in the subspace orthogonal to a coordinate cannot span the lone private row with a one there. Our construction uses actual pivots instead of a conjecture about this rank.

## Public construction

Use these exact decimal constants; $x=.71$ matters here only in the auxiliary sampling-prime guard $d_f>2x$. The main rational primes can reach $L[R]$ with $R=1000$.

| parameter | value |
|---|---:|
| total cap $C$; row exponent $A$ | $1.922$; $.92$ |
| intermediate rational bound $U$; per-request allowance $c$ | $.934$; $1.001$ |
| ordinary auxiliary degree $d_h$; forked degree $d_l$ | $1.44$; $1.43$ |
| fork exponent $\eta$; forked algebraic cutoff $B=A-\eta$ | $.075$; $.845$ |

**Above $L[U]$.** For each demanded rational prime $L[U]<p\le L[R]$, use the fixed-field tree of [III, Apps. A.4, B–E](../papers/keybreak-multilevel.pdf#page=20). Keep its algebraic cutoff at $A$; allow its rational cofactors up to $U$. Its combined loss at a box $e$ with child cutoff $T'$ is

$$s_h=r_h+\frac{1/d_h+d_he}{3T'},\qquad r_h=\frac1{3d_h U}.$$

The limiting terminal condition for this search with allowance $P$ is $3AP\ge (1+A/U)/d_h+d_h C/2$, rather than $3AP\ge 2/d_h+d_h C/2$. For the actual, strictly ordered tree take the A.4 recurrence with $r_h$, allowance $c$, both reserves $10^{-5}$, and upward rounding to multiples of $10^{-7}$. The source has $T_0=468.6177195$, $e_0=734.8093648$. It pays *both* the prescribed $p$ and the incoming child in its mean: $2e_0-R-T_0-s_h>10^{-5}$. Twelve internal stages reach $A$; each satisfies $2e-T-s_h>10^{-5}$, $T>T'$, $e>T'$ and $s_h<c$. The [exact arithmetic check](../checks/pivot_escape_bound.py) includes every stage.

The rational population calculation uses the cofactor density at $U$ in place of $A$. The target is above $U$, so it occurs only once on the rational side. The GRH error terms in App. B are unchanged in form: all these prime and box logarithms are $O(H)$, $A>r_h$, and the source and internal absolute means have the strict margins just checked. The smallest $d_h^2e$ exceeds $1.99$, so the auxiliary scalar error $(18-15d_h^2 e)/(32d_h)$ in App. C.1 is negative throughout. The auxiliary Gaussian width still has $\log\sigma\asymp\sqrt{\log N}$, greater than $H(\log\log N)^k$ for each fixed $k$ and $o(W)$. The root-product and pair-kernel guards therefore hold throughout the finite list. Parent, cofactor and child exponents enter the fixed-source proof of App. D.3 through these densities and margins; its cancellation of $1/p$ is unchanged. A polynomial pool of ordinary fields supplies every demanded high prime as in III. The resulting pivots can have ordinary rational coordinates in $(L[A],L[U]]$, which the next step removes.

**Between $L[A]$ and $L[U]$.** Make $n=1+\lfloor\log_2 N\rfloor$ independent pools. In each pool sample one auxiliary rational environment $G(a,b)=Q a-r_0 b$ and $L[\eta]$ defining polynomials independently conditional on that environment, using III's auxiliary Gaussian law. All fields in this pool share the rational values. They have separate ideal, sign and probe coordinates. For a target $p$ with $u=\log p/H\in[A,U]$, put $e=(u+c)/2$, $V=L[e]$. Take the prescribed rational-source lattice in the usual $V$-box. Factor the rational value and retain points with $-G(a,b)=pv$, $v$ $L[A]$-smooth, with the original primitive-point and prime-denominator restrictions. For each retained point try the fields, asking for $|F(a,b)|$ *entirely* $L[B]$-smooth. There is no outgoing nonterminal ideal. Each successful lifted relation is a pivot with rational entry one at $p$ and zero at all other ordinary rational primes above $L[A]$.

It costs $L[c]$ to enumerate the raw lattice. Here $U<c$, so $e<c$; even a loop over the $O(V)$ denominators and the congruent numerators costs $O(V+V^2/p)$ times polynomial factors. Rounding the box to an integer power of two is harmless; one may set $\log_2 V=(\log_2 p+\log_2 L[c])/2+O(1)$ using the bit scales of App. A. The relative $o(1)$ in the exponents is uniform on this fixed closed interval. Rational and algebraic integers tested here have log size $O(W)$; complete smaller-input factorizations cost $L[o(1)]$ per visit under the induction of App. E.1, including rejected trials.

Here is the fixed-target supply argument; the large-mean concentration conclusion of III, Lemma C.1 would be insufficient by itself. Conditional on a rational-good environment for this $p$, the fixed-source estimate of App. B.1 gives $K=L[c-r]$ eligible rational points, $r=1/(3d_l A)=.2533698185\ldots$. Its error bracket contains $\rho^{-1}(p/V^2+1/M)$, which tends to zero since $c>r$ and $\log M\asymp W$. No incoming child is being prescribed. For one field let $Z$ be the number of these $K$ points with smooth norm. The pinned one-point law gives $L[-b(u)]$ per point, with

$$b(u)=\frac{1/d_l+d_l e}{3B},\qquad \mu=\mathbb E[Z\mid G]=L[c-r-b(u)].$$

In particular $c-r-b(u)<-.06$: usually **one field has no hit**. For distinct primitive points use [III, Lemma C.2](../papers/keybreak-multilevel.pdf#page=28) with $q=1$ and no band parent. Its upper bound is $L[o(1)]$ times the product of the point densities, uniformly in their determinant. To check its scalar guard, $\log X=(1/d_l+d_l e+o(1))W$, $m\vartheta\ll MV^3$, and the worst coefficient of the scalar error at $\epsilon=1/32$ is $(18-15d_l^2 e)/(32d_l)<0$; the minimum $d_l^2e$ exceeds $1.96$. The $y^{-C_R}$ radius costs $O(H)=o(W)$ in its log. The two-point kernel has scale $O(V^2)\operatorname{poly}(n)$ below the auxiliary Gaussian width. The cutoffs satisfy $\log y=BH$, $\log X/\log y\asymp(\log N/\log\log N)^{1/3}$; App. C.1's saddle point, endpoint, and finite-width errors apply here without imposing any extra root. Positive denominators and primitivity make proportional points identical. Thus

$$\mathbb E[Z^2\mid G]\le \mu+L[o(1)]\mu^2,\qquad
\Pr(Z>0\mid G)\ge \frac{\mu}{1+L[o(1)]\mu}.$$

The fields are independent conditional on $G$. At the largest target $b(U)=.8216274948\ldots$ and $c+\eta-r-b(U)>.001$. The conditional probability of a miss across a whole pool tends to zero. An unconditional pool therefore succeeds for each fixed $p$ with probability bounded below uniformly. Rejecting pools with more than $L[c-r+10^{-5}]$ rational points searched past the rational test does not change that bound; rational-good environments stay below this cap. Skip invalid fields as in III; the expected total number of setup rejections without a factor across all the $nL[\eta]$ fields is $o(1)$ by the $O(1/\sigma)$ estimate. Equivalently one can charge this as a single global exceptional event. A union bound $L[U](1-p_0)^n=o(1)$ over $p$ gives coverage before the demands are selected. Total algebraic tests for a fixed $p$ across the pools are at most $L[c-r+\eta+10^{-5}]<L[.823]$ in leading coefficient. The raw scan, not a separate rational test per field, pays the $L[c]$ charge.

This accounting is the useful part of Coppersmith's multiple-polynomial construction. [Lee–Venkatesan, Remarks 2.7, 4.4, 5.10 and 6.20](../papers/lee-venkatesan-rnfs.pdf#page=6) share the rational side and keep separate algebraic characters. Their unmarked output is a square congruence; their proper-factor theorem needs Conjecture 7.1 and Blum semiprimes. There is also a numerical reason not to cite the printed $\lambda$ inequality of Remark 2.7 as the pivot cost: at Remark 4.4's parameters the unamortized sum $\beta+r+b$ is $2.026916\ldots$, whereas $\beta+r+b-\eta=1.901883\ldots$. The work and the rare-field estimate above are for the prescribed target, independently of that discrepancy.

## Rank and square certification

Construct the upper pivots for all demanded primes above $L[U]$; add all lower primes they introduce to the original lower demands. Each tree has $L[o(1)]$ records, so $L[A]$ private rows require at most $L[A]$ pivots including this closure. Ordering the two pivot tiers gives a block triangular matrix on the demanded ordinary rational coordinates, with identity diagonal blocks. Elimination here is a proof of dimension, not an instruction to expand the reduced matrix. Keep the pivot rows themselves sparse for the marked solve.

In [III, App. F.2](../papers/keybreak-multilevel.pdf#page=34) count the good algebraic columns of a field using *its own* cutoff. The main and ordinary auxiliary fields contribute $\operatorname{poly}(n)L[A]$. The forked fields contribute $\operatorname{poly}(n)L[\eta+B]=L[A]$. The shared rational columns have exponent $A$; field-specific bad-prime, denominator and probe counts are polynomial per field. Amplify each field's uniformly successful probe table by $O(n)$ independent copies, appending their columns before the solve. A union bound over all fields now costs $o(1)$ in probability. Probe setup costs at most $L[\eta+d_l/3+o(1)]$ on the forked side. Each row touches only its participating fields, so its probe entries still number $L[o(1)]$ even though the field pool is large. The single sparse marked solve costs $L[2A]$. Even charging the one-field $L[2A]$ product-expansion and root-reconstruction bound separately for every forked field gives $L[2A+\eta]=L[1.915]$, below the cap. Multiply the verified field roots and rational corrections modulo $N$. Common $G$ within a pool does not identify the number fields.

Thus, conditional on a main-root routine producing $8D_0$ completed rows ($D_0=L[A]$ is the actual computable column bound) with the blind uniform CRT mark and the requisite time bound on *all* visits, III §5.2 gives a marked dependence with probability at least $7/8$ and its hidden-root gcd succeeds with probability $1-2^{1-\omega(N)}$. Numerically the missing private/main contract for this example is per-row allowance $C-A=1.002$, with strict reserves for recursion. The [one-coordinate cohort result](../claims/one-coordinate-cohort-factoring-descent.md) supplies a sealed root for its stated cohort; by itself it does not bound the cost of factoring its unknown coordinate at this allowance. No new all-input private-row transfer is asserted here.

The [separate private/main analysis, final interface](2026-12-06-one-root-optimization.md) now supplies this contract at the same $A=.92$, $x=.71$, $R=1000$. It reports private cost below $.921$ per row, low main cost below $.985$, and high algebraic recognition below $.957$; both degrees used here exceed its $2x=1.42$ sampling guard. Taken together, the two research notes give a candidate $1.922$ all-input verified-divisor proof under Dirichlet GRH. The private law and its cost bounds have not been independently audited in this note.

## Exact infimum of the two-tier terminal relaxation

This optimization omits the private cost, high main recognition, the preliminary procedure, and any separately imposed field-degree or reconstruction guards. It is an infimum of the following inequalities, *not* the runtime coefficient of a factoring theorem. Write $P=C-A$, $0<A\le C/2$, $U\ge A$. Allow the upper auxiliary degree to vary, so its terminal condition is $3AP\ge\sqrt{2C(1+A/U)}$. In the lower tier use box $e=(u+P)/2$, $B=A-\eta>0$, $r=1/(3dA)\le P$, $0\le\eta\le r$. The remaining inequality is

$$3B(P-r+\eta)\ge 1/d+d(U+P)/2.$$

The exact infimum in this model is

$$C_t=\left(\frac{142+13\sqrt{13}}{27}\right)^{1/3}=1.912499804137\ldots.$$

Its cube is the mean of $G^3$ and the cubed Coppersmith congruence coefficient $(92+26\sqrt{13})/27$.

For the derivation set $y_*=(4-\sqrt{13})/3$, $f(y)=y(1-4y+y^2)$, $v=16f(y_*)\in(1,1.04)$. At $A=P=C/2$, $U=vA$, put $y=r/C$. Optimizing the left side of the lower-tier inequality over $B$ gives $3(C-r)^2/4$ at $B=(C-r)/2$, i.e. $\eta=r/2$. Substitution of $d=2/(3y C^2)$ then gives $C^3\ge 2(v+1)/(9f(y))$. Here $f(y_*)$ is the maximum on $[0,1/2]$, by differentiation. The upper tier requires $C^3\ge 32(1+1/v)/9$. The chosen $v$ equates these bounds; the resulting cube is $C_t^3$. The critical values are $A=.9562499021\ldots$, $U=.9884553573\ldots$, $\eta=.1257305181\ldots$, $d=1.3862343011\ldots$.

It remains to justify the choice $A=C/2$ in that calculation. Any smaller feasible $C$ remains strictly feasible in the terminal tests when capped at $C_t$: increasing $P$ gives strict slack in the low test since its feasibility forces $d<6B$, and $(C-A)/\sqrt C$ increases. At this cap the upper test and $AP\le C^2/4$ force $U/A\ge v$. Fix the low degree $d$ and let

$$L(A)=\tfrac34(C-r)^2-1/d-\tfrac d2(C+(v-1)A).$$

The low test requires $L(A)\ge0$ since $B(C-r-B)\le(C-r)^2/4$. It also gives $d\le3C/2<3$. For $A'$ increasing from $A$ to $C/2$, the product $A'(C-A')$ is increasing, hence $r(A')=1/(3dA')\le C-A'$. Now $L'(A')=(C-r(A'))/(2dA'^2)-d(v-1)/2>0$, as $d^2 A'(v-1)<9\cdot1\cdot.04<1$. Thus the relaxed low inequality is easiest at $C/2$, where the preceding maximum of $f$ forbids strict slack at $C=C_t$. Equality is attained in the relaxed model by the displayed parameters; finite search margins require moving off the endpoint.

[Reproducible certificate](../checks/pivot_escape_bound.py), run with Python 3.14.8. It uses fractions and integer comparisons only. The probability estimates and the marked-rank argument do not come from that calculation.
