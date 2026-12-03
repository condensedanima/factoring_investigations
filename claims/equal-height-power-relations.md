---
id: equal-height-power-relations
title: Higher power relations test a character lift at equal local 2-adic heights
kind: lemma
status: proved
quantifier: "all products N = pq of distinct odd primes with v2(p-1) = v2(q-1); all k = 2^h, h >= 1; all supplied k-th power relations of units"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, character-lifts, power-relations]
---

Let $x_i^k=\prod_j a_j^{A_{ij}}\pmod N$, with $k=2^h$, all entries units, and $b_j,c_i\in\{0,1\}$ the Jacobi bits of $a_j,x_i$. In deterministic time polynomial in the binary input size (in particular in $h$, not $2^h$), test consistency of

$$z\equiv b\pmod2,\qquad Az\equiv k c\pmod{2k}.$$

If inconsistent, the relations yield a factor of $N$ whenever $v_2(p-1)=v_2(q-1)$. Consistency rules out precisely the Jacobi-negative $k$-th roots of unity supplied by dependencies of these rows, not all ways to factor. The equal-height promise is used only in extracting the factor.

**Find a witness.** The integer vector $s=(kc-Ab)/2$ exists because each row evaluates to a $k$-th power. Substituting $z=b+2v$ gives $Av=s\pmod k$. If this has no solution, Smith reduction gives a $t$ with $A^Tt=0\pmod k$ but $s^Tt\ne0\pmod k$: for a failed diagonal equation $a y=s'_i\pmod k$, multiply its row by $k/\gcd(a,k)$ and undo the row transformation (a zero row is allowed). Conversely such a $t$ rules out a solution. For any dependency $t$ take integer representatives and form

$$w=\prod_i x_i^{t_i}\prod_j a_j^{-(A^Tt)_j/k}.$$

It satisfies $w^k=1$. Its Jacobi bit $\epsilon$ satisfies $s^Tt=(k/2)(c^Tt-b^TA^Tt/k)\equiv(k/2)\epsilon\pmod k$. Thus every inconsistency supplies $\epsilon=1$, and every such dependency causes inconsistency.

**Extract a factor.** Write $e=v_2(p-1)=v_2(q-1)$. The two local orders of $w$ are powers of 2. Since exactly one local residue is a nonsquare, its order is $2^e$ in that cyclic local group; the square at the other prime has order at most $2^{e-1}$. Repeatedly square $w$ to its last nonidentity power before reaching 1. Its signs differ, giving a proper gcd. This uses at most $h$ squarings and does not need $e$ as input.

One may take $h=\lceil\log_2 N\rceil$ so that the height choice itself is no obstacle. A violated-row search, if constructible on a fixed $d$-base list, needs at most $dh+1$ rounds: each consistent new linear constraint excluding the chosen solution at least halves the size of the affine solution set in $(\mathbb Z/k)^d$. The cost not bounded here is **producing the violated row**. In particular, replacing each ordinary square equation by its $(k/2)$-th power changes the exponent matrix to $(k/2)A$. Its dependencies still give exactly the old order-at-most-two words. On $p,q\equiv1\pmod4$ those all have Jacobi $+1$; manufacturing a large $k$ this way cannot help. Compare the sharper iff criterion for actual mixed square roots on Blum semiprimes in [[blum-square-relations-rank]] ([note](blum-square-relations-rank.md)).