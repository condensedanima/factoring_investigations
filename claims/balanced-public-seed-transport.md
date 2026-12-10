---
id: balanced-public-seed-transport
title: A product of two unknown primes can address sparse local witnesses
kind: lemma
status: audited
quantifier: "every sufficiently large X and every collection of subsets of the residue fields"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, extractors, balanced-semiprimes]
---

For $X<p<2X$ prime, let $S_p\subseteq\{0,\ldots,p-1\}$ be arbitrary. Fix an interval $I\subseteq[X,2X]$ of length at least $cX$ and a set $Q$ of at least $cX/\log X$ primes in it, for a fixed $c>0$. There is a uniform deterministic polynomial-time list $J(N)$ of integers, computed from $N$ alone. Among products $N=pq$ with $q\in Q$, $q\ne p$, at least
\[
 \frac{\sum_p|S_p|-X^{11/8+o(1)}}{(\log X)^{O(1)}}
\]
distinct products have some $j\in J(N)$ with $j\bmod p\in S_p$. The sets, prime factors, scale, and interval are not inputs. The numerator need not be positive. This is a statement about incidence counts, not a hitting set for every product.

**Public menu.** Try $Y=2^s$ with $\sqrt N/4\le Y\le4\sqrt N$. The proof uses $Y=2^{\lceil\log_2X\rceil}$. Fix the first eight primes $l_i$, put $L_i$ equal to the least power of $l_i$ at least $4Y^{1/8}$, and put $L=\prod_iL_i$, $G_i=(\mathbb Z/L_i)^\times$, $g_i=|G_i|$, $G=\prod_iG_i$. Ceilings can use eighth powers of integers. Both $L,|G|\asymp X$ with fixed constants; $|G|>2X$ since $g_i\ge L_i/2$. In particular $p\mapsto p\bmod L$ and $q\mapsto q\bmod L$ are injective. Nonunit inputs at the fixed primes are handled by trial division. Rank a tuple in mixed radix, using the increasing order of unit representatives in each coordinate: rank $h$ unpacks to $l_i\lfloor h/(l_i-1)\rfloor+(h\bmod(l_i-1))+1$. This gives a public encoding of *every* $0\le j<p$ by a unit tuple of rank $j$, not just of integers prime to $L$.

At coordinate $i$ use $t=\lceil\log_2g_i\rceil$, $m=\lfloor\log_2|G_{-i}|\rfloor$ and an explicit extractor on $m$ bits of min-entropy $2t$, error $s^{-3}$ and output truncated to $t$ bits. [Guruswami–Umans–Vadhan, Theorem 1.2](https://www.cs.cmu.edu/~venkatg/pubs/papers/cond-ext-ccc08.pdf#page=4) with $\alpha=1/2$ has these parameters, $O(\log s)$ seed bits, and polynomial evaluation time; the stated lower limit on the error is satisfied. Bounded scales can be handled directly. For each seed $d$, hash $R_{-i}$ by reducing its rank modulo $2^m$, applying the extractor with $d$, reducing the output modulo $g_i$ and unranking it in $G_i$; denote the resulting unit by $H_{i,d}(R_{-i})$. A shear multiplies $R_i$ by this unit and does not change the other coordinates. For every sequence of eight seeds, compute the *inverse* of the eight successive shears on $N\bmod L$ (reverse order, divide by the units), and output the resulting tuple's integer rank. There are $s^{O(1)}$ entries.

**Hitting calculation.** For any $B\subseteq G_i$ of density $\gg1/s$, fewer than $2^{2t}$ binary strings of length $m$ can miss $B$ at *all* seeds. Otherwise the uniform source on $2^{2t}$ missed strings has the required min-entropy, yet its outputs avoid the inverse image of $B$, of density at least $|B|/(2g_i)>s^{-3}$ among $t$-bit strings. Reduction modulo $2^m$ has multiplicity at most two. For uniform $R_{-i}$ the miss probability is therefore $\le2^{2t+1}/|G_{-i}|=X^{-5/8+o(1)}$. The bound holds for every multiplicative translate of $B$.

Let $A=Q\bmod L\subseteq G$, density $\delta\gg1/s$. Starting with the leaves $A$ of the coordinate prefix tree, declare a prefix live if at least a $\delta/16$ fraction of its children are live. The empty prefix is live: removing leaves first lost at each of the eight prunings costs at most $(\delta/16)|G|$ per level. Now take independent uniform $P,R\in G$. For each *fixed* partial path of shear seeds, the current $R'$ is uniform since the path is a permutation, and $U=P^{-1}R'$ is uniform independent of $R'$. Conditional on $U_1,\ldots,U_i$, if its prefix of length $i-1$ is live, the allowable multipliers of $U_i$ form a fixed set of density at least $\delta/16$. The other coordinates of $R'$ remain uniform. Failure to extend this path at step $i$ thus has probability at most $X^{-5/8+o(1)}$. Union-bound over *all fixed* partial paths and steps before choosing any successful path. Except on $X^{11/8+o(1)}$ pairs $(P,R)$, one can reach a leaf with $P^{-1} f(R)\in A$, where $f$ is a full sequence of shears. This argument does not condition a uniform seed on an adaptively chosen path.

Restrict now to $P=p\bmod L$, $R=\operatorname{unrank}(j)$, $j\in S_p$. For each surviving pair choose one leaf $q$: then $f(R)=pq\bmod L$, so the menu contains $j$ as an integer. A fixed ordered pair $(p,q)$ accounts for at most the menu size many $j$; a product has at most two orderings. The diagonal costs at most $O(X)(\log X)^{O(1)}$ incidences. This proves the count. [Small arithmetic controls for the shear and an alternative walk sampler](../checks/balanced_seed_transport.py); finite fields of sampled curves need not be related to the public moduli $L_i$.
