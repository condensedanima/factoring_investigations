---
id: crt-one-range-rectangle-obstruction
title: Enforcing one factor range in CRT multiplication forces exponential rectangle-cover number across balanced cuts
kind: obstruction
status: proved
quantifier: "squarefree small-prime moduli Q=prod p_i > N with log Q = Theta(n), max log p_i = o(n), factor interval I of length H=2^{Omega(n)}<=sqrt(Q), and any subcubic contraction tree over prime blocks"
assumes: []
depends_on: ["pinned-multiplication-low-bit-rank"]
superseded_by: null
tags: ["CRT","communication-complexity","tensor-networks","nonemptiness"]
---

In a CRT multiplication network with $b_i\equiv N/a_i\pmod{p_i}$ across small coprime primes $\prod p_i=Q>N$, the modular constraints are completely local across primes, moving all global coupling into the two range tests $a\in I$, $b\in J_1$ (on dyadic rectangles $I=[A,B_1]$ with $B_1<2A$, where $Q>N$ makes $ab\equiv N\pmod Q$ exact). Enforcing the modular predicates together with **only one** range $a\in I$ produces a Boolean relation whose matrix across any prime-block partition $Q=UV$ with $U\le V$ and $H\le V$ has ordinary rank over every field, nonnegative rank, and **Boolean rectangle-cover number** all equal to $r_I=\#\{a\bmod U: a\in I,\gcd(a,Q)=1\}$.

Indeed, since $H\le V$, distinct units $a\in I$ have distinct residues modulo $V$, so nonempty rows of the cut matrix have pairwise disjoint column supports; no all-ones rectangle can cover entries from two distinct rows. On any subcubic tree over the prime blocks, taking a weighted centroid with weights $\log p_i$ yields a cut with $Q^{1/3}\le U\le\sqrt Q\le V$. Inclusion-exclusion counts $H\varphi(Q)/Q+O(2^t)$ units in $I$ with $t=O(n/\log n)$ and $\varphi(Q)/Q\ge 1/(t+1)$, and each row contains at most $\lceil H/U\rceil$ integers, forcing $r_I\gg\min(H,U)/(t+1)=2^{\Omega(n)}$. This obstructs even **nonemptiness** (not just counting) through any contraction that forms the one-range intermediate, extending the linear low-bit cut in [[pinned-multiplication-low-bit-rank]]. Meanwhile, replacing the linear-degree raw range gate by a balanced binary CRT reconstruction tree to satisfy Theorem D.1's degree cap uses $O(n\log n)$ edges rather than $O(n)$. Jointly processing both ranges without forming the one-range intermediate remains open.

[Full proof and dyadic-rectangle details](../log/2026-12-09-nonlinear-mul-tensor-contraction.md#crt-multiplication-an-exact-network-and-the-cost-of-size-tests); [finite checks](../checks/nonlinear_mul_tensor_contraction.py).
