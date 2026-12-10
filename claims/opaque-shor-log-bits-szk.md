---
id: opaque-shor-log-bits-szk
title: Exact cyclic discrete-log bits are in SZK from Shor's two-input labels
kind: theorem
status: proved
quantifier: "every circuit hiding x+s*y modulo an unknown r<=M on the stated box, including nonunits s and r=1"
assumes: []
depends_on: [opaque-shor-period-bits-szk]
superseded_by: null
tags: [discrete-logarithm, hidden-subgroup, phase-estimation, statistical-zero-knowledge, Shor]
---

Suppose an input circuit on $0\le x\le2C$, $0\le y\le 2^J$, where $C$ is as in [[opaque-shor-period-bits-szk]] and $J=\lceil\log_2(8M)\rceil$, returns a deterministic opaque label $F(x,y)$. Two outputs agree exactly when $x+sy\pmod r$ agrees, for unknown $0\le s<r\le M$. **Any uniform NC¹ predicate of $(r,s)$, in particular each bit of either, reduces to a single promised Statistical Difference pair.** No operations on the labels, verifier for guessed logarithms, supplied order, or number-theoretic hypotheses are needed. A single hidden shift with only $y=0,1$ is *not* this input model.

Use $F(x,0)$ to recover $r$ and guard the scales $P$ as in [[opaque-shor-period-bits-szk]]. Its Boolean decoder can expose the recovered $r$ internally (all accepted rows give the same value). For the small-period branch scan $F(x,0)$ against $F(0,1)$ for $0\le x<r$. All the following tests are generated at once for every large-period scale. Set $h=\lfloor P/16\rfloor$, $B=128$. For $j=0,\ldots,J$ and $a=0,\ldots,B-1$, compare the fair branch of two uniform intervals with labels $F(Z,2^j)$ and $F(Z+\operatorname{nint}(aP/B),0)$, $0\le Z<h$. At a retained scale, $2h\le r$, so information is exactly $\min(1,\operatorname{dist}(2^j s-\operatorname{nint}(aP/B),r\mathbb Z)/h)$. Use the same $[1/3,2/3]$ information threshold, counting these rows in its dither budget.

Write $\theta=s/r$. At every $j$ a nearest center to $2^j\theta\bmod1$ on the circular $B$-grid is within $1/(2B)$; the relative scale and integer-rounding errors contribute at most $2\beta+1/(2r)$. The distance is then less than $h/(3r)$, so at least one center is declared close. Conversely, **any** center declared close yields $b_j=a/B$ such that $\|2^j\theta-b_j\|_{\mathbb R/\mathbb Z}<1/8$, since $h/r+2\beta+1/(2r)<1/8$. Pick the least-index close center in parallel; no consistency or preferred tie break between levels is needed.

Here is the phase unwrapping, including crossing 0 and the last bit. Let $u_j$ be the unique integer with $e_j=2^j\theta-b_j-u_j$ of magnitude $<1/8$. Then
\[
 m_j=\operatorname{nint}(2b_j-b_{j+1})=u_{j+1}-2u_j
\]
since the discrepancy is at most $2|e_j|+|e_{j+1}|<3/8$. Hence modulo one,
\[
 \theta = \sum_{j=0}^{J-1}2^{-j-1}m_j +2^{-J}b_J+2^{-J}e_J .
\]
The error after dropping the last term is $<2^{-J}/8$. Multiply the explicit dyadic sum by the recovered $r$, round to the nearest integer, and reduce modulo $r$: the answer is $s$. Weighted sums, product, modular reduction and comparisons have uniform NC¹ circuits; in particular this is **not** a serial adaptive phase-estimation oracle. All accepted scales and all allowed center choices give the same result. Compile all interval comparisons with the same good-seed construction as in the dependency. The claim concerns decision bits in SZK; the search function is computable with parallel access to those decision bits, not in BPP by this argument.

For example, $F(x,y)=g^x b^y$ in an efficiently presented finite group with unique element encodings and $b\in\langle g\rangle$ has $s=\log_g b$ in $[0,\operatorname{ord}(g))$. Outside that membership promise one can also guard membership: compare $g^Z$ to $g^Z b$ for $Z$ uniform on $[0,2^{\lceil\log_2(100M)\rceil})$. Distinct cosets give disjoint outputs; if $b$ is in the subgroup, both distributions are within $r/(4\cdot100M)$ of its uniform law. This adds a promised statistical comparison; no modular division by the unknown order is involved. The earlier SZK results for [triviality or a multiplicative size gap](https://eccc.weizmann.ac.il/report/2018/193/download/) and for [triviality with noninteractive perfect proofs](https://sol.sbc.org.br/index.php/etc/article/download/24750/24571) address different predicates. No priority claim is made here.

[Literal label-window and adversarial phase-rounding controls](../checks/opaque_shor_log.py).
