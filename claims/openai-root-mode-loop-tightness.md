---
id: openai-root-mode-loop-tightness
title: OpenAI Appendix D root mode enumeration is tight on Shunia multiplication graphs and admits an exact 2-adic Smith limit
kind: obstruction
status: proved
quantifier: "Shunia subdivided multiplication networks of bit length n, OpenAI Appendix D Theorem D.1 root schedule, and linear crossing-tile basis changes over Z_(2)"
assumes: []
depends_on: []
superseded_by: null
tags: ["tensor-networks","subexponential-factoring","2-adic-Smith"]
---

On any $s$-edge bipartite network with $M=\Theta(s)$ edges (including Shunia's subdivided Akshima multiplication networks for factoring), the published root loop of [OpenAI, Appendix D, eq. (D.14)](../papers/openai-eth.pdf#page=62) enumerates $2^{\Theta(s/\sqrt{\log s})}$ admissible mode tuples regardless of predicate values, even when only one output bit is needed. Moreover, any wire-complementation equivalence class of an individually satisfiable network (including unsatisfiable divisor prefixes of Akshima's gadget) admits an equivalent presentation attaining the maximum interpolation degree $M(2L-1)$ in (D.8).

For the root loop at a retained odd node ($i=0,D=L$), the D.3 load-balancing bound leaves at most $o(M/L)$ damaged packets, yielding $\Theta(M/L)$ completely filled packets with unequal group symbols at coordinate 0. In one crossing tile per such packet, selecting any subset of the first $K=\lfloor L/(8\sqrt u)\rfloor$ positive weights with exponents in $\{0,1\}$ has total weight at most $(3M/L)K(K+1)/2<p_t$ (since $p_t\ge 24ML/u$), producing $2^{\Omega((M/L)K)}=2^{\Omega(M/\sqrt u)}$ tuples ($u=\Theta(\log s)$), matching (D.15). For degree attainment, complementing wires that are zero on one tuple of locally valid assignments makes the all-ones assignment witness a nonzero leading coefficient $\pm 2^m C'(0)^{-M}\sum_{B'(X)=1}\prod_P(\sum_{y\in P}X_y)^{m_P}$ with no sign cancellation.

Replacing power modes on a length-$d_0$ crossing tile by finite Newton differences $\sum_j\binom{j}{b}X_{y_0+H'j}$ ($0\le b<d_0$, $H'=2^{i+1}$) is exact with coefficient $\gamma(H')^b b!/\prod_{m=0}^b(\delta-H'm)$, truncating live modes to $d_0$ at arbitrary precision. Over the local ring at 2, the exact Smith valuations of a completely filled crossing Cauchy block are $e_j=c+2j(i+1-v)+2v_2(j!)$ ($0\le j<d_0$, $v=v_2(\delta)\le i$, $c=v_2(\gamma)-v$), proved by dividing out $2^v$ and factoring the Cauchy minors' Vandermondes in the falling-factorial basis. Since $K\ll d_0$, linear basis changes within crossing tiles do not break the $2^{\Omega(M/\sqrt u)}$ weight-budget order. This bounds the literal tuple enumeration and linear crossing-tile modes, not an implicit summation avoiding enumeration.

[Proof, citations, and 20-edge prototype data](../log/2026-12-09-nonlinear-mul-tensor-contraction.md#tight-enumeration-cost-for-the-published-root-schedule-proof); [script](../checks/nonlinear_mul_tensor_contraction.py).
