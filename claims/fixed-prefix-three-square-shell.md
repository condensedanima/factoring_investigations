---
id: fixed-prefix-three-square-shell
title: Exact diagonal-shell sampling with a fixed number of coefficients and three free squares
kind: theorem
status: proved
quantifier: "each fixed prefix dimension s >= 0; arbitrary binary positive prefix coefficients, coordinate progressions and target"
assumes: [quadratic Dirichlet GRH]
depends_on: [unfactored-ternary-shell]
superseded_by: null
tags: [three-squares, quadratic-forms, fixed-dimension, sampling]
---

For fixed $s$, decide existence **deterministically and unconditionally** for
\[
 \sum_{i=1}^s a_i x_i^2+y_1^2+y_2^2+y_3^2=m,\qquad x_i\equiv r_i\pmod{q_i},\quad a_i,q_i>0.
\]
Under quadratic Dirichlet GRH there is also an exact uniform sampler, or a correct empty answer, in expected polynomial bit time. The coefficients and moduli are inputs, not constants. The exponent may depend on $s$. For unbounded $s$, [[three-square-slack-np-complete]] applies instead.

Here is the sampling and decision argument. Split each nonzero coordinate by sign, its 2-valuation $v$, and its odd part mod 4. Intersect with the specified linear progression. The magnitudes then form a ray $z+Qd$, $v_2(z)=v$, $2^{v+2}\mid Q$. Separate its first seven points into singletons; the tail starts at $d=7$. Also admit zero as a singleton when allowed. The resulting product cells number at most $(1+32L)^s$ for $L=1+\operatorname{bitlen}(2+m)$. Discard negative budget $M=m-$minimum energy and handle zero budget and singleton cells by the three-square criterion. Every feasible prefix occurs in exactly one cell.

On each mobile axis the energy change between indices $d,d'$ has exact valuation $h_i+v_2(d-d')$, $h_i=v_2(a_i)+v_2(Q)+v+1$, by factoring the difference of squares. Put $h=\min h_i$, $e=\min(h,v_2(M))$. Discard the cell if $e$ is even, $h\ge e+3$, and $M/2^e\equiv7\pmod8$: no residual is admissible. In any other mobile cell, allow each coordinate its own excess up to $M$, forming an exactly rankable product box $C$. Contract every offset beyond 7 by $t\mapsto\lfloor t/(2s)\rfloor$; convexity gives a residual at least $M/2$. On one axis attaining $h$, the eight inward choices give all residues mod $2^{h+3}$ compatible with the initial residue mod $2^h$. One produces an admissible residual $n'$ of valuation $e$: if $e=h$ choose odd part $1\bmod8$; otherwise the only fixed forbidden case is exactly the discard test. This move never lowers the residual and can leave the cell but not the original progression. Thus any retained box certifies **global** nonemptiness, regardless of GRH.

To sample let $u(n)$ remove all powers of four from a positive residual, and $u(0)=0$. Take the dyadic cap $A$ just above $2M/2^e$ in each mobile box or just above $\max(1,u(M))$ for a singleton (allow equality). The per-point raw ternary rate $p(A)$ at this cap has known ratios across cells by [[unfactored-ternary-shell]] with a common upper scale. Choose a box in proportion to $|C|/p(A)$, a uniform member, then apply one raw proposal at $u(n)$ and rescale; infeasible or forbidden prefixes restart. Every individual solution has exactly the same raw mass. To bound the retries, the contraction/inward map above has at most $1+8s(2s)^s$ preimages globally: specify the adjusted coordinate and step, recover its ray from its sign and odd part, then undo the contractions within its uniquely recovered cell. Its image has $u(n')\ge M/(2\,2^e)\ge A/8$. The ternary class count under the stated hypothesis gives $p(A)^{-1}\le L^{O(1)}r_3(n')$. Summing the bounded preimages proves $O_s(L^{O(1)})$ expected trials; enumerating the cells costs $L^{O(s+1)}$. Empty and zero shells, powers of four and nonmaximal quadratic orders require no factorization.

[Full proof, singleton cases and complexity](../log/2026-12-08-three-slack-transfer.md#sampling-with-a-fixed-number-of-prefix-coordinates). [Runnable sampler](../checks/three_slack_transfer.py), using the [ternary arithmetic kernel](../checks/ternary_class_sampler.py). In particular the theorem covers two arbitrary constrained axes with three free axes in dimension five; it does not handle the four simultaneously constrained axes in [[one-free-coordinate-shell-factors]].
