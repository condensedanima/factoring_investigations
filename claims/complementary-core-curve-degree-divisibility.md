---
id: complementary-core-curve-degree-divisibility
title: Every rational curve in the six-variable complementary core has degree divisible by three, and prime-to-3 points factor
kind: obstruction
status: proved
quantifier: "six-variable core D: Nm_K(X) = N Nm_L(Y) for disjoint-ramification complementary cyclic cubics K, L"
assumes: []
depends_on: ["complementary-norm-valuation-lock"]
superseded_by: null
tags: ["cubic-hypersurfaces","curves","norm-forms","factoring"]
---

Let $D\subset\mathbb P^5$ be the six-variable complementary norm-ratio fourfold $\operatorname{Nm}_K(X)=N\operatorname{Nm}_L(Y)$ of [[complementary-norm-valuation-lock]].
1. **Curve-degree divisibility:** For every smooth projective geometrically integral $\mathbb Q$-curve $C$ and nonconstant $\mathbb Q$-morphism $f:C\to D$, $3\mid\deg(f^*\mathcal O(1))$. In particular $D$ contains no $\mathbb Q$-line and no geometrically integral plane $\mathbb Q$-conic (even anisotropic). The bound is sharp: from a point $(A,B)$, multiplying $A$ by $\sigma(u+v\theta)/(u+v\theta)$ and clearing $\operatorname{Nm}_K(u+v\theta)$ gives a basepoint-free degree-3 curve.
2. **Prime-to-3 closed points factor:** Any $E$-rational point on $D$ over a supplied field $E/\mathbb Q$ of degree $d$ prime to $3$ (even ramified at $N$) factors $N$ deterministically via $m'=\operatorname{Nm}_{E/\mathbb Q}(\operatorname{Nm}_{KE/E}(X))$, which is a rational norm from $K$ and $N^d$ times a rational norm from $L$, hence has $(v_r(m'),v_s(m'))\equiv(0,d)\pmod 3$.
3. **Quaternary linear sections:** For any integral quaternary linear section $x=Tz$ of $F$ where $T_X$ has rank $3$ at both $r,s$ and $(T_X;T_Y)$ has rank $4$ at $s$, let $c\in\mathbb Z^4$ be the signed maximal minors of $T_X$. Local $r$-solubility forces $r\mid\operatorname{Nm}_L(T_Y c)$ while inertness at $s$ gives $s\nmid\operatorname{Nm}_L(T_Y c)$, so $\gcd(N,\operatorname{Nm}_L(T_Y c))=r$ directly from the section matrix.

For (1), the common norm $\operatorname{Nm}_K(X)=N\operatorname{Nm}_L(Y)$ defines a nonzero section $s\in H^0(C,f^*\mathcal O(3))$ because $K\otimes\mathbb Q(C)$ and $L\otimes\mathbb Q(C)$ are fields (as $C$ is geometrically integral). At any closed zero $P\in C$ of $s$, the residue field $k(P)$ must contain $K$ or $L$, else both norms stay anisotropic and all six coordinates vanish. If $k(P)\supseteq KL$, then $9\mid[k(P):\mathbb Q]=\deg P$. If $k(P)$ contains exactly one (say $K$), then $3\mid\deg P$ while $L\otimes k(P)$ remains a field, forcing $3\mid v_P(s)$. Hence every summand $v_P(s)\deg P$ of $3\deg(f^*\mathcal O(1))$ is divisible by $9$.

[Full proof](../log/2026-12-09-nine-var-smooth-cubic-points.md#what-a-norm-torus-slice-would-have-to-produce); [checks](../checks/nine_var_smooth_cubic_points.py).
