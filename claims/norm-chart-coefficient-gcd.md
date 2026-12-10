---
id: norm-chart-coefficient-gcd
title: Low-degree norm charts either exhibit a coefficient gcd or rarely reach the revealing branch
kind: obstruction
status: proved
quantifier: "mixed unramified field and polynomial projective chart whose X-block norm vanishes identically mod N"
assumes: []
depends_on: []
superseded_by: null
tags: ["factoring","norm-forms","parametrization"]
---

Let $N=sr$ and let $r$ be inert in $K$. Write $(A(T),C(T))$ for polynomial projective coordinates of joint integer coefficient content one with $\operatorname{Nm} A=0\bmod N$ identically. Either their coefficients reveal a factor or the event that a defined point at uniform parameters modulo $s$ has primitive $A$-block nonzero modulo $s$ has probability at most $D/s$, for maximal coordinate degree $D$.

Over $\mathbb F_r(T)$ the norm is a field norm, so every coefficient of $A$ is divisible by $r$. Unless one exposes $r$, they are all divisible by $N$. A primitive normalization can then yield a nonzero $A$-block only if every projective coordinate first vanished at the parameter modulo $s$. One coordinate polynomial is nonzero modulo $s$ by content normalization, so use the polynomial root bound. Rational charts are covered after clearing denominators. For a norm-one chart $u=A/H$ with joint content one, $\operatorname{Nm}A=H^d$ shows that $H$ is not identically zero modulo $r$. Either its coefficient content gcd splits $N$ or an $s$-denominator requires a root of nonzero $H\bmod s$. With $H=1$ such a chart is constant since the coordinate polynomials have product one over a splitting field.

Only the stated charts and parameter distribution are bounded. [Source](../log/2026-12-09-cubic-norm-shell-descent.md#padding-an-explicit-rational-section-with-an-exact-gcd).
