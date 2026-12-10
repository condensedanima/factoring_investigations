---
id: cubic-strict-minimization-factoring
title: Strict local cubic minimization with returned lattice substitution is factoring-equivalent in 6, 8, and 9 variables
kind: theorem
status: proved
quantifier: "complementary norm-block cubics of smooth-cubic-point-search-factoring and complementary-norm-valuation-lock in n=6, 8, and 9 variables"
assumes: []
depends_on: ["smooth-cubic-point-search-factoring","complementary-norm-valuation-lock"]
superseded_by: null
tags: ["cubic-hypersurfaces","minimization","factoring"]
---

Let $F$ be the six-variable core $\operatorname{Nm}_K(X)-N\operatorname{Nm}_L(Y)$ or its smooth eight- or nine-variable completion $F=\operatorname{Nm}_K(X)-N\operatorname{Nm}_L(Y)-N^2\operatorname{Nm}_L(Z)+N^3 H$ from [[smooth-cubic-point-search-factoring]] and [[complementary-norm-valuation-lock]]. Suppose an integral nonsingular lattice substitution $T\in M_n(\mathbb Z)$ and integer scalar $D>0$ keep $F(Tx)/D$ integral and achieve a strict invariant-valuation decrease at at least one prime $p\mid N$, namely
$$3v_p(\det T) < n v_p(D).$$
Then the row-block integer contents of $T_X,T_Y$ (and $T_Z$ for $n=8,9$) together with $D$ expose a factor of $N$ deterministically via gcd (after stripping maximal whole powers of $N$). Conversely, given the factors $r,s$, strict moves exist at both primes and are computable in randomized polynomial bit time.

If the contents of $T_X,T_Y,T_Z$ and $D$ had equal valuations $a,b,c,k$ at both $r$ and $s$, the three exponents $3a,1+3b,2+3c$ are distinct modulo $3$ and have a unique strict minimum $l$. At the prime where the minimizing block is inert, picking a column of its scaled submatrix nonzero mod that prime makes that block's norm attain exact valuation $l$, while all other norm blocks and $N^3 H(Tx)$ (valuation at least $3+3\min(a,b,c)>l$) have strictly larger valuation. Integrality of $F(Tx)/D$ therefore forces $k\le l$, i.e. $a\ge\lceil k/3\rceil$, $b\ge\lceil(k-1)/3\rceil$, and (for $n=8,9$) $c\ge\lceil(k-2)/3\rceil$. For $n=9$, the identity $\lceil k/3\rceil+\lceil(k-1)/3\rceil+\lceil(k-2)/3\rceil=k$ gives $v_p(\det T)\ge 3(a+b+c)\ge 3k$, ruling out $3v_p(\det T)<9k$. For $n=8$, $v_p(\det T)\ge 3a+3b+2c\ge\lceil 8k/3\rceil$, ruling out $3v_p(\det T)<8k$. For $n=6$, $v_p(\det T)\ge 3a+3b\ge 2k$, ruling out $3v_p(\det T)<6k$.

Conversely, restricting one split linear factor of $X$ to multiples of $s$ gives $(v_s(\det T),v_s(D))=(1,1)$ in all three dimensions; at $r$, restricting $X\mapsto rX'$ and one split $Y$-factor to multiples of $r$ (or $r^2$ in $n=6$) gives $(4,2)$ in $n=8,9$ and $(5,3)$ in $n=6$, all strictly satisfying $3v_p(\det T)<n v_p(D)$. For the core, $\det\operatorname{Hess}(U-NV)=-4N^3\Delta_K\Delta_L U(X)V(Y)$ also reduces Hessian-determinant gcds to public norm gcds.

[Full proof](../log/2026-12-09-nine-var-smooth-cubic-points.md#integral-minimization-in-6-8-and-9-variables); [lattice checks](../checks/nine_var_smooth_cubic_points.py).
