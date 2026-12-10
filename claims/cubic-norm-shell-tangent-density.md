---
id: cubic-norm-shell-tangent-density
title: The bounded cubic tangent pencil at exponent one covers a vanishing fraction of balanced inputs
kind: obstruction
status: proved
quantifier: "balanced semiprimes in [X,2X] and cubic prime-conductor fields with ell and cutoff at most (log X)^C for fixed C"
assumes: []
depends_on: ["mixed-cyclic-norm-shell-collision"]
superseded_by: null
tags: ["factoring","norm-forms","cubic-geometry"]
---

For $\operatorname{Nm}u=1$, the tangent at 1 returns $u=h^3/\operatorname{Nm}h$ for a primitive trace-zero direction $h\ne0$. Factor $\operatorname{Nm}(1+th)-1=t^2(S_2(h)+t\operatorname{Nm}h)$ and use the characteristic equation of $h$. At an unramified split prime, trace zero and primitivity forbid two zero components. A positive valuation therefore occurs in exactly one component, and the quotient has denominator exponent equal to that valuation. At inert primes the norm of $h$ is a unit; the possible exponent at the only ramified prime $\ell$ cancels in the quotient. Thus a successful tangent witness at $m=1$ has $|\operatorname{Nm}h|=\ell^a s$ with $0\le a<3$; the input already has revealing norm gcd.

If $|\tau u|\le B$, then $|\tau h|^3\le2B\ell^2X$. The trace-zero lattice has Euclidean separation at least $\sqrt3$ by the norm of a nonzero difference and AM–GM. Each conductor yields at most $O(1+(B\ell^2X)^{2/3})$ directions, and each admissible norm determines $s$. Counting the other prime and dividing by the number of balanced semiprimes gives coverage at most $X^{-1/3+o(1)}$. This is specific to $m=1$. The related secant first-exit test follows from the second root $-S_2(h)/\operatorname{Nm}h-t_0$ after scaling a pair integral and unit over $N$ to $(1,1+t_0h)$: a new $s$-denominator again needs a revealing input norm.

[Source](../log/2026-12-09-cubic-norm-shell-descent.md#the-tangent-section-and-its-denominators); [check](../checks/cubic_norm_shell_descent.py).

Uses the bounded-shell setup of [[mixed-cyclic-norm-shell-collision]].
