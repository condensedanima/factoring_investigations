---
id: norm-shell-hilbert90-first-exit
title: A primitive Hilbert 90 preimage with an informative denominator already has informative norm
kind: obstruction
status: proved
quantifier: "the setting of mixed-cyclic-norm-shell-collision"
assumes: []
depends_on: ["mixed-cyclic-norm-shell-collision"]
superseded_by: null
tags: ["factoring","Hilbert-90"]
---

For primitive integral $v$ in the period basis and $u=\sigma v/v$, one has $s\mid\operatorname{den}u$ iff $s\mid\operatorname{Nm}v$, iff $\gcd(N,\operatorname{Nm}v)=s$. At $r$ the inert valuation of $v$ is zero by primitivity. At $s$ the split valuations $e_i$ have minimum zero and those of $u$ are $e_{i-1}-e_i$. A negative difference exists iff some $e_i>0$. Conversely a given $u$ of norm one yields its primitive preimage by solving $\sigma v=uv$.

If $N^m u$ is integral, differences away from $N$ must be zero by telescoping. Invariant unramified contributions are absent by primitivity; the ramified ideal above $\ell$ may have exponent $0,\ldots,d-1$. With each drop at most $m$, walking backwards from a zero gives $\sum e_i\le md(d-1)/2$. Hence $|\operatorname{Nm}v|=\ell^a s^t$ with this bound on $t$. For fractional ideals the gcd of $[I+\sigma I:I]$ with $N$ detects nonconstant split valuations by componentwise minima. Products, inversion, conjugation, sums and intersections do not create a nonconstant vector at $s$ from constant ones.

[Source](../log/2026-12-09-cubic-norm-shell-descent.md#hilbert-90-gives-the-preimage-not-its-support); [check](../checks/cubic_norm_shell_descent.py).

Uses the mixed-field setup of [[mixed-cyclic-norm-shell-collision]].
