---
id: nested-quadric-frame-dimension-obstruction
title: The nested five-frame descent for quadrics needs quadratic dimension on generic tuples
kind: obstruction
status: proved
quantifier: "generic s-tuples of quadrics; the specific nested fifth-vector recursion of indefinite-compression-quadratic-hasse"
assumes: []
depends_on: ["indefinite-compression-quadratic-hasse"]
superseded_by: null
tags: ["quadrics","rational-points","incidence"]
---

If some $r$-dimensional space of combinations of a generic $s$-tuple of $n$-variable quadrics vanishes on a $k$-plane over the algebraic closure, necessarily $r\binom{k+1}{2}\le k(n-k)+r(s-r)$. For fixed planes on both sides, vanishing imposes independent linear conditions, while the two Grassmannians contribute the right-hand dimensions. If the inequality fails the projective incidence has proper closed image. This also gives rational smooth real-soluble examples outside the incidence: the real-soluble regular condition contains a nonempty Euclidean open set, using columns of a Vandermonde matrix weighted by reciprocal Lagrange denominators to exhibit a smooth system with point $(1,\ldots,1)$.

Along the fifth-vector child of the rational-frame recursion, after $t$ descents the $s-t$ surviving combinations vanish on an accumulated $4t$-plane: each set of four old vectors lies in the common radical of the next ambient space for the surviving equations, and each new five-frame has a nondegenerate pencil restriction, so its four prior directions are independent of the accumulated plane. The incidence condition with $k=4t$, $r=s-t$ gives $n\ge 2t(s-t)+4t+(s-t)/4$, of order $s^2$ at $t=\lfloor s/2\rfloor$. Real frame compression itself does not face this nested constraint. The bound is not a lower bound for rational point search by other methods.

[Source](../log/2026-12-06-singular-pencil-boundary-and-flag-obstruction.md#why-better-generic-rank-retention-cannot-make-the-old-rational-descent-linear).

The constrained branch is that of [[indefinite-compression-quadratic-hasse]].
