---
id: two-quadric-radical-fifth-direction
title: A marked pencil radical lowers point search to an indefinite quinary form
kind: theorem
status: proved
quantifier: "smooth real-soluble rational pairs with a rational corank-one member whose regular quotient has a constructible rational null four-plane"
assumes: []
depends_on: ["unconditional-five-variable-isotropy","smooth-diagonal-quadric-systems-factoring"]
superseded_by: null
tags: ["quadrics","rational-points","Witt-index"]
---

For fixed dimension, if a rational corank-one member $A$ of the pencil and a rational null four-plane of its regular quotient are supplied or computable in polynomial bit time, a smooth real-soluble pair $(A,B)$ has an unconditional Las Vegas polynomial-bit-time point algorithm. In particular this works in nine variables with $A=H^4\perp0$ fixed, whereas the same fixed $H^4$ in eight variables is factoring-hard by [[smooth-diagonal-quadric-systems-factoring]] (its split member has explicit hyperbolic pairs, hence can be normalized to the fixed matrix).

Let $r$ span the radical and $c=B(r,r)\ne0$ by smoothness. On $M=r^{\perp_B}$ split the pair as $0\perp A_0$, $\langle c\rangle\perp B_0$. At a real common point $tr+u$, if $t=0$, the smooth real locus has a curve tangent to $r$ because both derivatives vanish in that direction; move slightly to get $t\ne0$. This yields an $A_0$-null $u$ with $cB_0(u)<0$. By Witt extension move the marked null four-plane to one through $u$. Find a nearby rational isometry using bounded words of reflections: nonzero denominators and the strict sign on the transported plane define a nonempty open semialgebraic set, where fixed-format real algebraic sampling and root separation give a rational point of polynomial bit size. The first form vanishes on the transported four-plane plus $r$, and there the second is indefinite. Use its radical if singular, else [[unconditional-five-variable-isotropy]].

In nine variables a displayed three-fold Pfister quotient works as well: write it as $N_H(u)-dN_H(v)$ for a quaternion norm. Indefiniteness of the quotient follows from the real null $u$ just constructed. If $N_H$ is definite it is positive and $d>0$; otherwise it has both signs. Solve the indefinite quinary $N_H(w)-dt^2=0$. If $t\ne0$, take $g=w/t$; if $t=0$, split a hyperbolic pair in the isotropic $N_H$ and represent $d$ on it. The plane $(gz,z)$ is null, since $N_H(g)=d$. This does not recognize an arbitrary unmarked Pfister presentation.

[Source and proof](../log/2026-12-06-singular-pencil-boundary-and-flag-obstruction.md#the-radical-provides-the-fifth-direction).
