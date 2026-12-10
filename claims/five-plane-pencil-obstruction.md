---
id: five-plane-pencil-obstruction
title: Some smooth soluble pencils in eleven and twelve variables contain no member with a null five-plane
kind: obstruction
status: proved
quantifier: "existence in each of n=11 and n=12; the obstruction is already local at 7"
assumes: []
depends_on: []
superseded_by: null
tags: ["quadrics","Witt-index","pencils"]
---

Over $\mathbb Q_7$ take the anisotropic quaternion norm $\phi=\langle1,-3,-7,21\rangle$ and the unramified cubic $E=\mathbb Q_7(\theta)$, $\theta^3=2$. The binary norm from the unramified quadratic extension has even valuation and surjects on units; the other pair multiplied by $-7$ has odd valuation. This proves anisotropy and universality on nonzero scalars. Quaternion multiplication makes every scalar multiple of $\phi$ isometric to it. For primitive $(s,t)$ the trace form $L_{s,t}(z)=\operatorname{Tr}_{E/\mathbb Q_7}((s+t\theta)z^2)$ is unimodular since the trace discriminant and $s+t\theta$ are units. Every member of $\phi\otimes L_{s,t}$ is therefore $3\phi\cong H^4\perp\phi$, with determinant valuation 6.

There is a regular common local zero: represent a nonzero element of $E$ trace-orthogonal to $1,\theta$ by $\phi_E$, which is still a universal unramified quaternion norm by the same argument. Use its primitive vector as the first column of an integral basis. Approximate both forms by rational integral matrices keeping the first diagonal entries zero and preserving entries modulo $7^7$. Every primitive specialization stays locally isometric because the square root of $I+G^{-1}(G'-G)$ converges and is $G$-self-adjoint. A Zariski-dense congruence grid in the space of pairs through the first basis point meets the open of simple determinant roots: this open is nonempty, e.g. a distinct-root diagonal pencil with a common point carried to that point. This gives a smooth soluble rational twelve-variable pair. A general rational hyperplane through the marked point is smooth by Bertini and transversality and cannot create a null five-plane in an eleven-variable restriction.

This rules out a strategy requiring an index-five pencil member in every instance, not a general point search algorithm. [Source](../log/2026-12-06-small-quadratic-pencils.md#local-obstruction-in-dimensions-twelve-and-eleven).
