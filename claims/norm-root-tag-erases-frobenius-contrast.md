---
id: norm-root-tag-erases-frobenius-contrast
title: Revealing the natural norm root erases splitting dependence in the quadratic Frobenius probe
kind: obstruction
status: proved
quantifier: "every odd N>=3 and every unit discriminant a; includes split, inert, mixed and non-squarefree N"
assumes: []
depends_on: [cyclic-frobenius-square-subgroup-probe]
superseded_by: null
tags: [quadratic-algebras, statistical-distance, trace, Frobenius]
---

In the degree-two unselected case of [[cyclic-frobenius-square-subgroup-probe]], put $A=(\mathbb Z/N)[\sqrt a]$, $s=\operatorname{Norm}(z)$ for uniform $z\in A^\times$, and take $w$ independently uniform in $A^\times$. Compare $x=w^2$ and $x=sw^2$. If $m=\omega(N)$ and $j$ of the prime divisors split in $A$, their TV distance is $1-2^{-j}$. It is tempting to tag $x$ with the free orientation $t=\operatorname{Norm}(w)$ in the first sample and $t=s\operatorname{Norm}(w)$ in the second, since $t^2=\operatorname{Norm}(x)$. The distance of the **tagged** samples is instead $1-2^{-m}$, independent of splitting.

Both laws are uniforms on nested images of homomorphisms. The scalar norm $s$ is uniform on base units: étale quadratic norms are surjective in each residue field, and on successive units over odd prime powers square roots of the principal scalar units already suffice. Locally a scalar $s$ is a square in the split algebra iff it is a square in the base; in the inert residue field all scalar units are squares. Hensel lifting preserves these criteria. This yields the first index. With the tag the matching condition is $v^2=s,\ \operatorname{Norm}(v)=s$. It holds if $s$ is a base square (choose a scalar root). If $s$ is a base nonsquare, there is no split root, and in an inert field the two roots are exchanged by conjugation and both have norm $-s$. Thus the tagged index is two in **every** residue characteristic; multiply by CRT.

The proposed elementary readout is transparent: $\operatorname{Tr}(x)+2t$ is $(\operatorname{Tr} w)^2$ or $s(\operatorname{Tr} w)^2$. Whenever the trace is a unit its Jacobi sign merely returns $+1$ or the sign of the uniform norm $s$, regardless of the unknown Frobenius. Revealing the orientation to evaluate a quadratic expression therefore changes the computational question; it does not distinguish the promised equality and inequality cases of the original probe. [Exact local and repeated-prime enumeration](../checks/norm_root_probe.py).
