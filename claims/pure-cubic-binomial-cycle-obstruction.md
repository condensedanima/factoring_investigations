---
id: pure-cubic-binomial-cycle-obstruction
title: On the two-inert-prime family every binomial cycle has a known rational cube class
kind: obstruction
status: proved
quantifier: "N=pq with p=2 and q=5 modulo 9; closed points of any degree on X³−Z³=NY³ avoiding Y(X−Z)Z=0"
assumes: []
depends_on: [pure-cubic-compact-unit-factorer]
superseded_by: null
tags: [integer-factoring, pure-cubic, closed-points, Mordell-curves, Weil-reciprocity]
---

Put $F=\mathbb Q(\alpha)$, $\alpha^3=N$. The rational binomial shortcut suggested in [[pure-cubic-compact-unit-factorer]] cannot produce a noncube on this family. **There is no rational solution** of $x^3-z^3=Ny^3$ with $y\ne0$: it would express $N$ as a sum of two rational cubes. This is precisely the unconditional case (1) of [Majumdar–Shingavekar, introductory Theorem, p. 3](https://arxiv.org/pdf/2211.17118#page=3), not the parity-conditional part of their paper.

Passing to closed points does not restore the hidden rational class. Let $P=[x:y:z]$ be a point on that plane cubic over a number field $L$ of degree $d$, with $y,z,x-z\ne0$. Use any homogeneous coordinates in $L$. Put $s=\mathrm{Nm}_{L/\mathbb Q}(x-z)$ and $b=\mathrm{Nm}_{F\otimes L/F}(x-\alpha y)$, taking the determinant norm even if the tensor product is not a field. Then
\[
               b\ \in\ s(3/N)^d\,F^{\times3}.
\]
In particular the difference modulo three of the $p$- and $q$-valuations of any rational scalar $r$ in $b=r v^3$ is already the difference for the **public rational number** $s$. If this difference is nonzero then stripping whole $N$-powers and taking gcds of the numerator and denominator of $s$ already splits $N$. The formula does not prohibit choosing an $s$ that itself splits $N$. It explains why the field norm and projective cube inversion add no hidden residue difference. It makes no assertion about the distinct Shanks surfaces of [[planted-cubic-prime-to-three-points]].

**Proof.** On the smooth plane cubic $C:X^3-Z^3=NY^3$, take $O=[1:0:1]$ as origin. The only rational point is $O$ by the quoted theorem and inspection of $Y=0$. Consequently $\mathrm{Pic}^0(C)(\mathbb Q)=0$. On $C_F$, the function $f=(X-\alpha Y)/(X-Z)$ has divisor $3(A)-3(O)$, where $A=[\alpha:1:0]$: each line cuts out a flex. At $O$ take the rational uniformizer $t=Y/X$. Since $Z/X=(1-Nt^3)^{1/3}$, the leading coefficient of $t^3f$ is $c=3/N$.

Let $D$ be the pushforward of the $L$-point to $C$ as a divisor, including its multiplicity if $L$ is larger than the residue field. It has degree $d$. There is $g\in\mathbb Q(C)^\times$ with $\mathrm{div}(g)=D-d(O)$ because $C$ has a rational origin and trivial rational Picard group in degree zero. Write $k=(t^d g)(O)\in\mathbb Q^\times$. Apply Weil reciprocity on $C_F$ to $f,g$. At $D_F$ the product of tame symbols is $b/s$. At $A$ it is $g(A)^{-3}$ and at $O$ it is $(-1)^d c^{-d} k^3$. There are no others. Thus $b/s=(-1)^d c^d(g(A)/k)^3$. If $r$ is another rational representative of that class, their quotient is the cube of an element of $F$ with rational cube. Such a cube is $N^j w^3$ with $w\in\mathbb Q^\times$ by the eigenline calculation in [[pure-cubic-compact-unit-factorer]]; its two valuations agree modulo three.

[Exact intersecting-line controls](../checks/pure_cubic_binomial_cycles.py): degree two after removing the origin, degree three, and a scalar that already reveals a prime. The examples test the normalization constant, not the rank theorem.
