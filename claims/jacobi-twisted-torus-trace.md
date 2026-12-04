---
id: jacobi-twisted-torus-trace
title: The intrinsic quadratic twist of a torus trace gives a public-reference sine at a mixed root
kind: lemma
status: proved
quantifier: "all odd primes r and unramified quadratic algebras over F_r; all squarefree N=pq with opposite splitting types for the composite sine identity"
assumes: []
depends_on: []
superseded_by: null
tags: [quadratic-tori, Jacobi-symbol, finite-Fourier-transforms, trace, interference]
---

At an odd prime $r$ set $S=\mathbb F_r[y]/(y^2-D)$, $r\nmid D$, $\epsilon=(D/r)$, and $T=S^\times/\mathbb F_r^\times$. For a scalar class $[z]$ put $w=z/\bar z$ and $\eta([z])=(\mathrm{Nm}(z)/r)$. The map to norm-one elements is bijective: its kernel consists of scalar units and the two group sizes are $r-\epsilon$. The norm tag is well-defined under scaling and is a nontrivial quadratic character in **both** types, since the norm onto $\mathbb F_r^\times$ is surjective. This is not restriction of the ambient field's quadratic character to its subgroup of norm one.

Let $\chi=(\cdot/r)$, extended by zero. For every trace value $s$ the weighted fiber size is

$$\sum_{[z]:\,\mathrm{Tr}(w)=s}\eta([z])=\chi(s+2)+\epsilon\chi(s-2).$$

Indeed the unweighted count is $1+\epsilon\chi(s^2-4)$ by the roots of $w^2-sw+1$; at $s=\pm2$ it is one. For $s\ne-2$ use $z=1+w$, whose norm is $s+2$ and whose quotient by its conjugate is $w$. Multiplication by $\chi(s+2)$ proves the displayed formula there. At $s=-2$, $w=-1$, take $z=y$ with tag $\chi(-D)=\epsilon\chi(-1)$, exactly the other side. In particular the *unweighted* split and inert Fourier traces at a nonzero frequency have opposite signs and equal magnitudes; one is not generically two additive tones while the other is Kloosterman. It is the **weighted** trace that has two tones:

$$\sum_{[z]\in T}\eta([z]) e_r(a\,\mathrm{Tr}(z/\bar z))=\tau_r\chi(a)\big(e_r(-2a)+\epsilon e_r(2a)\big),\qquad a\ne0.$$

This follows by translating the two copies of $\chi$; $\tau_r=\sum_v\chi(v)e_r(v)$. At $a=0$ both sides vanish with the usual $\chi(0)=0$.

For $N=pq$ with distinct odd primes use the same construction over $\mathbb Z/N$, replacing $\chi(\mathrm{Nm}z)$ by the **public** Jacobi symbol $(\mathrm{Nm}z/N)$. Call the resulting complete weighted trace sum $H_D(t)$. Take $(D/N)=-1$, $\epsilon_p=(D/p)=-\epsilon_q$, and $u\equiv1\bmod p$, $u\equiv-1\bmod q$. For all unit $t$, multiplying the two local formulas gives

$$\frac{H_D(t)}{2i\,\tau_N(t/N)}=\epsilon_p\sin(4\pi tu/N)-\sin(4\pi t/N).$$

Here $\tau_N=\varepsilon_N\sqrt N$ is the public quadratic Gauss sum. Indeed expansion yields $e_N(-2t)-e_N(2t)+\epsilon_p(e_N(2tu)-e_N(-2tu))$. This supplies the complementary quadrature to the [two cosines in the symmetric Salié sum](../papers/nielsen-interference-and-prefixes.md). The unknown orientation is just the choice between $u$ and $-u$. Suitable $D$ need not be selected by locally testing the prime factors: the Jacobi symbol suffices, as in [[paired-torus-gap-logarithm]]. The norm tag also appears in [[jacobi-tagged-torus-kernel]].

This is a transform over the **whole projective group**, not a readout on the short-log orbit $\langle G\rangle$. Public individual summands do not give their sum with useful precision. Brute-force finite fiber and Fourier comparisons: [checks/salie_echo_readout.py](../checks/salie_echo_readout.py).