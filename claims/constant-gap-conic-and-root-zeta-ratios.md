---
id: constant-gap-conic-and-root-zeta-ratios
title: Constant-gap Hasse-Weil and finite-scheme zeta ratios separate conic splitting and structured roots
kind: theorem
status: proved
quantifier: "clean single-conic base-change queries (odd squarefree N, F unramified over N) and unit-discriminant structured root queries (all odd N, including prime powers)"
assumes: []
depends_on: ["single-conic-semiprime-base-change","separable-root-decision-factoring"]
superseded_by: null
tags: ["zeta-functions","Hasse-Weil","quaternion-algebras","Brauer-group","decision-problems"]
---

Both decision interfaces of [[single-conic-semiprime-base-change]] and [[separable-root-decision-factoring]] admit explicit ratios of global Hasse–Weil / finite-scheme zeta functions evaluated at a single public rational point with a **constant additive gap**, isolating splitting and root existence without supplying an efficient evaluation algorithm.

**1. Conic splitting ratio and reflection blindness.** For a clean single-conic query $(a,N)_F$ ($a>0$ prime to odd squarefree $N$, $F$ of degree $D_F$ unramified over $N$, split away from $N$), compare the equal-discriminant projective models $C_a: X^2-aY^2=NZ^2$ and $C_0: X^2-Y^2=aNZ^2$ over $U=\operatorname{Spec}\mathcal O_F[1/(2a)]$. Smooth fibers away from $N$ cancel identically; at $w\mid N$ with residue size $Q_w$ and $\lambda_w=(a/k_w)\in\{\pm 1\}$, the singular fiber point counts are $1+Q_w^m(1+\lambda_w^m)$ vs $1+2Q_w^m$, yielding
$$R(s)=\frac{Z(C_a/U,s)}{Z(C_0/U,s)}=\prod_{w\mid N:\,\lambda_w=-1}\frac{1-Q_w^{1-s}}{1+Q_w^{1-s}}=\frac{Z(S_F[\sqrt a],s-1)}{Z(S_F,s-1)^2},$$
where $S_F=\operatorname{Spec}(\mathcal O_F/N)$ is explicit from the query order without a maximal-order oracle. By Hilbert reciprocity, the number $t=\#\{w:\lambda_w=-1\}$ of ramified places is always even, so $R(2-s)=(-1)^t R(s)=R(s)$ in **both** split and ramified cases—the functional-equation reflection sign is identically $+1$. However, at $s_*=1+1/(D_F n)$ ($n=\lceil\log_2(2N)\rceil$), every $Q_w^{1-s_*}\ge 1/2$, so $R(s_*)=1$ when split ($t=0$) and $0<R(s_*)\le 1/3$ when ramified ($t\ge 2$). Any additive $1/4$ approximation decides splitting. Good-prime Euler truncations below $\min_{p\mid N}p$ equal $1$ identically in both cases.

**2. Finite-scheme structured-root ratio.** Over $S_0=\operatorname{Spec}(\mathbb Z/N)$ (arbitrary odd $N$, including repeated prime powers), let $A=S_0[X]/(X^2-u)$ and $T=S_0[X]/f_T$ be the quadratic and cyclic rank-$d$ unit-discriminant torsors of a semiprime root query. Put
$$J(s)=\frac{Z(A,s)^d Z(T,s)^2}{Z(S_0,s)^{2d}Z(A\times_{S_0}T,s)}.$$
For every $s>0$,
$$\log J(s)=-\sum_{p\mid N}\sum_{m\ge 1}\big(2-\#A(\mathbb F_{p^m})\big)\big(d-\#T(\mathbb F_{p^m})\big)\frac{p^{-ms}}{m}.$$
Since $A,T$ are Galois torsors, $\#A(\mathbb F_{p^m})\in\{0,2\}$ and $\#T(\mathbb F_{p^m})\in\{0,d\}$, so every term is nonpositive. On a YES instance (root mod $N$), at every $p\mid N$ at least one torsor splits, giving $J(s)\equiv 1$. On a NO instance, some $p\mid N$ has $\#A(\mathbb F_p)=\#T(\mathbb F_p)=0$, and the $m=1$ term gives $J(1/n)\le e^{-2d\,p^{-1/n}}\le e^{-d}$. Inclusion-exclusion over the $O(\log n)$ quadratic masks extends $J(s)$ to general integers using $2^{O(\log n)}$ explicit finite-scheme factors of rank $\le 2^{O(\log n)}d$.

[Proof and order-invariant comparisons](../log/2026-12-09-global-split-invariants.md#a-fixed-gap-zeta-quotient-sees-precisely-the-ramified-places); [PARI and finite-scheme checks](../checks/global_split_invariants.py).
