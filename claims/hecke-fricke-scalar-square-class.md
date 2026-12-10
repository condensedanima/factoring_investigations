---
id: hecke-fricke-scalar-square-class
title: The fixed Hecke scalar has the square class of a half-conductor class polynomial
kind: theorem
status: proved
quantifier: "every positive k; the ordinary Legendre symbol at every known odd prime s coprime to 42 that splits in Q(sqrt(-7))"
assumes: []
depends_on: [half-path-scalar-hecke-evaluation]
superseded_by: null
tags: [complex-multiplication, Fricke, Hecke, scalar-evaluation, quadratic-characters]
---

Let $u=-3375$, $v=16581375$, $m=3^k$, $k\ge1$. For $C_k=\Phi_m(u,v)$ and $F_k=H_{-8m}(u)$ one has $C_k/F_k\in\mathbb Q^{\times2}$. This gives the quadratic character of the **actual** scalar at a known ordinary prime $s$ in $\widetilde O(3^{\lceil\lfloor k/2\rfloor/2\rceil}\operatorname{poly}(k,\log s))$ bit operations. It does not give its residue modulo $s$, or the original mixed composite, at that cost.

The two horizontal 2-neighbors of $u$ have invariant $u$ (class number one, 2 split); the third is $v$. Since $2$ and $m$ are coprime, composition gives $\Phi_{2m}(u,u)=\Phi_m(u,u)^2 C_k$. The factor $\Phi_m(u,u)$ is nonzero because 3 is inert and a nontrivial scalar endomorphism does not have cyclic kernel.

Set $M=2m$. The diagonal polynomial is $\Phi_M(X,X)=H_{-4M}(X)A(X)^2$ with $A\in\mathbb Z[X]$. Indeed its roots are cyclic endomorphisms $\beta$ of norm $M$, up to automorphisms. Neither $j=0$ nor $1728$ contributes: 2 is inert in $\mathbb Q(\sqrt{-3})$ whereas $v_2(M)=1$; in the Gaussian order 3 is inert and no endomorphism of this norm has cyclic kernel. At all other roots the automorphisms are $\{\pm1\}$. Each kernel branch meets the diagonal transversely: at the corresponding period the fractional-linear fixed branch has derivative $\bar\beta/\beta$ or its reciprocal, different from one since $M$ is nonsquare. Conjugation pairs the kernels for $\beta$ and $\bar\beta$ unless $\bar\beta=-\beta$. In that case $\beta^2=-M$. The order it generates has discriminant $-4M$ and conductor $3^{\lfloor k/2\rfloor}$; a proper overorder would contain $\beta/3$, precluding cyclicity. In its own order it is primitive and gives one unpaired kernel. Thus the roots of odd multiplicity are precisely the roots of $H_{-4M}$. To fix the leading constant in the cusp product, pair $b,-b$ among upper triangular cyclic representatives $(a,b;0,d)$ with $ad=M$. For $a<d$ the multiplier is 1, for $a>d$ it is $-e^{-2\pi i b/d}$. Only $b=0$ contributes a minus after pairing. There are two coprime divisor pairs with $a>d$, since $M$ has two prime factors; hence the leading coefficient is $+1$. This proves the integer-square factorization and the assertion at $u$.

For the algorithm start with the maximal-order packet of $L=\mathbb Q(\sqrt{-2})$ (even $k$) or $\mathbb Q(\sqrt{-6})$ (odd $k$). Its size is at most two. Write $G_j=H_{\operatorname{disc}(L)9^j}(u)$ and $Q_j=\prod_{x\text{ in base packet}}\Phi_{3^j}(x,u)$. At $s$ all these factors are units: $u$ is ordinary and a curve with CM by $L$ is either supersingular or ordinary in a different CM field. For $j>0$, $Q_j=G_j\prod_{i<j}G_i^2$ if 3 splits in $L$, and $Q_j=G_jG_{j-1}$ if 3 ramifies. An initial horizontal run has two directions in the split case and at most one step in the ramified case; after descending the path must continue down, with unique ascending chain on reversal. Horizontal steps permute the base packet. Evaluate each $Q_j$ through [[half-path-scalar-hecke-evaluation]], taking the product over the bounded start packet by its defining polynomial. Peel off the indicated earlier units to obtain $F_k=G_{\lfloor k/2\rfloor}$, then apply Euler's criterion. For $k=1,s=11$, the two residues are $C_k=4$ and $F_k=3$: equality of characters must not be mistaken for equality of residues.

[Further 13-adic precision analysis](../log/hecke-fricke-ordinary.md); [integer-square and reconstruction checks](../checks/hecke_fricke_ordinary.py).
