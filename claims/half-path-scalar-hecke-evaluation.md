---
id: half-path-scalar-hecke-evaluation
title: A midpoint resultant computes the fixed Hecke scalar over the mixed modulus at square-root degree cost
kind: theorem
status: proved
quantifier: "all odd mixed semiprimes N=rs coprime to 42 with (N/7)=-1; the exact scalar at k=8 bitlength(N), and scalar-or-factor at every positive k"
assumes: []
depends_on: [fixed-hecke-path-nullstellensatz-factoring]
superseded_by: null
tags: [Hecke, resultants, isogenies, scalar-evaluation, factoring]
---

Let $u=-3375$, $v=16581375$, $n=\operatorname{bitlength}N$ and $D_k=4\cdot3^{k-1}$. Without factoring $N$ in advance, one can compute $C_{8n}=\Phi_{3^{8n}}(u,v)\bmod N$ in $\widetilde O(3^{4n}\operatorname{poly}(n))$ bit operations. At arbitrary $k\ge1$ the algorithm computes $C_k$ or returns a proper factor in $\widetilde O(3^{\lceil k/2\rceil}\operatorname{poly}(n,k))$. The largest *specialized modular polynomial* constructed has degree $D_{\lceil k/2\rceil}$, not $D_k$. The graph and the integer $C_k$ are those of [[fixed-hecke-path-nullstellensatz-factoring]]. This saves a square root in the degree of the full endpoint polynomial. It is still exponential at $k=8n$ and is not a competitive factoring runtime.

For $a\in\{u,v\}$ let $P_0^a(Y)=Y-a$, $P_j^a(Y)=\Phi_{3^j}(a,Y)$ for $j>0$, and put $C_0=v-u$. Build each half chain using $P_1^a=\Phi_3(a,Y)$ and
\[
 P_{j+1}^a=\operatorname{Res}_X(P_j^a(X),\Phi_3(X,Y))/(P_{j-1}^a)^{h_j},\qquad h_1=4,\ h_j=3\ (j\ge2).
\]
The denominator is monic, so exact polynomial division commutes with arbitrary base change. On the 4-regular lattice tree, a length-$j$ nonbacktracking path followed by an edge either remains nonbacktracking or ends at distance $j-1$. A fixed endpoint path of length $j-1$ has three excursions, four at the source when $j=1$. This proves the identity with multiplicity in characteristic zero, hence over $\mathbb Z$ and modulo $N$.

For $t\ge2$, set $a=\lfloor t/2\rfloor$, $b=\lceil t/2\rceil$. Compute
\[
 B_t=\operatorname{Res}_Z(P_a^u(Z),P_b^v(Z))= C_t\prod_{j=1}^{a} C_{t-2j}^{e_j}.
\]
Here $e_j=2\cdot3^{j-1}$ for $j<a$, $e_a=3^a$ if $a<b$, and $e_a=D_a$ if $a=b$. To count a pair of paths to a fixed endpoint at distance $t-2j$, its midpoint lies $j$ steps off the unique geodesic, based at distance $a-j$ from the source. At an internal base there are two initial choices off the geodesic, and at its initial endpoint there are three. When the geodesic is a single vertex there are four. All subsequent outward steps have three choices. The $j=0$ lift is unique. Symmetry of $\Phi_{3^b}$ and monicity give the displayed resultant with the sign of $C_0=v-u$. The tree counts cyclic kernels, so identifications of elliptic endpoints after projection do not remove their multiplicities.

Compute $C_1$ directly and then the $C_t$ in increasing order. At the ordinary prime $s$ none of $C_0,C_1,\ldots$ vanish: the two distinct endomorphism orders at 2 cannot be related by an odd cyclic isogeny, including the identity. Thus each scalar divisor in this formula is a unit modulo $N$ or its gcd yields $r$. The same invert-or-split rule works for every leading-coefficient inversion during a fast polynomial resultant over $\mathbb Z/N$ (discard actual zero leading coefficients). If a split occurs at any stage, label the two prime factors by their signs modulo 7. At $k=8n$, the inert residue is known to be zero by [[fixed-hecke-path-nullstellensatz-factoring]]; run the half-path algorithm over the ordinary prime, then CRT for the **exact** residue. No division through an earlier zero at the inert prime is needed. For general $k$, returning either prime already meets the scalar-or-factor specification.

For the cost of the polynomial update, take the $4\times4$ companion matrix $M(Y)$ of the monic $\Phi_3(X,Y)$ as a polynomial in $X$. The resultant is $\det(P_j^a(M(Y)))$; there is no sign as the second degree is even. Evaluate by a binary coefficient split using the shared matrices $M^{2^i}$. A block of $h$ coefficients yields entries of degree $O(h)$ in $Y$; summing fast polynomial multiplication costs over the binary tree is quasilinear in the input degree, up to logarithms. The fixed-size determinant and monic quotient have the same bound. The midpoint uses the fast half-gcd resultant, quasilinear up to logs, or the earlier prime split. Coefficients are always reduced modulo the current modulus; scalar multiplicities have $O(k)$ bits. Summing the geometric degree sequence or paying a factor polynomial in $k$ gives the claimed bound. No integers of the archimedean height of $C_k$ are needed.

[Vertex and oriented-edge finite controls](../checks/oriented_hecke_scalar.py). For a formula giving the exact scalar also when a shorter vertex scalar vanishes at every prime of the input, see [[oriented-midpoint-scalar-modular-polynomial]].
