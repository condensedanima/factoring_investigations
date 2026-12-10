---
id: cavity-scalar-prime-power-modular-polynomial
title: Exact two-point evaluation of prime-power modular polynomials in square-root degree without parametrizing the edge curve
kind: theorem
status: proved
quantifier: "every prime l, k>=1, all integral endpoints u,v, and any squarefree modulus N coprime to l; given the level-l modular polynomial"
assumes: []
depends_on: []
superseded_by: null
tags: [modular-polynomials, finite-correspondences, nonbacktracking, scalar-evaluation, resultants]
---

Given $\Phi=\Phi_\ell$ and two scalars $u,v\bmod N$, compute the **exact scalar** $\Phi_{\ell^k}(u,v)\bmod N$ in $\widetilde O(\ell^{\lceil k/2\rceil}\operatorname{poly}(\ell,k,\log N))$ bit operations without the factorization of squarefree $N$ or any genericity condition on the endpoints. For fixed $\ell$ this is soft square-root cost in the specialization degree $D_k=(\ell+1)\ell^{k-1}$ up to polynomial factors in $k,\log N$. At no stage is $\Phi_{\ell^k}(u,Y)$ formed if $k>1$. The construction works when $X_0(\ell)$ has positive genus, when the two $j$-coordinates do not distinguish geometric edges in the specialized fiber, and when a shorter scalar is zero modulo every prime of $N$. The method below does not use a Hauptmodul or normalize the edge curve. Compare the genus-zero formula [[oriented-midpoint-scalar-modular-polynomial]] and the possibly vanishing vertex quotients of [[half-path-scalar-hecke-evaluation]]. This output is one scalar, not the one-variable polynomial computed by, for example, [Sutherland's evaluation algorithms](https://arxiv.org/abs/1202.3985).

Write $d=\ell+1$. Let $V_j^w$ be the multiset of endpoints of nonbacktracking paths of length $j$ out of $w$, and $E_j^w$ the multiset of their last ordered pairs (last edge); $E_0^w$ is empty. Count cyclic kernels, not distinct endpoint values. The polynomial of $V_j^w$ is $P_j^w(Y)=\Phi_{\ell^j}(w,Y)$, with $P_0^w=Y-w$. It can be built from $P_1^w=\Phi(w,Y)$ by a one-step resultant in the intermediate vertex followed by exact monic division by $(P_{j-1}^w)^d$ at $j=1$, $(P_{j-1}^w)^\ell$ thereafter. These are respectively the numbers of ways to extend and immediately reverse at the root or off it. One can first count on the characteristic-zero lattice tree and then specialize monic polynomial identities: parallel/coincident edges still occur with their correct multiplicities.

**The tail after an incoming edge.** For an edge $x\to y$ define $R_b(x,y)$ to be the product of $v-z$ over all allowed length-$b$ continuations from $y$ (the first step may not undo that edge). $R_0=v-y$. Crucially $R_b$ is a **polynomial element** of the possibly nonnormal ring $\mathbb Z[v,x,y]/(\Phi(x,y))$. Indeed the allowed outgoing list is encoded by the monic divided difference
\[
 D(x,y,Z)=\frac{\Phi(y,Z)-\Phi(y,x)}{Z-x}.
\]
Its specialization on an edge deletes just one occurrence of $x$. Thus the recursive resultant $\operatorname{Res}_Z(D(x,y,Z),R_{b-1}(y,Z))$ gives a polynomial representative. Reversing the forbidden edge also gives the faster identity
\[
 R_b(x,y)R_{b-1}(y,x)=P_b^v(y),\qquad b\ge1,
\]
by partitioning the full sphere from $y$; here symmetry of $\Phi_{\ell^b}$ identifies the full product as written. The identity holds generically on the irreducible edge curve, hence in its integral coordinate ring, and thus after arbitrary specialization. To compute $R_b$, put $S_0(w)=v-w$ and $S_j(w)=P_j^v(w)$ for $j>0$. Form
\[
 U(y)=\prod_{j=b,b-2,\dots\ge0} S_j(y),\qquad W(x)=\prod_{j=b-1,b-3,\dots\ge0}S_j(x).
\]
Reduce $U(y)$ modulo the monic $\Phi(x,y)$ in $y$. Divide **each coefficient in $x$** of that reduced representative (coefficients of the powers of $y$) by the signed monic $W(x)$. The identity $W(x)R_b=U(y)$ and existence of the polynomial representative prove this division exact over the universal ring, even if shorter scalar values at the endpoints vanish. This yields a representative of $y$-degree $<d$. Degrees in $x$ are $O(d\sum_{j\le b}D_j)$, taking $D_0=1$. Reduction of a long univariate $U(y)$ uses evaluation at the $d\times d$ companion matrix by binary coefficient splitting; this costs quasilinear time in $\deg U$ up to factors polynomial in $d$ and logarithms. Use the analogous reduction for the reversed representative $R_b(y,x)$: its degree in the eliminated variable is $O(d\sum D_j)$ and its coefficients have bounded degree in the retained variable.

**Subtract the forbidden edges without dividing by zero.** Set $a=\lfloor k/2\rfloor$, $b=k-a$ when $k\ge2$. For a vertex multiset $V$ write $L(V)$ for all ordered edges leaving its members. Then
\[
 E_a^u=L(V_{a-1}^u)-\operatorname{rev} E_{a-1}^u.
\]
This is a multiset identity: delete one reversed copy per path, even if other edges have the same ordered pair. It remains so in each residue characteristic by reducing the finite characteristic-zero multisets, or by lifting cyclic kernels at primes not dividing $\ell$. Unroll it to $a$ alternating terms, interchanging the variables of the function in the odd terms. The desired scalar is the product of $R_b$ over $E_a^u$, since a path of length $k$ has exactly one such cut. A quotient of scalar products would reintroduce $0/0$. Instead, initially over a field, record for a function on a multiset the pair **(number of zero values with multiplicity, product of all nonzero values)**. The empty product is one. Pairs can be added/subtracted in $\mathbb Z\times k^\times$ (add the first coordinate, multiply the second). Only the final net count matters; if positive return zero, otherwise return the net unit product.

Here is the computation of one pair on $L(V)$, given its monic vertex polynomial $P(x)$ and $f(x,y)=R_b(x,y)$ or its reverse. Compute
\[
 \operatorname{Res}_y(\Phi(x,y),T+f(x,y))=\sum_{i=0}^d G_i(x)T^i,\qquad G_d=1.
\]
For each root $x$ of $P$, its least nonzero coefficient $G_i(x)$ gives the desired product of nonzeros on that fiber, and $i$ is its zero count. For $i=0,\ldots,d$, on the as-yet-unassigned monic polynomial $P'$ form $S=\gcd(P',G_i^{\deg P'}\bmod P')$. This takes the **whole multiplicity** of every root where $G_i$ is zero, regardless of inseparability. On $Q=P'/S$, the first nonzero coefficient is $G_i$ at every root. Add $i\deg Q$ to the count and multiply by $\operatorname{Res}_x(Q,G_i)$, which is a unit. Continue with $P'=S$, stopping at degree zero. This needs no factorization or roots of the vertex polynomials; in particular it does not require an irreducible representation of any isogeny endpoint.

**Complexity and modulus.** Compute the two lists of $G_i$ once using a multiplication/companion matrix modulo $\Phi$ and a division-free characteristic polynomial in dimension $d$. The degree in the retained variable is $O(\operatorname{poly}(d)\sum_{j\le b}D_j)$, with polynomial dependence on $d$ in the arithmetic costs as well. Sphere updates, signed monic quotients, modular powering, resultants and gcds all take quasilinear operations up to logarithms in the largest univariate degree and polynomial factors in $d,k$ (fast polynomial arithmetic and half-gcd). Discard actual leading zeros and gcd-check every required scalar inversion modulo $N$. A nonzero nonunit splits squarefree $N$ into coprime parts; calculate on both and combine by CRT. If no split occurs, every degree and saturated-gcd step agrees in each residue field; all the recorded unit products can safely be inverted. There are at most $O(\log N)$ components and one may recompute on a split at polynomial overhead. The level-one case is direct. For $\ell=3$, $k=8\operatorname{bitlength}N$ this remains exponential for factoring. The theorem concerns collision-safe scalar evaluation, not a quasipolynomial factoring bound.

[Independent small-level and positive-genus arithmetic controls](../checks/cavity_hecke_scalar.py).
