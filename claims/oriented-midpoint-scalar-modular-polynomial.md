---
id: oriented-midpoint-scalar-modular-polynomial
title: One oriented-edge resultant evaluates the two-scalar level-3-power modular polynomial without dividing by earlier scalar values
kind: theorem
status: proved
quantifier: "all k>=1, arbitrary integral j-values u,v and squarefree moduli N coprime to 3, including colliding specializations"
assumes: []
depends_on: []
superseded_by: null
tags: [modular-polynomials, isogenies, resultants, scalar-evaluation]
---

Put $c=729$. The two maps on $X_0(3)$ are
\[
 s(t)=(t+27)(t+243)^3/t^3,\qquad h(t)=(t+27)(t+3)^3/t,
\]
with $s(c/t)=h(t)$. The parameter $t$ specifies the edge from $s(t)$ to $h(t)$; $c/t$ specifies its reverse. For a source $w$, let $A_m^w(T)$ be the monic polynomial of parameters of the **last oriented edge** of each nonbacktracking length-$m$ path from $w$, counted with cyclic-kernel multiplicity. Its degree is $D_m=4\cdot3^{m-1}$. Write $Q_m^w(T)=T^{D_m}A_m^w(c/T)/A_m^w(0)$ for the monic polynomial of the reversed edges.

For $a,l\ge1$, $k=a+l-1$, the following is an identity in $\mathbb Z[1/3,u,v]$:
\[
 \boxed{\displaystyle \Phi_{3^k}(u,v)=c^{1-D_a}\operatorname{Res}_T(A_a^u(T),Q_l^v(T)).}
\]
The denominator is a known power of 3. In particular the formula works when $u=v$, when a smaller level already connects the endpoints modulo **every** prime dividing $N$, and when several kernels reduce to the same coarse edge. In contrast, the vertex-midpoint quotient in [[half-path-scalar-hecke-evaluation]] can be $0/0$ at such a specialization. The formula evaluates the scalar, not just its zero set or a nonzero multiple.

**Building each half.** Start with $A_1^w=T^3(s(T)-w)$ and $P_j^w(X)=\Phi_{3^j}(w,X)$. With $D=D_j$ the updates are
\[
 P_j^w(X)=\operatorname{Res}_T(A_j^w(T),\ T(h(T)-X))/A_j^w(0),\qquad
 A_{j+1}^w(T)=\frac{T^{3D}P_j^w(s(T))}{Q_j^w(T)}.
\]
The first identity takes the endpoint of every directed edge. In the second, each of the $D$ paths extends in four ways; the excluded extensions are exactly the $D$ reversed final edges. Prove both identities first over the characteristic-zero generic elliptic curve, counting subgroups, or in the 3-adic lattice tree. The numerator of the second update is monic, and division by the monic reversed polynomial is exact. The constant term of $A_1^w$ is $c^3$; if $A_j^w(0)=c^{D-1}$ then $Q_j^w(0)=c$ and the next constant is $c^{3D-1}$. This proves $A_j^w(0)=c^{D_j-1}$ at every level and proves integrality over $\mathbb Z[1/3,w]$ before specialization.

**Why overlapping by one edge works.** For an incoming parameter $t$, let $R_b(t;v)$ be the product of $v-y$ over all $b$ further nonbacktracking steps starting at $h(t)$ without immediately reversing $t$. Thus $R_0(t;v)=v-h(t)$, and for $b\ge1$
\[
 R_b(t;v)=P_b^v(h(t))/R_{b-1}(c/t;v).
\]
Indeed the excluded paths first follow the reversed edge and may not immediately undo it. This recursion is a rational function identity, **not** an algorithm dividing scalar values at the requested endpoints. It gives
\[
                      R_b(t;v)=-Q_{b+1}^v(t)/t.
\]
At $b=0$, $Q_1^v(t)=t(h(t)-v)$. For the induction substitute $c/t$ in the update for $A_{b+1}^v$, then reverse the polynomial using its constant $c^{3D_b-1}$. The result is $Q_{b+1}^v(t)=c\,P_b^v(h(t))/Q_b^v(c/t)$, as required. Finally take the product of $R_{l-1}(t;v)$ over all last edges of $a$-paths from $u$. This counts every nonbacktracking $k$-path once. $D_a$ is even, and the edge parameters have product $A_a^u(0)$, giving the boxed scalar. The generic polynomial identity now specializes even in fibers in which the proof's rational quotients would not be defined.

Take $a=\lfloor(k+1)/2\rfloor$, $l=\lceil(k+1)/2\rceil$. The bit cost is $\widetilde O(3^{\lceil(k+1)/2\rceil}\operatorname{poly}(k,\log N))$, sublinear in the degree of the one-variable specialization up to logarithms in that degree. To push forward, evaluate $A_j$ on the $4\times4$ companion matrix of the monic $T(h(T)-X)$, then take its determinant. Binary coefficient splitting with shared matrix powers computes this matrix polynomial in quasilinear operations up to logarithms in $D$: entries on a block of size $d$ have degree $O(d)$. Homogeneous evaluation of $P_j^w$ at the fixed numerator and denominator of $s$ has the same bound by binary splitting. Monic quotients can use reversal and Newton inversion. The last univariate resultant uses fast half-gcd; if a leading coefficient is a nonunit modulo squarefree $N$, its gcd splits the modulus into coprime parts and both computations continue by CRT. Actual zero coefficients are discarded without inversion. At most $O(\log N)$ factors can be exposed. Alternatively a slower division-free determinant gives the same identity over rings with nilpotents. Nothing in the bit bound is quasipolynomial in $\log N$ at the factoring depth $k=8\operatorname{bitlength}N$ of [[fixed-hecke-path-nullstellensatz-factoring]].

[Residue implementation and independent endpoint controls](../checks/oriented_hecke_scalar.py).
