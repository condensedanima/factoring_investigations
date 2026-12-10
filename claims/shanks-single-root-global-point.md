---
id: shanks-single-root-global-point
title: One modular root and a conductor cube certificate construct a rational norm witness without factoring the target or discriminant
kind: theorem
status: proved
quantifier: "every Shanks parameter t with D=t^2+3t+9 and positive integer a coprime to D, given one root of f_t mod a and a unit c with a=c^3 mod 27D^6"
assumes: []
depends_on: [shanks-cubic-probe-rerandomization]
superseded_by: null
tags: [cyclic-cubic, norm-equations, explicit-isomorphism, maximal-orders, sampling]
---

Put $K=\mathbb Q[\theta]/f_t$, $R=\mathbb Z[\theta]$, $D=t^2+3t+9$. Given $t$, $a$, $c$ and a single $y\bmod a$ as above, one can construct $h\in K$ with $\mathrm{Nm}(h)=a$ in polynomial bit time, without the factorization of **either** $a$ **or** $D$. Also valid with just $a\equiv c^3\pmod{D^6}$ when $c$ is a unit there: the extra 27 is convenient for padding, not required for the lattice patch. If $a=1$ return 1. No maximal order of $K$ is computed. This is an algorithm for a supplied modular root, not a way of obtaining a root from $t,a$ alone.

**The order and its bad support.** Write $\sigma(\theta)=-1/(1+\theta)$, preserving $R$ since $1+\theta$ is a unit. In the cyclic algebra $A=(K,\sigma,a)$ let $j^3=a$ and $jx=\sigma(x)j$. The order $\Lambda=R+Rj+Rj^2$ has reduced-trace discriminant of absolute value $D^6a^6$: the three nonzero blocks of the trace pairing have determinant $\pm D^2$ for degree $(0,0)$ and $\pm a^3D^2$ for degrees $(1,2)$ and $(2,1)$. All input primes dividing $a$ split in $K$, since the given root has unit derivative and all three translations give distinct roots by [[shanks-cubic-probe-rerandomization]]. At primes of $D$, $a$ is a local cube. At other finite places $a$ is an unramified unit norm; infinity splits. The cyclic Hasse norm theorem makes $A\simeq M_3(\mathbb Q)$. This use of local-global is only for the proof; the next steps find the witness.

**At the entire unknown support of $D$.** Write $M_b$ for multiplication by $b$ on $R$. Use the integral linear map
\[
 B_c(x_0+x_1 j+x_2 j^2)=M_{x_0}+c M_{x_1}\sigma+c^2M_{x_2}\sigma^2.
\]
For each $p\mid D$, $d=v_p(D)$, Hensel supplies a root $c_p^3=a$ with $c_p\equiv c\bmod p^{3d}$: the error has valuation $\ge6d$ and the derivative loses at most one digit. The exact $B_{c_p}$ is then a local matrix-algebra splitting. Its inverse image of $\operatorname{End}_{\mathbb Z_p}(R_p)$ is a maximal order containing $\Lambda_p$. By the discriminant formula it has index $p^{3d}$, so is contained in $p^{-3d}\Lambda_p$. For numerators in $\Lambda_p$ membership after dividing by $p^{3d}$ is tested exactly using $B_c\bmod p^{3d}$. This constructs all the local tests simultaneously, regardless of nonmaximality of $R$ at $p$ or wild ramification at 3.

**At the entire unknown support of $a$.** Lift $y$ to a simple root modulo $a^3$ by Newton; compute $y_i=\sigma^i(\theta)|_{\theta=y}$ there. Represent $x\in R$ by $\operatorname{diag}(x(y_0),x(y_1),x(y_2))$, and $j$ by $J=\operatorname{diag}(a,1,1)P$, where conjugation by $P$ shifts the diagonal from $(x_0,x_1,x_2)$ to $(x_1,x_2,x_0)$. Call this map $L_y$ on the integer basis of $\Lambda$. Locally the three roots lift with these labels in $\mathbb Z_p$, and their Vandermonde determinant is a unit. The exact diagonal representation and $J^3=aI$ give an isomorphism to $M_3(\mathbb Q_p)$; it sends $\Lambda_p$ into $M_3(\mathbb Z_p)$. For $e=v_p(a)$ its maximal preimage has index $p^{3e}$ by the same discriminant argument. The approximation $L_y$ modulo $a^3$ therefore tests full maximal-order membership on $a^{-3}\Lambda_p$, also at repeated prime powers. No primewise choice or integer factorization was used.

**Construct the global point.** By integer normal forms compute the rank-nine lattice
\[
 \Gamma=\{w/(Da)^3:w\in\Lambda,\ B_c(w)\equiv0\pmod{D^3},\ L_y(w)\equiv0\pmod{a^3}\}.
\]
The two conditions have disjoint supports. The preceding local equalities show that $\Gamma$ is a maximal order everywhere; elsewhere $\Lambda$ already has unit discriminant. Use [Ivanyos–Rónyai–Schicho, §2, steps 2–6](https://arxiv.org/pdf/1106.6191#page=6) with this **supplied maximal order over $\mathbb Q$**. Omit their step 1 (integer factorization). Steps 2–4 embed the algebra over $\mathbb R$ and reduce the order lattice. Take a singular basis element in step 5 if one exists; otherwise their bounded enumeration in step 6 finds a rank-one element. The number of candidates depends only on the fixed dimension. For a rank-one element use its left ideal; for rank two use its left annihilator **instead of** their recursive call to step 1. Either is a rational three-dimensional module obtained by linear equations. Any nonzero $v$ gives a basis $v,\theta v,\theta^2v$ because $K$ is a field. In that basis $j$ acts by $h\sigma$; the image of $v$ gives $h$, and $j^3=a$ proves the required norm. All matrices have bounded size with polynomial-bit entries. The [fixed-base qualification](../log/2026-12-09-prime-diagonal-cubic-attack.md#rational-norms-with-known-bad-primes) matters: the discriminant of the moving Shanks field is not bounded.

**What the encoder can now do.** Use modulus $27D^6$ instead of $27D$ for the cube-coset prime sampler of [[planted-smooth-cubic-surface-factoring]], and keep the sampled cube root $c$. With one private root modulo $M$ and one root modulo the *known* split padding prime $q$ (randomized finite-field factoring), CRT gives one root modulo $a=Mq$. The algorithm above therefore constructs a rational point on every one of the new four- through nine-variable cubics and on the [[cyclic-marked-cubic-surface-factoring]] surface, **during instance generation and without knowing any factor of $M$**. Only the equation and optional geometric data independent of the private root are passed to the point finder. The encoder's own point is correlated with that root, so comparing it to its own seed does not inherit the independent decoder's $2/3$ success bound. The construction gives an efficient joint instance/witness sampler, not uniform sampling of rational points or independent resampling at fixed public data.

[Standalone end-to-end point and maximal-order check](../checks/shanks_local_patch_points.py), including an unfactored composite target, ramification at 3 and a non-prime-power value of $D$.
