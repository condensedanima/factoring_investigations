---
id: uniform-random-cyclic-frobenius-torsors
title: Sampling independent uniform local Frobenius translations over an unfactored semiprime
kind: lemma
status: proved
quantifier: "all distinct odd semiprimes N=pq and all d>=2 coprime to N, after removal of primes through 4d^2"
assumes: []
depends_on: []
superseded_by: null
tags: [Frobenius, descent, Kummer-theory, random-self-reduction, cyclic-algebras]
---

Given $R=\mathbb Z/N$ and $d$, there is a factor-free randomized construction of an oriented cyclic étale torsor $A/R$ of rank $d$ whose Frobenius translations $(a_p,a_q)$ are **independent uniform elements of $C_d=\mathbb Z/d$**. Arithmetic may instead return a verified proper factor. Cost is polynomial in $d,\log N$; exact sampling has expected polynomial time, and rejection can be capped with any prescribed small failure probability. Neither a prime of prescribed Frobenius nor a $d$th root of unity in $R$ is required. We also need **re-encoding**: from any input torsor one can sample a presentation whose law depends only on its two translations, without learning them. This lemma records an explicit version of Kummer corestriction, not a new law of reciprocity.

Put $S=R[Z]/\Phi_d(Z)$, $\zeta=Z$, $\Gamma=(\mathbb Z/d)^\times$, $\gamma_a(\zeta)=\zeta^a$. This is a finite étale Galois algebra with group $\Gamma$, including when $S$ is not a field: on geometric points the primitive roots form a regular $\Gamma$-set. Take uniform $v\in S^\times$, let $v_a=\gamma_a(v)$, let $m_a$ be the least positive representative of $a^{-1}\bmod d$, and set

$$\beta=\prod_{a\in\Gamma}v_a^{m_a},\qquad C=S[Y]/(Y^d-\beta).$$

Extend $\gamma_b$ semilinearly to $C$ by

$$\widetilde\gamma_b(Y)=Y^{\hat b}\prod_{c\in\Gamma}v_c^{(m_{b^{-1}c}-\hat b m_c)/d},$$

where $1\le\hat b<d$ represents $b$. The exponents in the product are integers. To check every composition, formally adjoin $Y_a^d=v_a$ independently over $S$ and let $\Gamma$ permute $Y_a\mapsto Y_{ba}$. The subalgebra on $Y=\prod Y_a^{m_a}$ is isomorphic to $C$: the $d$ monomials $Y^i$, $0\le i<d$, have distinct exponents in $Y_1$ modulo $d$, so are independent unit multiples of distinct monomials of the tensor basis. The displayed formulas are the restrictions of this group action. The large formal tensor is **not** computed. The deck generator $\tau(Y)=\zeta Y$ fixes $S$ and commutes with all the lifts, since $\gamma_b(\zeta)=\zeta^{\hat b}$. Descent gives $A=C^{\widetilde\Gamma}$, $A\otimes_R S=C$. Geometrically one can see the descent directly: $S$ first splits into $|\Gamma|$ components permuted regularly, each with $d$ distinct roots, and the invariants take one value per free $\Gamma$-orbit. The action of $\tau$ on these $d$ orbits is regular. This proves the rank and oriented torsor assertion.

**Why the translations are uniform, including when the residue degree shares a prime with $d$.** Fix $r\mid N$, a primitive $d$th root $\zeta$ over $\mathbb F_r$, and the embedding of the cyclotomic coefficient algebra sending $Z$ to that root. Write $f=\operatorname{ord}_d(r)$. The labels $a$ split into orbits under $a\mapsto ra$, each of length $f$. Choosing $v$ uniformly in the unit group means its value at one representative per orbit is independent uniform in $\mathbb F_{r^f}^\times$; consecutive values there are $r$th powers. Choose formal radical values $y_a^d=v_a$ along each orbit by $y_{ra}=y_a^r$ up to the last edge. Comparing arithmetic Frobenius of $Y$ with $\widetilde\gamma_r(Y)$ gives the ratio

$$\prod_a(y_a^r/y_{ra})^{m_a}.$$

Only the final edge of each orbit contributes. For its representative $a_0$ that contribution is $(v_{a_0}^{(r^f-1)/d})^{m_{r^{f-1}a_0}}$. This is a uniform $d$th root of unity since the finite-field unit group is cyclic and $m_{r^{f-1}a_0}$ is a unit modulo $d$. The contributions of different orbits are independent. The ratio is $\zeta^{rj}$ when the descended translation is $j$, since $\widetilde\gamma_r(\tau^jY)=\zeta^{rj}\widetilde\gamma_r(Y)$. Multiplication by $r$ is invertible modulo $d$, so $j$ is uniform. This calculation does **not** multiply a random translation by $f$, which could destroy surjectivity. CRT gives independence at $p,q$.

**Cost and public presentation.** The largest computed algebra in the construction has rank $d\varphi(d)$. Invertibility in $S$ is tested by the regular multiplication determinant; accept exactly units. A uniform basis vector of coefficients is a unit with probability at least $1-\varphi(d)(1/p+1/q)$ by a union bound. Unit inverses can be computed by the adjugate. Bases of invariants are obtained by solving the simultaneous linear equations $\widetilde\gamma_b(x)=x$ over $R$. To avoid selection bias, compute kernels with CRT-safe linear algebra: a Euclidean/field-elimination pivot that is a nonzero nonunit immediately **ends the factoring computation with a divisor**, rather than rejecting that sample and continuing as if nothing happened. Otherwise row elimination succeeds over both fields, with the free variables giving a basis. Multiplication and the deck action restrict to this basis. For proofs involving an exact sampling distribution one may formally continue any factor-return path using the factors; coupled with that exact process, the real procedure either has its specified behavior or already factored. This convention also applies below.

Oriented torsors over $R$ are classified by $(a_p,a_q)$: over a finite field the embeddings form a cyclic torsor, Frobenius acts by one translation, and a translation-equivariant identification at a basepoint commutes with Frobenius exactly when the translations agree. CRT joins the two identifications. Changing the basis by an independent uniform element of $\mathrm{GL}_d(R)$ therefore gives **exactly the same distribution of multiplication table, unit and deck matrix for all presentations of the same type** (orbit–stabilizer). Sample matrices by determinant rejection, with constant mean trials here. Disclose only this new table, not a change-of-basis witness or the Kummer sampling tape. A new basis is chosen each time the reduction asks for one.

Finally types can be added using only public arithmetic. On $A\otimes_R B$ take the invariants of $\tau_A\otimes\tau_B^{-1}$ and the residual deck action $\tau_A\otimes1$. Geometrically the orbit coordinate is $i+j$, hence the local translations add. The trivial torsor is $R^d$ with cyclically permuted factors; binary addition gives any scalar multiple in $C_d$. The intermediate rank is $d^2$, not $d$ to the power of the number of summands. Uses in [[sporadic-frobenius-readouts-factor-semiprimes]]. [Finite descent, including $d=9$ and residue degree 3](../checks/random_frobenius_torsors.py).
