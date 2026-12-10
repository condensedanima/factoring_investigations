---
id: cyclic-frobenius-square-subgroup-probe
title: Exact square-subgroup distance records selected trivial Frobenius places
kind: lemma
status: proved
quantifier: "all odd N>=3, cyclic unramified characters of prime-power degree d=h^f, and any finite list of quadratic unit selectors"
assumes: []
depends_on: []
superseded_by: null
tags: [Frobenius, cyclic-algebras, statistical-distance, quadratic-characters]
---

Write $R=\mathbb Z/N$. Let $A$ be the rank-$d$ cyclic étale algebra obtained from a quotient character $\phi$ of prime-power order $d=h^f$ on one or two small prime cyclotomic conductors, coprime to $N$. More generally any explicitly presented cyclic $C_d$-torsor suffices. Write $\phi(r)$ for the Frobenius translation, $\sigma$ for translation by $d/h$, and $E=A[\sqrt{D_1},\ldots,\sqrt{D_s}]$ for the tensor with the indicated quadratic algebras of unit discriminants. Draw independent uniform $w\in E^\times,z\in A^\times$. If $j$ is the number of **distinct** primes $r\mid N$ at which $\phi(r)=0$ and all $D_i$ are squares in $\mathbb F_r^\times$, then

$$\mathrm{TV}\big(\mathcal L(w^2),\mathcal L(w^2z\sigma(z))\big)=1-2^{-j(d-d/h)}.$$

The two laws are uniform on nested subgroups. At a nonzero Frobenius every residue-field factor is fixed by $\sigma$: any nonzero subgroup of $C_{h^f}$ contains the subgroup of order $h$. There $z$ and $\sigma(z)$ have identical quadratic signs, so their product is square. At trivial Frobenius there are $d$ copies of $\mathbb F_r$. On their independent signs, multiplication by the translate takes the form $I+P$ over $\mathbb F_2$, with $P$ a permutation of $d/h$ cycles of length $h$. The kernel is the sign vectors constant on each cycle; the image has dimension $d-d/h$. If a selector is nonsquare modulo $r$, every tensor residue field contains $\mathbb F_{r^2}$ and all original scalar signs are killed. If all are squares, the tensor only repeats the coordinates, preserving their image dimension. Reduction at odd prime powers detects unit squares by Hensel lifting and all residue signs lift; CRT makes the surviving local ranks additive. The formula follows from the index. Using the displayed quadratic algebra $R[\sqrt a]$ with conjugation gives the degree-two occurrence test for arbitrary explicit unit $a$, including the totally split algebra $a=1$ for testing nonemptiness.

For the cyclotomic inputs, sums over kernel orbits of the integral power basis $\zeta_t^i$ ($1\le i<t$), or its tensor at two distinct primes, give a basis and an explicit multiplication table and deck action. Away from the conductors base change separates the geometric embeddings and Frobenius gives the stated translation. Cubic and higher degrees do not require a local quadratic character oracle. All computations of the tables take polynomial time in the **values** of the conductors and in the tensor rank $2^s d$. For the logarithmic-bit applications these quantities are polynomially bounded in the binary input length. Once small input prime factors through $4(2^s d)\lceil\log_2(2N)\rceil$ have been removed, a uniform coefficient vector is a unit with probability $\ge3/4$ by the union bound on residue factors. Capped rejection yields ordinary fixed-size samplers to arbitrarily small inverse-polynomial TV error. Two independent copies amplify a nonzero exact distance to at least $3/4$, enough for the usual $1/3,2/3$ promise. None of this uses a small-prime existence theorem.

**Nonunit coefficients in joint characters.** For $\phi=L_{\ell,d}-jL_{t,d}$ use the *entire* tensor basis $e_{uv}=\zeta_\ell^u\zeta_t^v$ with $1\le u<\ell$, $1\le v<t$, not the powers of a chosen period. The kernel permutes this basis, so an integral element is invariant iff its coefficients are constant on each kernel orbit. The full orbit sums $B_b=\sum_{\phi(u,v)=b}e_{uv}$ therefore form a basis **of the invariant ring itself**, for every $j$, units and nonunits alike. Their products are invariant by multiplicativity of the action. To compute the products, reduce a zero exponent in either coordinate by $1=-\sum_{v=1}^{t-1}\zeta_t^v$ (and likewise at $\ell$), then read the common integral coefficient on each orbit. This requires no inversion of the kernel order, even after base change to the input ring.

For instance take $(\ell,t,d,j)=(5,13,4,2)$ with generators $2$ at both primes. Here $\sum_b B_b=1$ and $B_0+B_2=-(\zeta_5+\zeta_5^{-1})=(1-\sqrt5)/2$ in the usual complex embedding. Hence the product $(17-3\sqrt5)/2$ belongs to the invariant lattice: $B_1B_3=7+3(B_0+B_2)=10B_0+7B_1+10B_2+7B_3$. [Exact full-basis multiplication, including every $j\bmod4$](../checks/cyclotomic_orbit_sums.py).

[Local splitting and mask fixtures](../checks/character_to_factor_dec07.py), [tagged versus untagged degree-two counts](../checks/norm_root_probe.py). Uses in [[bounded-prime-factor-threshold-szk]], [[all-integer-nonadaptive-square-distance]], and [[density-one-factor-threshold-szk]].
