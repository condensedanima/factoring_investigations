---
id: shor-measured-index-rank
title: The approximate matrix rank of the measured Shor index at its significance cut is the odd order part up to constants
kind: obstruction
status: proved
quantifier: "all odd N>=3, all modular units, natural balanced significance cut, each fixed total-variation error strictly between zero and one"
assumes: []
depends_on: []
superseded_by: null
tags: [Shor, classical-simulation, approximate-rank, tensor-networks]
---

Let $r=du$ with $d$ a power of two and $u$ odd, $A=2^{\lceil\log_2N\rceil}$ and $N^2\le Q<2N^2$ dyadic. Arrange the probabilities of the ordinary Fourier index $J=iB+\ell$ as a matrix on $A$ rows and $B=Q/A$ columns. Among probability matrices at TV distance at most $0<\epsilon<1$, its minimum ordinary real rank is $\Theta_\epsilon(u)$. This is a restriction on the representation of the *measured output*, not on arithmetic sampling from it.

**Proof.** The index law first picks $h$ uniformly modulo $r$ and then measures the length-$Q$ Fourier transform of the phase $h/r$. At signed integer offset $s$ from the nearest grid point $z_h$ its probability conditional on $h$ is at most $b_s^2$, where $b_0=1$ and $b_s=1/(2|s|-1)$ otherwise, by the Dirichlet kernel. Total conditional tail outside $|s|\le D$ is at most $1/D$ for $D\ge1$ (sum the inverse squares, or telescope $2/(2s-1)^2\le 1/(s-1)-1/s$ for $s\ge2$).

Let $M_s$ count the centers $z_h+s\pmod Q$ in the matrix. Its maximum row sum is one: consecutive rounded centers are at least $\lfloor Q/r\rfloor\ge B$ apart. The maximum column sum is $d$: the columns are the rounded $B((A/d)h\bmod u)/u$ modulo $B$, where $A/d$ is coprime to $u$, and $B\ge u$ since $u\le\varphi(N)/2\le 2^{\lceil\log_2 N\rceil-1}$ (units have even group size). Shifts preserve these bounds. Hence $\|M_s\|_{2\to2}\le\sqrt d$.

For a trial probability matrix $F$ of rank $w$ and marginals $R,C$, the scaled matrix $G_{ij}=F_{ij}/\sqrt{R_i C_j}$ has operator norm at most one by Cauchy–Schwarz for joint expectations; omit zero rows/columns. Its nuclear norm is at most $w$. For nonnegative $M$, two applications of Cauchy–Schwarz/duality give $\sum M_{ij}\sqrt{F_{ij}}\le(\langle M,G\rangle\langle M,\sqrt R\sqrt C^{\,t}\rangle)^{1/2}\le\|M\|\sqrt w$. Drop the offset tail from the common mass of the two laws and bound each remaining minimum by its geometric mean. Since $M_s$ is integer and $\sum_{|s|\le D}b_s\le1+2\sum_{j=1}^D 1/j$, this yields
$$1-d_{TV}(P,F)\le 1/D+(1+2\textstyle\sum_{j=1}^D1/j)\sqrt{w/u}.$$
Choose $D$ depending only on $1-\epsilon$ for the lower bound. For the upper bound the exact lag expression gives $P_{Q,du}(j)=d^{-1}P_{Q/d,u}(j\bmod(Q/d))$. Truncate each of the $u$ reduced centers to $2D+1$ nearby labels, moving its discarded mass to its nearest label. The error is $\le 1/D$. Lifting repeats a block of rows; the rank is at most the number $(2D+1)u$ of retained reduced atoms. This proves both bounds. For $N=3^m,a=4$, $u=3^{m-1}$ by the binomial theorem, even though the order on this family is trivial to calculate.

[Proof with deletion of middle bits and arithmetic sampler](../log/quantum-wave-symbolic.md); [direct small-QFT checks](../checks/quantum_wave_symbolic.py). No lower bound for other bit orderings or universal classical simulation follows.
