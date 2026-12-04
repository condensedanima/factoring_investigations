---
id: quartic-slope-rational-residue-obstruction
title: Rational congruence data leave many possible quartic slope residues
kind: obstruction
status: proved
quantifier: "each fixed finite set of primes ell = 3 mod 4, each fixed rational modulus, arbitrarily large 1-mod-4 semiprimes with twist 2"
assumes: []
depends_on: [quartic-trace-ratio]
superseded_by: null
tags: [complex-multiplication, ray-classes, quartic-interference]
---

Let $S$ be a nonempty fixed finite set of odd primes $\ell\equiv3\bmod4$ and let $m$ be any fixed positive integer. There is **one** reduced residue class of $N\bmod m$ and one fixed prime $s\equiv1\bmod8$ such that, among $N=rs$, $r\equiv5\bmod8$ prime, the coordinates of the hidden target of [[noisy-quartic-slope-recovery]] at $a=2$ take at least $\lceil(\ell-1)/4\rceil$ different values at each $\ell\in S$, with the choices **independent** across $S$. Each such tuple occurs infinitely often. This is not a bound for algorithms using the other bits of $N$ or for moduli growing at a specified rate with $N$.

**Construction.** Fix $s\nmid 2m\prod S$ using Dirichlet's theorem. In $\mathbb F_{\ell^2}=\mathbb F_\ell[i]$, the norm-one group has $\ell+1$ elements $u+iw$, since the norm map on finite fields is onto. At most two have $u=0$; each value $t=w^2/u^2$ among the rest has at most four preimages: $t\ne-1$ and $u^2=1/(1+t)$. Any chosen norm-one residue lifts to one of norm $1$ modulo any power $\ell^e$, because at least one of the partial derivatives $2u,2w$ is a unit. At all other odd prime powers of $m$ use the Gaussian residue $1$. At the 2-part prescribe $1+2i$ to precision at least 8, and at least the 2-part of $m$. These prescriptions are compatible by CRT in $\mathbb Z[i]$ and define an invertible Gaussian residue $\alpha$ modulo a rational multiple $M$ of $8m\prod S$. Its norm is always $5$ at the 2-part and $1$ at every odd prime power dividing $m$, regardless of the chosen slopes. Here 'at the 2-part' means congruent to the integer $5$ modulo the prescribed power of 2.

The ray class of $(\alpha)$ modulo $M$ contains infinitely many degree-one prime ideals: apply the ray class field isomorphism and [Chebotarev, Theorem 28.9](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf); prime ideals over inert rational primes have norms that are squares and Dirichlet density zero. As $\mathbb Z[i]$ is a PID, each chosen prime ideal has a generator $U+iW\equiv\alpha\pmod M$ (multiply $\alpha$ by the ray-principal generator of the ideal quotient). Its norm $r=U^2+W^2$ is a rational prime, $U$ odd, $W$ even, $r\equiv5\bmod8$. Discard $r=s$. Quadratic reciprocity gives $(2/r)=-1$ and $(2/s)=1$. By [[quartic-trace-ratio]] the squared trace ratio equals $W^2/U^2$ exactly, so it has the prescribed reductions; $N=rs$ stays in the same reduced class modulo $m$.

For example, when $S$ consists of a single prime $\ell\ge11$, the assertion that $N\bmod 8\ell$ uniquely specifies the slope is false even on the fixed-twist promise. Genus or rational-symbol information depending on a fixed modulus cannot supply the missing choice. This does **not** rule out useful predictions for varying $\ell$ from a single high-precision computation involving the full $N$.
