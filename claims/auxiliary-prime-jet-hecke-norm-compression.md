---
id: auxiliary-prime-jet-hecke-norm-compression
title: Polynomial-size 13-adic jet circuit for exponential-degree ring class polynomials H_{-7*9^k} and poly(log k, m) unit resultant powering
kind: theorem
status: proved
quantifier: "all k >= 1, m >= 1, and integers N coprime to 13 (D = 4*3^{k-1}, u = -3375, v = 16581375)"
assumes: []
depends_on: ["fixed-hecke-path-nullstellensatz-factoring","sparse-big-witt-coordinate-factoring"]
superseded_by: null
tags: ["ring-class-polynomials","p-adic-jets","isogeny-graphs","arithmetic-circuits","compression"]
---

Put $u = -3375$, $v = 16581375$, $H_k = H_{-7 \cdot 9^k}$, and $D = 4 \cdot 3^{k-1}$ ($k \ge 1$). Although $\deg H_k = D$ grows exponentially in $k$ (and $\log|H_k(v)| = \Theta(k D)$):
1. **Polynomial-size formal polynomial circuit modulo $13^m$.** The normalized polynomial $P_k(Z) = 13^{-D} H_k(v + 13 Z)$ lies in $\mathbb Z[Z]$ and admits a division-free arithmetic circuit as a formal polynomial over $\mathbb Z/13^m$ constructible in deterministic **$\operatorname{poly}(k, m)$** bit time (and evaluable at any $Z \in \mathbb Z/13^m$ in the same time, for growing $m$).
   *Proof.* Over $W = \mathbb Z_{13}[\sqrt 2]$ (residue field $\mathbb F_{169}$), lift the four simple source roots of $s(t) = (t+27)(t+243)^3/t^3 = v + 13x$ (bypassing the quadruple reduction $\Phi_3(5, Y) \equiv (Y-5)^4 \pmod{13}$), substitute into $h(t) = (t+27)(t+3)^3/t$, and normalize $G_a(x) = (g_a(v+13x)-v)/13$. Each branch preserves the filtration $(13, z)^m$ on the $169$ residue disks $x = c + z$, yielding a nonbacktracking transfer over at most $4 \cdot 169$ states in the finite jet ring $J_m = W[[z]]/(13, z)^m$ with gate entries in $Z$.
2. **Binary-exponent $\operatorname{poly}(\log(2k), m, \log(2N))$ evaluation of a factor-sensitive unit resultant modulo $13^m$.** For $13 \nmid N$, $B_{k,N} = \operatorname{Res}(P_k(Z), Z^3 - 2 N^3)$ is a $13$-adic unit satisfying
$$13^{3D} B_{k,N} \equiv H_k(v)^3 \pmod N,$$
   preserving the exact factor-splitting congruence of [[fixed-hecke-path-nullstellensatz-factoring]] at $k = 8\operatorname{bitlength}(N)$. On $\prod_{c \in \mathbb F_{169}} J_m^\times$, the multiplicative transfer $T$ is a group endomorphism of exponent dividing $E = 168 \cdot 13^m$, linearized over $O(169 m^2)$ explicit Teichmüller + $1 + b 13^a z^j$ generators into an integer matrix $M \bmod E$. Binary powering of the Chebyshev nonbacktracking recurrence $D_{j+1}(M) = M D_j(M) - 3 D_{j-1}(M)$ computes $B_{k,N} \bmod 13^m$ in deterministic **$\operatorname{poly}(\log(2k), m, \log(2N))$** time (without constructing $3^k$).
3. **Explicit valuation & factoring boundaries.** The guaranteed normalization $D$ is strictly less than $v_{13}(H_k(v))$ in general (at $k = 64$, $27090207655167962313445186994$ endpoints hit $x \equiv 0 \pmod{13}$), and $\log|H_k(v)| = \Theta(k D)$ blocks recovering $H_k(v) \bmod N$ from $13$-adic lifting. Separately, for [[sparse-big-witt-coordinate-factoring]], $N \mapsto a_N \bmod 25$ is discontinuous in the $5$-adic index $N$ even with $N \bmod 4$ fixed ($N=91$ gives $15$ while $37 q_b \to 91$ gives $20$), ruling out naive $5$-adic Mahler interpolation in the single variable $N$.

[Full proof and boundary analysis](../log/2026-12-09-algorithmic-crack.md); [Standalone PARI verification up to k=64 and k=10^18](../checks/algorithmic_crack.py).
