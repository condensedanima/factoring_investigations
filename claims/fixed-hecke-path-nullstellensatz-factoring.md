---
id: fixed-hecke-path-nullstellensatz-factoring
title: A fixed N-independent CM sequence and O(log N)-step 3-isogeny path ideal isolate one hidden factor
kind: theorem
status: proved
quantifier: "all odd distinct-prime semiprimes N = rs coprime to 42 with (N/7) = -1 (unconditional), and all odd semiprimes coprime to 6 using small t = 7 mod 24 with (N/t) = -1 (under Dirichlet GRH)"
assumes: []
depends_on: ["cerednik-drinfeld-mixed-order-and-cm-resultants"]
superseded_by: null
tags: ["Shimura-curves","isogeny-graphs","Nullstellensatz","Brandt-matrices","factoring"]
---

Put $u=-3375$ ($D=-7$) and $v=16581375$ ($D=-28$, conductor $2$ in $\mathbb Q(\sqrt{-7})$), and define the **fixed, $N$-independent** integer sequence
$$C_k=\Phi_{3^k}(u,v)=H_{-7\cdot 9^k}(v)\qquad(k\ge 1).$$
For every odd distinct-prime semiprime $N=rs$ coprime to $42$ with $(N/7)=-1$ ($r$ inert and $s$ split in $\mathbb Q(\sqrt{-7})$, $n=\operatorname{bitlength}(N)$):
1. $\gcd(N, C_{8n})=r$ unconditionally;
2. The $L=8n$-step path-graph polynomial ideal $I=(\Phi_3(u,z_1),\Phi_3(z_1,z_2),\dots,\Phi_3(z_{L-1},v))\subset(\mathbb Z/N)[z_1,\dots,z_{L-1}]$ (treewidth $1$, degree $4$ in each variable, $N$-independent coefficients) satisfies
$$I\cap(\mathbb Z/N)=(r),$$
so **every** nonzero constant modulo $N$ in $I$ (any nontrivial mod-$N$ Nullstellensatz certificate) splits $N$.

**Proof.** At the split prime $s$, both $u$ and $v$ reduce to ordinary curves in $\mathbb Q(\sqrt{-7})$ with distinct $2$-conductors ($1$ vs $2$); a $3$-isogeny preserves the $2$-adic endomorphism order, so $I$ has no geometric solution over $\overline{\mathbb F}_s$ (nor over $\mathbb C$). At the inert prime $r\ge 5$, both reduce to supersingular curves. For the normalized $3$-isogeny transition matrix $P=A/4$ (Deuring mass $(r-1)/12$, weights $w_E\le 3$, stationary mass $\pi_E\ge 4/(r-1)$), Deligne–Pizer's Ramanujan bound $|\lambda|\le 2\sqrt 3$ on nontrivial eigenvalues gives $|P^L_{ab}-\pi_b|\le(\sqrt 3/2)^L\sqrt{\pi_b/\pi_a}$. Since $(\sqrt 3/2)^8=81/256<1/2$, $L=8n$ guarantees $P^L_{ab}>0$ unconditionally for all $r\ge 5$. For nonbacktracking cyclic $3^k$-walks $D_k$, the Chebyshev bound $(k+1)3^{-k/2}<2^{-n}$ at $k=8n$ likewise guarantees positivity; since $3$ is inert in $\mathbb Q(\sqrt{-7})$, the $4\cdot 3^{k-1}$ cyclic $3^k$-neighbors of $u$ exhaust the distinct roots of $H_{-7\cdot 9^k}$, yielding $\Phi_{3^k}(u,X)=H_{-7\cdot 9^k}(X)$ identically over $\mathbb Z[X]$. CRT and Hilbert's Nullstellensatz give $I\cap(\mathbb Z/N)=(r)$.

The same argument with endpoints $(H_{-t},H_{-4t})$ for $t\equiv 7\pmod{24}$, $(N/t)=-1$ covers all odd semiprimes coprime to $6$ (with $t=O(\log^6(24N))$ under Dirichlet GRH). On principally polarized abelian surfaces $E^2\to (E')^2$, the same $2$-adic center invariance excludes all $(3,3)$-isogeny paths at $s$, not just product paths. Computing $C_{8n}\bmod N$ or a nonzero constant in $I\cap(\mathbb Z/N)$ in polynomial time remains open.

[Full proof and spectral bounds](../log/2026-12-09-shimura-varieties-attack.md#3-a-fixed-smooth-index-sequence-a-short-system-over-mathbb-zn); [Sage/PARI verification](../checks/shimura_varieties_attack.py).
