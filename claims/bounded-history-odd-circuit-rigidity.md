---
id: bounded-history-odd-circuit-rigidity
title: Bounded qubit-history odd-modulus circuits with fixed multiplications collapse to public phases and Jacobi symbols
kind: obstruction
status: proved
quantifier: "fixed coherent qubit-history count and fixed t native multiply-add/square-add gates over odd semiprimes N=pq, measuring qubit outcomes and fixed native-coordinate equations"
assumes: []
depends_on: ["pure-odd-circuit-gcd-rigidity"]
superseded_by: null
tags: ["Weil-II","Poincare-duality","quantum-circuits","quadratic-residuosity"]
---

Fix $t$ native multiply-adds/square-adds and a constant bound on coherent qubit histories (e.g., $a$ initial $|+\rangle$ qubits and $h$ internal qubit Hadamards, giving at most $2^{a+h}$ paths per outcome). Every measurement probability of the qubit registers—jointly with any fixed number of native-coordinate linear equations—admits a classical polynomial-time additive estimator (or a finite public algebraic stratum test exposes a factor by gcd) up to $O_{h,t}(p^{-1/2}+q^{-1/2})$. In particular, constant coherent histories cannot produce local $(1+\chi_r(\mu))/2$ quadratic-residuosity separation on odd $\mathbb Z/N$, extending [[pure-odd-circuit-gcd-rigidity]] from diagonal probabilities to cross-branch overlaps. This does not cover arbitrary bit postprocessing of the entire native measurement word.

Each path-pair overlap factors by CRT into $\alpha_{p,\psi_p}\alpha_{q,\psi_q}$ with $\psi_r(v)=e_r((N/r)^{-1}v)$. Transporting the $\le 2t$ cubic phases as in [[pure-odd-circuit-gcd-rigidity]] and peeling the residual Gaussian scalar (either yielding $O(r^{-1/2})$ directly when the vacuum support dimension exceeds $2\sum a_i$, or leaving bounded format) gives $\alpha_{m,\psi}=R^{-D'/2}\sum_{X(\mathbb F_R)}\psi_m(F_0)$ in the complex unit disk for all extensions $R=r^m$ and all nontrivial characters. If $D'$ is odd, multiplying by a conjugate normalized quadratic Gauss sum adds $-w^2$ to $F_0$ and makes the exponent an integer $d$; across $p,q$ the undone Gauss factors recombine into the public normalized quadratic Gauss sum over $N$.

The trace formula and Deligne's Weil II write $A_{m,\psi}=\sum n_i\lambda_i^m$ with uniformly bounded multiplicity and $|A_{m,\psi}|\le 1$. Cesàro mean squares exclude $|\lambda_i|>1$ and give $\sum_{|\lambda_i|=1}n_i^2\le 1$, leaving either $0$ or a single unit-circle term $c\lambda^m$ ($c=\pm 1$). At the base prime, all power sums lie in $E=\mathbb Q(\zeta_r)$, so Galois over $E$ fixes the unique top-weight root $\beta=r^d\lambda\in\mathcal O_E$. Every conjugate has modulus $r^d$, its norm is supported only at $r$, and $(r)$ is totally ramified in $E$, so $\lambda$ is a unit with all conjugates on the unit circle; Kronecker's theorem forces $\lambda=\sigma\zeta_r^A$ ($\sigma\in\{\pm 1\},A\in\mathbb F_r$).

Inverting over all nontrivial characters gives $H_m(z)=\#\{F=z\}/R^d-\#X/R^{d+1}$ with $\sum_z H_m(z)^2\le 1$ by Parseval, so at most one geometric fiber $z=A$ has nonzero weight-zero rank (rational over the parameter field). Stratifying $H_m(z)$ over characteristic zero into signed counts of smooth **projective** families puts weight zero purely in even cohomology $H^{2d}(d)$. Hard Lefschetz and Poincaré duality equip each such even cohomology with a nondegenerate symmetric pairing, making the virtual weight-zero determinant (which cancels paired roots and equals $\sigma$) a quadratic étale character—locally a Legendre symbol $(\Delta(\theta,z)/r)$ on shrunk strata. Univariate polynomial gcd mod $N$ on the constructible fiber recovers $A\bmod N$ or exposes a factor; CRT then recombines the two primes into the public phase $e_N(A)$ and public Jacobi symbol $(\Delta(\theta,A)/N)$.

[Full proof](../log/2026-12-09-billed-casts-and-ancilla.md#5-bounded-histories-the-leading-overlap-is-a-public-phase-proof); [finite checks](../checks/billed_casts_and_ancilla.py).
