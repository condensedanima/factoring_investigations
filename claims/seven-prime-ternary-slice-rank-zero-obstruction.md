---
id: seven-prime-ternary-slice-rank-zero-obstruction
title: Certified everywhere-locally-soluble reachable ternary prime slice with no rational point
kind: counterexample
status: proved
quantifier: "single explicit reachable instance from the seven-prime reduction (2, 5, 11, 17, 23, 29, 41) with tail prime 317 = 11*2^3 + 17*2^3 + 23 + 29 + 41"
assumes: []
depends_on: ["arbitrary-diagonal-cubic-to-known-primes","moving-pure-cubic-norm-algorithm"]
superseded_by: null
tags: ["diagonal-cubics","Hasse-principle-failure","two-descent","elliptic-curves","counterexample"]
---

In the seven-prime diagonal reduction of [[arbitrary-diagonal-cubic-to-known-primes]], sampling a prime $h \equiv p_1 \pmod 9$ from the five-coordinate tail $p_3 Z_3^3 + \dots + p_7 Z_7^3$ always makes the ternary slice $p_1 X^3 + p_2 Y^3 = h Z^3$ everywhere locally soluble, and [[moving-pure-cubic-norm-algorithm]] always solves the full norm equation $N_{\mathbb Q(\sqrt[3]{p_2/p_1})/\mathbb Q}(g) = h/p_1$. However, **universal global solubility of the reachable ternary slice is false**.

**Explicit counterexample.** On the seven primes $(2, 5, 11, 17, 23, 29, 41)$ (all $\equiv 2 \pmod 3$), the tail attains
$$317 = 11 \cdot 2^3 + 17 \cdot 2^3 + 23 + 29 + 41 \equiv 2 \pmod 9.$$
The resulting ternary slice
$$2 X^3 + 5 Y^3 = 317 Z^3$$
is **everywhere locally soluble** (at $2, 5, 317$ by bijective cubing + Hensel; at $3$ since $317/2 \equiv 1 \pmod 9$ is a $\mathbb Q_3$-cube; at all other primes by Hasse–Weil + Hensel; and over $\mathbb R$), yet has **no nonzero rational solution**.

**Unconditional proof (exact 2-descent).** For any distinct primes $p, q, h \equiv 2 \pmod 3$ with $D = pqh$, the rational map $U = -4pq X Y / Z^2$, $V = 4pq(p X^3 - q Y^3) / Z^3$ identifies rational points on $p X^3 + q Y^3 = h Z^3$ bijectively with affine rational points $(U, V)$ on the Mordell curve $E'_D : V^2 = U^3 + 16 D^2$ satisfying $U \ne 0$ and $(V + 4D)/(8 p^2 q) \in (\mathbb Q^\times)^3$. At $(p, q, h) = (2, 5, 317)$, $D = 3170$, PARI/GP exact algebraic 2-descent (`ellrank(ellinit([0,0,0,0,16*3170^2]))`) unconditionally certifies rank bounds $[0, 0]$ and torsion order $3$ ($\{\infty, (0, \pm 12680)\}$), so no rational point with $U \ne 0$ exists.

This pins down the exact residual obstacle for solving general seven-prime diagonals via five-block prime sampling: finding a Mordell-curve point in the prescribed cube descent class $(V + 4D)/(8 p^2 q) = (X/Z)^3$ (which can fail even on locally soluble reachable slices).

[Full derivation](../log/2026-12-09-prime-diagonal-cubic-attack.md#exactly-what-is-missing-on-the-sampled-ternary); [Standalone verification](../checks/prime_diagonal_cubic_attack.py).
