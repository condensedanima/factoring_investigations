---
id: moving-pure-cubic-norm-algorithm
title: Polynomial-bit rational norm witnesses in moving pure cubic fields and an unpaired seven-weight diagonal cubic point algorithm
kind: theorem
status: proved
quantifier: "all noncube d and nonzero m in Q^* supported on known primes p = 2 mod 3 (or arbitrary supplied prime factorizations with (d,m)_3 / Q(omega) split); all a in Q^*, r in Q for weighted Ryley"
assumes: []
depends_on: ["paired-diagonal-cubic-point-algorithm","prime-values-of-primitive-diagonal-cubics"]
superseded_by: null
tags: ["cubic-norms","central-simple-algebras","diagonal-cubics","rational-points","Ivanyos-Ronyai-Schicho"]
---

Let $d, m \in \mathbb Q^\times$ with $d$ not a rational cube, supported on **known** primes $p \equiv 2 \pmod 3$ (more generally, any known prime factorizations for which the degree-$3$ symbol algebra $A = (d, m)_3$ over $E = \mathbb Q(\omega)$ is locally split; inert support makes splitting automatic at all primes by Fermat's little theorem and cubic Hilbert reciprocity).
1. **Moving pure-cubic norm solver in polynomial bit time.** There is an unconditional randomized polynomial-bit-time algorithm (using **no** factoring oracle and requiring **no** bound on the discriminant, class group, or regulator of $K = \mathbb Q(\sqrt[3]{d})$) that outputs an explicit rational witness $g \in K^\times$ with $N_{K/\mathbb Q}(g) = m$.
   *Proof.* Rescale $d, m$ to integers $a, b$; the initial $\mathbb Z[\omega]$-order $\Lambda_0 = \bigoplus \mathbb Z[\omega] U^i V^j$ has trace-discriminant supported solely on the known primes dividing $3ab$. Applying Ivanyos's local maximal-overorder algorithm at those known primes yields a maximal $\mathbb Z[\omega]$-order in expected polynomial bit time; applying Ivanyos–Rónyai–Schicho over the **fixed** base field $E = \mathbb Q(\omega)$ ($[E:\mathbb Q]=2, |\Delta_E|=3, n=3$, handling rank-2 zero-divisors via right identity $e$ and $1-e$ without restarting maximalization) yields an explicit isomorphism $A \xrightarrow{\sim} M_3(E)$ and $g_E \in KE^\times$ with $N_{KE/E}(g_E) = m$. Descending via $g = m / (g_E \tau(g_E)) \in K^\times$ gives $N_{K/\mathbb Q}(g) = m^3 / m^2 = m$.
2. **Genuinely unpaired seven-weight + primitive five-tail diagonal cubic point finder.** For any $7$ distinct rational nodes $s_i$, solving the $7 \times 7$ Vandermonde system $\sum c_i s_i^k = (1, 0, 0, d, 0, 0, -8d^2)$ yields the exact identity
$$\sum_{i=1}^7 c_i\bigl(X + s_i Y - \tfrac12 s_i^2 Z\bigr)^3 = X^3 + d Y^3 + d^2 Z^3 - 3 d X Y Z = N_{K/\mathbb Q}(X + Y\theta + Z\theta^2).$$
   Appending $-m W^3$ (or any fixed-length primitive diagonal block $\sum_{j=1}^k b_j T_j^3$, $k \ge 5$, via [[prime-values-of-primitive-diagonal-cubics]]) yields an unconditional factor-free polynomial-bit first-point algorithm. Unlike [[paired-diagonal-cubic-point-algorithm]], for infinitely many pure cubic fields (e.g. $d \equiv 5 \pmod M$, $s_i = i-1$, $m=17$) all $8$ weights and all $28$ unordered pair products have **distinct rational cube classes**, so no $4$-coordinate sublist is paired even up to rational cube scaling.
3. **Six-distinct-prime moving-ratio family and weighted Ryley.** The same moving-norm algorithm solves six distinct primes $p,q,r,s,u,v \equiv 2 \pmod 3$ with $r+s = cp, u+v = cq$ ($c = 2\ell^2$, infinite by complexity-one Green–Tao; e.g. $(5,11,17,1193,29,2633)$ with primitive point $(-418451,321739,264,264,17,17)$). Independently, an elementary constant-operation tangent-chord descent solves $x^3 + y^3 + a z^3 = r$ over $\mathbb Q$ for all $a \in \mathbb Q^\times, r \in \mathbb Q$ using at most $25$ integer trials.

[Full proofs](../log/2026-12-09-prime-diagonal-cubic-attack.md); [Standalone SymPy/PARI verification](../checks/prime_diagonal_cubic_attack.py).
