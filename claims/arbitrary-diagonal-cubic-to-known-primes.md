---
id: arbitrary-diagonal-cubic-to-known-primes
title: Unconditional factor-free routing reduces arbitrary diagonal cubics to distinct known primes 2 mod 3
kind: theorem
status: proved
quantifier: "each fixed t >= 1; every rational diagonal cubic in m(t) = O(t) variables (explicit graph-free m(7) = 166), with no pairwise-coprimality or primitive-block hypothesis"
assumes: []
depends_on: ["prime-values-of-primitive-diagonal-cubics","constructive-cubic-to-diagonal-reduction"]
superseded_by: null
tags: ["diagonal-cubics","cubic-hypersurfaces","superconcentrators","rational-points","constructive-arithmetic"]
---

For each fixed $t\ge 1$, there is an unconditional factor-free Las Vegas polynomial-bit algorithm that, given **any** rational diagonal cubic $\sum_{i=1}^{m(t)} a_i X_i^3$ in $m(t)=O(t)$ variables (with no pairwise-coprimality or primitive-block assumption), either outputs a nonzero rational zero or constructs a rational linear embedding and nonzero scalar restricting the form to
$$p_1 Z_1^3 + \cdots + p_t Z_t^3$$
for **distinct known primes** $p_j\equiv 2\pmod 3$. An explicit graph-free construction uses $m(t)=4t+(3t-2)+4\binom{t}{2}+\binom{t}{3}$, giving **$m(7)=166$ variables for seven known primes**.

**Proof outline.** Clear denominators, absorb signs into variables, and reserve $4t$ untouched coordinates (4 per output block, with one designated anchor per block) plus buffer coordinates and $m\ge 3t-2$ payload coordinates. Compute a deterministic gcd-free basis $\{g_b\}$ of all coefficients (no factoring). On the payload, shift each $g_b$ by its most frequent exponent residue mod $3$ via rational cube-root coordinate scalings so every $g_b$ has at least $\lceil m/3\rceil\ge t$ unit payload coordinates. Write $D=2\prod_{j=1}^t c_{\mathrm{anchor},j}$; on each coprime support part of $D$, route $t$ unit payload sources to the $t$ output columns via CRT.

To cancel the induced mixed cubic terms exactly without factoring or quadratic solvers while keeping every added buffer coordinate $\equiv 0\pmod D$:
1. **Triple gadget (1 fresh buffer per triple):** For each triple $(i,j,k)$ with polar coefficient $T_{ijk}$ (monomial coefficient $6T_{ijk}$) and buffer coefficient $c=c_{ijk}$, choose CRT selector modulus $M=\lambda^3\prod c_{ijk}$ (with $\lambda=DC$ for the binary-gadget denominator $C$ below) so $c\lambda^3\mid T_{ijk}$, and substitute $\lambda Z_i+\lambda Z_j-\lambda(T_{ijk}/(c\lambda^3))Z_k$ in the dedicated row. This cancels $6T_{ijk}$ exactly and produces only pair terms divisible by $\lambda^3$.
2. **Binary gadget (4 fresh positive buffers per pair):** On $c_1 x_1^3+\cdots+c_4 x_4^3$, set $\ell_i=1/c_i$, first column $x=(\ell_1,-\ell_2,\ell_3,-\ell_4)$, so the two mixed polar forms in the second column $y$ are $L(y)=\sum\ell_i y_i$ and the coefficient-independent split quadric $Q(y)=y_1^2-y_2^2+y_3^2-y_4^2$. With $a=\ell_1+\ell_2>0$, $b=\ell_3+\ell_4>0$, the vector $u=(b,b,-a,-a)$ satisfies $L(u)=Q(u)=0$ and $B_Q(u,\cdot)$ is linearly independent of $L$ (determinant $-ab\ne 0$ on $z_3=z_4=0$). Solving $L(z)=r, B_Q(u,z)=1$ linearly and setting $y=z+\tfrac12(s-Q(z))u$ cancels arbitrary pair polar targets $(r,s)$ with a target-independent denominator $C$; scaling by $\lambda=DC$ keeps all entries integral and $0\pmod D$.
3. **Linear $m(t)=O(t)$ bound:** Route the $3t-2$ payload sources through a constant-degree linear-size [Alon–Capalbo superconcentrator](https://www.tau.ac.il/~nogaa/PDFS/acapsuper3.pdf) split into $O(t)$ binary switches, applying the 4-buffer binary gadget at each switch.

Appending the $4t$ untouched coordinates yields $t$ disjoint **primitive** 5-blocks; running [[prime-values-of-primitive-diagonal-cubics]] on each block (excluding prior primes) gives the $t$ distinct known primes $p_j\equiv 2\pmod 3$. Composing with [[constructive-cubic-to-diagonal-reduction]] removes the coefficient-content obstruction completely: any polynomial-bit point finder on $t$ distinct known primes $2\pmod 3$ yields an unconditional factor-free polynomial-bit point finder for every smooth cubic in $2^{O(t)}$ variables and every rational cubic (smooth or singular) in $O(t^6)$ variables. Moreover, at $t=7$, imposing $h\equiv p_1\pmod 9$ on the 5-prime tail samples a smooth **everywhere locally soluble** ternary cubic slice $p_1 X^3+p_2 Y^3=h Z^3$ with known prime coefficients (global point finding on that slice remains open).

[Full proof](../log/2026-12-09-mukai-and-wildcard-wave.md); [standalone routing and cancellation verification](../checks/mukai_and_wildcard_wave.py).
