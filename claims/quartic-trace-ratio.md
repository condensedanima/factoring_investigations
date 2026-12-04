---
id: quartic-trace-ratio
title: One 2-adic quartic-twist trace ratio determines a semiprime factor
kind: lemma
status: proved
quantifier: "all N = pq with distinct primes p,q both 1 mod 4 and a unit a of Jacobi symbol -1, given the specified ratio"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, complex-multiplication, jacobi-sums, quantum-inspired]
---

# One 2-adic quartic-twist trace ratio determines a semiprime factor

For a unit $b$ put $T_N(b)=\sum_{x\bmod N}((x^3-bx)/N)$, with Jacobi zero on nonunits; this is a signed integer, not a point-count oracle assumed free. Fix a unit $a$ with Jacobi symbol $-1$. Given $T_N(1),T_N(a)$, one obtains a prime factor exactly as $(A^2+C^2)/\gcd(A,C)^2$, where $A=|T_N(1)|$, $C=|T_N(a)|$. Even their **single ratio** $m=(T_N(a)/4)/(T_N(1)/4)\bmod 2^k$ suffices when $2^k$ exceeds the prime $r$ at which $a$ is a nonsquare. In particular $2^k>N/5$ suffices without knowing $r$ and $2^k>\sqrt{2N}$ suffices when the larger prime is at most twice the smaller. Decoding is deterministic polynomial bit time for $k=O(\log N)$.

**Local calculation.** CRT gives $T_N(b)=T_p(b)T_q(b)$. At a prime $r\equiv1\pmod4$ let $\chi$ be either quartic character, $\lambda=\chi^2$. Group by $y=x^2$: the sum of $\lambda(x)$ over the fiber is $\chi(y)+\bar\chi(y)$. Since $\lambda(-1)=1$, substituting $y=bt$ yields $T_r(b)=2\operatorname{Re}(\bar\chi(b)J(\chi,\lambda))$. Indeed $\chi(b)\lambda(b)=\bar\chi(b)$. The [Jacobi-sum norm identity, Cor. 2.5](../papers/conrad-gauss-jacobi.pdf#page=3) gives $J=U_r+iW_r$ with coprime nonzero integers $U_r,W_r$ and $U_r^2+W_r^2=r$. Thus $|T_r(b)|=2|U_r|$ for a square and $2|W_r|$ for a nonsquare. Exactly one local coordinate flips between $1$ and $a$. If it flips at $r$ and $s=N/r$, then $(A,C)=4|U_s|(|U_r|,|W_r|)$, proving the integer formula.

**Parity and the denominator.** In $T_r(b)$ the terms at $x$ and $-x$ agree. Among the $(r-1)/2$ pairs away from zero, an even number in total, exactly one pair has a zero term iff $b$ is a square; every other pair contributes $\pm2$. Thus $T_r(b)/2$ is odd iff $b$ is a square. Consequently $T_N(b)/4$ is an integer, odd iff $b$ is a square modulo $N$. In particular $T_N(1)/4$ and $U_r,U_s$ are odd. On arbitrary positive-Jacobi inputs, knowing $T_N(b)\bmod8$ already decides quadratic residuosity; this is not a proof that quadratic residuosity is factoring-equivalent.

**Decode the residue.** Cancellation of the odd $U_s$ in the ratio gives $m\equiv\pm W_r/U_r\pmod {2^k}$. The lattice $\{(x,y):y\equiv mx\pmod{2^k}\}$ contains the primitive vector $(U_r,\pm W_r)$ of squared length $r$. Every independent vector has length at least $2^k/\sqrt r$ by the determinant, strictly greater than $\sqrt r$ under the hypothesis. The shortest squared length is therefore $r$, found by exact two-dimensional Gauss reduction. The output is checked by division. An ordinary quadratic twist ($a^2$ in place of $a$) will not switch the coordinates. The missing mathematical operation is evaluating this one residue **from $N,a$** faster than factoring. Compare [Dieulefait–Jiménez Urroz](../papers/dieulefait-urroz.md) for earlier factorization reductions using point counts of curves and twists; no priority is asserted.

Finite check, separate from the proof: [direct global character sums and lattice decoding](../checks/quartic_trace_ratio.py) for four fixed semiprimes. It tests both directions of the twist and the positive-Jacobi nonsquare control.

**One more dyadic digit.** For a negative-Jacobi twist, $T_N(a)=\pm4U_sW_r$, where $r$ is the flipped prime and $U_s$ is odd. Thus $T_N(a)\equiv8\bmod16$ precisely when $r\equiv5\bmod8$: $U_r^2\equiv1\bmod8$ and $W_r^2\equiv4\bmod8$ exactly when $v_2(W_r)=1$. On $p\equiv1,q\equiv5\bmod8$ and a positive-Jacobi unit $b$, take $a=2b$. Then this digit is 8 iff $b$ is square at both primes, and 0 iff it is nonsquare at both. This is a reduction from quadratic residuosity on this family, not a claim that the digit itself recovers a factor. The full ratio can also be replaced by sparse predictions modulo odd auxiliary primes: [[noisy-quartic-slope-recovery]].
