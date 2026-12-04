---
id: unfiltered-square-probe-kernel
title: All rational-square dependencies of supplied probes are visible without factoring the probe values
kind: lemma
status: proved
quantifier: "all finite lists of positive integer values; splitting criterion on products of two distinct 3 mod 4 primes with the stated unit probes"
assumes: []
depends_on: [blum-square-relations-rank]
superseded_by: null
tags: [factoring, square-congruences, large-primes, blum-semiprimes]
---

# All rational-square dependencies of supplied probes are visible without factoring the probe values

Given positive integers $v_1,\ldots,v_m$ in binary, compute in deterministic polynomial time the **entire** binary space of $t$ for which $\prod_i v_i^{t_i}$ is an integer square. Prime factorizations, bounds on the cofactors, and smoothness are unnecessary. In particular if $N=pq$ with distinct $p,q\equiv3\pmod4$ and $x_i^2\equiv v_i\pmod N$ with all $x_i$ units, determine whether **any** such dependency gives a factor via its positive integer square root, and exhibit one if it does. This is completeness for rational square products of the supplied values, not for all modular-square combinations or for an unknown probe family.

**Proof.** Use a gcd-free basis: write $v_i=\prod_j b_j^{A_{ij}}$ for pairwise coprime integers $b_j>1$. One elementary construction starts with the distinct input values exceeding 1. For any two different noncoprime values $a,b$, replace them by the distinct nonunit entries of $a/g,b/g,g$ for $g=\gcd(a,b)$, retaining the other entries. The new set still multiplicatively spans the old set, and the product of its distinct values decreases by a factor at least 2 per operation. Thus there are at most $\sum_i\log_2 v_i$ operations. The final exponents are recovered by exact division in polynomial bit time. For a much faster implementation see [Bernstein, *Factoring into coprimes in essentially linear time*](https://cr.yp.to/coprimes.html).

Whenever $b_j$ is a square replace it by $\sqrt{b_j}$ and double column $j$ of $A$; repeat until no block is a square. Coprimality is preserved and each remaining block has at least one prime valuation odd. Such a prime occurs in no other block. Hence the product for $t$ is a rational square if and only if **each** coordinate of $A^Tt$ is even. This is the binary kernel; the case of empty columns or input values 1 needs no exception. For the promised Blum input, use the Jacobi bits of the $b_j,x_i$ in [[blum-square-relations-rank]]. Its augmented-rank test then applies to every rational-square dependency, including all shared-large-cofactor cycles simultaneously, not merely those one sieve happened to retain. Positivity fixes the square root; a global sign cannot change a split on a Blum semiprime. Complexity is polynomial in the *total input length*, so it says nothing about the number of window points needed for a split.

**Finite test:** [all window rows, including composite and private square cofactors](../checks/near_square_all_rows.py); [parameters and results](../log/2026-12-03-lead-viability.md). A failed rank test in this unfiltered experiment cannot be rescued merely by recognizing more factors of the same positive values.
