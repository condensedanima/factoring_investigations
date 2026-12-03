---
id: blum-square-relations-rank
title: One extra binary column detects useful square dependencies on Blum semiprimes
kind: lemma
status: proved
quantifier: "all products of two distinct primes 3 mod 4; every finite collection of supplied unit square relations with integer exponents"
assumes: []
depends_on: [blum-partial-relation-parity]
superseded_by: null
tags: [factoring, jacobi, square-congruences, character-lifts]
---

Let $N=pq$ with distinct primes $p,q\equiv3\pmod4$. Given known units $a_1,\ldots,a_d,x_1,\ldots,x_m$ and verified rows $x_i^2=\prod_j a_j^{A_{ij}}\pmod N$, write $b_j,c_i\in\{0,1\}$ for the Jacobi bits of $a_j,x_i$ respectively ($1$ means symbol $-1$). Each entry of the **integer** vector $Ab$ is even, because $x_i^2$ has Jacobi $+1$. Define

$$s=c-(Ab)/2\pmod2,\qquad \bar A=A\bmod 2.$$

There is a parity dependency of the given rows which splits $N$ if and only if $\operatorname{rank}_{\mathbb F_2}[\bar A\mid s]>\operatorname{rank}_{\mathbb F_2}\bar A$. All data in this test are public. No order, index or independence assumption enters.

**Proof.** Take any $t\in\{0,1\}^m$ with $\bar A^Tt=0$. Let $X=\prod_i x_i^{t_i}$ and $Y=\prod_j a_j^{(A^Tt)_j/2}$. Then $(X/Y)^2=1\pmod N$. Its Jacobi bit is $c^Tt-b^TA^Tt/2=s^Tt\pmod2$. By [[blum-partial-relation-parity]] ([mixed-sign criterion](blum-partial-relation-parity.md)), its gcd with $N$ after subtracting 1 is proper exactly when $s^Tt=1$. Such a $t$ exists precisely when $s$ is outside the column space of $\bar A$, and binary elimination constructs it. Allowing arbitrary integer combinations adds no new root here: changing $t$ by $2e_i$ multiplies $X/Y$ by the known identity $x_i^2/\prod_j a_j^{A_{ij}}=1$.

**Equivalent character question.** A failed test is equivalent to a solution $z\in(\mathbb Z/4)^d$ of $z\equiv b\pmod2$ and $Az\equiv2c\pmod4$: write $z=b+2v$ and the second equation becomes $\bar A v=s$. Such a $z$ assigns consistent fourth-root-of-unity phases to the *supplied* base labels. It need not be a character of the actual subgroup. On the full unit group no character can square to Jacobi: at a mixed involution the square of any character is $+1$, whereas Jacobi is $-1$. A productive finite relation family must reveal this inconsistency.

**Two ways to get no information.** If every row has its own private base column with odd exponent there and zero in the other rows, $\bar A$ already has full row rank. Also, if the congruences hold as identities of nonzero rationals with numerators and denominators coprime to $N$, consistent phases exist: choose for each rational prime away from $N$ a fourth root of unity whose square is its Jacobi symbol, and send $-1$ to $1$ (its Jacobi is $+1$ here). Extend multiplicatively. Applying this character to the rational identities gives $Az=2c\pmod4$. Merely rewriting rational squares in different ways cannot produce the extra rank. The construction problem is to force it through identities modulo $N$ in deterministic polynomial bit time.

**Adaptive target.** Fix a polynomial-size public base list. Suppose that, given any candidate $z\equiv b\pmod2$, one can deterministically produce a polynomial-size square row $(e,x)$ with $x^2=\prod_j a_j^{e_j}\pmod N$ and $e\cdot z\ne 2c(x)\pmod4$, in polynomial time. Starting with no rows, choose a solution of the current affine binary system and request such a row. It excludes that solution, so either the system becomes inconsistent or its dimension falls by at least one. At most $d+1$ requests suffice to obtain the rank jump and a factor. The hypothesis is a search task on concrete arithmetic rows. The abstract nonexistence of a global character does not provide a violated row on a specified small base list.

[Finite examples](../checks/near_square_rank_wave2.py) compare the rank with gcds from actual integer square roots, using three fixed prime pairs. The [inputs and outputs](../log/2026-12-03-quantum-directions.md#finite-test-of-an-input-dependent-row-family) concern one proposed row generator; the proof does not use them.