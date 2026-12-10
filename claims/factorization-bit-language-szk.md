---
id: factorization-bit-language-szk
title: Each requested bit of the canonically sorted full factorization has a statistical zero-knowledge proof
kind: theorem
status: proved
quantifier: "all binary N>=2, all output indices, and any uniform NC^1 predicate on a polynomial-size canonical prime-exponent list"
assumes: [GRH for the quadratic and single-radical cyclotomic Dedekind zeta functions of the threshold theorem]
depends_on: [integer-factor-threshold-szk, all-integer-nonadaptive-square-distance]
superseded_by: null
tags: [factoring, statistical-zero-knowledge, bit-graph, canonical-factorization]
---

Under the hypotheses of [[integer-factor-threshold-szk]], encode the full factorization of $N$ as a list of $(r_i,e_i)$ sorted by increasing prime $r_i$, padded with zero pairs. Use $n=\lceil\log_2(2N)\rceil$ slots and $n$ bits per coordinate. The language of pairs $(N,j)$ for which the $j$th bit of this string is one is in SZK (out-of-range bits are zero). Indeed, any uniform NC¹ predicate of this string and polynomial-size public data is in SZK. This is not a single interactive protocol that privately outputs the factors or a solver for the bit languages in polynomial time.

The threshold proof supplied one SD predicate per feasible coordinate $u$ in $A\gamma=y$ at any lifted $d'=d h^{v_h(e)}$. For each active slot the prime-power case $d'=d$ gives the true $u=e_i c_i\bmod d$. Multiply by its target-to-anchor ratio to obtain $L_{\ell,d}(r_i^{e_i})$, including when the multiplicity is not a unit. The CRT and primitive-root tables of [[all-integer-nonadaptive-square-distance]] thus give the *exact* positive integer $W_i=r_i^{e_i}$ by an NC¹ function of SD answers. Here each outer CRT residue is in $[0,M)$ with $M>N$.

For the same slot let $x_{i,e}$ be the integer reconstructed by the threshold theorem with exponent guess $1\le e\le n$, discarding missing lookups. Test $x_{i,e}\ge2$ and the **integer equality** $x_{i,e}^e=W_i$. This test has uniform TC⁰ circuits by iterated multiplication, even if an incorrect candidate is as big as the full CRT modulus (the power still has polynomially many bits). The true guess $e_i$ passes and gives $x_{i,e_i}=r_i$. Every passing guess divides $e_i$ by unique factorization, hence cannot exceed $e_i$. Select the *largest* passing guess, which yields both prime and exponent with no hidden primality-test gate. Keep the deterministically stripped small prime powers as well.

The rank of each distinct prime in the combined list is one plus the number of active smaller primes. Binary comparison, counting polynomially many bits, selection by rank and zero padding are all in uniform TC⁰. A requested bit is a lookup in the resulting list. Composing these constant-many layers, and an optional given NC¹ predicate, still permits the ordinary Sahai–Vadhan NC¹ truth-table compilation. Only the particular linear consistency stage earlier in the construction needed a special SD encoding. This goes beyond threshold binary search, whose adaptive use of an SZK procedure would not by itself put an output-bit language in SZK.

[Reference reconstruction, including wrong guesses and sorting](../checks/unrestricted_threshold_decode.py). [Perfect-zero-knowledge question and distinction between threshold and digit languages](https://mathoverflow.net/questions/31867/is-there-an-interactive-proof-system-for-factoring-with-the-perfect-zero-knowled); its stronger *perfect* requirement is not answered here.
