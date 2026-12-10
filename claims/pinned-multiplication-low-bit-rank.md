---
id: pinned-multiplication-low-bit-rank
title: Pinned odd multiplication has full permutation rank at a low-product-bit cut
kind: obstruction
status: proved
quantifier: "odd target N and all k>=1; input blocks covering all odd residue classes mod 2^k"
assumes: []
depends_on: []
superseded_by: null
tags: ["factoring","multiplication","tensor-rank"]
---

The matrix of $xy=N\bmod2^k$ on the two odd residue alphabets is a permutation matrix: its unique column for $x$ is $Nx^{-1}\bmod2^k$. Its rank is $2^{k-1}$ over every field. Taking the first block to be a progression with odd step and both blocks long enough to cover those residues embeds this matrix in the partial-product cut even when the completed relation has just one witness. The claim is about that specified cut, not nonlinear contractions or arbitrary choices of encoding and cut.

[Source](../log/2026-12-09-subresultant-orbit-doubling.md#pinned-multiplication-and-the-remaining-algorithmic-question); [exact controls](../checks/subresultant_orbit_doubling.py).
