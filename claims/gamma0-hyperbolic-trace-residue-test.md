---
id: gamma0-hyperbolic-trace-residue-test
title: Hyperbolic traces of Gamma_0(N) mark quadratic residues of the trace discriminant
kind: lemma
status: proved
quantifier: "odd squarefree N and all integers t>=3"
assumes: []
depends_on: []
superseded_by: null
tags: ["Gamma0","quadratic-residuosity"]
---

An integer $t\ge3$ is the trace of a matrix in $\Gamma_0(N)$ iff $t^2-4$ is a square allowing zero at every prime of $N$. For determinant one the diagonal entries have sum $t$ and product $1\bmod N$, so the first is a root of $a^2-ta+1\bmod N$. Conversely given a root, set $d=t-a$, $c=N$ and $b=(ad-1)/N$. Then $\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)$ lies in $\Gamma_0(N)$ and is hyperbolic. CRT and invertibility of 2 give the discriminant criterion. This describes the occurrence of the length $2\operatorname{arcosh}(t/2)$, not its multiplicity or primitivity, and does not provide a test for a hidden local Legendre symbol.

[Source](../log/2026-12-09-gamma0-scattering-analytic.md); [finite checks](../checks/gamma0_scattering_analytic.py).
