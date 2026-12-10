---
id: padded-cubic-norm-section
title: An explicit two-norm section reaches the revealing branch exactly on revealing inputs
kind: lemma
status: proved
quantifier: "mixed cyclic cubic prime-conductor field and primitive integral X in the period basis"
assumes: []
depends_on: ["mixed-cyclic-norm-shell-collision"]
superseded_by: null
tags: ["factoring","norm-forms","rational-sections"]
---

The equation $\operatorname{Nm}X+N(\operatorname{Nm}Y_1+\operatorname{Nm}Y_2)=0$ has a public rational section for each $X$. Use $h=\eta_0-\eta_1$ with trace zero and $S_2(h)=-\ell$. Since $\operatorname{Nm}(t+h)-t^3=S_2(h)t+\operatorname{Nm}h$, take $t=(-\operatorname{Nm}X/N-\operatorname{Nm}h)/S_2(h)$ and $(Y_1,Y_2)=(t+h,-t)$. Clearing the reduced denominator $D$ of $t$ gives primitive coordinates: primes dividing $D$ miss the scalar content of $Dt$, and other primes miss the content of $DX$. Its $X$-block gcd with $N$ is $\gcd(D,N)=N/\gcd(N,\operatorname{Nm}X)$ because $\ell$ is a unit there.

At any primitive point $r$ divides the $X$-block by the inert norm. A factor-exposing branch exists: lift a nonzero norm-zero vector at the split prime, remove content and apply the section. But the section hits that branch precisely when the input norm gcd already splits $N$.

[Source](../log/2026-12-09-cubic-norm-shell-descent.md#padding-an-explicit-rational-section-with-an-exact-gcd); [check](../checks/cubic_norm_shell_descent.py).

Uses the period basis and trace pairing in [[mixed-cyclic-norm-shell-collision]].
