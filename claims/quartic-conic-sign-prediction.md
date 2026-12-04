---
id: quartic-conic-sign-prediction
title: A weak predictor of the conic-state sign decides same-modulus quadratic residuosity
kind: lemma
status: proved
quantifier: "every distinct split semiprime N and total classical sign predictor P of correlation c>=2 epsilon on its conic marginal"
assumes: []
depends_on: [quartic-conic-jacobi-transform]
superseded_by: null
tags: [quartic-character, residuosity, random-self-reduction, sign-prediction]
---

Use $H,h,A,D,J$ and the acceptance rule of [[quartic-conic-jacobi-transform]]. Let $P$ be a total sign predictor on residues, with $c=\mathbb E_{b\sim D}P(b)\operatorname{sgn}A(b)\ge2\epsilon$. On a unit input $a$, sample a uniform unit $s$, form $b=H(as^2)$, and apply the **same** endpoint acceptance rule to $b$. The conditional expectation over accepted samples is

$$\mathbb E[J(2s)P(b)\mid\mathrm{accept}]=\begin{cases}cJ(\alpha),&a=\alpha^2\bmod N,\\0,&a\text{ not a square}\bmod N.\end{cases}$$

On squares substitute $t=\alpha s$ and apply the exact labeled marginal. The sign $J(\alpha)$ does not depend on the chosen root since both primes are $1\bmod4$. At a prime $r$ where $a$ is a nonsquare, the involution $s_r\mapsto(a_rs_r)^{-1}$ fixes the other prime component and replaces $as^2$ by its reciprocal locally. Thus $H(as^2)$ and the acceptance probability are unchanged while $J(s)$ changes sign. The computation never performs this hidden involution. It proves cancellation for **arbitrary** $P$ off support, also for independent randomized evaluations after taking the conditional predictor mean. The pointwise acceptance rule is at least $1/4$. A known lower bound on $\epsilon$ therefore gives bounded-error quadratic-residuosity decisions and the sign $J(\alpha)$ on squares in $O(\epsilon^{-2}\log(1/\delta))$ accepted trials at error $\delta$. The latter is the rational quartic symbol on its square promise ([Hittmeir, Def. 1.1 / Problem 1.2](../papers/hittmeir-rational-residuosity.md)). This is not an unconditional classical reduction from factoring to QR. [Finite check](../checks/quartic_conic_transform.py).