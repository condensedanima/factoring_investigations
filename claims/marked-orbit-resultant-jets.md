---
id: marked-orbit-resultant-jets
title: Marked resultant jets merge across either rectangle axis and recover a singleton
kind: lemma
status: proved
quantifier: "finite root sets I,J as in singleton-divisor-bucket-isolation, or arbitrary simple root sets without wrap for the integer interpretation"
assumes: []
depends_on: ["singleton-divisor-bucket-isolation"]
superseded_by: null
tags: ["resultants","subresultants","factoring"]
---

Let $q_a=Q(a)$ and $H_a=\prod_{x\ne a}q_x$. The first additive variation of $\operatorname{Res}(P,Q+\epsilon h)$ is $D_h=\sum_a h(a)H_a$, so $D_T/D_1=\alpha$ at a unique common root. Across either rectangle axis, use $G(z,w)=\prod_{a,b}(ab-N+z+wa)$. Its constant and linear coefficients $(R,U,V)$ merge as $(RS,US+RZ,VS+RW)$ with $(S,Z,W)$. At a singleton $V/U=\alpha$. This combines evaluated children only; it does not compute their values from endpoints.

The actual first subresultant (descending Sylvester rows for $P$ first) is $\sum_a H_a(T-a)/\Delta_a$, $\Delta_a=\prod_{x\ne a}(x-a)$, when the degrees allow a first minor. Eliminate the monic $P$ rows and pass to the evaluation basis; Cauchy–Binet yields the squarefree terms, and the coefficient of $H_a$ is obtained by setting $q_a=0$ and factoring $T-a$ from the resulting rows. At a singleton this equals $\operatorname{Res}(P/(T-\alpha),Q/(T-\alpha))(T-\alpha)$. Its extra location-dependent factors preclude the jet product rule. In the exact counterexample $N=765$, $I=\{20,22,24,26\}$ split after 22, $J=\{34,45\}$, $\ell=65537$, both child minors vanish at 23 but the parent's value is 26719; no scalar linear merge of those child forms works.

Even the entire unmarked translation polynomial $\prod_{a,b}(ab-N+bz)$ can coincide across different singleton outputs: for $N=1110$, $\ell=40559$ take $I=2+5[0,6]$ and $I'=3+5[0,6]$, with $J=\{222,555\}$ and $J'=\{185,370\}$. Both sets of roots translate by one and the leading factors have ratio $(9/5)^7=1$ in the field. The isolated roots differ (2 and 3). This concerns the unmarked polynomial alone, not algorithms using the endpoints.

[Source and derivations](../log/2026-12-09-subresultant-orbit-doubling.md#which-jet-recovers-the-root); [exact checks](../checks/subresultant_orbit_doubling.py).

Uses the orbit rectangle of [[singleton-divisor-bucket-isolation]] for the factoring interpretation.
