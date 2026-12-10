---
id: masked-norm-parametrization-retains-orientation
title: An oriented split norm parametrization preserves the masked root up to global sign
kind: obstruction
status: proved
quantifier: "odd N, masked split quaternary, supplied ternary seed with unit numerator and denominator at N"
assumes: []
depends_on: ["smooth-diagonal-quadric-systems-factoring"]
superseded_by: null
tags: ["factoring","norm-forms","parametrization"]
---

Take $D=kN$, $a^2+Db^2=Mc^2$, $s=a/c\bmod N$ and $\theta^2=-D$. Parametrize the null quadric by
$$x_1+\theta x_3=(a+b\theta)(l+m\theta)(h+j\theta),\quad x_2+\theta x_4=c(l+m\theta)(h-j\theta).$$
Hilbert 90 for the norm-one quotient proves coverage, including the chart at quotient $-1$ (take $h+j\theta=\theta$). Take each parameter pair primitive. Test $l,h$ by gcd. If neither splits $N$, each is a unit or zero modulo $N$. Direct expansion gives primary slope $s$ when both are units, secondary slope $s$ when only $l$ is zero, secondary slope $-s$ when only $h$ is zero, and primary slope $-s$ after dividing the common $N$ when both are zero. Each indicated denominator is a unit in the normalized chart. Thus passing through the exceptional parameter charts supplies no *mixed* sign through this designated slope unless a parameter already split the input. Extra coordinate gcds are separate.

In the unit-unit chart the extra secondary comparisons satisfy $x_3-sx_4=l(bh+2aj)$ and $x_3+sx_4=h(bl+2am)\bmod N$. Uniform parameters make the coordinate-gcd and extra comparison exceptions $O(\sum_{p\mid N}1/p)$ by elementary root bounds. No bound for nonuniform targeting of these polynomials follows. [Source](../log/2026-12-06-radical-escape-and-norm-transfer.md#starting-a-rational-parametrization-from-a-private-orientation); [checks](../checks/radical_escape_factor.py).

Uses the masked split quaternary of [[smooth-diagonal-quadric-systems-factoring]].
