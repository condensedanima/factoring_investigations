---
id: shanks-cubic-explicit-aggregate
title: One Eisenstein symbol gives the oriented Frobenius sum of a Shanks parameter
kind: lemma
status: proved
quantifier: "every integer N coprime to 6 and every parameter with gcd(t^2+3t+9,N)=1"
assumes: []
depends_on: [random-frobenius-power-symbol-calibration, shanks-cubic-probe-rerandomization]
superseded_by: null
tags: [Shanks, cubic-residues, Frobenius, reciprocity]
---

For the orientation $\sigma x=-1/(1+x)$ of [[shanks-cubic-probe-rerandomization]], let $a_r\in\mathbb F_3$ be the exponent with $\mathrm{Frob}_r=\sigma^{a_r}$. With $\omega^2+\omega+1=0$ and the symbol normalized by Euler's criterion at each prime ideal of $\mathbb Z[\omega]$, one has

$$\left(\frac{t-3\omega^2}{(N)}\right)_3=\omega^{\sum_{r\mid N}v_r(N)a_r}.$$

The parameter alone suffices, without the transcript producing the torsor or a root modulo either prime. Cubic Jacobi evaluation at the composite denominator takes polynomial time by [Damgård–Frandsen, Algorithm 2 and Theorem 3](../papers/random-row-power-symbols.md). The symbol does not output an individual prime's label.

Put $y=\sigma x,z=\sigma^2x$, $\Delta=t^2+3t+9$, $v=t-3\omega^2$. The ordered Vandermonde is $(x-y)(y-z)(z-x)=-\Delta$: substitute $y=-1/(1+x)$, $z=-(1+x)/x$, and $t=(x^3-3x-1)/(x^2+x)$. In particular $\Delta=(x^2+x+1)^3/(x^2(x+1)^2)$. For $U=x+\omega^2y+\omega z$ write $\bar U=x+\omega y+\omega^2 z$. Multiplying gives $U\bar U=\Delta$. Expanding the cubes gives $U^3+\bar U^3=\Delta(2t+3)$ and $U^3-\bar U^3=3(\omega-\omega^2)(x-y)(y-z)(z-x)$. Hence

$$U^3=\Delta(t-3\omega)=v\bar v^2,\qquad \bar U=U^2/\bar v,\qquad \sigma U=\omega U.$$

These are the Kummer equation, conjugation lift and deck action for precisely the seed $v$ in [[random-frobenius-power-symbol-calibration]]. The elements $1,U,\bar U$ span after adjoining $\omega$: inverse Fourier transformation recovers $x,y,z$ using $3^{-1}$ and $x$ generates the algebra. Equivalently the map from the rank-three Kummer algebra onto the base-changed Shanks algebra is an isomorphism. Descent preserves the orientation, so the calibrated global symbol proves the formula. Choosing $t-3\omega$ instead would reverse both nonzero labels.

For $N=pq$, a nontrivial symbol rules out $(0,0)$. For an unselected random Shanks parameter giving a genuine sampling gap, both coordinates cannot be nonzero either. Consequently a hit with symbol $\omega^c\ne1$ certifies the unordered pair $\{0,c\}$, even if the statistic also works at doubly split algebras. Which prime contributed $c$ is not exposed. [Explicit Frobenius and reciprocity checks](../checks/shanks_parameter_symbol.py).
