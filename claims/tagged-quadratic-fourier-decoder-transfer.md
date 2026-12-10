---
id: tagged-quadratic-fourier-decoder-transfer
title: Tagged quadratic Fourier decoders transfer to classical randomized algorithms
kind: theorem
status: proved
quantifier: "odd distinct-prime semiprimes; nondegenerate quadratic graph of fixed rank or the specified two-multiply circuit; any fixed number of records"
assumes: []
depends_on: []
superseded_by: null
tags: ["Fourier-sampling","Kloosterman","quadratic-residuosity"]
---

For $F(x)=x^tAx$ with $A$ symmetric invertible mod $N$, measure the tag $c=F(x)$ of the uniform graph state and the full Fourier word $U$. At error cost $\alpha=3(1/p+1/q)$ the record is exactly the following: draw $U$ uniform subject to $t=U^tA^{-1}U$ being a unit, draw $h$ independently from a law $D_N$ depending on rank parity but not on $A$, return $(4h/t,U)$. The normalized density satisfies $ND_N(h)\le36$. Thus any verified factor decoder with success $\delta$ retains at least $(\delta-\alpha)/36$ success when $h$ is replaced by uniform. There is a different classical transfer for QR decision gaps, below. Neither assertion evaluates or samples the unknown weights.

At $r=p,q$ the full orientation marginal is $(1-1/r)\operatorname{Unif}+(1/r)\delta_0$, by Fourier inversion of the graph correlations: a nonzero translate meets the graph equality along one affine hyperplane. The quadratic polynomial $t$ vanishes on at most $2/r$ of uniform inputs. For $t\ne0$, insert the Fourier indicator of $F=c$ and complete the square in the inputs. Substituting $a=-t/(4s)$ in the nonzero multiplier $s$ sum gives joint probability $r^{-d-2}|K_{\eta,\psi}(ct/4)|^2$, with $K_{\eta,\psi}(h)=\sum_{a\ne0}\eta(a)\psi(a+h/a)$, $\eta=\chi_r^d$, $d$ the rank. Parseval gives total squared weight $r(r-1)$ and the Kloosterman or Salié bound gives $|K|\le2\sqrt r$ including $h=0$. Tensor the laws and use $[4p/(p-1)][4q/(q-1)]\le36$. Orientation rejection has constant expected cost. In the binary conic at prescribed unit tag the exceptional $h=0$ probability is $1/r+1/r^2$ locally; the remaining radial law is $D_N$ restricted to units. A solution to the binary norm fiber for candidate $h$ comes from Adleman–Estes–McCurley, and multiplication by $z/\bar z$ for a random unit makes the orientation uniform (surjective norm-one map with equal fibers).

For the specified two-multiply circuit start with $|+,+,0\rangle$, add $xy$ to the last register, Fourier it into $k$, add $yk$ to the first, then Fourier all three. Summing over the first input gives amplitude $N^{-2}e_N(-u^2)\sum_{ky=-u}e_N(vy+wk)$. When $u,v$ are units, substitute $a=vy$: they are independent uniform units in this conditional law and the same even-rank $D_N$ governs $h=-uvw$. The excluded event has local mass at most $3/r$, by counting solutions to $ky=-u$ and Parseval in $w$ for $u\ne0$.

For QR let $F_h(\mu)$ be the test mean using fixed candidate $h$ and public orientation sampling. Let $H$ be the Jacobi-positive unit subgroup and $S$ its subgroup of squares. Estimate $\gamma(h)=\mathbb E_S F_h-\mathbb E_H F_h$ by public sampling. A gap $\delta$ between squares and double nonsquares implies $|\mathbb E_{D_N}\gamma|\ge\delta/2-\alpha$. Trial division first handles primes $O(1/\delta)$. Domination then ensures an $\Omega(\delta/36)$ fraction of uniform $h$ have $|\gamma(h)|\ge\delta/8$. Find such a calibrated $h$ using independent estimates with slack. On the challenge $\mu$, averaging over square masks $\mu z^2$ and subtracting $\mathbb E_H F_h$ gives $+\gamma(h)$ or $-\gamma(h)$ according to its type. Inverse-polynomial gaps thus give BPP. For a fixed number of records the density bounds multiply and exceptional probabilities add.

[Source and full laws](../log/2026-12-09-coherent-multicarry-boundary.md#full-tagged-orientations-transfer-of-factoring-and-qr-decisions); [finite checks](../checks/coherent_multicarry_boundary.py).
