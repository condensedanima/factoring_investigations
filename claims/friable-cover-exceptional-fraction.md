---
id: friable-cover-exceptional-fraction
title: Under GRH almost every class of each rough modulus has a smooth lift at the counting threshold
kind: theorem
status: audited
quantifier: "all fixed c,h>0 and each sufficiently large modulus m with no prime factor at most Y"
assumes: [Dirichlet-GRH]
depends_on: []
superseded_by: null
tags: [smooth-numbers, dirichlet-characters, factoring, spectral-gap]
---

Let $S=\sqrt{\log m\log\log m}$, $Y=\lceil e^{cS}\rceil$, $H=\lceil e^{hS}\rceil$, and $G=(\mathbb Z/m)^\times$. The fraction of $G$ with no positive $Y$-smooth representative $\le mH$ is at most

$$\min\{1,\exp((1/(2c)-h+o(1))S)\}.$$

The exceptional set is within **each** rough modulus, not an exceptional set of moduli. At $c=2/5,h=13/10$ the exponent is $-1/20+o(1)$. It is a density bound and does not certify membership for prescribed classes such as powers of the first few primes.

**Proof.** Let $\mu$ be uniform on the $M=\Psi(m,Y)$ smooth integers up to $m$. They represent distinct units, by roughness. The [Canfield–Erdős–Pomerance bound, as stated in Źrałek, Theorem 2.2](../papers/zralek-pollard.pdf#page=3) gives $M\ge m\exp(-(1/(2c)+o(1))S)$: $u=\log m/\log Y$ and $u\log u=(1/(2c)+o(1))S$. Fix an integer $k>h/c$. Put $Z=\lfloor H^{1/k}\rfloor$, so $Z\le Y$ for all large $m$. Let $\nu$ be uniform on the primes in $(Z/2,Z]$. For every nonprincipal $\chi$ of $G$, the GRH prime sum and partial summation give $|\widehat\nu(\chi)|\ll Z^{-1/2}(\log m)^2$. Here $\widehat\nu(\chi)=\sum_x\nu(x)\chi(x)$, and there are no local prime exclusions since $m$ is rough. For imprimitive characters use the inducing primitive character; the relevant primes do not divide $m$. See the [Dirichlet explicit formula and zero count, §11.1](https://kskedlaya.org/ant/chapter-11.html).

The probability $\lambda=\mu*\nu^{*k}$ is supported on the required classes, because a sampled product is $\le m Z^k\le mH$. A missing class contributes $1/|G|^2$ to $\sum_x|\lambda(x)-1/|G||^2$. Character orthogonality gives

$$\frac{\#\mathrm{missing}}{|G|}\le\sum_{\chi\ne1}|\widehat\mu(\chi)|^2|\widehat\nu(\chi)|^{2k}\le\frac{|G|}{M}\,Z^{-k}(\log m)^{O(k)}.$$

Use $Z^k=(1+o(1))H$ and the bound for $M$. The inequality cannot give all-class coverage below $h=1/(2c)$. For clarity, at $x=mH$ put $u=\log x/\log Y$ and $s=1-(\log u-2\log\log u)/\log Y$. Rankin's inequality gives $\Psi(x,Y)\le x^s\prod_{p\le Y}(1-p^{-s})^{-1}$. The log Euler product is $O(Y^{1-s}\sum_{p\le Y}1/p)=O(u/\log u)$, using the prime reciprocal sum and $\log\log Y=O(\log u)$. Since $u\log u=(1/(2c)+o(1))S$, the upper bound and the matching lower estimate give mean $\exp((h-1/(2c)+o(1))S)$ representatives per class for prime moduli (the prime $m$ is not $Y$-smooth). For $h<1/(2c)$ this tends to zero. See [[friable-progression-factorer]] and [[ten-mask-smooth-factorer]] for what can be constructed above the threshold.

Primary references for the count and the distinct pointwise problem: [Canfield–Erdős–Pomerance, Theorem 3.1](../papers/canfield-erdos-pomerance.md) and [Balog–Pomerance, (1.9)–(1.10)](../papers/balog-pomerance-smooth-progressions.md).
