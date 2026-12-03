---
id: shor-one-collision-decoder
title: One collision count determines the order at any window longer than the period
kind: lemma
status: proved
quantifier: "every modular unit of order r and every integer Q > r, including r = 1"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, shor, order-finding, collision-count]
---

For a unit $a\bmod N$ of order $r$, let $C=\#\{(x,y):0\le x,y<Q,\ a^x=a^y\pmod N\}$. If $Q>r$, a single estimate of $C$ with absolute error **strictly less than 1** determines $r$ by rounding and two divisions. One may choose $Q=2^{\lceil\log_2N\rceil}$, rather than the quadratic-size window used for continued-fraction decoding.

**Proof.** The diagonal contributes $Q$. For positive difference $jr<Q$ there are $Q-jr$ pairs, and equally many with negative difference. Write $K=\lfloor(Q-1)/r\rfloor\ge1$. Then

$$C=Q+2\sum_{j=1}^K(Q-jr)=Q(1+2K)-rK(K+1).$$

Since $C\equiv Q\pmod2$, round the estimate to the nearest integer of this parity. Put $u=Q-Kr\in[1,r]$. Then $K-(C-Q)/(Q+1)=K(r+1-u)/(Q+1)\in(0,1)$, because $Kr\le Q-1$. Hence both steps in the exact decoder are valid:

$$K=\Big\lceil\frac{C-Q}{Q+1}\Big\rceil,\qquad r=\frac{Q(1+2K)-C}{K(K+1)}.$$

**First-register interpretation.** In [Shor's order-finding state](../papers/shor.md), the reduced exponent-register matrix is $\rho_{xy}=Q^{-1}{\bf1}_{r\mid (x-y)}$. Thus $C/Q^2$ is both its purity $\mathrm{Tr}(\rho^2)$ and the probability of the zero Fourier outcome. The expectation of SWAP on two copies is the purity; the usual swap-test ancilla has acceptance probability $(1+\mathrm{Tr}(\rho^2))/2$. The decoder needs absolute error $<Q^{-2}$ on the zero-outcome probability; it is not a deduction from ordinary coarse sampling. Nor does computing $a^t\bmod N$ at an explicitly given $t$ count the collisions. The missing ingredient is a deterministic arithmetic evaluation at this precision, without first finding $r$. Choosing a base that splits $N$ is a separate issue.