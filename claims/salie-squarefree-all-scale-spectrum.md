---
id: salie-squarefree-all-scale-spectrum
title: The full intensity spectrum of the squarefree Salié family
kind: lemma
status: proved
quantifier: "every odd squarefree N>1; all residues t and k modulo N"
assumes: []
depends_on: [salie-soft-log-primary-frequencies]
superseded_by: null
tags: [Salie-sums, Fourier-spectrum, CRT]
---

Put $J=(\cdot/N)$, $e_N(z)=e^{2\pi iz/N}$, and define the actual intensity, including at nonunits, by
$$I_N(t)=N^{-1}\left|\sum_{x\bmod N}^{*}J(x)e_N(t(x+x^{-1}))\right|^2.$$
The unnormalized Fourier transform is
$$R_N(k)=\sum_t I_N(t)e_N(-kt)=\prod_{p\mid N}\left(-4+p\bigl(2[p\mid k]+[p\mid k-4]+[p\mid k+4]\bigr)\right).$$
In particular $\sum_t I_N(t)=\prod_{p\mid N}(2p-4)$. For $N=pq$ this is $4(N-2(p+q)+4)$, so its exact value determines both primes.

**Proof.** At $p$ the intensity at zero is zero by character orthogonality. At $t\ne0$ the Salié identity in [[salie-soft-log-primary-frequencies]] gives $2+e_p(4t)+e_p(-4t)$. Summing the three characters over nonzero $t$ gives the displayed local factor since $\sum_{t\ne0}e_p(kt)=p[p\mid k]-1$. In the CRT product the local argument of $I_p$ and the local additive character have the same unit rescaling $(N/p)^{-1}\bmod p$. A change of variable cancels it. Squarefreeness is used for vanishing off units.

At an ordinary local frequency the factor $-4$ has 2-adic valuation 2; at $0$ it has valuation 1 and at $\pm4$ it has valuation 0. Thus $R_N(k)=(-4)^{\omega(N)}$ exactly when $\gcd(k(k^2-16),N)=1$. Such frequencies need not exist if $3\mid N$. The $3^{\omega(N)}$ frequencies exceptional at *every* prime are a different set from those exceptional at *some* prime. At a mixed fully exceptional frequency the product gcd is $N$, but at least one of $\gcd(k,N),\gcd(k-4,N),\gcd(k+4,N)$ splits $N$. For example at $N=35$, $k=10$, the product gcd is 35 and the first gcd is 5. There is no claim about the cost of obtaining the mass from $N$ alone.

Verified by [direct Salié sums and DFTs](../checks/salie_construction_probe.py). The inverse problem for higher moments, including prime powers, is [[salie-single-power-moment-factoring]].
