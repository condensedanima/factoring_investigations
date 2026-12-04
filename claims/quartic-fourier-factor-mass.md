---
id: quartic-fourier-factor-mass
title: A constant fraction of a two-observable Fourier mixture reveals a hidden prime
kind: lemma
status: proved
quantifier: "every N=pq with distinct primes p,q both 1 modulo 4"
assumes: []
depends_on: [coarse-quartic-twists-and-residuosity]
superseded_by: null
tags: [quartic-interference, fourier-sampling, quadratic-characters]
---

Extend $F$ and $H$ from [[coarse-quartic-twists-and-residuosity]] by zero on nonunits. Choose one of the two functions $f$ with equal probability. Sample an additive Fourier frequency $k$ with probability proportional to $|\widehat f(k)|^2$. Then $1<\gcd(k,N)<N$ with probability at least $1/25$. Total variation error at most $1/50$ in the mixture still leaves success at least $1/50$. This asks for a sampler for the transform **across twists**; it is neither a measurement of the original sum at a particular twist nor a classical procedure for preparing these amplitudes.

In CRT coordinates each signal is a tensor product of local functions $g_{r,A}(v)=\mathbf1_{v\ne0}+A(v/r)$ with $|A|\le1$. Write $\widehat g(b)=r^{-1}\sum_v g(v)e_r(-bv)$. Then $\widehat g(0)=1-1/r$ and $\sum_b|\widehat g(b)|^2=(1-1/r)(1+A^2)$ by Parseval. In a local spectral sample the zero probability is $(1-1/r)/(1+A^2)\ge2/5$, since $r\ge5$. The nonzero probability is $(A^2+1/r)/(1+A^2)\ge1/5$ if $|A|\ge1/2$. At the prime $p$, the two candidate coefficients are $x$ and $2x^2-1$, so one meets that bound. Choose its signal (probability at least $1/2$), take a nonzero frequency at $p$ and zero at $q$ (independent conditional on that choice). CRT rescales each local frequency by a unit, preserving zero, and the resulting gcd is $q$.

This mass is dispersed. For $b\ne0$ the quadratic Gauss identity gives $|\widehat g(b)|\le(1+\sqrt r)/r$. The other local Fourier coefficient has modulus at most one by the triangle inequality and $g\ge0$ with mean $1-1/r$. Thus every nonzero global coefficient of $f$ has magnitude $O(1/\sqrt{\min(p,q)})$. The same bound applies to **any bounded** postprocessing of multiplicative twists $v\mapsto f_i(a_i v)$ on units, with zero extension, up to its sup norm and an absolute constant: its value is just a table on two signs. Expand the table in $1,s,t,st$; each of the four coefficients is bounded by its sup norm, and at the active prime use the nonzero-frequency Gauss bound or the transform of $\mathbf1_{v\ne0}$. On balanced inputs no single nonzero coefficient reaches inverse-polynomial size in the bit length. Algorithms for listing large individual coefficients and algorithms for sampling their collective squared mass require different access here. This bound does not cover additive shifts or computations on additional input data.

[Finite check](../checks/coarse_quartic_twists.py) computes the mass of each gcd axis from direct global values using Parseval on each residue-class average; it does not generate a fast spectral sample.