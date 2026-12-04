---
id: quartic-conic-jacobi-transform
title: A constant-success Jacobi transform prepares a signed simultaneous-square state
kind: lemma
status: proved
quantifier: "all distinct primes p,q congruent to 1 mod 4, N=pq"
assumes: []
depends_on: []
superseded_by: null
tags: [quartic-interference, quantum-Jacobi-transform, conic, sampling]
---

Write $J(z)=(z/N)$ extended by zero, $A_k(b)=\sum_{z^2=b}J(z-k)$ and $A=A_1$. Start in $N^{-1/2}\sum_z |z^2,z\rangle$. On the second register perform the additive QFT, project to unit frequencies, multiply by their public Jacobi sign, and invert the QFT. The resulting *subnormalized* amplitude at $(b,k)$ is $A_k(b)/N$ up to a common unit phase: sum the primitive quadratic Gauss character against $e_N(h(z-k))$. See [van Dam–Hallgren–Ip](../papers/van-dam-hallgren-ip.md). For every unit $k$, $A_k(k^2b)=J(k)A(b)$. Measuring $k$ and rescaling the first register therefore produces the same normalized signed state. Both successful tests together have probability $\varphi(N)(p-3)(q-3)/N^2\ge(8/25)^2$. Keeping *only* $k=0$ instead has probability $4\varphi(N)/N^2$: its subsequent first-register QFT would yield the familiar quartic sum, but this is a rare branch.

**Local calculation.** For $r=p,q$ let $\chi=(\cdot/r)$. The amplitude $A_r$ is 1 at 0 and $\chi(2)$ at 1. Otherwise it vanishes unless $b$ and $b-1$ are both nonzero squares; in that case it is $2\chi(w-1)$ for either $w^2=b$ since $\chi(-1)=1$. Set $H(u)=(u+1)^2/(4u)$, $h(t)=H(t^2)$. For generic simultaneous squares the four preimages under $h$ are $t,-t,t^{-1},-t^{-1}$: take $w^2=b$, choose either root of $w^2-1$, set $t=w\pm\sqrt{w^2-1}$. Each endpoint has two preimages. For $w=(t+t^{-1})/2$, $2t(w-1)=(t-1)^2$, so $\operatorname{sgn} A_r(h(t))=\chi(2t)$ off the endpoints. At $t=\pm1$ the endpoint sign is $\chi(2)$; at $t^2=-1$ use $2t=(1+t)^2$. Consequently $\sum|A_r|^2=r-3$ and $\sum|A_r|=(r-1)/2$.

**Exact classical labeled sampler.** Draw a uniform unit $t$, form $b=h(t)$, accept with probability $2^{-e}$ where $e=0,1,2$ according as $\gcd(b(b-1),N)$ is $1$, a proper factor, or $N$. Output $(b,J(2t))$. Each local endpoint's multiplicity is halved, turning the four-versus-two preimage counts into four-versus-one. By CRT the $b$ marginal is exactly $D(b)=|A(b)|^2/[(p-3)(q-3)]$ and its label is the amplitude sign. Acceptance is at least $1/4$. This sampler only evaluates the map forwards.

**Which Fourier experiment splits?** For $A$ the local DC coefficient vanishes, since $\sum_b A_r(b)=\sum_z\chi(z-1)=0$. Hence the additive Fourier law gives zero probability to proper gcds. For the *absolute-value* state the local zero-frequency probability is $z_r=(r-1)^2/[4r(r-3)]\in[1/4,2/5]$. Exactly one local frequency is zero with probability $z_p+z_q-2z_pz_q\ge3/8$. Thus a classical weak sampler of that latter Fourier law would split $N$, whereas the labeled sampler above does not give that law. The formula $|A_r(b)|=(1+\chi(b))(1+\chi(b-1))/2$, endpoints included, uses the hidden local characters; it is not a public pointwise evaluation at a chosen $b$. [[quartic-conic-sign-prediction]] records the arithmetic content of even weak sign prediction. [Finite check](../checks/quartic_conic_transform.py).