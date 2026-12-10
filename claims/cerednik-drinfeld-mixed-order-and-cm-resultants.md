---
id: cerednik-drinfeld-mixed-order-and-cm-resultants
title: A public definite Eichler order of reduced discriminant N separates the hidden primes and certifies CM resultants
kind: theorem
status: proved
quantifier: "all odd distinct-prime semiprimes N = rs and primes t = 7 mod 8 with (N/t) = -1 (r the unique prime with (r/t) = -1, s = N/r)"
assumes: []
depends_on: []
superseded_by: null
tags: ["Shimura-curves","Cerednik-Drinfeld","quaternion-orders","CM-resultants","factoring"]
---

For an odd distinct-prime semiprime $N=rs$ and a prime $t\equiv 7\pmod 8$ with $(N/t)=-1$, the definite rational quaternion algebra $B'=(-t,-N)_{\mathbb Q}$ is ramified precisely at $\{\infty, r\}$, where $r\mid N$ is the unique prime with $(r/t)=-1$, and split at $s=N/r$ (the Čerednik–Drinfeld switch of the indefinite discriminant-$N$ algebra at $s$). Choosing $b^2\equiv -N\pmod t$ with $|b|\le t/2$, $R=\mathbb Z[(1+i)/2]$, and $x=i(b+j)/t$ constructs in polynomial time the explicit positive-definite order
$$O=R+Rj+\mathbb Zx\subset B'$$
of **exact reduced discriminant $N$**, maximal at $r$ and Iwahori (Eichler of level $s$) at $s$, with exactly two maximal overorders (each of index $s$). Similarly, for $t\equiv 1\pmod 8$ with $(N/t)=+1$, the same formula in $(t,-N)\simeq(t,N)$ gives a discriminant-$N$ order that is maximal in the Shimura-curve algebra $B_N$ on the QNR branch and Eichler of level $N$ ($\Gamma_0(N)$) on the QR branch.

In $B'$, any maximal overorder $M\supset O$ (used only in the proof) is $\operatorname{End}(E)$ of a supersingular elliptic curve in characteristic $r$ (Deuring) and contains $R$, $\mathbb Z[j]$, and $\mathbb Z[x]$ **optimally** (including at $2$ and $t$). Writing $H_D$ for the monic ring class polynomial in the elliptic $j$-invariant and $m=(N+b^2)/t$:
1. $\gcd(N,\operatorname{Res}(H_{-t},H_{-4N}))=r$ unconditionally;
2. $\gcd(N,\operatorname{Res}(H_{-t},H_{-4m}))=r$ unless $tm=w^2$ (in which case $N=(w-|b|)(w+|b|)$ splits directly; choosing $t\in[\sqrt N,2\sqrt N]$ bounds both discriminants by $O(\sqrt N)$);
3. For $t=7$ ($c=-3375$, $D=-7$), $\gcd(N,\Phi_N(c,c))=r$ unconditionally;
4. In the normalization of [Kudla–Rapoport–Yang, Theorems 1 and 3](https://people.math.wisc.edu/~tonghaiyang/KRY1.pdf#page=3), the $N$-th Fourier coefficient of the central Eisenstein derivative for $\mathbb Q(\sqrt{-t})$ is $a_N=8\log r$, supported purely at $r$.

At $r$, separate Deuring lifts of the optimal embeddings force a common supersingular root; at $s$, $R$-CM curves reduce ordinary with unique CM field $\mathbb Q(\sqrt{-t})$, excluding any common root with supersingular $H_{-4N}$ (and with ordinary $H_{-4m}$ unless $tm$ is a square). Evaluating these resultants or $a_N$ in polynomial bit time remains open.

[Proof and KRY/Cerednik-Drinfeld details](../log/2026-12-09-shimura-varieties-attack.md); [Sage/PARI verification](../checks/shimura_varieties_attack.py).
