---
id: rounded-signed-square-label-sampler
title: Rounded square labels of the signed-amplitude QFT admit a classical sampler without factors
kind: theorem
status: proved
quantifier: "all products of two distinct odd primes and all public partitions into at most ceil(N/H) cyclic intervals"
assumes: []
depends_on: [signed-square-amplitude-flat-spectrum]
superseded_by: null
tags: [quantum-measurement, classical-simulation, modular-squares, fourier]
---

For $L(y)=\sum_{z^2=y}e_N(z)$, take the measurement of [[signed-square-amplitude-flat-spectrum]] whose square-label output $Y$ has mass $P(y)=|L(y)|^2/\varphi(N)$. Draw $z$ uniform modulo $N$, accept with probability $\cos^2(2\pi z/N)$ and report the bin of $z^2\bmod N$. Acceptance averages $1/2$. With at most $\lceil N/H\rceil$ interval cells this output has TV error at most $19(9+4\log_2 H)/(2\sqrt H)$, uniformly over the two primes. Thus dropping just $O(1+\log(1/\epsilon))$ low-order bits suffices for accuracy $\epsilon$, with no square-root oracle, even on unbalanced inputs. Input phases and the observable are the particular ones specified here. The machine outputs a square label, not a Fourier frequency conditional on being given an assigned square.

For the proof fix the positive Fourier sign for characteristic functions. At each prime $r$ write $a=(N/r)^{-1}\bmod r$ and $g_r(t),h_r(t)$ for the normalized sums of $e_r(atx^2)$ and $e_r(atx^2+2ax)$ over $x$. Both have modulus $1/\sqrt r$ off zero; at zero their values are 1 and 0. Counting the local equal and opposite root pairs, including their unique overlap at zero, gives the Born characteristic factor $b_r=[r(g_r+h_r)-1]/(r-1)$. The sampler's transform is $g_p g_q+h_p h_q$ by expanding $2\cos^2$. Consequently the characteristic function of their difference at conductor $d=p,q,N$ is bounded by $K_d/\sqrt d$, with $K_p=K_q=4$, $K_N=11$: use $|b_r|\le\min(1,(2\sqrt r+1)/(r-1))\le3/\sqrt r$ away from zero.

For a bin test $|f|\le1$, fold it by averaging over residues modulo $d$. For its projection $f_d$, $\|f_d(\cdot+j)-f_d\|_2^2\le8j/H$ because the original test can change only within $j$ steps of a bin boundary. On an octave $T\le |a|_d<2T$, average this inequality over $1\le j\le\lceil d/T\rceil$: the mean of $|e_d(aj)-1|^2$ is at least one by the geometric sum. Parseval and Cauchy–Schwarz give Fourier $\ell^1$ mass at most $\min(\sqrt{2T},4\sqrt{d/H})$ on the octave. Summing below $T=d/H$ geometrically and over at most $1+\log_2 H$ upper octaves costs $(9+4\log_2 H)\sqrt{d/H}$. Sum the three conductor bounds and divide by two for TV. This proof permits fixed cell boundaries, not only a separately randomized offset. The trigonometric rejection coin can be sampled by increasing rational precision until a random binary threshold separates; its expected bit cost is polynomial.

[Proof with constants, full-word fidelity experiment and random-origin sharper bound](../log/constructive-salie-probe.md). [Sampler, numerical enclosure and measured finite errors](../checks/constructive_salie_probe.py). Accurate unbinned sampling or signed prediction at prescribed $y$ does not follow.
