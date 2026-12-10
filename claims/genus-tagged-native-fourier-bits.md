---
id: genus-tagged-native-fourier-bits
title: Joint native Fourier bits under quadratic-residuosity encoding without a genus oracle
kind: theorem
status: proved
quantifier: "every promised opposite-type mixed-torus input for distinct primes p=1 and q=3 mod 4 and dyadic clock A≥32 in the common-scale window; every shot of a batch"
assumes: []
depends_on: [native-bit-genus-calibration, common-scale-short-log-sampling]
superseded_by: null
tags: [native-bit, genus, constructive-sampling, quadratic-tori]
---

There is a factor-free sampler for the common-scale record together with encodings of **every low native Fourier word in that same batch**: $J_i\bmod32$ for $N\equiv7\bmod8$, and $J_i\bmod16$ for $N\equiv3\bmod8$. Each bit is released as an independent uniform Jacobi-positive residue conditioned to be square modulo $N$ for bit 0 and nonsquare for bit 1. The promise and TV error are those of [[common-scale-short-log-sampling]], not an additional error per bit. This is a modified readout. The tags have disjoint supports, but are not efficiently readable by any algorithm given here. No new bit of the discrete logarithm is asserted to be publicly decoded.

Use the notation of [[native-bit-genus-calibration]]. The public discriminants have opposite local types. Put $v_i=-D_i\bmod N$ and $v_-=v_1 v_2\bmod N$. Each $v_i$ is Jacobi positive; the hidden sign $g(v)=(v/p)=(v/q)$ thus satisfies $g(v_-)=-1$. This gives a certified translating element on the promised pair **without needing to identify which $v_i$ is square**. The paired target log is $d=g(v_1)\Delta$, or its negative if the inverse target was requested; a public centering by a multiple of 32 has no effect on these bits. The log is odd, so in the common-scale coupling $U_i=dJ_i\bmod A$. Keep the public record exactly as in that sampler.

For $N\equiv7\bmod8$ set $m=32$, $r_0=E$, $r_1=E-8(1+(N+1)/4)$ modulo $m$. Then $\Delta\equiv r_e\bmod m$ for $(-1)^e=g(2)$. For $N\equiv3\bmod8$ set $m=16$, $r_0=r_1=E\bmod m$; there is no class at two to evaluate. Given $U_i$, compute $z_0=U_i/r_0$, $z_1=U_i/r_1\bmod m$ using modular inverses. Write $b_j(z)$ for bit $j$ of the canonical residue. Negation of $z$ flips exactly the bits strictly above its lowest set bit (and no bits for $z=0$). The position of this bit is the same for $U_i,z_0,z_1$ modulo $m$. For $0\le j<\log_2 m$ put

$$a_j=b_j(z_0),\quad h_j=b_j(z_0)\mathbin{\oplus}b_j(z_1),\quad l_j=b_j(z_0)\mathbin{\oplus}b_j(-z_0\bmod m).$$

The native bit is $a_j\oplus h_je\oplus l_j[ g(v_1)=-1 ]$. For an inverse target add the known bit $l_j$ to $a_j$ modulo two. Therefore a tag with exactly the right law is

$$Z_{ij}^{\,2}\,v_-^{a_j}\,2^{h_j}\,v_1^{l_j}\bmod N,$$

where the $Z_{ij}$ are fresh uniform units. In the $N\equiv3\bmod8$ case $h_j=0$, so the possibly Jacobi-negative 2 is never used. Squaring a uniform unit is uniform on the square subgroup; multiplying a representative by it erases everything but the specified genus. These conditional distributions are independent across tags, regardless of repetitions or zero words. Unit rejection and all operations take expected polynomial time. The proof couples the entire batch to the old blind sampler; the tags use the exact native bits on that coupling and the only approximation comes from the old secondary bins.

**Class-valued version.** For $D_i=-\ell_i$ on the original prime list replace $v_i$ by the public form $B_{\ell_i}$ above $\ell_i$, $v_-$ by their class product, and $2$ by $B_2$ when used. The same parity calculation holds in $\mathrm{Cl}(-N)/\mathrm{Cl}(-N)^2$. Multiplying each representative by the square of an independent nearly uniform ideal class gives a sample nearly uniform within the *actual* native bit's genus. The [class sampler](factored-ideal-class-smoothing.md) has adjustable precision; sum its TV errors over the tags. Further multiplication by an independent $1/a$-tilted class changes the two conditional laws to $h^{-1}(1+(-1)^b\delta\gamma(C))$ at class $C$, with $h=|\mathrm{Cl}(-N)|$ and $\delta=\mathbb E_{1/a}\gamma$. This is a public, noisy genus encoding, not the tilted law conditioned on a requested genus. The simpler unit-valued construction above is exact conditional on the native words and needs no class sampling.

[Public tag generator and independent exhaustive native-word and support checks](../checks/native_genus_tags.py). To read a tag rather than generate it requires a residuosity decision; see [[first-native-layer-quadratic-residuosity]].