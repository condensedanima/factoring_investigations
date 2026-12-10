---
id: unitary-divisor-additive-checksum
title: One quadratic ring encodes full selected prime powers with factor-aware decoding
kind: theorem
status: proved
quantifier: "all N coprime to 6, all unit selectors D, including empty or full selection and arbitrarily many prime powers"
assumes: []
depends_on: [scalar-hidden-prime-checksum, additive-window-fourier-factor-extraction]
superseded_by: null
tags: [factoring, prime-powers, hidden-period, randomized-encoding, Fourier-learning]
---

Let $D\in(\mathbb Z/N)^\times$, $n=\lceil\log_2(2N)\rceil$, and let $m$ be the product of the **full** prime powers $r^e\parallel N$ at which $(D/r)=1$. One public selector and one rank-two algebra suffice for an affine-equivariant randomized encoding of $x\bmod m$. With $t=n+2\lambda$ independent pads its law at every $x$ is within $2^{-\lambda-1}$ of a channel of $x\bmod m$ alone. Given the factors, $h$ shared sign tests suffice to decode $x\bmod m$ with probability at least $1-\omega(m)2^{-h}$. Thus $t=3n$, $h=\lceil\log_2(4n)\rceil$ give exponentially small leakage from the complementary divisor and constant decoding failure with $O(n\log n)$ tags. This is not just the squarefree period of [[quadratic-additive-residue-labels]].

Use the common-$\gamma$ checksum of [[scalar-hidden-prime-checksum]] with $h$ independent public $\gamma_j$. Make just one change: for each tag keep the same **scalar** $a=k_i(u^2+\gamma_j)/(u^2-\gamma_j)$ but publish $W=(a+k_i)w^2$ with a fresh uniform unit in $E=(\mathbb Z/N)[z]/(z^2-D)$ in place of the scalar square mask. The local square cosets of $W$ are now independent over distinct primes, even if many selectors are nonsquare locally. The sampler, its masks and all public affine changes still need only the supplied $N,D$; scaling by $v$ sends $a,W\mapsto va,vW$. Rejection of $u^2=\gamma_j\bmod r$ among units costs at most two exclusions at each $r$. In increasing order the distinct $r_i\ge2i+3$, so the acceptance probability is at least $\prod_{i=1}^{\omega(N)} i/(i+1)=1/(\omega(N)+1)$. Unit sampling in $E$ also has inverse-polynomial acceptance (at each prime at least $(1-1/r)^2$).

At a selected prime reduce one split coordinate of $W$ modulo $r$ using a root of $D$ in the known residue field. The sign test of the dependency orients the two roots of $K_i$ as soon as some $\gamma_j$ is nonsquare there. Since $K_i$ is a unit and $r$ odd, the two roots modulo $r^e$ each lift uniquely from modulo $r$. Thus **one orientation modulo $r$ determines the whole pad modulo $r^e$**. A union bound over selected primes and CRT give the decoding guarantee, including $m=1$ (vacuous) or $m=N$. All computations with known factors have expected polynomial bit cost.

At an unselected $r^e$ every scalar unit is square in $E$ locally, by residue-field squareness and Hensel lifting. The tag $W$ is then independent of that pad sign given $a$, and $u\mapsto\gamma_j/u$ makes the law of $a$ invariant under $k_i\mapsto-k_i$. The signs are fair and independent at every unselected prime and pad, conditional on all side data before the checksum, and on the checksum modulo $m$. For a nonzero additive frequency $b\bmod r^e$ and a uniform unit root up to sign,
\[
 \mathbb E\cos^2(2\pi b k_i/r^e)=\tfrac12\bigl(1+\mathbb E\cos(4\pi b k_i/r^e)\bigr)\le\tfrac12.
\]
Indeed subtract the sum over multiples of $r$ from the sum over all residues: the normalized unit character sum at $2b$ is $-1/(r-1)$ if $r^{e-1}\mid b$, zero otherwise. This includes nonprimitive additive frequencies. A nonzero character on $\mathbb Z/(N/m)$ has a nonzero component at some unselected prime power. Independence of the uniform squares across pads and CRT therefore bounds the expected squared transform of the conditional pad-sum law there by $2^{-t}$. Parseval and Jensen bound the mean joint TV from uniform by $\tfrac12\sqrt{(N/m-1)2^{-t}}$. Replacing just that checksum component by uniform proves the assertion, without any pointwise claim about a particular subset-sum instance.

For every proper $1<m<N$ and dyadic $m/8\le H\le m/4$, the factors give a constant-advantage test of adjacent plaintext windows. Conversely any inverse-polynomial gap gives a proper factor by [[additive-window-fourier-factor-extraction]] applied to the ideal channel and then the real queries; use the $t=3n$ error bound above. For a uniform $D$ the subset of prime powers is a fair independent subset: when $N$ has at least two distinct primes, a proper nontrivial $m$ occurs with probability at least $1/2$. A putative uniform efficient test on an inverse-polynomial fraction of those mixed selectors at an appropriate dyadic scale on **each** input would therefore give full BPP factorization. Try all dyadic scales, verify proper gcds and recurse; primes, perfect powers and factors 2 and 3 are handled directly. The result actually constructed here is a factor-decodable channel on arbitrary prime powers, not the missing test without factors.

[Prime-power decryption, affine and nonprimitive-frequency controls](../checks/unitary_additive_checksum.py).
