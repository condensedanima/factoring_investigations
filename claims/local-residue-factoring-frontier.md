---
id: local-residue-factoring-frontier
title: Sharp error versus certified coverage for factoring with public residue predictions
kind: theorem
status: proved
quantifier: "every fixed rational 0≤rho≤1/4, as X tends to infinity, for balanced products X<p<q≤2X"
assumes: []
depends_on: [noisy-crt-orbit-factorer]
superseded_by: null
tags: [integer-factoring, CRT, decoding, lattice, counting, optimality]
---

Write $s=1-\rho$. For every fixed rational $0\le\rho\le1/4$, a deterministic polynomial-time algorithm on **$N$ alone** splits at least
\[
       X^{\,2-1/(2s)-o(1)}
\]
distinct $N=pq$, $X<p<q\le2X$. In the counted family, for either prime **every** one of its six public predictions is wrong on at least $\rho-o(1)$ of the CRT log weight; one is correct on at least $s-o(1)$. The primes can have gap $\gg X$ and no shared dyadic suffix $2^{\lceil(\log_2 X)/4\rceil}\mid p\pm q$. At $\rho=0$ there is no error requirement. At $\rho=1/8$ the exponent is $10/7$; at $\rho=1/4$ it is $4/3$. This is a counted, generally sparse class; it is not general factoring in P.

**Optimality statement.** Allow *any* functions of the entire residue $N\bmod M$ to predict a list of $X^{o(1)}$ words, not just primewise functions or invertible group homomorphisms. Allow a shell menu of $X^{o(1)}$ moduli $M\le X^{1+o(1)}$, and any extra label from a set of cardinality $X^{o(1)}$ (the choice of modulus or label may depend arbitrarily on $N$). Decoder degrees and multiplicities may be chosen after seeing the input. Among pairs where the used word has wrong log fraction at least $\rho-o(1)$, the number meeting the *joint divisor/CRT determinant certificate* of [[noisy-crt-orbit-factorer]] is **at most** $X^{2-1/(2s)+o(1)}$. No restriction is placed on the time spent generating a word from its allowed inputs. The bound does not apply to success outside this certificate, arbitrary algorithms using the full $N$ to predict a word, or new interpolation constraints. A failure to distinguish these would give a false general factoring lower bound.

Precisely, take the whole balanced factor interval $[\lfloor\sqrt{N/2}\rfloor,\lfloor\sqrt{2N}\rfloor]$, with integral center and maximum distance $R=\Theta(X)$ to its endpoints. For the candidate word $a$, the agreeing log fraction at $r$ is $\log G/\log M$, $G=\gcd(M,r-a)$. The certificate meant throughout is the strict inequality
\[
 \sqrt{d+1}\,2^{d/4}R^{d/2}
 N^{u(u+1)/(2(d+1))}M^{v(v+1)/(2(d+1))}<r^uG^v
\]
for integers $d\ge1$ and $0\le u,v\le d$. It follows by the triangular rows $N^{(u-i)_+}M^{(v-i)_+}(z+C-w)^i$ for $0\le i\le d$ in the dependency. In that row construction, taking $u$ or $v$ above $d$ merely inserts a common factor $N$ or $M$ per excess unit into every row, costing at least its benefit $r$ or $G$ in the test. Knowing a *shorter factor interval*, or altering the lattice to exploit one, is not part of the upper-bound model.

**Upper bound.** Let $M=X^\mu$, $G=\gcd(M,r-a)=X^\gamma$, $r\in\{p,q\}$, and $d,u,v$ be the degree and the two multiplicities from the certificate. With $A=u/d,T=v/d$ in $[0,1]$, take its logarithm, divide by $d\log X$, drop the positive LLL loss, and use $u(u+1)/(d(d+1))\ge A^2$ and the analogous inequality for $T$. Since $r,R=\Theta(X)$ and $N=\Theta(X^2)$, certification requires
\[
  1/2-O(1/\log X)\le A-A^2+\gamma T-\mu T^2/2\le 1/4+\gamma^2/(2\mu).
\]
A subpower modulus cannot certify: already $\gamma T-\mu T^2/2\le\gamma/2$ since $\mu\ge\gamma$. The error condition gives $\gamma\le(s+o(1))\mu$; hence $\gamma\ge 1/(2s)-o(1)$. These estimates are uniform in the degree; at $M=1$ the certificate is impossible for large $X$.

Now fix $M$, an extra label, a word index, and a divisor $D\mid M$ of size at least $X^{1/(2s)-o(1)}$. For each unit $b\bmod M$ that word specifies a residue $a(b)\bmod D$ for $p$. There are at most $1+X/D$ possible $p$, and for each at most $1+X/M$ possible $q$ since $q=bp^{-1}\bmod M$. Summing over $b$ costs at most $M(1+X/D)(1+X/M)\le X^{2+o(1)}/D$. Interchanging $p,q$ costs a factor two. Take $D=G$ and sum over the subpower number of divisors, moduli, labels and words. Nonunits contribute at most $X^{1+o(1)}$ pairs because each menu modulus has $O(\log X)$ prime divisors. This proves the upper bound, without prime-distribution estimates.

**Construction, $0<\rho\le1/4$.** Use the same six $\mathbb F_8$ rotations as [[noisy-crt-orbit-factorer]], but stop at the first whole triple product $M\ge N^{1/(4s^2)}$. Thus $M=X^{\mu+o(1)}$ with $\mu=1/(2s^2)$. Use the degree $d=\max(18,\operatorname{bitlength}(\operatorname{bitlength}(N)))$, and multiplicities $u=\lfloor d/2\rfloor$, $v=\lfloor sd\rfloor$. These and the six words are explicit before any decoding. Set $\gamma_*=1/(2s)$ and $h=(\log\log X)^{-1/3}$. In the counting proof only, stop a whole-triple prefix $G_0$ just at or above $X^{\gamma_*+h}$. It is eventually present in every schedule in the shell, as $\gamma_*<\mu$. At $G\ge G_0$ the normalized log margin of the finite certificate is at least
\[
 (1/2-1/4)+(\gamma_*+h)s-\mu s^2/2-1/2+O(1/d+\log\log X/\log X)=sh+o(h)>0.
\]
Here one can bound $G$ from below by $G_0$ in the test. The possible last-triple overshoot is polylogarithmic, $d\asymp\log\log X$, and the LLL constant contributes $O(1/\log X)$ after normalization. This is one uniform polynomial algorithm for each fixed $\rho$, not a different nonuniform decoder for each $X$.

The fixed prefix count in the dependency gives $\gg (X/\log X)^2/\varphi(G_0)$ distinct pairs with $q=\tau^j(p)\bmod G_0$ for some $1\le j\le6$. Indeed the Brun–Titchmarsh coefficient is $2/(1-\gamma_*)+o(1)\le6+o(1)$ versus orbit factor $7-o(1)$. As in the dependency one may retain $.97$ of shell primes first for rough neighbors and remove linear-small-gap pairs and the dyadic suffixes. With $M_+$ the upper schedule, discard pairs with $V=\gcd(M_+,(p-q)(p+q))\ge X^{\gamma_*+2h}$. The cost is $O((X+X^{2-\gamma_*-2h})3^{\omega(M_+)})$, negligible compared to $X^{2-\gamma_*-h}/(\log X)^{O(1)}$ because $\omega(M_+)=O(\log X/\log\log X)$. Agreement at any coordinate in any word for either factor implies that coordinate divides $V$. This gives $\log G/\log M\le s+o(1)$ for all the words, and $\log G_0/\log M\ge s-o(1)$ for the successful one.

**Endpoint $\rho=0$.** Use $v=d$ and $M\ge N^{1/4+1/d}$ instead. In the proof take $G_0$ equal to the *largest* modulus in the shell. It is $X^{1/2+o(1)}$, even if $d$ changes by one, and contains every smaller triple prefix. On same-orbit pairs one word is entirely correct, so $G=M$. With $A=u/d$, $A-u(u+1)/(d(d+1))=1/4-1/(4d)+O(1/d^2)$, while $\log_X M\ge 1/2+2/d$. Substituting directly in the finite certificate gives positive margin $\ge 3/(4d)+O(1/d^2+1/\log X)$. The orbit coefficient is now $4+o(1)<7$; counting gives $X^{3/2-o(1)}$ successes. This endpoint is an extremal statement for this method, not priority for reconstructing a factor from an exact residue.

[Executable implementation and independent end-to-end checks for all three displayed parameter choices](../checks/crt_error_frontier.py); [core prediction and decoding code](../checks/direct_factor_construction.py). [[noisy-crt-certificate-count]] gives the sharper finite-degree count for the original unmodified rank-ten schedule. No lower bound for arbitrary LLL heuristics or unrestricted factoring is claimed.
