---
id: native-bit-genus-calibration
title: Genus characters calibrate the native Fourier bit on mixed semiprimes
kind: theorem
status: proved
quantifier: "distinct primes p=1 mod 4 and q=3 mod 4, in either size order; native sampler on its stated clock and order promises"
assumes: []
depends_on: [common-scale-short-log-sampling, one-native-bit-short-log-calibration, paired-torus-gap-logarithm, inverse-leading-coefficient-class-sampler]
superseded_by: null
tags: [genus-characters, CM, short-logarithms, quantum-simulation, quadratic-tori]
---

Let $N=pq$, with $p\equiv1$, $q\equiv3\pmod4$; these labels specify congruence, **not size**. Write $E=(N-1)/2$, $\Delta=(q-p)/2$. On a good pair of mixed tori of opposite local types, the public opposite-power target has signed logarithm $d=\epsilon\Delta$, where $\epsilon=(D_1/p)$ for the first discriminant. This holds for every base in that pair since each local order divides $(N-1-2\epsilon\Delta)/2$ on the first torus and $(N-1+2\epsilon\Delta)/2$ on the second. The order and clock promises remain those of [[paired-torus-gap-logarithm]] and [[one-native-bit-short-log-calibration]]. A signed logarithm causes no change to [[common-scale-short-log-sampling]]. For the nonnegative bit decoder add a dyadic offset $Q\equiv0\pmod{32}$ larger than $|\Delta|$, replacing $X$ by $XG^Q$. Try dyadic scales; at the first sufficient scale $Q=O(\max(p,q))$ and the order margin still fits the enlarged clock. Bounded sizes can be checked directly.

**Arbitrary first chart in the original prime list.** If $D_1=-\ell$ with $\ell$ an odd prime not dividing $N$ and $(D_1/N)=-1$, then $(\ell/N)=1$. Reciprocity gives $(-N/\ell)=1$ since $-N$ is a fundamental discriminant. Find an odd $b$ with $b^2=-N\bmod 4\ell$ by taking a root at the **known** prime $\ell$. The form $B_\ell=[\ell,b,(b^2+N)/(4\ell)]$ has nontrivial genus character (character of the nontrivial genus quotient) evaluated as $\gamma(B_\ell)=(\ell/p)=(D_1/p)=\epsilon$. Either root gives the same sign. For any form of discriminant $-N$, $\gamma$ on a positive represented unit $a$ is $(a/p)=(a/q)$ by genus theory. No computation of a Legendre symbol at an unknown prime is part of building the form.

Since $E-\Delta=(p-1)(q+1)/2$ is divisible by eight, the correct multiplier modulo four in the first native-bit call is $\gamma(B_\ell)E$; the shear is zero because $d$ is odd. Thus on an odd simulated pivot $U$ the correct appended bit has sign $(-1)^{\lfloor J/2\rfloor}=\chi_{-4}(U)\chi_{-4}(E)\gamma(B_\ell)$. On an even pivot both candidate bits coincide. This identifies the *same-shot* correction, not the bias of the native bit marginal.

**Two implemented stages, then a specific CM class.** On mixed inputs fix $D_1=-1$, so $\epsilon=+1$ without evaluating any genus. Include a second mixed chart of the opposite type by the original discriminant list; the Gaussian chart meets the same small-discriminant generator bound. There is a long good pair, not a public test identifying it. Then $\Delta\equiv E\bmod 8$ supplies the correct native-bit sampler at squaring levels 0 and 1. At level $j$, with parity already known, choose candidate $\lfloor U/2\rfloor\bmod2$ if bit $j+1$ of $d$ is zero and the candidate from $3U$ otherwise. These choices inherit exactly the common-scale sampler's bin error.

For $N\equiv7\bmod8$, two splits in $\mathbb Q(\sqrt{-N})$. Put $B_2=[2,1,(N+1)/8]$, the class of either ideal above two up to inversion. Set $t=(N+1)/4$, an even integer, and $e=(1-\gamma(B_2))/2$. Then

$$\boxed{\Delta\equiv E-8e(1+t)\pmod {32}.}$$

Indeed let $p=1+4u$, $q=-1+4v$. Then $t=v-u+4uv$, $E-\Delta=8uv$ and $v\equiv u+t\bmod4$. The supplementary law gives $\gamma(B_2)=(2/p)=(-1)^u$, so $e=u\bmod2$. Modulo four, $uv\equiv u^2+tu\equiv e(1+t)$. Thus **on the third call** (level 2) the new logarithm digit is bit 3 of $E$ XOR $e$. That same sign supplies the **fourth call** without a second query. Since $(2/N)=+1$, $e=0$ exactly when 2 is a square modulo $N$. A correct calibrated record on a specified valid decodable tuple gives this predicate by the native decoder. This statement alone does not recognize the promised tuple in the public list. For $N\equiv3\bmod8$, $u,v$ have opposite parity, so $\Delta\equiv E\bmod16$ already; $B_2$ does not exist in that field.

**The actual CM interface.** With $M(B)$ and $M_*$ as in the [Chowla–Selberg genus calculation](../log/grh-proof-mechanism-wave.md#one-genus-versus-all-classes), $\operatorname{sgn}(M_*-M(B))=\gamma(B)$ since $4(M_*-M(B))=\gamma(B)L(1,\chi_p)L(1,\chi_{-q})/L(1,\chi_{-N})$. Take $B=B_\ell$ for the first chart, or $B=B_2$ for the next Gaussian-chart decision. The sign for a single **specified** class, not the all-class mean, determines the corresponding sampler. The exact public $1/a$ sampler [[inverse-leading-coefficient-class-sampler]] does not label a specified class. Neither this transfer nor the two publicly calibrated stages give a general next-digit algorithm.

[Exact finite controls and public stage selector](../checks/native_bit_genus.py). The examples $N=55$ and $N=1207$ are both $55\bmod64$ but require opposite corrections at level 2. More generally fixed dyadic congruences of $N$ alone cannot recover this sign: for any fixed modulus $2^k$, $k\ge3$, and any $n\equiv7\bmod8$, choose primes $p\equiv1$ or $5\bmod 8$ in fixed lifts modulo $2^k$ and primes $q\equiv n/p\bmod 2^k$ by Dirichlet. Both have the same public residue of $N$, and the two genus signs differ. This does not obstruct algorithms using the integer $N$ itself.