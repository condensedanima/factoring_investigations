---
id: native-prefix-lattice-completion
title: A quarter-length native logarithm prefix suffices on every odd semiprime
kind: theorem
status: proved
quantifier: "every N=pq with distinct odd primes; deterministic completion from the stated low bits and randomized polynomial construction of the short-log inputs"
assumes: []
depends_on: [one-native-bit-short-log-calibration]
superseded_by: null
tags: [small-roots, quadratic-tori, short-logarithms, quantum-simulation, factoring]
---

Put $p<q$, $t=1$ for $N\equiv1\bmod4$ and $t=-1$ for $N\equiv3\bmod4$. Use the **even** short logarithm $u=(q-tp)/2$, the half-gap in the first case and the half-sum in the second. Put $n=\operatorname{bitlength}(N)$, $k=\lceil n/4\rceil+2$, $L=2^k$. There is a deterministic polynomial-time algorithm which, given $N$ and $u\bmod L$, factors $N$. Either sign of the supplied prefix suffices by trying both. If the full short log has fewer than $k$ bits, use it directly. This does not compute the prefix. It removes the need to simulate the later native-bit calls, including on unbalanced inputs.

**Why switch encodings?** The complementary coordinate $v=(q+tp)/2$ is always odd and $v^2=u^2+tN$. Given the prefix, lift the roots of this odd square one binary digit at a time modulo $L$, retaining at most four possibilities at each step. For each root $v_0$ list $u+v_0$ and $t(v_0-u)$ modulo $L$. The list contains the low residues of both prime factors. Using the gap on *both* congruence classes can instead produce a highly singular square with exponentially many roots at a given precision.

For a candidate residue $r$ seek a factor $r+Lw$. A gcd handles $w=0$. Try dyadic shells $P\le p<2P$ up to $\sqrt N$. The monic linear polynomial $f(w)=w+rL^{-1}\bmod N$ vanishes modulo $p$ at the true $w$. Write $\beta=\log_N P$ for the proof; the public divisor lower bound supplied to the algorithm is the integer $P$. Since $\beta-1/4\le\beta^2$ and $L\ge4N^{1/4}$,

$$0\le w<2P/L\le\tfrac12 N^{\beta^2}.$$

Apply [Cohn–Heninger, Theorem 1.1, pp. 2–3](../papers/cohn-heninger-ideal-coppersmith.pdf#page=2), the unknown-divisor form of the univariate small-root theorem, with radius $\lfloor(2P-1)/L\rfloor$. Check each candidate by division. The number of shells is $O(n)$ and the number of residues is bounded independently of $N$. This uses the classical partial-factor theorem; the transfer here is choosing which native log to read so its prefix always gives a unit square, and doing so on the existing long-clock scale.

**Actual native inputs for either sign of $t$.** Put $E_t=(N-t)/2$. Pick two discriminant units $D_i$ independently uniformly subject to $(D_i/N)=-t$, by Jacobi rejection. Let $\epsilon_i=(D_i/p)$, so $(D_i/q)=-t\epsilon_i$. At $p,q$ the norm-one torus orders are $p-\epsilon_i$ and $q+t\epsilon_i$. They are even and half their product equals $E_t-\epsilon_i u$. Hence $w_i^{E_t}=w_i^{\epsilon_i u}$ on that torus. The two signs are opposite with probability $1/2$. On such a trial $G=(w_1,w_2)$ and $X=(w_1^{E_t},w_2^{-E_t})$ have log $\epsilon_1 u$. Try also $X^{-1}$. Sampling a uniform norm-one element requires only $z/\bar z$ for a uniform unit of the quadratic algebra. The local maps are onto by cyclicity in the inert case and by taking ratios in the split case. A proper gcd encountered while sampling is already an answer.

Use eight independent norm-one elements as the tuple $w_i$ in each torus. Conditional on the discriminants the local projections at $q$ are uniform independent samples in each cyclic group of sizes $q-1,q+1$ on the good orientation. For each prime $s$ dividing a size, the probability its full primary order is missed by the tuple is $s^{-8}$. A union bound for both tori costs at most $2\sum_{m\ge2}m^{-8}<1/50$. Otherwise the order of $G$ is at least $\mathrm{lcm}(q-1,q+1)=(q^2-1)/2$. The least dyadic $M>u$ and $B=2^{\lceil(\log_2 M)/2\rceil}$ therefore satisfy $MB=O(q^{3/2})\le\operatorname{ord}(G)$ for all sufficiently large $q$. Try the dyadic bounds; small cases are finite. Use [[one-native-bit-short-log-calibration]] **only until** the first $k$ low digits are known (or the candidate log is already complete); output only verified factors. This proves the claimed promised-input transfer with no group order supplied and no need to recognize good trials. It is not a construction of the native selector. In particular the $B_2$ calibration for the *odd signed gap* in [[native-bit-genus-calibration]] is not a genus oracle for the *even sum* here.

[Standalone prefix-to-factor algorithm, dyadic root and torus controls](../checks/native_prefix_completion.py). The finite end-to-end inputs supply only $N$ and a prefix to the completion algorithm; no factor or native-bit oracle is used inside it.