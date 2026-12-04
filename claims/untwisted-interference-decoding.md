---
id: untwisted-interference-decoding
title: One sufficiently precise untwisted intensity splits a 1-mod-4 semiprime
kind: lemma
status: proved
quantifier: "every N = pq with distinct primes p,q both 1 mod 4 and the specified dyadic approximation"
assumes: []
depends_on: [two-twist-gauss-split]
superseded_by: null
tags: [factoring, gauss-sums, interference, continued-fractions]
---

# One sufficiently precise untwisted intensity splits a 1-mod-4 semiprime

Let $z=\tfrac14|\sum_{x\bmod N}(x/N)e^{2\pi i x^2/N}|^2$. Given $N$ and a dyadic approximation to $z$ of absolute error at most $\delta=2^{-32}N^{-3}$, one can deterministically recover a prime divisor in polynomial bit time. No twist, nonresidue, or factor is supplied. $O(\log N)$ bits of precision suffice; this lemma does **not** compute the approximation.

Uses the local identity in [[two-twist-gauss-split]]: $z=(p+c\sqrt p)(q+d\sqrt q)$ with nonzero signed integers $c^2<p$, $d^2<q$ (the CRT signs are included). Put $B=cd$, $D=qc^2+pd^2$, $H=D-B^2$. Subtracting $B\sqrt N$ from $z-N$ and squaring gives

$$\gamma=(z-N)^2/N=H+B\beta,\qquad \beta=2z/\sqrt N,\qquad |B|<\sqrt N.$$

Compute dyadics $g,b$ with $|g-\gamma|\le8\delta$, $|b-\beta|\le4\delta/\sqrt N$. This uses $0<z<4N$, ordinary rational arithmetic and integer square-root approximation with $O(\log N)$ precision bits. Take the first continued-fraction convergent $h/s$ of $b$ with $s>4\sqrt N$ (the threshold can be tested by squaring).

**Denominator bound.** $\beta=2(\sqrt N+c\sqrt q+d\sqrt p+B)$ is an irrational algebraic integer in the biquadratic field: $1,\sqrt p,\sqrt q,\sqrt N$ are linearly independent over $\mathbb Q$. All four conjugates have absolute value less than $8\sqrt N$. For any convergent $h_0/s_0$ of $b$ with $s_0\le4\sqrt N$, $|s_0 b-h_0|\le1$. Hence the other three conjugates of $s_0\beta-h_0$ have absolute value less than $82N$. Its norm is a nonzero rational integer, so $|s_0\beta-h_0|\ge(82N)^{-3}$. Subtracting $s_0|b-\beta|\le16\delta$ leaves $|s_0b-h_0|\ge (82N)^{-3}/2$. Such a convergent cannot be terminal. The convergent inequality $|s_0b-h_0|\le1/s_{\rm next}$ now gives both existence and $s\le2(82N)^3$.

**Decode.** Since $|sb-h|\le1/s$, we have
$$|sg-(sH+Bh)|\le8s\delta+4s\delta+|B|/s<1/2.$$
Round $sg$ to the integer $J=sH+Bh$. The centered residue $Jh^{-1}\bmod s$ recovers $B$ because $s>4\sqrt N$ and $\gcd(h,s)=1$. Then $H=(J-Bh)/s$ and $D=H+B^2$. The roots of $X^2-DX+NB^2$ are the integers $qc^2$ and $pd^2$; either yields a prime factor by gcd with $N$, since $p\nmid c$ and $q\nmid d$. All integers in the decoding have $O(\log N)$ bits.

**Tradeoff.** The two-twist theorem tolerates error $1/8$ on each unnormalized intensity. Here no twist is needed, but the normalized intensity $4z/N^2$ needs absolute error $2^{-30}N^{-5}$. Polynomial precision *length* is not a proof of a polynomial-time evaluator or sampling cost.
