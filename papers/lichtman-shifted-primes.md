# Lichtman: smooth shifted primes

[Jared Duker Lichtman, *Primes in arithmetic progressions to large moduli, and shifted primes without large prime factors*, arXiv:2211.09641](https://arxiv.org/abs/2211.09641); [primary PDF](lichtman-shifted-primes.pdf#page=1).

Theorem 1.1 (p. 1): for fixed nonzero integer $a$ and $\beta>15/(32\sqrt e)$ there is $C$ such that $\gg x/(\log x)^C$ primes $x<p\le2x$ satisfy $P^+(p-a)\le x^\beta$. The count is in an octave, not just infinitely many favorable primes. The exponent applies to the largest **prime** factor, not the largest full prime power; the theorem imposes no $p\equiv3\bmod4$ constraint.

[[small-degree-congruence-targets]] uses $a=1$, deletes integers with a large repeated prime power, and deals with unrestricted two-primary exponents via [[two-primary-public-character-rows]]. The paper does not prove a factoring reduction, a density estimate for all inputs to one, or an efficient way to decide the resulting polynomial congruences.
