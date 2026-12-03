# Rudich and Rousseau: Deterministic Factoring in Time N^{o(1)}

Isaac Rudich and Louis-Martin Rousseau, [Hexagon 2610.00600v1, Oct. 29, 2026](https://hexagonmath.org/2610.00600v1) · [PDF](rudich-rousseau.pdf) · [formalization repository](https://github.com/IsaacRudich/SubexponentialDeterministicFactoring). Independent authors credit Claude Opus 5.5 with the ideas and Lean proof; this is not an internal Anthropic paper announcing factoring in P.

Theorem 1 (`subexponentialRate`) states **one** deterministic Turing machine for the least prime factor, with $\forall k\ge1\;\exists C_k$ bounding time by $C_k2^{n/k}$ on $n$-bit inputs. Theorem 2 derives full factorization by repetition and explicitly labels that corollary as not in Lean. The authors say they audited the formal statement, not the proof; we did not run the formalization.

The method counts divisors with prescribed leading bits. The constants depend on $k$, so substituting $k=n/\log n$ does not give a polynomial-time bound. The qualitative class $2^{o(n)}$ contains polynomial functions **and** superpolynomial functions. For an explicit bound and a testable transfer target, see [Shunia](shunia-subexponential.md).
