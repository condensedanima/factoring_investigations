---
id: short-quadratic-norm-nonresidue
title: A short sum of two squares with one coordinate 1 is a nonresidue
kind: conjecture
status: open-target
quantifier: "every prime q = 7 mod 8, including small primes, with the explicit square-log cutoff"
assumes: []
depends_on: []
superseded_by: null
tags: [quadratic-characters, conjecture, norm-one-torus]
---

**Proposed arithmetic hypothesis, not a consequence asserted for GRH.** For every prime $q\equiv7\bmod8$, the least positive $t$ with $((t^2+1)/q)=-1$ is at most $\lceil\log_2q\rceil^2$. The bound has no unspecified constant or exceptional inputs. A single prime and its initial run of Legendre symbols can refute it. Complete-field counts alone do not control this particular short initial interval. Under quadratic Dirichlet GRH, the two-variable replacement $x^2+y^2$ with both coordinates polynomially bounded is already sufficient in [[signed-local-orders-on-blum-pairs]].

If the one-variable hypothesis holds, that lemma's last search can instead set $D=t^2+1$, $x=t$, $y=1$ and enumerate $t\le\lceil\log_2N\rceil^2$, without GRH. If $q+1\mid M$, an inert $D$ at $q$ guarantees distinct norm-one 2-heights and gives a checked factor. The conjecture predicts an independently measurable character run, **not** existence of a useful $M$. Even a proof would not produce the exponent.

A fixed upper bound on $t$ is false. For any $T$, Dirichlet gives primes $q\equiv-1\pmod{8\prod_{t=1}^T(t^2+1)}$. Odd primes dividing any $t^2+1$ are $1\bmod4$, and by quadratic reciprocity each is a square modulo these $q$. So is 2. Thus all $t^2+1$ for $1\le t\le T$ are squares modulo $q$. This shows why a bound growing with the input is necessary; it does not disprove the square-log scale. [Finite search and torus-chain checks](../checks/small_norm_torus.py).
