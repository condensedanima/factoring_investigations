# A bare Lucas trace splits the same inputs

The [native quartic trace trial](2026-12-07-even-native-quartic-trace.md) found proper divisors on seven of eight semiprimes. I removed the quartic sample rather than increasing the budget. On the very same chart stream, with the same odd power $K$, its initial scalar $S_0=-4x-2$ alone split **eight of eight**, including $5476687\mid32841922969099$, the previous miss. The result remained eight of eight when I also removed the Jacobi screen. This is not a speed claim from eight runs. The comparison below explains why this readout does not improve the asymptotic probability of getting a divisor.

**Regular outputs.** Sample $x$ uniformly modulo $N=pq$, $p,q$ distinct odd primes; require the original Jacobi conditions on $D_1=x,D_2=-1-x$ and that both are units. Initializing the conic at $a=b=1$ gives $S_0=-4x-2$, affine uniform before rejection. At $r\mid N$ write $\chi$ for the Legendre symbol. Given the two signs $\chi(D_i)$, $S_0\bmod r$ is uniform on the cell
\[
 C=\{S:\chi(S+2)=\chi(-D_1),\quad \chi(S-2)=\chi(D_2)\};
\]
indeed the affine map has inverse $x=-(S+2)/4$. Conditioning on a specified pair of local cells at $p,q$ gives their uniform product. The public eligibility event is a union of such cell pairs.

Fix an eligible $x$. In the quartic algorithm $z'=a+b\sqrt{-D_2/D_1}$ is uniform on its norm fiber, the conic $D_1a^2+D_2b^2=-1$. This follows since $z'=(1+\sqrt{-D_2/D_1})w/\bar w$ with uniform unit $w$, and $w\mapsto w/\bar w$ is onto the norm-one torus with constant fiber size at either type of prime. On $S\ne\pm2$ the trace equations give $a^2=-(S+2)/(4D_1)$ and $b^2=(S-2)/(4D_2)$. Thus every $S\in C$ has exactly four conic preimages and every other regular $S$ has none. Each endpoint has zero or two preimages. The whole conic has $r-\chi(-D_2/D_1)$ points. The endpoint probability is at most $4/(r-1)$.

Consequently, on each local cell pair, the randomized trace either hits an endpoint at a prime or resamples a uniform element in the **same** cell pair. For any subsequent predicate on $(N,S)$, including a split by an exponent chosen from $N,S$, the per-raw-chart probability of success on regular randomized outputs is at most the probability of success from $S_0$ with the original chart screen. For all outputs the excess is at most $4/(p-1)+4/(q-1)$. This comparison concerns the trace, not readouts that keep $a,b$ or correlate several shots. Incidental gcds in the auxiliary unit sampler are not charged as trace successes in this argument. There is no hidden-factor test in the bare algorithm.

**Exact bare splitting probability.** Write $V_K(z+z^{-1})=z^K+z^{-K}$ with $K$ odd. For uniform $S\bmod r$, the probability of $V_K(S)=2$ and of $V_K(S)=-2$ are each
\[
 A_r=\frac{\gcd(K,r-1)+\gcd(K,r+1)}{2r}.
\]
For $+2$, enumerate $z^K=1$ in the split and nonsplit tori, divide the nonidentity counts by two for inversion, and add the common identity exactly once. The intersection consists of $\pm1$ and $-1$ is not a $K$-th root of $+1$ for odd $K$. Oddness gives the count for $-2$ by negation. At $p,q$ the endpoint tests fail to give a proper gcd exactly when both miss or they hit the same endpoint. Thus for uniform $S\bmod N$ the exact success probability of checking both gcds is $2(A_p+A_q)-6A_pA_q$. Its dependence on $r\pm1$ has not gone away.

**Checks.** `python3 checks/native_trace_lucas_control.py`, CPython 3.14.8, standard library, uses $B=4096$, 48 raw charts, previous public moduli and seeds. It replays the original seven reported divisors, checks all returned divisors by division, enumerates local fibers up through 41 and checks the composite count exhaustively for three prime pairs and six exponents. [Program and panel](../checks/native_trace_lucas_control.py). The reported mod-eight mark in the older note is for the *even* short logarithm with $(2/N)=-1$; it adds no precision to the prefix up to sign. Neither this control nor those factorizations decide the square class of 2 on $(2/N)=+1$.
