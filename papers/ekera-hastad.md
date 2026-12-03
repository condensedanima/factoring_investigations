# Ekerå and Håstad: Quantum algorithms for computing short discrete logarithms and factoring RSA integers

[arXiv:1702.00249](https://arxiv.org/abs/1702.00249) · [PDF](ekera-hastad.pdf).

§5.2.2 constructs $x=g^{(N-1)/2}$ in a cyclic subgroup of the units of $N=pq$, where $p,q$ are distinct odd primes. The short logarithm sought is $d=(p+q-2)/2$. The identity $x=g^d$ holds for every unit, since $\operatorname{lcm}(p-1,q-1)\mid\varphi(N)/2$. The text imposes subgroup order greater than $d$ to distinguish that logarithm in the interval; §5.2.4 gives a stronger order requirement for its quantum routine, $|G|\ge 2^{\ell+m}+2^\ell d$ in its parameters. The algorithm does not assume that classical modular exponentiation alone yields the short logarithm.

A classical subtarget avoids sampling a two-dimensional Fourier distribution or choosing one generator of sufficiently large order: a **known divisor** of $\varphi(N)/2$ large relative to the uncertainty in $d$ suffices. See [[short-log-divisor-list]] ([interval and list bound](../claims/short-log-divisor-list.md)). An estimate of the order's size is not a known divisor.