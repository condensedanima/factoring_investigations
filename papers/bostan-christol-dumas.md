# Bostan, Christol and Dumas: Fast Computation of the Nth Term of an Algebraic Series over a Finite Prime Field

Alin Bostan, Gilles Christol and Philippe Dumas, ISSAC 2016. [arXiv:1602.00545v2](https://arxiv.org/abs/1602.00545v2) · [PDF](bostan-christol-dumas.pdf).

Theorem 11: given $E(x,y)\in\mathbb F_\ell[x,y]$ of bidegree at most $(h,d)$ with $E(0,0)=0$ and $E_y(0,0)\ne0$, let $f$ be its formal root with $f(0)=0$. They compute $[x^N]f$ in $O(h^2(d+h)^2\log N)+\widetilde O(h(d+h)^5\ell)$ field operations. Thus the dependence on $N$ is logarithmic once an appropriate equation is in hand. Algebraicity and uniform access to the equation are substantive assumptions.

Why try this for factoring? [Jacobi's formula](https://dlmf.nist.gov/27.13.iv) gives $r_4(N)=[x^N]\theta^4=8\sigma(N)$ for odd $N$, counting signed, ordered four-square representations. For $N=pq$ with $p\ne q$, $p+q=r_4(N)/8-N-1$. A polynomial-time exact count would recover both primes, unlike finding one representation. But the full four-square series is transcendental modulo every odd prime: [[four-square-series-nonalgebraic]] ([proof](../claims/four-square-series-nonalgebraic.md)). At 2 it is constant. This specific fast-extraction theorem cannot be plugged in. Binary algorithms need not be finite automata; this does not rule them out.
