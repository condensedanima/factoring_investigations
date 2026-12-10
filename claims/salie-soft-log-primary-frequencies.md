---
id: salie-soft-log-primary-frequencies
title: One ordinary Salié intensity family has a heavy Fourier frequency for every primary factor
kind: theorem
status: proved
quantifier: "all odd N with at least two distinct prime factors, arbitrary multiplicities; chosen unit scales at this same N"
assumes: []
depends_on: []
superseded_by: null
tags: [Salie-sums, heavy-Fourier, prime-powers, classical-reduction]
---

Let $e_N(x)=\exp(2\pi i x/N)$ and $J=(\cdot/N)$. Define, at unit scales,

$$I_N(t)=N^{-1}\left|\sum_{x\in(\mathbb Z/N)^\times}J(x)e_N(t(x+x^{-1}))\right|^2.$$

A fixed oracle approximating $I_N(t)$ with absolute error at most $10^{-8}$ at chosen units of this **one** modulus suffices for randomized polynomial-time splitting. There is no second torus, restriction on the number of prime divisors, or squarefreeness hypothesis. The measurement is an intensity on the displayed scale, not a normalized circuit probability. No classical evaluator for it is supplied. For exactly two primary components [[deterministic-salie-intensity-decoding]] already gives a deterministic decoder with a looser noise tolerance. The gain here is the arbitrary number of components.

**CRT spectrum after taking a logarithm.** Write $P=p^e\parallel N$ for a full primary component, $B=N/P$, and $f_P=4B(B^{-1}\bmod P)\bmod N$. The classical [Salié identity](../papers/nielsen-interference-and-prefixes.md) gives, at every unit $t$,

$$I_N(t)=\prod_{P\parallel N}(2+2\cos(2\pi f_Pt/N)).\tag{1}$$

For completeness, enforce $v^2=4t^2$ by additive orthogonality in $\sum_{v^2=4t^2}e_N(v)$. The inner quadratic sum in $v$ with coefficient $y$ and linear coefficient 1 vanishes for nonunit $y$ by translation by $N/\gcd(y,N)$ (for $y=0$ use the linear sum directly). Otherwise completing the square gives $e_N(-(4y)^{-1})J(y)G_N$, with $|G_N|=\sqrt N$ by the odd-modulus quadratic Gauss formula. Substituting $x=-4ty$ proves equality in magnitude between the root sum and the normalized Salié sum. At each odd primary component the roots are precisely $\pm2t$. Their CRT phases give (1), also when $J$ is imprimitive.

Use the product in (1) to define $I^*$ on **all** scales for the proof, and set $L(t)=\log(1+I^*(t))$. This choice costs little to approximate even where the intensity nearly vanishes, and $0\le L\le\log(1+4^{\omega(N)})$. We show the normalized Fourier coefficient $\widehat L(f_P)=\mathbb E_t L(t)e_N(-f_Pt)$ exceeds $2\cdot10^{-7}$ for every $P$.

For uniform $t$, the component angles are independent; the one indexed by $P$ is $2\pi x/P$ with $x$ uniform. Put $C=\cos(2\pi x/P)$, so $\mathbb E C=0$, $\operatorname{Var} C=1/2$. Let $Y$ be the product of the other factors in (1). The Fourier coefficient is real by reflection and equals $\mathbb E[C\log(1+(2+2C)Y)]$. Conditional on $Y$ this is a covariance. It is nonnegative for all $Y$ by monotonicity; for $Y\ge1$ it is at least $(2/5)\operatorname{Var}C=1/5$, since the derivative with respect to $C$ is $2Y/(1+2Y(1+C))\ge2/5$. Here and below one may subtract the stated minimum slope times $C$ and use nonnegative covariance of increasing functions of one variable.

**Uniform probability that the other components do not suppress the signal.** For each other odd component $Q$ put $X=\log |1+e_Q(x)|^2$. Its mean is $(2/Q)\log2>0$ by $\prod_x(1+e_Q(x))=2$. Since $X=\log(2+2C)$ has slope at least $1/2$ on the allowed cosine values, $\operatorname{Cov}(X,C)\ge1/4$ and $\operatorname{Var}X\ge1/8$.

Also $X\le\log4$ and $\Pr(X<-u)\le e^{-u/2}$ for $u\ge0$. Indeed $|1+e_Q(x)|\ge4\,\mathrm{dist}(x/Q,\tfrac12+\mathbb Z)$. An interval of radius $w=e^{-u/2}/4$ about $1/2$ contains at most $2Qw+1$ grid points, and if nonempty then $1/Q\le2w$ since $Q$ is odd. Tail integration gives $\mathbb E|X|^4\le(\log4)^4+384$ and $\mathbb E|X-\mathbb EX|^4\le3200$.

Let $Z$ be the sum of $m\ge1$ independent centered variables of this form, and $\sigma^2=\mathbb E Z^2\ge m/8$. Expanding its fourth moment gives $\mathbb E Z^4\le3200m+3\sigma^4\le204803\sigma^4$. Interpolating the first, second and fourth absolute moments gives $\mathbb E|Z|\ge\sigma/\sqrt{204803}$. Since $\mathbb E Z_+=\mathbb E|Z|/2$, Cauchy–Schwarz gives $\Pr(Z>0)\ge1/(4\cdot204803)>10^{-6}$. Adding back the positive means proves $\Pr(Y\ge1)>10^{-6}$, hence the claimed coefficient bound. This step keeps the allowed additive error constant as $\omega(N)$ grows.

**Decoding.** Clip negative reported intensities to zero and take $\log(1+\cdot)$, which is 1-Lipschitz on nonnegative arguments. Allow another $10^{-8}$ for numerical rounding. The perturbed coefficients retain magnitude $>10^{-7}$. Run the [Akavia–Goldwasser–Safra heavy-coefficient learner, Theorem 5](../papers/akavia-goldwasser-safra.md), on the known **additive** group $\mathbb Z/N$. The function bound is $O(\log N)$; after rescaling to unit supremum the required squared-weight threshold is inverse polynomial. At a query with a proper input gcd return that divisor instead. At $t=0$, try the polynomially many guesses $k=2,\ldots,\lceil\log_2 N\rceil$ for the value $\log(1+4^k)$. For the right guess the path agrees, up to any early successful gcd, with an oracle that gives the exact extension at nonunits and the noisy values at units. Check the gcd of each returned frequency: $\gcd(f_P,N)=N/P$, a proper divisor. Repeat with independently chosen learner coins to reduce the failure probability. All arithmetic other than the intensity queries costs polynomially many bit operations (use polynomial-bit readings or round to this precision). Factoring in the opposite direction supplies the intensities by (1).

[Finite checks against direct Salié sums, including repeated primary factors and four distinct primes, and direct Fourier measurement of the logarithm](../checks/salie_soft_log.py). The primary frequencies describe a classical postprocessing target. They do not assert polynomial-time factoring.
