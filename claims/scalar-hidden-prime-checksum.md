---
id: scalar-hidden-prime-checksum
title: A scalar checksum encodes an additive residue that is efficiently readable with the factors
kind: theorem
status: proved
quantifier: "every N=pq for distinct primes at least 5, every unit D of Jacobi sign -1, every plaintext in Z/N and precision parameter lambda>=1"
assumes: []
depends_on: [additive-window-fourier-factor-extraction]
superseded_by: null
tags: [factoring, hidden-period, additive-encoding, quadratic-characters, Fourier-learning]
---

Write $R=\mathbb Z/N$, and let $r$ be the unique prime divisor at which $D$ is square, $s=N/r$. There is a factor-free classical randomized encoding $C_D(x)$ using **only scalars modulo $N$**. At precision $\lambda$ its law is within $2^{-\lambda-1}$ of a channel depending only on $x\bmod r$. Given the factors, one decodes $x\bmod r$ in randomized polynomial time with probability at least $1-2^{-\lambda}$ (exact square-root routines in expected polynomial time). This strengthens the information-theoretic decoder of [[quadratic-additive-residue-labels]] on semiprimes. Moreover, anyone can transform an encoding of $x$ to one distributed as an encoding of $vx+b$ for any public unit $v$ and any $b$.

**Sample.** Set $t=\lceil\log_2 N\rceil+2\lambda$. Draw $t$ independent uniform units $k_i$ and publish $K_i=k_i^2$, together with the checksum $c=x+\sum_i k_i$. Draw $\lambda$ independent uniform public units $\gamma_j$, shared across pads. For each $(i,j)$ draw a private unit $u$ conditional on $u^2-\gamma_j$ being a unit and put
\[
 a=k_i\frac{u^2+\gamma_j}{u^2-\gamma_j},\qquad W=(a+k_i)D^e w^2,
\]
where $e$ is a fresh fair bit and $w$ a fresh uniform base unit. Publish $(a,W)$ only. The conditioning accepts with probability at least $1/4$ for primes at least 5. All quotients and unit conditions are public-ring operations on the sampling tape; no factors are used. For fixed precision this takes $O(\log N)$ scalar tags. Arbitrarily small additional sampling error can be imposed by capping rejections. For the affine operation send $K_i\mapsto v^2K_i$, $(a,W)\mapsto(va,vW)$, $c\mapsto vc+b$, and leave the $\gamma_j$ unchanged. This is the exact change of variables $k_i\mapsto vk_i$ on the ideal sampling law.

**Read the selected prime.** At $r$, $W$ has the sign of $a+k_i$. Both $a+k_i$ and $a-k_i$ are units and
\[
 (a+k_i)(a-k_i)=\gamma_j\left(\frac{2 k_i u}{u^2-\gamma_j}\right)^2.
\]
If $(\gamma_j/r)=-1$ the two roots $\pm\sqrt{K_i}$ therefore give opposite signs at **every pad** and exactly one agrees with $W$. Such a $j$ exists with probability $1-2^{-\lambda}$. With the factorization one identifies $r$, extracts the two finite-field roots, selects the matching roots and subtracts their sum from $c\bmod r$. One need not invert a transcript of random Legendre bits or solve a discrete logarithm.

**Erase the other prime.** Conditional on all public data *except* $c$, the signs of the pads at $s$ are still independent fair bits. In fact conditioned on $K_i\bmod s$, negating its root and replacing each $u$ by $\gamma_j/u$ preserves each $a$ and preserves the uniform conditional $u$ law. Since $D$ is nonsquare at $s$, $D^e w^2$ is uniform over all local units, so $W$ gives no information on that sign. The shared bit $e$ in the two CRT components does not couple the masks: at $r$ the factor $D^e$ is square and its product with $w_r^2$ is uniform on squares for either $e$. Conditional on the public $\gamma_j$ these arguments act independently at each pad, including after disclosing the selected-prime data and $c\bmod r$.

Let $z_i$ be any representative of the sign pair at $s$. The secret pad sum there is $\sum_i\pm z_i$ with independent signs. At a nonzero additive frequency $h$ its conditional Fourier transform is $\prod_i\cos(2\pi h z_i/s)$. The public squares $K_i\bmod s$ have the law of independent uniform unit squares. For every $h\ne0$, the mean squared cosine over one of them is $(s-2)/(2(s-1))$ by the geometric sum over nonzero residues. Parseval, Cauchy–Schwarz and then Jensen give the **mean conditional** distance from uniform at most
\[
 \tfrac12\sqrt{(s-1)((s-2)/(2(s-1)))^t}\ \le\ 2^{-\lambda-1}.
\]
Replace only $c\bmod s$ by an independent uniform residue, keeping all other data, including the genuine $c\bmod r$. This gives the asserted periodic ideal channel in joint TV for every $x$. We did not assert the subset sums are uniform for each fixed tape.

Hiding and decryption have separate parameters. With $n=\lceil\log_2(2N)\rceil$, $t=3n$ pads and just **two** shared $\gamma_j$, the same proof gives leakage at most $2^{-n-1}$ and probability $3/4$ of decoding every pad. Thus the inverse-polynomial distinguishing target below can use $O(n)$ scalar tags even with negligible leakage. For unrestricted prime powers, [[unitary-divisor-additive-checksum]] uses one quadratic ring instead of the scalar mask.

**An experiment equivalent to factoring on the stated window promise.** The sender can generate labeled training data without the factorization: choose a fair bit, take $x$ uniform in $[0,H)$ or $[H,2H)$ accordingly, and give only $C_D(x)$ and public parameters to a proposed test. For $r/8\le H\le r/4$ the factor-aware decoder distinguishes with acceptance gap at least $1-2^{-\lambda}$ (guess a fair bit on the identifiable failure). Conversely any polynomial-time test with gap $\epsilon\ge1/\mathrm{poly}(\log N)$ gives a polynomial-time splitter by the Fourier argument of [[additive-window-fourier-factor-extraction]]. For precision $\lambda=\lceil\log_2 N\rceil$, replacing the channel by the periodic ideal costs at most $2^{-\lambda}$ in the window gap and $2^{-\lambda-1}$ per normalized coefficient. One may instead choose $\lambda=O(\log((1+\log N)/\epsilon))$ with a sufficient constant. The Fourier queries use the *real*, efficiently generated channel. Try all dyadic $H$ and verify the gcds, so neither the identity nor the size of $r$ has to be known by the splitter. For a randomized modulus-wise guarantee it suffices that an inverse-polynomial fraction of the Jacobi-negative selectors have an informative correct-scale test each. There is no factor-free test in this theorem; in particular two encryptions of a single chosen point do not by themselves replace the macroscopic-window hypothesis.

On balanced inputs $p<q\le2p$ no scale promise or grid search is needed for the experiment itself. Use the single public width $H=\lfloor\sqrt N/4\rfloor$. Whichever prime $r$ the selector chooses, $r/(4\sqrt2)-1\le H\le r\sqrt2/4<r/2$. The intervals are disjoint modulo $r$ and the Fourier loss $r/H$ is bounded by an absolute constant (remove small primes directly).

[Arithmetic and subset-sum checks](../checks/additive_window_observables.py); [construction notes](../log/additive-window-observables.md).
