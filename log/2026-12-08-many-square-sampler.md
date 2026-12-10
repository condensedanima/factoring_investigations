# Exact sampling on integer spheres of variable dimension

Given $m\ge0$ and $k\ge4$, we can sample uniformly from **all signed, ordered** integer solutions of $x_1^2+\cdots+x_k^2=m$ in expected bit time polynomial in $k$ and $\log(2+m)$, without factoring. The construction rounds the *energy of an integer coordinate* into an integer bucket. It never draws a real number or needs a real-arithmetic oracle.

There is a stronger version. In $\sum a_i x_i^2=m$, allow arbitrary positive integral $a_i$ and prescribed coordinate classes $x_i\equiv r_i\pmod{q_i}$, with $q_i\ge1$. Four coefficient-one directions must remain unrestricted. The sampler below then has polynomial expected cost in the input length and $k$, or reports that the shell is empty. In contrast, an efficient uniform sampler for specified coordinate classes with only **one** unrestricted direction would factor every odd two-prime RSA modulus. A single *quadratic* congruence on one coordinate can also do this with the four other directions unrestricted.

[Implementation and deterministic mass controls](../checks/many_square_sampler.py): `sample_many(m, k, rng=None)` and `sample_diagonal(m, coefficients, classes=None, rng=None)`, where each class is `(residue, modulus)`. The four-square dependency is the [all-index shell construction](../claims/uniform-integral-four-square-shell.md), not just the [squarefree construction](2026-12-08-composite-hecke-construction.md). In particular, for $0\le n\le M$, `raw_four(n, M, rng)` gives **each individual** signed ordered four-point of norm $n$ probability $1/(24LM)$, $L=\operatorname{bitlen}(M)$. It can instead fail. Even the all-zero point gets this mass. The normalized `sample_four` handles $k=4$ directly, including powers of four.

## The ordinary sphere

Write $s=k-4\ge1$ and split a representation into a prefix $t\in\mathbb Z^s$ and four final coordinates. Return the origin at $m=0$. For $0<m<16s$, use the exact integer recurrence for the target sum: start with $D_0(b)=[b=0]$ and set $D_i(b)=\sum_{z^2\le b}D_{i-1}(b-z^2)$ through $i=k$, $0\le b\le m$. Unrank one integer uniform on $[0,D_k(m))$ by the same block sizes. This takes $O(km^{3/2})$ integer operations in this range; the integers have $O(k\log(2+m))$ bits.

For $m\ge16s$ put $K=\min(m,8s^2)$ and use the finite prefix set
\[
 C=\left\{t:\sum_i\left\lfloor Kt_i^2/m\right\rfloor\le K\right\}.
\]
Every feasible prefix belongs to $C$. If $K=m$ its true energy is at most $m$; otherwise it is less than $m(1+1/(8s))$. At a single coordinate the cumulative number in buckets through $j\ge0$ is
\[
 1+2\left\lfloor\sqrt{\left\lfloor((j+1)m-1)/K\right\rfloor}\right\rfloor.
\]
Difference successive counts (start at zero) to get $w_j$. With $F_0(b)=1$ for every $0\le b\le K$, compute $F_i(b)=\sum_{j\le b} w_jF_{i-1}(b-j)$. Then $|C|=F_s(K)$. Unrank a uniform integer in $[0,|C|)$: bucket $j$ gets $w_jF_{i-1}(b-j)$ slots, one block of $F_{i-1}(b-j)$ per signed coordinate in its one or two integer intervals. This gives an exactly uniform member of $C$ in polynomial bit time. The table costs $O(sK^2)$ integer operations, once; its entries have $O(s\log(2+m))$ bits.

Draw $t$ this way, put $n=m-\sum t_i^2$, and restart if $n<0$. Otherwise make **one** `raw_four(n, m, rng)` trial. On success return its output after $t$; on failure restart from a fresh prefix. Every full representation receives the same raw mass $1/(24L m|C|)$. Repeating only the four-square step on a fixed prefix would be wrong.

Here is a lower bound also valid when the ball is too small for a volume estimate. Map every $t\in C$ to $u$ with $m-\|u\|^2\ge m/(8s)$. Leave $t$ alone if it already qualifies. Otherwise choose a largest $t_j^2$ and halve $|t_j|$, rounding toward zero. The old energy exceeds $7m/8$, so this drops it by at least $7m/(16s)$ (even a factor-of-two drop suffices). The overshoot was at most $m/(8s)$. This map has at most $1+3s$ preimages at any output. If the residual is even, move $u_1$ one integer toward zero, taking $0$ to $1$. The residual becomes odd and is at least $m/(8s)-1\ge m/(16s)$. This second map has at most three preimages. Thus at least a $1/[3(1+3s)]$ fraction of $C$ has **odd** residual at least $m/(16s)$. Jacobi gives $r_4(n)=8\sigma(n)\ge8n$ for odd $n$. The expected number of trials is $O(s^2 L)$; there is no hypothesis on the odd part or the factorization of $m$.

For $m\ge256k^3$ one can also require $m/k\le n\le5m/k$ and keep a constant fraction of $C$, improving the expected trial bound to $O(kL)$. Put $R=\sqrt m$. Tile $\mathbb R^s$ by cells of the prescribed parity class $\sum t_i\equiv m-1\pmod 2$: round coordinates $2,\ldots,s$ to nearest integers, then round coordinate 1 to the nearest integer of the required parity. Each cell has volume 2 and radius at most $\sqrt{s+3}/2\le R/(32k)$. Centers of cells meeting the annulus $R(1-2/k)\le\|x\|\le R(1-1/k)$ therefore have the required residual bounds and parity. The annulus has volume at least
\[
 \frac{s}{k}(1-2/k)^{s-1}\operatorname{vol} B_R
 \ \ge\ \frac{e^{-10/3}}5\operatorname{vol} B_R:
\]
use $s/k\ge1/5$ and $\log(1-x)\ge-x/(1-x)$. On the other hand, ordinary unit cubes centered on $C$ fit into a ball of radius $R\sqrt{1+1/(8s)}+\sqrt s/2$, whose volume is at most $e^{3/32}\operatorname{vol} B_R$. The good centers thus occupy a fraction at least $e^{-10/3-3/32}/10$ of $C$. Volume appears only in the proof, not in the algorithm.

## Four free directions in a diagonal form

Reserve four unrestricted unit coordinates. For each of the $s$ other coordinates take a closest class representative $r_i$ to zero (take the positive representative on a tie) and write $x_i=r_i+q_i t_i$. Subtract the minimum energy to get $B=m-\sum_i a_i r_i^2$. If $B<0$ there is no solution. If $B=0$, independently choose between tied minima where necessary and return the zero suffix. For $B>0$ there is always a solution by the four-square theorem. The case $s=0$ is the normalized four-square sampler.

The nonnegative excess energy on the ray $t_i=\eta d$, $\eta\in\{-1,1\}$, $d\ge0$, is
\[
 f_{i,\eta}(d)=a_i[(r_i+\eta q_i d)^2-r_i^2]
       = b_{i,\eta}d+c_i\binom d2,\qquad
 b_{i,\eta}=a_i(q_i^2+2\eta q_i r_i)\ge0,\quad c_i=2a_i q_i^2.
\]
The two descriptions of $d=0$ mean just one integer $t_i=0$. Write $n(t)=B-\sum f_i$. For $0<B<16s$ the preceding exact-sum DP works with excess energies and the four unit squares. It counts coordinates from intervals, so a large binary coefficient or modulus does not enlarge its table. If the prefix itself contains a free unit coordinate, the simpler untagged algorithm above works at all other $B$ as well: halving $d$ cuts a ray's excess energy by at least half by discrete convexity; use the free unit coordinate for the parity change. In the remaining case a common denominator proportional to $B$ may be too expensive. For example, take $m=4^v$ and one prefix coefficient $m-1$. The feasible prefixes are $0,\pm1$; their four-square counts are respectively $24,8,8$. Common-scale rejection takes order $m\log m$ trials.

### A mixture whose normalization is computable

Use the following tags. The unrestricted tag has budget $M=B$ and coefficient $g=B$. For each signed ray $(i,\eta)$ make a level-1 tag with $g=b_{i,\eta}$ and a level-2 tag with $g=c_i$. A level-$j$ tag requires $\eta t_i\ge j$ and has $M=B-f_{i,\eta}(j)$. Omit tags with $g=0$ or $M\le0$. Give each surviving tag weight $w=M/2^{v_2(g)}$, a positive dyadic rational. There are at most $1+4s$ tags.

For a tag $T$, subtract the compulsory energy $f_{i,\eta}(j)$ on its constrained coordinate. Call the resulting nonnegative coordinate energies $E_h$; all other coordinates use their original excesses. For the unrestricted tag subtract nothing. Use the same integer bucket rule with $K_T=\min(M,8s^2)$ and budget $M$: $C_T$ consists of tag-admissible prefixes with $\sum_h\lfloor K_T E_h/M\rfloor\le K_T$. Every feasible prefix meeting the tag belongs. The sublevel query $E_h\le v$ amounts to $|r_h+q_h t_h|\le\lfloor\sqrt{r_h^2+\lfloor(v+\text{compulsory energy})/a_h\rfloor}\rfloor$, intersected with the ray restriction when tagged. Subtract successive integer intervals and apply the same DP, now with coordinate-dependent bucket counts. This computes every $|C_T|$ exactly.

Put $Z=\sum_T w_T|C_T|$. Choose $T$ with probability $w_T|C_T|/Z$, unrank a uniform element of $C_T$, and reject if infeasible. On a feasible $t$ its raw probability is $W(t)/Z$, where $W(t)$ is the sum of the weights of all tags whose coordinate restriction it meets. Clearing the common power-of-two denominator makes the mixture and every following Bernoulli an integer draw.

For $n>0$ write $h(n)=n/2^{v_2(n)}$ and put $h(0)=1$. Then $W(t)\ge h(n(t))$. Indeed, for $n>0$ take the least two-adic valuation of $B$ and the active nonzero Newton coefficients: $b$ is active when $d\ge1$, $c$ when $d\ge2$. The corresponding power divides $n$ by the displayed ray formula, and its tag has $M\ge n$. For $n=0$ the unrestricted weight is the odd part of $B$, hence at least 1.

To get constant per-point mass with the existing `raw_four` interface, divide $n>0$ by 4 while $8\mid n$, keeping the number $u$ of divisions. Each division gives a bijection of four-square shells by halving the four coordinates: modulo 4 a multiple of 8 with any odd coordinate would have four odd coordinates, which contribute 4 modulo 8. The resulting $n_*$ is at most $4h(n)$. For $n=0$ use $n_*=u=0$. Set $A=\max(1,n_*)$, $L=\operatorname{bitlen} B$, $L_A=\operatorname{bitlen} A$. Make a Bernoulli of probability $A L_A/(4LW(t))\le1$. On success, call `raw_four(n_*, A, rng)` and multiply its coordinates by $2^u$ if it succeeds. The raw probability of **each** full point is exactly
\[
 \frac{W(t)}Z\;\frac{A L_A}{4L W(t)}\;\frac1{24 L_A A}
 =\frac1{96 L Z}.
\]

### Polynomial cost of the mixture

Fix one tag with budget $M$ and coefficient $g$. Map any proposal in $C_T$ to a prefix with residual $n\ge M/(8s)$, still satisfying the coordinate restriction. Leave it alone if it already qualifies. Otherwise $\sum E_h>7M/8$; choose a largest $E_h$. On its ray let $j$ be the compulsory minimum magnitude ($0$ except at the tagged coordinate), and replace $d$ by $j+\lfloor(d-j)/2\rfloor$. The excess above $f(j)$ falls by at least half: the discrete successive differences $b+c d$ are nonnegative and nondecreasing. The energy decrease is at least $7M/(16s)$, and the outer table overshot by at most $M/(8s)$. At most $1+3s$ proposals have a given image under this operation, including the option of doing nothing.

For a signed level-2 tag, the three residuals at $d,d-1,d-2$ cannot all be divisible by $2^{v_2(c)+1}$: their second difference is $-c$. Choose one with valuation at most $v_2(c)$. Moving toward zero never decreases the residual. For a level-1 tag with $d=1$, the first difference is $b\ne0$. For $d\ge2$, if $v_2(c)>v_2(b)$ then $b+(d-1)c$ has valuation $v_2(b)$; otherwise use the second-difference argument. Thus in each case at most two further steps on the specified ray give a residual $n'$ with $v_2(n')\le v_2(g)$. This map has at most three preimages because its coordinate and ray are fixed. The final prefix need not satisfy the tag; it only has to be feasible.

For the unrestricted tag keep the prefix if $v_2(n)\le v_2(B)$. Otherwise some active coefficient on a nonzero coordinate has valuation at most $v_2(B)$, since $B-n=\sum f_i$ is not divisible by $2^{v_2(B)+1}$. Use its one- or two-step operation. There are at most $1+4s$ preimages in this second map for the unrestricted tag (coordinate, ray, and one or two steps, or no change).

In every case the final residual satisfies $w_T\le8s\,h(n')$. Summing over the preimages just bounded and the at most $4s$ signed tags gives
\[
 Z\le 8s(1+3s)(1+16s)\sum_{t:\,n(t)\ge0}h(n(t)).
\]
Jacobi gives $r_4(n)\ge8h(n)$ for $n>0$; $r_4(0)=h(0)=1$. The number of trials is therefore $O(s^3 L)$ in expectation. Each of the $O(s)$ tables has $O(sK_T)$ entries and uses $O(sK_T^2)$ integer operations. Each prefix coordinate in a table has $O(1+\sqrt{m+1})$ possibilities, and every included $g$ is at most $B$ (for level 2, $f(2)=2b+c$). Counts, cleared mixture weights and ranks have $O(k\log(2+m)+\log(2+k))$ bits. The interval arithmetic also uses the input bit lengths of the coefficients and moduli. An exact uniform draw below an integer $H$ costs $O(1+\log H)$ fair bits in expectation by binary rejection. These bounds plus the unconditional expected-polynomial four-square call give the claimed Las Vegas bit complexity, including randomness.

## Congruences that recover a factor

Let $N=pq$ with distinct odd primes, $D=N^2$, $m=4D^2+1$. Ask for a uniform five-square representation subject to the four **specified linear** coordinate conditions $x_2,\ldots,x_5\equiv0\pmod N$. If $x=x_1$, this forces $x^2\equiv1\pmod D$; the number of suffixes is $r_4((m-x^2)/D)$. There are four root classes modulo $D$, with independent signs at $p^2$ and $q^2$. The two mixed classes give a proper factor by $\gcd(N,x-1)$.

Each class has an even representative $|x|\le D$, where $n=(m-x^2)/D\ge3D$ is odd. It contributes at least $24D$ suffixes. There are at most five eligible $x$ per class in $[-2D,2D]$; none has zero residual, and $n\le4D+1$. For all these candidates Jacobi gives $r_4(n)\le8\sigma(n)\le8n(1+\log n)$ by the harmonic sum. The two mixed classes consequently have probability at least $1/[20(1+\log(4D+1))]$. Repeated uniform calls and gcds factor $N$ in expected polynomial time if the conditioned calls do. Equivalently this is a hardness reduction for the unrestricted diagonal sampler with only one guaranteed unit coefficient, on $\langle1,N^2,N^2,N^2,N^2\rangle$.

One unspecified square root is already enough: on the ordinary five-square shell at $m=4N^2+1$, impose the single condition $x_1^2\equiv1\pmod N$. The four root classes now have at most five candidates each; every class has an even representative $|x_1|\le N$ with odd residual at least $3N^2$. The same bounds with maximum $4N^2+1$ again yield an inverse-logarithmic mixed-root probability. This differs from a **given residue class** of $x_1$, which the four-free-direction algorithm handles even when it is rare under ordinary sphere sampling. Neither reduction shows factoring from an unconditioned sphere. No classification for two or three free directions is needed for these results.
