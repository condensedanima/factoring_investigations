# Sampling a prime-masked Fourier record of an arbitrary sparse graph

Let $f:[0,A)\to Y$ be a forward-evaluable function, $A\ge1$ an integer, and let $z_x$ be an efficiently computable unit phase. Prepare $A^{-1/2}\sum_x z_x|x,f(x)\rangle$, read the full work label $y$, and positive-QFT the first register at $J$. For a fresh public prime $P$ coprime to $A$, report
\[
 (P,y,D=\lfloor((PJ)\bmod A)/P\rfloor,T(P,y,J)).
\]
The efficient public tag inspects the unmasked word. Supply a polynomial bound $M$ on its alphabet; it suffices that at most $M$ distinct tags occur in any one complete $(P,y,D)$ cell. They need not be numbered or enumerable in advance. Also supply $\kappa\ge A^{-1}\sum_y |f^{-1}(y)|^2$, the mean fiber size seen by a uniform domain witness. A uniform upper bound on fiber size is sufficient. No period, inverse queries, fiber-size queries or known graph of relations are required.

[`sample_masked_graph(A, f, phase, tag, kappa, tag_bound, epsilon, rng)`](../checks/sparse_masked_graph.py) samples this **joint statistical record** to $\epsilon$ TV in expected time polynomial in $\log(2A),\kappa,M,1/\epsilon$ and the evaluation costs. Each $(P,D)$ permits at most $P$ exact first words. The prime range and the report are chosen for the tag bound and accuracy, not adversarially fixed afterwards. The circuit's QFT itself is unmodified. This extends [tested sparse-fiber simulation](../claims/sparse-fiber-tested-fourier-simulation.md) to an exponentially large *output distribution* for this mask. The 1D argument below does not use the line-fiber or nonwrapping hypotheses of [the short-log construction](../claims/programmable-short-log-quantum-sampler.md), whose local DFT and CRT decoder it uses.

## Which lags matter

Draw $w$ uniformly in $[0,A)$ and set $y=f(w)$, so the center marginal is already exact. Let $S_y=f^{-1}(y)$, $s=|S_y|$. Conditional on $y$, $w$ is uniform on $S_y$. The true density at $j$ relative to uniform is $s^{-1}|\sum_{x\in S_y}z_x e_A(jx)|^2$, bounded by $s$, where $e_b(t)=\exp(2\pi it/b)$. Write $C_{P,D,i}=\{j:\lfloor((Pj)\bmod A)/P\rfloor=D,\ T(P,y,j)=i\}$. For each signed integer $l$ with $0<|l|<A$ define
\[
 w_y(l)=\mathbb E_P\, A^{-1}\sum_{D,i}\left|\sum_{j\in C_{P,D,i}}e_A(lj)\right|\le1.       \tag{1}
\]
This is an analysis quantity. It is independent of the private representative $w$ and of the phases.

Suppose a **single common list for $y$** gives a partition of $S_y$ by connecting vertices whose ordinary signed difference, up to sign, is on the list. Pick the component $C(w)$ containing $w$ and sample the normalized phased QFT of that component. Conditional on $y$ and the list, this chooses each component with probability $|C|/s$. Consequently the joint density includes exactly the original terms $z_x\bar z_{x'}e_A((x-x')j)/s$ with endpoints in the same component. This includes terms between vertices not linked by a direct list entry. For the fresh public prime and the full masked/tagged report, conditional TV is at most
\[
 \frac1{2s}\sum_{x,x'\in S_y:\ C(x)\ne C(x')}w_y(x-x').              \tag{2}
\]
Triangle inequality after summing a mode on each *joint tag cell* proves this bound. It would not hold for components learned separately from their starting vertices. Extra or spurious list entries do no harm: every edge still has two verified endpoints of the actual fiber.

Put $H=\min(A,\lceil8\kappa/\epsilon\rceil)$, $\delta=\epsilon/(16H^2)$ and $\tau=\epsilon/(32HM)$. If $H=A$ there is no large-fiber tail; otherwise $\Pr_w(s>H)\le\kappa/H\le\epsilon/8$. On $s\le H$, there are fewer than $H^2$ distinct nonzero signed differences. It suffices to list each one with $w_y(l)>8M\tau$ except with probability $\delta$. When they are all listed, (2) is at most $(s-1)8M\tau/2\le\epsilon/8$.

## How the list is generated from the label alone

Use [`prime_parameters(A, 2, delta, tau)`](../checks/programmable_short_log.py), with degree $d$, number of probes $m$ and prime range $[Z,2Z]$. The output and preprocessing primes are uniform among the primes in that range coprime to $A$. If $A\epsilon<32HZ$, the whole domain can be scanned with forward queries in the stated polynomial bound. Retain the exact fiber unless its size exceeds $H$, in which case return the uniform-word fallback. Otherwise the last, incomplete $D$-cell for any $P$ has weight below $2Z/A\le\epsilon/(16H)$ in (1). A good fiber's quantum probability of that cell can be as large as $s\cdot2Z/A$, not merely $2Z/A$. Both the true and component-mixture densities are at most $H$ there. We never discard the ragged bin from a returned record.

On a preprocessing probe choose $P$ and a uniform $u\in[0,A)$, put $D=\lfloor u/P\rfloor$ and erase this probe if the bin is ragged. The full bin comprises $j_h=(D+P^{-1}h)\bmod A$, $0\le h<P$. Evaluate every $T(P,y,j_h)$, choose a uniform **distinct** tag $i$ from those present, and form $v_h=\mathbf1_{T(P,y,j_h)=i}$. Neither an $x\in S_y$ nor a lag is used. For purposes of analysis, fix a heavy true lag $l=x-x'$. With
\[
 \theta=l/A,\qquad \nu=-A^{-1}l\bmod P
\]
we have $e_A(lj_h)=e_A(lD)e_P((\nu+\theta)h)$. Indeed $P^{-1}\bmod A=(1+bA)/P$ for $b=-A^{-1}\bmod P$ when the representatives are taken compatibly. Consequently the absolute bin transform is $V=|P^{-1}\sum_h v_h e_P((\nu+\theta)h)|$. Give it value zero on an erased probe. Summing (1) over the complete bins and using the at-most-$M$ tag choices gives
\[
 \mathbb E V\ge(w_y(l)-2Z/A)/M>6\tau.
\]
Because $0\le V\le1$, $\Pr(V\ge2\tau)\ge4\tau$. This argument is for each specified heavy lag, even if different heavy lags succeed on different tags or primes.

Use `draw_shift(tau,rng)` to obtain an independent grid point $v\in[-1,1]$. The grid has mesh $1/\lceil64/\tau\rceil$, so even at an endpoint it lands within $\tau/(4\pi)$ of $\theta$ with probability at least $\tau/100$. The transform is $2\pi$-Lipschitz. Use `alias_frequency(A,P,D,values,v,rng,bits)` to draw a positive-sign DFT index with subprobabilities $|P^{-1}\sum_h v_h e_P((b+v)h)|^2$, giving leftover mass to erasure by Parseval. At a good shift the desired index $\nu$ has mass at least $\tau^2$. Output the residue **$-A\nu\bmod P$**, not $A\nu$ or $\nu$ itself. A residue zero is valid; no division by $l$ is involved. The shared routine uses certified lower interval masses; the chosen `bits` costs at most $\gamma/4$ total variation per call, $\gamma=\tau^4/1000$. The per-probe agreement probability with $l\bmod P$ thus exceeds $4\gamma$ (before numerical loss it is at least $4\tau\cdot(\tau/100)\cdot\tau^2=40\gamma$).

Draw $m$ independent preprocessing primes. The implementation skips repeats. Couple first to independent probes with repeats: the range has at least $100m^2/\delta$ admissible primes by the shared schedule, so the probability of any duplicate is $<\delta/100$. For the independent probes the lower-tail Chernoff bound gives at least $\gamma m$ agreements for a fixed heavy $l$ except with probability $<\delta/2$. Here $d=\lceil16/\gamma\rceil$ and $m\ge100(d+1)^2(2+\log_2(2A)+\log_2(8/\delta))$. Call `short_log_crt_list.recover(A,[(P,[residue]),...],d)` on the nonerased distinct coordinates. The interpolation lattice gives a nonzero integer polynomial of degree at most $d$, vanishing at every reported residue modulo its prime. After scaling column $k$ by $A^k$, its LLL bound at $|l|<A$ is
\[
 \sqrt{d+1}\,2^{d/4} A^{d/2}(2Z)^{m/(d+1)}<Z^{\gamma m},
\]
the parameter inequality of the [short-log decoder](../claims/programmable-short-log-quantum-sampler.md). The product of the agreeing primes divides the evaluation at $l$, forcing integer vanishing. Take absolute values of its listed nonzero integer roots below $A$ in absolute value. No target lag is needed even to decide which candidates to keep. The union bound for a good $y$ is $H^2\delta\le\epsilon/16$. This argument conditions on $y$ only. In the implementation `common_lags` has no witness or forward-evaluator argument.

## Constructing and sampling one component

Starting at $w$, breadth-first search the neighbors $x-l,x+l$ for every list lag; keep only indices in $[0,A)$ with $f(x\pm l)=y$. Use a visited set. If more than $H$ vertices are discovered, stop and use the uniform-word fallback for this shot. This event cannot occur on a good fiber. On a bad fiber we bound the entire conditional TV by one, whether or not the cap is reached. The number of new forward queries is $O(H(1+d))$ on the large-clock branch, including failed neighbor tests.

For a component of size $b$ draw uniform $j$, accepting with probability $b^{-2}|\sum_{x\in C}z_xe_A(jx)|^2$. Its exact mean acceptance is $1/b$ by orthogonality. The code evaluates the phases to a dyadic precision $2^{-t}\le\epsilon'/(256b)$, $\epsilon'=\epsilon/4$. It uses rational cosine enclosures for both sine and cosine; phase inputs carry the indicated absolute accuracy in each coordinate. After coordinate rounding, the public phase has complex error at most $3\cdot2^{-t}$, and the unit character at most $2\cdot2^{-t}$. The normalized amplitude error is at most $6\cdot2^{-t}$, hence the clipped acceptance-probability error is below $32\cdot2^{-t}$. Accepting against an integer threshold implements those rounded probabilities. Normalizing the accepted law changes TV by at most $(32b/2^t)/(1-32b/2^t)<\epsilon'$. Acceptance still takes $O(b)$ proposals on average. A singleton needs no phase evaluation.

Draw a fresh coprime prime for the output, independent of the label-specific list and the Fourier proposal. Compute the actual masked bin and public tag of the accepted integer. Combining the large-fiber tail, missed-heavy-lag probability, (2), and numerical sampling error gives TV less than $\epsilon$. Every loop and the prime range as an integer are polynomial in the stated parameters; the production exponent from CRT interpolation is large. This is a sampler for the stated public-prime experiment, not for a fixed adversarial mask or the uncompressed $J$.

## Finite controls

Run `python3 checks/sparse_masked_graph.py`; add `--shared` to exercise the common CRT and the full public driver. The exhaustive finite control takes $A=23$, several nonperiodic fibers, rational complex phases, four primes, tag-dependent cells and their ragged tails. Its size-four fiber is $\{1,4,10,13\}$: lags $3$ and $6$ connect all four vertices, yet the modes $9$ and $12$ are not in the input list. Its entire tagged Fourier contribution agrees with direct QFT enumeration. Two deliberately disconnected fibers still produce full-record TV $0.03106284$, against missing-mode bound $0.04518730$. Every signed alias identity in every complete cell in that fixture is checked by integer congruences modulo $AP$, including negative lags. These small cases test the component sampler and the signs, not the asymptotic list-decoding guarantee.

The positive-sign QFT of the four-term phase row $z_x=i^x$ must return $j=3$ with probability one at $A=4$; the component sampler checks this separately. A size-60 fiber among singleton fibers at $A=1000$ has overall mean fiber size $4.54$. Both the forward scan and the walk hit the cap at $H=37$, while a neighboring singleton remains intact.
