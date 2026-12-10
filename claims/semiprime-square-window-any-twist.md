---
id: semiprime-square-window-any-twist
title: One- and two-prime seeds sample every short square coset on odd semiprimes without GRH
kind: theorem
status: proved
quantifier: "all sufficiently large products of two distinct odd primes, every unit t, every fixed J>0"
assumes: []
depends_on: [square-root-window-modular-square-sampling, prime-multiplier-splitting-bias, factored-ideal-class-smoothing]
superseded_by: null
tags: [small-modular-squares, exceptional-zero, randomized-algorithms]
---

Given $N=pq$, a unit $t$ and no factors, sample pairs $w^2=ta\bmod N$ with $1\le a\le\lfloor\sqrt N\rfloor$ odd and coprime to $N$. Expected bit cost is polynomial in $n=\lceil\log_2(3N)\rceil$, roots are exactly uniform given the returned label, and the joint law has TV error $O_J((\log n)^{-J})$ from uniform. This extends the **unconditional precision** of [[square-root-window-modular-square-sampling]] to nonsquare twists; it does not replace the inverse-polynomial precision or prescribed prime-label variant under [[arbitrary-twist-square-window-dirichlet-grh]].

Use the original multiplier primes $k\asymp n^{12}$ and genus smoothing, changing only the seed. Put $Y=N2^{n^4}$ so $[Y,2Y)$ consists of complete residue periods and has polynomial bit length. On primes of this interval expand the two local square-coset conditions and the split condition for $D=-kN$. The ordinary Dirichlet zero-free region, the prime explicit formula and Landau–Page give mean $O(e^{-c n^2})$ for each nonprincipal primitive character occurring, except possibly one real primitive character (uniform conductor bound $O(Nn^{12})$). At the possible exceptional character the mean is $-b+O(e^{-c n^2})$ for $0\le b\le1$: the exceptional real zero contributes the negative prime integral. Truncation height $\exp(\sqrt{\log Y})$ makes the zero-free and truncation errors exponentially small in $n^2$. A character involving the field character ramified at $k$ can be exceptional at at most one multiplier. Ignore that multiplier only in the analysis.

For the other fields the split-prime probability above a uniform residue in a prescribed square coset $C$ is therefore $f(C)=d_Y(1-b\chi(C)+O(e^{-c' n^2}))$ where $d_Y\asymp1/\log Y$, and $\chi$ is the exceptional sign character in the square-coset group if present (otherwise $b=0$). Draw uniform rational mask $v$. With equal chances lift $tv^2$ to **one** candidate prime, or lift $s,tv^2/s$ independently to **two** candidate primes with $s$ a fresh uniform unit. Require splitting and distinct primes. Before the negligible coincidence exclusion, the two success probabilities are $f(t)$ and $\mathbb E_C f(C)f(tC)$. Their main factors relative to $d_Y$ and $d_Y^2$ are

$$1-b\chi(t),\qquad 1+b^2\chi(t).$$

One is at least one. Thus capping a seed at $n^{10}$ trials gives $1-O(e^{-c''n^2})$ success on all but at most one field, without detecting an exceptional zero or knowing the coset of $t$. Accepted norm $M$ satisfies $M=tv^2\bmod N$, with $v$ uniform on its allowed roots after fixing the displayed primes. The class is in the genus of $t$.

Under [[factored-ideal-class-smoothing]] the label weights in this genus are those of [[prime-multiplier-splitting-bias]]. Its unrestricted $L^1$ bound applies because each of the four short-window cosets has $\asymp\sqrt N$ odd unit labels by the same Burgess expansion as for the square coset (the Fourier signs change). The single exceptional field contributes $O(H\log H/|S|)$ before normalization with $H=\lfloor\sqrt N\rfloor$, $S$ the multiplier primes. The masked minimum gives the asserted root distribution and polynomial acceptance. No assertion that the small window contains many **primes in a specified coset** follows from the large-interval prime estimate. [Detailed seed bound, genuinely factored partner variant, and scope](../log/2026-12-07-smooth-label-construction.md#an-unconditional-seed-for-a-prescribed-nonsquare-twist); [arithmetic fixtures](../checks/smooth_label_construction_dec07.py).
