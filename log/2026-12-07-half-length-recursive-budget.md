# Honest recursive half-length splitter: finite control and symbolic cost

The question was whether the half-length pivot can run as an honest end-to-end classical splitter, with every auxiliary factorization charged. The control is [half_length_recursive_splitter.py](../checks/half_length_recursive_splitter.py). It is a correctness and hidden-call audit at one fixed budget, not a scaling test. The finite costs below check that every auxiliary factorization is actually performed and charged, and show where this executable's fixed branch set misses on the frozen inputs. They are not a rejection of larger fixed constants or exponents.

With four shifts and eight roots the control splits 7 of 8 frozen 24-bit inputs. The two-shift, four-root configurations split 1 or 2 of 8 at 40 bits (2 at the alternate seed) and 0 of 8 at 56 and 80 bits. Every honest 80-bit attempt, and every honest 56-bit attempt with at least two shifts, ended in `miss_aux`. The budget was never close.

## What is implemented

`factor_full(n, ctx)` returns a complete factorization or `None`. Its base is trial division by the primes below $2^8$. After stripping, a cofactor below $2^{16}$ is prime: a composite cofactor would have a factor at most $2^8$ or be at least $257^2 > 2^{16}$. Deterministic Miller--Rabin with bases $2,3,5,7,11,13,17$ handles larger cofactors; the table is exact below $341{,}550{,}071{,}728{,}321$, and every tested value stayed below that. A composite cofactor that is an exact square is split by `isqrt`. Otherwise `factor_full` calls `split_once`, and splits its result into two recursive `factor_full` calls. There is no library factoring and no factor data. Trial division is the only factoring base case; `isqrt` serves only as an exact square decision and split.

`split_once(n)` takes only $n$ and tries a fixed small number of shifts $m$ and CRT sign patterns. It sets $a=m^2-n$, $c=(m+2)^2-n$, and tests the early gcds of $m,m+2,a,c$ with $n$. It factors $a$ and $c$ through `factor_full`. Roots of $n$ modulo a prime power of $a$ are $\pm m$, known without root extraction. A handful of sign patterns gives branch roots $h$, hence $b=(h^2-n)/a$. The coefficient $D=bc$ and its signed squarefree kernel $d_0$ come from the factorizations of $|b|$ and $c$. The known root of $D$ is $h(m+2)/m \bmod n$.

For each of a handful of roots $r$ of $n \bmod |d_0|$, the lattice $\{(x,y): x=ry \pmod{|d|}\}$ is reduced exactly under $x^2+ny^2$ by integer Lagrange--Gauss. The first reduced vector, and the second on a norm tie, give $e=(x^2-ny^2)/d$. In the honest mode $e$ is factored recursively, written $e=hz^2$, and the next coefficient is the signed squarefree kernel $h$. The weight updates by $w'=wx/(hz)$. In the raw control $e$ is kept unstripped and $w'=wx/e$. Descent stops after at most three steps or below $\sqrt n$, where the horizontal lattice vector wins. Endpoints are normalized as $t=w/\text{base}$; any two with the same signed kernel satisfy $t_1/t_2$ a square root of one, and any kernel-one endpoint is compared with one. All comparisons are gcd tests against $n$.

The raw control makes no recursive factoring call above the base. It builds sign flips from the base trial division of $a$, using its small prime powers and the remaining cofactor as one coprime block, and uses the unsimplified denominator $bc$ with the known orientations $\pm h$ modulo $|b|$ and $\pm(m+2)$ modulo $c$. It is the no-recursion control suggested for this check.

The cost unit is a bit-operation proxy. Trial division charges the current bit length per division. Miller--Rabin charges $2L^3$ per base. Multiplications, divisions, integer square roots, modular inverses, CRT steps, Gauss iterations, gcds, and squarefree products are charged from operand bit lengths. Every `factor_full` call is charged at entry and its whole recursive cost lands in the same counter. The fixed per-attempt budget is $10^8$; the same budget is used for every input and every variant. That constant is a control choice, not a claimed threshold.

## Frozen inputs and variants

The four sets have 12-, 20-, 28-, and 40-bit prime factors, eight pairs each, hardcoded in the script. The resulting $N$ have 24, 40, 56, and 80 bits. `fixture_ok` verifies both primality and bit length with the deterministic Miller--Rabin table. The splitter receives only $N$.

Five configurations share the budget: one shift with two roots, two shifts with four roots at two seeds, four shifts with eight roots, and the raw two-shift/four-root control. Seeds are derived from $N$, so every run is deterministic. Two successive runs were byte-identical. The five rows are controls at one fixed budget and fixed branch counts, not a sweep of constants.

## Finite control results

Honest mode, two shifts and four roots, seed zero:

| $N$ bits | splits | cost | `factor_full` calls | failures | aux-caused / no-split |
|---:|---:|---:|---:|---:|---:|
| 24 | 3/8 | 2,235,007 | 166 | 0 | 0 / 0 |
| 40 | 1/8 | 9,619,480 | 263 | 4 | 0 / 4 |
| 56 | 0/8 | 25,275,008 | 529 | 22 | 0 / 22 |
| 80 | 0/8 | 41,347,008 | 634 | 33 | 8 / 25 |

Splits by configuration:

| configuration | 24-bit | 40-bit | 56-bit | 80-bit |
|---|---:|---:|---:|---:|
| one shift, two roots | 0/8 | 0/8 | 0/8 | 0/8 |
| two shifts, four roots, seed 0 | 3/8 | 1/8 | 0/8 | 0/8 |
| two shifts, four roots, seed `0x9E37` | 4/8 | 2/8 | 0/8 | 0/8 |
| four shifts, eight roots | 7/8 | 1/8 | 0/8 | 0/8 |
| raw, two shifts, four roots | 0/8 | 0/8 | 0/8 | 0/8 |

Costs for four shifts and eight roots were 8,203,550, 36,635,431, 84,986,153, and 129,316,344 bit operations for the four sizes, with 515, 729, 1,807, and 1,996 `factor_full` calls. The largest single attempt was 28,504,941 bit operations at 56 bits and 24,685,548 at 80 bits, against the $10^8$ budget. The raw control cost 1,255,112, 3,252,657, 7,828,160, and 19,538,101 bit operations on the four sizes, with no `factor_full` calls above the base.

At 24 bits the main variant returned the factors 2267, 2069, and 3727 on its three winning inputs, and the 40-bit winner was 914117. The script checks $N\bmod g=0$ and $1<g<N$ for every reported split. These are finite costs for correctness and hidden-call accounting; no asymptotic inference is drawn from them.

## Where the fixed executable misses

At 24 bits $a,c,b,e$ all lie below $2^{16}$, so every recursive factorization is handled by the trial-division base. The main variant made 166 calls with no failures; the four-shift variant made 515 calls with no failures and split 7 of 8. Everything completed and the budget was untouched. This is the positive control for the pivot, the squarefree stripping, and the sign comparison, not for the recursion.

At 40 bits the initial $a$ and $c$ are 21 to 24 bits, just above the base. The honest mode split 1 of 8 at seed zero and 2 of 8 at the alternate seed. Four factorizations failed at 19 to 23 bits, all of them plain no-split at that level; one input still split on a branch whose auxiliary factorization succeeded. Four times the branch count did not raise the count above the alternate four-root seed at this budget.

At 56 bits the initial $a$ and $c$ are 29 to 33 bits depending on the shift. All eight main-variant attempts ended in `miss_aux`; the one-shift variant had five `miss_aux` and three `miss_none`. The 22 `factor_full` failures sit at 25 to 32 bits and every one is a plain no-split: the level's own auxiliary factorizations succeeded and the pivot found no square relation. Counted across the eight attempts, the top-level failure roles were $a$ 4, $b$ 4, $c$ 5, and $e$ 9. The larger four-shift/eight-root variant spent 84,986,153 bit operations, produced 74 failures, and still split 0 of 8. Three of those 74 were caused by a lower-level failure; 71 were plain no-split.

At 80 bits the initial $a$ and $c$ are 42 to 45 bits depending on the shift. All eight attempts ended in `miss_aux`. The honest mode had 33 failures: 25 plain no-split at 19 to 27 and 37 to 44 bits, and 8 at 40 to 44 bits caused by an auxiliary failure one level down. Counted across the eight attempts, the top-level roles were $a$ 8, $b$ 2, $c$ 10, and $e$ 3. The four-shift variant had 93 failures, 78 of them plain, and split 0 of 8. The largest attempt spent a quarter of the budget; no attempt exhausted it.

Early gcds never split the input at any size at these constants. The top-level gcd-hit counts are zero everywhere. The one or two gcd hits at 56 and 80 bits are nested inside auxiliary splits. Every reported win in every variant came from a sign comparison. The main variant recorded three top-level comparison hits at 24 bits, one at 40, and none at 56 or 80. Nested comparison hits appear at 40 bits and above, where they help factor auxiliaries, but they never produced a top-level split in these runs.

These misses are facts about one executable at one budget. A larger fixed branch set changes the number $d$ below and can change the outcome; the four-shift/eight-root row is one larger fixed point, not a limit.

## Symbolic recurrence

Let $L$ be the bit length. With a fixed shift menu, $m-\sqrt n$ is bounded above by a fixed constant and is greater than 1: the code starts at the first even integer at least $\lfloor\sqrt n\rfloor+2$. Therefore $a,c=\Theta(\sqrt n)$, and a centered root $|h'|\le a/2$ gives $|b|\le a/4+n/a=O(\sqrt n)$ (the uncentered planted branch has $b=1$). Gauss reduction of the lattice of covolume $|d|\sqrt n$ gives $|x^2-ny^2|\le x^2+ny^2\le(2/\sqrt3)|d|\sqrt n$, including either vector of a shortest-basis tie. Thus each auxiliary $a,c,|b|,|e|$ has at most $\lceil L/2\rceil+h$ bits for a fixed $h$. Per shift there are at most two requests for $a,c$, $r-1$ for branch coefficients and $6r^2$ for quotients (three chain steps and at most two tied minima). The total fan-out $d$ is at most 202 at two shifts and four roots, or 1572 at four shifts and eight roots. These are not proposed ceilings on other choices.

Let $C(L)=O(L^a)$ bound local work for some fixed $a\ge1$. The finite control uses a cubic bit-cost proxy, a bounded-range primality test and a Gauss iteration cap. For an asymptotic algorithm use polynomial-time primality testing and run Gauss reduction to termination; the remaining fixed-menu arithmetic also has polynomial bit cost. Enlarge the fixed base case to cover $L\le 2h+4$ if necessary; its cost is independent of the input length. Let $F(L)$ bound complete factorization cost on lengths up to $L$ when the split procedure succeeds throughout, and $S(L)$ one split including its auxiliary factorizations. Then
$$ S(L)\le C(L)+d\,F(\lceil L/2\rceil+h). $$
When the split attempt returns factors of bit lengths $L_1,L_2$ with $L_1+L_2\le L+1$,
$$ F(L)\le C(L)+d\,F(\lceil L/2\rceil+h)+F(L_1)+F(L_2). $$
On a successful output the actual top-level result is one split, so its cost is $S(L)$; the $F$ terms are the price of the complete auxiliary factorizations, not a factorization of the top-level input.

If every split is balanced, $L_i\le \lceil L/2\rceil+h$, and
$$ F(L)\le C(L)+(d+2)F(\lceil L/2\rceil+h), $$
so
$$ F(L)=
\begin{cases}
O(L^{\max(a,\log_2(d+2))}),& a\ne\log_2(d+2),\\
O(L^a\log L),& a=\log_2(d+2).
\end{cases} $$
Indeed, subtracting $2h+1$ from the length turns $\lceil L/2\rceil+h$ into at most half the shifted length, until the fixed base case. Sum the local work over the levels. In particular *every fixed* fan-out gives a fixed exponent under these hypotheses, even if neither the fan-out nor the base case can be run in practice.

If splits are unbalanced, the post-split terms do not halve. A crude count of at most $L$ split nodes, each requesting $d$ half-size auxiliary factorizations, gives
$$ F(L)\le L\,d\,F(\lceil L/2\rceil+h)+O(L^{a+1}). $$
This bounds the cost by $\exp(O((\log L)^2))$, not necessarily by a polynomial. One sufficient weaker condition than balance is a uniform bound $K(L/s)^\kappa$ on the number of ordinary post-split nodes of size at least $s$ in **each** complete factorization, before expanding its auxiliary calls. To see sufficiency, discard a fixed base range so auxiliary lengths are at most $3s/4$ at a node of size $s$. Integrating the node count gives $\sum_v s_v^b\le K bL^b/(b-\kappa)$ for $b>\kappa$. Choose $b\ge a$ large enough that $d(3/4)^b Kb/(b-\kappa)<1$. Induction then absorbs the cost of all auxiliary calls, and the local and base work fit in the remaining constant times $L^b$. The exponent depends on $K$ too. Neither the uniform node bound nor balance inside the auxiliaries follows merely from balancing the top semiprime.

If one wants only one split at each level and does not need complete auxiliary factorizations, the recurrence is instead
$$ S_1(L)\le C(L)+c\,S_1(\lceil L/2\rceil+h) $$
with a fixed $c$. The balanced-recurrence bound above applies with $c$ in place of $d+2$. No balance of the *returned split* is needed here, because neither part is recursively factored; only shrinkage of the required auxiliary inputs is needed. This would apply to a version needing only one usable split per auxiliary. The honest executable instead uses complete factorizations for squarefree stripping; the raw control has zero recursive calls.

The [single-child packet](2026-12-07-single-child-packet.md) implements a different recurrence of this last kind with $c=1$: one optional anchor split is shared among arbitrarily many fixed-polynomially bounded local probes. Its bit cost, including all misses, is polynomial without a balance hypothesis; its success on arbitrary composites is open.

## Assumptions for any fixed polynomial

The numerical thresholds do not enter the following criterion:

1. A fixed number of half-length auxiliary calls per trial. No upper bound on the fixed fan-out is required.
2. For complete auxiliary factorizations, balanced post-split lengths or a uniform node-count bound as above.
3. A successful fixed menu, or fresh trials with conditional success probability at least a fixed $\delta>0$ on every required input. In the latter case the expected number of trials is at most $1/\delta$, including failed attempts: use the local-work and auxiliary-call bounds per attempt in the recurrence. A tiny fixed $\delta$ can increase the exponent without making it input-dependent. A proven inverse-polynomial probability may still suffice if the expensive recursive work can be shared across trials; paying for a growing number of fresh recursive calls at every level does not establish a polynomial bound.

Under these hypotheses both one split and complete factorization have a fixed polynomial expected bit bound (deterministic for an always-successful deterministic menu). No success or split-tree bound of this kind was proved for the tested pivot. A miss at the displayed constants tests neither one.

## Barrier status

No barrier is proved here, for this executable or for the Gauss pivot family. The direct answer to the uniformity question is that the finite control is not a barrier at all: it is one budget and one fixed branch set on eight frozen inputs per size, and a miss at those constants is not a statement about arbitrary fixed budgets or about all inputs. A barrier covering every fixed budget of this splitter is not available.

A uniform barrier would have to quantify over every fixed $d$ and every fixed budget and show that no choice succeeds on a positive-density family. The finite run quantifies over one point. The four-shift/eight-root row is a second point; it is not a limit.

The nearby proved obstruction is the conic density bound. It is uniform across the specified conic box family: for each fixed $C$ and $B\le(\log X)^C$, only $X^{3/2+o(1)}$ ordered balanced pairs admit a mixed root in that box, so increasing the fixed polynomial bound cannot give positive density. It does not cover budgets larger than every fixed polynomial, and the same note states that it is not a bound for the large-coordinate Gauss pivot. It therefore does not apply to the recursive splitter implemented here.

The observed 56- and 80-bit misses identify where this fixed executable loses: a required auxiliary factorization is a plain no-split at the auxiliary size, at cost far below the budget. They do not reject the approach, and they do not prove that a larger fixed budget must also miss.

## Reproduce

`python3 checks/half_length_recursive_splitter.py`, about 0.6 s under Python 3.14.8, standard library only. The last line should read:

    All reported wins were verified by n % g == 0, 1 < g < n.

A single input can be run as `python3 checks/half_length_recursive_splitter.py N [budget]`.
