# Independent Significance Verdicts (Wave 1 & Wave 2)

Both assessments were run with `result-significance` treating the promoted claims as proved (not a correctness audit or priority search).

## Wave 1 (`Wave1Merit`, 16 claims across 6 tracks)
- **Progress toward polynomial-time factoring:** **NO** across all 6 tracks (reductions, reformulations, obstructions, or matching $L_N[1/2, O(1)]$).
- **Standalone significance by track:**
  - **Track 1A** (`polylog-degree-congruence-and-conic-factoring` + `rankin-incomplete-crt-degree-lower-bound`): **MAJOR** (unconditional exponential degree drop $O(n^{0.2844}) \to O_\varepsilon((\log\log N)^{1+\varepsilon})$ with matching Rankin exponent-1 barrier); `constant-gap-conic-and-root-zeta-ratios`: **MINOR**.
  - **Track 1B** (`paired-shear-short-log-blind-boundary`, `piecewise-quadratic-chirp-fourier-sampler`, `regev-small-prime-graph-cast-lower-bound`): **MINOR** (bordering on **MODERATE** for the coherent piecewise-quadratic chirp sampler).
  - **Track 2** (`arbitrary-diagonal-cubic-to-known-primes`): **MODERATE**; `mumford-theta-commutator-factoring`: **MINOR**.
  - **Track 3** (`fixed-hecke-path-nullstellensatz-factoring`, `compact-shimura-curve-odd-walk-factoring`): **MODERATE** (bordering on **MAJOR** as a fixed $N$-independent $O(\log N)$-step treewidth-1 Nullstellensatz encoding, judged closest in form to a live algorithmic target); `cerednik-drinfeld-mixed-order-and-cm-resultants`: **MINOR–MODERATE**.
  - **Track 4** (`cm-faltings-height-prony-factoring`, `level-one-eta-horocycle-trace-factoring`, `real-order-arakelov-volume-factoring`): **MINOR**.
  - **Track 5** (`sparse-big-witt-coordinate-factoring`, `lemniscatic-cartier-coefficient-factoring`): **MINOR** (bordering on **MODERATE** for sparse big-Witt hardness).

## Wave 2 (`Wave2Merit`, 6 new claims across 3 surviving pillars)
- **Progress toward classical polynomial-time factoring:** **NO** across all 3 pillars.
- **Standalone significance by pillar:**
  - **Pillar 1 (Minimum-degree congruence & conic-splitting factoring):** **MAJOR** — `polylog-degree-congruence-and-conic-factoring` + `rankin-incomplete-crt-degree-lower-bound` + `sublinear-degree-conic-decision-factoring` ($O(n/\log n)$ all-$N$, $O(n/(\log n)^2)$ odd-exponent) + `density-one-single-conic-polyloglog-factoring` (single fixed rational conic at $O_\varepsilon((\log\log N)^{1+\varepsilon})$ on natural density $1$). (`cubic-quartic-root-decision-characterizations`: **MINOR**.)
  - **Pillar 2 (Shimura/Hecke $O(\log N)$-step Nullstellensatz + $13$-adic jet compression):** **MODERATE** (Wave 1 stronger; `auxiliary-prime-jet-hecke-norm-compression` is **MODERATE-to-MINOR** and cannot lift mod $13^m \to \bmod N$ due to $\Theta(k \cdot 3^k)$ height).
  - **Pillar 3 (Factor-free diagonal cubics & moving pure-cubic norm solver):** **MODERATE** (Wave 1 `arbitrary-diagonal-cubic-to-known-primes` stronger; Wave 2 `moving-pure-cubic-norm-algorithm` applies IRS + two-line norm descent to sparse structured families, while `seven-prime-ternary-slice-rank-zero-obstruction` is a clean course-correcting counterexample).
- **Overall recommendation:** Pause and present the portfolio candidly. None of the claims breaks classical factoring time ($L_N[1/3]$ / $N^{1/5}$ deterministic); Pillar 1 (and secondarily Pillar 2 Wave 1 and Pillar 3 Wave 1) are the genuine non-sparse, non-obstruction standalone theorems, with none yet cold-audited (`status: proved`).
