# Goldreich–Vadhan: Comparing Entropies in Statistical Zero-Knowledge

[Authors' page and conference version](https://people.seas.harvard.edu/~salil/research/entdiff-abs.html); [local PDF of that version](goldreich-vadhan-entropy-difference.pdf). Theorem numbering below is for the IEEE Complexity 1999 version.

**Definition 1.2** takes two circuits with independent uniform random inputs and promises that one output Shannon entropy exceeds the other by **strictly more than one bit**. **Theorem 1.4** puts this promise problem in public-coin honest-verifier SZK; Corollary 1.10 gives the general-verifier consequence. Theorem 1.3 is the reverse (hardness) direction, not the membership result used here. Strictness causes no rounding issue in [[quadratic-additive-factor-threshold-szk]]: its good seeds produce gaps greater than one bit. No conclusion about unpromised entropy comparisons, or about the existence of a BPP entropy estimator, follows.
