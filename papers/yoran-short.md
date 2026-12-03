# Yoran and Short: Classical simulability and the significance of modular exponentiation in Shor's algorithm

Nadav Yoran and Anthony J. Short, [arXiv:0706.0872](https://arxiv.org/abs/0706.0872), *Physical Review A* 76 (2007) · [PDF](yoran-short.pdf).

Eq. (1) specifies the simulator: for the output of the modular-exponentiation circuit on the relevant product input, compute the conditional probability of one local measurement given outcomes at specified other sites, in the specified product bases. The reduction following Eqs. (1)–(4) uses the semiclassical Fourier transform to choose successive one-qubit measurements. Efficient access to the required conditionals would suffice to sample Shor's outcomes classically.

The hypothesis is stronger than sampling the exponentiation circuit in the computational basis. Ordinary evaluation of $a^x\bmod N$ at classically chosen $x$ does not supply the conditional probabilities for rotated bases. A sampling reduction still uses randomness; by itself it would not put full factorization in deterministic FP.

For Shor's particular input, an alternative to general conditional sampling is the single zero-outcome probability, provided to absolute error $<1/Q^2$: [[shor-one-collision-decoder]] ([derivation](../claims/shor-one-collision-decoder.md)). Several of the most significant output bits can instead be *exactly uniform* when the period is divisible by a power of two: [[shor-dyadic-band-blindness]] ([proof](../claims/shor-dyadic-band-blindness.md)). Neither calculation is a claim of Yoran and Short, or a classical evaluator for these probabilities.
