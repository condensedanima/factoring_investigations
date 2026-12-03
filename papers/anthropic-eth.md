# Claude (Anthropic): A 2^{o(n)} Time Algorithm for 3-SAT

Oct. 26, 2026. [First-party paper and formalization](https://github.com/anthropics/formal-math/tree/main/eth) · [PDF](anthropic-eth.pdf). The lab attributes discovery to an internal research model. We did not run the Lean development.

Theorem 1, for fixed clause width, gives a deterministic exact counting algorithm; for #3-SAT the stated dependence on the number $n$ of variables is $2^{O(n\log\log n/\sqrt{\log n})}$, with the input-size cost as in the theorem. This is a subexponential result, not a polynomial-time algorithm for SAT. A reduction from factoring that expands an $n$-bit input to $\mathrm{poly}(n)$ variables cannot substitute the original $n$ into this exponent. [Rudich and Rousseau](rudich-rousseau.md) use the counting mechanism on structured divisor-prefix instances instead; [OpenAI's related result](openai-eth.md) also admits a tensor-network formulation.
