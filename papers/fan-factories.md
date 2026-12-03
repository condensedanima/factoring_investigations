# Dvijotham et al.: Fan Factories: Multiple Number Fields in Factorization Factories and Batch NFS

Google DeepMind, Nov. 5, 2026 · [primary working paper](https://storage.googleapis.com/deepmind-media/papers/Fan_Factories_Multiple_Number_Fields_in_Factorization_Factories_and_Batch_NFS.pdf) · [PDF](fan-factories.pdf). Human authors include Nadia Heninger and Emmanuel Thomé; the paper describes its AI-assisted discovery process.

Theorem 3.3 and §2.1: under heuristics H1–H3, give each target a family of number fields sharing a precomputed rational side. At a precomputation budget comparable to one GNFS factorization ($c_{\rm pre}\approx1.923$), the optimized per-target constant is about 1.7929 on the $L_N[1/3,c]$ scale. Theorem 3.4 treats batches without precomputation. These are heuristic RAM costs. Lean checks of identities and parameter witnesses do not discharge the assumptions on relation supply.

For a single arbitrary binary input the precomputation is not free, and even the marginal estimate is not polynomial. This is a third Google classical result with a different quantifier from the two [Cogentic](cogentic-randomized.md) manuscripts. Its main value for the project is the idea of reusing one side of a relation system across targets, not its amortized constant.
