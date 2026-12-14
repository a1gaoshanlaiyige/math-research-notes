# Kernel check: a product criterion for the group Ingleton inequality

With the official **Lean 4.26.0** toolchain, run:

```sh
lean IngletonProducts.lean
```

This file imports only `Std`. It does not require Lake, Mathlib, external data, or the separate counterexample file. A successful run prints `[propext, Classical.choice, Quot.sound]` for both `IngletonProducts.six_pair_criterion` and `IngletonProducts.abelian_exclusion`.

These are the two conclusions of §6 of *Finite p-groups violating the Ingleton inequality*. Among the three intersections with the other subgroups inside $`H_1`$, or inside $`H_2`$, it suffices for the product of any two to be a subgroup. In particular the inequality holds if either $`H_1`$ or $`H_2`$ is abelian.

The source spells out the group laws, subgroup predicates, set products, and finite counts by bijections to `Fin n`. It constructs the two counting injections explicitly, using classical choice only to pick a factorization for each product. It is not a formalization of the paper's counterexamples or a check against an imported Mathlib statement.

Source SHA-256: `2e479b20135b516a8ecdccf190936f63ef34bad694676f3fa7e3d3d0307d82cb`.
