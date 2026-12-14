# Kernel check: an odd-order Ingleton offender

With the official **Lean 4.26.0** toolchain, run this in the directory containing the accompanying source:

```sh
lean IngletonWreath.lean
```

The file imports only `Std`. It requires no Lake project, external data, native decision procedure, or Mathlib. A successful run prints `[propext, Quot.sound]` for both `IngletonWreath.odd_order_counterexample` and `IngletonWreath.count_unique`.

The conclusion is the negation of the universal group Ingleton inequality for finite odd-order groups. The witness is the explicit group of order $`3^{84}`$ in §§1–2 of *Finite p-groups violating the Ingleton inequality*. The file checks the group laws, the four subgroup predicates, their intersection sizes and $`3^{61}>3^{60}`$. It spells out the group and subgroup axioms directly. A count of $`n`$ means a bijection to `Fin n`, with uniqueness proved in the file.

This is a standalone formulation, not a check against a separately imported Mathlib statement. It does not certify the general family, the compressed example, the nilpotency-class calculation, or the abelian-subgroup exclusion.

Source SHA-256: `1ccd1b4bc796cdd04527c5e5b03cb327115342a309d249ffd802315851490f4f`.
