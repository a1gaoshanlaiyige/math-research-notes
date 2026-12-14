# Kernel check: the cyclic wreath family

With the official **Lean 4.26.0** toolchain, run:

```sh
lean IngletonFamily.lean
```

The file imports only `Std`; no Mathlib, Lake project, native decision procedure or other source file is needed. The three family theorems print `[propext, Classical.choice, Quot.sound]`; `count_unique` prints `[propext, Quot.sound]`.

* `IngletonFamily.full_family` constructs the groups and four subgroups of §§1–2 of *Finite p-groups violating the Ingleton inequality*, checks their laws and all displayed sizes by bijections, and proves that the inequality holds for this quadruple exactly when $`n\le q^2`$. Here $`q\ge 2`$ is the modulus and $`n\ge 1`$ the number of copies. Modular arithmetic works even with a composite modulus.
* `power_family` proves that for each $`p\ge 2`$ and $`r\ge 3`$, some group of order $`p^{3p^r+r}`$ violates the inequality. Thus prime $`p`$ gives a family of $`p`$-groups. The specialization $`r=3`$ is `power_order_offenders`.

This check states the group laws, subgroup predicates and finite counts directly; it is not a comparison with an imported Mathlib statement. In particular it does not prove the general theorem that finite $`p`$-groups are nilpotent. It does not cover the compressed construction, nilpotency class or product criterion.

Source SHA-256: `21470f278f84ff802649ee4d2256ded169c122a05720b046e50157e82c33e29b`.
