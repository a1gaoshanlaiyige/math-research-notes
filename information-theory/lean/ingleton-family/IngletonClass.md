# Kernel check: exact nilpotency class of the same offenders

Put `IngletonClass.lean` beside `IngletonFamily.lean` and run with the official **Lean 4.26.0** toolchain, from that directory:

```sh
lean -o IngletonFamily.olean IngletonFamily.lean
LEAN_PATH=. lean IngletonClass.lean
```

The second file imports only the first, which imports only `Std`. There is no Mathlib, Lake, native decision procedure, or prebuilt proof dependency. In the second file's namespace `IngletonFamily.ClassProof`, the axiom reports are `[propext, Classical.choice, Quot.sound]` for `exact_class`, `classified_offenders` and `odd_nilpotent_offender`, and `[propext, Quot.sound]` for `ExactClass.minimum`.

For prime $`p`$ and $`n=p^r`$, the cyclic wreath product in §§1–2 of *Finite p-groups violating the Ingleton inequality* has **class exactly $`2n`$**. For $`r\ge3`$, the formal statement `classified_offenders` checks the class and the Ingleton violation **on the same group**. For $`p=r=3`$, `odd_nilpotent_offender` includes odd group order $`3^{84}`$, class $`54`$, and odd order of each of the six pair intersections.

The proof uses the upper central series, starting at the identity. Iterated cyclic differences kill the first two coordinates and then the central one. The opposite bound starts with a marked matrix, brackets it $`n-1`$ times with the shift, hits the other matrix axis, then brackets $`n-1`$ more times with the shift. A nonzero marked entry survives. No general theorem about $`p`$-groups is assumed.

For historical background on wreath-product classes, see [D. Shield (1977)](https://doi.org/10.1017/S000497270002548X). The class calculation itself is not claimed as new. This source uses explicit group axioms rather than a separately imported Mathlib statement; it does not cover the compressed construction in §5.

SHA-256:

* `IngletonFamily.lean`: `21470f278f84ff802649ee4d2256ded169c122a05720b046e50157e82c33e29b`
* `IngletonClass.lean`: `1ab5cc36b496bc92a003f482a1547a9a31608e80fe28f2a8594bc5ae03c85579`
