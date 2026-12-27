# CVV boundary: ordinary-power intersection with constant generic factors
**中文摘要（内审，未外审）：** 零次泛因子只为最终分解添加独立的常数幂理想；混合项可删，不能把它们的截断指数当成独立分量的指数。This reduction uses the [positive-degree intersection equality](cvv-ordinary-power-intersection-proof.md), not any mixed socle assertion. No priority claim.

Let k be a nonzero commutative ring, and split the index set I into P (positive polynomial degrees, independent generic coefficient variables) and J (degree-zero generic factors f_j=a_j, with each a_j an independent variable). As usual d_Q is the sum of polynomial degrees, C_Q is the content ideal of the product, C_∅=(1), and for nonempty S,
    L_S(s)=Σ_{∅≠W⊆S} C_W^(s+d_{S\W}),     s≥1.
Set L_∅=0. Every ideal is extended to the full coefficient ring when taking intersections.

## 1. Exact simplification of every designated term
For S=Q⊔H with Q⊆P and H⊆J, one has
    L_S(s)=L_Q(s)+Σ_{j∈H}(a_j^(s+d_Q)).
Indeed write any W⊆S as U⊔B with U⊆Q, B⊆H. Then C_W=(∏_{j∈B}a_j)C_U and d_W=d_U. If U is nonempty, its exponent s+d_Q−d_U is the same as in the term for W=U, so the mixed term is absorbed. If U is empty, B must be nonempty and the summand is the principal product ∏_{j∈B}a_j^(s+d_Q); the singleton ones generate the sum of all such terms. No flatness or domain assumption is involved.

Thus retain exactly the following terms:
- L_Q(s) for every nonempty Q⊆P;
- (a_j^s) for each j∈J.

Any S with both kinds of blocks is redundant because it contains the retained L_Q(s) for its positive part Q. Any purely constant S of size at least two contains a retained singleton constant term and is redundant. These containments justify dropping all the listed terms at once. The deeper mixed designated quotient might still be interesting; redundancy need not reflect a failure of primaryness.

## 2. The intersection equality over k
Set R_P=k[the positive coefficient variables] and write the full R as R_P[a_j:j∈J]. The positive-degree identity yields ∩_{∅≠Q⊆P} L_Q(s)R = C_P^s R, with both sides R when P is empty. This remains valid after adjoining the independent a_j: membership in an extended ideal of R_P is coefficientwise in the a-monomials. Likewise ∩_{j∈J}(a_j^s)R is the principal ideal (∏_j a_j^s), since each supported exponent must be at least s at every constant block. Thus
    C_P^s R ∩ (∏_j a_j^s)R = (∏_j a_j^s) C_P^s R.
Coefficientwise, one both requires coefficients in C_P^s and requires exponent vector ≥(s,…,s), proving the last equality even in the presence of zero divisors. But C_I=(∏_j a_j) C_P, so the final ideal is exactly C_I^s. This proves the original intersection equality for the mixed list. Empty J means product 1 and an empty constant intersection; empty P means C_P^s=(1), leaving only the independent constant powers. If the whole list is empty, C_I^s=(1) and the empty intersection is R; there are no components to discuss.

## 3. Exactly the retained terms are indispensable
The following witnesses work over any nonzero k, and satisfy every other term even in the original, unpruned intersection.

**Positive term L_Q(s), Q nonempty.** Start with the positive-degree top witness P_Q in the Q-blocks: its degrees are s+d_Q−1−m_i and it is outside L_Q(s), by its integral trace ±1. It already lies in L_T(s) for every proper nonempty T⊊Q, by the singleton-power inequality. Multiply P_Q by one variable to power M=s+d_P in each positive block outside Q, and by a_j^M in every constant block. Every positive-only term indexed by a set not contained in Q meets one such outside block and is satisfied by that block's singleton power. All purely constant terms are satisfied. Every mixed term is satisfied by one of its constant factors, since its constant exponent is s+d_{S∩P}≤M. The new monomial is still outside L_Q(s): the variables just multiplied are outside Q, and membership in the extended L_Q is coefficientwise in them.

**Constant singleton (a_j^s).** Choose the monomial consisting of the product of all positive leading coefficients raised to power s (take 1 if P is empty), multiplied by a_ell^s for every ell∈J\{j}. The positive factor lies in C_P^s and hence in every nonempty positive term and every mixed term through its positive part. All other pure constant terms contain an applicable retained singleton. No a_j occurs, and the coefficient is 1, so the monomial is outside (a_j^s).

This proves irredundancy of the retained family, including within the full list of candidate terms. When J is nonempty the full deepest term is redundant unless the list is just one constant factor; otherwise its index is mixed or contains multiple constants. With J empty this reduces to the positive case.

## 4. Primary over fields, and the separate quotient tensor formula
Over a field k, a retained positive term L_Q(s) gives an Artin local algebra on the Q blocks, whose maximal ideal of coefficient variables is nilpotent by the singleton powers and whose residue field is k. The full quotient is a finite free module over the outside polynomial ring B. It embeds into its extension to Frac(B). There any element with nonzero residue modulo the Q-block variables becomes a unit in the resulting local Artin algebra; consequently it was not a zero divisor before extension. All zero divisors of the original quotient are therefore nilpotent, proving primaryness, with radical the ideal of the Q-block variables. The same argument for k[a_j]/(a_j^s) proves that each retained singleton constant term is primary with radical (a_j). The radicals are distinct; together with the witnesses above, these terms give an irredundant primary decomposition over any field.

Separately, for a mixed S=Q⊔H the displayed identity in §1 yields, on those blocks, the isomorphism
    R(S)/L_S(s) ≅ [R(Q)/L_Q(s)] ⊗_k ⊗_{j∈H} k[a_j]/(a_j^(s+d_Q)).
If Q is empty the first factor is k. This tensor formula describes one designated quotient, not the quotient by the full product-content power or the list of indispensable factors. In particular the constant truncation inside it is s+d_Q, while the retained independent constant components are (a_j^s). Mixing the two would give different ideals when d_Q>0.
