# An explicit witness that the deepest ordinary-power term cannot be omitted
**中文摘要：** 明确给出一个单项式，属于所有真子集项，却不属于最深项；不需要假设全交等式。若允许零次因子，最深项反而可删。This is a standalone proof of the witness from the prior §7 argument, not a theorem-priority claim or a proof of the full equality.

Let I be any finite nonempty list of generic univariate polynomials f_i of positive degrees m_i over a nonzero commutative ring k, with independent coefficient variables x_{i,r}. For W⊆I write d_W=Σ_{i∈W}m_i, C_W=c(∏_{i∈W} f_i), and let d=d_I. For s≥1 write
    L_S(s)=Σ_{∅≠W⊆S} C_W^(s+d_{S\W})
as an ideal in all coefficient variables, and put Q=L_I(s). The proposed full equality is C_I^s=∩_{∅≠S⊆I}L_S(s). It is not assumed in the argument below. The claim proved directly is that the intersection of the proper nonempty S terms strictly contains C_I^s (and strictly contains its intersection with Q).

## A single monomial witness
Let D_i=s+d−1−m_i and p_i=Σ_{j<i}m_j for an ordering of I. Write c_d=∏_i x_{i,m_i}, the leading coefficient of the full product. Take
    P=c_d^(s−1) ∏_i x_{i,m_i}^{d−m_i−p_i} x_{i,0}^{p_i}.
It has multidegree D and is a genuine monomial; all exponents are nonnegative.

For any proper nonempty S, choose i∈S. Its corresponding singleton summand in L_S(s) is C_i^(s+d_S−m_i), where C_i is the ideal of all variables in the i-th block. Positivity of degrees gives d−d_S≥1, so D_i≥s+d_S−m_i. Consequently every degree-D polynomial, including P, belongs to L_S(s). For a one-factor list there is no proper nonempty S, so this condition is vacuous.

## Why P is not in Q (no decomposition or lower-degree socle needed)
Over ℤ take d independent labelled roots. Sum over their partitions into blocks E_i of sizes m_i, substituting each f_i by its monic polynomial on E_i and dividing by the oriented cross-block root differences. For a degree-D polynomial U, multiplying this sum by the full Vandermonde turns it into an integral alternating polynomial: the remaining factors in each summand are the within-block Vandermondes. Each root difference divides it (work over ℤ before any characteristic change); dividing by the Vandermonde gives an integral symmetric polynomial, the trace Tr(U). Thus Tr can be extended to any k by base change, without needing a denominator in k.

Trace kills Q in degree D. Fix W and a generator product from the ordinary power C_W^(s+d−d_W), times any multiple reaching degree D. In the root trace, fix the union of roots assigned to W and all outside assignments. Pull the selected product coefficients out of the internal sum because they only depend on the union. The cross factors involving outside blocks also depend only on the same union, after grouping W together; moving blocks changes just a sign determined by the block sizes. In the remaining internal alternating numerator the degree in a root from block i∈W is at most
    D_i − (s+d−d_W) + (m_i−1) = d_W−2.
That is below the internal Vandermonde's individual degree d_W−1, so the numerator is identically zero. If any residual coefficient degree is negative there is no multiple in the target degree. This applies to every generator and every homogeneous multiple, hence to all Q_D.

On monic substitution c_d^(s−1) becomes 1. The remaining power of each constant coefficient in P contributes a fixed global sign times ∏_{r∈E_i} ζ_r^{p_i}. Multiplying the within-block Vandermonde shifts its determinant exponents from 0,…,m_i−1 to p_i,…,p_i+m_i−1. Those ranges partition 0,…,d−1, so the sum over root allocations is exactly, up to sign, the Laplace expansion of the full Vandermonde. Thus Tr(P)=±1. The value stays a unit over every nonzero k, including small characteristics. As Tr annihilates Q_D, P∉Q. Since Q includes the W=I summand C_I^s, also P∉C_I^s.

For every nonempty S one has C_I⊆C_S by taking coefficients after multiplying by the complementary subproduct. Therefore C_I^s⊆C_S^s⊆L_S(s), proving the required inclusion into every intersection. We have found P in every proper term and outside both Q and C_I^s, regardless of whether the proposed *full* equality is established. **If** the candidate full equality is used, this proves its deepest term is indispensable. It does not certify the equality itself or that any term is primary.

## Concrete instance and exact boundary
For degrees (1,1,2), s=2 and variables x,y,z in that order, the above witness is x₁⁴ y₀ y₁³ z₀² z₂ at multidegree (4,4,3), with trace ±1. It gives the deepest-term conclusion without the separate 100-degree socle experiment.

Positivity is exactly what forces the degree inequality for each proper S. In fact if one allows a degree-zero block, and more than one block is present, remove a zero-degree block to obtain a nonempty proper S with d_S=d. Every summand of L_S(s) then occurs at the same exponent in Q, so L_S(s)⊆Q and the deepest term is redundant in the intersection. This is a degree-zero boundary case, not a counterexample under the stated hypotheses.