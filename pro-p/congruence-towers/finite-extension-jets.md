# Jets after finite extension: simultaneous classification

*Research manuscript, 12 December 2026.*

> **导读**　固定所有整数幂商与各处形式数据以后，仍可指定有限多个数域和局部域扩张上的整个形式塔。不必假定给出的扩张是 Galois，也不必避开分歧。除了向各嵌入相容和 Galois 子群给出的上界，没有额外的同层下降条件。这比单纯列出每处的增长斜率更强。

## 1. Statement

Fix the data of [Q, §1](rational-jets.md) passing its whole test: the marked integral power-quotient diagrams of a finitely generated torsion-free class-two group H, and its marked jets over $`\mathbf Q,\mathbf Q_p`$ for every p, $`\mathbf R,\mathbf C`$. As there $`A=B(H)`$ is the integral commuting-pair quotient of second homology, $`U=A/A_{\rm tors}`$. For any field L considered here the coefficient subspaces $`V_L(m,h)\subseteq U_L`$ specify the kernel $`\sum_{h=0}^m t^h V_L(m,h)[[t]]`$ of the marked exterior quotient over $`L[t]/t^m`$.

Adjoin any finite family of number fields and any finite family of finite extensions of $`\mathbf Q_p`$, allowing different primes, and specify $`V_L(m,h)`$ at every m,h for each. No normality or tameness is required. In the following tests include the original fields as well.

**Theorem.** The new data are simultaneously realizable by a single H if and only if the following hold.

1. Every number-field profile satisfies the rational profile axioms [Q, §1, test 2](rational-jets.md) over that field, with no slope-attainment requirement. Only $`\mathbf Q`$ itself is required to have $`V_{\mathbf Q}(1,0)=0`$. Every complete-field profile satisfies [B, §1, test 1](joint-formal-jets.md), including algebraic bases over $`\mathbf Q`$ and attained slopes.
2. For every embedding $`\sigma:L\to L'`$ between listed number fields, from a listed number field to any listed completion or local extension (including the archimedean fields), or over $`\mathbf Q_p`$ between listed extensions at the same p, require

```math
                        \sigma(V_L(m,h))L'\subseteq V_{L'}(m,h)                \tag{1}
```

for all m,h. The notation on the left means linear span. This includes every field automorphism, and no choice of a preferred inclusion of local extensions is needed.
3. For each added finite extension L of $`\mathbf Q_p`$, choose an embedding of the canonical Galois field K of [F](frobenius-profiles.md) into $`\overline L`$, with $`D_L`$ the image of $`\operatorname{Gal}(\overline L/L)`$ on K. Require

```math
                          V_L(m,h)\subseteq W_{D_L}(m,h)                       \tag{2}
```

at every cut, with the descent convention of [B, §1](joint-formal-jets.md).

As before all the possible abelianization torsion choices are unchanged. In particular, the lower inclusion from $`\mathbf Q_p`$ and upper inclusion (2) need not coincide. Condition (2) concerns the same canonical field as for the initial mixed data, not a new field computed from the added extensions.

**Necessity.** Inclusion (1) follows by extending scalars in the generating wedges. The proof of [Q, §2](rational-jets.md) applies verbatim to a number field: at each rational point over this field take the expansion in all centered coordinates, with strictly positive orders. It proves finite range and translation, without requiring that the coefficient space at $`(1,0)`$ vanish. For a finite local extension the proof of [J, §§1–3](formal-jets.md) applies verbatim, since its rational points on a nonempty smooth geometrically integral chart with a point are Zariski dense by the local inverse function theorem. The resulting allowed coefficient vectors are algebraic over $`\mathbf Q`$; any defining field of an active component embeds into L and its image is fixed by $`D_L`$ in a common Galois field. This gives (2) and descends to the minimal K by [F, §5](frobenius-profiles.md).

We prove sufficiency by adding two kinds of blocks to [B](joint-formal-jets.md), one for number fields and one for proper local extensions. We replace the rational block of [Q](rational-jets.md) by the former, including the case of $`\mathbf Q`$ in that family.

## 2. Preparation and separation

Use the notation of [B, §2](joint-formal-jets.md). In particular $`\mathcal U=U\oplus U_T\oplus W`$ is a free presentation, the mixed relation lattices are $`N_{p,m}`$, and the desired formal relation lattices are

```math
  \mathcal T_{L,m}
          =\left(\sum_{h=0}^m t^h V_L(m,h)[[t]]\right)
                     \oplus U_{T,L}[[t]]\oplus t^m W_L^{\rm aux}[[t]] .         \tag{3}
```

We will use the homogeneous constraint and output problem of [B, §3](joint-formal-jets.md). All systems have independent variables; permanent integral terms for $`J_0`$ are retained. As always take an even common degree D sufficiently large at the end, raising lower constraints by **all** complementary monomial multipliers. Removing the content of the complete input is justified by the diagonal inclusion for every profile. The containments below concern the unraised constraints after this reduction.

Take the finite set S of [B](joint-formal-jets.md) large enough to include all primes carrying added local extensions and discriminants of the integral primitive elements of the listed number fields used in §4. Require also two distinct primes in S splitting completely in all the listed number fields; these exist by Chebotarev on the compositum of their normal closures. In particular the original exceptional systems of [B](joint-formal-jets.md) are supplied at every prime later put in S, with the **prescribed** ground profile there. All number-field vectors used below can be multiplied by rational integers to have integral coordinates. No enlargement of S will be made in response to p-specific coefficient fields.

For each proper local extension L at p choose a number field $`L^0\subseteq L`$ as follows. Include the algebraic coordinates of the finite list of local vectors from [B, (3)](joint-formal-jets.md) for $`V_L`$, and the image of $`K^{D_L}`$. Include also a root $`\eta`$ generating L over $`\mathbf Q_p`$, algebraic of degree $`[L:\mathbf Q_p]`$ over $`\mathbf Q`$ with minimal polynomial irreducible over $`\mathbf Q_p`$. To obtain it, take a primitive element of the local extension, approximate its separable monic polynomial by a monic rational one of the same degree, and lift a nearby simple root in L. Primitivity is open, by nonvanishing of the determinant of the successive powers in a fixed local basis. This forces both degrees to be the given local degree. Consequently the completion of $`L^0`$ at the chosen place is L and there is **no** embedding $`L^0\to\mathbf Q_p`$.

Choose an odd prime $`\ell`$ not in S larger than the degrees of all added local extensions. Choose the auxiliary odd prime l of [B, §2](joint-formal-jets.md) larger than $`\ell`$ and all number-field degrees used here and in [B](joint-formal-jets.md), including every $`L^0`$. Take the two auxiliary cyclic fields $`E_1,E_2`$ there, inert at S and with disjoint ramification. For checking formal upper bounds we choose the following field factor $`L'`$ over L:

* at a number field use $`L'=LE_1`$, of degree l over L (the two degrees are coprime);
* at an added local extension use the compositum with the unramified degree-l extension at p. This is unramified of degree l over L;
* at the original complete fields use [B, §2](joint-formal-jets.md).

Therefore in every nontrivial extension $`L'/L`$ a root of a rational polynomial of degree less than l already belongs to L. Ground witnesses are always required over L itself.

### 2.1. Higher-degree norm equations

In all systems replace the two-variable norm suppressor at a prime $`r\in S`$ by

```math
                          {\rm N}(X_1,\ldots,X_\ell)=r A_0^\ell .              \tag{4}
```

Here N is the determinant norm of a monic integer polynomial of degree $`\ell`$ irreducible modulo r. For each r take two choices with coprime discriminants, by imposing the second reduction irreducible at r and squarefree at every prime dividing the first discriminant, then using the Chinese remainder theorem. Use separate copies for every combination of choices. Include r as an output multiplier and require at least $`\ell`$ powers of $`A_0`$ as a factor.

At r the norm algebra remains an unramified field extension of degree $`\ell`$ over the chosen auxiliary factor and over the added composita: each residue degree there is coprime to $`\ell`$. Its valuation is divisible by $`\ell`$, whereas a nonzero right side has valuation congruent to the ramification index of the base extension modulo $`\ell`$, nonzero. Thus the mixed precision condition forces $`rA_0^\ell\equiv0`$ at that precision. At a formal test over these fields the norm has t-order $`\ell`$ times the minimum input order, and the leading terms rule out $`\ell\nu_t(A_0)<m`$ by the same valuation argument. At other rational primes one of the two norm algebras is étale. Units are norms: the residual finite-field norm on one factor is onto, and the derivative at an invertible element is the norm times a nonzero trace functional after division by that element, giving Hensel lifting. At the real place take the scalar $`\ell`$-th root since $`\ell`$ is odd.

Each old nonpermanent block, and each new proper local block below, suppresses at least one of the two primes splitting completely in every listed number field. Hence over each $`LE_1`$ the same leading-term argument, using the embedding into its completion at this split prime (an unramified degree-l extension of the rational local field), suppresses every such block modulo $`t^m`$. It also suppresses every such exact block over $`E_1`$.

### 2.2. The old p-specific systems over larger coefficient fields

Keep the old systems of [B](joint-formal-jets.md), with (4) in place of the previous norm equation. Keep real suppression [B, (8)](joint-formal-jets.md). In [B, (13)](joint-formal-jets.md) use our single prime $`\ell`$ in the power equation instead of the original powers 2 and 3, with correspondingly larger output degree. At the original mixed p-test the same proof works: for a variable $`B_i`$ of smaller p-valuation than $`A_0`$, the right side of $`C_i^\ell=A_0^\ell+p B_i^\ell`$ has minimal valuation $`1+\ell\nu_p(B_i)`$, incompatible with an $`\ell`$-th power unless it vanishes at the required precision. At $`A_0=1`$ the witnesses lift from 1 by Hensel, since $`\ell\ne p`$.

For a formal test over an added extension L at p, all common and real blocks, and the blocks at other primes, are suppressed by (4). For the original p-blocks repeat [B, §6.1](joint-formal-jets.md). The leading equation $`\bar c^\ell=1+p\bar b^\ell`$ in $`L'`$ implies $`\nu_{L'}(\bar b)\ge0`$: the ramification index is less than $`\ell`$ and is not changed by the unramified extension. The chosen polynomial $`f_i`$, linear of nonzero slope modulo p, has exactly the original integral root there. Indeed its divided difference at any two integral arguments is a unit. Thus these blocks use the intended original coefficients, and the proof of [B, §6.2](joint-formal-jets.md) bounds their contributions by the extension of $`\mathcal T_{\mathbf Q_p,m}`$, hence by (3) using (1). At q outside S the common-root argument of [B, §5](joint-formal-jets.md) is unchanged. This verifies the additional upper bounds and retains all the ground witnesses for old blocks.

## 3. New local blocks

We now supply the jets for each proper local extension L at $`p\in S`$. Let $`\xi`$ be an integral primitive element of $`L^0`$, h its monic integer polynomial of degree f. By [B, §§1–2](joint-formal-jets.md) there is a finite list of algebraic vectors v as in §2, with costs given by integer ticket lists including a unit ticket:

```math
           \mu(m)=\min_{\alpha\cdot n\ge m,\ n\ge0}\beta\cdot n,\qquad
            V_L(m,j)=\langle v:\mu(m)\le j\rangle_L\quad(j<m).
```

Here $`\alpha,\beta`$ depend on the label; each size is positive, each cost nonnegative. By (2) write each v with $`\mu(m)<m`$ as a linear combination over $`L^0`$ of common label vectors with cost $`\le\mu(m)`$ fixed by $`D_L`$. These are precisely the vectors supplied by the all-subgroup construction [B, §2](joint-formal-jets.md). As there, only finitely many different expressions are needed. After multiplying v by a nonzero integer, write $`v=P(\xi)`$ with P an integer vector polynomial.

We must ensure the correct p-adic embedding when a label is used at p. In $`L^0`$ choose $`\omega`$ integral at the distinguished prime and of strictly negative valuation at **every other** prime above p. This is weak approximation, or choose an integer of $`L^0`$ in all the other prime ideals and congruent to 1 at the distinguished one, then invert. Express $`\omega=R(\xi)/d_0`$ with R an integer polynomial and $`d_0\ne0`$ an integer. For $`e\ge\max(1,\deg R)`$ impose

```math
 \begin{gathered}
       A_0^f h(T/A_0)=0,\qquad z^\alpha=0,\\
           d_0^\ell Z^\ell
                  = A_0^{e\ell}\big(d_0^\ell+pR(T/A_0)^\ell\big).
 \end{gathered}                                                                \tag{5}
```

Use a separate copy per label. Suppress at the real place and at all primes of $`S\setminus\{p\}`$ with the multipliers of §2.1. Use the output

```math
                    c\, A_0^{D-|\beta|}P(T/A_0)z^\beta,\qquad
            D-|\beta|-\deg P\ge\max(\ell,e\ell,f,2).                            \tag{6}
```

The integer multiplier c includes the suppressing primes; we describe the other required divisibilities below.

At a listed formal field M over $`\mathbf Q_p`$, including the ground field, consider a solution in $`M'[[t]]`$ at precision m. Write $`u=\nu_t(A_0)`$. Unless $`\max(e\ell,f)u<m`$ the output is zero modulo $`t^m`$. Otherwise $`T/A_0`$ is t-integral and agrees to precision $`m-fu`$ with a constant root of h by separability. This root lies in M by the degree bound and defines an embedding $`\sigma:L^0\to M`$. Dividing the second line of (5) by $`d_0^\ell A_0^{e\ell}`$ gives at order zero

```math
                          z_0^\ell=1+p\,\sigma(\omega)^\ell
                                     \quad\text{in }M'.
```

Indeed $`Z/A_0^e`$ is t-integral. By our choice of $`\ell`$, the p-adic valuation comparison of §2.2 forces $`\sigma(\omega)`$ integral. Thus $`\sigma`$ uses the distinguished place, and extends to a $`\mathbf Q_p`$-embedding $`L\to M`$ by completion. In (6) we may replace $`P(T/A_0)`$ by $`\sigma(v)`$ at the desired precision after multiplication by the power of $`A_0`$. The monomial costs at least $`\mu(m)`$, so (1) gives the upper bound (3). To realize the witnesses at L itself take $`A_0=1,\ T=\xi,\ z_i=t^{n_i}`$ for a minimizer and solve the last equation in (5) by Hensel lifting at 1. The remaining suppressors have ground solutions by §2.1 and [B, (8)](joint-formal-jets.md). The multiplier c is a t-unit.

On the mixed p-test we want all these blocks to vanish. Require

```math
                      \nu_q(c)\ge 2\nu_q(\operatorname{disc} h)
                                      \quad\text{at every rational prime }q.
```

For $`q=p`$, write $`\kappa=\nu_p(\operatorname{disc}h)`$ and now $`u=\nu_p(A_0)`$. If $`m-fu\le2\kappa`$ the multiplier and the power of $`A_0`$ kill the output. Otherwise the first equation of (5) and Hensel's lemma would give a root of h in the chosen unramified auxiliary factor, thus in $`\mathbf Q_p`$, impossible by §2. Here and below the precision form of Hensel used in [A, §5.2](global-power-diagrams.md) follows by bounding the derivative valuation by $`\kappa`$ from the resultant identity at a point where the polynomial has larger valuation.

At each $`q\notin S`$ the same computation gives zero or a **common** embedding $`\tau:L^0\to\mathbf Q_q`$ for which (6) is unchanged at the required precision when $`P(T/A_0)`$ is replaced by $`\tau(v)`$: Hensel loses at most $`\nu_q(\operatorname{disc}h)`$ beyond the loss $`f\nu_q(A_0)`$. Require also that c clears denominators outside S in the finitely many common-label expressions chosen above. Those vectors after $`\tau`$ are allowed at q with costs at most $`\mu(m)`$, so [A, (1)](global-power-diagrams.md) applies. At the formal q-test use the same argument with t, all discriminants units. Other fields and exact first-field inputs have already been treated by suppression. This completes the local blocks.

## 4. Number-field blocks

For each listed number field F, including $`\mathbf Q`$, choose vectors v giving bases of every subspace in the finite range of $`V_F`$. They can be scaled by nonzero integers at will. For a fixed v let $`r=r_v`$ be its first cost. If $`r(1)=0`$, then $`r(m)=0`$ everywhere by the multiple axiom. Give this label weight zero with no compulsory ticket. Such a label cannot occur for $`F=\mathbf Q`$.

Otherwise use [Q, §3](rational-jets.md) over F: build finitely many lists with one compulsory ticket $`(s,r(s))`$ of strictly positive cost, possibly one additional ticket, and an automatic unit ticket. Their minimum on the positive levels, with m also available, is exactly r. In choosing the translation step b require attainment at b for the image of v under **every** embedding of F in each listed complete field. This is possible: in addition to finitely many chosen completions and exceptions, these costs are among finitely many functions given by the finite Galois profile over the normal compositum of K and F. In particular the original good-place masks and all the conjugates of v form a finite list after passage to that field. Inclusion (1) and attainment imply, just as in [Q, §3](rational-jets.md), that when the compulsory condition is dropped, every list still costs at least the cost of every image of v in every such complete field.

For an integral primitive element $`\xi`$ of F with monic polynomial h of degree f, write $`v=P(\xi)`$ with an integer vector polynomial after scaling. For each list impose

```math
                         A_0^f h(T/A_0)=0,\qquad z^\alpha=0,
```

using sizes and costs $`\alpha,\beta`$ as before. In the zero-weight case one may take $`\alpha=(1),\beta=(0)`$. Use the output (6) with $`D-|\beta|-\deg P`$ large as specified below. Do **not** impose any place suppressor.

Where a ticket is compulsory, use the following gate on its variable $`z_1`$. Fix one of the primes r in S splitting completely in all the listed number fields, and consider

```math
                                X^4+rY^4=r W^4 .
```

This is a smooth plane quartic. By Faltings' theorem as in [Q, §4](rational-jets.md), choose a squarefree integer polynomial $`P_0`$ vanishing on the affine X-coordinates of **all** points of the curve over **all** the finitely many composita $`M E_1`$, for listed number fields M. Use the product of the distinct primitive minimal polynomials; $`P_0`$ has a simple root at zero. Put $`g=\deg P_0`$ and impose

```math
           X^4+rY^4=r A_0^4,\qquad A_0^{g-1}z_1=A_0^g P_0(X/A_0).             \tag{7}
```

Require $`D-|\beta|-\deg P\ge\max(f,g,4)`$, omitting g if there is no gate. All these choices are made after $`E_1`$ has been fixed.

For the formal test at a listed number field M use $`M'=ME_1`$. When $`\max(f,g,4)\nu_t(A_0)\ge m`$ the output vanishes. Otherwise $`T/A_0`$ agrees to precision $`m-f\nu_t(A_0)`$ with the constant root of an embedding $`F\to M`$ by separability and the degree bound. In (7) both $`X/A_0`$ and $`Y/A_0`$ are t-integral: the form $`x^4+r y^4`$ has no nontrivial zero over $`M'`$, by taking the unramified completion above the split r. Thus the leading point at $`t=0`$ gives a root of $`P_0`$, forcing $`\nu_t(z_1)>0`$. The compulsory cost bound and (1) now place the output in (3). At F itself take the identity embedding, $`A_0=1,\ T=\xi`$ and the required monomials. Every element of $`tF[[t]]`$ lifts to (7) with $`A_0=1`$, by taking the simple branches at $`(X,Y)=(0,1)`$, exactly as in [Q](rational-jets.md). In the zero-weight case just take the free constant coefficient with the dummy variable zero. This provides all ground witnesses.

The old exact condition over $`E_1`$ also holds: if $`A_0\ne0`$ and $`F\ne\mathbf Q`$ the polynomial h cannot have a root in $`E_1`$ by degree. For $`\mathbf Q`$ the gate is present and gives $`z_1=0`$ on exact solutions, killing the output. The power of $`A_0`$ handles $`A_0=0`$.

At all formal complete fields use the same simple-root selection in t and ignore the gate (7). The unrestricted costs suffice by the first paragraph on compulsory lists and (1). The same applies on the mixed side outside S: h has unit discriminant and any selected root in the auxiliary factor belongs to the ground $`\mathbf Q_q`$, so use [F, (4)](frobenius-profiles.md) on the integral vector and the corresponding ground mask. The multiplier c of (6) need be supported only in S.

At each mixed p-test in S require $`\nu_p(c)\ge2\nu_p(\operatorname{disc}h)`$. As in §3 this gives zero or permits replacement by a single embedding $`\sigma:F\to\mathbf Q_p`$ at full precision after multiplication. For the latter case the unrestricted list slope bounds the slope of $`\sigma(v)`$ from above. If that list slope is $`\delta'<1`$, further increase the p-exponent in c so that for every one of the finitely many embeddings at p

```math
                       c p^{\lceil\delta' m\rceil}\sigma(v)\in N_{p,m}
                                          \qquad(m\ge0).
```

This is possible by [B, (2)](joint-formal-jets.md) and [A, (5)](global-power-diagrams.md). Slope one is automatic. This finishes the required containments at every place, without imposing any local density condition on the new gates.

## 5. Assembly and an independence example

Use [B, §7](joint-formal-jets.md) on these homogeneous systems. At each added field the formal upper bound uses only the chosen factor $`L'`$ in §2 over L, which suffices because $`L'[[t]]`$ is faithfully flat over $`L[[t]]`$. The lower witnesses are over L itself, as required by the diagonal ground outputs of the marker construction. The scalar extension of every zero-output generator still works. The exact first-field condition and all the original integral and formal estimates have been preserved. Thus a single H gives all the prescribed data with the same Smith cost. This proves the theorem.

**Example.** Fix $`A=\mathbf Z`$ with all the original mixed and complete-place quotients zero. Use $`V_{\mathbf Q}(m,h)=0`$ for $`h<m`$, so $`J_{\mathbf Q,m}=\mathbf Q[t]/t^m`$. For an arbitrary finite set of pairwise nonisomorphic quadratic number fields, choose **independently** on each either the zero tower or the full tower $`F[t]/t^m`$. Each choice is allowed by (1), since the fields admit no embeddings into one another. The complete-place conditions and the minimal Galois field of the original data do not see any of these choices. This is simultaneous for every prescribed finite list, not a claim of unrestricted interpolation on infinitely many fields.
