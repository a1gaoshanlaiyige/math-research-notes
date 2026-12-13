# Short cycles in a changing quotient
## Ordered witnesses for the punctured identity

*Research manuscript, 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

> **导读**　把缺一角的排列阵上界推进到有序见证和带权删减。每个新见证只须照顾已经出现的子句，所以签名随时会变。记录一次裁剪中消失的部分和一次分裂中较小的一边，即可把每个时刻用到的方向放进一份低重复的永久清单。另一列空间则从剩余坐标逐层向回延拓。两套记录分别负责二次乘积与交叉误差，最后只在各自所需的时间区间上核对。

## 1. Result and dependence on the unordered proof

Use the notation of [Compression at the missing corner](compression-at-the-missing-corner.md), denoted by [M]. Namely Q consists of the permutations of order three with the star erased:

```math
                       \begin{pmatrix}x&a&s\\ b&y&u\\ w&v&*\end{pmatrix}.
```

Delete the word with $`x=y=1`$ to obtain P. The last bit of
$`R=(P\times\{0\})\cup(Q\times\{1\})`$
is a switch. On n Boolean variables a list counted by $`L(P\mid Q,n)`$ has a witness for each clause giving a word of P on every earlier clause and the omitted word on that clause. Write $`L(R,n)`$ for the corresponding maximum with the rejected word unrestricted outside R.

**Theorem 1.** In the notation of [Brakensiek et al., §5.2](https://arxiv.org/pdf/2610.38664v1#page=20), for the **erased one** predicates $`P_1,Q_1,R_1`$,

```math
         L(P\mid Q,n)\le n^{70/53+o(1)},\qquad
         L(R,n)\le n^{123/53+o(1)}.                                    \tag{1}
```

For R with arbitrary nonnegative weights a reweighted sublist of size at most $`\epsilon^{-2}n^{123/53+o(1)}`$ preserves every assignment's total weight of violations within relative error $`\epsilon\in(0,1)`$.

For the switch, at most $`O(n^2)`$ stages fail Q itself by the degree-two tests of [M, §1] and triangularity, and the others group by the switch variable as there. The weighted assertion follows from [Brakensiek and Guruswami, Theorem 1.3](https://arxiv.org/pdf/2411.03451#page=7) applied to the binary code of violations: after merging identical clauses the block length is at most $`n^9`$, and the chain length is bounded by the second estimate in (1). This does not claim such a sparsifier for P alone from its relative bound.

The unordered proof [M] works in a single quotient of the functions on all the tests. Here a statement at index i need hold only on tests with index at least i, the **suffix** at i. We work hard to keep the other error space, the signatures and the side counts common to every index. Our proof also uses the following notes:

* [C] [Intersecting cycles in Boolean BCK](intersecting-cycles-in-boolean-bck.md), for installing signs;
* [L] [The lifetimes of Boolean BCK flows](the-lifetimes-of-boolean-bck-flows.md), especially §§3–5 for the residual directions;
* [S] [Six fifths for Boolean BCK](six-fifths-for-boolean-bck.md), for suffix matchings;
* [V] [Two visible entries of a punctured permutation](two-visible-entries-of-a-punctured-permutation.md), for extending restrictions.

Positions have separate labels as in [M]. For any two nonaligned positions, their product on clause i equals $`\pm e_i`$ plus affine terms on the suffix, by [M, (3)]. Here $`e_i`$ is the ith unit vector of evaluations. If representatives for the indicator on the required suffixes come from a common space, the number of indicators does not exceed its dimension, by triangular evaluation. Thus discarding $`O(n)`$ clauses ensures nonaligned pairs are unique as in [M]. This and the ordered witness property are inherited by every ordered sublist.

## 2. Extending raw columns

We will use the following elementary form of [V, §5]. A list of t clauses on m used labels has a nested family of sublists, starting with the whole list and decreasing by arbitrary deletions. Suppose every **test** occurs on the largest remaining index, and that it and all earlier tests in original order belong to its current sublist. This is automatic if the largest index is tested and removed, with arbitrary intervening deletions. At each test let every currently used label have degree at least $`D_0\ge1`$. Use the spaces of real homogeneous assignments to those labels giving zero row and column sums after completion on every current clause.

Allow either all eight entries or, with the same choice on the whole list, the six positions complementary to a perfect matching containing the star. In the latter case use only the labels on those six positions. Then the centered columns on the tests admit representatives in a single space of dimension at most

```math
                            m^{o(1)}t/D_0^2,                          \tag{2}
```

agreeing for every label at every test at which it is still used. A column is centered by subtracting $`1/3`$.

Indeed on each test sublist the large-pair argument of [M, §2] gives squared evaluation norms $`\le m^{o(1)}/D_0^2`$ in the current degree metric. It only needs the degree lower bound and uniqueness, and uses a pair of mutually nonaligned large entries, not necessarily including a specified one. Use $`P=\lceil\sqrt{\log(2m)}\rceil+2`$ with the original m throughout. Order the tests in original order; the used label sets increase and the homogeneous spaces restrict from larger to smaller. The kernel dimension at a restriction is bounded by the sum of original degrees of the lost labels times $`m^{o(1)}/D_0^2`$, summing squared evaluation norms on an orthonormal basis of the kernel. Include a final restriction to the empty set. These costs total (2). Enlarge the spaces in increasing order, starting at the empty set, by adjoining arbitrary lifts of a basis complementary to the current image in the previously enlarged space. This makes the restrictions onto without changing their kernel dimensions. Hence the last enlarged space has dimension bounded by (2). Extend the centered witnesses to that space, giving (2) for the rank of the resulting column matrix.

In particular either type of initial list has length $`O_\xi(m^{4/3+\xi})`$ for each $`\xi>0`$. If $`D=t/m\ge4`$, repair by discarding occurrences of any label with positive current degree below $`D/4`$, then test and remove the largest index and repeat. At least $`3t/4`$ tests remain. Using the representatives of (2) with $`D_0=D/4`$, a nonaligned product and the affine terms of [M, (3)] give a common space of dimension $`(1+m^{o(1)}t/D^2)^2`$ up to an absolute factor for the indicators on their required suffixes. This proves the claim by triangularity. The missing positions in the six-entry case are affine in the six retained ones.

## 3. The local count in time order

For a cycle in the row-column graph its trace omits the star. The double-clause bound [M, (4)] is still

```math
      O\big(N^{5/3}\log(2N)\big)                                     \tag{3}
```

when the traces of two different cycles are on N given labels. As in [M] take each pair of cycles separately. The geometric exhaustion there is unchanged. The perfect-matching case follows from §2. For clarity we give the suffix adjustments to the two counting arguments for the other cases.

On an intact line and at one position of it take the degree of a column at index i as in [S, §2]: use all earlier and current triples whose column in this position agrees on the suffix, and take the matching number of the pairs of raw labels at the other two positions. At degree at least J there is a common space of dimension $`O(N\log(2N)/J)`$ supplying the column on its requested suffixes. For occurrences of degree below $`2J`$ there are at most $`4J`$ ways per raw label to specify the line by two labels, obtaining the third column affinely on the suffix. These statements follow respectively by pivot matchings and by taking the cover from a maximal matching at the last such occurrence for each raw label. The first statement uses a maximum matching for each new pivot. Earlier representations remain valid on later suffixes.

If two full lines cross in a corner and all corners are retained, charge occurrences with either matching size above $`N^{1/3}`$ by the small common spaces and (3) of [M]. The others use at most $`O(N^{5/3})`$ pairs of line specifications, since the raw label at the crossing is shared. Each pair specifies the product at the two adjacent corners on the required suffix; add one affine space of dimension $`O(N)`$. This proves (3) here.

Otherwise use the two parallel lines in [M, §2], with the left intact, the right retaining the third color and at least one more. In a dyadic class $`[J,2J)`$ of the matching degree for left color 0, let w be the length. We have $`w\ll N^2\log(2N)/J`$ as before by suffix representatives and the target product. Group by the $`O(NJ)`$ left specifications. Name each earlier-later pair within a group by the raw right color-2 label of the earlier clause. At the later witness this bit is one, and two such earlier clauses for a fixed end cannot share the name, by testing at the later of the two earlier clauses. For each name the right color-1 columns of the ends are triangular: at a subsequent end's witness the earlier pair's root has right color 2, so that pair's common left color is not 2. Hence its end cannot have right color 1, since this would make it another target. The right color-1 column is represented affinely by the retained bits. Thus $`w^2\ll NJ(w+N^2)`$ as in [M], proving (3).

## 4. Keeping old signs

Assume a sequence violating the first estimate in (1), after the nonaligned deletions. With the notation of [M, (6)] take $`D=t/m\to\infty,\ \log_D m\to g\in[3,53/17)`$, passing to a subsequence and, as there, maximizing $`t/m^p`$ for a fixed p between $`70/53`$ and a violating exponent. The lower bound on g follows from §2. Thus the **original** degrees $`d_z`$ satisfy $`d_z\ge D`$ and give a fixed measure of total mass $`M=8t`$. Take

```math
 s_0=mD^{-1+\nu},\qquad R_0=mD^{-1+2\nu}
```

for small fixed $`\nu>0`$. By (3) and [M, §3], double clauses on U number at most $`m^{-a}|U|_d`$ whenever $`|U|_d\le R_0`$, for sufficiently small $`0<a<\nu/100`$. Write $`\kappa=a^2/10^9`$.

Run [L, §3] with these parameters and the threshold and sign conventions of [M, §3]. In particular a valid sign must complete to a sign at the star. In addition delete all occurrences of any label whose **current** positive degree falls below $`D/4`$, restoring this rule and the sign maintenance before testing each largest remaining clause. This extra repair costs at most $`t/4`$ deletions overall; the sign procedure permits arbitrary deletions, with the fixed original norm even on labels no longer in use. All other deletions except tests cost $`o(t)`$. At least half the clauses are tested.

Use $`\tau`$ for the order of processing, that is, the reverse of the original test order. Let $`E_\tau`$ be the flow space on **all m** labels for the current sublist; unlike §2 there is no restriction of its coordinate set. Let $`K_\tau`$ be the permanent span of the active part signs observed up through this test as in [L]. Then there is a single space H with

```math
       E_\tau=K_\tau+(E_\tau\cap H),\qquad
       \dim H\le m^{a/6+4\kappa+o(1)} M/s_0 .                         \tag{4}
```

Here are the inputs to [L, §§4–5] for this use. A fully repaired test admits no ordinary sign installation. Enlargement of a set by almost contained parts costs at most a factor two by active multiplicity. The local rejection estimate [L, (10)–(12)] uses only the integrated cost bound, the small-union double estimate and the cuts on the retained cycle cliques, all valid as in [M, §3]. It bounds the dimension of the image of $`E_\tau(V)`$ modulo $`K_\tau`$ by $`2m^{a/6}|V|_d/s_0`$ for every support set V. The changing supports in [L, (13)] have summed volume $`O((1+\log M)M m^{4\kappa})`$ by [L, (7)]. Both flags are increasing. Thus the simultaneous basis and interval bisection of [L, §5] give (4), using the bound before the final little-oh in [L, (15)]. In particular we did not assume a common orthogonal complement to the changing signs.

We need the following extra bookkeeping. Every $`K_\tau`$ can be spanned by the portion already born of a permanent family of signed records $`\sigma_\beta`$ such that

```math
    |\operatorname{supp}\sigma_\beta|_d\le s_0,\qquad
    \sum_\beta|\operatorname{supp}\sigma_\beta|_d
              \ll(1+\log M) M m^{4\kappa}.                           \tag{5}
```

Each sign is exact on every test sublist from its birth onwards in processing order. In fact, within each mark keep part identities through restrictions and splits, discarding empty parts; there are never mergers. At the first recording of a mark store its active parts. To pass to the next recording, for each old part record the portion cut away from its support, with the old sign there. This is a valid sign on the new list. Indeed the descendants together are a restriction of the old sign, exact on this list and valid at the star (at most one descendant is active per clause). The difference is exact and has retained magnitudes at most one. If the old star had value zero there is nothing to check. If not, the old trace is a simple path between the two star vertices. No nonzero valid trace can be a proper subset of this path, so the difference is zero or the old sign there. This check matters: a six-cycle avoiding the star **can** lose a proper path and still have a valid trace. Store also the signs of all descendants except a largest by volume. The remaining sign is obtained by subtraction. The volume of removed portions is paid once per mark, and that of stored smaller descendants at most $`1+\log_2 M`$ times per label per mark. This is the estimate in (5).

Take the recordings in the permanent span at fully repaired states, exactly as in [L, §3]. Differences and the retained descendants lie in that span as they are stored, and span it cumulatively. A mark that disappears between two recordings may simply be ignored if it was not recorded in the first place. The signs stored in this form, not all the repeated observations of a large unchanged part, are what we will use in the signatures.

## 5. The common error space

Number indices i again in original order, keeping only the tested ones for evaluations. On a test the actual centered witness lies in the corresponding $`E_\tau`$; choose a decomposition (4) and express the part in $`K_\tau`$ in the signed records already born. This gives coefficient columns $`c_\beta`$, with zero entries on tests before birth in processing order. Denote by $`h_z`$ the column of the component in H at label z. Their span has dimension at most the bound in (4). Let $`p_z`$ be the centered raw representatives from (2), of total rank $`\le m^{o(1)}t/D^2`$.

At clause i let

```math
       \widetilde z^{\,i}
           =\sum_{\beta\ \mathrm{born\ by\ this\ test}}
                                      \sigma_\beta(z)c_\beta .
```

For every label z of this clause the three functions

```math
              z-\tfrac13{\bf1},\qquad p_z,\qquad
                         h_z+\widetilde z^{\,i}                      \tag{6}
```

agree on the suffix of i. This follows because all higher-index tests in original order were processed when the clause was still present, and extra records in the formula have coefficient zero at those tests. Equality is not required outside the suffix. The tilded columns themselves are defined on all the tests.

A label is light if at most $`Q_1=m^{6\kappa}`$ records in the entire history contain it. Discard tested clauses containing any other label from further counting. Their number is $`o(t)`$ by (5); do not change the column vectors. Let F be the span on all tests of

* constants and all the individual columns in (6) and the $`c_\beta`$;
* products of two h columns or of an h and a p column;
* products $`c_\beta c_\gamma`$ of records sharing any light label.

This space has dimension $`o(t)`$. Indeed the number of records is at most the bound in (5) divided by D, since each nonempty support has original volume at least D. The last family costs at most $`mQ_1^2`$. By (2) and (4) the mixed products cost at most

```math
                 O(t) m^{a/6+4\kappa+o(1)}D^{-\nu}=o(t).
```

Products of two h columns also cost $`o(t)`$ since $`g\ge3`$ and the bound in (4) is $`O(D^{2-\nu}m^{a/6+4\kappa+o(1)})`$.

Write $`N_i`$ for the space vanishing on the suffix of i. Discard indices with $`e_i\in F+N_i`$; there are at most $`\dim F`$ of these, by triangularity. Equivalently no surviving unit vector can be replaced by zero modulo $`F+N_i`$. For labels z and r of clauses k and j with $`k,j\le i`$, we have the rule

```math
                z r\equiv\widetilde z^{\,k}\widetilde r^{\,j}
                                                   \pmod{F+N_i}.      \tag{7}
```

Indeed on the suffix each tilded column is its p column minus its h column. This explains why we used the separate extension in §2: multiplying an h column by every recorded coefficient could cost far too much.

Take the signatures on each surviving clause i as in [M, §4], using exactly the records born by its own test. They are valid signs there. Overlaps at retained positions cost nothing modulo $`F+N_i`$, by the last family in F. Hence the two opposite short signature pairs and the nonaligned tilded pairs each identify the clause, with all four short signatures present. To check uniqueness, if two pairs agree take the later index i in original order. The earlier product is zero modulo $`F+N_i`$ by (3) of [M] on its suffix, whereas the current product is nonzero. For the short signatures use that only the two opposite short signatures can contribute to the respective product, exactly as in [M, §4].

For seed recovery in [M, (10)–(11)] use only **light** labels, with the original weights, and use all permanent records for the support sets. A single mark in that argument now means a single record. For a clause at time i forming the intersection with a closure, count only records born by that test. The choice of this cutoff at a fixed position label costs at most $`1+Q_1`$ possibilities, since the list of records through the label is chronologically ordered, breaking simultaneous ties in a fixed order. With the cutoff all contributing records at the label are valid signs there, so the disjoint-closure argument works unchanged. More explicitly take $`b_0=a/10,\ J=\lceil3/b_0\rceil`$. The enlarged set per record has volume at most $`m^{b_0}(1+Q_1)^J`$ times that of the record, with factor below $`m^{a/4}`$. It fits the bound $`R_0`$. All closure collisions cost at most $`m^{-3a/4}`$ times the sum in (5), hence $`o(t)`$ clauses. The number of choices of signatures through a given label is now at most

```math
                         2^{15}(1+Q_1)^{15J+1}.
```

This is $`m^{o(1)}`$ along the diagonal choice $`\nu\downarrow0`$, $`a\downarrow0`$ and sufficiently large m of [M, §4]. We still have a positive fraction of the original t.

## 6. Graph paths see the right quotient

Fix all long signatures. In [M, §5] take the tilded corner columns at **each clause's own test** as the virtual corners. They are determined by the corresponding short signature and the fixed long list, since the coefficient columns of each record use its whole history including the prescribed initial zeros. Count w-classes by both virtual endpoints and the actual w label. Take only tips $`k<i`$ for a center i in the same class. We check the one graph step that could fail if a quotient were changed in the wrong direction.

On the suffix at i, except at i itself, $`y_i=1`$ implies $`w_i=w_k=1`$ and $`v_k=0`$. At i one has $`w_i=w_k=0,\ y_k=0`$. Were $`a_k=1`$ there, we would have $`b_k=1`$, giving

```math
               e_i\equiv y_i b_k\equiv y_i b_i=0\pmod{F+N_i},
```

by (7) and the equal virtual b endpoints. The last equality here is on the suffix. Hence $`a_k=0`$ there, and

```math
        e_i\equiv y_i v_k
           \equiv\widetilde y^{\,i}_i
               (-\widetilde a^{\,k}_k-\widetilde y^{\,k}_k)
                                                 \pmod{F+N_i}.        \tag{8}
```

For each fixed virtual y of the centers, take the graph on the virtual a and y endpoints of their tips, inserting the edges of each round together in original chronological order. They are a matching by virtual nonaligned uniqueness. All earlier potential differences (8) vanish in the **current** quotient, since $`N_j\subset N_i`$ and $`e_j\in N_i`$ for $`j<i`$. Every new potential difference is nonzero there. Thus each new edge joins distinct old components. A smaller-component charge counts $`\binom{d}{2}`$ rather than $`d(d-1)`$ insertions from a w-class of size d. Only an absolute factor changes. The same holds under the corner exchanges.

This proves [M, (12)] for the surviving sublist, and for every sublist of it with fixed long signatures. We also have the two versions of [M, (15)] before pruning. In the second count, take actual b and virtual x and b as the class key. For each earlier tip k of i on that key, at any suffix test with $`y_i=1`$ we have $`b_k=b_i=0`$ and k cannot attain the target. Hence $`y_i v_k=y_i x_k`$ on the suffix. By (7) the latter product is $`e_i`$ modulo $`F+N_i`$, proving (8) again. This gives the very same old-component charge. The rest of [M, §§5–7] uses only these counts, the two diagonal identifications, the per-label signature bound and the volume bound for any fixed active signature. The last holds because every signature contains a record of support volume at most $`s_0`$: all clauses bearing it touch that support, even though they need not belong to one test state. Thus the entropy alternatives [M, (13)] all hold. The six-cycle and outer-rectangle contradictions of [M, §6] apply. For the only inner rectangle [M, (16)–(17)] and the Zhang–Yeung inequality force $`17g\ge53`$, also impossible. This proves (1). $`\square`$
