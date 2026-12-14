# The top row of a sparse Walsh table
## Either a compressed extension or a column copy

*Candidate proof. Not externally refereed or formally verified.*

### 1. The two alternatives

All fields below have characteristic other than two. View a binary k-cube as subsets of $`[k]`$, and a Walsh sum F as a function on that cube. The spectrum is the support of its Walsh coefficients, using signs for characters. For $`0<v\le1/8`$ let $`Q_F(v)`$ denote the probability that a Bernoulli-v set (independent coordinates) contains a point of the support of F. Let

```math
1\le d\le k,\qquad |\operatorname{spec} F|<2^{d+1},
              \qquad Q_F(v)\le Wv^d,\qquad W\ge1.                    \tag{1}
```

The constants below are absolute.

We use [C: Counting real Walsh sums without recording their amplitudes](counting-real-walsh-sums-without-recording-their-amplitudes.md), Theorem 1 and Lemma 2. Here the issue is substantially smaller v: we want the contribution of *one further layer of values* to cost

```math
O(k+W(d+vk))                             \tag{2}
```

bits, with no field size. We study zero patterns, not numerical recovery. The word “layer” refers to the size of an input set. A coordinate restriction sets all other bits to zero.

**Theorem 1.** For a given field, suppose linear forms for all values in layers through $`d-1`$ are already specified on $`r`$ common variables. Their true values may be hidden. Among the F satisfying (1) and this specification, the number of joint patterns of spectral and physical support is at most

```math
2^{C(k+W(d+vk)+rk)} .                   \tag{3}
```

The same conclusion holds for the union over fields if the specifications are obtained by reduction of a common dyadic matrix whose entry bit lengths are at most $`2^{O(k)}`$ and $`r\le 2^{O(k)}`$ (with the implied constants allowed to affect C). We may keep the true F values as linear forms on at most $`r+O(1+Wv)`$ variables in the first alternative below.

**Decision version.** For each table size, uniformly over the fields, there is an extension procedure with a public random tape and at most (2) further bits, which succeeds for any given F with probability at least $`2^{-k}`$ over the tape. That is, on this event there exists such a message for F. In the first alternative it takes the lower values through layer $`d-1`$ as hidden inputs, adds $`O(1+Wv)`$ hidden inputs, and recovers all values as linear forms. It only tests homogeneous linear forms for zero, with depth and coefficient bit lengths at most $`2^{O(k)}`$ on each path (over prime fields coefficients mean quotients of integers at nonzero denominators). In the second alternative it reports the two supports without these inputs. There is no claim of efficient computation.

**Dichotomy.** One can use either:

* a small table on $`O(d)`$ coordinates, every single external translation of this table, and majority decoding;
* a table on $`d+1`$ coordinates, with every external frequency bit exactly a copy or complement of a table bit, or constant. In this case (2) suffices even without receiving the lower layers.

Only the second alternative will be used when too many free upper entries could survive on a short table. We prove that this obstruction itself forces the copies.

### 2. Picking the table

Write $`H_0=F|A`$ on a coordinate set A. For $`i\notin A`$ let $`H_i(Y)=F(Y\cup\{i\})`$, $`Y\subseteq A`$. Put

```math
R(A)=|\operatorname{spec} H_0|,\qquad
           \Gamma_A=\bigcup_i\operatorname{spec} H_i                 \tag{4}
```

including index 0. Each set in the union is contained in the projection of the spectrum of F. If $`A\subseteq A'`$ the projection of $`\Gamma_{A'}`$ to A contains $`\Gamma_A`$. For nonzero i added to A this follows by taking a translated restriction of the table of index 0 on $`A'`$.

Starting with the empty set, enlarge A by at most $`d+1`$ coordinates whenever this increases $`R(A)`$ by at least $`2^{d-10}`$. The number of steps is bounded by $`2^{11}`$, as $`R`$ is nondecreasing and less than $`2^{d+1}`$. At termination call A saturated.

A fact used repeatedly is that a nonzero Walsh sum whose first nonzero input has size s needs at least $`2^s`$ terms. Restrict to that s-set and transform the single point mass. Also (1) implies

```math
F(Y)=0\quad\text{if}\quad |Y|<d-L,\qquad
                              L=\log_{1/v} W .                     \tag{5}
```

For $`\Gamma=\Gamma_A`$ take the evaluation rows on $`\Gamma`$ in order of increasing input size and then lexicographic order. Keep a row if it increases the span; call the resulting index set $`\mathcal D`$. It is a down-set of size $`|\Gamma|`$. Indeed one may use squarefree monomials in the binary frequency coordinates instead of characters by triangularity. A dependence on preceding monomials persists on multiplication by any disjoint further factor, after reducing squares. Hence $`\mathcal D`$ has no row of size greater than d. Write

```math
h(A)=|\{Y\in\mathcal D:|Y|=d\}|
     =\dim\left\{a\in K^{\Gamma}:
              \sum_{\xi\in\Gamma} a_\xi(-1)^{\xi\cdot Y}=0
                              \quad (|Y|\le d-1)\right\}.           \tag{6}
```

All claims about h are at the working characteristic.

If $`h(A)>L+16`$ there exist two d-rows of $`\mathcal D`$ whose union U has size $`d+1`$. Otherwise three such rows have down-sets whose union has size at least $`(3-3/4)2^d`$, impossible. Every d-row lies in U: one outside it would add at least $`2^{d-1}`$ points to the $`3\cdot 2^{d-1}`$ already present. The projected set of $`\Gamma_A`$ on U has size at least

```math
(1-2^{-h(A)})\,2^{d+1}.                      \tag{7}
```

Indeed the down-sets of the d-rows already give this many independent evaluations on the projected set. Since the full spectrum has fewer than $`2^{d+1}`$ points, all but at most $`2^{d+2-h(A)}`$ labels of the U-cube have a unique preimage in the full spectrum (here and below preimage refers to the projection). Each such label survives in $`F|U`$. In particular A remains saturated after adjoining any further one coordinate.

Thus, allowing one enlargement, we have a saturated A of size $`O(d)`$ with either $`h(A)\le L+16`$ or else

```math
h(A)>L+16,\qquad h(A\cup\{i\})>L+16
                                               \quad(i\notin A).    \tag{8}
```

### 3. Low rows in common

The following accounting holds for any table set A and any down-set $`\mathcal D`$ of size at most $`2^{d+1}`$ in A. For $`X\subseteq A`$ let

```math
g(X)=\min\left\{1/v,\ \#\{i\notin A:\ \exists Y\subseteq X,\ 
                  |Y|\le d-1,\ H_i(Y)\ne0\}\right\}.
```

Subscripts on expectations refer to the density of X in A. Independently include external coordinates at rate v. Conditional on X, the chance of containing a nonzero input of F is at least $`c v g(X)`$. Hence $`E_v g\le C Wv^{d-1}`$. If one first takes X at density $`1/2`$ and thins by $`2v`$, each counted i has a witness surviving with probability at least $`(2v)^{d-1}`$. In the capped case first keep just $`\lfloor1/v\rfloor`$ labels, losing at most a constant. Thus $`E_{1/2}g\le C W 2^{1-d}`$. By negative correlation between an increasing and a decreasing function of independent bits, applied to $`g`$ and the indicator of $`\mathcal D`$,

```math
\sum_{X\in\mathcal D}g(X)\le C W.              \tag{9}
```

In particular, for $`|A|=O(d)`$ the nonzero positions of all external tables on $`\mathcal D`$ through degree $`d-1`$ can be sent in the budget (2). Send the dense rows with at least $`1/v`$ nonzero entries by their names and complete bit strings, costing $`O(Wv(d+k))`$. For the rest send the number in each column in unary, then each row name at cost $`O(d)`$, altogether $`O(k+Wd)`$. The total number of nonzero positions is $`O(W+Wvk)`$.

### 4. Small upper dimension

Take $`h(A)\le L+16`$. The set A costs k bits, and $`\Gamma_A`$ costs $`O(Wd)`$ by [C, Theorem 1]: take an independent indeterminate for each $`H_i`$ and use the sum with these indeterminates as coefficients. Its activation at $`.45`$ is at most $`Q_F(.45)/.45`$, since an internal witness requires at most one extra bit. Moreover $`Q_F(.45)\le W(.45)^d`$ by thinning to v and retaining a witness of size at most d. Pad A with ignored bits up to at least $`\max(d,2)`$ before applying [C], using term bound $`\min(2^{d+1}-1,2^{\text{padded size}})`$. Apply [C] also to $`H_0`$ to specify its two supports.

On $`\mathcal D`$ the values of $`H_0`$ below d are already common linear forms. Its h top entries are new common variables. We have $`h=O(1+Wv)`$: if $`Wv\ge1`$ then $`L=1+\log_{1/v}(Wv)`$, and otherwise $`L<1`$. The entire table of index 0 is linear in the common variables.

For each external i separately take as local variables the nonzero entries at level $`d-1`$ in $`\mathcal D`$, specified by (9), together with all h entries at level d. The lower entries were given. Thus all coefficients of $`H_i`$ are linear in the combined variables, with a total of $`O(k+W+Wvk)`$ local variables across the blocks. At each frequency $`\xi\in\Gamma_A`$ offer as candidates the two signs of $`\widehat H_0(\xi)`$. The number of misses is less than $`2^{d-10}`$: each miss requires two surviving lifts to $`A\cup\{i\}`$ and charges an increase in R.

Use the local sampling argument of [C, Lemma 2] in the following simpler form. With D local variables and $`e=2^{d-10}`$, process these frequency addresses in fixed order. If the local coefficient row is in the span of previously accepted local rows, skip it. Otherwise sample with probability $`\theta=\min(1,D/e)`$, on an independent public tape indexed by block and address. On a sampled address send a true sign and accept its equation, or report a miss. For $`D>0`$ there are at most D acceptances; the expected number of sampled misses is at most D. The expected number of eligible on-list addresses left unsampled is at most e: if $`\theta<1`$, it is $`(1-\theta)/\theta`$ times the expected number of acceptances, since eligibility is decided before the trial. With probability at least $`1/2`$, sampled misses number at most $`4D`$ and eligible unsampled on-list addresses at most $`4e`$.

On that event the accepted local rows have full rank. Indeed a homogeneous local freedom with common variables held fixed would be supported on at most $`5e<2^{d-1}`$ frequencies (it vanishes also on skipped addresses), and would vanish through level $`d-2`$, so would be zero. For $`D=0`$ no sampling is needed. Thus all local variables are recovered by linear elimination against the common ones. Ordinary symbols cost a constant per local variable, and simultaneous success for all blocks has probability at least $`2^{-k}`$.

All choices of ranks in this procedure, with ordinary message and tape fixed, precede and are independent of hidden-value zero tests. The latter are needed only for the majority procedure below, including its sign choices, and for reporting supports. For the codebooks of short support pairs use fixed enumerations of the unions over fields bounded in [C].

### 5. Majority instead of an algebraic completion

Extend each nonzero coefficient at $`\xi`$ of $`H_0`$ to one frequency on all k coordinates. Keep $`\xi`$ on A. At coordinate i outside A use the sign

```math
\widehat H_i(\xi)/\widehat H_0(\xi)
```

when it is a sign, and $`+1`$ otherwise. Use the same coefficient as before. Call the resulting estimate B.

For any S of size at most $`d+1`$, the spectrum of $`(F-B)|S`$ has less than $`3\cdot2^{d-10}`$ elements. Indeed project first to $`A\cup S`$. A fiber over a label of A with only one surviving point is reproduced exactly. A fiber with $`n\ge2`$ has at most $`n+1\le3(n-1)`$ residual labels, and is charged at least $`n-1`$ in the increase of R, even if the coefficients sum to zero. Saturation proves the bound and further projection cannot increase the count.

Given a function G whose restriction to S has strictly less than $`2^{|S|-1}`$ terms, the proper subsets of S determine $`G(S)`$ by the **strict majority** of

```math
-\sum_{Y\subsetneq S}(-1)^{\xi\cdot(S\setminus Y)}
                                  G(Y),\qquad \xi\in\mathbb F_2^S . \tag{10}
```

Every absent frequency gives this answer by Walsh inversion. First apply (10) on layers d and $`d+1`$ to $`G=F-B`$. For the higher layers use F itself, still with a strict majority. Equality tests between linear forms and choosing the first winning formula suffice, with no division by the number of votes. The number of tests in these stages is at most $`O(5^k)`$. This argument also works up to any desired truncation instead of the entire cube.

### 6. Many upper entries force copies

Suppose (8) holds. Put $`M=2^{d+1}`$. We give the details since agreement on most of a frequency cube by itself need not imply agreement everywhere.

Use U from (7), write $`z\in\{-1,1\}^{U}`$ for a projected frequency in sign coordinates, and put $`\pi(z)=\prod_{j\in U}z_j`$. For a chosen $`i\notin U`$, use $`A'=A\cup\{i\}`$, $`\Gamma'=\Gamma_{A'}`$, $`h'=h(A')`$. The old U is retained, also when i belongs to A. Let V be the kernel in (6) on $`\Gamma'`$, of dimension $`h'`$. For $`a\in V`$ form

```math
P_a(z)=\pi(z)\sum_{\xi\mapsto z}a_\xi,\qquad
 Q_a(z)=\pi(z)\sum_{\xi\mapsto z}(-1)^{\xi_i}a_\xi .
```

As functions of signs, the first is affine and the second has degree at most two: by (6) the unmultiplied functions have no coefficients below degrees d and $`d-1`$, respectively. The first map is injective. Indeed if $`P_a=0`$, a can only be supported in multiple fibers, of total size at most $`2M2^{-h(A)}<2^d`$ by (7). This contradicts (6) for nonzero a.

For every pair $`a,b\in V`$ one has

```math
P_aQ_b=P_bQ_a .                       \tag{11}
```

Off the multiple fibers this is pointwise clear. A nonzero polynomial of degree at most three on signs has support fraction at least $`1/8`$: take a highest nonzero monomial and vary just its letters. This proves (11).

Take a subfamily indexed by at least $`h'-1`$ distinct pivots, writing the corresponding affine functions as

```math
P_j=x_j+\ell_j(t),
```

where x denotes the pivot signs and t the other signs. Such a subfamily is obtained by row reduction, since discarding the constant term loses at most one dimension. Write $`Q_j`$ for its paired quadratics. If $`j,l,a,b`$ are distinct pivots, comparing $`x_lx_ax_b`$ in $`P_lQ_j=P_jQ_l`$ proves that every double-pivot term of $`Q_j`$ contains j. Comparing $`x_lx_jx_b`$ proves that the coefficient of $`x_jx_b`$ in $`Q_j`$ is independent of $`j\ne b`$; call it $`\alpha_b`$. From each $`Q_j`$ subtract

```math
\Big(\sum_b\alpha_b x_b\Big)P_j .
```

This preserves the identities. The remainder has the form $`B_j(t)+\sum_a x_a C_{ja}(t)`$. Comparing $`x_lx_a`$ for three distinct $`j,l,a`$ kills every off-diagonal $`C_{ja}`$, and comparing $`x_jx_l`$ makes all diagonal entries the same affine function C of t. Comparing $`x_l`$ now gives $`B_j=\ell_j C`$. Thus

```math
Q_j=\left(\sum_b\alpha_b x_b+C(t)\right)P_j       \tag{12}
```

for the original quadratics.

On the U-cube, except for missing or multiple labels and simultaneous zeros of all the $`P_j`$, the affine multiplier in (12) is the i-th sign. The simultaneous zeros have fraction at most $`2^{1-h'}`$ by the pivot equations. Thus the square of the multiplier equals one everywhere, by the degree-two support bound. In characteristic different from two, an affine function of signs squaring to one is constant or a signed coordinate: compare the mixed and linear terms of the square. Denote this function by $`\sigma_i(z)`$.

We pass from approximate labels to exact identities. The projection of the **full** spectrum to U misses at most $`M2^{-h(A)}`$ labels by (7). Outside the multiple or missing full fibers and the aforementioned simultaneous zeros, the i-th sign equals $`\sigma_i`$ on the unique full lift. In physical coordinates, compare F on the slice with bit i set to one and all others outside U zero, with the signed translate of $`F|U`$ prescribed by $`\sigma_i`$ (a flip of the copied coordinate, or no flip). The difference has at most

```math
M(2^{1-h(A)}+2^{1-h'})
```

frequencies. Both functions vanish at weights below $`d-L-1`$ by (5). Therefore by (8) and the first-nonzero bound the difference is identically zero.

To see that the *same rule holds jointly*, extend each frequency of $`F|U`$ by all its signs $`\sigma_i`$, retaining its coefficient. On every unique full fiber the extension is correct, by the just-proved identities and nonzero coefficients. Thus the difference from F has at most $`3M2^{-h(A)}`$ frequencies: charge every multiple fiber to its excess cardinality. On physical inputs the extended sum is, up to sign, $`F|U`$ applied to the parities in the copy classes. It too vanishes at weights below $`d-L`$. Hence the difference is zero. We have recovered the exact copy representation.

### 7. Specifying a copied column

Report U and the joint supports of $`F|U`$ by [C, Theorem 1] at density $`.45`$, at cost $`O(k+Wd)`$. Use (9) with the full U-cube as down-set to report which inputs through $`d-1`$ are nonzero in every external slice. We give a constant-cost rule up to a factor $`1+Wv`$ per column, not a $`\log d`$ charge for choosing a coordinate of U.

Allow a flag for constant versus copied and one bit for the sign. Every coordinate of U varies in the spectrum of $`F|U`$, by (7) and the estimate after it. If a coordinate r varies, take the smaller nonempty half of the spectrum in that bit. It has less than $`2^d`$ terms, so the corresponding half-sum or half-difference is nonzero at some point of weight at most $`d-1`$ on the remaining coordinates. If the external slice for r has no reported nonzero entry, this nonzero point on the remaining coordinates must occur at r zero. Consequently the base table has a nonzero point Y of weight at most $`d-1`$. Take a smallest such Y independently of r. It cannot contain r, or flipping r gives an external nonzero point of smaller weight. Nor can $`|Y|<d-1`$, since the flip would still be reported. Hence any copy giving the empty report is among the two letters of $`U\setminus Y`$.

Otherwise take a smallest reported nonzero T of the external slice. By (5), $`|T|\ge d-L-1`$. There are at most $`L+2`$ candidate letters outside T, and at most *one* possible letter inside it: if r and s in T were distinct candidates, the base value at $`T\setminus\{s\}`$ would be nonzero by the s proposal, so the external value at $`T\setminus\{r,s\}`$ would be nonzero by the r proposal. This contradicts minimality. All checks use just the given supports. Since $`L=O(1+Wv)`$, this proves the required budget. The two supports on the full cube now follow by the copy rule.

### 8. Counting and a lifting observation

In the first alternative the procedures of §§4–5 make at most $`2^{O(k)}`$ linear zero tests on the common variables, counting all decisions along a path and the final evaluations of both supports. With r initially given variables, record explicit zero addresses only when they increase the span of established homogeneous equations; all other tests follow by linear algebra or absence of such a record. This is precisely the explicit-address convention of [C, Lemma 2]. The price is $`O(k(r+1+Wv))`$. At a fixed tape and field each successful message then determines a single support pair. Averaging over the public tape costs at most k further bits by the success probability, without needing common successful randomness for all inputs. This proves (3) for one field and the decision version.

Here are details ensuring uniformity across characteristics. Use raw character evaluation matrices for (4), (6), and introduce the Walsh coefficients of the short tables as additional columns with equations for their physical evaluations on $`\mathcal D`$. Thus all rank and span questions, including the projected ones in [C, Lemma 2], may be answered on matrices of size at most $`2^{O(k)}`$ in the original variables. In (10) and in taking spectra use only additions, signs and dyadic factors, leaving those columns in place. The coefficient bit lengths are bounded by $`2^{O(k)}`$: for (10) one may charge $`O(k)`$ bits at each level after a common denominator is fixed. Eliminating the additional columns if desired entails only determinants of this size with these bit lengths. At most $`2^{O(k)}`$ tests of ranks are needed along a path. This bound includes intermediate pivots and feasibility checks on a received description; set these operation limits also on rejected paths. The cost of (2) itself can always be capped at $`2^{O(k)}`$ by noting that the actual numbers of variables and addresses in the construction never exceed $`2^{O(k)}`$.

For a fixed message, run first at characteristic zero. After clearing powers of two, keep one nonzero maximal-rank minor per tested matrix of positive rank. The sum of the bit lengths of these integers is at most $`2^{O(k)}`$. Outside their prime divisors, every decision is unchanged, since all larger minors vanish identically. This includes every step up to a possible first divergence, also on a rejected path. For each exceptional prime the same message has at most one decoded support pair, independent of field extension. In the decision version, use this argument just for the rank choices preceding all hidden-value tests. Thus the same ordinary description specifies one rational decision tree outside at most $`2^{O(k)}`$ primes, with the same bounds separately at each such prime. In this version the lower inputs can simply be individual variables. In the copy branch the reported joint supports are already counted simultaneously over fields. This proves the remaining assertion. $`\square`$

We record how the argument fits a second, larger cube. Suppose F is now defined on b coordinates, (1) holds there, and the k coordinates are a set B which contains a specified set J. Group the full frequencies by restriction to J. Assume all groups of size at least $`2^{d-1}`$ have, at each coordinate outside B, a minority of size strictly less than $`2^{d-2}`$. Suppose at least one such group exists.

Choose the final A on B as in §2, so that in the large case (8) already holds for every coordinate internal to B. If $`h(A)>L+16`$, for each external $`i\notin B`$ also examine the table set $`A\cup\{i\}`$ on $`B\cup\{i\}`$, including its single external slices there. If any of these has small upper dimension use that one as the first alternative on $`B\cup\{i\}`$, paying an extra $`O(\log(2b))`$ bits for i. Saturation is guaranteed by (7) on U. Otherwise (8) holds in the required sense for every coordinate, and §6 applies on the entire b-cube. Indeed all the kernel arguments used only the relevant one enlarged table; the lower bound (7) holds on U for every such enlargement by the coverage in §2, since the original table and each of its single external slices inside B are still obtained by restriction. Moreover every unique full lift survives as a unique lift there. In the resulting copy representation J uses at most two distinct nonconstant coordinates of U, since the group at any J label has size at most $`2^{d-2}`$, strictly less than $`2^{d-1}`$ if three coordinates are specified. Every unused coordinate of U splits every large group with both sides of size at least $`2^{d-2}`$: fixing at most two U bits leaves full halves of size at least $`2^{d-2}`$, but missing labels must be considered.

To be precise, in the case of two specified bits any large group has to be *full* and the preceding inequality is exact. With fewer specified bits a full half has size at least $`2^{d-1}`$, and (7) and the unique-fiber bound subtract less than $`2^{d-2}`$. It follows that outside B only constant signs and copies of the at most two bits used by J are possible. These external columns cost $`O(b)`$ bits, not $`O(b\log d)`$.

In the small upper dimension case, if group values are given up to external weight $`d-1`$ (that is, weight outside J), one need not recover an entire list of removed frequencies. A group of size below $`2^{d-1}`$ extends by (10). In the other groups normalize the majority bits outside B to zero by a character. Write a point outside J as the disjoint union of X in $`B\setminus J`$ and T outside B. For the normalized group G write $`G_i`$ for its part with frequency bit i equal to one. Then

```math
G(X\cup T)=G(X)-2\sum_{i\in T}G_i(X\cup T_{<i}),           \tag{13}
```

by flipping the bits in a fixed order. Each summand is known through degree $`d-2`$ by half-differences and has fewer than $`2^{d-2}`$ terms. For $`d=1`$ all these summands vanish. Hence (10) again suffices. To evaluate on the ball of radius $`t=o(b)`$, $`k=o(b)`$, one only needs $`2^{O(k+t\log(eb/t))}`$ tests, including all inner evaluations on B and the group transforms on J.
