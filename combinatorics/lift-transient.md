# Exponential transients in exact lifts of fractional MDS codes

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 一张固定有理表能否按倍率 $H$ 均匀细分成真码？所有充分大的倍率只用检查整除条件，但「充分大」的起点可能远得出奇。即使只看强度二、固定四分之一刻度，所有偶数都能通过整格检验，却可以直到原字母数的指数量级，仍然每隔四个数就有一个必定不能细分。障碍来自非负性：一个局部表允许负计数时有整解，禁止负数后，反复放大三倍的偏差会撞到边界。本文把这个递推装进真正的分数正交表，并证明指数的量级最优。

## 1. The question and the bounds

Use the notation of [L]. A rational fractional MDS code $W=(w_P)$ of strength $k$ and length $d=k+t$ on $N$ symbols is a nonnegative array on $[N]^d$ with sum one through every prescribed $k$-tuple of letters. A **lift** of factor $H$ replaces each symbol by $H$ distinct fine symbols. It consists of a collection of fine words covering each fine $k$-tuple exactly once, with precisely $H^k w_P$ words above each coarse word $P$.

Say $H$ is **lattice-admissible** for $W$ if:

* $H^k w_P$ is integral for every $P$;
* for each choice of $u$ coarse letters in specified positions, $1\le u<k$, there is an integer weighting, possibly signed, of the supported words through them, giving total $H^{k-u}$ on each incident coarse $k$-tuple extending those letters.

These are the tests of [L, (1)]. They are necessary: fix one fine tuple over the $u$ letters and count by pattern. By [L, Theorem 1] they are sufficient for all sufficiently large $H$ for each fixed $W$. Write $T(W)$ for the largest lattice-admissible factor having no lift, or zero if there are no exceptions.

**Theorem.**

1. Fix $k\ge2$, $t\ge1$, $D\ge1$. For all $N$ and $W$ with $D W$ integral,
$$
                          T(W)\le \exp(C_{k,t,D}N^{k-1}).               \tag{1}
$$
   Above this threshold, at each lattice-admissible factor the logarithmic enumeration formula [L, (3)] holds with uniform constants and a uniform positive saving in the exponent.
2. Fix $k=2$ and any $t\ge2$. For every sufficiently large $N$ there is a $W$ of **least denominator four** whose lattice-admissible factors are exactly the even positive integers, but which has no lift whenever
$$
                        H\equiv2\pmod4,\qquad H<\exp(c_t N)             \tag{2}
$$
   for a constant $c_t>0$.

In particular the worst transient at strength two and denominator four is $\exp(\Theta_t(N))$ when $t\ge2$. This does not contradict the uniform theorem of [L]: large multiples of four work simultaneously for all arrays in this class. Here we test the weaker, array-specific congruences. For comparison, at strength two with $t=1$ every array has transient zero by the outline Latin square theorem (see [L, §1]).

## 2. Uniformizing the upper bound

The dependence on $N$ arises in one rounding step in [L, §2]. We give the details to separate this cost from the asymptotic decomposition theorem.

Write $A$ for the link matrix of one of the tests at $u$ letters: rows are incident $k$-tuples, columns the supported coarse words through the letters, with the containment incidence entries. There are at most $\binom{d-u}{k-u}N^{k-u}$ rows, each having at most $D$ ones, and at most $D N^{k-u}$ columns by using one projection class. If the rank is $b$, the real kernel is spanned by independent integral vectors of sup norm at most $D^{b/2}$. Indeed fix a nonsingular $b$-minor, set one free coordinate at a time to the determinant and the others to zero, and use Cramer's rule. All $b$-minors satisfy the stated bound by Hadamard's inequality. We need a real basis of integral vectors, not an integral basis of the saturated kernel.

Construct compatible lower fine margins as in [L, (4)–(5)], starting with $H^k w_P$ for the empty set. At level $u$ the vector table of counts on $[H]^u$ must have $A$-image $H^{k-u}{\bf1}$ at every cell and prescribed line sums from the previous level. A signed integer solution exists without any size bound: start with any integer preimage given by the test and correct the line sums in the integer kernel using the anchor basis of [L, §2]. If the preceding maximum error from the constant target is $E_{u-1}$, the real constant vector $(H^{k-u} w_P)_P$ needs line corrections of size at most $E_{u-1}$. The inclusion-exclusion formula there gives a real solution with error at most $(2^u-1)E_{u-1}/H$.

The difference of the real and integer solutions has zero line sums and values in the real kernel. Expand in the basis just constructed times products of the consecutive differences $e_i-e_{i+1}$ on the fine axes. Rounding coefficients to integers and adding back to the integer solution preserves all equations. A given cell sees at most $2^u$ products per kernel vector. Thus we can take
$$
 E_0=0,\qquad E_u\le (2^u-1)E_{u-1}/H + 2^u D N^{k-u}D^{b_u/2},
 \quad b_u=\binom{d-u}{k-u}N^{k-u}.
$$
All errors are at most $\exp(C'_{k,t,D} N^{k-1})$. By enlarging the constant in (1), make this at most $H^{1/4}$.

The remaining proof of [L, §§3–4] uses only uniform data: bounded incidence per coarse face, positive probabilities at least $1/D$, and compatible integer line targets within the repair tolerance $O(\sqrt{H\log H})$ of [R, §5]. The error $H^{1/4}$ is admissible. In particular the line modification bounds, bounded dependency degree in the local lemma, and the per-pattern counting errors are unchanged. The uniform existence and enumeration claims follow.

## 3. An expanding recurrence inside a linear matching

A fractional matching here is a weighted collection of transversal edges in $\ell$ parts, with weights positive and total one at each vertex. It is **linear** if two distinct edges never share two vertices. By a signed solution at degree $H$ we mean integer edge values of total $H$ at each vertex. A nonnegative solution requires all these values to be nonnegative.

**Lemma 1.** Fix $\ell\ge3$. For each $n\ge1$ there is a linear fractional matching with the same $s=O_\ell(n)$ vertices in each part, weights in $\{1/4,1/2,3/4\}$ including $1/4$, and the following properties:

* a signed solution at degree $H$ exists exactly for even $H$;
* a nonnegative solution for $H\equiv2\bmod4$ requires $H\ge (2/3)3^n$.

First use the formal equations
$$
 \begin{aligned}
  3x_j+y_j&=1,& x_{j+1}+y_j+c&=1 &&(0\le j<n),\\
  c+b&=1,& c+e&=1,& b+e&=1 .
 \end{aligned}                                                       \tag{3}
$$
For a fractional solution put $x_j=y_j=1/4$ (also $x_n=1/4$) and $b=c=e=1/2$. With the right sides replaced by $H$, the last three equations force $b=c=e=H/2$. For even $H$ take $x_0=0$ and define
$$
             x_{j+1}=3x_j-H/2,\qquad y_j=H-3x_j .
$$
This gives a signed integral solution. For any solution,
$$
                   |x_n-H/4|=3^n |x_0-H/4| .                         \tag{4}
$$
In a nonnegative solution $0\le x_n\le H$. For $H\equiv2\bmod4$ an integral $x_0$ differs from $H/4$ by at least $1/2$, proving the obstruction.

Here is a realization with no repeated terms in a vertex equation. Give every equation four copies indexed by $a\in\mathbf Z/4$. An occurrence $\nu=(j,a,h)$ consists of an equation index $j$ in the entire list (3), a copy, and its slot $h$, numbering slots from zero and counting repetitions separately. The slots in each equation are the same across its copies. Cyclically order all occurrences of each variable, writing $\nu^-$ for the predecessor. Every cycle has length at least four.

Use three disjoint parts $A,B,C$ with distinct primed and unprimed labels. Include the edges
$$
 \begin{array}{c|ccc}
         &A&B&C\\ \hline
  X_\nu&A_{j,a}&B_\nu&C_{\nu^-}\\
  Y_\nu&A'_\nu&B_\nu&C_\nu\\
  Z_\nu&A'_\nu&B'_{j,a}&C'_{j,a+h}
 \end{array}                                                         \tag{5}
$$
where $a+h$ is read modulo four. Each part has four times the sum of the number of equations and the number of original slots. Give $X_\nu,Z_\nu$ the underlying variable value and $Y_\nu$ its complement to the common right side. This realizes every solution: for the $C'$ labels, each slot appears once at each copy index. Conversely the equations at $B_\nu,C_\nu$ equate the $X$ values around every cycle and those at $A'_\nu$ recover the $Z$ values. Thus (3) is forced. Linearity follows from (5): the only possible mixed repetition of a $B,C$ pair between $X,Y$ is ruled out by the cycle lengths, and a $B',C'$ pair determines the slot. The other two-coordinate projections are injective directly.

For $\ell>3$, take a fixed prime $p>\max(4,\ell)$ and $p$ disjoint copies indexed by $v\in\mathbf F_p$. At each original $A$ vertex assign distinct marks $\lambda\in\mathbf F_p$ to its incident edges; there are at most four. For each additional part choose a different nonzero $u\in\mathbf F_p$ and give each edge in copy $v$ the extra vertex
$$
                              (A,v+u\lambda).
$$
Here $A$ denotes its particular original first vertex. Any pair of extra labels determines $A,v,\lambda$; a pair with one of the first three parts determines the same data since the copy index is available. The new matching is linear. Repeating a solution in all copies gives a solution, and restriction to a copy on the original three parts recovers the original equations. This proves Lemma 1.

## 4. Placing the small matching in a large array

We work with $d=\ell+1$ parts, calling the first part **time** and the others satellite parts. Choose an ordinary index-one orthogonal array $X$ of strength two and order $N$. This exists for all sufficiently large $N$ by [K, Theorem 1.7] on the complete $d$-partite graph. Relabel separately in the satellite parts so that the time-zero section of $X$ comprises the diagonal words $(0,i,\ldots,i)$. In any nonzero-time word of $X$ the satellite indices are pairwise different, since every equal pair has already appeared.

We will label the vertices of Lemma 1 by the **same** set $S\subset[N]$ in every satellite part, bijectively in each. We call these indices old. For each projection onto two satellite parts of an edge of the matching, its two assigned letters specify a unique row of $X$. Call this the carrier of the projection. The other satellite positions in this row are its spectators.

**Lemma 2.** After replacing the matching by a bounded number of disjoint copies, one can make the following choices whenever $N\ge C_\ell s$, with $s$ now the enlarged part size.

1. The projected pairs of the matching, viewed just as unordered pairs of indices with the roles forgotten, form a simple graph: no loops or repetitions.
2. Every carrier has nonzero time and every spectator has index outside $S$.
3. For different projections incident with the same old index, their carriers have different times, and at any common spectator position they have different values.

*Proof.* Give the parts of the original matching arbitrary bijective numberings by the same list. Choose a cyclic group of fixed order $M$ and distinct shifts $\lambda_i$ for the parts with all ordered differences $\lambda_i-\lambda_j$, $i\ne j$, distinct. For instance use powers $2^i$ with $M$ more than twice the largest power; uniqueness over the integers follows by the two-adic valuation. Take $M$ disjoint copies. In copy $v\in\mathbf Z/M$, number a vertex in part $i$ by its original number paired with $v+\lambda_i$. These are common abstract indices, one full list in every part. An ordered difference of the second components recovers the ordered parts, and hence the copy. The projection then determines the edge by linearity. Thus property 1 holds at the abstract level. Each index has degree at most $4\ell(\ell-1)$, by the lower bound on weights.

Assign independent uniform values from $[N]$ to these $s$ abstract indices. Forbid the following events:

* equality of any two assigned values;
* a spectator of a carrier equals the value of a third abstract index;
* equality of times or equality at a common spectator position for two different projections at the same index.

All these events have probability $1/N$. For the last assertion, the two other indices are different by property 1. Conditional on the value at the common index, each tested value is a permutation of the other assigned value. This holds because, fixing one letter of a strength-two array, any two other positions in the resulting section are in bijection. The second type of event uses a third independent index. An equality of a spectator with one of its own endpoints cannot occur after injectivity: distinct endpoints give nonzero time and then all satellite letters are distinct.

Every event depends on at most three independent variables, and each variable is used by only $O_\ell(s)$ events, by the degree bound. The symmetric local lemma gives simultaneous avoidance for $N\ge C_\ell s$. The enlarged matching still has all the conclusions of Lemma 1. $\square$

## 5. Completing while keeping the other links easy

Fix the choices of §4. We construct an integer array of strength two and index four, then divide it by four. First prescribe the following partial multiset of words.

* At time zero take the old matching with multiplicities four times its weights, and the diagonal word at each index outside $S$ with multiplicity four.
* At all other times take every row of $X$ once.

For each old satellite letter $(a,i)$ (role $a$, index $i\in S$), choose just one incident edge of the matching. In the section of $X$ at this letter, the remaining positions form a perfect matching indexed by time. For each satellite role $b\ne a$, the chosen edge has some index $j_b\ne i$. At that role exchange the entries of time zero and the time of the carrier of the pair $(a,i),(b,j_b)$. All these nonzero times are different by Lemma 2. This creates the chosen matching edge at time zero. For every changed nonzero row, **add** a copy of the modified row to the partial multiset; do not remove the original. We call the additions patches. A patch has precisely two old satellite indices, both $i$: the centre and the reset entry. The spectators are unchanged and new.

This guarantees a perfect matching in the positive support of every one-letter link except the time-zero link. At an old satellite use the matching just modified, at a new satellite the unchanged original section, and at a nonzero time the original section there.

We verify that no pair has been used more than four times. Each carrier is used for patches in at most two ways. Indeed the only old indices in it are its two endpoints, so the only possibilities are the choices centred at one or the other.

* Pairs involving time zero have multiplicity exactly four. A pair of nonzero time and a new satellite receives at most two patches, since its original row is unique. For a nonzero time and an old index $i$, at most one projection incident with $i$ has that time; only the orientation centred at $i$ can contribute.
* Two different old indices receive no patches and use at most three copies at time zero by linearity and the weights. Two equal old indices have no time-zero or original nonzero row, and at most two patches, one from each possible centre in the specified roles.
* An old index $i$ and a new index receive at most one patch: the new letter is a spectator and the carrier is unique by Lemma 2 at $i$. There was only one original row and no time-zero copy.
* Different new indices have at most two patches by uniqueness of their original row. Equal new indices occur only in the fourfold diagonal at time zero.

It remains to fill the unused pair multiplicities. We include details because the supported matching at the distinguished link must not change. Delete the time-zero vertex from consideration; **all** its pairs are saturated. On the remaining parts, of sizes $N-1,N,\ldots,N$, let $G_f$ be four minus the usage of pair $f$. Through any fixed retained vertex the sums of $G$ towards the other parts are equal. This is true in the original parts since each partial word contributes once towards every other part, and the deleted entries are zero. Consequently the totals of all pair classes also agree. For any vertex and any other part, all but $O_\ell(s+1)$ pairs have $G_f=3$: the diagonal and the hard matching contribute boundedly many exceptional neighbours, and there are only $O_\ell(s)$ patches in total.

Apply [K, Theorem 3.1] as in [L, §5], with the full part-respecting complex and one scalar template having value one at every pair. The integer span follows from the just-verified consistency: in a basis of one anchor vector and differences from it in each part, keep all tensor coefficients prescribed by pair margins and put the others equal to zero. The unique nonzero atom at each pair is one, so regularity compares the sum of the eligible word weights to $G_f$ itself, not merely to its support. For each word with all pairs positive assign weight
$$
                     3N^{2-d}\prod_{f\subset P,\ |f|=2}
                                          \frac{G_f}{3} .             \tag{5}
$$
This is between constant multiples of $N^{2-d}$. At a given positive pair $f$, all but an $O_\ell((s+1)/N)$ fraction of extensions have all the other pairs ordinary, that is, of multiplicity three: each other pair has at least one free letter. The sum is $G_f(1+O_\ell((s+1)/N))$, using also the possibly shortened time part. At a zero pair the sum is zero. In every bounded rooted test of [K, Definitions 2.8–2.10] each newly requested pair has a free endpoint; the exceptional fraction lost is again $O_{\ell,h}((s+1)/N)$ at fixed test rank $h$, including the injectivity restriction. Choose a sufficiently small constant density parameter for the theorem first and then enlarge the constant in $N\ge C_\ell s$ to meet the regularity and extension tolerances. This gives a multiset completing all pair sums to four, with no additional words at time zero.

## 6. The missing factors

Divide the completed multiplicities by four. The least denominator is four, since a weight $1/4$ survives at time zero. The volume test is exactly $2\mid H$. All links other than the time-zero link have a perfect matching and hence have signed solutions even at degree one. At time zero we have the disjoint union of the hard matching and isolated diagonal edges, so every even degree passes the signed test there. This proves the lattice assertion of part 2.

In an actual lift, fixing one fine value of the time-zero letter gives nonnegative integer counts of degree $H$ on that section. Lemma 1 and (4) then exclude every $H\equiv2\bmod4$ below $(2/3)3^n$. The number of old indices, including the copies for Lemma 2, is at most $C'_\ell n$. We may therefore take $n=\lfloor c'_\ell N\rfloor$ with a sufficiently small positive $c'_\ell$, for every sufficiently large $N$. Decreasing the exponent constant gives (2). The last integer in that residue class below this bound is itself exponentially large, as required.

## References and dependencies

* [L] [The divisibility spectrum of exact lifts of fractional MDS codes](lift-spectrum.md), especially §§1–5.
* [R] [Repairing dense coloured arrays one margin at a time](dense-margins-repair.md), Theorem 1 and §5.
* [K] P. Keevash, [The existence of designs II](https://arxiv.org/pdf/1802.05900), especially [Theorem 1.7](https://arxiv.org/pdf/1802.05900#page=5), [Definitions 2.8–2.10](https://arxiv.org/pdf/1802.05900#page=11), [Definition 2.37](https://arxiv.org/pdf/1802.05900#page=17) and [Theorem 3.1](https://arxiv.org/pdf/1802.05900#page=18).
