# One marked leg at half rank
## A minimal four-point test and a quadratic query bound with known symmetries

> **导读**　在 2048 维和阈值差无界两族上，只复制一个指定坐标，最小四点小边就能在每个模数下区分，三点仍不够。已知传递标号对称时，这个克隆还给出所有边际，足以在规定的大可除模下用 O(g²) 次查询恢复饱和格至坐标变号。查询按每一次切计算，不预设几何对角，也不声称未知作用下仍适用。本文为研究稿，未经同行评议。

At half rank the unfiltered Frobenius relation codes can have the same labelled cut ranks at every modulus, while their integral generation thresholds differ without bound. We change the observable by **copying one coordinate** of the code. For the examples in [the 2048-coordinate certificate](a-2048-coordinate-certificate-at-half-rank.md) [M] and [the unbounded family](half-rank-unbounded-thresholds-on-one-cm-field.md) [H], this single copy separates the two inputs at **every** modulus, by a cut with four coordinates on the smaller side. Three never suffice. We then give a general reconstruction statement with a known transitive action. The operation here is on labelled tensors, not an assertion about a geometric diagonal or a new allowed operation on Tate classes.

### 1. Reading a marginal

For a subgroup $C\subseteq(\mathbf Z/N)^E$, $N\ge2$, put $p(S)=|\operatorname{pr}_S C|$, and write R for the labelled cut ranks of the indicator tensor. By [the strict half-rank exchange lemma](the-strict-half-rank-exchange-lemma.md) [X], §1,

```math
R(T)=p(T)p(E\setminus T)/|C|.
```

Choose a single label i, append a new label * carrying the same coordinate, and call the resulting cut ranks $\widehat R$. For $i\notin T\subseteq E$,

```math
\widehat R(T)=R(T),\qquad
     \frac{\widehat R(T\cup\{*\})}{\widehat R(T)}
              =\frac{p(T\cup\{i\})}{p(T)} .                          \tag{1}
```

Indeed the new coordinate is redundant in the projection containing i, the group order has not changed, and placing the copy on the other side measures exactly the additional projection factor there. This operation is the local linear map $e_a\mapsto e_a\otimes e_a$ on the chosen leg. It creates a new leg and hence new possible cuts. Equal spectral values before the map do not require equal values afterwards.

### 2. A four-point certificate over the integers

Use the notation of [M, §1] or [H, §§2–3]. In one copy the labels are $(x,y)\in X\times\mathbf F_2$, X a binary vector space. The two integral lattices have spectra

```math
U=(A\times\{0\})\cup(D^c\times\{1\}),\qquad
 U^c=(A^c\times\{0\})\cup(D\times\{1\}).
 \tag{2}
```

Here $A,D\subset X^\vee$ are disjoint, A affinely spans, and $|A|<|X|/2$, so $A^c$ affinely spans as well. In [H] the auxiliary index gives independent copies; work inside any one. Choose a nonzero h annihilated by every character in D. In [H] such h exists since D lies in an affine $(b+2)$-space and $b+3<\dim X$.

In [M] take the even word

```math
h=2124=2^2+2^3+2^6+2^{11}.
```

Its bit zero vanishes. The counts on the three residue classes modulo three are $2,0,2$; those on the four classes modulo four are $0,0,2,2$. Hence every row and column mask, thus every mask of D, evaluates to $+1$. The sign counts at h are

```math
\begin{array}{c|rrrr}
                     &A&D&A^c&D^c\\ \hline
        +1&8&12&504&500\\
        -1&4&0&508&512 .
 \end{array}
```

**Interpolation lemma.** If a binary frequency list F affinely spans, the integral lattice of functions with spectrum in F projects onto all integer assignments at any at most three distinct points.

Indeed fix a character $\chi_0$ in the list and multiply all functions by it. The new list contains the constant and linearly spans the dual. Translate one of the points to zero. At two further distinct points the vectors of binary character exponents span $\mathbf F_2^2$, since two distinct nonzero binary vectors are independent. Choose two exponents with nonsingular evaluation matrix. The functions $(1-\chi)/2$ are **integer-valued** and vanish at zero. Their zero-one matrix at the other two points has odd determinant, hence determinant $1$ or $-1$. Together with the constant they give integer interpolation. The one- and two-point cases use fewer columns. Undoing the initial sign and translation preserves surjectivity.

Take

```math
S=\{(0,0),(0,1),(h,0),(h,1)\}.
```

The U side permits any integral function with spectrum A on either y-slice separately because $A\subset D^c$. The interpolation lemma gives all of $\mathbf Z^4$. On the other side every difference $f(x,0)-f(x,1)$ has spectrum in D. Hence the projection satisfies

```math
f(0,0)-f(0,1)=f(h,0)-f(h,1).                     \tag{3}
```

Conversely one character of D on the first slice alone gives a unit common difference, because $D\subset A^c$. Place a function with spectrum in $A^c$ identically on both slices to supply arbitrary remaining diagonal data by the lemma. Thus (3) is the *entire* integral image condition. In particular no division by two over the residue ring is needed.

All projections on at most three labels, not just triples in S, are surjective on both sides. For U apply the lemma independently on each slice. For $U^c$, distinct x coordinates use only diagonal data. If x repeats, adjust its difference first with a character of D on one slice. There is at most one such repeated x, and diagonal interpolation finishes the assignment. Independent copies introduce no constraints between copies.

### 3. Exact minimum smaller side

At every modulus the projections on S have orders $N^4,N^3$ respectively and those on any three distinct labels both have order $N^3$. In [M] and [H] the lattices are saturated integral orthogonal complements. Their images modulo N are actual annihilators [X, §5]. Thus neither code has a nonzero word supported on any three labels: pair it with the surjective restriction of the other code. Consequently the original cut of any triple T has rank $N^3$, since projection on its complement is injective.

Choose $i\in S,\ T=S\setminus\{i\}$. Equation (1) now gives

```math
\widehat R_U(T\cup\{*\})=N^4,\qquad
                \widehat R_{U^c}(T\cup\{*\})=N^3 .                   \tag{4}
```

This includes $16$ versus $8$ at modulus two. Any preassigned i works after translating S to contain it. On the other hand if the marked coordinate and its copy lie on the same side the cut is unchanged. Otherwise interchange the two identical legs if necessary so that the copy is on the smaller side. If that side has size at most three, (1) has multiplier N for both inputs. Since the original cut ranks agree, no such cut separates them.

### 4. One copy and known symmetries

Suppose the coordinate permutations of a transitive group of signed code symmetries are known. It suffices to know one such permutation carrying each label to the marked label; the signs are irrelevant. Then the cuts of the enlarged tensor alone give every projection order: transport each desired marginal to i, use (1), and multiply along a chain from the empty set, whose order is one.

For the image of a saturated lattice $L\subseteq\mathbf Z^g$, choose an integer $H\ge1$ bounding the absolute maximal minors of a matrix of lattice basis columns and take $N=(H+1)!$. Unlike the four-point distinction, the general statement needs this divisibility condition or a suitable substitute. Saturation gives $p(E)=N^r$, determining the rank r. On any r-set S the projection order is at most $N^{r-1}$ if the determinant vanishes; otherwise it equals $N^r/|\Delta_S|$ by Smith form because all invariant factors divide N. Thus [X, §5] recovers the lattice up to coordinate signs, including at half rank. This conclusion needs no assumption about connectedness.

### 5. A query bound for the marked problem

**Algorithmic proposition.** Given the projection marginal oracle $(T,i)\mapsto p(T+i)/p(T)$, with $T+i=T\cup\{i\}$, at the modulus in §4, one can reconstruct a saturated lattice up to coordinate signs using $O(g^2)$ oracle queries. For this proposition no symmetry assumption is needed. With a single copied leg and the given transitive action, (1) implements each marginal by two enlarged cut queries, so the same bound holds in that model. The bound counts exact oracle answers. It is not a bit bound polynomial in $\log H$; even the chosen modulus can be large.

First read $p(E)$ using g marginals. The ranks zero and g are immediate. To select a row basis B greedily, extend a current independent set by one label and test whether the projection on the resulting j-set has order greater than $N^{j-1}$. This is the independence test: a dependent set has order at most $N^{j-1}$, whereas an independent one extends to an r-row basis with projection order greater than $N^{r-1}$, and each further label contributes at most N. Retain each successful projection order, so one new marginal per test suffices. We obtain also $|\Delta_B|$.

Normalize the rational basis matrix on B to the identity. The absolute entries off B are $|\Delta_{B-i+x}|/|\Delta_B|$, using zero for a vanishing numerator. Each single substitution needs just two marginals, going down and then up. Form the bipartite graph of nonzero entries with vertex parts B and its complement.

An induced cycle of length $2h$ selects h rows off B and h column labels in B. The corresponding submatrix has exactly two nonzero determinant terms, both known in absolute value. Its absolute determinant is one further maximal-minor ratio, by replacing the h labels in B by the h selected rows. Starting at the known $p(B)$, divide out h marginals and multiply by h others, going via the common part. This costs $2h$ marginals, or $4h$ cuts, not one query per minor. The sum and absolute difference of the two positive term magnitudes are distinct. Allowing for the known permutation parities, the test therefore gives the product of the **entry signs** around the cycle.

Here is a total-length bound for choosing the tests.

1. Repeatedly take a shortest cycle in the remaining graph, record it and delete one of its edges until a forest remains. The recorded cycles span the binary cycle space by successively clearing each deleted edge.
2. The four-cycles have total length $O(g^2)$. Once none remain the graph has $O(g^{3/2})$ edges: the sum of $\binom{\deg(v)}{2}$ over one part is at most $\binom g2$, so apply Cauchy–Schwarz. Until the shortest cycle exceeds $2\lceil\log_2 g\rceil+2$, subsequent total length is $O(g^{3/2}\log g)$.
3. At that point fewer than $2g$ edges remain. Otherwise repeatedly deleting vertices of degree at most two would leave a nonempty graph of minimum degree three. A breadth-first tree of depth $\lceil\log_2 g\rceil+1$ there would have no repeated vertices by the girth bound and would already exceed g vertices. The last cycles consequently have total length $O(g^2)$.
4. A recorded cycle need not be induced in the **original** graph. Split it along any original chord, recursively. The quantity length minus two is additive under each split, and terminal cycles have length at least four. The total length of the induced cycles used for this record is therefore at most twice its length. Their binary sum gives the record.

Thus all necessary cycle signs cost $O(g^2)$ marginals. Normalize entry signs along a spanning tree in each component. Every remaining sign is determined by the corresponding fundamental cycle, whose sign is recovered by multiplying the recorded tests. Switching an off-basis vertex changes a coordinate sign; switching a basis vertex is a column sign together with the corresponding basis row sign to keep the identity normalization. The residual componentwise ambiguity has no effect. Finally intersect the reconstructed rational column space with $\mathbf Z^g$.

The known action and the added coordinate are part of this query model. This is not an algorithm starting with the unmarked cuts and an unknown action.
