# Common independence and common spanning suffice for unweighted matroid intersection
## Finding an initial basis from a single prime-power cut oracle

*Research manuscript. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 两张拟阵不准分开问，只准问一个集合是否在两边都独立、是否在两边都张满，仍可用强多项式次询问求最大共同独立集。关键在于：一旦不能直接再添一个元素，两张收缩拟阵的非环支撑自动不交，原来混在一起的张满测试就在回答一张拟阵的问题。若两张拟阵互为对偶，第二块信息连问都不用另设。由此，单个素数幂模数的切秩已经足够启动剩余域上的全部秩计算；下文没有假设先看到模素数的切秩，也不把剩余秩误当作整长度。

### 1. Two joint bits

Let $M_1,M_2$ be arbitrary matroids on the same set $E$ of size $g$. They are hidden. On any subset $J$ we may ask either of the following questions, without learning which matroid is responsible for a negative answer:

* **CI:** is $J$ independent in both matroids?
* **CS:** does $J$ span both matroids?

**Theorem 1.** A maximum-cardinality common independent set can be found deterministically with $O(g^3)$ such bit queries and strongly polynomial overhead. For the special pair $M,M^*$ only CI is needed.

The last assertion follows because CS on $J$ is CI on $E\setminus J$ for that pair. No individual ranks, even the two total ranks, are input.

Our starting point is the exchange-graph approach in [Bérczi, Király, Yamaguchi and Yokoi, *Matroid Intersection under Restricted Oracles*](https://arxiv.org/pdf/2209.14516), especially Algorithms 3–4 and §5.3. They give a weighted algorithm from a rank sum, and explain how little of that oracle is needed. The change here is a simulation at **maximal** common independent sets, with immediate augmentation at every other common independent set of the current size. We include the unweighted search argument to specify the queries and their cost. We make no assertion here for arbitrary weights or for CI alone on an unrestricted pair.

### 2. Reading the union of the two active sets

Let $I$ be common independent, of size $k$. For the proof put
$$
 S_j(I)=\{x\notin I:I+x\text{ is independent in }M_j\},\qquad
 A(I)=S_1(I)\cup S_2(I).
$$
Here $I+x$ means adjoining one element, and $I-y$ means deleting one.

**Lemma 2.** For any test list $W\subseteq E\setminus I$ one can either extend $I$ directly by one element, or list $A(I)\cap W$ without distinguishing its two parts, using $O(g+|A(I)\cap W|\log(2g))$ bit queries. Use the whole complement if no list is specified.

First test CI on every $I+x$. In the absence of an extension the sets $S_1(I),S_2(I)$ are disjoint. In the two contractions by $I$ these are exactly the nonloops. On $E\setminus I$ take the direct sum of the contractions restricted to these disjoint supports, adding loops on all remaining labels. Call this single matroid $D_I$. We need no description of the supports to test spanning in it:
$$
 J\text{ spans } D_I \quad\Longleftrightarrow\quad
                   \operatorname{CS}(I\cup J)=\text{yes}.           \tag{1}
$$
Its nonloops are exactly $A(I)$. One could test each label by greedy deletion leaving it last. The following simultaneous version saves queries. By taking complements in $E\setminus I$, (1) tests independence in the dual of $D_I$. Find a basis $B$ of this dual greedily and put $U=B\cap W$. For every $z$ outside $B$ in the contraction ground set, its fundamental circuit meets a subset $S\subset U$ exactly when $(B\setminus S)+z$ is independent. Test with $S=U$. While the test is positive, bisect to locate one such circuit member, remove it from $U$ and repeat with the same $z$. There are at most $|A(I)\cap W|$ successful removals and at most $g$ final negative tests. The surviving $U$ consists exactly of the coloops of the dual in $W$: a basis element is not a coloop precisely when some outside element can replace it. So $W\setminus U=A(I)\cap W$. This proves the lemma. $\square$

In particular the rank sum at $I+x$ is $2k+1$ or $2k$ according as $x$ belongs to $A(I)$ or not, provided no direct extension was found.

### 3. Augmenting without orientations

For clarity, in the proof use the usual directed graph on $E$:
$$
 \begin{array}{ll}
 x\longrightarrow y &\text{if } I-y+x\text{ is independent in }M_2,\\
 y\longrightarrow x &\text{if } I-y+x\text{ is independent in }M_1,
 \end{array}
 \quad x\notin I,\ y\in I .
$$
If there is no path from $S_1(I)$ to $S_2(I)$, let $R$ be the set reachable from $S_1(I)$. Each outside element in $R\setminus I$ is spanned by $I\cap R$ in $M_2$: it is not a sink and all members of $I$ in its fundamental circuit are reachable. Likewise $I\setminus R$ spans $E\setminus R$ in $M_1$. Any common independent set has size at most the sum of these two ranks, namely $k$. Otherwise a shortest source-to-sink path has no other member of $A(I)$ in its interior.

Run Lemma 2 first and stop the current stage on **any** direct extension, here or later. Run one breadth-first search with **all** $s\in A(I)$ starting on level zero. The two kinds of roots are not distinguished. Internally use only vertices of $I$ and
$$
                            Z=E\setminus(I\cup A(I)).
$$
For each discovered vertex $w$ retain a shortest path $P_w$ so far and put $K_w=I\triangle V(P_w)$, toggling its vertices. In particular $K_s=I+s$. The following tests concern only undiscovered vertices.

1. From $x=s$ or $x\in Z$ test $y\in I$ by CI on $K_x-y$.
2. From $y\in I$ run Lemma 2 on $K_y$ with test list the undiscovered vertices of $Z$. Unless it gives an extension, test $x\in Z$ by $x\in A(K_y)$.

A positive test discovers the target and appends it to that path; retain the first path to each label. After completing each new level test **every** pair $u,v$ on the preceding and new levels for the following condition:
$$
      I\triangle (V(P_u)\cup V(P_v))
       \text{ has size }k+1\text{ and is common independent}.        \tag{2}
$$
There is no requirement that the search actually used an arrow between $u,v$. A positive answer already gives an augmentation. If all levels end without augmentation, return $I$.

To verify the tests, orient each path according to its root $s$ by naming the two matroids along this path only so that $s\in S_1(I)$; exchanging their names reverses the graph. Inductively each $K_y$ at an inside vertex is common independent of size $k$, and each $K_x$ at an outside vertex is independent in $M_1$ of size $k+1$. This holds initially at $s$.

For the first test, $K_x-x$ is a basis of the flat spanned by $I$ in $M_2$. Indeed it is $I$ or the previous common independent set, and all outside labels used so far belong to that flat. For an undiscovered $y\in I$, each earlier outside vertex on the path had no arrow to $y$, or $y$ would already have been discovered. It therefore lies in the $M_2$-closure of $I-y$. It follows that $(K_x-x)-y$ spans the very same hyperplane in the flat as $I-y$, by independence and size. The CI test, for which $M_1$-independence is automatic, is precisely the original arrow test into $y$.

For the second test, $K_y$ spans the same flat as $I$ in $M_2$. Thus an $x\in Z$ can extend $K_y$ on at most the $M_1$ side. Let $Y=I\cap V(P_y)$. All earlier inside vertices on the path have already been processed. As $x$ is undiscovered, its fundamental circuit over $I$ in $M_1$ avoids $Y\setminus\{y\}$. This circuit contains $y$ exactly when $x$ is not spanned by $I\setminus Y$. Now let $u$ immediately precede $y$. The set
$$
                   (K_y-s)+y=K_u-s
$$
is an $M_1$-basis of the closure of $I$, by the inductive independence at $u$ and the fact that all its outside elements after removing $s$ are in $Z$. It contains $(I\setminus Y)+y$, hence contains all old circuit members other than $x$. Thus the same circuit witnesses whether $y$ is needed in this basis. Adjoining $s$, which is outside the flat, cannot affect that test. This proves that the second test too is exactly the original arrow test, and verifies the inductive independence at the next outside vertex.

The two local verifications use only the earlier vertices on the retained path and the fact that every earlier such vertex tested each still undiscovered target. They hold inductively even if paths of opposite orientation could have discovered the same label. It remains to show that retaining only one path cannot miss all augmentations.

Suppose the shortest source-to-sink length is $2D>0$. Consider the true distances from sources in the original graph and from sinks in the reversed graph, in both cases using only $I\cup Z$ after the start. Strictly below level $D$ a vertex cannot be reachable within that many steps from both sides: concatenation would give a shorter augmenting walk. Hence the search finds the levels up through $D$ according to the smaller of the two distances, with the correct, though hidden, orientation strictly below $D$. This follows by induction: every shortest prefix up to the previous level has its unique side there, and all its outgoing tests against undiscovered vertices are correct. On a shortest augmenting path the middle vertex $v$ has distance $D$ on both sides, and its two neighbours have distance $D-1$ on their respective sides. Whichever side first discovered $v$, take $u$ to be the neighbour on the opposite side. The two retained paths joined along their actual middle edge give a directed augmenting walk of length $2D$ and therefore a simple shortest augmenting path.

For completeness, toggling a shortest path $x_0,y_1,x_1,\ldots,y_D,x_D$ works. In $M_1$ start with $I+x_0$ and replace $y_j$ by $x_j$ in increasing order. Each $x_j$, $j\ge1$, has a fundamental circuit over $I$ containing $y_j$ and avoiding all earlier $y_i$, since an earlier arrow would shorten the path. That circuit therefore remains valid at this exchange. In $M_2$ do the reverse starting from $I+x_D$. Thus (2) accepts at the latest on level $D$.

Each of at most $g+1$ stages has at most $g$ applications of Lemma 2 inside the search, plus $O(g^2)$ single CI tests, including all pairs in (2). Within one search the output sizes of the lemma sum to at most $g$, since each returned label is newly discovered (a direct extension terminates the stage). Thus a search needs $O(g^2)$ queries. The initial full-list application at each stage needs $O(g\log(2g))$. This gives $O(g^3)$ queries, proving Theorem 1. $\square$

### 4. Consequence for a prime-power cut

Let $O=\mathbf Z/\ell^e$, $\ell$ prime, $e\ge1$, and let hidden rows indexed by $E$ generate $V=O^r$. Set
$$
 P_J=\sum_{i\in J}Oa_i,\quad
 v(J)=\log_\ell|V/P_J|,\quad
 F(J)=v(J)+v(E\setminus J),\quad
 c(J)=er-F(J).
$$
The input is just $e$ and the cut function $c$. In the unfiltered image-code model, $c(J)$ is the $\ell$-valuation of the ordinary labelled cut rank, by [the strict half-rank exchange lemma, §2](the-strict-half-rank-exchange-lemma.md); the same applies if $\ell^e$ is an exact prime-power factor of a larger modulus.

Write $M$ for the residue row matroid and $m$ for its rank function. Assume
$$
   1\le r<g/2,\qquad
   2m(D)>|D|-(g-2r)\qquad (D\subsetneq E).                         \tag{3}
$$
This holds in particular if the residue row matroid is transitive, since averaging a basis gives $m(D)\ge r|D|/g$.

**Theorem 3.** Using $O(g^3)$ cuts one can learn $r$ and find an $O$-basis of rows whose complement also spans $V$. Using $O(g^5)$ cuts one can compute $m(J)$ for an arbitrary target $J$. No separate cut oracle modulo $\ell$ is required. Moreover all target sizes in [Recovering a projection from cuts](recovering-projections-by-residue-defect.md) now have the bound
$$
 g^{O(1+\min\{k(J),k(E\setminus J)\})},\qquad
 k(J)=\min(r,|J|)-m(J)
$$
for recovering $v(J)$, without a supplied starting basis. This last exponent still depends on the defect.

Indeed $c(J)=\log_\ell|P_J|-v(E\setminus J)\le e|J|$, and
$$
                 \operatorname{CI}_{M,M^*}(J)
                 \quad\Longleftrightarrow\quad c(J)=e|J|.            \tag{4}
$$
Equality requires the rows on $J$ to generate a copy of $O^{|J|}$ by an injective map into $V$, equivalently to be independent on reduction: a nonzero dependence on reduction lifts, after multiplication by $\ell^{e-1}$, to a nonzero kernel element, and independent reductions give a unit minor. Equality also requires the complementary rows to span, equivalently to span on reduction. The latter is independence of $J$ in the dual. Thus (4) needs no knowledge of $r$.

Theorem 1 finds a largest such set. Its size is $r$, since the matroid intersection minimum is
$$
        \min_{D\subseteq E}\{2m(D)+g-|D|-r\}=r
$$
by (3) and equality at $E$. Alternatively the tight partition constructed in §3 proves the same minimum. A unit basis is therefore available. Now apply [Computing ranks from a connectivity oracle, Theorem 2](computing-ranks-from-connectivity.md) and then the projection result cited above, using $F(J)=er-c(J)$ to pass to the complement if useful. $\square$

The initialization uses only the extremal bit (4). Later chart queries in general use the full cut values. In particular (4) is not being asserted to determine all the Smith exponents.
