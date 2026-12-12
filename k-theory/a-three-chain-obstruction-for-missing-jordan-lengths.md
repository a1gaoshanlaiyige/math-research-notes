# A three-chain obstruction for missing Jordan lengths

> **导读**　保留的 Jordan 块长在数轴上留下若干空档。中心的空档和两边的空档代价一样吗？并不一样。第一阶到达最优值时，中心只要留得出一个允许的点；在每一侧，能否两次跨过同一空档才是另一道关卡。本文给出最大缝宽不超过总长三分之一时的完整判据。
>
> 证明的关键是一个只含四个零一指标的三余循环。它有两种解释：一个乘积在相反的两段都越界，或者在没有截断的路径代数中，一条有标记的弧绕过了切口。第二种解释证明它不为零，第一种解释说明为什么移去内点会把它变成余边界。本文为未经同行评议的研究稿。

## 1. The complete test through one third

Keep the conventions of [G: *Which Jordan lengths see the first nonzero Witt trace?*](jordan-gaps-and-the-first-nonzero-witt-trace.md) and [R: *The exact radical depth of a nilpotent Witt trace*](exact-radical-depth-of-a-nilpotent-witt-trace.md). In particular, $k$ has prime characteristic $p$, $12\le H<p$, and

```math
p=aH+b,\qquad 0<b<H .
```

For a symmetric set $C\subseteq\{1,\ldots,H-1\}$ of permitted Jordan lengths (reflection about $H/2$), let $\lambda_C$ be the least $l$ such that

```math
X^H=0,\qquad
        S(X)=\big(\operatorname{tr}(X^p)-(\operatorname{tr}X)^p\big)/p
                    \ne0
```

over a commutative local Artin $k$-algebra with residue field $k$ and radical of zero $(l+1)$-st power. The matrix has arbitrary size, the lengths are imposed on its residue matrix, and the polynomial is evaluated after integral division. Use infinity if necessary.

The gaps are the open intervals between consecutive points in $C\cup\{0,H\}$. Write $w_0$ for the width of the gap containing $H/2$, zero if there is none, $w_1$ for the maximum width of the **other** gaps, and $g=\max(w_0,w_1)$. Use zero for an empty maximum.

**Theorem.** For $3g\le H$, the answer is

```math
\lambda_C=\begin{cases}
 3a+1 &\text{if } 2b+w_0\le H\text{ and } b+2w_1\le H,\\
 3a+3 &\text{if } b+g>H,\\
 3a+2 &\text{otherwise}.
 \end{cases}                                                      \tag{1}
```

The first row is necessary for $\lambda_C=3a+1$ without any gap hypothesis. In the displayed range the example can use $\lambda_C$ blocks at each retained length over the prime field.

For example take $p=17,\ H=12$. Both $\{4,6,8\}$ and $\{3,6,9\}$ have the midpoint. In the first set the end gaps have width four, exceeding $7/2$; the first nonzero order is five. In the second it is four. The effect can come from internal gaps: at $p=23,\ H=16$ take $\{2,7,9,14\}$. The gap from 2 to 7, not either end gap, exceeds $9/2$; the first order is again five.

The case $2b>H$ is [G, Theorem A]. Equality $2b=H$ is impossible by primality here. Below set $2b<H$ and $t=H-b$, so $H/2<t<H$. We will use a chain calculation valid in every characteristic for all such integer $t$.

## 2. A four-indicator formula on the full line

Use the stable endomorphism algebra $\Pi$ in [G, §2]. Its monomials $x:i\leftarrow j$ have counts $u,v\ge0$ with

```math
v-u=j-i,\qquad u<i,\qquad v<H-i.
```

Counts add on products, which are zero when an upper bound fails. The degree is $u+v$. Work with relative Hochschild chains over the vertex algebra. An ordinary cyclically composable chain $(x_0;x_1,\ldots,x_n)$ of degree $2t$ has both total counts equal to $t$. The Hochschild boundary merges consecutive entries, including the pair $x_n,x_0$ in that order with sign $(-1)^n$.

For a segment $A$ in a cyclic string, compute its counts by addition **without** the upper bounds. If its outer vertices are $i\leftarrow j$, write

```math
P_A=\mathbf1_{u_A\ge i}=\mathbf1_{v_A\ge j},\qquad
 Q_A=\mathbf1_{v_A\ge H-i}=\mathbf1_{u_A\ge H-j}.
```

Indices in a subscript name the segment, so $P_{30}$ on a four-slot chain refers to the wrap-around pair.

**Lemma.** In degree $2t$, the space $HH_3(\Pi)$ is one-dimensional. The following functional on monomial chains, extended linearly, is a nonzero detector:

```math
\chi=P_{30}P_{12}-P_{01}P_{23}.                \tag{2}
```

For the upper bound, cap with the three-step extension of [R, §8]. This embeds the space into $HH_0(\Pi;\Pi_\Omega)_{2t-H}$, as in [G, §3]. Here $\Omega$ reflects the vertices and interchanges the two counts, and the right action is twisted. The basis slots before passing to that quotient run from $i=b$ to $i=t$, with counts $(i-b,t-i)$ in $i\leftarrow H-i$. The twisted commutators identify successive slots. Indeed compose the arrow $i\leftarrow i+1$ of counts $(0,1)$ with the path $i+1\leftarrow H-i$ of counts $(i-b,t-i-1)$, then move the arrow to the other side with reflection. This proves dimension at most one.

For the lower bound, let $\widetilde\Pi$ have the same vertices and counts but omit both upper bounds. Multiplication always adds counts on matching paths. In total degree $2t$ call its chain complex $U$. Let $P,Q$ be the subcomplexes spanned by tuples in which some **single slot** has the corresponding failure. Each failure persists on extending its segment in either direction, by the two descriptions above. Thus the complexes are well defined, and

```math
C_\bullet(\Pi)_{2t}=U/(P+Q).                 \tag{3}
```

In an element of the common monomial basis of $P\cap Q$, the failures must occur in one and the same slot, and that slot is unique. Indeed if a $P$-slot ending at vertex $j$ is followed, possibly after some intervening slots, by a different $Q$-slot starting at vertex $i'$, the down counts spent on that arc are at least $j+(i'-j)+(H-i')=H$. We read the list in product order, so the end of $i\leftarrow j$ in this description is $j$. This contradicts $t<H$.

On one-chains of $P\cap Q$ define $w(x_0;x_1)=P_1$. This is a cocycle: in a two-chain the unique common failure is either in slot zero or in the combined segment 12, not both. Extend it to $P$ by the same rule. Its differential there has value $P_1+P_2-P_{12}$, so it extends by zero on $Q$ to a cocycle of $P+Q$. Extend the latter by zero on tuples with no failing slots, giving a two-cochain $c$ on $U$. Its differential descends to (3). For a tuple of four good slots only the two outside mergers contribute: merging 01 gives $-P_{01}P_{23}$, merging 30 gives $P_{30}P_{12}$ after the sign. This is (2).

## 3. Why the cocycle is nonzero

We spell out the two lifts, including the case $2t-H=1$. Write $z_i$ for the loop with counts $(1,1)$ at $i$ in $\widetilde\Pi$; their sum $z$ is central. For adjacent vertices let $d_i:i\leftarrow i+1$ have counts $(0,1)$ and $a_i:i+1\leftarrow i$ counts $(1,0)$. In $P\cap Q$ take

```math
\begin{split}
 \gamma={}&(1_b;z_b^t)\\
       &-t\big((z^{t-1}d_b;a_b)+(z^{t-1}a_b;d_b)\big).
 \end{split}                                                       \tag{4}
```

Here $1_b$ is the idempotent. Each tuple has the required common failure because $t-1\ge b$. The last two have opposite boundaries and $w(\gamma)=1$.

The class of (4) in each of $P,Q$ is zero. In $P$, the sum in parentheses is homologous to $(z_b^{t-1};z_b)$ by taking the boundary of $(z_b^{t-1};d_b,a_b)$. In $Q$ it is homologous to $(z_{b+1}^{t-1};z_{b+1})$ using the reverse order based at $b+1$.

Here are the needed moves for these loops. For two composable factors $x,y$ closing up, the boundaries of $(1;x,y)$ and $(1;y,x)$ identify $(1;xy)$ and $(1;yx)$. Also the boundary of

```math
(x;y,z)-(x;z,y)
```

identifies $(xy;z)$ and $(yx;z)$, using the appropriate component of the central loop in each position. Both moves stay in the desired subcomplex if one of $x,y$ fails there. Thus in $P$ the two loops move down to vertex 1. Across the edge $i,i+1,\ i<b$, use $x=z^{t-1}d_i$ in the first move, $x=z^{t-2}d_i$ in the second, and $y=a_i$. Both choices of $x$ have $P$-failure. In $Q$ move the first loop up from $b$, the second up from $b+1$, to vertex $H-1$, using $x=z^{t-1}a_i$ and $x=z^{t-2}a_i$, respectively, with $y=d_i$. The bounds $i\ge b$ and $i\ge b+1$, respectively, ensure $Q$-failure. At the relevant end vertex every positive power of $z$ fails, so the usual expansion

```math
(1;z^t)\sim t(z^{t-1};z)
```

by the Hochschild boundary stays in the subcomplex. This proves the assertion.

Finally $H_2(U)=0$. The algebra $\widetilde\Pi$ has the doubled-line presentation with just the **interior** backtrack relations. Indeed orient the relations by lowering an interior peak, that is, replacing an up-down pair by the down-up pair with the same endpoints when the latter exists. This terminates with no overlaps. A reduced path descends then ascends, except that at the bottom it may repeat the forced two-step bounce; its starting point and counts determine it. This proves the presentation. The beginning of a relative bimodule resolution is the one of [R, §8] through the relation term, omitting the two endpoint relations. Exactness up to the arrow term is the presentation of relative differentials; any further projective resolution of the kernel can be used. With Hochschild coefficients the relation term in degree $2t$ has one loop $z_i^{t-1}$ at each interior vertex. The derivative of a backtrack at a vertex gives the two oriented edge terms, both nonzero; the contributions from the two ends of a given edge have opposite signs and the same remaining monomial. Thus a kernel would have equal coefficients along the line and zero at the missing end terms. This proves the vanishing.

Choose two-chains $b_P,b_Q$ in $P,Q$ respectively with boundary (4). Then $b_P-b_Q$ bounds in $U$. A filling projects to a cycle in (3); evaluating (2) on it gives $c(b_P-b_Q)=w(\gamma)=1$. This proves the lemma.

## 4. The obstruction from an internal gap

Suppose a noncentral gap has width $w>t/2$. By symmetry we may take one in the lower half; write its endpoints $u<v\le H/2$. On the unrestricted complex of §2 restricted to vertices in $C$, mark vertices $\le u$ low and vertices $\ge v$ high. We have

```math
u<H/2-t/2=b/2.
```

A cyclic string cannot alternate four times between low and high: the two transitions in one direction alone would cost $2w>t$ steps of one kind. If both types occur, they therefore form one run each. No $P$-failure between two high vertices is then possible, since that one slot costs at least $v$ up steps, while the transition from high to low costs at least $w$ more. There is no $Q$-failure at all in such a mixed tuple: if a slot $i\leftarrow j$ had such failure, it would spend at least $H-j$ up steps. Continuing around the string to any low vertex $r\le u$ costs at least $j-r$ more, for a total at least $H-u>t$. A low-only tuple has no $Q$-failure either. A high-only tuple can have at most one $P$-failure.

On this unrestricted corner define

```math
f(x_0;x_1)=P_1\mathbf1_{\text{some vertex low}},\qquad
 \kappa(x_0;x_1,x_2)=\mathbf1_{\text{high, low, high}}.
```

The three vertices for the second test are in simplicial order: the left indices of $x_1,x_2,x_0$, in that order. The four faces of a three-chain delete in order one of the four corresponding vertices. The alternating sum of $\kappa$ on those faces is zero except possibly for strict alternation around the four vertices, already excluded. Hence $\delta\kappa=0$.

We claim that $c-\delta f+\kappa$ vanishes on the restricted $P+Q$. For low-only tuples this is the definition of $c$; for high-only tuples $c=0$, since if the failing slot is a $P$-slot, a disjoint $P$-failure even on the remaining combined pair would spend at least $2v>t$ up steps. On a mixed failing tuple $c$ is the differential of $P_1$. Its difference from $\delta f$ comes only from faces losing the last low vertex. When that vertex is at the start or end of the simplicial list, the surviving bar slot is high-to-high and cannot fail. When it is in the middle, the face has sign minus; the two slots meeting it contain the failure and their merged slot has $P$-failure. Thus the difference is exactly $-\kappa$. This proves the claim.

It follows that (2) is a coboundary on chains of the genuine corner $A=e\Pi e$, with $e=\sum_{i\in C}e_i$. In particular

```math
HH_3(A)_{2t}\longrightarrow HH_3(\Pi)_{2t}
                              \quad\text{is zero}.               \tag{5}
```

This includes gaps with $u=0$; then every vertex is high and the formula (2) already vanishes identically.

Now if $\lambda_C=3a+1$, [G, (4)] gives a nonzero image in full twisted Hochschild homology. Cap $a-1$ times as in [G, §3]. The resulting degree is three, the twist is trivial and the path degree is $2t$. The cap operations preserve the retained vertices and are injective in the required degrees. So the image in (5) must be nonzero. This proves $2w_1\le t$. The central inequality $w_0\le H-2b$ is the first necessity in [G, (1)]. No gap bound has been used for necessity.

## 5. Sufficiency

Assume $3g\le H$ and the two inequalities in the first row of (1). By [G, §§2, 5], the only alternative to $3a+1$ is $l=3a+2$. In that case put

```math
D'=lH-2p=(a+1)H+H-2b .
```

The hyper-Tor argument [G, (12)–(13)] requires some indices

```math
3m+r+\nu=l-1,\qquad 0\le r\le2,\qquad
  D'\le(m+1)H-2+r+\nu w,                                       \tag{6}
```

where for $\nu>0$ one necessarily uses a missing vertex $i$ in a gap of width $w$. Indeed (10) of [G] takes successive syzygies **within the same gap**, so (9) there uses $w$ rather than the maximum. For $\nu=0$ just use $g$.

Write $j=a-m\ge0$; then $r+\nu=3j+1$. If $r\ge1$, then $r+\nu g\le jH+1$ since $g\ge1$ and $3g\le H$, which is insufficient. Thus $r=0,\ \nu=3j+1$. For $j=0$ the more precise bound [G, (11)] applies because both relevant vertices coincide, giving $D'\le(a+1)H-2+w_0$, impossible. For $j\ge1$, (6) requires

```math
H-2b+2\le(3j+1)w-jH .
```

If it is the central gap, the right side is at most $w_0$, too small. Otherwise it is at most $4w-H\le 2t-H=H-2b$, again too small. This excludes $3a+2$. Together with necessity and [G] for the other residue range this proves (1), including the stated multiplicities.

The detector (2) is a calculation on the full line. Nothing here asserts that all Hochschild classes of a corner are visible there, or that the same first-order condition determines the depth when $3g>H$.
