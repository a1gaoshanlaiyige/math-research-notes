# Simple connectivity strictly before all triangular discs

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 每个三角圈都能填上，仍不代表每个三角圈都能围出一张嵌入盘。这里给出随机二维复形里两个事件实际分开的概率区间。我们用的盘允许相隔很远的顶点重名，却不许边重名。这样，给盘的内部顶点贴标签时不用支付全体名字互异的代价。只算平均数还不够：在一张大盘上会有许多廉价的小块替换，造成严重重复。把允许这些替换的盘筛掉，再沿两盘的公共三角形与其余三角形之间的界面计数，二阶矩就能闭合。最后用一条独立的放大引理，把固定三角圈高概率可缩变成所有三角圈同时可缩。

## 1. The two events

Let $Y=Y_2(n,p)$ have the complete graph on $[n]$ and independent triangular faces with probability $p$. Write
$$
 \Gamma=256/27,\qquad c_*=\Gamma^{-1/2},\qquad
 B=\frac{295}{729}c_*,\qquad
 L=\log n,\qquad x_n=\sqrt n\log(\Gamma np^2).
$$

**Theorem 1.** If $\liminf x_n>B$, then $Y$ is simply connected with probability tending to one. If in addition
$$
                       \limsup\frac{x_n}{\sqrt L}<\sqrt{5/2},
$$
then with probability tending to one a $1-o(1)$ fraction of the triangular circuits have **no embedded triangulated disc** in $Y$.

In particular the conditions hold for every fixed $x_n=x>B$. In the random process giving independent continuous uniform birth times to all triples, with probability tending to one simple connectivity occurs strictly before every triangular circuit bounds an embedded disc. This is a one-sided bound on the simple-connectivity window, **not** a determination of its centre. [Luria–Peled][LP] proved the leading threshold $c_*/\sqrt n$ for the embedded-disc event and the supercritical bound for simple connectivity. The companion [S] gives the subcritical fundamental-group bound at that same leading threshold.

The second assertion needs only a first moment. In fact at a prescribed ordered outer triangle the number of triangulated discs with $k$ internal vertices, internal labels not yet assigned, is
$$
 a_k=\frac{6(4k+1)!}{k!(3k+3)!},\qquad
 b_k=\Gamma^{-k}a_k\asymp(k+1)^{-5/2}.                              \tag{1}
$$
This is Tutte's count as in [LP, Theorem 2.1][LP]. The expected number of embedded discs there is at most
$$
 p\sum_{k\ge0} b_k
             \exp\left(x_n k/\sqrt n-k^2/(2n)\right)
$$
by the falling factorial for the labels. Up to $\sqrt n$ this is $n^{-1/2+o(1)}$; above $\sqrt n$ the upper bound is $O(n^{-5/4}\exp(x_n^2/2))$ by completing the square. Both are $o(1)$ in the indicated simultaneous range. Apply Markov's inequality to the fraction of boundaries covered. The stronger Poisson law for the disc event in [D] is not required here.

For simple connectivity it suffices by monotonicity to take $x_n=x>B$ fixed. From now on choose a fixed positive real $A$ with
$$
                     A(x-B)>7/4,\qquad
               k=\lfloor A\sqrt n L\rfloor,\qquad J=\lceil L^4\rceil . \tag{2}
$$
The test diagrams will all have this one size. Throughout, implicit constants may depend on $A,x$. Section 2 works more generally. We use the elementary disc facts and local estimates of [D, §§2–5], giving the details that change for repeated names and for the larger size (2).

## 2. From a random triangle to every triangle

Here the coefficient group can be arbitrary and need not be fixed in advance.

**Lemma 2.** Suppose $p\ge c_0/\sqrt n$ with $c_0>0$ fixed. With probability tending to one, the following is true for every assignment of group elements $g_{ij}=g_{ji}^{-1}$ to the oriented edges, satisfying $g_{ij}g_{jk}g_{ki}=1$ on the present faces. If all but at most $10^{-4}\binom n3$ triples have product one, then **all** do.

**Proof.** We first give two properties of the random faces. They hold simultaneously with probability tending to one.

* For every $H\subset[n]$ of size at most $n/10$ and every graph $Q$ on the complement of maximum degree at most $n/4$ with at least $C\sqrt n$ edges, some present face off $H$ has exactly one edge in $Q$. Indeed there are at least $(n/3)|Q|$ eligible triples, using each edge and avoiding both its endpoint neighbourhoods. The failure probabilities sum to at most
$$
             2^n\sum_{m\ge C\sqrt n} n^{2m}e^{-c_0m\sqrt n/3}=o(1)
$$
for large fixed $C$.
* For each vertex $i$ and disjoint subsets $U,V$ of its other vertices, both of size at least $n/20$, there are more than $C\sqrt n$ faces meeting $i,U,V$. This follows by a binomial lower tail with mean at least $c_0n^{3/2}/400$ and a union bound over at most $n3^n$ choices.

The gauge changes $g_{ij}\mapsto a_i g_{ij}a_j^{-1}$ preserve good triples. Choose a vertex through at most $10^{-4}\binom{n-1}2$ bad triples, and trivialize its star by such a change. There are now at most that many nonidentity edges. Minimize the number of nonidentity edges over all gauges. At each vertex the identity is a most frequent outgoing value, since a change there alone can make any value the identity.

Let $H$ consist of the vertices with at least $n/4$ nonidentity edges. The bound on the total gives $|H|<n/10$. Among vertices off $H$ the graph of nonidentity edges has fewer than $C\sqrt n$ edges by the first property. If $i\in H$, partition the vertices off $H$ by the outgoing value at $i$. Each class has size at most $3n/4$, so two disjoint unions of classes each have size at least $n/20$: take one such class if available and its complement, or accumulate classes up to that lower bound. Every present face from $i$ across the two unions forces a nonidentity edge off $H$, contradicting the second property. Thus $H$ is empty.

For $H$ empty the same first property can be sharpened to exclude **even one** nonidentity edge: omit $2^n$ and start the sum at $m=1$. Include this event of probability tending to one as well. This proves the lemma. $\square$

Use paths from a fixed basepoint to each vertex, and label an edge by the loop obtained by inserting it between the path to its initial vertex and the reverse path from its terminal vertex, in $\pi_1Y$. A triple is good exactly when its boundary is null. If any one prescribed boundary is null with probability $1-o(1)$, exchangeability and Markov's inequality put us in Lemma 2 with probability $1-o(1)$. All triangular circuits then contract, which suffices by the complete graph. In particular for Theorem 1 we need only a second moment at **one** fixed boundary, not a polynomially small tail for its failure.

## 3. Test diagrams, and the price of local changes

Cap an abstract triangulated disc of size $k$ by the outer face. This gives a simple triangulated sphere with a marked ordered face, called the cap. Give the outer vertices a prescribed ordered triple of distinct labels. Give the other vertices labels from $[n]$ with repetition allowed. Impose these conditions:

1. All edges have different endpoints in labels, and no two edges have the same unordered label pair. No outer label is repeated. Each other label occurs at most twice, and at most $J$ labels are repeated.
2. The sphere has maximum degree at most $L^2$. Every proper triangular cell has size at most $k^{4/5}$. Here a cell is the side away from the cap of any three-cycle except the outer circuit; size counts internal vertices. There are at most $k/L^2$ cells of size greater than $J$.
3. Every simple cycle of length at most $\sqrt L$ has one side with at most $10k^{4/5}$ faces. At most $k^{1/10}$ simple four-cycles have their smaller side containing the cap.

In particular the $2k+1$ triangles different from the cap require distinct random faces, none equal to the cap. Indeed a second copy would use the very same three edges. The set of required faces determines the diagram: add the cap, then at each label take the disjoint union of the cycles in its link, making one vertex for each cycle. These cycles are precisely the links of the original occurrences, since the incident edge labels do not repeat. This also handles the ordered outer boundary. There are no nontrivial automorphisms fixing that boundary pointwise. An occurrence gives a simplicial map of the original disc, so contracts the fixed triangular circuit.

Under the uniform shape law (1) with independent uniform interior labels the proportion meeting the conditions above is $27/64+o(1)$. We include the verification.

* By [D, §3], the proportion with all proper cells of size at most $k^{4/5}$ is $27/64+o(1)$. This is a shape calculation alone: deleting the first outer frame with one hole of size greater than $k/2$ gives the complementary limiting proportion $37/64$ by (7)–(8) there. The mean number of cells of size $j$ is
$$
               (2(k-j)+1)a_{k-j}a_j/a_k\qquad (0\le j<k),             \tag{3}
$$
by contraction. Thus the mean in $k^{4/5}<j\le k/2$ is $O(k^{-1/5})$, and in $J<j\le k/2$ it is $O(kJ^{-3/2})$. Apply Markov. The degree condition fails with probability $o(1)$ by [Angel–Schramm, Lemma 4.1][AS] and degree bias at a root, as in [D].
* At prescribed boundary length $d$, an ordered-boundary disc with $s$ internal vertices has at most $C^d\Gamma^s(s+1)^{-5/2}$ possible shapes. Add a private cone on the boundary, marking at its first side, and apply (1). Split a capped sphere at a simple $d$-cycle; there are $s,t$ internal vertices on its sides with $s+t=k+3-d$. Marking the original cap costs $O(k)$ choices. Thus the probability of such a cycle with both sides larger than $10k^{4/5}$ faces is at most
$$
         C^d k\sum_{s\ge k^{4/5}}(s+1)^{-5/2}=C^d O(k^{-1/5}),
$$
using $s\le t$ and $d\le\sqrt L$. Sum over $d$. For the extra four-cycle condition mark the cap in the smaller side, replacing the initial $O(k)$ by $O(s+1)$ and summing from $s=0$. This gives bounded expectation, proving condition 3 by Markov.
* Repeated outer labels and triple coincidences have probabilities $O(k/n+k^3/n^2)=o(1)$; the mean number of equal pairs is $O(k^2/n)=O(L^2)$. Under the degree condition, the probability of a repeated endpoint or a repeated unordered edge pair is $O(kL^2/n+k^2/n^2)=o(1)$, separating adjacent and disjoint pairs of edges.

Independently assign each label a uniform real cost in $[0,1]$. Compare disc fillings of a triangular cell first by size, then by the sum of internal costs, the smaller being preferred. We may exclude ties for distinct multisets of labels of the same size: almost surely there are none. At a test diagram $D$ consider the following **alternatives**, not requiring any that involve repeated names:

* the old cell has size $1\le j\le J$;
* replace it by any cheaper disc with distinct internal labels, all outside the labels of $D$.

All required faces of an alternative are outside the required set of $D$. For a positive new size each face uses a new label, and for size zero the boundary triangle of the old positive cell is absent by edge injectivity. The cost $C_D$ of the list is the sum of its occurrence probabilities $p^{2i+1}$, with $i$ the new size. There is no requirement that the replacement itself produce another test diagram.

**Lemma 3.** We can fix the label costs so that there is a family $\mathcal D$ of diagrams meeting conditions 1–3 with
$$
 \begin{split}
 |\mathcal D|&=(27/64+o(1))a_k n^k,\\
 C_D&=Bk/\sqrt n+o(1)\qquad (D\in\mathcal D)
 \end{split}                                                        \tag{4}
$$
uniformly. For every such diagram, conditional on its occurrence, the probability that none of its alternatives occurs is $\exp(-Bk/\sqrt n+o(1))$.

**Proof.** We detail the modifications of [D, §5]. For each old cell $T$ of size $j\le J$ let $U_T$ be the chance that $j$ new independent uniform costs sum to less than the old internal cost. First use independent costs at all vertex positions. Then $\mathbb E U_T=1/2$, and for cells with disjoint interiors these variables are independent conditional on shape. Put
$$
 H_D=\sum_{j=1}^J\ \sum_{|T|=j}
             \left(\sum_{0\le i<j} b_i +b_j U_T\right).
$$
Formula (3) gives
$$
 \mathbb E H_D
   =k\left(\Big(\sum_{j\ge0} b_j\Big)^2-1\right)
          +O(kJ^{-3/2}+J)
   = k(295/729)+O(kJ^{-3/2}+J),                                    \tag{5}
$$
since $\sum b_j=32/27$ by [D, (5)]. Its variance is $k L^{O(1)}$: for distinct cells with disjoint interiors the ordered joint count in (3) becomes
$$
   (2(k-j-j')+1)\,2(k-j-j')\,a_{k-j-j'}a_j a_{j'}/a_k,
$$
differing from the product of the corresponding means by $O(k(J+1)b_j b_{j'})$ by (1) and Stirling. Equal or nested pairs number $O(kJ)$ by the linear bound for the number of triangles in a planar graph, also inside every small cell. Cell interiors are disjoint or nested by planarity.

Now give equal names equal costs, by coupling at one occurrence and altering the other. On condition 1 this changes at most $J^2$ summands up to a constant: a vertex is internal to at most $J$ cells of positive size at most $J$, since those cells form a strict chain. This uses condition 1 only as a restriction on the allowed error, not as a new law for the independent costs.

With $v_D$ distinct labels in $D$, the total weight at a new size $i\le J$ before cost comparisons is
$$
        a_i(n-v_D)_i p^{2i+1}=p b_i(1+O(n^{-1/3})).
$$
On equal sizes the actual fraction preferred, over all fresh distinct labels, differs from $U_T$ by a centred error of conditional variance $O(J^2/(n-v_D))$, since two disjoint fresh tuples use independent costs. By Cauchy–Schwarz the second moment of the aggregate cost error is $O(p^2 k^2 J^2/n)=o(L^{-2})$. Equations (2), (5), and Chebyshev show that the cost in (4) is within $O(L^{-1})$ of its stated main term except on a fraction $o(1)$ of the joint choices satisfying 1–3. Fix suitable label costs by averaging.

For the avoidance assertion, Harris's inequality gives the lower bound $\exp(-C_D/(1-p))$. For the upper bound, the sum of joint probabilities of distinct alternatives sharing a face is $n^{-1/2+o(1)}$. Here and later this estimate also holds for any sublists with all internal labels fresh outside a common forbidden label set containing all the boundaries, with at most $O(k)$ distinct boundaries and one list per boundary. Indeed, for $s'>0$ shared faces and $t'$ shared internal vertices put $d=t'-s'/2$. For a common boundary $d\ge0$ and for different boundaries $d\ge1/2$ by [D, (18)]. The proof uses the missing part of a disc with its outer boundary retained; equality $d=0$ would cut out a single triangle, leaving faces on at least two outer edges, impossible for distinct boundaries under freshness. The uniform shape count [W, Lemma 4] applied to these two discs, prescribing their boundary labels, gives at most
$$
                         L^{O(1+d)}n^{-1-d}
$$
per boundary pair and deficit, exactly as in [D, §5]; their sizes are at most $J$ and $(\sqrt{\Gamma n}\,p)^{O(J)}=O(1)$. Sum over $O(k)$ equal and $O(k^2)$ distinct boundary pairs. Distinct cells in a given diagram have different boundary label triples by edge injectivity. The ordered probability bound [D, (2)], or Janson's inequality, bounds avoidance above by $\exp(-C_D+n^{-1/2+o(1)})$. This proves the lemma. $\square$

Write $I_D$ for occurrence of the required triangles of $D$ with no alternative present. By (4),
$$
 \begin{split}
  M&=a_k n^k p^{2k+1}=n^{Ax-7/4+o(1)},\\
  Z&=\sum_{D\in\mathcal D} I_D,\qquad
  \mathbb E Z=(27/64+o(1))M e^{-Bk/\sqrt n}\longrightarrow\infty.       \tag{6}
 \end{split}
$$
The indicators $I_D$ are not increasing. We will estimate their pairs directly.

## 4. A two-colour count with repeated labels

Take two **distinct** candidate diagrams $D_1,D_2$ sharing $s>0$ required faces. In each abstract sphere colour those faces and the cap red, all others white. Both colours occur by reconstruction. Let $H_i$ be the interface on the $i$th sphere: the edges with one red and one white side. Each $H_i$ is a simple even graph; the sets of edge **labels** are the same, by taking the mod-two boundary of the red triangles. They need not give the same graph before vertex identifications. Write $b$ for their common number of edges. Count components ignoring isolated vertices. Swap the roles of the two diagrams, at overall cost at most two, so that
$$
                      h=\#\operatorname{comp}(H_1)
                             \le\#\operatorname{comp}(H_2).
$$
We enumerate $H_1$ but use the topology of the **second** sphere to pay for it.

On the $i$th sphere separate vertex fans in the white part, preserving all adjacencies across edges. The results are genus-zero surfaces with a total of $r_i$ boundary circles and $g_i$ components. Put $\ell_i=r_i-g_i$. Write $v_i$ for the number of red vertices on the abstract sphere, $o_i=k+3-v_i$ for the white interior count, and $m_i=v_i-3-s/2$. Set
$$
  u=r_2-h,\qquad q=b-3r_2,\qquad \ell=\ell_2,\qquad R=u+q+\ell.
$$
These are nonnegative: each component has boundary, each boundary walk uses distinct edges and has length at least three, and each interface component supplies at least one such walk. As in [D, §4], twice the white Euler characteristic is $2o_i+b-(2k+1-s)$. In particular
$$
 \begin{split}
 2m_i&=-1+r_i+(b-3r_i)+4\ell_i,\\
 2m_2&=-1+h+u+q+4\ell,\qquad b=3h+3u+q .                          \tag{7}
 \end{split}
$$

In $H_1$ there are at most $3u+q$ nontriangular components, of total length at most $4(3u+q)$. Call a triangle component **marked** if it uses a repeated label of $D_1$ or if its side away from the cap is a proper cell of size at most $J$ with a repeated label of $D_1$ anywhere in its interior. Put $t$ for the number marked and $h_0$ for the number of other triangle components. Marking is an accounting convention, not an extra multiplicity.

**Lemma 4 (pair bound).** Fix $D_1$ and condition on its required faces, not its avoidance tests. Divide the conditional sum of occurrence probabilities for $D_2$ by $M$ of (6). At given parameters $h,h_0,t,u,q,\ell$ an upper bound is
$$
 n^{(1-R-t)/2} L^{C(1+R+t)}
                   \frac{(C A L)^{h_0}}{h_0!}\ \mathcal T(y),
 \qquad
 \mathcal T(y)=\left(\frac{k}{o_2+1}\right)^{5/2} e^{-xy/\sqrt n},
 \qquad y=v_2-3=k-o_2 .                                               \tag{8}
$$
In (8) one uses a uniform upper bound on $\mathcal T$ over the data being summed. There is **no** extra sum over $y$. Constants in the base of the factorial term may be chosen absolute.

**Proof.** The interface on the first sphere determines all red occurrences since the cap is red and the dual is connected. Choose the unmarked triangles as an unordered subset among $O(k)$ planar triangles. There are $L^{O(1)}$ possible marked triangles by the degree bound, the limit of $J$ repeated labels and the nesting argument in §3. Trace each other component by an Euler tour with $O(k)$ initial positions and $L^2$ choices per step. Compositions of the lengths and ordering these nontriangular tours cost at most $C^b$ in this upper bound: one counts an ordered list of walks directly, already with its initial position per walk. This gives
$$
                     C^b L^{C(R+t)} \frac{k^{h-t}}{h_0!}.               \tag{9}
$$

Given the red labelled faces we count possible new white face lists. Pair interface half-edges at each **label** to specify the white boundary walks on the second sphere after splitting. This overcounts potentially distinct ways of splitting that label. At labels incident only to triangle components of $H_1$ the interface degree is at most four, by condition 1. The labels on nontriangular components have total interface degree $O(R)$, since there are $O(R)$ incidences there before adding the at most two triangle incidences per position, with at most two positions per label. The maximum interface degree per label is at most $2L^2$. Hence the pairing cost is $C^b L^{O(R)}$. No further choice of red vertex identifications is necessary: the abstract second sphere is recovered from its full labelled list by the link cycles, as in §3.

As in [D, (11)], there are at most
$$
                 C^b L^{C R} k^{3\ell}\,
                  \Gamma^{o_2}(o_2+1)^{-5/2}                        \tag{10}
$$
possible completions before naming the $o_2$ new positions. Indeed, after pairing, group circles into components using $\ell$ mergers at cost $r_2^{2\ell}$. On each surface, cap every boundary by a private cone vertex. The resulting sphere is simple since we split a simple sphere at vertices with no edge duplicated, and the cycles have been separated into simple boundaries. Use one ordered cone face to root it, specifying the traversal of each remaining boundary by an edge and direction at its centre at cost $O(k)$ each. The order on a labelled boundary walk can be prescribed, for example using its least edge label and orientation. By (1) a component with $z$ interior vertices and boundary length $b'$ contributes at most $C^{b'}\Gamma^z(z+1)^{-5/2}$ before those extra markings. Summing $z$ uses convolution: the two-fold convolution of $(z+1)^{-5/2}$ is bounded by a constant times itself by splitting at half the total. The labels of all boundary occurrences are prescribed.

There are at most $n^{o_2}$ assignments to the new interior positions. Bounds obtained by choosing these names independently and uniformly can thus be used as multiplicative savings in (10), even though we retain only valid diagrams. The conditional probability for every actual pair is $p^{2k+1-s}$. On dividing the product of (9), (10), the label bound and this probability by $M$, the factor from the missing powers is
$$
     n^{-y}\Gamma^{-y}p^{-s}
        = n^{-m_2}\big(e^{x/\sqrt n}/\Gamma\big)^{m_2} e^{-xy/\sqrt n}.
$$
Now $m_2\ge0$, and $k\le A\sqrt n L$. Equation (7) gives exactly $(1-R-t)/2$ as the exponent from $k^{h-t+3\ell}n^{-m_2}$, up to powers of $A L$. All lengths other than those of the $h_0$ triangles are $O(R+t)$. This proves (8); the red list fixes $s$, hence also $y$ by (7). $\square$

We give the truncations used below explicitly. The normalization for our pair bounds is $(\mathbb E Z)^2$; thus even if we ignore all avoidance tests we need only multiply (8) by $O(e^{2Bk/\sqrt n})=n^{2BA+o(1)}$ after summing over $D_1$, by (6). Trivially $\mathcal T\le k^{5/2}$. For fixed $R,t,h_0$ the number of remaining parameter choices is polynomial in $R+1$ by (7), since $0\le h-t-h_0\le3u+q$. The factorial terms sum to $\exp(C A L)=n^{C A}$. Consequently we may discard, at normalized cost $o(1)$, all pairs with
$$
                      R+t>D_0\quad\text{or}\quad h>L^2,               \tag{11}
$$
where $D_0$ is a sufficiently large **fixed** constant depending on $A$. For the first condition use the geometric factor $n^{-1/2}L^C$ per unit of $R+t$; for the second after this truncation use the factorial tail starting at $L^2-O(1)$.

### 4.1. Two consequences of the truncation

First,
$$
                     \ell_1=O(1).                                    \tag{12}
$$
A red occurrence of a vertex on the first sphere not on $H_1$ has a complete red link cycle. This cycle is forced as an entire link in the second sphere: the distinct edge labels prevent any additional side in that cycle. At a mixed vertex of $H_1$ a loss of a red vertex in the second sphere can occur only if that vertex label was repeated on the first. There are only $O(R+t)$ such mixed positions, by definition of $t$ and the length bound for nontriangular components. In particular $v_1-v_2\le O(R+t)$, even if other vertices split in the second sphere. Since $h\le r_1\le b/3$, (7) proves (12).

Second, either
$$
              s=O(L^2 k^{4/5})\quad\text{or}\quad
                     2k+1-s=O(L^2 k^{4/5}).                          \tag{13}
$$
Indeed decompose the even graph $H_1$ into edge-disjoint simple cycles. There are $O(L^2)$ cycles by (11), each of bounded length, so condition 3 applies. Take the mod-two sum of their small sides. Its boundary is $H_1$, and on a sphere it is either the red face set or the white face set. The total size bound proves (13). We call the first case small red and the second small white. These alternatives are exclusive for large $n$.

## 5. Small red: the two tests essentially decouple

The red set has few vertices. More precisely $v_i=O(L^2 k^{4/5})$ by (13). In the assignment of the $o_2$ free labels in (10), call a choice a collision if that label occurs in $D_1$ or has been used at an earlier free position. Conditional probabilities are at most $(2k+6)/n$. The fraction of assignments with more than $J$ collisions is smaller than every negative power of $n$ by a binomial tail with mean $O(L^2)$. The total raw bounds (8)–(11) were at most polynomial, so we can discard these pairs.

The two diagrams now have $O(L^2 k^{4/5}+J)$ shared labels. In each alternative list keep only boundaries having no label in the other diagram, and restrict the fresh internal labels to avoid **both** diagrams. A shared label meets at most $O(L^4)$ triangles of either graph by the degree and multiplicity conditions. Discarding these boundaries loses at most
$$
                    O(p L^4 (L^2k^{4/5}+J))=o(1)
$$
in cost since all sizes up to $J$ sum to $O(p)$ per boundary. The freshness restriction loses $O(kp\,Jk/n)=o(1)$ by a union bound on the positions, ignoring any cost comparison. The retained occurrences involve no required faces of either diagram. On the union of these two lists all boundaries are distinct, so the last part of Lemma 3 bounds their conditional avoidance probability by
$$
                            \exp(-2Bk/\sqrt n+o(1)).                    \tag{14}
$$
This cancels the normalization cost following Lemma 4. In particular (14) also holds for pairs sharing **no required faces** and having at most $J$ collisions on assigning all interior labels of the second diagram. For these zero-face pairs, the discarded fraction is again superpolynomially small by taking the second assignment directly from $n^k$ independent choices, without using (8). Their total contribution to $\mathbb E Z^2$ is at most $(1+o(1))(\mathbb E Z)^2$, by summing (14) with joint occurrence weight $p^{4k+2}$ over at most $|\mathcal D|^2$ pairs.

For $s>0$ we need a saving beyond (14). We have $\mathcal T=O(1)$ in (8). The factorial sum there can now be reduced to $L^{O(1)}$ rather than $n^{O(A)}$, as follows.

On the first sphere, an isolated triangle component of the interface supplies one entire boundary circle of the split white surfaces. Except for $O(1)$ such triangles this circle bounds a **white disc component**: components with at least two boundary circles use at most $2\ell_1$ circles altogether by (12). If it is a disc, its faces are precisely the side of the triangle not containing the cap, by uniqueness modulo two on the sphere with that side prescribed. It is not the whole disc since $s>0$. Thus it is the small side of the triangle by condition 2. Call all nontriangular components, marked triangles and triangle components not giving white discs exceptional. Their combined length is $O(1)$.

Choose the exceptional components first by (9), allowing $O(1)$ factors of $L^{O(1)}$ and dropping factorials for that bounded set. The mod-two sum in (13) is red, not white. The red face adjacent to any remaining triangle on the opposite side of a white disc therefore lies in the small side of a cycle of an exceptional component: all other small sides are white. The union of these exceptional small sides has only $O(k^{4/5})$ faces; one may use all simple cycles in the bounded exceptional graph. By the degree bound, the number of choices for each remaining triangle is $O(k^{4/5}L^{O(1)})$ instead of $O(k)$. Thus apart from the bounded exceptional part the factorial sum is bounded by
$$
             \exp\left(O(k^{4/5}L^{O(1)}/\sqrt n)\right)=1+o(1).
$$
This enumeration just orders the choices anew. In particular the exceptional triangles need not be recognizable as such before completing the first interface: one may enumerate every possible list of the bounded exceptional length and then all the others. All pairing and completion costs of (8) remain valid.

The residual power $n^{(1-R-t)/2}$ gives the desired $o(1)$ unless $R+t\le1$. If $q=\ell=0$, all boundary walks of the second white surfaces have length three and all these surfaces are discs. Each is an entire side away from the cap, by its mod-two boundary; this argument works also when two such walks touch in the unsplit sphere. Their total area is $O(L^2 k^{4/5})$, impossible in the small-red case. Otherwise the only possibilities have $R=1$, $t=u=0$, and $q+\ell=1$. The first interface is a union of disjoint triangles and at most one quadrilateral, by (7). Since the cap is red, some small side in (13) contains it. For a triangle this forces the cap boundary itself, by condition 2, saving a factor $k$ in (9) up to powers of $L$; the cap triangle is unmarked. For the quadrilateral there are at most $k^{1/10}$ possibilities by condition 3 instead of $O(k L^{O(1)})$. These savings apply to the exceptional components above, since the small side of a white triangular disc does not contain the cap. This proves that all small-red pairs with $s>0$ are negligible.

## 6. Small white: why a simultaneous exchange is costly

Here $o_i=O(L^2 k^{4/5})$ since every nonred vertex belongs to a white face. In (8) we therefore have
$$
                   \mathcal T(y)\le n^{5/4-Ax+o(1)}.                   \tag{15}
$$
Conditional on both occurrences, survival of the first test alone has probability at most
$$
                              e^{-Bk/\sqrt n+o(1)}.                   \tag{16}
$$
Indeed restrict the new internal labels to be fresh off both diagrams at cost $o(1)$ as in §5. If a bare triangular alternative is forced by the second diagram, survival is impossible. Otherwise the restricted list uses only unexposed triangles, and Lemma 3 gives (16).

The key is that there is no polynomial loss from the factorial term in (8) even now. We prove this rather than estimating that term by $\exp(O(k/\sqrt n))$. Call an unmarked triangle component **paired** if it supplies a white disc component on each sphere. Its three labels are not repeated on the first sphere; hence the labelled interface has degree two at each. In the second sphere its edges must again form a separate triangle component: at each label the two sides must meet, by even degrees. Thus all but $O(1)$ of the unmarked triangles are paired by (12) and $\ell=O(1)$. Paired discs are proper cells with disjoint interiors separately on each sphere.

Ignore the bounded exceptions at costs $L^{O(1)}$ for the factorial sum, just as in §5. Classify each paired triangle into one of three lists:

1. Its first disc has size $>J$. In (9) there are at most $k/L^2$ choices per such triangle instead of $O(k)$, by condition 2.
2. Its first disc has size $\le J$ but its second disc has size $>J$. In (10) drop $(o_2+1)^{-5/2}$ once and sum the interior counts independently after taking out $\Gamma^{o_2}$. Each such disc gives a factor $O(J^{-3/2})$ by the tail of $\sum (z+1)^{-5/2}$. For the others the corresponding unrestricted sums are bounded by a constant per piece. Dropping the polynomial denominator is already allowed in (15), where we used only $o_2+1\ge1$.
3. Both discs have size at most $J$. Write $z$ for the number of these triangles. To be counted in $\mathbb E Z^2$ they require at least $z/2$ collisions in the free labels of the second diagram.

Here is the last assertion in detail. In list 3 the first disc's interior labels are unique throughout $D_1$ by the marking rule. They cannot occur on any red face, including any red face in $D_2$, since those label triples are identical. If the second interior has distinct labels fresh off $D_1$, and the first interior labels are also absent from $D_2$, one of the two cells gives a cheaper alternative for the other. The costs have no ties for disjoint nonempty interiors of equal size, and both sizes cannot be zero since that face would be red. The replacing interior is fresh, so this contradicts simultaneous survival. Therefore either a free label in the second disc repeats or hits $D_1$, or some free label of $D_2$ hits the first disc's interior. In the repeat case there must be a repeat **within** that second interior if there is no hit on the first diagram; the later of the two positions is a collision. Each collision can account for at most two of the requirements: one by its membership in a second interior, and one by its value in a first interior. This proves the assertion.

As in §5 a collision on assignment of any one of the $o_2$ free labels has probability at most $(2k+6)/n$. The chance of at least $z/2$ such collisions is at most
$$
       \left((2k+6)o_2/n\right)^{\lceil z/2\rceil}
                          \le n^{-z/25}
$$
for large $n$ when $z>0$, by (13) and the bound on $o_2$. This assignment estimate is applied before the conditional avoidance bound (16), which holds separately for every actual pair.

For clarity, after designating the bounded exceptions and partitioning the remaining unmarked triangles into these three lists, the crude factorial sum in (8) is replaced, up to powers of $L$, by
$$
       \exp\left(C A L\left(L^{-2}+J^{-3/2}+n^{-1/25}\right)\right)
                         =1+o(1).                                    \tag{17}
$$
Indeed each list of size $j$ is chosen unordered, giving its own $j!$ denominator in (9); membership in lists 2 and 3 can be assigned before the completion sum and filtered during it. Constants per triangle in (9)–(10) enter the absolute constant in (17). The $O(1)$ exceptional triangles and the finitely many parameter choices after (11), apart from list sizes, contribute only $L^{O(1)}$ after the powers of $n$ already displayed in (8).

Combining (8), (15)–(17), and the normalization following (10), the small-white contribution divided by $(\mathbb E Z)^2$ is at most
$$
                   n^{1/2+5/4-Ax+AB+o(1)}=o(1)
$$
by (2). The diagonal is negligible by (6). Together with §5 this proves $\operatorname{Var} Z=o((\mathbb E Z)^2)$. Hence the prescribed circuit contracts with probability tending to one. Lemma 2 proves Theorem 1. $\square$

## References

- Z. Luria and Y. Peled, [On simple connectivity of random 2-complexes][LP], notably Theorems 1.1, 1.2 and 2.1.
- O. Angel and O. Schramm, [Uniform infinite planar triangulations][AS], Lemma 4.1.
- [D] [The fine window for triangular discs in a random 2-complex](triangular-disc-poisson-window.md), companion manuscript, §§2–5.
- [W] [A polynomial window for simple connectivity, and a singular correction from pinched discs](simple-connectivity-window.md), companion manuscript, Lemma 4.
- [S] [Simple connectivity in the Linial–Meshulam model: a lower bound at the triangulation constant](simple-connectivity-threshold.md), companion manuscript, for comparison only.

[LP]: https://arxiv.org/pdf/1806.03351
[AS]: https://arxiv.org/pdf/math/0207153#page=19
