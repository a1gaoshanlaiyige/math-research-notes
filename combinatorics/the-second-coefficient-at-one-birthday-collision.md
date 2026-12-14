# The second coefficient at one birthday collision

## A signed forest sum on address triples

*内部候选证明。未外审，未形式化。*

> **导读**　一张随机表的每一列都有颜色和地址。把所有蓝列的地址统一平移任意一个二进制向量，再擦掉颜色；无论平移多少，看到的都必须是完全独立均匀的地址。在两色各半的极限层，恰有一对完整的列相同，最多能有多少概率？上篇给出首项和下一项的量级。本篇算出下一项的系数。在新构造里，出现三条红地址相加为零就放弃这张表，但放弃的质量不均摊，而只分给同一方程里的另三种配色。要让每一种投影都不超额，需要检验的最密部分最终只剩下至多十一个点。

### 1. Statement

Let $`G=\mathbb F_2^d,\ q=2^d`$, with $`b`$ labelled columns
$`(\epsilon_i,z_i)\in\mathbb F_2\times G`$, red when $`\epsilon_i=0`$ and blue otherwise. Impose the exact conditions

```math
(z_i+\epsilon_i D)_{i\le b}
             \text{ is uniform on }G^b\quad(D\in G).            \tag{1}
```

Put

```math
X=\#\{i<j:(\epsilon_i,z_i)=(\epsilon_j,z_j)\},\qquad
  H=b^{-1}\left|\sum_i(-1)^{\epsilon_i}\right|.
```

First let $`d\to\infty`$ with $`\binom b2/(2q)\to\lambda>0`$.
For $`0\le h\le1`$, put $`a=(1+h)/2,\ c=1-a`$ and

```math
m_h=2\lambda\exp[-2\lambda(a^2+c^2)] .
```

Write $`P_\lambda(h)`$ for the largest possible mass at $`(1,h)`$ in a weak limit of $`(X,H)`$, divided by $`m_h`$. Subsequences are allowed. The notation and the elementary compactness conventions are those of [O, When all odd differences can be hidden](when-all-odd-differences-can-be-hidden.md).

**Theorem 1.** Uniformly for $`0\le h\le1/32`$,

```math
P_\lambda(h)=\frac1{3c}
             \left(1+\frac{4a^3}{3c}\lambda+O(\lambda^2)\right)
                  \qquad(\lambda\downarrow0).                   \tag{2}
```

In particular at balance the largest mass is

```math
\lambda e^{-\lambda}
                \left(\frac43+\frac49\lambda+O(\lambda^2)\right).
```

The interval $`0\le h\le1/32`$ is a range of uniform estimates, not a proposed transition point.

The upper bound is the expansion of [O, (3)], since
$`1+h^3=2(a^3+3ac^2)`$. We construct the lower bound. The only further input from [O] is (5) and the packing argument of its §4. In particular we need none of the graph estimates there.

Here is the normalization. For each possible pair of anchor labels, give mass $`1/q`$ to a uniform common red column. Give the remaining $`n=b-2`$ labels independent uniform addresses centered on that anchor, and choose colors with weights to be specified. Keep $`X=1`$ only, and sum over anchors. At a projected table each proposed equal pair thus contributes just its color integral to the density relative to the uniform address law. Our measure will be invariant under every blue shift. If the projected density is everywhere at most $`K`$, divide by K and put the missing projected density on the all-red table, obtaining (1).

Suppose, before division, that conditional on just the proposed doubleton in the uniform projection, the color integral has mean at least $`1-O(\lambda^2)-o(1)`$, and its part with $`|H-h|>\delta`$ tends to zero in mean for every fixed $`\delta>0`$. Then the limiting mass contributed by this packing is at least

```math
(1-O(\lambda^2))m_h/K.                  \tag{3}
```

Indeed the uniform probability of exactly one projected doubleton and no other collision tends to $`2\lambda e^{-2\lambda}`$. Average the count-one test against any continuous function of H over shifts. Under the completed law, [O, (5)] in $`L^1`$ allows replacing the averaged indicator on $`X=1`$ by $`\exp[-\lambda(1-H^2)]`$. This gives (3), by weak limits, without conditioning the replacement on the packed part. The extra all-red mass cannot be at $`H=h`$ in our range.

### 2. An invariant rule

Use a parameter

```math
1/2\le p\le p_*:=129/250,\qquad B=1.38,
       \qquad 1+\tfrac13(p/(1-p))^2\le B .                        \tag{4}
```

Give each remaining label red probability p independently. On these n **indices**, take the triples having centered address sum zero and an even number of blue labels. This list is unchanged by the shifts in (1). Reject if any such triple is all red, or if the bipartite incidence graph between the surviving triples and the indices contains a cycle. All surviving triples have one red and two blues. On the blues form the ordinary graph N whose edges are these blue pairs. It too is a forest. Multiply by

```math
W(N)=\sum_{J\subseteq E(N)}3^{-|J|}
                     \left(-\frac p{1-p}\right)^{|V(J)|},          \tag{5}
```

where $`V(J)`$ comprises only the vertices on edges of J. One more, invariant, restriction will be given in §3.

For analysis split each blue weight $`1-p`$ into a spin 0 of weight 1 and a spin 1 of weight $`-p`$. Each edge has factor $`4/3`$ if both spins are 1, and one otherwise. Summing the signed products gives the old blue probabilities times (5), by expanding over edges. Despite this representation, the resulting weights are positive. We will repeatedly use the following observation, also with any blue parameter r replacing p at individual sites, $`0\le r\le p`$.

**Forest observation.** In a rooted tree let the signed sums at the root with its spins fixed be $`C,-Cw`$, including the root weight. Then $`C>0,\ 0\le w\le r`$. In fact, a child of ratio u contributes a ratio factor $`(1-4u/3)/(1-u)\in[0,1]`$. Thus the signed integral on a forest is positive, and joining two components by a new edge multiplies it by

```math
1+\frac{w w'}{3(1-w)(1-w')}\le B ,
```

by rooting at the two ends. Consequently, in upper bounds we may delete a possible triple at cost B if it contributes at most one active blue pair. This is a comparison for each fixed coloring first: rejection after adding a triple only decreases weight, and otherwise the old and new graphs are forests. We then sum over colors.

### 3. The projected hypergraph

At any fixed projection with a possible anchor, all other nonzero centered values appear at most twice. A double value must split into a red and a blue, in either order. There is at most one extra zero, necessarily blue. For the moment omit this zero. Collapse equal values, marking the vertices with two copies. The hypergraph on the distinct nonzero values has all triples of distinct vertices summing to zero. It is linear: two different triples share at most one vertex. For color integration, expand each marked vertex to its two original copies and take all lifts of each triple; the even-blue rule of §2 is applied to the lifts. Indeed no triple with two equal values can sum to zero except in the presence of zero.

In one connected component let r be the binary rank of the triple rows, v the number of vertices, and s the number of marks. Use

```math
t=2r-v+1,\qquad D_*=t+s.                           \tag{6}
```

Any basis of rows gives a connected subhypergraph on the same vertices. Indeed its span has no word of weight one or two by distinctness and nonvanishing of the values. A weight-three word therefore cannot use two components of the basis. No vertex used in a triple is absent from the basis. It follows that t is the cycle rank of the incidence graph of the basis and is nonnegative, also for an isolated vertex.

Impose the following restriction **at all shifts**: every $`D_*\le2`$, at most one component has $`D_*=2`$, and there is none with $`D_*=2`$ if there is an extra zero. This restriction is invariant. At the current projection, if its own restriction fails the density is zero. Otherwise, to upper bound the density we may forget all other shifts, by positivity after summing spins for each coloring. Components then factor if there is no zero.

For a component denote its color integral by Z. This includes the original probabilities of the forced splits, both orders, and the rejection tests of §2. It does not include any further shift restrictions. We prove the bounds

```math
\begin{array}{c|ccc}
                  &s=0&s=1&s=2\\ \hline
  D_*=0&1\text{ exactly}&&\\
  D_*=1&\le1&\le p&\\
  D_*=2&\le B&\le Bp&\le Bp^2 .
 \end{array}                                                       \tag{7}
```

Here and in their proof the same upper bounds apply to components left by deleting triples when only the indicated shape is used. In particular a loose cycle need not be completed if one of its possible extra rows has been deleted.

Given (7), a projection with $`j+1`$ doubletons and otherwise distinct has density at most

```math
(j+1) B p^j\le 3(1-p)
```

because after choosing the anchor there are j marks, and the maximum over j on the left occurs at $`j=1`$ or $`j=0`$. With one triple and j doubletons the anchor must be inside the triple. Restore the forced blue zero: it gives exactly one extra active edge through each split value. Deleting these edges by §2 and using only the first two rows of (7) costs at most

```math
3(1-p)(Bp)^j\le 3(1-p).
```

No other patterns can contribute. Thus the packing bound is $`K=3(1-p)`$. It is important that the zero interacts with **all** split values, not with a chosen one.

### 4. Trees and single cycles

At an unmarked vertex use three states red, blue 0, blue 1 with weights $`r,1,-r`$, initially $`r=p`$. The edge tensor equals one except as follows: three reds give zero, and a red with two blue 1's gives $`4/3`$. We still impose the acyclicity test on the active triples, not on all projected triples.

For an edge with two unmarked leaves of current parameters $`r_1,r_2`$, summation over the leaves multiplies both the red and the blue 1 weights of the remaining end by $`1-u`$, with $`u=2r_1r_2/3`$; the blue 0 weight is unchanged. Indeed, for a red end the corrections are $`-r_1r_2+r_1r_2/3`$, and for blue 1 they are twice $`-r_1r_2/3`$. There can be no incidence cycle using such an edge. This eliminates unmarked hanging trees, keeping all r in $`[0,p]`$, and gives Z exactly one on an unmarked tree.

If the remaining end is marked, there are two lifts. For a mixed pair of leaf colors the blue copy is active; for equal colors the red copy is active. Thus the two spin multipliers of the blue copy are $`1-u,1-2u`$. After eliminating all such branches write

```math
P=\prod (1-u),\qquad Q=\prod(1-2u).
```

We have $`0\le Q\le P`$, $`2P\le 1+Q`$, the latter by induction or positive association of the products on a two-point space. Explicitly, the slack $`1+Q-2P`$ increases by $`2u(P-Q)`$ at a step. The split vertex now has an always red copy and an always blue copy with spin weights

```math
2p(P,-pQ).                          \tag{8}
```

The two orders are already counted. On a tree with just one mark this gives $`2p(P-pQ)\le p`$.

On a tree with two marks, if they are not in a common edge, delete an edge of the connecting path. At most one lift of that edge is active, so the cost is B, leaving the marks separate. If they share an edge, peel all other branches, obtaining (8) at the two marks and some r at the third end. A red third end is forbidden. For a blue third end the two active edges share just that end and introduce no cycle. The integral is

```math
4p^2\big\{(P-pQ)(P'-pQ')
                -r(P-4pQ/3)(P'-4pQ'/3)\big\}\le p^2 ,
```

using nonnegativity of the last two factors. This proves the tree bounds in (7).

Next suppose $`t=1`$ with just the basis edges. The unique incidence cycle consists of $`l\ge3`$ triples in a ring sharing consecutive vertices, with one private vertex per edge, and possibly attached trees. For one mark, deleting any cycle edge costs at most B and gives trees; so consider no marks. After peeling there are $`2l`$ remaining parameters $`r_i`$. Ignoring the active-cycle rejection for one moment, the signed integral is

```math
1+2(-2/3)^l\prod_i r_i.                      \tag{9}
```

To see this expand each edge tensor as one plus the correction. After summing its private vertex the correction on the two ring sites is supported on red and blue 1; in that order it is

```math
r_{\rm private}
                 \begin{pmatrix}-1&-1/3\\-1/3&1/3\end{pmatrix}.
```

Any proper nonempty choice of corrections has a path component, whose signed sum vanishes: transfer with the right weight $`\operatorname{diag}(1,-1)`$ takes the all-ones vector to $`-2/3`$ times itself, and the final signed sum is zero. The full cycle trace has both eigenvalues $`-2/3`$, proving (9).

We subtract the configurations where every cycle edge is active. If a ring vertex is red the ordinary blue graph has no cycle; the subtracted quantity for this coloring is nonnegative by the forest observation. The remaining possibility is that all ring vertices are blue, all private ends red. Its contribution is the product of the private parameters times

```math
\operatorname{tr}\prod_{i\ {\rm on\ ring}}
                   \begin{pmatrix}1&-r_i\\1&-4r_i/3\end{pmatrix}.
```

This trace is nonnegative. For even l it is at least
$`2(2/3)^l\prod_{\rm ring}r_i`$. Both assertions are multi-affine inequalities so it suffices to put each parameter at 0 or $`p_*`$. A zero breaks the ring into a path with one spin forced to zero. Otherwise the common matrix has two eigenvalues of opposite sign with positive sum, the larger at least $`1-p_*`$ by substitution in its characteristic polynomial. For even $`l\ge4`$ use
$`(3(1-p_*)/(2p_*))^l>2`$.
Thus the subtraction gives at most one, as required. Attached trees in this calculation have already been summed: they cannot enter a cycle or change the active status on the ring.

### 5. Closing the basis

For $`t\le2`$ we now account for **all** weight-three words in the span, not just a choice of basis. Every such word is a projected triple by the defining address equations. Consider the basis edges used in one extra word. They are connected, as in §3. For e such edges on w vertices their sum has weight at least

```math
2w-3e=e+2-2(2e-w+1),                           \tag{10}
```

by comparing parity to two minus the degree at every used vertex. Since $`2e-w+1\le t`$, e is odd and is three or five.

* Three edges must form a loose triangle: each pair intersects once, at three different vertices. Indeed the weight drops from nine to three, so three cancellations in pairs are needed, and linearity forces three different intersections. The sum is the triple of private ends. Call this four-triple configuration a Pasch. For $`t=1`$ it is the only possible core with an extra word.
* Five edges force equality in (10), $`2e-w+1=2`$, and all degrees one or two. Join the five edge nodes by a link per shared vertex. This gives a connected simple graph with six links, degrees at most three and at least two: two private vertices of one edge would also lie in the extra triple. Thus there are two nodes of degree three and three of degree two. The graph consists of three paths between the first two nodes with lengths $`1,2,3`$ or $`2,2,2`$; two cycles joined by a path would need at least six nodes. The basis triples are recovered by putting one site on every link and adding a private site at each degree-two node.
* If two distinct loose triangles in the basis meet even at a vertex, their union already uses both cycles. When two edges are common there is one new triple meeting the first Pasch in two vertices and having a fresh vertex. Its two old vertices cannot belong to a common Pasch triple. When one edge is common the other two edges meet it at distinct vertices and add three fresh vertices. When no edge is common just one vertex is shared. In each description any further identification would raise the cycle rank past two. These give the three lists after the first line of tests in §6. To check the symmetries, the six vertices of the Pasch are the six pairs of its four triples. Permuting the four triples is transitive on vertices, on pairs in a triple, and on pairs not in a triple. We may take any three of the four triples as basis for that Pasch.

For each core using both cycles the remaining basis edges form hanging trees. No extra word involves these trees: neither a loose triangle nor a five-edge graph as above can extend into them. We will close the displayed small cores by all their weight-three words and check them in §6. For a Pasch with $`t=1`$, a single mark on the core is included in the same check. For a mark off the core, delete a connecting edge on the path to it at cost B, leaving an unmarked Pasch and a marked tree, with possible unmarked trees as well.

It remains to justify that these checks suffice in the unmarked case $`t=2`$. Suppose no five-edge word occurs and no two basis triangles touch. If there is at most one triangle, take a basis edge on a cycle outside that triangle, choosing the edge itself outside it. Such an edge exists since the cycle rank is two, and no extra row uses the edge in its basis representation. Delete it at cost B; the remaining components have at most one cycle each in the remaining basis, with at most the Pasch completion already handled. If there are two disjoint triangles, delete an edge of the connecting path outside them. The triangles already use both cycles; the deletion separates them and again costs at most B. This proves the reduction.

### 6. A finite check on at most eleven sites

For every unmarked core left in §5 the integral is at most one, even with arbitrary incident tree parameters in $`[0,p_*]`$. For the marked Pasch it is at most p. Here is an integer certificate. Ordinary parameters need only be tested at $`0,p_*`$ by multi-affinity. For (8) divide out p and test the triangle $`0\le Q\le P\le(1+Q)/2`$ at its vertices. The origin gives zero. At $`(1/2,0)`$ the blue weights are $`(1,0)`$; at $`(1,1)`$ they are $`2(1,-p)`$, for which we test both endpoints $`p=1/2,p_*`$. The always red copy carries weight one. All mark locations on a Pasch are equivalent.

The code is JavaScript with integer weights using BigInt. States 0,1,2 denote blue 0, red, blue 1, respectively. A spin term is assigned to the mask of sites with nonzero state; it contributes at precisely those corners whose nonzero parameters contain this mask. Subset summation evaluates all corners. The common denominator is $`250^n3^{|E|}`$, excluding the always red copy. The active-triple test joins three different incidence components at each step. All eight calls finish without an exception.

```javascript
const P=[[0,1,2],[0,3,4],[1,3,5]];
function theta(...ls){
  let b=[[],[]], w=0;
  for(const l of ls){
    let u=0;
    for(let i=1;i<=l;i++){
      let v=i==l?1:b.length;
      if(v==b.length) b.push([]);
      b[u].push(w); b[v].push(w++); u=v;
    }
  }
  for(let z of b) if(z.length==2) z.push(w++);
  return b;
}
function test(b,m=-1,h=129n){
  let n=1+Math.max(...b.flat()), E=[];
  for(let I=1;I<(1<<b.length);I++){
    let X=0;
    b.forEach((e,i)=>{if(I>>i&1) for(let j of e) X^=1<<j});
    let e=Array.from({length:n},(_,i)=>i).filter(i=>X>>i&1);
    if(e.length<3) throw Error("basis");
    if(e.length==3) E.push(e);
  }
  if(m>=0) E.push(...E.filter(e=>e.includes(m))
                      .map(e=>e.map(i=>i==m?n:i)));
  let s=Array(n+1).fill(1), A=Array(1<<n).fill(0n);
  function visit(i,I,w){
    if(i<n){
      for(let x=0;x<3;x++) if(i!=m||x!=1){
        s[i]=x;
        visit(i+1,x?I|(1<<i):I,w*(x?(i==m?h:129n):250n)*(x==2?-1n:1n));
      }
      return;
    }
    let p=Array.from({length:n+1},(_,j)=>j);
    function r(j){return p[j]==j?j:r(p[j])}
    for(let [a,b,c] of E){
      let x=s[a],y=s[b],z=s[c],R=(x==1)+(y==1)+(z==1);
      if(R==3) return;
      if(R==1){
        let u=r(a),v=r(b),t=r(c);
        if(u==v||v==t||u==t) return;
        p[u]=p[v]=t;
      }
      w*=x*y*z==4?4n:3n;
    }
    A[I]+=w;
  }
  visit(0,0,1n);
  for(let j=0;j<n;j++) for(let I=0;I<A.length;I++)
    if(I>>j&1) A[I]+=A[I^(1<<j)];
  let d=250n**BigInt(n)*3n**BigInt(E.length);
  A.forEach((v,I)=>{
    if(m>=0&&(I>>m&1)) v*=2n;
    if(v<0n||v>d) throw Error("corner");
  });
}
test(P); test(P,0,125n); test(P,0,129n);
test([...P,[0,5,6]]);
test([...P,[0,6,7],[1,6,8]]);
test([...P,[0,6,7],[0,8,9],[6,8,10]]);
test(theta(1,2,3)); test(theta(2,2,2));
```

### 7. What the simultaneous restriction costs

We work under the uniform address law with the proposed anchor fixed. First the n remaining centered addresses are iid uniform. Conditional on them being nonzero and distinct, an event of limiting probability $`e^{-2\lambda}`$, this is precisely the one-doubleton test in (3).

We give the counting details for small absolute $`\lambda`$. At any specified shift, a connected choice of r independent triple equations on v distinct nonzero sites, with s extra copies forced at marked sites, uses

```math
m=v+s,\qquad R=r+s,\qquad m=2R+1-D_*
```

indices. For any fixed choices of their colors the equations, including equality to the extra copies, have rank R, and cost $`q^{-R}`$. We may sum over the at most $`2^m`$ choices: this will rule out a bad event for **any** coloring of the projected sample. We count only witnesses with $`D_*\le4`$. Shapes up to labeling have number at most $`C^R(R+1)^{C}`$ for an absolute C: order a rooted spanning tree of the bipartite incidence graph, color the two kinds of nodes, and specify at most four extra links by endpoints and at most four marks. The tree count uses its parenthesis traversal, with at most $`3R+1`$ nodes. Labeling and assigning copies cost at most $`b^m`$ times an exponential factor. Thus a union bound at one shift for fixed $`D_*,R`$ is at most

```math
C_1^R(R+1)^{C_1}\lambda^R b^{1-D_*},              \tag{11}
```

for b sufficiently large depending on $`\lambda`$, since $`b^2/q\to4\lambda`$. Different witnesses on disjoint indices can be counted by products of these bounds.

Only patterns compatible with $`X=1`$ matter. To detect $`D_*\ge3`$, take a connected ordering of a basis in the offending component and then add its marks. After the first edge, each additional edge contributes zero, one or two to $`D_*`$; a mark contributes one. Stop on first reaching three, hence at most four. A witness with $`D_*\ge2`$ requires $`R\ge3`$: with at most two equations the only possible triples form a tree and a single edge can have at most one mark within this budget. Isolated sites have at most one mark. Sum (11) over sizes, then over the q shifts. The risk of any of the following, for any compatible coloring, is bounded as indicated:

```math
\begin{array}{c|c}
     D_*\ge3\text{ somewhere} & O(q\lambda^3/b^2)=O(\lambda^2)\\
     \text{two components with }D_*=2
              & O(q(\lambda^3/b)^2)=O(\lambda^5)\\
     D_*=2\text{ together with an extra zero}
              & O(q(\lambda^3/b)(b/q))=O(\lambda^3).
 \end{array}                                                       \tag{12}
```

The zero is on a disjoint index. For the multiple-component tests one can choose the witnesses simultaneously before summing colors. In particular no independence of shifted tables is assumed.

At shift zero, on the one-doubleton sample, the unmarked hypergraph fails to be a forest with probability $`O(\lambda^3)`$. Indeed if a basis has any cycle, stop on reaching $`t\ge1`$, so $`t\le2`$ and $`r\ge3`$ by linearity; use (11) without summing shifts. An acyclic basis has no extra rows by (10). Also the probability of a tree component with more than $`C_2\log b`$ vertices is $`o(1)`$ for a fixed sufficiently large $`C_2`$, by (11) with $`t=0`$. All these estimates and (12) remain valid after conditioning on nonzero distinct addresses, adjusting constants. Except on a set of probability $`O(\lambda^2)+o(1)`$, the projection thus consists of unmarked trees, with the simultaneous restriction passing for all colorings. On this event the entire color integral is exactly one by §4. Elsewhere the density bound of §3 suffices. This is why the cost estimate needed only the uniform address law, not an absolute bound on the signed expansion under changes of shift.

### 8. The shift of the mean color

It remains to tune p. On the original iid sample, form the hypergraph on **indices** of all triples with address sum zero, ignoring coincidences between addresses. Use §4's probability law on every tree component of size at most $`C_2\log b`$, defining U to be the sum of their expected signed color sums, red plus one, blue minus one. Give every other component contribution zero for this calculation. This definition on the unconditional space is only for estimating the mean and variance.

An isolated vertex contributes $`2p-1`$. On a component consisting of one triple, the change from the independent mean is $`-4p^3`$: the all-red assignment of probability $`p^3`$ is removed, and each of the three assignments with two blues gains $`p^3/3`$, with signed sum minus one. The expected number of edges is $`\binom n3/q`$; the expected number of intersecting edge pairs is $`O(b^5/q^2)`$, since different triple equations are independent in pairs. The total number of edges and vertices in components with at least two edges is bounded by a constant times the number of intersecting edge pairs. Uniformly in p,

```math
n^{-1}E U=2p-1-\frac83\lambda p^3+O(\lambda^2)+o(1).          \tag{13}
```

Choose $`p=p_b`$ so that $`E U=nh`$. For sufficiently small $`\lambda`$ then sufficiently large b this is possible by continuity: take $`p=a`$ and $`p=a+\lambda`$ in (13), both within (4) since $`a\le33/64<p_*`$. It follows that

```math
p=a+\frac43\lambda a^3+O(\lambda^2)+o(1).      \tag{14}
```

The signed conditional center concentrates. Resampling one address changes only triples containing its index, whose count before and after resampling has bounded second moment by the same pairwise independence. Components whose contributions to U can change meet one of these edges, and contributing components have size at most $`C_2\log b`$. Thus the expected squared change is $`O(\log^2 b)`$, giving $`\operatorname{Var}(U)=O(b\log^2 b)`$ by the independent-coordinate variance inequality. Conditioning on distinct nonzero addresses preserves convergence in probability of $`U/n`$ to h.

For clarity, we need concentration under the **entire** one-doubleton projection, not just outside the $`O(\lambda^2)`$ exception in (12). Large trees have vanishing probability as already noted. The proportion of vertices on non-tree components tends to zero in probability: on the simultaneous restriction at shift zero it suffices to sum (11) at $`D_*=1,2`$ with an extra factor $`2R+1`$ for the vertices, which gives $`O(1)`$ in expectation. When that local restriction fails there is no mass. Before testing the other shifts the color law factors over components, the small trees have mass one, and the total color mass is bounded by (7). The conditional variance from the small trees under their product probability is $`O(b\log b)`$ by the sum of squared sizes. The other components can shift the total by at most their vertex count, and the anchor by two. Finally testing other shifts only deletes nonnegative weight. This proves the concentration required in (3), including at $`h=0`$.

Passing to a subsequence with $`p_b`$ convergent and applying (3) with the limiting packing bound $`3(1-\lim p_b)`$, equation (14) gives the lower estimate in (2). All constants and the allowable smallness of $`\lambda`$ are independent of h in the specified range. $`\square`$
