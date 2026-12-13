# How many triangles can be one-sided?
## The leading constant from a fractional packing of the other sign

*Research manuscript. Proposed proofs, not externally refereed. No priority claim.*

**导读。** 非定向曲面上一条三角圈，绕完一周可能把左右手互换。问在扣除每个顶点的一份成本后，这种三角圈最多有多少。我们证明，欧拉亏格的 $`3/2`$ 次方前有一个确定且可计算的系数，介于 $`1.60025`$ 和 $`1.63300`$ 之间。公式里有两个量：想数的是负三角，能省下亏格的却是正三角的分数装填。反向由任意分数表造曲面，只需每个点的两枚有限域坐标。下界用球面上的投影角配对，未断言球面模型在所有签名中最优。

## 1. The limit

Use simplicial triangulations $`T`$ of the connected sum of $`g`$ projective planes. Count simple unoriented three-cycles, not necessarily faces. Write $`m_-(T)`$ and $`m_+(T)`$ for the numbers that are one-sided and two-sided **and essential**, respectively. Essential means not null-homotopic. The condition is automatic on the minus side. For $`a,b\in[0,1]`$ with $`\max(a,b)=1`$, put

```math
 A_{a,b}(g)=\max_T\{a m_-(T)+b m_+(T)-|V(T)|\}.
```

The subtraction accounts for the linear scale of repeated vertex splits. The quantity is finite and a maximum, as recalled in §2.

Use all finite simple graphs $`G`$ with a sign $`+1`$ or $`-1`$ on each edge. Let $`e>0`$ be the number of edges and $`m_-,m_+`$ now count **all** triangles of negative and positive sign product. Put $`m=a m_-+b m_+`$. Let

```math
 s(G)=\max\left\{\sum_{\Delta>0}w_\Delta:
          w_\Delta\ge0,\quad\sum_{\Delta\ni f}w_\Delta\le1
              \text{ for every edge }f\right\},
 \qquad h=e-s(G).                                                 \tag{1}
```

Only positive triangles are variables. In particular $`2e/3\le h\le e`$.

**Theorem 1.** Uniformly for these weights,

```math
 \frac{A_{a,b}(g)}{g^{3/2}}
 = C_{a,b}+O((\log g)^{-1/8}),\qquad
 C_{a,b}=\sup_G \frac{2^{3/2}m}{h^{3/2}}.                          \tag{2}
```

This is an effectively approximable optimization. With $`u\ge100`$ an integer, set

```math
 \delta=u^{-4},\quad K=\delta^{-1}4^{2\delta^{-2}+1},\quad
 L=K^{24},\quad Q=2^{\lceil\log_2(LK)\rceil}.
```

Taking graphs on at most $`L`$ vertices and only multiples of $`1/Q`$ in (1) underestimates $`C_{a,b}`$ by at most $`2000/u`$. This is a computability bound, not a suggested search size.

**Theorem 2.** Let $`B\in(0,\pi/2)`$ be the unique root of $`B-\tan(B/2)=\pi/6`$ and put $`q=\sin B`$. Then

```math
 \frac{4(1-1/\pi)}{3(1-q/3)^{3/2}}
 \ \le\ C_{1,0}\ \le\ \sqrt{8/3}.                                 \tag{3}
```

The endpoints are about $`1.6002524`$ and $`1.6329932`$. More generally $`C_{a,1}=\sqrt6`$ and

```math
 \max\left\{\sqrt6\,b,\ \frac{4(1-(1-b)/\pi)}{3(1-q/3)^{3/2}}\right\}
 \ \le C_{1,b}\le\sqrt6\,\frac{2+b}{3}.                              \tag{4}
```

The spherical construction giving the second lower bound in (4) is optimal for its own continuous sign rule in the precise sense of §6. Determining whether the unrestricted one-sided constant equals either end of (3) is left open.

The two signs enter differently in (1)–(2). A triangular boundary of a thickened graph is positive. The negative circuits are precisely the ones which reverse a local orientation. Even when one counts **only** those circuits, the positive ones lower the topological cost. Edges failing to pack into positive triangles pay the quadrangular rate. We realize both rates simultaneously, without a graph decomposition theorem.

For the unsigned background compare [Jing and Mohar, linear program (1) and Corollary 1.7](https://arxiv.org/pdf/2011.08049#page=7), where fractional triangle packing on a reduced graph controls the genus of dense graphs. Here we prescribe orientation transport, give the two signs different rewards, and optimize over all templates. We only need to build some near-extremal graphs, not to approximate the genus of each given dense graph.

## 2. The upper reduction

We use two facts recalled in [Finite certificates for essential triangles, §2](finite-certificates-for-essential-triangles.md). A triangulation is obtainable by vertex splits from an irreducible one. A split adds one vertex, can double at most one old essential triangle, and every new essential triangle is a lift of an old one of the same type. Thus the defining score of $`A_{a,b}`$ does not increase. By [Joret and Wood, Theorem 1](https://arxiv.org/pdf/0907.1421#page=2) an irreducible triangulation has at most $`13g-4`$ vertices. It therefore has at most $`42g`$ edges by Euler's formula.

From such a maximizer iteratively delete vertices of current degree below $`g^{1/4}`$. The total number of lost triangles is at most $`42g^{5/4}`$, charging at most $`g^{1/4}`$ per deleted edge. The remaining graph has $`v\le84g^{3/4}`$ vertices. For the asymptotic upper bound we can assume it has edges and minimum degree at least two.

Choose local orientations at its vertices and record on each edge whether transport agrees or disagrees. A change at a vertex switches all its incident signs. The product on a cycle records its sidedness. In particular all three-step boundary walks of a thin regular neighbourhood are positive triangles. No boundary walk has length one or two by simplicity and minimum degree. If $`t`$ have length three, give weight one half for each of those occurrences, with repeats counted. This is feasible in (1) because each edge has two sides. The number of boundary curves is at most

```math
 t+(2e-3t)/4=e/2+t/4.
```

The complement has Euler characteristic at most this number: each component has boundary and Euler characteristic at most one. Consequently

```math
 2-g\le v-e+e/2+t/4,\qquad
 h\le e-t/2\le 2g+2v.                                              \tag{5}
```

Neither a cellular embedding nor a connected remaining graph was used. Counting all signed triangles only enlarges the remaining weighted count. Equations (2), right side, and (5) give the upper estimate with error $`O(g^{-1/4})`$ after scaling. The supremum is bounded absolutely: every simple graph has at most $`(2e)^{3/2}/6`$ triangles by taking the trace of the cube of its adjacency matrix and bounding its eigenvalues in $`\ell^2`$.

## 3. Realization with two coordinates

Start with any feasible rational table in (1), write $`s=\sum w_\Delta`$ and $`h=e-s`$ for this table, and take the denominator $`Q`$ to be a power of two at least the number of vertices. We require $`Qw_\Delta`$ integral here; arbitrary real tables are covered by rounding down as $`Q`$ increases. Discard isolated vertices. For any even $`r\ge2`$ replace each vertex $`x`$ by

```math
 (\xi,i),\qquad \xi\in\mathbb F_Q^2,\quad 1\le i\le r.
```

Join entire parts along original edges with their original signs. At $`x`$ choose one linear functional $`\ell_{xy}`$ for each neighbour, no two proportional and all nonzero. There are $`Q+1`$ directions. Colour a clone edge over $`xy`$ by

```math
                 \ell_{xy}(\xi_x)+\ell_{yx}(\xi_y).
```

On each old edge allocate disjoint subsets of its $`Q`$ colours to incident positive triangles, $`Qw_\Delta`$ for triangle $`\Delta`$. On the three sides of each triangle match up its allocated colours in triples in any order.

For one matched triple of colours, specify the values of the six directed functionals in all ways giving the three required sums. Each choice fixes one vector at each corner and hence defines a complete $`K_{r,r,r}`$. These patches partition the corresponding coloured edges. Indeed given one actual edge, the values at its two endpoints are known, and the two required values at the missing corner are uniquely obtained by subtraction. The two functionals there are independent. For one unused colour on $`xy`$, fix the value on the $`x`$-side and subtract to find the value on the $`y`$-side: the resulting patches are $`K_{Qr,Qr}`$. All patches together partition the edges, not necessarily the vertices.

Use the following ribbon embeddings on separate copies of each patch.

* On $`K_{r,r,r}`$ with indices modulo $`r`$, take the triangles $`(i,j,i+j)`$ and $`(i,j,i+j+1)`$. Each edge occurs twice and each link is a cycle by the unit shift. Give opposite orientations to the two kinds of faces in the displayed part order. The resulting orientable embedding can have the requested transport signs by changing the local orientations partwise, since the product is positive.
* On $`K_{l,l}`$, $`l=Qr`$, use an orientable rotation system. On each side a vertex with even index uses increasing cyclic order on the other side, and one with odd index uses decreasing order. Each step to the next index changes parity, so every face closes after four steps. Signs are again achieved by a partwise change.

Let $`M=Q^2r,\ E=eM^2,\ S=sM^2`$. The triangular patches carry $`3S`$ edges and $`2S`$ faces, since each allocated colour gives a $`1/Q`$ fraction of the clone edges on its side. The initial number of faces is

```math
                    2S+(E-3S)/2=(E+S)/2.
```

At each common clone vertex concatenate the cyclic lists read in the chosen local orientation, keeping band twists, hence all transport signs. In the vertex-disc model cut one corner per list and attach the lists there in cyclic order. At most the total number of vertex incidences in the separate patches, at most $`2E/r`$, of the old faces are broken. Cap the new boundary walks. For $`V`$ nonisolated clone vertices and $`k`$ components we have $`2k\le V`$. The sum of the resulting Euler genera is therefore at most

```math
             2k-V+E-(E+S)/2+2E/r
               \ \le\ \frac{hM^2}2+\frac{2E}r .                    \tag{6}
```

The surfaces are closed, and the whole signed graph is embedded with the specified signs.

Here are details on completion and essentiality. For each cap with walk $`x_0,\ldots,x_{l-1}`$ we have $`l\ge3`$. Use a private inner ring $`y_i`$ with triangles $`x_i x_{i+1} y_i`$ and $`y_i y_{i+1}x_{i+1}`$, then cone the inner ring from a private center. Even repeated boundary vertices cause no identification of new simplices. Form connected sums away from the original graph. If the target integer $`g`$ is strictly larger than (6), add the requisite number of crosscaps, also away from the graph. This takes $`O(E+g)`$ vertices including the original ones: the walks have total length $`2E`$, and for each connected sum one can create fresh triangular ports by a bounded subdivision inside a face. The final surface is nonorientable of Euler genus $`g`$.

Only $`O(E+g)`$ of the graph triangles can be inessential. In any positive-genus simplicial triangulation each null-homotopic three-cycle bounds a unique disc. Distinct such discs have disjoint interiors or one contains the other. Indeed their rims share at most a vertex or a single edge; the rest of either rim is connected. If it enters the other open disc, the whole rim lies in the closed disc and bounds its disc there. Otherwise the interiors are disjoint, as a connected interior missing the other rim and meeting its interior would have to be inside. The maximal discs thus have disjoint interiors. Their numbers of edges sum to at most twice the total number of edges by counting incident face sides. A planar simple graph has only linearly many three-cycles, for instance by successive removal of a vertex of degree at most five. Summing proves the claim because the completed triangulation has $`O(E+g)`$ edges.

Put $`D=hQ^4/2`$. If $`g/D`$ is large take the largest even $`r\le\sqrt{g/D}-4`$. Since $`4e/h\le6`$, (6) is at most $`D(r^2+6r)<g`$. All original triangles have $`M^3`$ lifts. This gives

```math
 \frac{A_{a,b}(g)}{g^{3/2}}\ge
       \frac{2^{3/2}m}{h^{3/2}}-O(\sqrt{D/g}+g^{-1/2}) .            \tag{7}
```

The constants are absolute, using $`E=O(g)`$ and the trace bound. This already proves the limit, by first fixing the table and then taking the supremum.

## 4. A finite approximation, including the packing

We give details since ordinary edge sampling need not preserve an individual fractional table. Use the parameters $`u,\delta,K,L,Q`$ of Theorem 1 and set $`t=1/u`$. From an arbitrary signed graph with $`e>0`$ edges delete vertices of current degree below $`t\sqrt e`$. The weighted triangle loss is at most $`te^{3/2}`$, and the remainder on $`n`$ vertices has $`n\le2\sqrt e/t`$. Deletions do not increase $`h`$ in (1): the loss of packing on removing edges is at most the number removed. If $`n<1/\delta`$ use the remaining graph itself, rounding the packing down to multiples of $`1/Q`$; the extra cost is at most $`n^3/Q\le1`$, and more precisely $`n^3/Q\le\delta n^2`$. An edgeless result has score zero. We treat the other case below.

Normalize vertex sums on the remaining graph to averages. Start with $`1/\delta`$ classes as equal as possible. There is a refinement into at most $`K`$ classes such that each of the two sign adjacency functions differs from its block average by at most $`\delta`$ in cut norm. The norm used is the maximum absolute normalized sum over $`X\times Y`$ for any vertex sets $`X,Y`$. Indeed whenever a discrepancy is larger, split each class according to membership in $`X,Y`$. The sum of the squared $`L^2`$ norms of the two block averages increases by at least $`\delta^2`$, by orthogonal projection and Cauchy–Schwarz against the rectangle. It is bounded by one. This is the elementary weak regularity argument.

Write $`\alpha_i`$ for the class masses and $`p_{ij}^\epsilon`$ for the two sign probabilities between classes. Set both probabilities within a class to zero. The cut errors are now at most $`3\delta`$ as the maximum mass is at most $`2\delta`$. Let

```math
 e^*=\sum_{i<j,\epsilon}\alpha_i\alpha_jp_{ij}^\epsilon,\qquad
 m^*=\sum_{i<j<k,\boldsymbol\epsilon}
       a(\boldsymbol\epsilon)\,\alpha_i\alpha_j\alpha_k
               p_{ij}^{\epsilon_{ij}}p_{ik}^{\epsilon_{ik}}p_{jk}^{\epsilon_{jk}},
```

where the factor $`a(\boldsymbol\epsilon)`$ is $`a`$ for negative product and $`b`$ otherwise. We have

```math
 m^*\ \ge\ (m-te^{3/2})/n^3-12\delta .
```

Indeed telescope the three factors of each ordered triangle density, fixing the third vertex for the edge being changed. The other two factors are in $`[0,1]`$ and integrate as indicators of level sets, so each change costs at most $`3\delta`$; sum over eight patterns and divide by six.

Project an optimum packing of the remaining graph to the triples of different classes and sign patterns by adding its weights and dividing by $`n^2`$. Drop also any triple involving a class of mass $`<\delta/K`$ or using an edge of sign probability $`<\delta`$. The three losses, from internal edges, small classes and sparse sign cells, cost at most $`\delta`$ each by edge capacity. Call the projected weights $`w_{ijk}^{\boldsymbol\epsilon}`$ and their sum $`s^*`$. Then

```math
  e^*-s^*\le h/n^2+3\delta,\qquad
  \sum_{k,\boldsymbol\epsilon:\epsilon_{ij}=\epsilon}
      w_{ijk}^{\boldsymbol\epsilon}\le \alpha_i\alpha_j p_{ij}^{\epsilon}.
                                                                    \tag{8}
```

Here and below triples in the packing are indexed without order. We need not assert a matching theorem on the original vertex sets. We are free to realize the projected data on a **different** graph.

Take $`L`$ independent types with probabilities $`\alpha_i`$ and put in each pair independently given those types, with sign probabilities $`p_{ij}^\epsilon`$ and remaining probability of absence. Give each actual triangle on surviving data the tentative weight

```math
  \frac{1}{L}\,
  \frac{w_{ijk}^{\boldsymbol\epsilon}}
       {\alpha_i\alpha_j\alpha_k
             p_{ij}^{\epsilon_{ij}}p_{ik}^{\epsilon_{ik}}p_{jk}^{\epsilon_{jk}}}.
                                                                    \tag{9}
```

All others receive zero. The quotient after $`1/L`$ is at most $`B_0=K^9`$, since surviving masses are at least $`K^{-2}`$ and probabilities at least $`K^{-1}`$. Conditional on the types and sign of any fixed present edge its load has mean at most one by (8), and variance at most $`B_0/L`$: the third vertices give independent contributions bounded by $`B_0/L`$. Thus the expected positive overload is at most $`\sqrt{B_0/L}`$. Visit edges in any order, decreasing weights as necessary to remove each overload. The total decrease is bounded by the sum of the original overloads. Rounding down then costs at most $`L^3/Q`$.

For clarity, edge count divided by $`L^2`$, weighted triangle count divided by $`L^3`$, and tentative packing divided by $`L^2`$ each have mean within $`4B_0/L`$ of $`e^*,m^*,s^*`$ respectively, just by omitting repeated indices. Each variance is at most $`9B_0^2/L`$: use ordered pairs or triples, whose summands before averaging are bounded by $`B_0`$, with zero covariance on disjoint index sets. Therefore the expected sum of the three absolute errors plus both normalized packing losses is at most

```math
 21B_0/\sqrt L+\sqrt{B_0/L}+L/Q\le 23\delta .
```

There is a realization with sum at most $`30\delta`$. Denote its counts and rounded cost by $`m_0,h_0`$. Including also the small-$`n`$ case with $`L`$ replaced there by $`n`$, we obtain for the chosen order $`l\le L`$

```math
 m\le m_0(n/l)^3+te^{3/2}+42\delta n^3
       \le m_0(n/l)^3+337te^{3/2},
 \qquad
 h_0(n/l)^2\le h+33\delta n^2\le h(1+198t^2).
```

If $`n=0`$ only the deletion loss is needed. Writing $`C'`$ for the finite maximum of Theorem 1, the original score in (2) is thus at most

```math
 C'(1+198t^2)^{3/2}+337\cdot3^{3/2}t\le C'+2000t
```

by $`C'\le\sqrt6`$, $`t\le1/100`$. This proves the effective bound. For the rate, $`D`$ in (7) is at most $`L^2Q^4\le K^{152}\le\exp(760u^8)`$. Use $`u=\lfloor(\log g/1600)^{1/8}\rfloor`$ for sufficiently large $`g`$, so that $`D\le\sqrt g`$. This completes Theorem 1.

## 5. The switching bound

The trace bound and $`h\ge2e/3`$ give $`C_{a,b}\le\sqrt6`$. Complete all-positive graphs attain this asymptotically for $`b=1`$, by the uniform fractional packing.

For the other sign a stronger triangle estimate is

```math
                   3m_-\le h\sqrt{2e}.                              \tag{10}
```

Indeed, after any switching at vertices the total number of positive edges is at least $`s(G)`$: each packed triangle still uses at least one. Fix a vertex $`x`$ of degree $`d`$ and switch so that every incident edge is negative. The number $`N_x`$ of negative triangles there is now the number of negative edges inside its neighbourhood. Switch independently and uniformly at all vertices outside the closed neighbourhood. The expected number of negative edges is

```math
 N_x+d+\tfrac12(e-d-e(G[N(x)]))\le h .
```

Set $`\gamma=h/e,\ r=d/\sqrt{2e}`$. Combining this inequality with $`N_x\le d^2/2`$ and $`N_x\le h`$ gives

```math
 N_x/e\le\min\{r^2,\gamma,\gamma-1/2+r^2/2\}\le\gamma r .
```

The first term suffices up to $`r=\gamma`$, the second from $`r=1`$ onwards, and in between use $`(r-1)(r-2\gamma+1)\le0`$. Summing gives (10). Hence for $`a=1`$ the score in (2) is at most

```math
 \frac{4}{3}\frac{b+(1-b)\gamma}{\gamma^{3/2}},
```

maximized at $`\gamma=2/3`$. This is the upper side of (3)–(4).

## 6. A spherical packing and its exact capacity

Use the uniform measure on the ordinary unit sphere in $`\mathbb R^3`$ and the sign

```math
                \sigma(x,y)=-\operatorname{sgn}(x\cdot y).
```

Null sets of perpendicular pairs can be ignored. Let $`\alpha=\arccos|x\cdot y|`$ and $`\beta=\pi/2-\alpha`$. For two independent points these have densities $`\sin\alpha`$ and $`\cos\beta`$ on $`[0,\pi/2]`$. Conditional on the pair the probability that a third independent point completes a **positive** triangle is $`\alpha/\pi`$: switch to the acute representatives, then the two inner products with the third point must have opposite signs. This is the angular fraction of the corresponding pair of spherical lunes. So the unconditional probability is $`1/\pi`$.

For this continuous rule define the packing fraction to be the largest mass of a symmetric measure on ordered positive triples whose two-point marginal is bounded by the independent pair law. We claim that the fraction is exactly $`q=\sin B`$ in Theorem 2. First, in a positive triangle the three acute angles have sum at least $`\pi`$. Take consecutive signs of the inner products nonnegative; the remaining angle on the sphere is then $`\pi-\alpha`$ for the corresponding acute angle, and use the spherical triangle inequality. Hence the average $`\beta`$ in the packed pairs is at most $`\pi/6`$. Of all submeasures of mass $`\sin b_0`$ of the $`\beta`$-law, the restriction to $`[0,b_0]`$ has least mean, namely

```math
        \frac{\int_0^{b_0}x\cos x\,dx}{\sin b_0}
                      = b_0-\tan(b_0/2).
```

This is strictly increasing on the open interval and exceeds $`\pi/6`$ at the right endpoint. The claimed upper bound follows.

For attainment apply [B. Wang and R. Wang, Corollary 2.9, p. 13](https://sas.uwaterloo.ca/~wang/papers/2011Wang-Wang-JMVA.pdf#page=13) to the density $`\cos x/q`$ on $`[0,B]`$. It is decreasing and has mean $`\pi/6\ge B/3`$. Thus there exist three variables with this marginal and constant sum $`\pi/2`$. The three corresponding acute angles sum to $`\pi`$. On a great circle put three points at successive angular positions $`0,\alpha_1,\alpha_1+\alpha_2`$. Their three inner products have signs $`+,+,-`$ in cyclic order. Independently reverse each vector with probability one half, apply a uniform random rotation and symmetrize the order. A pair now has exactly the independent pair law conditioned by $`\beta\le B`$, by rotational invariance and the independent signs. Multiplying the probability measure of the triple by $`q`$ gives the claimed packing.

Finally partition the sphere into $`n`$ sets of equal area and vanishing maximum diameter along a sequence $`n\to\infty`$; a square grid in longitude and height suffices. Give the complete graph on the cells the signs from arbitrary representative points avoiding ties. A triangle of distinct cells $`i,j,k`$ with positive representative sign product receives weight $`n^2`$ times the constructed measure of the ordered cell event $`(i,j,k)`$. This is independent of the chosen ordering; summing with the first two cells fixed gives at most one by the marginal domination. The discarded mass tends to zero since repeated cells and pairs arbitrarily near perpendicularity have vanishing independent pair measure. Accordingly $`6s/n^2\ge q-o(1)`$, and $`6m/n^3\to 1-(1-b)/\pi`$ for $`a=1`$, by the same sign-continuity argument on independent triples. In fact any sequence of packings on these cell graphs satisfies $`6s/n^2\le q+o(1)`$: spread each ordered weight divided by $`n^2`$ uniformly over its cell box and discard triples of wrong sign. Pair domination persists, and again the discarded mass vanishes. Substitution into (2) proves (3) and (4).
