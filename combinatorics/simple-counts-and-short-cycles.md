# Simple counts and short essential cycles on a closed surface
## An elementary desmoothing argument

*Research manuscript. Proposed proof; not externally refereed. No priority claim.*

**中文导读。** 从允许环边、重边的三角地图回到真正的单纯剖分，整张地图的面积会变成一个重尾随机和。仅凭相邻规模的粗略比值不能直接反演。这里先用欧拉公式控制这个比值的误差，再在宽于重尾波动、窄于比值控制尺度的短窗上反推逐项幂律。特别地，长度有界的本质圈出现概率趋于零。

## 1. Estimates and cutting

Fix a closed connected surface $`S`$. Use the uniform law on flag-rooted simplicial triangulations with $`2m`$ faces, up to isomorphism. Equivalently weight unrooted maps by inverse automorphism orders and normalize: the $`12m`$ flags have trivial stabilizers. Write $`\bar a_m`$ for the unrooted mass, $`\rho=27/256`$, and use [Gaussian degree vectors](gaussian-degree-vectors.md) as [G] and [Common-neighbour extremes](common-neighbour-extremes.md) as [C]. We include this proof to keep track of the conventions in our use of the estimate, not to claim a new enumeration formula.

**Lemma 1.** For each fixed integer $`l`$, the expected number of simple essential edge circles of length at most $`l`$ in the simplicial law is $`O_{S,l}(m^{-1/4})`$.

There is nothing to prove on the sphere. Put $`\gamma=2-\chi(S)`$, $`A=5\gamma/4-7/2`$, and $`x_0=1/(12\sqrt3)`$. First consider general triangular maps, allowing loops and multiple edges (type I), with $`2m`$ faces. Their unrooted mass times $`x_0^m`$ is asymptotic to

```math
                          C_S m^A,\qquad C_S=c_S/12               \tag{1}
```

by [Bettinelli, Proposition 1](https://arxiv.org/pdf/1512.02208#page=6), with $`12m`$ oriented corners. The lemma holds for these maps as well. In fact cut along a marked simple essential circle and cap each resulting boundary by a new cone, marking its centre by a flag. For a monogon the two radial sides are identified. The incident fans recover the cuts, and seam pairings, starting edges and twists cost boundedly many choices. The total size changes by a bounded amount; inverse stabilizer weights are respected, or one can distinguish the seam start and direction and a side. A two-sided nonseparating cut reduces Euler genus by two and marks two new poles, giving $`O(m^{A-1/2})`$ in the normalization of (1). A one-sided cut reduces it by one with one mark, giving $`O(m^{A-1/4})`$. A separating cut gives two positive genera summing to $`\gamma`$; neither side can be a disc. The required convolution of $`(j+1)^{A_i+1}`$ with $`A_i=5\gamma_i/4-7/2`$ is $`O(m^{A-1/4})`$: its bulk exponent is $`A-1/2`$, and an endpoint contributes at most $`A-1/4`$, with no exponent $`A_i+1=-1`$ for integral $`\gamma_i`$. The same cut works for simplicial maps once their power law is known, since their rims have length at least three and the added cone points are fresh and distinct.

We next improve one ratio for simple triangulations. Write $`b_m^*=\rho^m\bar a_m`$, with no cap. Then

```math
                        b_{m-1}^*/b_m^*=1+O_S(m^{-0.74}).          \tag{2}
```

In the notation of [G], $`Y_3`$ counts vertices of degree three, $`P(m)`$ denotes variable polylogarithmic factors, and the comparison at that degree uses no cap on a nonsphere. This requires only [G, §§2–3, 5] with the constant test one. In [G, (7)] take the shift cutoff $`J=\lfloor m^{0.499}\rfloor`$. The same proof works: products of the crude ratios are uniformly bounded and differ from one by $`O(P(m)s/\sqrt m)`$; $`J\le\sqrt m`$, so in the unit comparison replacing $`r/\sqrt m`$ by $`\sqrt m`$ costs $`O(1)`$. In fact all direct test increments vanish. The remaining errors in [G, (8)] **before** division by $`\sqrt m`$ are at most

```math
            P(m)\left(m J^{-3/2}+\sqrt J+\sqrt{m/J}+1\right)
                      =O(m^{0.26}).
```

These are respectively the large-shift tails from [G, (4)], the summed $`s^2`$ remainder, the omitted first derivative tail and bounded terms. The logarithmic sum over rim lengths can be included in $`P(m)`$; all essential and cap costs there are polylogarithmic. Thus [G, (12)] is $`U=\rho F'\xi_m+O_{\ell^1}(m^{-0.24})`$, with degrees beyond the logarithmic cutoff negligible by its (3)–(4). Euler and [G, (13)] imply $`\xi_m=O(m^{-0.24})`$. Consequently $`\mathbb E Y_3=2\rho m+O(m^{0.26})`$. The exact identity $`\bar a_m\mathbb E Y_3=2(m-1)\bar a_{m-1}`$ from one insertion gives (2).

## 2. Removal of digons

On every nonsphere, a general triangular map having no essential simple circle of length one or two is obtained uniquely from a simplicial core by opening each edge and inserting a rooted planar digon, possibly the trivial edge. See [Flat sheets, §3](flat-sheets-at-the-threshold.md) for the two Euler-genus-two surfaces. We detail the point concerning the other surfaces. For the boundary graphs used in comparing two such discs, every simple cycle has length at most two: disjoint boundaries need only be considered separately, and the possible intersections are one vertex, parallel arcs on two vertices, or a shared edge. Thus the connected comparison graph lies in a disc by the regular neighbourhood argument of [G, §4], valid also for loops and parallel arcs. The bounded Jordan sides in this chart are the unique disc sides. Two boundaries meeting at only one vertex have nested or interior-disjoint discs. All parallel edges lie in a common outer digon by the planar order of arcs, using the same argument for their whole graph. These observations also work on the projective plane, without using a plane universal cover.

A maximal such disc cannot be bounded by a loop. Attach the external triangle on the loop edge. If its third vertex is different, its two other sides form a digon bounding the enlarged disc. If the third vertex is the same, those sides are loops and their two disc chains sum modulo two to the original disc plus this triangle; one must strictly contain the original disc. For both arguments the boundary graph with the exterior triangle still has only short simple cycles. It can be placed inside a disc as above, and the triangle interior also lies on the planar side: take a closed disc neighbourhood of the graph by filling the ordinary complementary discs, leaving the topology-carrying component outside. An open triangular face is a disc component of the complement of its own boundary graph and cannot be the topology-carrying component. Equivalently the equalities are uniqueness of bounded mod-two fillings in this chart. In particular the two other sides cannot be the same edge, and in the loop case they are on the outside of the old disc. This proves the claim.

Thus maximal discs are digons with disjoint interiors meeting at most in vertices. Sew their sides back separately. Any remaining loop or digon would lift to a short circle on the old surviving edges after choosing one representative per sewn edge. It must lie inside a maximal disc, where only the boundary edges survive and they become one edge. This is impossible. A simple triangular map on a nonsphere is simplicial. Conversely each short circle in the decoration is confined to one insertion. This gives the exact decomposition; as in [Flat sheets, §3], decorations on a fixed core have stabilizer equal to the automorphism group of the result.

Let $`d_j`$ be the number of such numbered digons with $`j`$ interior vertices, $`D=\sum d_j x_0^j=3\sqrt3/4`$, and $`p_j^*=d_j x_0^j/D`$. By [Le Gall–Riera, (8)–(10)](https://www.imo.universite-paris-saclay.fr/~jean-francois.le-gall/AIHP1470.pdf#page=10), including the trivial edge,

```math
 p_j^*\asymp (1+j)^{-5/2},\qquad
 \frac{p_{j+2}^*}{p_j^*}=
   \frac{(3j+1)(3j+5)}{9(j+2)(j+5)},\qquad p_1^*=1/9 .
```

The mean is one: for $`R(j)=j(j+3)`$, the difference $`R(j)p_j^*-R(j+2)p_{j+2}^*`$ is $`(j-5/9)p_j^*`$, and summation gives $`4p_1^*`$. Let $`S_k`$ be the sum of $`k`$ independent copies of one plus three independent variables of this law. These positive integer jumps have mean four and mass $`O((1+j)^{-5/2})`$ at $`j`$ by the largest-summand bound. Every core of size $`k`$ has $`3k`$ edges and each inserted digon of size $`j`$ adds $`2j`$ faces. Since $`x_0D^3=\rho`$, (1), the general short-cycle bound and the decomposition give

```math
          \sum_{k\ge1} b_k^*\,\Pr(S_k=m)\sim C_S m^A.               \tag{3}
```

## 3. Recovering the local coefficients

Take $`H=s^{0.70}`$, $`h=s^{0.69}`$ and sum (3) over integers $`m`$ in $`I=[4(s-H),4(s+H)]`$. Uniformly at $`k\asymp s`$, $`S_k-4k=o_{\mathbb P}(h)`$: truncate jumps at $`s^{0.68}`$, using $`O(s\,s^{-1.02})`$ for the probability of truncation, $`O(s\,s^{-0.34})`$ for the aggregate mean loss, and $`O(s\,s^{0.34})`$ for the variance. Thus for $`|k-s|\le H-h`$ the hit probability is $`1-o(1)`$, and throughout $`|k-s|\le H+h`$, (2) gives $`b_k^*=(1+o(1))b_s^*`$. The interior lower bound and positivity first give $`b_s^*=O(s^A)`$.

For $`k\ge s/2`$ outside the enlarged window, couple the partial sums in a single increasing sequence. Only $`k\le\max I`$ can hit. By monotonicity a hit outside the window requires an exceptional deviation at one of its two ends, of probability $`o(1)`$. There are at most $`O(H)`$ hits on any path, so the total weighted contribution here is $`o(Hs^A)`$.

For $`k<s/2`$ a hit without a jump above $`s^{0.95}`$ has probability $`\le\exp(-c s^{0.05})`$, by Bernstein's inequality for truncated jumps (variance $`O(s^{1+0.95/2})`$ and deviation of order $`s`$). Otherwise condition on all but one large-jump candidate and sum over its $`k`$ possible slots, giving $`O(k H s^{-0.95\cdot5/2})`$. The weighted sum is $`o(Hs^A)`$, since $`A\ge-9/4`$ and

```math
 s^{-2.375}\sum_{k<s/2} k^{A+1}=o(s^A).
```

The transition strips of width $`O(h)`$ are negligible by (2) and the upper bound. Comparing the $`2H`$ core window with the $`8H`$ map window gives

```math
                    b_s^*\sim 4^{A+1} C_S s^A .
```

The spherical power law follows separately by Tutte's formula [C, (3)]. The cut argument following (1) now proves Lemma 1. $`\square`$
