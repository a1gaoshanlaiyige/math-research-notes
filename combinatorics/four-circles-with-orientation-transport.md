# Four circles with orientation transport
## A sharp full packing and an improved constant for one-sided triangles

*Research manuscript. Proposed proofs, not externally refereed. No priority claim.*

**导读。** 闭非定向曲面上一侧本质三角圈的主系数，上一稿给出的下界为 $`1.6002524\ldots`$。这里用四个圆和一枚连续随机数配三角，得到 $`21\sqrt6/32=1.60747\ldots`$。这个值在两类相位模型中都是最优的，最优者本质上也只有一个。未断言它是任意签名图的上界。构造里看似需要越来越大的有限域；实际只须固定多个方向，因为每条边只被常数多个三角用到。

## 1. Statements

As in [How many triangles can be one-sided?][F], take simplicial triangulations of the closed nonorientable surface of Euler genus $`g`$. For $`0\le b\le1`$, let $`A_{1,b}(g)`$ maximize the number of one-sided three-cycles plus $`b`$ times the number of two-sided essential three-cycles, minus the number of vertices. Write $`C_{1,b}`$ for its limiting ratio to $`g^{3/2}`$. The sign of a cycle is orientation transport; one-sided means negative.

**Theorem 1.** Uniformly in $`b`$,

```math
 A_{1,b}(g)\ge \frac{21+11b}{32}\sqrt6\,g^{3/2}-O(g^{5/4}).
 \tag{1}
```

Thus

```math
 1.60747\ldots=\frac{21\sqrt6}{32}\le C_{1,0}\le\sqrt{8/3}=1.63299\ldots,
```

using the upper bound of [F, Theorem 2][F].

We give a sharpness result for the construction. A *circle system* has a finite label set with positive probabilities $`p_i`$, and a skew array $`\phi_{ij}`$ in $`\mathbb R/2\mathbb Z`$ with zero diagonal. A vertex consists of a label $`i`$ and an independent uniform $`t`$ in the circle $`\mathbb R/\mathbb Z`$. Using representatives $`0\le t<1`$, give pairs the signs

```math
       -\operatorname{sgn}\cos\big(\pi(t-s+\phi_{ij})\big).
```

Changing the section at either vertex just switches its signs. Label-dependent rotations change the array by a coboundary. Ignore cosine zeros, null under every pair law below.

Let $`p`$ be the probability of a positive triangle on three independent vertices. A packing is a symmetric positive **measure** on ordered positive triples whose pair marginals are dominated by the independent vertex-pair law. It is allowed to be singular in the three coordinates. Write $`1-\delta`$ for its total mass; a full packing has $`\delta=0`$, i.e. each pair is independent with the stated law. In the scaling of [F, (1)–(2)][F] its score is

```math
        \mathcal C_b=\sqrt6\,
         \frac{1-(1-b)p}{(1+\delta/2)^{3/2}}.                         \tag{2}
```

Indeed on $`N`$ vertices the leading edge and packing counts are $`N^2/2`$ and $`(1-\delta)N^2/6`$, and the weighted triangle count is $`(1-(1-b)p)N^3/6`$.

Write $`\kappa_{ijk}=\phi_{ij}+\phi_{jk}+\phi_{ki}\pmod2`$ for the flux and measure its absolute value by distance to zero. Call a system *short* if all fluxes have absolute value at most $`1/2`$. For a short system use the real lifts in $`[-1/2,1/2]`$ and put

```math
        B_{ij}=\sum_l p_l\kappa_{ijl},\qquad
        \epsilon=\sum_{i,j}p_i p_j |B_{ij}|.
```

Call it balanced if $`\epsilon=0`$. Section 5 explains why this particular condition is relevant at the unrestricted upper endpoint.

**Theorem 2.** Each of the following classes has maximum score $`(21+11b)\sqrt6/32`$.

1. At most four labels, arbitrary phases, **full** packings.
2. Any number of labels, short balanced systems, arbitrary packings.

For $`b<1`$ the maximizing system in either class, after merging identical labels up to rotation and ignoring their names, is the following one up to rotations and a common reflection:

```math
   p_0=p_1=p_2=p_3=1/4,\quad
   \phi_{0i}=0,\quad
   \phi_{12}=\phi_{23}=\phi_{31}=1/2.                              \tag{3}
```

This uniqueness concerns the system, not the packing measure. For every short system, without balance,

```math
                  p\ge\frac{11}{32}-\frac38\delta-\frac{33}4\epsilon .
 \tag{4}
```

## 2. A full packing of (3)

Let $`u_{ij}`$ be the reduction of $`t_i-t_j+\phi_{ij}`$ modulo one to $`[-1/2,1/2)`$, where subscripts on the coordinates here refer to vertex positions even if labels repeat. Put $`\alpha=|u|`$ on an edge. The three cosines have the product of their integer-shift signs. Taking account of the initial minus signs, positivity is precisely

```math
                 u_{ij}+u_{jk}+u_{ki}=1+\kappa_{ijk}\pmod2 .
 \tag{5}
```

Conversely prescribed $`u`$'s satisfying (5) can be lifted to the three coordinates modulo one by picking one coordinate freely and solving the differences.

For independent vertices the first two cyclic $`u`$'s are independent uniform on $`[-1/2,1/2]`$, conditional on the labels. A triangular density integral gives, for flux of absolute value $`a`$,

```math
 g(a)=\Pr(+\mid i,j,k)=
 \begin{cases}
  1/4+a^2,&0\le a\le1/2,\\
  3/4-(1-a)^2,&1/2\le a\le1 .
 \end{cases}                                                       \tag{6}
```

Indeed for nonnegative flux the two-residual sum must be outside $`[a-1/2,a+1/2]`$ modulo two, and the negative case is reflected. For (3) all four distinct-label faces have absolute flux $`1/2`$. This event of three distinct labels has probability $`3/8`$, hence $`p=11/32`$.

For the packing, choose label multiplicity types $`AAA,AAB,ABC`$ with respective probabilities $`1/8,3/8,4/8`$, choosing labels uniformly without replacement for the different letters. Use a uniformly random order of the positions. The chance of matching labels in a given pair is $`1/4`$; hence its label law is exactly the product.

* For the first two types, take $`x`$ uniform on $`[0,1/3]`$. Give the edges the three magnitudes $`x,(1-x)/2,(1-x)/2`$, using $`x`$ on the equal-label edge of $`AAB`$, or a uniformly chosen edge of $`AAA`$. Use a common fair sign in cyclic order.
* For the last type, take $`v`$ uniform on $`[0,1/2]`$ and use a random permutation of

```math
                    \tfrac13(v,v+1/2,1-2v).
```

Each entry after permutation is uniform on $`[0,1/3]`$, since the first two unpermuted entries together cover that interval and the third is uniform there. Use the common cyclic sign opposite to the real flux.

The sums of the magnitudes are respectively $`1`$ and $`1/2`$, so (5) holds. Lift with an independent uniform common rotation. In an equal-label pair the two possible types have equal conditional weight. Their magnitude densities on the lower and upper intervals separated at $`1/3`$ are respectively $`(1,4)`$ and $`(3,0)`$, averaging to $`(2,2)`$. In a distinct-label pair the weights of $`AAB`$ and $`ABC`$ are $`1/3,2/3`$, giving again $`(2,2)`$. In the latter type, for a fixed directed pair the two possible third labels have opposite fluxes and equal probabilities. Thus every signed residual is uniform; together with the common rotation this gives exactly the required pair laws. One can finally symmetrize the positions. This proves attainment in both classes, since the fluxes for each fixed pair average to zero.

## 3. Finite realization with a fixed alphabet

Divide each circle in (3) into $`n`$ equal intervals, giving $`N=4n`$ cells. Take the complete graph of their midpoints, using any fixed signs for ties. In the packing discard triples with repeated cells or with any sign changed or tied upon rounding. This loses $`O(1/n)`$ in mass: use pair independence, since a change requires a residual within $`1/n`$ of an endpoint in magnitude. The same comparison applies to independent triples. Assign to an unordered surviving triangle the weight $`N^2`$ times the probability of getting its three cells in **one** prescribed order, with the discard rule imposed. Symmetry and pair independence give edge sums at most one. Consequently, with $`s`$ the total weight, $`e`$ the edge count and $`m`$ the weighted count of graph triangles as in [F][F],

```math
              s=N^2/6+O(N),\qquad
              m=(21+11b)N^3/192+O(N^2).
```

Two features give a fixed alphabet.

* Each edge occurs in $`O(1)`$ triangles of positive weight. Work separately in each of the fixed finitely many cases of the construction, rescaling the sampled variable to $`[0,1]`$. The residual on the edge is affine with fixed **nonzero** slope. Specifying the endpoint cells restricts the parameter to boundedly many intervals of length $`O(1/n)`$. The third position relative to either endpoint is then fixed to that accuracy modulo one, giving the assertion.
* The weights have bounded common denominator independent of $`n`$. In each case the three coordinates modulo one are a uniform shift plus affine functions of the sampled variable with fixed rational coefficients. In the unit square of shift and variable, cell conditions use bounds in $`(1/n)\mathbb Z`$ on those affine forms, taking finitely many possible integer translates. The discard test uses constant midpoint signs on each box and the true signs on the chosen lifts, each fixed by finitely many additional rational linear comparisons (the bounded translates include the section choices). After dilation by $`n`$, the line normals come from a fixed rational list, the right sides lie in a fixed rational lattice. Intersections thus have uniformly bounded denominator, and so do the polygon areas by triangulation. This proves the claim after the scaling by $`N^2`$ and the fixed rational mixing.

Here are the details allowing the denominator in the realization, not just the table, to remain bounded. At each vertex $`x`$, form a graph on its neighbours, joining $`y,z`$ if $`xyz`$ has positive weight. Its maximum degree is bounded by the first feature, so a fixed number $`d`$ of colours suffices in a proper colouring, chosen separately at each $`x`$. Take a fixed multiple $`Q`$ of the common denominator such that every prime power in its factorization into coprime prime powers is at least $`d`$. Use the product of those finite fields as a ring of order $`Q`$.

In [F, §3][F] use two coordinates over this ring in place of the field. At vertex $`x`$ assign to each colour one form $`X+aY`$ with the $`a`$'s pairwise distinct in **each** factor. The form for $`xy`$ uses the colour of $`y`$ at $`x`$. Every fibre of one form has size $`Q`$, and every pair needed together in a triangular patch determines its two coordinates uniquely. In fact the only such pairs are adjacent in the colouring graph. These are precisely the properties used to partition clone edges into the tripartite and bipartite patches there; the ribbon embeddings and the rest of the argument are unchanged. Thus [F, (7)][F] applies with $`D=(e-s)Q^4/2=O(n^2)`$, giving

```math
 \frac{A_{1,b}(g)}{g^{3/2}}\ge
       \frac{2^{3/2}m}{(e-s)^{3/2}}-O(n/\sqrt g).
```

The main term equals the desired constant up to $`O(1/n)`$. Taking $`n=\lfloor g^{1/4}\rfloor`$ proves (1).

## 4. The four-label obstruction

For an edge use one of two prices, depending on its magnitude:

```math
           H(\alpha)=1/3-\alpha,\qquad
           L(\alpha)=-(\alpha-1/3)_+ .
```

Under the independent pair law, given labels, the prices have expectations $`1/12,-1/36`$. Give the high price $`H`$ to same-label edges and the low price $`L`$ to the rest. Every positive triple has total price at most zero. Indeed, one using a high price has flux zero, so $`\sum\alpha\ge1`$ by (5); the others have only nonpositive prices.

In a full packing this gives $`\sum p_i^2\le1/4`$. For at most four labels it forces four equal masses and equality throughout. On $`AAB`$ both unequal-label edges then have magnitude at least $`1/3`$, since below that threshold the low price is strictly less than the high one. On $`ABC`$ all magnitudes are at most $`1/3`$. Thus for each directed distinct-label pair the entire interval $`[-1/3,1/3]`$ is used for $`ABC`$, with its uniform law. Each of the four unordered three-label sets has the same mass: on each unordered edge the sum of its two incident set masses is constant, by symmetry of positions and the equal pair laws. These six equalities on pair sums force all four equal.

Orient the four faces of the label tetrahedron coherently, so that on each common edge the orientations are opposite. For a fixed face and an edge in its direction, take the mean of $`u`$ conditional on that face, reading the vertices in the indicated order. On the other incident face the corresponding mean in its own direction is **the same**: with one common direction the two equally weighted means average to zero. Denote this shared number by $`v_e`$. It satisfies

```math
                           |v_e|\le1/6,
```

since the largest conditional mean on half a uniform interval $`[-1/3,1/3]`$ comes from taking its upper half. This bound allows fractional splitting at each value.

The sum of the residuals on a face in cyclic order is almost surely in $`(-1,1)`$; the endpoints have zero probability by the pair law. Hence (5) determines a single real value. That value is its expectation, the sum of three $`v_e`$'s. Its absolute value is at most $`1/2`$, forcing absolute flux at least $`1/2`$. Formula (6) now gives $`p\ge11/32`$.

At equality all four absolute fluxes are $`1/2`$; each sum attains an endpoint, and all six $`v_e`$'s are $`1/6`$ or all are $`-1/6`$. Thus all coherently oriented fluxes agree. Normalize the phases on the three edges from label zero to zero by rotations. The three remaining phases are now determined, giving (3) up to reflection. This proves Theorem 2 in the first class.

## 5. Measuring imbalance

For clarity, balance in the short class is a necessary condition if one tries to attain $`p=1/3`$ with a full packing, irrespective of the number of labels. In fact switch all signs by any vertex signs, multiplying an edge by the product of the signs at its ends. The probability of a positive edge under the independent pair law must be at least $`1/3`$, since every packed triangle has at least one switched positive edge. Switch by the row of a vertex $`x`$, that is, give $`y`$ the sign of $`xy`$. The average over $`x`$ of the resulting probabilities is $`p`$. At equality almost every such switch is minimizing. For a minimizing switch almost every vertex has positive degree at most $`1/2`$ in probability units. Otherwise one could flip a set of arbitrarily small positive mass on which the degrees exceed $`1/2`$ by a fixed amount, saving a linear amount up to quadratic error. The vertex space is atomless.

The degree of $`y`$ in the switch by $`x`$ is the conditional probability of a positive triangle given $`x,y`$. With labels $`i,j`$ and residual $`u`$, it is

```math
       \sum_l p_l\,\operatorname{dist}(u-\kappa_{ijl},2\mathbb Z),
```

by integrating the next uniform residual in (5). In a short system its limits at $`1/2,-1/2`$ are $`1/2-B_{ij},1/2+B_{ij}`$. Thus all $`B_{ij}=0`$. We now show quantitatively that even in the short class with arbitrarily many circles this attempt cannot succeed.

Use the identity

```math
      2r_{ijkl}=\kappa_{ijk}-\kappa_{ijl}-\kappa_{jkl}-\kappa_{kil},
      \qquad r_{ijkl}\in\mathbb Z.                                 \tag{7}
```

In a short system a nonzero integer here requires **all four** absolute fluxes to equal $`1/2`$, coherently oriented. In particular

```math
   |\kappa_{ijk}|<1/2\quad\Longrightarrow\quad
             \kappa_{ijk}=B_{ij}+B_{jk}+B_{ki},                    \tag{8}
```

by averaging (7). For each pair introduce the three statistics

```math
    \tau_{ij}=4\sum_l p_l\kappa_{ijl}^2,\qquad
    w_{ij}=(1-2\tau_{ij})_+,\qquad
    z_{ij}=\sum_{l:\,|\kappa_{ijl}|<1/2}p_l|\kappa_{ijl}|.
```

Under independent sampling, $`\mathbb E\tau=4(p-1/4)`$ by (6) and $`\mathbb Ez\le3\epsilon`$ by (8).

Assign the price

```math
          F_{ij}(u)=L(\alpha)+w_{ij}(1/3-\alpha)_+ .
```

It lies between the low and high prices. On a positive triple of absolute flux less than $`1/2`$, the sum of prices is at most
$`1-\sum\alpha\le|\kappa_{ijk}|\le B_\triangle`$, where $`B_\triangle=\sum_{e\in\triangle}|B_e|`$. This uses distance to the congruence class in (5).

For a triangle of absolute flux $`1/2`$, orient it so that $`\kappa_{ijk}=1/2`$. Then $`r_{ijkl}\in\{0,1\}`$, and $`r=1`$ forces $`\kappa_{ijl}=-1/2`$. Thus

```math
 \begin{split}
   \tau_{ij}/2+z_{ij}
   &\ge\sum_l p_l |\kappa_{ijl}|
    \ge\sum_l p_l r_{ijkl}-|B_{ij}|\\
   &\ge 1/4-B_\triangle/2-|B_{ij}|.
 \end{split}
```

For the middle inequality use twice the mean negative part minus the absolute mean. It follows that
$`w_{ij}\le2B_\triangle+4|B_{ij}|+4z_{ij}`$.
Consequently on **every** positive triangle the sum of prices is at most

```math
                 \tfrac{10}3 B_\triangle+
                             \tfrac43\sum_{e\in\triangle} z_e,
```

using $`F\le w/3`$ in the second case. Integrated against a packing this costs at most $`22\epsilon`$ by pair domination. The missing pair mass costs at most $`\delta`$ over three positions. Conversely the full independent-pair average gives

```math
      22\epsilon+\delta\ge 3\mathbb EF
       =-1/12+\mathbb Ew/3
       \ge 1/4-\tfrac83(p-1/4).
```

This is (4); the proof never tests a singular packing against a three-variable almost-everywhere identity.

## 6. Equality with any number of short balanced labels

By (4), if $`\epsilon=0`$, the numerator in (2) is at most

```math
                       (21+11b)/32+(1-b)3\delta/8 .
```

The denominator is at least $`1+3\delta/4`$, so equality in the desired score requires full mass. For $`b<1`$ it also requires $`p=11/32`$. Then every $`\tau_{ij}\le1/2`$, by equality in $`\mathbb Ew\ge1-2\mathbb E\tau`$. By (8) all fluxes are zero or of absolute value $`1/2`$, so $`\tau_{ij}`$ is the probability of nonzero flux on the pair.

There is a face with nonzero flux. Since its $`B`$'s vanish, averaging (7) gives a tetrahedron of nonzero $`r`$. Number its labels $`0,1,2,3`$ and normalize the phases there as in (3). With the coherent orientation of positive total flux the four face fluxes sum to $`2`$.

Every further label has a unique slot among the four, meaning that it can replace that label and keep the coherently oriented face fluxes. To see this, sum the four oriented total fluxes obtained by making one replacement in turn, preserving the order of the slots. The faces involving the replacement cancel in pairs. Each tetrahedron retains one old positive face, so its total is either zero or $`2`$ by (7). The sum is $`2`$, proving uniqueness. Each original label has its own slot. By individual rotations a label in slot $`i`$ can be made to have exactly the phases of $`i`$ towards all three original labels outside that slot, since their pair differences are prescribed by those face fluxes.

For two labels in different slots $`i,j`$, their phase differs from the original $`\phi_{ij}`$ by an integer. In fact testing with each of the other two original labels gives the short-flux constraints on their phase difference $`d`$ from $`\phi_{ij}`$:

```math
           |d+1/2|\le1/2,\qquad |d-1/2|\le1/2\quad(\bmod\,2).
```

The two closed arcs intersect in exactly $`0,1`$ modulo two. Hence **three** different slots always have nonzero flux, since adding integer phase shifts to a half-integer leaves a half-integer. On a pair from different slots the other two slots have total mass at most the pair's $`\tau`$, thus at most $`1/2`$. This holds for every pair, so all four masses are $`1/4`$, and the entire nonzero-flux budget of each cross-slot pair is exhausted by those other slots.

It follows that every triangle using exactly two slots has zero flux. For a label $`x`$ in slot $`i`$, use the triangle with the original labels $`i,j`$ for any $`j\ne i`$. The chosen rotations give $`\phi_{xj}=\phi_{ij}`$, so $`\phi_{xi}=0`$. With $`y`$ in slot $`j`$, the triangle $`x,i,y`$ now gives $`\phi_{xy}=\phi_{iy}=\phi_{ij}`$, eliminating the possible extra unit. Finally two labels in one slot have phase zero between them by using any outside label. They can therefore be merged, as asserted.

This proves Theorem 2. It leaves open the optimum with unrestricted transport signs; in particular the short-flux condition is a genuine restriction, not a choice of representatives.

[F]: how-many-triangles-can-be-one-sided.md
