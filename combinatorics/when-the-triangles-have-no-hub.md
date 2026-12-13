# When the triangles have no hub

## Three long strips in a triangulated projective plane

*Research manuscript. Proposed proofs, not externally refereed. No priority claim.*

**导读。** 射影平面上两条单侧回路一定相交。许多三角回路几乎总有一个公共顶点；这篇研究的是反面。极值 $`m+3`$ 恰有两张无标号的图。离极值固定步数，长条带的个数按一条明确的分布在一、二、三之间选；离极值的步数也趋于无穷，则几乎必有三条。条带围住三角形，或者共用一个端点，各有两种拓扑类型。它们的长度像把一根木棍随机折两次。在面数极多、单侧三角相对稀疏时，不存在公共点的概率等价于 $`(5083/810)j^3(25/52)^j`$。

## 1. Results

Consider a uniform flag-rooted simplicial triangulation of the projective plane with $`2m`$ faces. Equivalently, give unrooted types weights $`1/|\operatorname{Aut}|`$ and normalize, since there are $`12m`$ choices of flag and the flag stabilizer is trivial. Here a **triangle** means a simple one-sided triangular circuit, counted once. Other triangular circuits will be qualified. Condition on the number $`j`$ of triangles. Call a vertex common to them all a **hub**. Write

```math
 Z_{m,j}=\sum_{A(M)=j,\,m(M)=m}\frac1{|\operatorname{Aut}M|},
 \qquad N_{m,j}=\sum_{\substack{A(M)=j,\,m(M)=m\\\text{no hub}}}
                          \frac1{|\operatorname{Aut}M|}.
```

We use [The projective triangle polynomial](the-projective-triangle-polynomial.md), [Two windows before the triangle jump](two-windows-before-the-triangle-jump.md), and [The hub and the chambers](the-hub-and-the-chambers.md), respectively [P], [W] and [H]. For $`m\ge8`$ the maximum is $`m+3`$, by [P]. For $`j>m`$ a hub is impossible. For $`1\ll j\le m`$, [H] shows that almost surely there is a unique hub, with exponentially small exceptional probability. We determine the cost and structure of having **no** hub. In particular this does not include cases with two common vertices.

An edge $`e`$ is thick if its triangle multiplicity $`p_e`$ is at least 12. The particular cutoff is inessential. Put $`D=m+3-j`$. The asymptotics below always have $`j\to\infty`$.

**Theorem 1 (the high end).** For every $`m\ge8`$ there are exactly **two unrooted maps** attaining $`j=m+3`$, both of automorphism order four. Section 3 constructs them. For every fixed integer $`D\ge0`$,

```math
 \begin{split}
 N_{m,j}&\sim m^D\sum_{h=1}^{\min(3,D+1)} b_{D,h},\\
 b_{D,h}&=\frac{C_h\,2^{D-h+1}}{(h-1)!(D-h+1)!},
             \qquad (C_1,C_2,C_3)=(1/2,1,1).
 \end{split}                                                       \tag{1}
```

Given no hub, the limiting probabilities for the number $`h`$ of thick edges are proportional to these summands. For $`h=2`$ the two edges touch; for $`h=3`$ they form a triangle graph or a claw. Given $`h`$, in uniform random order the fractions $`(p_e/j)`$ converge to the uniform law on the $`(h-1)`$-simplex.

For example at $`j=m`$, by [P, (11)] the entire mass is asymptotic to $`2^m/(4m)`$, whereas the no-hub mass is asymptotic to $`11m^3/3`$. The limiting probabilities within the latter are $`2/11,6/11,3/11`$.

Use the notation

```math
 \begin{gathered}
 \rho=27/256,\quad v=z(1+v)^4,\quad v(0)=0,\quad
 y=(1-v)(1+v)^2,\quad d=y-1,\quad x=d/y,\quad P=1-zy/d,\\
 R(z)=d/(zy^3),\qquad \mathcal A(z)=(2+R(z))/3,\quad
 R(0)=1,\quad R(\rho)=135/128,\qquad
 x(\rho)=5/32,\quad P(\rho)=13/40 .
 \end{gathered}
```

Let $`\nu(z)=zx'(z)/x(z)`$, increasing strictly from 1 to $`27/10`$. When $`D\to\infty`$, define $`\zeta\in(0,\rho]`$ by

```math
                    \nu(\zeta)=\min\{m/(j-1),\,27/10\}.
```

**Theorem 2 (three strips).** Throughout $`D\to\infty`$,

```math
 \boxed{\quad N_{m,j}\sim\frac{j^2}{2}\mathcal A(\zeta)\,[z^m]x(z)^{j-1}.\quad} \tag{2}
```

There are three thick edges with probability tending to one given no hub. There are four types. For the triangle graph distinguish whether its circuit is essential or contractible. For the claw, the circuit through the three leaves is essential; the centre sees three terminals on its six-sided cut, either alternating or consecutive. In the order

```math
   \text{alternating claw},\quad \text{essential triangle},\quad
   \text{consecutive claw},\quad \text{contractible triangle},
```

the probabilities, up to $`o(1)`$, are proportional to

```math
                         1,\quad R(\zeta),\quad 3,\quad R(\zeta).      \tag{3}
```

The uniform simplex law of Theorem 1 holds conditionally on each type, in fact with exact uniform finite compositions as in §4. For fixed $`D\ge2`$ and given $`h=3`$, (3) holds with $`\zeta=0`$.

In particular if $`m/j\to\infty`$, then

```math
 \Pr(\text{no hub}\mid A=j)\sim
                  \frac{5083}{810}\,j^3\left(\frac{25}{52}\right)^j . \tag{4}
```

For $`m/j\to t\in(459/130,\infty)`$, multiply that equivalent by
$`((t-459/130)/(t-27/10))^{5/2}`$. Everywhere in the range of (2) the equivalent for this probability is (2) divided by $`[z^m]P(z)^j/(4j)`$. These coefficient formulas need no separation from either of the stable scales.

**Theorem 3 (the poles).** For fixed $`D`$ set $`\zeta=0`$. In either theorem, conditional on no hub, at every vertex $`b`$ of the thick-edge graph,

```math
           \frac{\deg b}{j}=
            \ell(\zeta)\sum_{e\ni b}\frac{p_e}{j}+o_{\mathbb P}(1),
       \qquad
           \ell(z)=1+\frac{z}{2x(z)}F''(1),                         \tag{5}
```

where $`F`$ is the polygon series of §4 and the derivatives are in its extra variable. The endpoints are $`\ell(0)=1,\ \ell(\rho)=27/20`$. The largest degree elsewhere is $`O_{\mathbb P}(\log m)`$. For instance in (2), if $`j/\log m\to\infty`$, the maximum divided by $`j\ell(\zeta)`$ tends in probability to one given a claw, and in distribution to $`1-\min_i U_i`$ given a triangle graph, with $`U`$ uniform on the two-simplex.

## 2. A canonical contraction

The complement of a one-sided simple circle is a disc. Hence any two triangles meet, and, in a simplicial map, share a vertex. We first work deterministically in the absence of a hub.

* Fix a triangle and for each of its vertices $`a`$ fix a triangle avoiding $`a`$. Every triangle contains one of the at most nine pairs from $`a`$ to a vertex of its chosen avoiding triangle.
* Every triangle meets the endpoint set of any edge of multiplicity at least four, since the third vertices are all different. Two such edges must meet, by applying this to all triangles on the second edge.
* Thus the thick edges form a triangle graph or a star, and a star has at most three leaves since all must lie on a triangle avoiding the centre.

In particular $`1\le h\le3`$ for $`j>99`$.

### The full strip of an edge

Take an edge $`ab`$ with $`p\ge4`$ triangles. In the double cover, the sphere, the edge has copies $`a^+b^+,a^-b^-`$. The triangles give $`p`$ paths of length two from $`a^+`$ to $`b^-`$ by distinct middle vertices, and their translates from $`a^-`$ to $`b^+`$. The two path systems are vertex-disjoint, since each middle vertex downstairs is different and each path lifts with two distinct copies. The first system divides the sphere into $`p`$ quadrilateral discs. The other system lies in one of them, the outside. The edges $`a^+b^+`$ and $`a^-b^-`$ lie on that side as well. The union of the remaining $`p-1`$ closed cells projects injectively: the translated union is connected and misses the first system (the first system lies outside it, by the same choice of outside), hence lies in the open outside. This gives a disc with rim $`aXbY`$, subdivided by a linear stack of paths $`ax_i b`$ from $`x_1=X`$ to $`x_p=Y`$, up to reversal.

Each cell has no chord $`ab`$, and no interior vertex seeing both poles $`a,b`$, since it would supply another path. Conversely these are all its restrictions. Call such an ordered quadrilateral a **panel**. It has mass $`x(z)`$, giving each face weight $`\sqrt z`$, by [P, §2.1]. Its size is half its face count, one plus its number of interior vertices. The unique minimum panel has the other diagonal, joining its two intermediate vertices.

Any triangle meeting an interior vertex of the strip must be among the displayed triangles $`abx_i`$. Indeed it must use $`a`$ or $`b`$. If it uses only one, its edge from the interior vertex to the remaining vertex is in the strip, and the closing spoke must be there too: at a rim vertex other than the poles the spoke is a rim edge. The circuit would be contractible. In particular every strictly intermediate $`x_i`$ belongs to just its one triangle. The two rim intermediates may have other incidences.

The open strips of distinct thick edges are disjoint. The boundary of a second cannot enter the first interior. Its poles are in several triangles, and its rim intermediates, if inside, would have to be private $`x_i`$ of the first strip, whose unique triangle $`abx_i`$ contains no other thick edge. The boundary edges cannot cross the first rim or enter its interior between rim vertices: such an edge belongs to a triangle of the second thick edge, while an interior edge with rim endpoints could only be $`XY`$ or $`ab`$, both impossible. In fact an $`XY`$ in the strip would cross an intermediate path. Thus if the interiors met, connectedness in each direction would force equal discs, hence equal thick edges: the two edges share one pole and the opposite corner of the quadrilateral is forced.

### Reducing and expanding

Replace the full strip at each thick edge by a stack with $`p=12`$, all eleven panels minimal, keeping the rim. This and its inverse introduce no loops or duplicate edges: new interior vertices are private, no panel contains $`ab`$, and no diagonal $`XY`$ across the entire stack is inserted. A replacement stack can have any $`p\ge12`$ and any panels. The same argument about triangles applies after replacement, since the new paths have the same relative homotopy class. Triangles not meeting the strip interior are unchanged. Other thick edges keep their multiplicities; a new spoke to a private intermediate has multiplicity one, and no other pair can gain thickness. The outermost paths are still the prescribed ones, as seen by lifting again. There is no new hub: if one existed it would be a pole of the changed strip, common also before replacement. The operations are simultaneous and inverse up to the recorded panel data.

Write $`M_0`$ for a reduced map, $`j_0=A(M_0)`$, $`m_0=m(M_0)`$, and

```math
         r=j_0-11h,\quad k=m_0-11h,\quad d_0=m_0+3-j_0.
```

By the nine-pair observation $`j_0\le108`$; also $`j_0\ge12h-\binom h2`$, so $`r\ge0`$. Let $`F_{h,r}(z)`$ count these reduced maps with weight $`z^k/|\operatorname{Aut}M_0|`$. Laurent powers bounded below cause no difficulty. The no-hub series for $`h`$ thick edges is exactly

```math
   \sum_r u^r F_{h,r}(z)
            \left(\sum_{n\ge11}(u x(z))^n\right)^h .                  \tag{6}
```

Here $`n=p-1`$. Indeed contraction is canonical. Choose orders of the two poles and the two rim intermediates for each strip on a representative of the reduced type. Ordered panel fillings then have trivial relative stabilizer. The automorphism group of the reduced type acts on the decorations, with reversals of the orders where required. It is exactly the stabilizer of a decoration in this action that gives the automorphism group of an expanded map: maps fixing a cell rim pointwise fix the cell by face propagation. This proves the weight rule by the orbit formula, with no freeness assumption.

All the reduced series have the tail bound

```math
                \rho^k[z^k]F_{h,r}(z)=O((1+k)^{-5/2})\quad(k\ge0).  \tag{7}
```

Indeed they are bounded up to fixed shifts by the counts with one marked triangle. The latter have the bound by [P, §4.1], equivalently the estimate at $`u=1`$ for $`12E_u`$: its rational expression in $`v`$ has zero first derivative at $`v=1/3`$ and is otherwise regular on the closed disc in $`z`$, with the slit continuation of [W, §2]. The first possible nonintegral power at the singularity is $`3/2`$.

## 3. Extremal cores

For $`j>10`$, [P, (11)] gives $`D\ge0`$, with mass $`1/2`$ at $`D=0`$ and $`2m+O(1)`$ at $`D=1`$. For the second assertion, $`x=z+2z^2+\cdots`$, the order-$`-2`$ factor in that formula has leading coefficient 6, and the order-$`-1`$ factor has leading coefficient 24. After division by $`12j`$ the first contributes $`m+O(1)`$ and so does the second.

In (6) every reduced type contributes its weight times

```math
         \binom{j-r-11h+h-1}{h-1}\,[z^{D-d_0}](x/z)^{j-r}           \tag{8}
```

for all sufficiently large $`j`$. This implies $`d_0\ge h-1`$. Indeed $`d_0\ge0`$ already by $`j_0\ge12`$, and $`d_0=0,\ h\ge2`$ would give unbounded mass at $`D=0`$. Likewise $`d_0=1,\ h=3`$ would give at least quadratic growth at $`D=1`$. All terms are nonnegative. Let $`C_h`$ be the sum of weights of reduced maps with $`d_0=h-1`$. There are only finitely many reduced maps with $`d_0\le D`$ at any fixed $`D`$, by the bound on $`j_0`$. Thus (8) gives (1), since at fixed $`t\ge0`$ the coefficient of $`z^t`$ in $`(x/z)^{j-r}`$ is asymptotic to $`(2j)^t/t!`$. In particular $`C_1=1/2`$ and $`2C_1+C_2=2`$. We will compute $`C_3`$ geometrically. Also (8) gives the uniform composition assertion: for each core and an ordering of its edges, lengths $`n_e\ge11`$ with prescribed sum $`j-r`$ contribute equally. Randomly ordering the thick edges on outputs gives the same law by orbit counting. The rescaled compositions converge by Riemann sums to the uniform simplex law.

### The two maps at the very top

Here is a construction not requiring the cutoff 12. Put $`p=m-3\ge5`$. Take a minimum stack of $`p-1`$ panels with poles $`a,b`$, outer paths $`aXb,aYb`$. The complementary Möbius band is made by identifying $`a_1b_1`$ with $`a_2b_2`$ matching names on the hexagon

```math
                       a_1,b_1,Y,a_2,b_2,X.
```

Glue its remaining rim to the stack. Use interior vertices $`u,v`$ of the hexagon and the six faces

```math
         a_1 b_1 u,\quad a_1 X u,\quad b_1 u Y,\quad
         a_2 b_2 v,\quad a_2 Y v,\quad b_2 v X .
```

Complete the quadrilateral $`X,u,Y,v`$ by **either** diagonal. These are simple triangulations: the edges to $`u,v`$ see at most one copy of each pole, and the other diagonal of the stack rim is absent inside it. The $`p`$ paths give triangles because they connect opposite lifts relative to $`ab`$. By §2 any further triangle meets exactly one pole. For pole $`a`$ the relevant edges in the hexagon are exactly those from $`\{X,u\}`$ to $`\{Y,v\}`$, and for $`b`$ those from $`\{u,Y\}`$ to $`\{v,X\}`$, by passage from one copy to the other. Thus there are six more, including two from the chosen diagonal, giving $`j=m+3`$.

Every edge except $`ab`$ occurs in at most three triangles, by these lists. The two models differ intrinsically by the presence of $`XY`$, where $`X,Y`$ are the end intermediates in the canonical stack. Their automorphism groups each have order at most four: ordering the poles and ordering the ends fixes the stack pointwise and hence the entire map. Together they already account for the exact mass $`1/2`$, so the bound is attained in both cases and these are all the models.

## 4. All maps with three thick edges

We give the complete series with the three lengths kept separate. Use $`c=\sqrt z`$, the weight of one face, and $`D_l`$ for the disc series with specified cyclic boundary of length $`l`$, including $`D_2=1`$ for an empty edge. From [P, §2.1]

```math
 \begin{gathered}
 D_3=cy,\quad D_4=d+D_3^2,\quad
 D_5=(1/c+D_3)D_4-2D_3,\quad
 D_6=(1/c+D_3)D_5-2D_4-D_3^2,\\
 F(s)=\sum_{l\ge2}D_l c^{l-2}s^{l-1},\qquad F'(1)=1/(1-P).
 \end{gathered}
```

In the next table multiply the last column and $`u^r`$ by $`\prod_{i=1}^3 (u x)^{n_i}`$, summing over all ordered $`n_i\ge11`$. In the aggregate each row counts its own class with inverse-automorphism mass. A uniform random ordering can always be used for the lengths.

```math
\begin{array}{c|c|c}
\text{type}&r& F_{\rm type}(z)\\ \hline
\text{alternating claw}      &1&1/6\\
\text{essential triangle}    &1&d/(6zy^3)\\
\text{consecutive claw}      &3&x^2/2\\
\text{contractible triangle} &3&d^3/(6zy^5)
\end{array}                                                        \tag{9}
```

The rows for each $`r`$ sum to $`F_{3,r}`$. In particular $`k=r-1`$ gives $`d_0=2`$ and the four leading coefficients there sum to $`C_3=1`$.

### Two gaps

The first gap is between stacks with a common pole $`o`$ and two adjacent target terminals $`a,b`$ joined by an edge. Their last paths $`aXo,bYo`$ facing one another may have the same intermediate, leaving just the triangle-shaped disc $`aXb`$ and a common spoke $`Xo`$. Otherwise fill the pentagon $`a,X,o,Y,b`$, forbidding $`ao,bo`$ and any further common neighbour of $`o`$ with either target. The mass of the two options together is

```math
                            J=\frac{d}{c y^2}.                       \tag{10}
```

Indeed with only the two direct edges forbidden, inclusion-exclusion gives $`T_5=D_5-2D_3D_4+D_3^3`$. Strip off all successive intervening two-step paths from $`o`$ to each target, starting with the supplied outer ones. Within either family the spokes are linearly ordered. Between families paths cannot intersect except at $`o`$ or at the shared last intermediate: at a shared intermediate the three spokes separate the sectors, so on each side all other paths are on the outside. The stripped stacks each have arbitrary panel count starting at zero, giving $`1/(1-x)=y`$. For a merged end they cannot both have zero panels, since $`X,Y`$ were distinct on the original pentagon. Conversely this is the only restriction on the two stacks: when just one has positive length its last path can use the other initial intermediate. Thus $`T_5=y^2J-D_3`$, giving (10).

The second gap is a cyclic set of three pairs on three terminals $`a,b,c'`$. Each pair has a last path between them. Either a single vertex sees all three terminals, closing the middle with three spokes, or there is a hexagon alternating terminals and distinct intermediates. In the second case forbid all terminal-terminal edges and any further common neighbour of a terminal pair. Together the mass is

```math
                             J_6=\frac{d}{zy^3}.                     \tag{11}
```

With only direct edges forbidden the hexagon count is
$`T_6=D_6-3D_3D_5+3D_3^2D_4-D_3^4`$.
Strip off stacks as before. A shared end for two pairs sees all three terminals and hence is the last for all three. The middle then has no face. In this case at most one stack can have zero length, since the initial intermediates were distinct, so $`T_6=y^3J_6-1-3(y-1)`$. Substitution proves (11). All these counts are with specified orders; they introduce no extra symmetries. A pole/target path shared at an end simply uses the same spoke in the two adjacent pieces.

### Claws

Write $`a`$ for the centre and $`b,c',d'`$ for the leaves. Every triangle avoiding $`a`$ must be the circuit through the leaves, by thickness. Since there is no hub it exists. Cut on this circuit with starting vertex, direction and local side, a mark with twelve choices, to obtain a hexagon with antipodal pairs identified. By [P, §2] the rim has no chord and no interior vertex sees two antipodal terminals. The centre sees one copy of each leaf. The three spokes split the disc into sectors.

If the three terminals seen are alternating (two choices), each sector is a quadrilateral with poles $`a`$ and the intervening, unseen terminal. Both end paths are already there along its boundary. Every other common neighbour in this sector gives a triangle through the corresponding thick edge, and all are obtained: the two-step path must end at the unseen lift. Hence the whole sector is one stack with $`n_i=p_i-1`$ panels. There are three triangles using two thick edges, one per pair, since the seen terminals are pairwise at distance two. With the leaf triangle included this gives $`j=\sum n_i+1`$, the first row of (9).

In the consecutive case (six choices), in cyclic order write the seen terminals as $`b,c',d'`$, the unseen ones as $`\bar b,\bar c',\bar d'`$. The two short sectors are triangle-shaped discs. In the last sector

```math
                      a,d',\bar b,\bar c',\bar d',b
```

run the three stacks from $`a`$ to the three unseen terminals. There is a boundary path via $`d'`$ for $`\bar b`$, and via $`b`$ for $`\bar d'`$. The remaining spaces are precisely the two gaps (10), between successive targets. Indeed the paths arrive in the target order by separation; each family stretches between its extreme spokes. A target has at least twelve paths, so no identification across both its ends is possible. On reassembly there is no forbidden rim chord or antipodal exposure: the end panels at $`d'`$ and $`b`$ can meet only their respective adjacent unseen terminal, all other panels have just one terminal, and each gap meets only two consecutive unseen terminals. The only triangle using two thick edges is $`abd'`$; therefore $`j=\sum n_i+3`$. This gives $`6D_3^2J^2/12=x^2/2`$. In both cases no other triangle could avoid the centre except the leaf triangle, and those through the centre must meet that leaf triangle.

### Triangle graphs

Write $`a,b,c'`$ for the three poles. Every triangle must contain at least two of them, since it must meet all three thick edges. If their circuit itself is essential, cut along it with the same twelve choices as above. For each pole pair a triangle with a new third vertex uses an interior path joining two rim terminals at distance two, as in [P, §2]. In a hexagon these skips cannot interlace: crossing paths with distinct intermediates are impossible, and a shared intermediate would see four terminals, including an antipodal pair. Since all three pairs are required, the skips must be the three sides on alternating terminals (two choices). Each side already has its initial path via the intervening rim terminal. The three stacks therefore have their full $`p_i-1`$ panels each; their remaining gap is (11). Every resulting disc is admissible: rim terminals not among the alternating three occur only in their own first panels, and no extra direct edge between the three is allowed. Here $`j=\sum n_i+1`$, giving $`2J_6/12`$.

Finally suppose the circuit on the poles is contractible. It bounds an ordinary disc, counted by $`D_3`$. The other side is a Möbius band. The middle vertices of the triangle paths are all on this other side, and the paths lift to spanning arcs of its infinite strip. Label upper lifted terminals by the integers in the periodic order $`a,b,c'`$, and place the translates on the lower rail by the generator $`T:(s,t)\mapsto(s+3/2,1-t)`$ on $`\mathbb R\times[0,1]`$. Each path goes from its upper endpoint to a lower endpoint at displacement $`1/2`$ or $`-1/2`$. Indeed its interior is disjoint from nontrivial translates of itself, since it projects to a simple arc. Displacement greater than $`3/2`$ forces crossing with its backward translate, by reversed endpoint order; for displacement below $`-3/2`$ use its forward translate. Equality would repeat the vertex label.

Consequently the stacks in this strip alternate, meeting successively at an upper and a lower terminal. Distinct paths sharing an intermediate must have a common terminal: at most three distinct pole labels can occur, and an off-rim vertex has at most one edge to each. The shared path ends then merge exactly as in (10). Between the stack from an upper terminal $`i`$ to lower $`i+1/2`$ and the next stack from $`i+1`$ to the same lower terminal lies the gap (10), and likewise with the rails reversed. These exhaust the strip by separation. Modulo $`T`$ there are three stacks and three gaps. Conversely a period of these pieces makes that band; there are no additional edges between terminals, and each intermediate that is shared at an end sees three different labels. Other vertices in panels and gaps see at most one copy of each label. Distinct gaps are separated by stacks of positive length; a shared last spoke belongs to a single gap and its two stacks, and there are no identifications across a stack. This verifies simplicity under projection. The path families are exactly the prescribed spanning two-step paths, by the prohibitions within each gap and panel. Thus $`j=\sum n_i+3`$. Ordering the three poles fixes a boundary edge with its ordinary disc side and hence fixes a flag. Conversely this order specifies the peripheral labelling just used; reversing the order is counted, not quotiented a second time. The last weight is $`D_3 J^3/6`$. This completes (9).

## 5. Conditioning on the size

A panel chosen at $`0<s\le\rho`$ assigns each ordered type of size $`l`$ probability $`s^l/x(s)`$. At zero use the minimum panel. We need the one-coordinate conditioned-sum estimates of [H, §4]. We record the substitutions and the uniformity for an extra bounded-in-law piece.

At $`\rho`$, the panel size $`L`$ has generating function

```math
 \frac{x(\rho w)}{x(\rho)}
   =1-\nu_*(1-w)+\tau_x(1-w)^{3/2}+O((1-w)^2),\quad
 \nu_*=\frac{27}{10},\qquad \tau_x=\frac{18}{5}\sqrt{\frac32}.        \tag{12}
```

Indeed $`y'(z)=(1+v)^6`$ and $`v=1/3-\sqrt{8/27}\sqrt{1-w}+O(1-w)`$. The slit continuation in [W, §2] applies. Thus

```math
 \Pr_\rho(L=l)\sim a_x l^{-5/2},\qquad a_x=3\tau_x/(4\sqrt\pi).
```

The mean at $`s`$ is $`\nu(s)`$, strictly increasing by the variance identity. The two lowest masses come from $`x=z+2z^2+O(z^3)`$; hence the lattice has span one and $`\nu(s)=1+2s+O(s^2)`$ at zero.

Let $`S_n`$ be the sum of $`n`$ independent panel sizes. For $`n=j-1,\ D\to\infty`$, fixed integers $`b,t`$, the following assertions hold:

```math
 \begin{split}
 \Pr_\zeta(S_{n+b}=m-t)&\sim\Pr_\zeta(S_n=m),\\
 \Pr_\rho(S_n=m)&\sim a_x n (m-\nu_* n)^{-5/2}
                  &&\text{if }m-\nu_*n\gg_{\rm lim} n^{2/3}.
 \end{split}                                                       \tag{13}
```

Here $`\gg_{\rm lim}`$ means that the ratio tends to infinity. In the first line a stronger form holds: for nonnegative weights $`w_t\ll(1+t)^{-5/2}`$, $`t\ge0`$, the ratios converge to one in weighted $`L^1`$, including for weights varying under this envelope.

Here are details. The proof of [H, Lemma 4] for the size coordinate uses only a positive $`l^{-5/2}`$ tail equivalent, the slit expansion at order $`3/2`$, span one and positive masses at one and two. At critical tilt, Fourier inversion with modulus bound $`\exp(-c_0|\theta|^{3/2})`$ near zero, and strict contraction away from zero, gives the local stable law at scale $`n^{2/3}`$ with strictly positive density on compact intervals as in [H]. Fixed shifts do not change that equivalent. Below the critical mean use $`\zeta`$ with mean $`m/n`$. For $`\lambda=\log(\rho/\zeta)`$ with $`n^{2/3}\lambda=O(1)`$, the change of measure at that mean is bounded above and below by (12), and its factor for fixed shifts has ratio tending to one. In this regime the maximum local mass under the tilt is $`O(n^{-2/3})`$: near zero the modulus is bounded by

```math
      \exp(-c_0\theta^2\max(\lambda,|\theta|)^{-1/2})
```

by comparing sizes up to the reciprocal maximum against size one in the squared characteristic function. For $`n^{2/3}\lambda\to\infty,\ \lambda\to0`$, this same bound gives Gaussian inversion at scale $`\sqrt n\,\lambda^{-1/4}`$ up to a constant factor; the variance is of order $`\lambda^{-1/2}`$ and the normalized third-order error is $`O(n^{-1/2}\lambda^{-3/4})`$. At interior parameters the usual scale is $`\sqrt n`$; near zero it is $`\sqrt{n\zeta}`$, tending to infinity since $`D\to\infty`$. At this end use the two first masses for a bound $`\exp(-c_0\zeta\theta^2)`$ and centred third moment $`O(\zeta)`$. In each of these cases the mean local mass and the uniform local upper bound are comparable, so weighted convergence follows by truncation. The same estimates apply after changing $`n`$ by a bounded amount.

For $`B=m-\nu_* n\gg_{\rm lim}n^{2/3}`$, the second line of (13) is the single-large-summand estimate [H, (12)] with $`a_x,\nu_*`$ replacing its constants. To recall its proof, designate a summand at least $`B/100`$. The residual size required there divided by $`B`$ tends in probability to one, with associated mass bounded by $`C B^{-5/2}`$ on the indicated event. The chance of another such summand among the others is $`O(n B^{-3/2})`$. With no such term, split in halves: one needs excess $`B/2`$ and the other pays local cost $`O(n^{-2/3})`$. Exponential Markov on the truncated half at $`10\log(B/n^{2/3})/B`$ gives $`O((B/n^{2/3})^{-5})`$, since the centred linear term is nonpositive and the truncated second moment is $`O(B^{1/2})`$. This is negligible after the local cost. For weighted convergence, $`0\le t\le B/2`$ gives bounded ratios by the same equivalent. The rest costs $`O(B^{-5/2})`$ before division since the probabilities sum to at most one. This proves all assertions in (13).

### Applying the estimates to the cores

Write $`d_h=h-1`$, and for each $`r`$ put $`k_*=r-3+d_h`$. The reduced series starts no earlier than $`k_*`$, by §3. For $`h=3`$ use the four rows individually. Equations (7) and (13) give

```math
 \frac{[z^m]F_{h,r}(z)x(z)^{j-r}}{[z^m]x(z)^{j-1}}
       =x(\zeta)^{1-r}\zeta^{k_*}
          \left(\sum_{t\ge0}\zeta^t[z^{k_*+t}]F_{h,r}(z)+o(1)\right). \tag{14}
```

Indeed the sum before approximation has each summand multiplied by the corresponding local probability ratio with fixed count displacement $`1-r`$ and size displacement $`k_*+t`$. Its weights satisfy the envelope in (13). Thus the right side is $`O(\zeta^{h-3})`$. The length compositions have order $`j^{h-1}`$; for $`h<3`$ their contribution relative to the scale in (2) is $`O((j\zeta)^{h-3})=o(1)`$, since $`j\zeta\to\infty`$.

For $`h=3`$ the right sides of (14) for (9) are

```math
            \frac16,\quad\frac{R(\zeta)}6,\quad\frac12,\quad
            \frac{R(\zeta)}6
```

up to $`o(1)`$. All four composition counts are asymptotic to $`j^2/2`$. This proves (2) and (3); their fixed-$`D`$ version follows from (8) and the four first coefficients. More precisely, for any fixed row the external piece left over after the strips has size $`k`$, and its law including shape is within $`o(1)`$ in total variation of the Boltzmann law given by that row of (9) at $`\zeta`$. Indeed (14) was proved in absolute sum and after removing $`\zeta^{k_*}`$ each of the four series has a positive constant term. This law uses exactly the order conventions of (9), i.e. the appropriate uniform marking. Conditional on that piece and the lengths, the panels have the law of independent panels conditioned on the remaining total size. For fixed $`D`$ only finitely many external sizes are possible.

For (4) divide by [H, (2)]. In the regime $`m/j\to\infty`$ apply both single-large-summand equivalents, (13) for $`x`$ and [H, (12)] for $`P`$; the tail constants have ratio $`13/27`$. The prefactor after removing $`j^3(x(\rho)/P(\rho))^j`$ is

```math
                  \frac{2\mathcal A(\rho)}{x(\rho)}\frac{13}{27}
                   =\frac{5083}{810}.
```

For a finite limiting ratio above the larger mean $`459/130`$, retain the two different excesses in the local probabilities, obtaining the stated factor.

## 6. Vertex degrees in the exceptional geometry

In a panel mark by $`s,t`$ the numbers $`L_1,L_2`$ of **interior** neighbours of the two poles. No such neighbour belongs to both lists. Removing the two pole fans leaves a polygon from the two paths via these neighbours between the other corners. The zero-zero case leaves an empty edge. Conversely either path together with its pole can be coned back independently. Thus the series is

```math
     z\sum_{i,k\ge0}D_{i+k+2}\,c^{i+k}s^i t^k
       = z\,\frac{F(s)-F(t)}{s-t}.
```

It gives $`x=zF'(1)`$ and the pole increment $`1+\mathbb E_\zeta L_1=\ell(\zeta)`$ of (5). At $`\rho`$, $`F'(1)=40/27`$, $`F''(1)/2=14/27`$ by [H, §3].

The increments have uniformly exponential tails even conditional on each individual panel size. Indeed by [H, (7)] the last series is $`z/(1-\mathcal P(z;s,t))`$ with $`\mathcal P`$ the two-rail series there. For $`s=t=1+\epsilon`$ with small fixed $`\epsilon>0`$, that denominator stays away from zero on $`|z|\le\rho`$ by positivity and $`\mathcal P(\rho;1,1)=13/40`$. The slit expansion in [H, §3] still has no power $`1/2`$, hence the coefficients are $`O(\rho^{-l}l^{-5/2})`$. Divide by the exact-order untilted coefficients of (12). The finitely many small sizes cause no problem. The other two corners also have uniformly exponential degree tails under fixed size. To see this, relax to all quadrilaterals and mark the interior neighbours at $`X`$ on $`a,X,b,Y`$. Without $`XY`$, removing $`X`$ with $`r`$ such neighbours leaves a polygon of length $`r+3`$, contributing $`c^{r+1}D_{r+3}`$; the marked sum is $`(F(s)-s)/s^2`$. With $`XY`$ one has two triangles cut along that edge, and deleting the corner in each gives the product $`(cF(s)/s)^2`$, including the empty-edge case. The same transfer and division apply. All these bounds cover zero tilt by taking the minimum panel.

When $`D\to\infty`$, by §5 it suffices to condition on bounded external size and any fixed row of (9). For each of the three lists of panels, the sum of its pole increments differs from the list length times $`\ell(\zeta)`$ by $`o_{\mathbb P}(j)`$, simultaneously at both ends. Indeed before conditioning on the total, deviations by any fixed positive fraction of $`j`$ cost $`\exp(-c_1 j)`$ uniformly in the lengths, by the exponential moments. The local cost of the total is at worst polynomial in $`j`$ in all regimes of (13) except possibly the large-excess case. In that case use the proof there: the conditional law is within $`o(1)`$ in total variation of independent critical panels except for a uniform designated index whose panel is assigned the remaining size. This follows from the bounded density on the designated-large event, tending to one after normalization, and negligible double counts. The remaining increment is tight by the fixed-size exponential bound. Thus no relation between $`\log m`$ and $`j`$ is needed. Each strip has exactly $`n_e+1`$ intermediate neighbours of a pole and the additional interior neighbours just counted. Overlaps between its contributions and those of the external piece or other strips are confined to the rim. A pole that also occurs as a rim intermediate on another strip can gain neighbours there in one end panel; their number is tight by the other-corner estimate just proved. This proves (5). For fixed $`D`$, use (8) instead: only boundedly many nonminimum panels or external vertices occur and the same conclusion follows.

For the maximum elsewhere it suffices to bound the maximum degree within each panel. Cone its four-edge rim to obtain a sphere with $`2(l+2)`$ faces for a panel of size $`l`$. A distinguished cone vertex with ordered rim has at most polynomially many markings and removes all automorphisms. By [Degree extremes, (3)](degree-extremes-on-surfaces.md) the probability of degree at least $`b`$ anywhere on the sphere is at most $`C(l+2)\exp(-c_2 b)`$. The ratio of total rooted sphere counts with this many possible markings to the panel count is polynomial by [Simple counts, §3](simple-counts-and-short-cycles.md) and (12). Thus a polynomial in $`m`$ times this exponential bounds the conditional tail on each panel, for any realizable size at most $`m`$. Sum over at most $`m`$ panels. A nonpole meets at most two panels in any strip; the external part is tight. This proves the remaining assertion of Theorem 3, and the maximum laws follow by the continuous mapping theorem.

The exceptional geometry differs from a single centre in more than its probability. At $`m/j`$ well above the critical ratios, the three incident fractions at a claw add to one, while at a triangle each pole misses a random macroscopic strip. Neither conclusion follows just from knowing the exponential rate for failure of the hub.
