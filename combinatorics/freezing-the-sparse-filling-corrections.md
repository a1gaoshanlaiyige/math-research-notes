# Freezing the sparse filling corrections
## A common set approximation up to the lower edge of the window

*Research manuscript · 13 December 2026. Proposed proof; not externally refereed. No priority claim.*

**中文导读。** 给每个三角形一个独立的出生时刻。在整个过程的前半段，一个三角圈可能先借助折叠填上，稍后才有不折叠的填法。这样一来，两类填法能覆盖的圈集之差未必随时间增大。本文用两个只增不减的集合来逼近这些差集。误差数的是在任何时刻、任何预算下曾经判错过的圈，不是只数某一帧的误差。第一批约有常数乘 $n^{3/2}$ 个圈，来自把球面上两个点认在一起；再下一批只有常数乘 $n$ 个圈，来自把圆盘粘到射影平面上。结果一直推到从下方逼近精细阈值的负幂距离。我们不据此推断普通单连通性在这一尺度的下界。

## 1. The common approximation

Start with the complete graph on $[n]$, and give all triples independent uniform times in $[0,1]$. At parameter $c$ include precisely the faces born by $p=c/\sqrt n$. Use
$$
 \begin{gathered}
 \Gamma=256/27,\qquad \rho=1/\Gamma,\qquad c_*=\sqrt\rho,\qquad
 B=(295/729)c_*,\qquad L=\log n,\\
 c(x)=c_*\exp\{x/(2\sqrt n)\},\qquad
 c_+=c(B-n^{-\eta}),\qquad \bar c=\min(c,c_*).
 \end{gathered}
$$
In particular $c_+>c_*$ eventually. The parameter $x$ is $\sqrt n\log(\Gamma np^2)$.

We use the diagrams of [N, §1][N] on unordered three-cycles $T$ with a fixed order for each boundary. A diagram is a simplicial triangulation of a disc with that boundary. Names in $[n]$ are assigned to its interior positions, possibly with repetitions, so that each triangle maps onto a present triangle. Include the one-face diagram. Let $k$ be the number of internal positions, $K$ the number of distinct face images, $m=2k+1-K$ the number of extra uses and $s$ the number of faces used more than once. In the simplicial image augmented by the exterior triangle as cap let $u$ count edges incident with at least three different faces. Write
$$
 \begin{array}{ll}
 \mathcal E,\mathcal F &\text{different edges, respectively faces, have different images},\\
 \mathcal R_j,\mathcal S_j &m\le j,\quad\text{respectively }s\le j,\\
 \mathcal B & u\le n^{1/200}.
 \end{array}
$$
Each symbol denotes the set of circuits having such a diagram, evaluated at $c$ unless stated otherwise. No bound on $k$ is imposed.

Here are three monotone approximants. To form them, count **circuits** with at least one occurrence on different vertex names of the indicated type. Retain the boundary circuit setwise. In a type with a marked cap require all faces except the cap; do not test the cap.

* $D_h(c)$ uses ordinary triangular discs with at most $h$ faces.
* $P_h(c)$ uses a sphere with two nonadjacent vertices with just one common neighbour identified, and one face marked as cap (a **pinch**). Use at most $h$ faces outside the cap.
* $A_{h,j}(c)$ uses a triangulated projective plane with a face marked as cap and a triangular disc attached along a noncontractible three-cycle, using fresh interior vertices (an **attachment**). Use at most $h$ faces outside the cap and at most $j$ in the attached disc. Write $A_{h,\infty}$ for no constraint on this last number.

For families of sets, the distance used below is the number of different circuits in the **union** of the symmetric differences over the indicated parameters. Denote it by $d_I$ for all $0\le c\le c_+$, and $d_{I,j}$ if we take the union also over all integers $0\le j\le n^\delta$. In particular this controls identities and entire membership paths, even for nonmonotone differences. Write $U\sim_{\sigma} V_h$ if
$$
       \lim_{h\to\infty}\limsup_{n\to\infty}
       n^{-\sigma}\mathbb E d_I(U,V_h)=0,
$$
with the joint distance used in a statement involving a variable $j$.

**Theorem 1.** For absolute $\delta,\eta>0$ one has
$$
 \begin{array}{rl}
 \mathcal E &\sim_{5/2}D_h,\\
 \mathcal F\setminus\mathcal E,\ \mathcal B\setminus\mathcal E
                            &\sim_{3/2}P_h,\\
 \mathcal B\setminus\mathcal F &\sim_1 A_{h,\infty},\\
 \mathcal R_j\setminus\mathcal F,\ \mathcal S_j\setminus\mathcal F
                            &\sim_1 A_{h,j}. 
 \end{array}                                                        \tag{1}
$$
Each left-hand entry is compared separately to the right side. Except with probability smaller than every inverse power of $n$, simultaneously in $I$,
$$
                       \mathcal S_{\lfloor n^\delta\rfloor}
                                     \subseteq\mathcal B .
$$
At any time up to $c_+$, consider the **least number of distinct image faces** in any family intermediate between $\mathcal E$ and the union of the two allowances $u\le n^{1/200}$ or $s\le n^\delta$, interpreted now as families of diagrams. Likewise consider the minimum number of source faces. On all but an expected $O(n^{3/2})$ circuits, **both** minima equal the edge-injective one throughout $I$, simultaneously for all these choices. Empty minima are infinite.

For every such intermediate family, the first parameter at which all circuits have fillings, expressed in the $x$ coordinate, lies in
$$
                         [B-n^{-\eta},B+n^{-\eta}]
$$
with probability tending to one. Use an infimum if the rule varies with time. This assertion includes the first time in the union of the two allowances.

Here are the counting functions in (1). Put
$$
 t_i=\frac{6(4i+1)!}{i!(3i+3)!},\qquad \tau_i=t_i\rho^i,\qquad
 z=v(1-v)^3,\quad v(0)=0,\quad y=v/(1-v).
$$
For $0\le c\le c_*$ use $z=c^2$ in
$$
 \begin{split}
 d(c)&=\tfrac16 c\sum_{i\ge0} t_i c^{2i},\\
 a(c)&=c\frac{v^4(5-26v+48v^2-36v^3+9v^4-v^5)}
                    {2(1-v)^9(1-2v)^2},\\
 12\varepsilon(c)&=\frac{y^5(2+10y-51y^2+33y^3-4y^4-2y^5)}{1-y},\\
 b_j(c)&=c\varepsilon'(c)\sum_{2i+1\le j}t_i c^{2i}.
 \end{split}                                                        \tag{2}
$$
Include $j=\infty$ and take endpoint values by continuity.

**Corollary 2.** Divide the cardinalities on the left of (1) by the respective $n^\sigma$. Their differences from
$$
                   d(\bar c),\qquad a(\bar c),\qquad
                         b_\infty(\bar c),\qquad b_j(\bar c)
$$
in row order tend to zero in $L^1$, with the maximum over the full parameter ranges inside the expectation. In particular the endpoint values in the first three rows are
$$
              \sqrt3/27,\qquad (1990/3^9)c_*,\qquad 29248/531441 .
$$
On the final row, to first order the same circuits are covered by either rule at **all** budgets and times. At the endpoint the limiting fraction of the increment bought by the first unit is $27/32$.

The single-time limits for fixed $x<B$ at the last two scales are in [N, Theorem 1][N]. Their constants alone give no control of the union in (1), nor do their fixed-error screening estimates suffice at $c_+$. We use their classification without changing it. We first quantify the screening bounds, then take advantage of two different clocks: the latest permissible birth of the record itself, and the earliest permissible rejection of each test.

## 2. Exposing only the necessary data

Put $p_+=c_+/\sqrt n$ and $p_0=c(-1)/\sqrt n$. At a specified $T$ not yet present, fix one of these minimizations, whenever feasible:

* Under $\mathcal B$, minimize $K$, then the sum of rationally independent name costs on the vertices of the separated capped image $Y$, then $k$ [B, §5][B]. Separation splits vertices according to components of their links. Denote by $b$ the sum of edge degrees minus two per edge in $Y$, and let $d=(K+5)/2-v(Y)$. Local letters $b,d$ here are not the functions in (2).
* Under a budget on $s$ or $m$, minimize $K$, then $k$, then the sum of rationally independent internal name costs on the source [P, §4][P]. For the union $U$ of the occurrences of the repeated faces, with simplicial image $X_0$, use $c_0$ for its number of ordinary connected components and $g=v(U)-v(X_0)-m/2$. Put $g=c_0=0$ when $s=0$.
* Under $\mathcal E$, minimize $k$, then the internal name cost in the source.

Use fixed deterministic tie-breaking. All these choices are irredundant: no diagram can weakly decrease every image-face multiplicity and strictly decrease one of them. The branch and reuse budgets are preserved by such a decrease. For an edge-injective disc a proper sublist cannot fill: pushing the capped sphere forward modulo two would give a proper two-cycle through the cap, impossible by degree two and connected face adjacency. We count possible winners **at some time**, not all their many possible preimages.

Here are the precise input bounds. The tilt at $c(x)$ is $\exp(xK/(2\sqrt n))$. In each bound take the supremum of the tilt over the sizes in use, or the supremum with a further factor dependent on $K$ when indicated. Before the tilt and before any rejection tests:

* At $b>0$, in the branch allowance, [B, Lemma 5][B] gives for $M\le K<2M$ dyadic, at fixed $d,b,u$,
$$
  C^b u^P M n^{-1/2-d}
  \begin{cases}
      M^{-3/2} &\text{if every piece is a disc},\\
      (C(1+M/d))^{d-2} &\text{otherwise, when }d\ge2 .
  \end{cases}                                                       \tag{3}
$$
Here $d\ge1$, $u\le b\le18d$, $P\le3b$ counts all rim sides over the cut, and we may maximize over $P$. This is **summed in $K$**. If $b=0$ the diagram is edge-injective.
* Under either reuse budget, at fixed $K,s,g,c_0$, [P, Lemma 3][P] gives
$$
     C n^{-1/2}(K+1)^{-5/2}
        \binom{CK}{c_0}(s+2)^{A g} n^{-g},
           \qquad c_0\le g\le(K-1)/2,\quad g\ge\tfrac52(c_0-s).      \tag{4}
$$
Here $C,A$ may be taken positive integers. At $s=0$ the same bound follows from the ordered disc formula $t_k$ in [Luria–Peled, Theorem 2.1][LP] after dividing out $k!$. This last raw count also applies to $\mathcal E$.

The data in (3) and (4) are called records. For (3) cut along the branch edges and split vertex fans. In each resulting piece subdivide each rim side by a private midpoint and cone each subdivided rim. There are $O(d)$ simple spheres or projective planes with $2r_i$ faces, $2\sum r_i=K+1+3P$. A disc piece is a sphere with just one capped rim. The proof of (3) sums over these sizes. In (4), when $s>0$, instead keep the unrepeated part of the capped source; split along $U$ into visits and cone its rims. There are $O(g)$ rooted simple spheres of total half-size $K/2+O(g+s)$. Record the image $X_0$ and how the terminal visits map to its vertices, not the number of times each repeated face was used. For $s=0$ simply take the sphere with its actual cap.

In both constructions the bound uses independent unrestricted shape and name experiments before filtering realizability, as detailed in [B, §§5–6][B] and [P, §§3–4][P]. Use unrooted inverse-automorphism mass for (3), independent uniform rooted spheres for (4). In the first experiment choose also an auxiliary uniform ordered face on each sphere. Markings are counted by upper bounds uniform in the shapes. At fixed markings and choices of terminal names, use independent dummy names in place of all overwritten, prescribed and artificial positions. Outside these positions the degrees and conditional name costs can be tested in that experiment. Conditional on each shape the completed names have the same product law for every marking; a marking with the wrong perimeter or any other defect may then contribute zero. Unrestricted probability losses therefore multiply the upper bounds themselves, not a postulated uniform law on actual minimizers. The auxiliary face can be averaged as every choice yields valid necessary tests.

## 3. A test estimate uniform up to large supports

First fix $\delta<1/2000$ so small that $(s+2)^A\le n^{0.04}$ for $s\le n^\delta$ and large $n$. Choose $a>0$ small enough for [M, §2][M] and the absolute polynomial costs below, and set $\eta=a/100<\delta/10$. We may decrease $a$ further as necessary. Use $J=\lceil n^a\rceil$. A negligible probability in the next two sections means smaller than every inverse power of $n$.

**Lemma 3.** Take $K\ge\sqrt n$, with $d\le K n^{-1/10}$ in (3), or $g\le K n^{-1/10}$ and $s\le n^\delta$ in (4). Write $j_*=2$ for (3) or edge injectivity, $j_*=3$ for (4) including $s=0$. For a record to win at any time in $[p_0,p_+]$, charge its presence at $p_+$. Within the supremum of the tilt at $p_+$ we can multiply by
$$
 \begin{cases}
 \exp\{-(B-O(n^{-a}))K/(2\sqrt n)\}+\exp(-K n^{-1/4}),
                          &K\le C_0 n^{j_*-1/2},\\
 \exp(-c'K^2/n^{j_*})+\exp(-c''K),
                          &K>C_0 n^{j_*-1/2},
 \end{cases}                                                       \tag{5}
$$
where $C_0$ is an arbitrary fixed positive constant and $c',c''>0$ can be taken absolute. In the first line the second term pays for an exceptional fraction of the unrestricted experiment. The first term bounds the conditional probability of required avoidances on every remaining valid record given presence of its faces. As in §2, an exceptional fraction is charged before filtering records and multiplied by the full uniform bounds on the numbers of markings. For earlier times one may just take the tilt at $p_0$ and use no tests at all.

**Proof.** The second line is the birthday estimate from [B, Lemma 6][B], [P, Lemma 4][P] and [M, §3][M]. It uses no temporal information. Indeed outside an exponentially small exception the construction gives a matching of $\Omega(K)$ ordinary edges in (3) or for edge injectivity, respectively ordinary faces in (4), avoiding special positions. Their independent labels must give different unordered pairs, respectively triples. For $s=0$ the same argument uses just one sphere with no interface. It remains to prove the first line.

### 3.1. Retaining the score

On a spherical piece use the side of each three-cycle away from the auxiliary or prescribed root face, omitting its own circuit. On a projective plane use each disc side. For size $1\le l\le J$, measured by interior vertices of the resulting cell, score
$$
              \sum_{i<l}\tau_i+\tau_l U_l ,
$$
where $U_l$ is the probability that $l$ independent uniform costs have lower sum than the current interior. Let $H$ denote the sum on one piece and $D=\lceil n^{6a}\rceil$. On each piece of half-size $r\ge n^{1/20}$ the unrestricted experiment satisfies
$$
       |H-(B/c_*)r|\le4r n^{-a},\qquad
       \sum_{\deg v>D}\deg v\le r n^{-3a}                            \tag{6}
$$
except on a fraction at most $\exp(-r n^{-7a})$.

We recall the quantitative argument to make the range in (6) clear. Replace $U_l$ by $1/2$. At exponential parameters $t=\pm n^{-3a}$ the cell marking polynomial $P_t$ of [M, Lemma 2][M] has
$$
        z_t P_t(z_t)^2=\rho,\qquad
        -\log(z_t/\rho)=t(B/c_*+O(J^{-3/2}))+O(t^2)
$$
at the first positive solution near $\rho$. Indeed $P_t(z)$ adds to 1 the tilted size-$l$ disc count times $z^l$ times $e^{t(\sum_{i<l}\tau_i+\tau_l/2)}-1$, for $1\le l\le J$. The counts in this polynomial already tilt the proper cells inside each disc. Here $|t|J=o(1)$ and $\sum (l+1)\tau_l<\infty$, as used in [M]. For a rooted sphere apply the disc formula there at $r-1$; for a projective plane its tilted mass series is $\mathcal A_1(zP_t(z)^2)$ by [B, §4][B], with $\mathcal A_1$ the unrooted projective-plane series. Both are bounded up to $z_t$ along the positive axis by the positive-real singularity argument in those proofs and finiteness of their untilted masses there at $\rho$. Dividing by the polynomial lower bounds on critical masses [B, (7)][B], exponential Markov gives a polynomial in $r$ times $\exp(-\Omega(r n^{-4a}))$ for a deviation exceeding $r n^{-a}$ before reintroducing the costs. The score has $O(r)$ terms by bounded degeneracy; one name affects at most $J$ cell interiors by nesting. The conditional tie error per cell is $O(J/n)$. Thus bounded differences gives the first inequality of (6), also at the smaller cutoff on $r$ here.

For the second use the ring insertion in [B, Lemma 4][B]. A set of independent high-degree centres has combined degree at least a seventh of the high-degree total. At degree $d'>D$ insert $\lfloor d'/100\rfloor$ new vertices on a ring with breaks chosen along the link. Each set of $l$ inserted vertices gains a factor at least $100^l$ in choices against $\Gamma^l$ in growth. Recovery needs only the centres. Marking them and accounting for parameters costs
$\exp(O(r\log D/D+\log r))$ including polynomial mass ratios. Since failure implies $l\gg r n^{-3a}$ this suffices on both surfaces.

There are $O(1+K n^{-1/10})$ pieces. Ignore pieces of size below $n^{1/20}$, costing $O(K n^{-1/20})$ in size and score. Except at cost at most $\exp(-2K n^{-1/5})$, the large pieces failing either part of (6) have total size at most $K n^{-3a}$: take a union over subsets of pieces, costing $2^{O(1+K n^{-1/10})}$ against $\exp(-K n^{-10a})$. The total score is thus at least $(B/c_*)K/2-O(K n^{-a})$ and the total high-degree mass is $O(K n^{-3a})$, including the small pieces.

Special positions are cone vertices, their neighbours, the auxiliary and actual cap positions and any root positions. They number $O(1+K n^{-1/10})$. Delete all cells touching these or high-degree positions, even on the cell boundary. A position of degree $d'$ lies on the boundary of at most $2Jd'$ tested cells, by nesting on each side of its incident edges, and inside at most $J$. Hence the further score cost is $O(K n^{-2a})$. Deleting ordinary faces touching these positions similarly costs only $O(K n^{-3a})$ faces, even including the cost of ignoring small or failed pieces. The retained cells survive all the reconstructions in §2. In (4) the cells use only single-use faces, and every possible realization of a given record has these very cells.

In using the estimates on loads below we may trim by size, degrees and special positions only, without deleting entire failed pieces. This makes the trimmed lists independent of the free names; the displayed total losses still hold. For definiteness use this convention.

### 3.2. Loads

Use cheaper embedded replacements, by size then total internal cost. Test a bare triangle as well. In (3) and for edge injectivity require that no old edge be used except for the three boundary edges of the cell. For (4) shun all the old required faces. The tests then use entirely unexposed faces. In (3) the replacement is made **in the separated image**, preserving the branch allowance and the link criterion in the tie-breaker, exactly as in [B, §6][B]. On an ordinary exterior disc of (4), the replacement neither increases $s$ nor increases $m$. A winner at any time in the interval must reject every such test already at $p_0$.

For (3) or edge injectivity the tested boundaries have different unordered triples of names, and their bare triangles are not faces of the capped support. Indeed the pairs on their three edges are unique, and an actual triangle there would have to be on the same piece since all three edges are ordinary. It would fill the other side of a positive cell, possible only on a sphere at the excluded root. The ordinary three edges are not affected by subdividing the rims. As in [M, §3][M], drop any cell with a corner name incident with at least $n^{1-3a}$ edges. There are $O(K/n^{1-3a})$ such names. Except at cost $\exp(-2K n^{-1/5})$ at most $K n^{-9a}$ free positions use them. Indeed take a union bound over sets at cost $\exp(O((1+K/n^{1-3a})L))$, the hit probability for each free position being $O_{C_0}(n^{-1/2+3a})$. The degree and nesting bounds give a loss $O(K n^{-2a})$. The absolute fraction of independent label assignments lost on each replacement shape before testing the cost is at most
$$
                   O(J^2/n+J n^{-3a}+JK/n^2)=O(n^{-a}).            \tag{7}
$$
Check the edges with one or two new endpoints; every edge with two old endpoints is on the boundary.

For (4) let $\vartheta=n^{-Ra}$, with an absolute $R>4$ to be fixed below, then take $a$ sufficiently small in terms of $R$. Use as a single list the retained cell boundary triples and the retained ordinary face triples of positions. They are distinct, and each position occurs $O(JD)$ times. Use the unordered name multisets on these triples, allowing repetitions for purposes of estimating exceptions. Drop a test boundary if any of its singleton, pair or triple loads is respectively at least
$$
                           \vartheta n^2,\quad\vartheta n,\quad 2 .
$$
Include in these loads all required faces, as follows.

In the trimmed list each singleton or pair incidence sees mean load at most $O(JD+K/n)$ or $O(JD+K/n^2)$ respectively, since entries disjoint from it in positions have independent names. Expected duplicate triple pairs cost $O(KJD/n+K^2/n^3)$: overlapping triples are distinct in positions and need at least one additional equality. For each list of loads sum the positive excesses above **half** the first two thresholds or above one for triples. The sum of expectations is
$$
              O_{C_0}\big(K n^{-1/2+(R+8)a}\big)
$$
by Markov at an occurrence and the duplicate estimate. Changing one free name affects these sums by $O(JD)$, so except at cost $\exp(-2K n^{-1/5})$ they total at most $K n^{-2a}$ by bounded differences. Restoring deleted ordinary faces and the $s$ faces of $X_0$ increases the sums by $O(K n^{-3a}+s)$. Twice the resulting sums bound the number of occurrences meeting or exceeding a full threshold. Thus the further score loss is $O(K n^{-2a})$, the surviving boundary triples are distinct, and no bare alternative is already required. The analogue of (7) is
$$
                     O(J^2/n+J\vartheta+JK/n^3)=O(n^{-a}):
$$
look at faces with two, one or zero old corners. For (4) it is immaterial if an alternative would use the cap itself: were this face present at the time of the winner under consideration, it would already give the one-face optimum.

### 3.3. Dependencies and the tilt

A size-$i$ replacement contributes
$$
             t_i n^i p_0^{2i+1}
                  =p_0\tau_i(1+O(J/\sqrt n))
$$
before any filters, over all shapes. Thus the surviving sum of test probabilities is at least $(B-O(n^{-a}))K/(2\sqrt n)$.

For two retained boundaries sharing $q$ corner names the ordered sum of the joint probabilities of distinct alternatives having common faces is at most
$$
 \begin{cases}
    n^{-1-5/2+q+C_1 a},&q=0,1,2,\\
    n^{-1+C_1 a},&q=3,
 \end{cases}                                                        \tag{8}
$$
for an **absolute** $C_1$, by [M, §3][M]. This uses the two-disc count of [W, Lemma 4][W]: the common vertices minus half the common faces are at least $5/2$, or three on the same boundary for distinct alternatives. The proof counts shared names even when prescribed on only one boundary. One uses each alternative just once, since its faces determine an embedded disc.

In the edge test the numbers of boundary pairs are at most constants times $K^2,JKn,JK,K$, since each edge belongs to at most $2J$ scored boundaries and every name sees at most $n-1$ edges. In the face test these bounds are $K^2,K\vartheta n^2,K\vartheta n,K$. Choose $R>C_1+5$. The sum of (8) over all these pairs is $O(K n^{-1/2-a})$, using the respective upper limits on $K$. The retained tests ask for subsets to be present among independent Bernoulli faces at $p_0$, all outside the support required by $p_+$. By [Zhao, Setup 8.1.1 and Theorem 8.1.2][Z] the probability of their joint avoidance is at most the exponential of minus the sum of their individual probabilities plus half the ordered off-diagonal dependence sum. Together with the exceptional fractions this proves (5). $\square$

## 4. Records seen anywhere on the clock

Throughout, “ever” means at some $0\le c\le c_+$. The raw presence tests and (5) give upper bounds with no time grid. Indeed if a record wins early, its faces were present by $p_0$. If it wins later, its faces were present by $p_+$ and its alternatives absent at $p_0$. In particular all constants in the following bounds are independent of the time.

**Lemma 4.** At a fixed boundary, under the branch allowance, we have
$$
 \begin{array}{ll}
 \Pr(\text{ever a winner with }b>0,\ d\ge2)=o(n^{-2}),\\
 \Pr(\text{ever a winner with }b>0,\ d=d_0,\ K\ge h)
        \le C n^{-1/2-d_0}h^{-1/2}+o(n^{-2})
               & (d_0=1,3/2).
 \end{array}                                                        \tag{9}
$$
For a fixed budget $j$ on $m$ or $s$,
$$
 \Pr\big(\text{ever }T\notin\mathcal F
           \text{ with a winner of size }K\ge h\big)
        \le C_j n^{-2}h^{-1/2}+o_j(n^{-2}).                          \tag{10}
$$
For all these bounds one may take $h\ge1$ fixed.

**Proof.** We first dispose of large sizes and parameters. In (3), $u^P\le n^{0.27d}$ since $P\le54d$; it is bounded by a constant depending on $d$ for fixed $d$. Summing the other exponential factors and the choices of $b,u$ costs $C^d$. At $K\ge\sqrt n,\ d>K n^{-1/10}$, the last factor in the nondisc bound costs at most $(C n^{1/10})^d$. Thus the saving absorbs even the untested tilt with negligible remainder. In (4), for $g>K n^{-1/10}$ and $K\ge\sqrt n$, use
$$
     \log\binom{CK}{c_0}\le g\log(eCK/g)
                            \le g(L/10+O(1)).
$$
Again the raw bound suffices. In all cases there are only polynomially many parameters since $K\le\binom n3$.

In the remaining range of (3), the net tilt including (5) or the early bound is at most
$$
               C\exp(-c_1 K/n^{1/2+\eta})                            \tag{11}
$$
also for $K<\sqrt n$ by using a bounded tilt. Use $C_0$ large enough for the second line of (5). The same holds in (4). The power margin in (11) uses $\eta<a$. We may take a dyadic supremum in (11) and retain part of the exponential for the range $K>n^{1/2+2\eta}$ in (3). Indeed for the other part
$$
 \sum_{M\ {\rm dyadic}}M(1+M/d)^{d-2}
                   e^{-c_1 M/(4 n^{1/2+\eta})}
             \le C^d n^{(1/2+\eta)(d-1)}\qquad(d\ge2)
$$
by absorbing $(1+y/d)^{d-2}$ with half the exponential at $y=M/n^{1/2+\eta}$. Consequently, for nondisc lists the resulting bound per $d$ is
$$
             C^d n^{-1/2-d+(1/2+\eta)(d-1)}
                      \max_{b,u}u^P .
$$
At $d\ge10$ this gives a summable tail $o(n^{-2})$, and for fixed $d>2$ it is $o(n^{-2})$ as well. The range beyond $n^{1/2+2\eta}$ costs a negligible amount by the reserved exponential.

At $d=2$ in this nondisc case there is an extra factor $O(M^{-1/4})$ in (3). Here is why. By [B, (5) and Lemma 5][B], at most two apices are marked on a sphere and at most one on a projective plane: the total number above these quotas is at most $d-2$. At least one piece has half-size $r\ge M/(2P)$ with $P$ bounded. The critical unrooted masses, including the allowable marks, are $O(r^{-7/2+2})$ on spheres and $O(r^{-9/4+1})$ on projective planes by [S, §3][S]. Summing the indicated tail for one piece gives the factor, with at most bounded cost for the others. Thus this case is
$$
                 O\big(n^{-5/2+(3/4)(1/2+\eta)}\big)=o(n^{-2}).
$$
In the all-disc line of (3) the dyadic sum of $M^{-1/2}$ for $M\ge h/2$ is $O(h^{-1/2})$. This proves (9) and also gives a negligible probability beyond $K=n^{1/2+2\eta}$.

For (4) first allow all $s\le n^\delta$. Above $K=n^{1/2+2\delta}$ the sum of the last three factors of (4), over $g,c_0,s$, is bounded by
$$
                  \exp\{O(n^\delta L+K n^{-5/4})\},                  \tag{12}
$$
using [P, (13)][P]. Indeed $n^{-g/2}\le n^{5s/4-5c_0/4}$; keep $n^{-0.46g}$ and apply the binomial theorem. This is absorbed by (11) since $\eta<\delta/10$. Costs for a union over the polynomially many budgets are harmless. For $s=0$ alone (or for edge injectivity), even the range $K> n^{1/2+2\eta}$ is negligible by (11) and the raw unmarked count.

For (10), $g\ge3/2$ is necessary by [N, (6)][N]: using distinct abstract names before any unnecessary identifications would otherwise give a face-injective filling, which projects back. At $g=3/2$ we have $c_0=1$, giving $C_j n^{-2}(1+K)^{-3/2}$ after (11). At $g\ge2$ through $K\le n^{1/2+2\delta}$ use the geometric majorant $(C_j K/n)^g$ for the last three factors of (4), absorbing choices of $s,c_0$ into $C_j^g$. The sum over $K$ is $O_j(n^{-9/4+\delta})$. This proves (10). $\square$

We also obtain the inclusion in Theorem 1. For a winner of the largest $s$ budget with $T$ absent, it suffices to consider $K\le n^{1/2+2\delta}$ by (12). At these sizes even **without** rejection tests the last three factors in (4) are at most $n^{-0.4g}$. There are $(K-1)/2-g$ free name variables besides the three prescriptions by [P, (11)][P]. If $w$ counts repeated assignments among all the variables, splitting links gives $d\le g+w$, and $u\le18d$ by [N, §2][N]. Hence to exceed the branch budget we must have $g$ or $w$ at least $n^{1/200}/36$. In the first case the factor already obtained absorbs the raw tilt $e^{O(n^{2\delta})}$. In the second case expose the variables in order, prescribing at least $w_0=\lceil n^{1/200}/36\rceil$ repeats. This costs an additional factor
$$
                         (C K^2/(nw_0))^{w_0}.
$$
Again $4\delta<1/200$ suffices. We can take all circuits simultaneously at negligible error. When $T$ is present the inclusion is automatic.

In fact, whenever such a winner at any time exists, its **own** $u$ satisfies the branch allowance outside the stated exception. If the branch winner has $b=0$ its $K$ is therefore optimal also over the union. It attains both prices since $2k+1\ge K$. By (9) the expected number of circuits ever having a branch winner with $b>0$ is $O(n^{3/2})$. This proves the assertion about the two minima.

## 5. Protecting all the early occurrences

A possible difficulty with a set approximation is that a circuit obtained by an extra allowance can leave a difference later. It suffices to exclude the competing class at the very last time.

**Lemma 5.** Given the required faces of any **fixed** open pinch present at $p_+$, the probability of an edge-injective filling of its circuit at $p_+$ is $O_h(n^{-1/2})$. For a fixed open attachment the same holds for a face-injective competitor. Here $h$ bounds the number of open faces, and the occurrence is embedded on its own vertex names.

**Proof.** Write $Q$ for the named open support. By [N, Lemmas 2–3][N] there is no such competitor using only the faces of $Q$. Recall the reason: for the pinch, ordinary edges connect its marked sphere image so a capped competitor would need every open face by parity, impossible at the edge of degree four. For the attachment it would have to use every added disc face at least twice.

Use the winner in the competing class. For $k\le\sqrt n$ the proof of [N, (8)][N] applies with a bounded tilt. Namely, in a disc shape take the $z$ faces mapping into $Q$ together with the boundary circuit and let $v$ be their vertex count, including the boundary. If there are $l$ strong components of shared faces not using an outer edge, then $v-z/2\ge3+l/2$. Here strong means connected by edge adjacencies. The components cost at most $O_h((k+1)^l)$ placements: choose a start for each unanchored component and propagate across sides. The conditional presence factor is $p_+^{-z}$ but prescribing the extra names costs $O_h(n^{3-v})$, giving $O_h(1)$ overall in this range. Cases $z=0$ and a one-face competitor simply use the unconditioned raw estimate. Sum $O_h(p_+\tau_k)$.

For larger $k$ we may stop at $2k+1\le n^{1/2+2\eta}$ by §4, even paying $p_+^{-h}$ for the conditioning. In (5) for either competing class, multiply the exceptional fraction by this same factor, harmless even with the full tilt. On all other shape-name pairs the avoidance tests can only become harder when conditioning on further required faces. More precisely, the tests are decreasing in availability and we can first condition on the winning candidate's own faces. Thus we have the residual tilt (11). In this range discard shapes of degree above $L^2$ at negligible cost, **using the residual tilt** and $p_+^{-h}$: the fraction is $O(k^2 e^{-c_2 L^2})$ by [Angel–Schramm, Lemma 4.1][AS] and the flag convention in [M, §5][M]. No assertion about the unconditional degree tail beating the raw positive tilt is needed.

To count the remaining placements, let $l'$ count the **ordinary** components of the shared faces not meeting a boundary vertex. Each has vertex count minus half its face count at least $5/2$ by the planar edge bound and nonzero binary boundary. The remaining shared faces together with the exterior circuit have this difference at least three by [N, (8)][N] applied to that proper subset, or by the three vertices alone. Thus
$$
                          v-z/2\ge 3+5l'/2.
$$
For a chosen shape the placements cost $O_h((k+1)^{l'} L^{O_h(1)})$, now starting a component at a vertex and walking across vertex contacts. After the name prescriptions and presence adjustment this gives at most a polylogarithmic factor. Summing $p_+\tau_k$ for $k\ge\sqrt n$ costs $O(n^{-5/4})$ before that factor. This proves Lemma 5. $\square$

## 6. Coupling the differences to their images

Fix $h$ first. For $\mathcal E$ every member of $D_h(c)$ is already allowed. For the upper bound it suffices to count winners. The raw estimate at fixed sizes with a repeated name, including a boundary hit, costs $O_h(n^{-3/2})$ per circuit, charged by presence at $p_+$. Larger sizes at any time cost
$$
              O\left(n^{-1/2}\sum_{2k+1>h}\tau_k\right)+o(n^{-1/2})
$$
by (11). This proves the first row of (1).

For pinches, [N, Lemma 2][N] supplies a face-injective diagram, and there is only one branch edge. For each occurrence by $p_+$, test exclusion from $\mathcal E$ only at $p_+$. The mean total number of bounded occurrences is $O_h(n^{3/2})$ by counting injective names, since for the open image $v-f/2=3/2$ with $f$ open faces. By Lemma 5, an expected $O_h(n)$ of them can be supplanted. This controls **all** missing circuit-time memberships of $P_h$ in either difference, in the union sense.

Conversely, any member of $\mathcal B\setminus\mathcal E$ at any time has a branch winner with $b>0$. By (9), after excluding at most an expected
$$
                    O(n^{3/2}h^{-1/2})+o_h(n^{3/2})
$$
circuits we have $d=1$, $K\le h$. At bounded $K$ one can count normalized supports directly without a bound on $k$: there are finitely many complexes with $K+1$ faces, and each has at most $n^{v(Y)-3}$ assignments at the fixed circuit. A noninjective naming costs an extra $O_h(n^{-1})$ in the resulting $O_h(n^{-1/2-d})$ bound. Thus we may retain just injective names; the normalized image is then a pinch by [N, Lemma 2][N]. Its open faces were present at the very time under consideration. This same upper bound suffices for $\mathcal F\setminus\mathcal E$ by the simultaneous inclusion proved in §4.

For $\mathcal B\setminus\mathcal F$ the same argument uses $d=3/2$ at an error
$$
                         O(nh^{-1/2})+o_h(n).
$$
Indeed deficit one admits a face-injective filling, and such a filling projects to a face-injective one even after any remaining identifications by names: faces correspond bijectively. At $d=3/2$ the normalized image without such a filling must be an attachment by [N, Lemma 2][N]. Conversely each attachment has three branch edges. Its added disc of $2i+1$ faces requires $s=m=2i+1$ at the least possible expense within that support, and these costs are attained. Here $v-f/2=1$ on the open image. The same final exclusion test using Lemma 5 loses $O_h(\sqrt n)$ occurrences in mean. It works for the last row of (1) as well, respecting the actual expense.

For either reuse budget at **fixed** $j$, apply (10) in place of (9). When $\mathcal F$ fails the winning normalized support has $d\ge3/2$, by the same deterministic classification. At $K\le h$ discard $d>3/2$ and noninjective names at total cost $o_h(n)$. The remaining attachments have expense at most $j$, since the winning diagram lifts to the normalized support without changing the multiplicities. Thus the error in the last row for this $j$ is at most $O_j(nh^{-1/2})+o_{h,j}(n)$.

For a joint bound on all $j$ first keep $j\le j_0$ fixed together. For the rest, sandwich the two differences between the difference for $\mathcal R_{j_0}$ and that for $\mathcal B$, outside the negligible inclusion exception. The approximants are similarly between $A_{h,j_0}$ and $A_{h,\infty}$. The union of discrepancies for these $j$ is contained in the two endpoint discrepancy sets together with the circuits supplied **at any time** by an attachment of expense $>j_0$ and size $\le h$. The last set has expected size at most
$$
                 n\big(b_\infty(c_*)-b_{j_0}(c_*)+o_h(1)\big)
$$
by the final open-image count in [N, §§6–7][N], or directly by the calculation below. First let $h$ increase after $n$, then let $j_0$ increase. This proves (1).

For the cardinality evaluations, at fixed $h$ each open type of exponent $\sigma=v-f/2$ has mean at time $c$, divided by $n^\sigma$, equal to
$$
                 c^f/|\operatorname{Aut}_\partial|+O_h(n^{-1}).
$$
Only the bounded range $0\le c\le c_+$ is used. For ordinary discs the stabilizer calculation is equivalent to the ordered count $t_i$ followed by division by six. As in [M, §3][M], pairs sharing a face have intersection with vertices minus half the faces at least $5/2$, and for distinct copies at the same boundary the bound is three, by [W, Lemma 4][W]. Their total costs in the variance and in replacing counts of copies by distinct circuits are therefore $O_h(n^{5/2})$ and $O_h(n^2)$ respectively. For the other two kinds [N, §6][N] gives the corresponding bounds $O_h(n^{2\sigma-1})$ and $O_h(n^{\sigma-1/2})$. These suffice for convergence in $L^1$ for the finite lists at any deterministic time. Uniformity in $c$ follows from monotonicity of the approximants by a finite partition and continuity of the polynomial limits; for fixed $h$ there are only finitely many distinct budget choices. Replacing $c$ by $\bar c$ in these polynomials costs $o_h(1)$.

The full series for discs is $d(c)$, and for pinches it is precisely [A, (2)][A] for the one-edge loss, giving $a(c)$. For attachments $c\varepsilon'(c)$ pays for a marked face of a plane with a distinguished essential triangular seam, and the exponent of $c$ still includes this marked face. The installed disc on that seam uses $2i+1$ faces while one cap is removed, giving the net factor $t_i c^{2i}$. The automorphism and recovery argument in [N, §§6–7][N] is coefficientwise and gives (2). In particular
$$
 \sum\tau_i=32/27,\qquad c_*\varepsilon'(c_*)=914/19683.
$$
All three nonnegative series converge at $c_*$, so the tails are uniformly small on the capped interval, including uniformly in $j$. This proves Corollary 2. At $c_+$ even the union of allowances covers only a vanishing fraction of the circuits with high probability; at $c(B+n^{-\eta})$ all have edge-injective fillings by [M, Theorem 1][M], decreasing $\eta$ if necessary. The two endpoint events are sufficient even for nonmonotone intermediate rules. This finishes Theorem 1. $\square$

## References

* [A] [Counting pinched discs in closed form][A], Theorem 1.
* [B] [Filling discs with a sparse set of branch edges][B], §§2–7.
* [M] [The last triangle to obtain an edge-injective disc of bounded size][M], §§1–3 and 5.
* [N] [Which triangular circuits need a repeated face?][N], §§1–7.
* [P] [Polynomially many reusable faces in a random filling][P], §§2–5.
* [S] [Simple counts and short essential cycles on a closed surface][S], §3.
* [W] [A polynomial window for simple connectivity][W], Lemma 4.
* O. Angel and O. Schramm, [Uniform infinite planar triangulations][AS], Lemma 4.1.
* Z. Luria and Y. Peled, [On simple connectivity of random 2-complexes][LP], Theorem 2.1.
* Y. Zhao, [Probabilistic methods in combinatorics, Chapter 8][Z], Setup 8.1.1 and Theorem 8.1.2.

[A]: pinched-discs-in-closed-form.md
[B]: branch-edges.md
[M]: edge-injective-extreme-window.md
[N]: first-repeated-face-law.md
[P]: polynomial-reuse.md
[S]: simple-counts-and-short-cycles.md
[W]: simple-connectivity-window.md
[AS]: https://arxiv.org/pdf/math/0207153#page=19
[LP]: https://arxiv.org/pdf/1806.03351#page=3
[Z]: https://yufeizhao.com/pm/8.pdf#page=2
