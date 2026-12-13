# A fifth circle for one-sided triangles
## A rational improvement, mesh bounds and a bound with any number of intermediate circles

*Research manuscript. Proposed proofs, not externally refereed. No priority claim.*

**导读。** 四圆构造在四个标签的满装填内是最优的，但不是全局最优。将两个标签之间的相位平分，放入第五个圆，并同时改动五个圆的质量，满装填下可把独立正三角的比例从 $`0.34375`$ 压到 $`0.343168`$。证书只是一个有理线性系统的 98 列，用整数和分数即可核查，不需相信浮点优化器。即便在同一相位线段上对称地再插任意多个圆，并允许不满装填，这条路线的主系数离本文下界也不到 $`0.001`$。

## 1. Two bounds

Let $`A_{1,b}(g)`$, $`0\le b\le1`$, be the maximum over simplicial triangulations of the closed nonorientable surface of Euler genus $`g`$ of

```math
  \#\{\text{one-sided three-cycles}\}
     + b\,\#\{\text{two-sided essential three-cycles}\}
     - \#\{\text{vertices}\}.
```

The limit of $`A_{1,b}(g)/g^{3/2}`$ is denoted by $`C_{1,b}`$; see [How many triangles can be one-sided?, Theorem 1][F].

**Theorem 1.** Uniformly in $`b`$,

```math
 A_{1,b}(g)\ \ge\
       \sqrt6\,\frac{10263+5362b}{15625}\,g^{3/2}
                     -O(g^{5/4}).                                      \tag{1}
```

In particular $`C_{1,0}\ge1.6089032467\ldots`$, as compared to $`21\sqrt6/32=1.60747\ldots`$ in [Four circles with orientation transport][Q]. The general upper bound remains $`\sqrt{8/3}`$.

Here are the systems studied in this note. Choose a label and an independent uniform $`t`$ modulo one. Given skew phases $`\phi_{ij}`$ modulo two, zero on the diagonal, the pair sign is

```math
             -\operatorname{sgn}\cos(\pi(t_i-t_j+\phi_{ij})).
```

Take the section $`[0,1)`$. Values at zeros will not matter. A triangle is positive when the three signs multiply to $`+1`$. Write $`p`$ for the probability of positivity for three independent samples. A packing is a symmetric measure on ordered positive triples with each pair marginal dominated by the independent pair law. Write $`1-\delta`$ for the mass. Its score is

```math
             \mathcal C_b=\sqrt6\,\frac{1-(1-b)p}{(1+\delta/2)^{3/2}}  \tag{2}
```

as in [Q, (2)][Q]. Repeated labels are allowed. Marginal domination refers to both labels and coordinates. The joint law need not have a density.

Our **segment family** has two labels $`B,D`$ of mass $`v`$ each, and labels $`X_x`$, $`0\le x\le1`$, of total mass $`w=1-2v`$, with any probability distribution of $`x`$ symmetric about $`1/2`$. Set

```math
       \phi_{BD}=\tfrac12,\qquad
       \phi_{X_x B}=\tfrac x2,\quad \phi_{X_x D}=-\tfrac x2,\qquad
       \phi_{X_x X_{x'}}=0 .                                        \tag{3}
```

In particular equal masses at $`X_0,X_1,B,D`$ give the four-circle construction. Theorem 1 uses these four and $`X_{1/2}`$. The independent triangle on $`X_{1/2}, B, D`$ has absolute flux one: in particular the short-flux condition of [Q, Theorem 2][Q] no longer holds.

**Theorem 2.** In the segment family, even for arbitrary symmetric Borel distributions and partial packings,

```math
          \mathcal C_b\le\sqrt6\,\frac{1643+857b}{2500}.
                                                                    \tag{4}
```

For $`b=0`$ this is $`1.60980465\ldots`$. This leaves a gap of $`0.000902`$ or less within the family; it is not an unrestricted upper bound.

## 2. A pair of finite packing programs

We first treat arbitrary finite label sets with label weights $`p_i`$, not necessarily systems of the form (3). Write $`u_{ij}`$ for the representative of $`t_i-t_j+\phi_{ij}`$ modulo one in $`[-1/2,1/2)`$. Write $`\kappa_{ijk}=\phi_{ij}+\phi_{jk}+\phi_{ki}`$ modulo two. By [Q, §2][Q], on a triangle in cyclic order, positivity is precisely

```math
        u_{ij}+u_{jk}+u_{ki}=1+\kappa_{ijk}\pmod2.                    \tag{5}
```

Conversely, after sampling residuals satisfying (5), lift them to the vertex coordinates by choosing a common uniform rotation. The first two differences determine the third modulo one by (5). Conditional uniformity of one endpoint means that for pair domination it suffices to check that the residual measure on each ordered label pair is dominated by $`p_i p_j`$ times Lebesgue measure. For independent vertices the conditional positive probability is $`g(|\kappa|)`$, where distance modulo two is taken to zero and

```math
 g(a)=\begin{cases}
       1/4+a^2,&0\le a\le1/2,\\
       3/4-(1-a)^2,&1/2\le a\le1 .
      \end{cases}                                                   \tag{6}
```

These formulas also follow directly by integrating two independent uniform residuals.

Here is a mesh bound for the supremal packing mass $`\lambda`$. For even $`m`$ suppose the phases are multiples of $`1/m`$. Use all label triples and node triples with entries $`u=i/m`$, $`-m/2\le i\le m/2`$, satisfying (5), in a finite nonnegative packing LP. Pair capacities for each ordered label pair $`j,k`$ are $`p_jp_k/m`$ at each interior node, half as much at the two ends. Symmetrize over the six position permutations, using sign reversal on reversed edges. Write $`U_m`$ for the maximum total mass and $`L_m`$ for the corresponding maximum with both end nodes forbidden. Then

```math
                         L_m\le\lambda\le U_m\le L_m+3/m .            \tag{7}
```

Indeed, to round a packed triple, multiply its residuals by $`m`$. Their sum is integral. Round each to a neighbouring integer preserving the sum and the three expectations. This is possible since the fractional parts belong to a cube section by an integral coordinate sum, all of whose extreme points are binary: two strictly fractional coordinates permit a perturbation, and a lone one is impossible. The rounding probabilities for each individual coordinate are thus linear between adjacent nodes, yielding exactly the stated capacities for uniform input, and at most those for dominated input. Symmetrize afterwards. The mass touching an end node is at most $`3/m`$.

For the lower bound, add offsets uniform on $`[-1/(2m),1/(2m)]`$ in each coordinate, coupled with sum zero. For example take a uniform random permutation of

```math
     (V,V+1/2,1-2V)-(1/2,1/2,1/2),\qquad V\ \text{uniform on }[0,1/2],
```

divided by $`m`$. This gives uniform residuals within their cells, does not lose any mass, and permits the lifting above. This proves (7). For arbitrary phases nearest-mesh rounding changes the positivity status only when one of the three cosine signs crosses zero. By pair domination this costs at most $`3/(2m)`$ in packing mass in either direction, and likewise for the independent probability.

We will use a stronger **lower** program on $`m`$ equal bins covering the whole residual interval. In units $`1/(2m)`$, individual bins have width two and their centres range over $`1-m,3-m,\ldots,m-1`$. On each of the three sides of a column, take an interval consisting of one bin or two consecutive bins. Allow the numbers of bins to be

```math
                     (2,2,2),\quad(1,1,2)\ \text{up to order}.
```

Require (5) of the three centres. The equal-width case works by the permutation construction; in the other case take the three offsets to be $`V',V',-2V'`$ with $`V'`$ uniform on one centred bin. Thus a single side of the column consumes its assigned mass equally over its one or two bins. The centre equation is exact and every coordinate in every affine case has nonzero slope. A full packing in this program gives a full continuous packing, with no limiting correction.

## 3. An exact five-label certificate

In order $`X_0,X_1,B,D,X_{1/2}`$ take weights

```math
                             (23,23,24,24,6)/100 .                  \tag{8}
```

The independent probability from (6) is $`p=343168/10^6=5362/15625`$.

We give the details of the full packing so that the calculation is reproducible using only the Python standard library. Take $`m=24`$ in the stronger lower program. The two independent transpositions of $`X_0,X_1`$ and of $`B,D`$ preserve the label weights; reverse **all** residual signs for each transposition, counting sign changes modulo two. This action preserves (5), as checked below. Arbitrary permutation of triangle positions is allowed as before. The orbits of individual directed edge bins use also the reversal $`(i,j,u)\mapsto(j,i,-u)`$.

Represent a column by a sorted six-tuple of orbit indices: use the orbit of each bin consumed on each side, duplicating the index for a side with just one bin. One unit of column mass, averaged over the two symmetry actions, gives the fraction $`\mathrm{count}(i)/6`$ of its directed pair marginal to orbit $`i`$, uniformly within that orbit. Representatives can be enumerated with sorted labels since triangle positions can be permuted. It suffices to solve

```math
     \sum_j \mathrm{count}_j(i)M_j=|\mathcal O_i|\,w_{a}w_{b}
```

for nonnegative $`M_j`$, where $`w_a,w_b`$ are the **integer** weights in (8) of an ordered label pair in $`\mathcal O_i`$. Indeed assign probability $`6 M_j/(m\,100^2)`$ to column $`j`$, using any allowed representative before averaging. The resulting directed pair probabilities are exactly the desired ones, hence the probabilities sum to one.

Here is the complete certificate. The column numbers are zero-based after lexicographic sorting and deduplication. The exact elimination checks all rows, including those not used as pivots. No search or optimization routine is needed.

```python
from itertools import product, combinations_with_replacement
from fractions import Fraction as Q
m = 24
w = [23,23,24,24,6]
# Four times the phases
F = [[0,0,0,0,0], [0,0,2,-2,0], [0,-2,0,2,-1],
     [0,2,-2,0,1], [0,0,1,-1,0]]
def flux(i,j,k):
    return F[i][j]+F[j][k]+F[k][i]
ind = {}
counts = []
for i,j,x in product(range(5),range(5),range(1-m,m,2)):
    if (i,j,x) in ind: continue
    orbit = set()
    for a,b in product(range(2),repeat=2):
        P = [a,1-a,2+b,3-b,4]
        s = (-1)**(a+b)
        for r,t,u in product(range(5),repeat=3):
            assert (flux(P[r],P[t],P[u])-s*flux(r,t,u))%8 == 0
        orbit.add((P[i],P[j],s*x))
        orbit.add((P[j],P[i],-s*x))
    for e in orbit:
        assert e not in ind
        ind[e] = len(counts)
    counts.append(len(orbit)*w[i]*w[j])
def pair(i,j,x,l):
    return [ind[i,j,x-l+1],ind[i,j,x+l-1]]
table=set()
for i,j,k in combinations_with_replacement(range(5),3):
    for a,b,d in [(1,1,2),(1,2,1),(2,1,1),(2,2,2)]:
        for x in range(a-m,m-a+1,2):
            for y in range(b-m,m-b+1,2):
                z = (m//2*flux(i,j,k)-x-y)%(4*m)-2*m
                if abs(z)>m-d: continue
                row = pair(i,j,x,a)+pair(j,k,y,b)+pair(k,i,z,d)
                table.add(tuple(sorted(row)))
table = sorted(table)
assert (len(counts),len(table))==(108,3681)
cols=[
    0,55,107,111,155,237,238,240,307,316,399,414,416,442,
    443,500,512,524,529,531,547,548,549,777,823,824,826,882,
    912,936,994,1022,1069,1072,1096,1151,1169,1202,1285,1428,1491,1494,
    1556,1566,1627,1678,1772,1773,1851,1886,1917,1947,1949,1951,1956,1979,
    2003,2004,2028,2029,2048,2065,2083,2215,2332,2360,2380,2382,2387,2388,
    2404,2460,2463,2467,2472,2488,2494,2722,2738,2753,2761,2789,2884,3077,
    3079,3084,3085,3245,3261,3299,3377,3509,3511,3552,3638,3658,3662,3666]
M = [[Q(table[j].count(i)) for j in cols]+[Q(counts[i])]
     for i in range(len(counts))]
for j in range(len(cols)):
    k = next(k for k in range(j,len(M)) if M[k][j])
    M[j],M[k] = M[k],M[j]
    M[j] = [x/M[j][j] for x in M[j]]
    for i in range(len(M)):
        if i!=j and M[i][j]:
            M[i] = [x-M[i][j]*y for x,y in zip(M[i],M[j])]
assert all(row[-1]>0 for row in M[:len(cols)])
assert all(not any(row) for row in M[len(cols):])
def g(q):
    a = min(q%8,(-q)%8)
    return 4+a*a if a<=2 else 12-(4-a)**2
assert sum(w[i]*w[j]*w[k]*g(flux(i,j,k))
           for i,j,k in product(range(5),repeat=3))==16*343168
print("OK")
```

To transfer the construction to (1), divide each of the five circles into $`w_i n`$ equal intervals. These $`100n`$ cells have equal probabilities. The argument of [Q, §3][Q] applies directly: discard coincident cells and any triangle for which rounding to midpoints changes a sign or produces a tie. This loses $`O(1/n)`$ by pair independence. In each of finitely many affine cases specifying two cells confines the common scalar to boundedly many intervals of length $`O(1/n)`$, since the residual slope is nonzero. Hence the number of third cells per edge is bounded. All probability weights scaled by $`(100n)^2`$ have a bounded common denominator: after dilation by $`n`$ the shift and scalar regions are polygons cut by a fixed rational list of normals with offsets in a fixed rational lattice. The finite-field product and colouring argument there thus gives the error $`O(n/\sqrt g+1/n)`$ in the ratio to $`g^{3/2}`$, with $`n=\lfloor g^{1/4}\rfloor`$. This proves Theorem 1.

## 4. Switches and the segment parameter

Put

```math
 y=4v-1,\qquad T=\mathbb E[x(1-x)],\qquad H=3vwT,\qquad
 -1\le y\le1,\quad 0\le T\le1/4 .
```

The expectation is under the conditional segment law, which may be chosen arbitrarily symmetric if its mass is zero. The independent probability is

```math
             p=\frac{11}{32}-\frac{3y^2}{32}+yH.                     \tag{9}
```

To see this, the only excesses over $`1/4`$ in (6) arise on two types. Two segment vertices and a pole $`B`$ or $`D`$ have excess $`(x-x')^2/4`$; its expectation is $`1/8-T/2`$. A segment vertex and both poles have flux of absolute value $`1/2+\min(x,1-x)`$, with excess $`1/4+x(1-x)`$. Thus the total excess is

```math
              6v w^2(1/8-T/2)+6v^2 w(1/4+T),
```

giving (9). This also explains the choice of construction: at $`v=1/4`$ **no** redistribution along the segment changes $`p`$; for slightly smaller $`v`$ the middle label can lower it.

A switch by any function of a vertex with values in $`\{\pm1\}`$ multiplies each edge sign by the two endpoint values. After any switch the independent positive-edge probability $`P`$ satisfies

```math
                              P\ge(1-\delta)/3.                      \tag{10}
```

Indeed each packed triangle still has at least one positive edge, and the pair marginals are dominated.

We use switches with a parameter $`\theta_i`$ for each label: multiply at vertex $`(i,t)`$ by $`\operatorname{sgn}\cos\pi(t+\theta_i)`$. Conditional on labels, the resulting independent positive-edge probability is

```math
                           g(|\phi_{ij}-\theta_i+\theta_j|).
```

This follows from (6) by adjoining a test label, with phases $`\phi_{i*}=\theta_i`$ and coordinate zero. One may uniformize its coordinate by translation: the product of the three signs is unchanged by the requisite section switches. Below write $`h_i=-\theta_i`$, so the phase tested is $`\phi_{ij}+h_i-h_j`$. One may split any label into two identical copies first, splitting the packing independently at each position. This lets us put half of a possible middle atom on either side for symmetric choices of switches.

Take $`h_B=1/4,\ h_D=-1/4,\ h_{X_x}=0`$. The two-pole edge now has phase one and the phase between $`X_x`$ and a pole has absolute value $`|x-1/2|/2`$. Therefore

```math
  P=\tfrac14+v^2+vw(1/4-T),\qquad
  H\le\frac{1+12y+3y^2}{32}+\delta                                  \tag{11}
```

by (10).

We prove a second bound, useful on the other side of $`y=0`$:

```math
                   H-\frac{10H^2}{27v^2}
                    \ge \frac{-1+12y-3y^2}{96}-\frac{\delta}{3}
                      \qquad (v>0).                                 \tag{12}
```

The squared saving here comes from **using a common random threshold**, not independent switches on the labels.

## 5. The common threshold

Start with $`h_B=-1/4,\ h_D=1/4`$, so the two poles are aligned. Use $`h_{X_x}=0`$ on the left half, $`1`$ on the right (with the symmetric split of §4). Put $`r=\min(x,1-x)`$. To a pole the absolute phase is $`1/4+r/2`$; segment labels in opposite halves have absolute mutual phase one. The resulting probability is

```math
       P_0=\tfrac14+\tfrac14 w^2+\tfrac14 vw+vw\,\mathbb E(r+r^2).
```

Now sample one uniform $`U`$ on $`[0,1]`$, and change the right-hand value $`1`$ to $`0`$ when

```math
                         U\le F(r)=\frac{8r}{3+2r}.
```

This is a distribution of switches, each subject to (10). A changed segment label sees each pole at distance $`3/4-r/2`$, paying extra probability

```math
            g(3/4-r/2)-g(1/4+r/2)
                        =(1-2r)(3+2r)/8.
```

Hence the extra pole cost is $`2vw\,\mathbb E[r(1-2r)]`$ after averaging, since just one half can change. Added to $`vw\,\mathbb E(r+r^2)`$, this makes precisely $`H`$.

Given $`U`$, let $`q`$ be the fraction of the right half changed. The two segment subpopulations then have relative masses $`(1+q)/2,(1-q)/2`$. This saves $`w^2q^2/4`$. To bound the average saving, write $`q=q(u)=\Pr(F(r)\ge u)`$ for the conditional half-law, and $`G(F(r))=r(1-r)`$. Then

```math
 T=\int_0^1 q(u)G'(u)\,du,\qquad
 \int_0^1G'(u)^2\,du
    =\int_0^{1/2}\frac{(1-2r)^2(3+2r)^2}{24}\,dr=\frac{53}{720}.
```

Thus $`\mathbb E q^2\ge(720/53)T^2\ge (40/3)T^2`$, by Cauchy–Schwarz. We obtain

```math
        \frac{1-\delta}3\le\mathbb E P
        \le\tfrac14+\tfrac14 w(w+v)+H-\tfrac{10}3 w^2T^2 .
```

This is (12).

## 6. The remaining scalar inequality

Set $`d=8/17`$. We show

```math
                            p+d\delta\ge 857/2500.                  \tag{13}
```

If $`-d\le y\le0`$, (9) and (11) give

```math
        p+d\delta\ge(11+y+9y^2+3y^3)/32 .
```

The minimum, at $`y=-1+2\sqrt2/3`$, exceeds $`0.34286`$. If $`y<-d`$, use
$`\delta\ge H-(1+12y+3y^2)/32`$ instead, followed by $`H\le 3vw/4`$. Then

```math
        p+d\delta\ge \tfrac{25}{68}+(1+y)^2
             \left(\tfrac{27}{272}-\tfrac{3(1+y)}{32}\right)
             \ge\tfrac{25}{68}.
```

Suppose now $`y>0`$, and put

```math
 H_0=3y/32-19/(20000y),\qquad
 L(y)=(-1+12y-3y^2)/96,\qquad f(h)=h-\frac{10h^2}{27v^2}.
```

If $`H\ge H_0`$, (9) already suffices. Otherwise $`0\le H<H_0`$, and on this interval

```math
     f'(h)\ge 1-\frac{10}{9}\frac{y}{(1+y)^2}\ge\frac{13}{18}>\frac{17}{24}.
```

We claim $`L(y)>f(H_0)`$. Indeed $`67500000y^2(1+y)^2(L(y)-f(H_0))`$ has ascending coefficients

```math
       (361,64125,-646125,767250,4921875,-2109375,-2109375).
```

On the successive intervals with endpoints $`0,1/8,3/16,1/4,1/2,1`$ its degree-six Bernstein coefficients have respective minima with integer parts $`361,52,229,4648,175538`$. These small rational checks can be made by substituting $`y=a+(b-a)t`$ for each interval $`[a,b]`$ and replacing each power $`t^k`$ in coefficient slot $`j`$ by $`\binom{j}{k}/\binom{6}{k}`$. The Bernstein basis is nonnegative and sums to one, proving the claim. By (12),

```math
      \tfrac{17}{24}(H_0-H)\le f(H_0)-f(H)<\delta/3.
```

Thus $`H>H_0-d\delta`$, which again gives (13) since $`y\le1`$.

Finally $`(1+\delta/2)^{3/2}\ge 1+3\delta/4`$, and $`d<\tfrac34(1-857/2500)`$. Substitution into (2) proves (4). $`\square`$

[F]: how-many-triangles-can-be-one-sided.md
[Q]: four-circles-with-orientation-transport.md
