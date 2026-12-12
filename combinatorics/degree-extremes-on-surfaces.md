# Extreme degrees on a fixed surface
## A local peeling argument with a random environment

*Research manuscript. Proposed proof; not externally refereed. No priority claim is made.*

**中文导读。** 随机三角剖分里，邻居最多的顶点，与共同邻居最多的一对顶点，有没有关系？下面保留两张榜单靠前的一整段，还把后一张榜单中夹在每两个共同邻居之间的剖分也记住。在任意固定闭曲面上，这些数据的联合分布都可以用彼此独立的泊松过程近似。最大度的二阶项是负的，最大相邻共同邻点数的二阶项则是正的。证明不需要列出带任意多个洞的曲面地图生成函数。只剥去一个指定顶点旁的一张面，把其余高位顶点的统计量当作任意有界的背景。关键在于，即使主项已经降到常数级，剥面带来的误差仍然足够小。

## 1. Statements

Take a uniform simplicial triangulation of a fixed closed connected surface $`S`$ (either orientability), rooted by a flag, with $`2m`$ faces. Write $`Y_j`$ for its number of vertices of degree $`j`$, and $`\Delta`$ for its maximum degree. Set

```math
 \rho=27/256,\qquad q=3/4,\qquad \delta=10^{-4},\qquad
 D=\lceil(1-\delta)\log_{1/q}m\rceil,\qquad
 p_j=\frac{8(j-2)}{4j^2-1}\binom{-3/2}{j}(-q)^j\quad(j\ge3).
```

Use ordinary total variation distance, taking the supremum over events.

**Theorem 1.** The law of the entire vector $`Y=(Y_j:j\ge D)`$ is within $`O_S(m^{-\epsilon})`$ in total variation of independent Poisson variables with means $`mp_j`$, for some absolute $`\epsilon>0`$. Moreover, for $`3\le j\le\lceil200\log m\rceil`$,

```math
        \mathbb E Y_j=mp_j+
              O_S\left(m^{-0.003}\big(mq^j+0.995^j\big)\right).     \tag{1}
```

**Theorem 2.** The Poisson approximation in Theorem 1 holds jointly with the full marked process of [Common-neighbour extremes, Theorem 3](common-neighbour-extremes.md), hereafter [C]. The two approximating processes are independent. For this joint assertion the error is $`O_S(m^{-\epsilon_S})`$ for some $`\epsilon_S>0`$.

More explicitly set $`x=5/32,\ L=\lceil(1-\delta)\log_{1/x}m\rceil`$. Along with $`Y`$, take at each $`j\ge L`$ the numbers of nonadjacent and adjacent unordered vertex pairs having $`j`$ common neighbours. Their additional independent Poisson means are respectively

```math
       \frac{81}4 m x^{j-1},\qquad
                       3m(j-1)(1-x)^2x^{j-2}.
```

For the marked version omit the exceptions in [C, Lemma 2] and keep the ordered lists of square sectors, with the extra gap position for an edge. Their approximating marks have exactly the laws of [C, §7].

In particular, writing $`M_0,M_1`$ for the two codegree maxima, we have uniformly for integers $`k\ge D,\ i,l\ge L`$,

```math
\begin{split}
 &\Pr(\Delta<k,\ M_0<i,\ M_1<l)\\
 &=\exp\left\{-m\sum_{j\ge k}p_j-24m x^{i-1}
                   -3m x^{l-2}((l-1)(1-x)+x)\right\}
                      +O_S(m^{-\epsilon_S}).                         \tag{2}
\end{split}
```

For the first maximum alone the sum satisfies

```math
       \sum_{j\ge k}p_j=
       \frac{16 q^k}{\sqrt{\pi k}}\left(1+O(k^{-1})\right).
```

Thus the centre for the maximum degree is
$`(\log m-\tfrac12\log\log m)/\log(4/3)`$ up to a bounded term; for the largest codegree of an adjacent pair it is $`(\log m+\log\log m)/\log(32/5)`$ up to a bounded term. Formula (2) retains all lattice effects. The stated asymptotic of the sum follows by Stirling and geometric summation.

On the sphere [Gao and Wormald, Theorems 1–2](https://users.monash.edu.au/~nwormald/papers/degconcrev.pdf#page=2) prove sharp concentration and second-moment estimates for simple triangulations; $`p_j`$ is their first-moment constant. They point out the difficulty of proceeding to higher moments. Here we need no higher-order enumeration of triangulations with prescribed degrees. We establish a first-moment estimate **tested against any bounded function of the remaining high degrees**. Two issues are that peeling can reveal another high degree and that a cutting chord need not cut off a disc. We control each at the scale of the marked degree rather than by a uniform additive error. This distinction matters even for estimating a single extreme level.

## 2. Size conventions and estimates

Use the probability convention of [C, §2]. On a nonsphere $`a_m`$ is the mass with weights $`1/|\operatorname{Aut}|`$ without a root. On the sphere keep one ordered face (the cap), and $`a_m`$ is the rooted count. The flag count is $`12m`$, with trivial stabilizers by propagation across edges, so the laws on invariant statistics agree with the one in §1. Write $`\bar a_m`$ for unrooted mass in either case. Use zero for absent sizes and in sums with a smaller triangulation take only admissible sizes.

We recall the following estimates from [C, §§2–4]:

```math
\begin{gathered}
   m^{-C_S}\le \rho^m a_m\le m^{C_S},\qquad
   a_{m-1}/a_m=\rho(1+O_S(\sqrt{\log m/m})),\\
   \mathbb E\sum_{\deg v\ge t}\deg v\ll_S m e^{-0.020t},               \tag{3}\\
   \sum_{u>J,\ r=m-u}\frac{a_r}{a_m}
         r\rho^{-u}(1+u)^{-5/2}\ll_S mJ^{-3/2}+\log(m+1)
                             \qquad(1\le J\le m).                    \tag{4}
\end{gathered}
```

The first line holds for all sufficiently large sizes and also with $`\bar a`$ instead of $`a`$. The last line is [C, (6)], using its triangular-disc estimate (3). The expected number of simple noncontractible cycles of lengths three through **five**, even times any fixed power of $`\Delta`$, is polylogarithmic in $`m`$. Indeed [C, §4] gives this with length up to four. Including length five changes only constants: capping each rim of an annulus still has bounded cost, the count with the two marked centres still has critical tail bounded by a constant times $`\sum_{s>t}s^{-3/2}`$, and a maximal packing still meets every such cycle. On the sphere this count is zero.

Unless otherwise specified, estimates are at large sizes; the finitely many smaller admissible sizes are absorbed into constants. Write $`P(m)`$ for a bound of the form $`C_S(1+\log m)^C`$, with fixed powers which may vary between estimates. A negligible probability or error is $`O_{A,S}(m^{-A})`$ for every fixed $`A`$. When using this convention in bounds on a fixed range of indices, it is uniform on that range.

**A size bias.** Let $`T_m`$ count *all* degree-three vertices, without reference to the cap. Then

```math
             |T_m-2\rho m|\le m^{0.6}
                      \quad\text{except with negligible probability}. \tag{5}
```

For nonspheres use the moment series in [C, §2] with $`s=\pm m^{-1/2}`$. For the sphere we give the detail allowing the same estimate. With $`\bar A(z)=\sum\bar a_m z^m`$, the moment series for the unrooted mass is

```math
       \sum_m\bar a_m z^m\mathbb E e^{sT_m}
           =\bar A(z(1+(e^s-1)z)^2)+P_0(z,e^s)
```

where $`P_0`$ is a fixed polynomial, zero on a nonsphere. Indeed choose a subset of degree-three centres, delete them and restore their links as triangles. Neighbouring centres, an already filled opposite face or two identical links would force the entire sphere to be a tetrahedron or a triangular bipyramid. Outside these fixed sizes the contraction is simultaneous and inverse to inserting centres in distinct faces. The exceptions affect only a polynomial correction. At $`z=\rho e^{-2\rho s-C s^2}`$ for sufficiently large fixed $`C`$ the right side is polynomially bounded in $`m`$ by (3), also for $`s<0`$ by the positive-coefficient argument in [C, §2]. Division by $`\bar a_m z^m`$ and Markov yield (5).

**Ring operations.** At a vertex of degree $`d\ge400`$ select $`b=\lfloor d/100\rfloor`$ breaks among its link vertices. For each gap insert a new vertex joined to every old vertex of the gap including both ends; complete the triangle from consecutive new vertices to their common break, and cone the new ring to the original vertex. The new size is $`m+b`$. Given the marked centre in the result, its link and the opposite triangles recover the ring and all the breaks. This is [C, (9)] with its proof. In particular, for $`d\le(\log m)^2`$,

```math
     \frac{\bar a_{m+b}}{\bar a_m}\binom db^{-1}
             \ll_S e^{-0.023d}.                                     \tag{6}
```

Use (3), $`\binom db\ge100^b`$, and $`\log(100\rho)/100>0.023`$. Inverse stabilizer counting works equally for several mutually distant marked centres, since each construction and recovery is local and respects all isomorphisms.

Here are three consequences.

* For $`j\le 201\log m`$, the expected number of vertices of degree $`j`$ on a short essential triangle, times $`2j`$, is at most $`P(m)e^{-0.020j}`$. Indeed use the ring at that vertex. Replace the two incident cycle edges by paths across the ring, giving a homotopic closed walk of length at most five. It contains a short essential simple cycle at distance at most one from the marked centre. Use the short-cycle estimate with (6), allowing the $`2j`$ choices. For bounded $`j`$ use the short-cycle estimate directly.
* With negligible exception the **sum of degrees** at vertices of degree $`\ge D-1`$ is at most $`m^{0.97}`$. First impose $`\Delta\le(\log m)^2`$ using (3). If the claim fails, for any fixed $`b_0`$ there are at least $`m^{0.97 b_0}/P(m)`$ ordered choices of $`b_0`$ such vertices at distances greater than four from one another, by greedy selection. Apply the operation simultaneously, counting the new marked vertices by $`O_S(m^{b_0})`$. For each tuple of degrees the left side of (6) with the combined shift and the product of binomials is at most $`O_{S,b_0}(\exp(-0.023\sum d_i))`$ by (3). There are polylogarithmically many degree tuples. Since $`0.023(1-\delta)/\log(4/3)>0.079`$, taking $`b_0`$ arbitrarily large proves the assertion. It remains valid at sizes within $`m^{0.01}`$ of $`m`$, keeping the same $`D`$.
* We will use a sharper **two-centre** consequence once (1) has been proved for ordinary means. If the centre of degree $`j`$ is specified and a second vertex at distance at most two has degree $`d\ge D-1`$, apply (6) at the second vertex, disallowing the first vertex as a break. This retains at least $`0.98`$ of the choices at large sizes. The first vertex still has degree $`j`$: if previously adjacent, one spoke is replaced by one edge to the new ring. The second is now at distance at most three from it. For this operation forget the cap. We can discard $`\Delta>(\log m)^2`$ both before and after, with negligible errors even with the polynomial counting factors; in the output direction the ratio and binomial together are bounded by (6). Hence, given the marked first vertex, the output choices of second vertex are at most polylogarithmic. In particular if

```math
            \mathbb E Y_j\le P(m)(m q^j+h^j),\qquad h=0.995,          \tag{7}
```

at nearby output sizes, the expected number of such first vertices, times $`2j`$, is at most $`P(m)m^{-0.06}(m q^j+h^j)`$ plus negligible error. Sum (6) over $`d\ge D-1`$. All these assertions about high degrees also apply on replacing $`D-1`$ by $`D-O(1)`$ with fixed constant.

## 3. The boundary kernel

Let $`D_j(c)`$ enumerate simple triangulated discs with a specified $`j`$-gon boundary, weighting each triangular face by $`c`$; $`D_2=1`$ is an empty edge. Put $`z=c^2`$, $`b_j(z)=c^jD_j(c)`$ and $`d(z)=cD_3(c)=zT(z)`$, where $`T`$ is the triangular-disc series by internal vertices. Thus $`b_j`$ uses the size after coning off the polygon. A two-gon is only a convention.

By peeling the triangle at a boundary edge as in [Skellam errors, §4 (6)](skellam-involution-errors.md), for every $`j\ge3`$,

```math
 b_2=z,\quad b_3=z d,\qquad
 b_{j+1}=(1+d)b_j-\sum_{i+k=j+1,\ i,k\ge2}b_i b_k .
```

An old third corner splits off two discs. An internal one gives a longer boundary, except that an existing chord between its two immediate neighbours would obstruct the inverse. The chord correction is $`d b_j`$.

Set $`B(w,z)=\sum_{j\ge2} b_j(z)w^{j-2}`$. At $`z=t(1-t)^3`$, $`t(0)=0`$, we have $`d=t(1-2t)`$ by [C, (3)]. Thus

```math
\begin{split}
 w^2B^2+(1-(1+d)w)B-z(1-w)&=0,\\
 K(w,z)=1-(1+d)w+2w^2B
        &=(1-(1-t)w)\sqrt{1-4t(1-t)w}.                             \tag{8}
\end{split}
```

In particular at the critical value $`z=\rho`$ we have $`t=1/4`$, $`d=1/8`$, $`K=(1-qw)^{3/2}`$. Expansion of (8) gives, with $`C_i`$ the Catalan numbers,

```math
 b_j=C_{j-2}t^{j-1}(1-t)^j\big(1-(4-6/j)t\big).
```

For either $`H_j=b_j`$ or $`H_j=b_j/z`$ we have with absolute constants

```math
             \rho^u[z^u] H_j
                \le C(j+1)^C q^j(1+u)^{-5/2}.                     \tag{9}
```

For $`b_j`$, if $`u\le j^2`$ use the value at $`\rho`$. Otherwise Lagrange inversion gives

```math
 \frac{C_{j-2}}{u}[t^{u-j+1}]
       (1-t)^{j-1-3u}\big((j-1)-(2j-3)t\big)(1-4t).
```

For $`a=3u-j+1,\ b=u-j+1`$ or $`u-j`$, the factor $`1-4t`$ reduces the coefficient of $`(1-t)^{-a}`$ at $`b`$ by the multiplier $`1-4b/(a+b-1)=O(j/u)`$. Furthermore

```math
 \binom{a+b-1}{b}\ll
       (3/16)^j \binom{4u}{u}\ll (3/16)^j\rho^{-u}u^{-1/2}.
```

This follows by factorial ratios: each shifted falling product of length $`O(j)`$ differs from the corresponding pure power by a bounded factor since $`u>j^2`$. This proves (9); shifting the coefficient proves its other version.

## 4. Peeling at a specified centre

Fix a cutoff $`D`$ as in §1 for the final target size $`m`$. At smaller and larger sizes use this same cutoff throughout any comparison. For any function $`0\le f\le1`$ of the high-degree counts, let $`V_j(m;f)`$ be the expected sum, over all vertices of degree $`j`$ not on the ordered cap if present, of

```math
                2j f(Y-\mathbf 1_{\{j\ge D\}}\mathbf e_j).
```

Here $`\mathbf e_j`$ is a unit count at level $`j`$ when $`j\ge D`$, and use zero subtraction otherwise. The remaining counts include all other vertices, whether on the cap or not. Write $`V_j(m)`$ for the choice $`f=1`$. For invariant statistics the cap restriction contributes exactly a factor $`1-j/(2m)`$ to the unrestricted expectation on the sphere: the cap is uniform among faces. Define the normalized convolution

```math
           H*V_k=\sum_{u\ge0}[z^u]H\,\frac{a_{m-u}}{a_m}
                                           V_k(m-u;f).               \tag{10}
```

When no confusion can result we suppress $`m,f`$ in the notation.

We claim

```math
 \begin{split}
 V_{j+1}
    &=V_j+d*V_j+(b_j/z)*V_3
        -2\sum_{i+k=j+1,\ i\ge2,\ k\ge3} b_i*V_k+\mathcal R_j .
                                                                    \tag{11}
 \end{split}
```

Here $`j\ge3`$. For $`f=1,\ j\le 201\log m`$, the remainder satisfies

```math
                   |\mathcal R_j|\le P(m)e^{-0.020j}.              \tag{12}
```

For a general test it may additionally count changes in $`f`$ under the following operations; these changes are estimated in §6.

Mark the centre $`o`$ and a directed edge $`uv`$ of its link, giving $`2j`$ choices. Let $`w`$ complete the triangle on $`uv`$ away from $`o`$. If that triangle is the cap, treat it as an error. For each original marked choice this has probability $`1/(2m)`$ on the sphere before restricting the centre, giving (12) by (3).

* When $`w`$ is not on the link, flip $`uv`$ to $`ow`$. This gives a centre of degree $`j+1`$ with a marked directed two-step portion $`u,w,v`$ of its link. There are $`2(j+1)`$ such markings. The inverse is possible exactly when $`uv`$ is absent: it then recreates the peeled triangle. Neither flipped triangle can be the retained cap.
* In a blocked inverse the chord $`uv`$ divides the complement of the star into two pieces unless it gives an essential triangle $`uov`$. In the latter case count the mark as an error. Otherwise, on a nonsphere, the chord cuts off a disc on one side and leaves the surface with a hole on the other. Indeed the circle formed with the two spokes is null homotopic; the two fan sectors of the star are discs, and removing them gives the two complementary pieces along the chord. On the sphere take the side with the cap as the retained side. The two rim lengths are $`3,j`$. Retain one side, coning its rim to $`o`$, with $`uv`$ distinguished in the prescribed direction. The discarded side of length $`3`$ gives $`d*V_j`$, since one extra fan triangle and its disc have been added to the smaller map. The discarded side of length $`j`$ gives $`(b_j/z)*V_3`$, since the fan has gained $`j-2`$ triangles.
* When $`w`$ is on the original link, the two sides of the peeled triangle other than $`uv`$ are chords or link edges. If either chord gives an essential triangle with $`o`$, bound this case by (12). Otherwise the remaining portions are bordered by the two complementary subarcs of the old link from $`v`$ to $`u`$ cut at $`w`$, closed by their respective edges to $`w`$. Their rim lengths sum to $`j+1`$, allowing a degenerate piece of length two. Exactly one portion carries the surface or the retained cap. To see this, the chord circles through the centre separate, so the triangle and the two portions lie in distinct sectors, ignoring empty pieces. Equivalently the two noncrossing chords cut off the portions successively. Both cannot carry topology since then a chord circle would bound no disc on either side. Cone the retained rim of length $`k\ge3`$, marking the directed closing edge. There are two choices for which of the two sides was retained. The other rim of length $`i`$ gives $`b_i*V_k`$: the increase of $`i-1`$ fan triangles together with the peeled triangle adds $`i`$ faces besides the disc. These are precisely the subtractions in (11).

In the last two items each discarded disc has prescribed boundary order, fixed by the directed mark and the chosen side. Reconstruction glues along the indicated edges using fresh vertices everywhere else. No old pair receives an extra edge: in the blocked inverse the chord is retained once, and in the old-corner case the peeled triangle attaches along a retained edge with one fresh third vertex (also when $`i=2`$). Empty sides introduce nothing further. The oriented link marking on the retained cone is recovered from the old mark and conversely, including when $`k=3`$. Any cap is kept in the retained exterior. The constructions are thus bijections with the weights used in (10); one can mark a flag at the cone to see the cancellation of stabilizers. The essential-triangle estimate after (6) completes (12).

We stress that an old third corner on a positive-genus surface is not being treated as if the whole marked link necessarily lies in a planar chart with a planar exterior. Only the stated short chord circles are tested.

## 5. Freezing the area and computing the means

Put $`M_j(m)=m q^j+h^j`$, $`h=0.995`$. First take $`f=1`$. We prove the convenient bound

```math
                     V_j(m)\le C_0 (j+1)^2 M_j(m)                  \tag{13}
```

by induction on $`j`$, simultaneously over sizes. Indices beyond $`200\log m`$ satisfy this directly by (3), after increasing $`C_0`$, since $`m e^{-0.020j}\le h^j`$ there. At fixed small sizes one can use (3) as well. The start is $`V_3=12\rho m+O_S(m^{0.6})`$ by (5), allowing the cap restriction.

Here are details of the bounds in the induction. If (13) is known through degree $`j`$, then for $`3\le k\le j`$ and $`m-m^{0.004}\le r\le m`$,

```math
       |V_k(r)-V_k(r-1)|
             \le C_0 P(m)m^{-0.02} M_k(m)+O_S(m^{-20}).           \tag{14}
```

We record the argument also for a test $`f`$: once (13) holds, (14) holds uniformly in such a test as well. Work first with the unrooted weights $`\bar a`$, inserting a degree-three centre into a uniform face at size $`r-1`$. At size $`r`$ the new law forgetting the marked centre is the bias by $`T_r/\mathbb E T_r`$. By (5) the expected weighted count in this law differs from the unbiased one by $`O_S(m^{-0.4})`$ times its untested expectation, plus negligible error. This uses only nonnegativity and the trivial polynomial bound on the exceptional set. The corresponding marked-vertex sums before and after insertion differ as follows.

* A specific vertex of degree $`k`$ can leave its level only with probability $`k/(2(r-1))`$; for degree $`k-1`$ the analogous estimate controls entries. The new degree-three vertex costs at most six. These errors fit (14) by the induction hypothesis and $`M_{k-1}\le q^{-1}M_k`$.
* For a vertex staying at its level, a change in the test requires that an incident corner of the chosen face have former degree at least $`D-1`$. By §2 this has conditional probability $`O(m^{-0.03})`$ outside a negligible event on the starting map, hence it costs this factor times the untested expectation plus negligible error. In the ordinary induction the test is constant and this step is unnecessary.

The cap correction $`1-k/(2r)`$ costs at most the same error, as it is bounded below by $`1/2`$ at the logarithmic degrees here for sufficiently large $`m`$ and changes by $`O(k/m^2)`$ in one step. This proves (14).

For every convolution in (11), replacing (10) by $`H(\rho)V_k(m;f)`$ costs at most

```math
         (1+C_0)P(m)m^{-0.006}M_{j+1}(m) .                          \tag{15}
```

We give the proof for $`f=1`$ in the induction; the same proof works with the test once (13) is known, using the tested (14). In each case $`H=b_i`$ or $`b_i/z`$, $`i+k=j+O(1)`$, $`i,k=O(\log m)`$.

1. For $`0\le u\le J=\lfloor m^{0.004}\rfloor`$, $`a_{m-u}/a_m=\rho^u(1+O_S(m^{-0.48}))`$ by (3). Sum (14) for at most $`J`$ steps and use $`H(\rho)\le P(m)q^i`$ and $`q^i M_k(m)\ll M_{j+1}(m)`$.
2. For $`J<u\le m/2`$ use (9), (13) and (4). Since $`r=m-u\ge m/2`$, the bound is $`C_0 P(m) M_{j+1}(m)(J^{-3/2}+m^{-1}\log m)`$. The discarded tail of the frozen value for **all** $`u>J`$ is bounded similarly by (9).
3. For $`m/2<u`$ in the actual convolution use (3) at the remaining size $`r`$, keeping the factor $`r`$: $`V_k(r)\ll_S r e^{-0.020k}`$. Then (4) with $`J=\lfloor m/2\rfloor`$ gives an upper bound $`P(m)q^i e^{-0.020k}\le P(m)e^{-0.020j}`$. For $`j\le2\log m`$ the term $`m q^{j+1}`$ is at least a constant times $`m^{0.42}`$, and otherwise $`e^{-0.020j}\ll m^{-0.029}h^{j+1}`$. This proves (15) in the remaining range and also absorbs (12).

All polylogarithmic factors here and in what follows can be chosen independently of the induction constant $`C_0`$. After freezing, the recurrence for the current size has the same coefficients at all degrees. For the ordinary means let $`V(w)=\sum_{j\ge3}V_j(m)w^{j-3}`$. Equations (11)–(15) and their earlier instances give, through degree $`j-2`$ in $`w`$,

```math
     K(w,\rho)V(w)=\frac{B(w,\rho)}{\rho}V_3+
                   \sum_{l=4}^{j+1} e_l w^{l-3},\qquad
      |e_l|\le(1+C_0)P(m)m^{-0.006}M_l(m).                          \tag{16}
```

Here we are computing a degree $`j+1\le200\log m`$, so the same bounds apply at every earlier step. The first term comes from $`1+\sum_{l\ge3}w^{l-2} b_l(\rho)/\rho=B/\rho`$.

By (8), $`[w^a]1/K(w,\rho)=q^a\binom{2a}a(2a+1)4^{-a}`$. Also

```math
         \frac{B(w,\rho)}{K(w,\rho)}
              =\frac{1-(1-9w/8)(1-qw)^{-3/2}}{2w^2}.
```

Consequently the solution with no errors and $`V_3=12\rho m`$ is

```math
                [w^{l-3}]\, 12m B(w,\rho)/K(w,\rho)=2lmp_l .
```

The error in $`V_3`$ costs at most $`P(m)m^{0.6}q^{j+1}`$, and convolution of the $`e_l`$ with $`1/K`$ costs at most
$`(1+C_0)P(m)m^{-0.006} M_{j+1}(m)`$. No exponential amplification is present: $`q^{j+1-l} M_l\le M_{j+1}`$. This proves (13). More precisely, choose a size threshold independent of $`C_0\ge1`$ making the coefficient of $`1+C_0`$ in this last bound at most $`1/4`$ times $`M_{j+1}`$; then choose $`C_0`$ large enough for smaller sizes, the explicit leading term and the direct large-degree bound. The induction closes.

We have also proved (1) by absorbing the polylogarithms, dividing by $`2j`$ and removing the possible cap restriction. At the rounding endpoint use (3) directly if $`j>200\log m`$. In particular (7) holds at every required size.

## 6. Peeling with a test

For any fixed test $`0\le f\le1`$ at the target size, we now prove

```math
    \left|V_l(m;f)-2lmp_l\mathbb E f(Y)\right|
                      \le O_S(m^{-0.003}) M_l(m)
            \qquad(3\le l\le\lceil200\log m\rceil).                 \tag{17}
```

Uniformity includes tests depending on the target size. The base value follows directly from (5): removing the specified degree-three count does not change the high vector, so $`V_3(m;f)=12\rho m\mathbb E f(Y)+O_S(m^{0.6})`$. The shifts in (15) have already been justified for the test. We only need to bound the extra differences in (11).

**Flips.** Only the marked centre and the other three vertices of the two flipped triangles change degree. A different vertex changing the high histogram has degree at least $`D-1`$ before the flip and distance at most two from the centre. Thus the last estimate of §2 bounds the resulting error by $`P(m)m^{-0.06}M_j(m)`$ plus negligible error. The centre is removed in both tested vectors; crossing the cutoff at the centre itself has no effect.

**Glued pieces.** For the three kinds of products the comparison is between the rest in the smaller map and the rest after gluing. For discarded sizes $`u>J`$, ignore the tests altogether and apply steps 2 and 3 of (15). Otherwise, every old vertex except the marked centre that could change degree is a neighbour of the centre in each map. Every added rim vertex is a neighbour in the expanded map. If such a vertex has degree at least $`D`$ in the expanded map, the number of marked possibilities is bounded by the two-centre estimate there, using the original bijection. For high vertices among the affected old ones in the smaller map apply the same estimate at size $`r=m-u`$; summing the products costs at most a further $`P(m)q^i`$ factor by (9) and the size ratios. These errors are bounded by $`P(m)m^{-0.06}M_{j+1}(m)`$ plus negligible errors.

It remains to treat a vertex strictly interior to the discarded polygon. For $`H=b_i`$ or $`b_i/z`$, the critical weight of discs in $`H`$ at exponents $`u\le J`$ with an interior vertex of degree $`\ge D`$ is at most

```math
                     P(m) q^i J e^{-0.023 D}.                       \tag{18}
```

Indeed mark such a vertex of degree $`d'`$ and apply the ring operation inside the polygon. It does not alter the rim, even when the link of the chosen vertex touches it. The resulting disc has at most $`O(J+\log m)`$ choices for its marked interior vertex: $`i\le201\log m`$ and the old degree is at most the old vertex count. With $`b=\lfloor d'/100\rfloor`$, passing back costs at most $`\rho^{-b}/\binom{d'}b\ll e^{-0.023d'}`$ at critical weights. Sum over $`d'\ge D`$ and use $`H(\rho)\le P(m)q^i`$. This proves (18), also when the empty-edge term is present as it has no interior vertex. Multiplication by the smaller marked count with the ratio bound in step 1 of (15) gives a negligible contribution at the precision of (15).

These estimates prove (16) with the tested $`V_j`$, allowing the same size of error. Solving it as before gives (17).

**From (17) to a process.** Divide (17) by $`2l`$, undo the cap factor, and take a separate arbitrary test $`f_l`$ at each $`l\ge D`$. The proof of (17) used the *same* test in the lower-degree recurrence for each output; its uniform bound now allows a different such choice for every output. For $`l>200\log m`$ use (3). We obtain

```math
 \sum_{l\ge D}
  \left|\mathbb E\left[Y_l f_l(Y-\mathbf e_l)\right]
                            -mp_l \mathbb E f_l(Y)\right|
                    =O_S(m^{-0.002}) .                             \tag{19}
```

A summand with zero multiplier uses no deleted count. Indeed $`\sum_{l\ge D} M_l(m)=O(m^\delta+1)`$. As in [C, §8], apply this inequality to the first differences of the solution of the independent immigration-and-death Poisson equation, splitting them into positive and negative parts. They have magnitude at most one for a test in $`[0,1]`$, since an extra initial particle survives to time $`t`$ with probability $`e^{-t}`$. This gives the claimed distance on every finite projection, hence on the whole vector by exhaustion. This proves Theorem 1.

## 7. Simultaneous degree and codegree extremes

We keep the high degrees as a background in the **strip** argument, not conversely. This avoids any need to identify all long common-neighbour strips next to a flipped edge.

We first check how much degree a pole gains. For a single square sector $`\sigma`$, with number $`s=f(\sigma)/2`$ and a specified one of the two poles $`u`$, put

```math
                G=\deg_{\sigma}u-1 .
```

The sector has $`s-1`$ internal vertices and no pole diagonal, so $`G\le s`$. Under the probability law $`\pi(\sigma)=\rho^s/x`$ of [C, §5] the size series is $`X=1-1/T`$. Therefore

```math
                       \mathbb E G\le \rho X'(\rho)/x=27/10.         \tag{20}
```

Here $`T(\rho)=32/27`$ and $`T'(\rho)=(4/3)^6`$ by the formula for $`T`$.

For an explicit small exponential moment, cone the square off by one vertex. In the resulting sphere $`u`$ has degree $`j=G+2`$, and we mark a directed link edge from the cone vertex to the first specified middle of the square. This recovers the numbered square: the link of the cone vertex has length four, with its order fixed by the pole and the first middle. Spheres marked at a degree-$`j`$ vertex with a directed link edge are counted by $`b_j`$, by deleting its open star. Consequently

```math
 \Pr(G=i)\le \rho^{-2} x^{-1} b_{i+2}(\rho)
           \le 122\, q^i/i\qquad (i\ge1).                           \tag{21}
```

We used $`C_{j-2}\le4^{j-2}`$, giving $`b_j(\rho)\le3q^j/(8j)`$. From $`e^y\le1+y+y^2e^y/2`$ for $`y\ge0`$, (20)–(21) imply

```math
 \log\mathbb E e^{0.001 G}\le
 0.0027+0.0000005\cdot122\sum_{i\ge1}i(0.751)^i<0.004 .             \tag{22}
```

Write $`\mathcal N`$ for the high marked strip process and $`\theta_a`$ for the means at individual types of [C, (13)]. In its exact insertion formula [C, (14)] we may evaluate a test of the remaining process **and** the degree histogram of the resulting map: the identity is a bijection with the marked map on the left. We claim

```math
 \sum_a\left|\mathbb E[\mathcal N(a)
        f_a(\mathcal N-\mathbf e_a,Y)]-\theta_a\mathbb E f_a(\mathcal N,Y)\right|
                           =O_S(m^{-\epsilon})                       \tag{23}
```

for some $`\epsilon>0`$, uniformly in the tests $`0\le f_a\le1`$.

Here are all modifications to [C, §8]. Ignore levels $`j>1.01\log_{1/x}m`$, at cost $`O_S(P(m)m^{-0.01})`$ by its first-moment argument following (15). For the rest there are at most $`0.55\log m`$ ordinary sectors per list. As in that proof separate total sector sizes $`>m^{0.001}`$ using [C, (7)]. At smaller sizes perform the same coupling at a uniform eligible edge with the cleanliness indicator, not conditioning on it. Outside the exceptional events of [C, §8], all four old corners and the individual sector maximum degrees are below $`\lfloor L/5\rfloor`$. Thus the degree histogram from $`D`$ upwards cannot change at an interior vertex other than the poles or at either old opposite corner. Other old vertices outside the poles are unchanged.

For either pole its degree gain is at most $`\sum G+2`$: each successive ordinary sector supplies at most one new middle and its internal neighbours at that pole, with the special gap allowed for in the constant. At the unrestricted independent sector law the probability that the sum exceeds $`3.2\log m`$ is at most

```math
             m^{-0.0032+0.004(0.55)}=m^{-0.001}
```

by (22). Use a union bound for the two poles. This is an **averaged** bound over lists, and applies in the summed error of (23) because the size-ratio factor on the retained sizes is uniformly within $`1+O_S(m^{-2/5}\sqrt{\log m})`$ of its critical factor. No conditional independence on fixing the total size is required. Since

```math
                     \lfloor L/5\rfloor+3.2\log m+2<D
```

for all sufficiently large $`m`$, the two poles still fail to enter $`Y`$.

Finally restore the size by inserting degree-three centres in at most $`m^{0.001}`$ distinct faces as in [C, §§2, 8]. A vertex of old degree $`d'`$ has final degree at most $`2d'`$, since at most one centre is inserted per old incident face. The same requirement there, that no chosen face meet a vertex of former degree at least $`\lfloor L/5\rfloor`$, suffices to preserve $`Y`$. The new centres do not enter it. Thus the only extra error in the local coupling is $`O(m^{-0.001})`$ per list law after averaging. The prefactors summed over adjacency, level and split cost $`O(m^\delta\log m)`$ by [C, §§7–8]. Together with the original errors there this proves (23).

Run the strip immigration-and-death equation with the histogram $`Y`$ held fixed as an extra argument of the test. The first-difference bound is unchanged, so (23) gives total variation approximation of $`(\mathcal N,Y)`$ by the product of the Poisson strip law with the *actual* histogram law. Substitute Theorem 1 in this product. Forgetting the decorations and restoring the exceptional pairs of [C, Lemma 2] gives the unmarked version and (2). This proves Theorem 2. $`\square`$

## 8. A moment consequence for the maximum

For clarity, a total variation assertion by itself need not control the variance of an unbounded maximum. Here put

```math
             d_m=\frac{\log m-\tfrac12\log\log m}{\log(4/3)} .
```

Let $`Z_m`$ be the largest occupied degree in the independent Poisson model with means $`mp_j`$ at $`j\ge3`$, taking zero if empty. For every fixed positive integer $`a`$,

```math
       \mathbb E(\Delta-d_m)^a
                      =\mathbb E(Z_m-d_m)^a+O_{S,a}(m^{-\epsilon_a})
                                                                    \tag{24}
```

for some $`\epsilon_a>0`$. In fact the total variation estimate of (19) suffices between $`D`$ and $`200\log m`$, with weight $`O_a((\log m)^a)`$. The lower tail below $`D`$ has the same weight and probability $`O_S(m^{-0.002})`$ by (19) and the Poisson zero probability. For the upper tail use (3) and the geometric bound on $`p_j`$, summing with polynomial weights. Finally the absolute moments of $`Z_m-d_m`$ are bounded uniformly: above $`d_m`$ its right tail is at most $`Cq^t`$ at offset $`t\ge0`$, and the left tail is at most $`\exp(-c q^{-t})`$ down to level three by the estimate of the mean tail, with a possible empty outcome of probability exponentially small in $`m`$. In particular the variance of $`\Delta`$ is bounded, and (24) preserves the bounded oscillations rather than smoothing them over the lattice.
