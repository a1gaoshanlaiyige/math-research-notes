# All sharp matrix tests for four-bit margins
## Rigidity, two decompositions in characteristic two, and arbitrary tensor length

*Research manuscript. No priority claim is intended.*

> **导读。** 秩证书不只存在一个上限，还可以分类所有达到上限的矩阵。特征非二时答案只有一种：把五个符号函数的外积张量化，作若干份直和，再作固定换基。特征二时出现真正不同的取等形，由每块的两组直和分解控制。尽管允许各块耦合，分属不同块的分解却必须彼此交换。本文也给出 Clebsch 图补图最优分数 Haemers 表示的刚性和一个稳定性界。

## 1. The classification

Use [the rank bound](rank-certificates.md), abbreviated [R]. Put $X=\{0,1\}^4$. A test is a matrix $M(x_1,\ldots,x_r)$ over a field K whose entries on $X^r$ are multilinear polynomials of degree at most two **per block**. Equivalently, its entries are in the span of indicators prescribing two bits in each block. The functional $\Lambda$ assigns one to every such indicator in one block; use $\Lambda_r=\Lambda^{\otimes r}$ on r blocks. Equivalently the one-block weights are $-1$ at zero, $+1$ at the four weight-one vectors and the weight-four vector, and zero elsewhere.

Write $d=\operatorname{rank}\Lambda_r M>0$. Call a test sharp if it attains the first inequality of [R, (1)], that is,

```math
\sum_x\operatorname{rank}M(x)
       =(16/c_K)^r d,\qquad
 c_K=\begin{cases}5&\operatorname{char}K\ne2,\\32/7&\operatorname{char}K=2.\end{cases}
 \tag{1}
```

Equivalence allows constant invertible left and right changes of basis and padding with zero rows and columns. All sharp tests can be reduced this way to d-by-d matrices.

**Theorem.** The complete list up to this equivalence is as follows. Write $U$ for a nonzero auxiliary vector space of dimension e.

1. Away from characteristic two, $d=5^r e$. Put $v(x)=(1,(-1)^{x_1},\ldots,(-1)^{x_4})^{\mathsf T}$ on one block. The matrices are

```math
\bigotimes_{i=1}^r\left(v(x_i)v(x_i)^{\mathsf T}\right)
                     \otimes I_U . \tag{2}
```

2. In characteristic two, $d=4^r e$. As in [R, §4], change the binary coordinates on each block so the weight polynomial of $\Lambda$ becomes $x_1x_2+x_3x_4$ modulo affine functions. Put $J=E_{12}+E_{21}+E_{34}+E_{43}$, where $E_{ij}$ are matrix units. On block i take two decompositions of U with projections

```math
(P_{i,s})_{s\in X},\qquad (Q_{i,t})_{t\in X}.
```

Within each family the projections are pairwise orthogonal idempotents summing to I; zero parts are allowed. Require

```math
Q_{i,s}P_{i,s}=0,\qquad
       \text{projections for different blocks commute}. \tag{3}
```

Commutation between P and Q on the same block is **not** required. Then the matrices are

```math
\sum_{s,t\in X^r}
    \left(\bigotimes_{i=1}^r J(x_i+s_i)(x_i+t_i)^{\mathsf T}\right)
                       \otimes \prod_{i=1}^r P_{i,s_i}Q_{i,t_i}. \tag{4}
```

Vectors in the four-dimensional factors are columns. The normalization in (4) gives $\Lambda_r M=I$.

Here “complete list” means a necessary and sufficient parametrization; different choices need not be inequivalent. In both cases normalizing the prescribed matrix sum to the identity turns left-right equivalence between reduced tests into simultaneous similarity.

The smallest possible prescribed rank d for a test attaining **also** the maximum-rank bound $d=c_K^r\max_x\operatorname{rank}M(x)$ is $5^r$ away from characteristic two and $32^r$ in characteristic two. The first assertion follows from (2). In characteristic two the common point rank must be $7^r d/32^r$, forcing the divisibility. Pair the sixteen vertices into eight disjoint ordered pairs $(s,t)$. On one block take the direct sum of $J(x+s)(x+t)^{\mathsf T}$ over those pairs. Exactly one summand vanishes at each point, giving point rank seven and prescribed rank 32. Take tensor powers.

We give the graph and matrix arguments in detail. All one-block rank inequalities used below are proved in [R].

## 2. Optimal configurations on the folded five-cube

Use vertices in the binary four-space with five generators having sum zero, any four independent. Adjacency means differing by one generator. Over any field let $U_t$ be subspaces of dimension d in an m-dimensional space E such that

```math
U_t\cap\sum_{u\sim t}U_u=0 .
```

By [R, §2], $m\ge16d/5$. Put

```math
W_c=\bigcap_{u\sim c}U_u,\qquad \delta=m-16d/5 .
```

**Rigidity and stability.** The sixteen $W_c$ are always in direct sum, and

```math
\frac1{16}\sum_c\dim W_c\ \ge\ d/5-52\delta/3 . \tag{5}
```

In particular when $\delta=0$,

```math
E=\bigoplus_c W_c,\qquad U_t=\bigoplus_{c\sim t}W_c,
                  \qquad \dim W_c=d/5. \tag{6}
```

This classifies optimal subspace configurations for the fractional Haemers bound of the complement of the Clebsch graph, in the convention of [R, §2].

Write a generator as i and omit a plus sign in vertex names. For fixed t the five spaces $W_{ti}$ are independent: the two indexed by i,j belong to $U_{tij}$, whereas each of the remaining three belongs to some $U_{tkl}$ with k,l among the remaining three. These latter vertices are neighbors of $tij$ since the five generators sum to zero. Therefore every pair of the five spaces has sum disjoint from the sum of the other three. Two individual spaces are disjoint as well, by putting their indices on opposite sides of such a partition. For a relation among all the $W_c$, those indexed by neighbors of t belong to $U_t$; every other term belongs to some $U_u$ with $u\sim t$. The preceding independence, applied at every t, proves the direct sum.

Use the averaged ranks $a,b,c,u,v,h,k,j,e_0$ of [R, §2], writing $e_0$ for the rank of the five leaves. Let $s_1,\ldots,s_9$ be the nonnegative slacks of its inequalities (4),(5), right minus left. Their weighted sum with weights $1,5,3,1,5,2,3,3,5$ is $5e_0-11d\le5\delta$. Substituting $u=2a-d-s_3,\ h=d+a+s_8,\ j=d+b+s_1$ into those inequalities gives

```math
5a=8d+4s_8+4s_3-2s_1-2s_4+s_6-s_7 .
```

In particular the mean dimension A of the intersection for two distinct nonadjacent vertices is $2d-a\ge 2d/5-4\delta/3$.

For fixed t write $I_{ij}=U_t\cap U_{tij}$. If $i,j,k,l,n$ are distinct, $I_{ij}+I_{ik}$ is disjoint from $I_{ln}$ inside $U_t$. Hence the mean dimension T of the intersection of three leaves about one center satisfies

```math
T\ge3A-d ,
```

by averaging $\dim(I_{ij}\cap I_{ik})$. All averages here can be taken over uniform t and a uniform ordering of the five generators.

For two leaves $ci,cj$ of c, the other center is $cij$. Inside $U_{ci}\cap U_{cj}$ take the intersections with $U_{ck}$ and with $U_{cijl},U_{cijn}$, respectively. The first space is disjoint from the sum of the latter two by adjacency. The intersection of those latter two is a four-leaf intersection at center $cij$. Thus if $T_4,T_5$ denote the corresponding means for four and five leaves, then

```math
A\ge 3T-T_4,\qquad T_5\ge2T_4-T .
```

The second inequality takes two four-leaf intersections inside the intersection of the three common leaves. This yields $T_5\ge13A-5d$, proving (5).

At equality the sixteen independent spaces fill E, and the five incident ones fill each $U_t$ by summing dimensions over t. To obtain the individual dimensions, the adjacency matrix on real-valued functions on the vertices has no zero eigenvalue: the binary characters diagonalize it, with eigenvalues sums of five signs. Thus the equations $\sum_{c\sim t}\dim W_c=d$ have the unique solution stated in (6).

## 3. One block away from two

We will use one feature also for rectangular tests. For a sharp one-block matrix the span of all point images is exactly the image of its prescribed sum, and likewise for row spaces. We prove this first away from characteristic two.

Factor $M(x)=A_x B_x$ through spaces $E_x$ of the point ranks, and concatenate the $A_x$ horizontally and the $B_x$ vertically into A and B on $E=\bigoplus_x E_x$, so $\dim E=m$ is the sum of point ranks. For $t\in X$ write $D_t$ for the diagonal sign $(-1)^{t\cdot x}$ on $E_x$. As in [R, §3], $AB=4\Lambda M$ and $AD_t B=0$ for the five generators t of weights three and four.

Take a d-dimensional subspace V of $\operatorname{im}B$ on which A is injective. The subspaces $D_t V$ satisfy the graph condition with equality. By (6) the sum of the five neighbors of V has dimension $m-d$ and lies in $\ker A$. Therefore $\operatorname{rank}A=d$, and the point images are contained in $\operatorname{im}\Lambda M$. Transposing proves the corresponding statement for B. We may thus discard zero rows and columns, taking $V=\operatorname{im}B$ and $\Lambda M=I_d$.

The spaces $W_c$ in (6) are carried to $W_{c+t}$ by $D_t$, so identify each with $W_0$ by $D_c$. The projection to $E_x$ is $16^{-1}\sum_t(-1)^{t\cdot x}D_t$, by character orthogonality. Identify the input with V by B; on E the map $BA/4$ is projection to V along the ten distance-two summands and the center. Hence $M(x)$ has block entries

```math
\tfrac14(-1)^{(c+c')\cdot x} I_{W_0},
            \qquad c,c'\text{ among the five generators}.
```

Multiplying all five signs by the same weight-four character turns them into the five entries of $v(x)$, giving the normalized version of (2).

## 4. The alternating tensor in characteristic two

Keep the rectangular factorization of §3, now in characteristic two and in the binary coordinates of (4). Write $x_i$ also for the diagonal with that value on $E_x$. We have

```math
AB=Ax_i B=0,\qquad A(x_1x_2+x_3x_4)B=\Lambda M.
```

For any d-by-d compression with $\Lambda M=I_d$ let $G_{ij}=A x_i x_j B$ using the compressed maps, and $R=\operatorname{rank}(G_{ij})_{1\le i,j\le4}$. The argument of [R, §4] gives

```math
m\ \ge\ \operatorname{rank}A_{\rm full}+\operatorname{rank}B_{\rm full}+R,
             \qquad R\ge3d/2 .
```

Indeed all $x_i\operatorname{im}B_{\rm full}$ lie in $\ker A_{\rm full}$; the four compressed output maps $A x_i$ together kill $\operatorname{im}B_{\rm full}$ and have image on this kernel of dimension at least R. By sharpness $m=7d/2$, hence both full ranks are d. This proves the point image and row space assertions in characteristic two as well. Discard the zero padding, keeping the normalization $\Lambda M=I_d$.

Put $G(a,b)=\sum a_i b_j G_{ij}$ and $S_a=\sum_b\operatorname{im}G(a,b)$ for four-vectors a,b. The equality argument in [R, §4] gives, also after extending the field,

```math
\max_a\dim S_a=3d/4,\qquad
                    \operatorname{rank}G(a,b)\le d/2. \tag{7}
```

For the second assertion take a general pair over an algebraic closure, where $S_a+S_b=K^d$ and the image lies in their intersection; the rank bound extends by the minors. Hereafter any use of a general point is over this closure. The resulting polynomial identities hold over K.

Write $G(z)=\sum_{i<j}z_{ij}G_{ij}$ on bivectors, $z_0=e_1\wedge e_2+e_3\wedge e_4$, and

```math
l(z)=z_{12}+z_{34},\qquad
     f(z)=z_{12}z_{34}+z_{13}z_{24}+z_{14}z_{23}.
```

Thus $G(z_0)=I$. If $f(z)=0,\ l(z)=1$, then z and $z+z_0$ are both decomposable by the four-dimensional Plücker equation. By (7) the images of $G(z)$ and $I+G(z)$ are complementary, so $G(z)$ is idempotent. Rescaling on the open set $l(z)\ne0$, and using irreducibility of the quadric $f=0$, gives the polynomial identity

```math
G(z)^2+l(z)G(z)=f(z) I . \tag{8}
```

Indeed each entry on the left is a quadratic vanishing on the quadric and the multiplier is determined at $z_0$. The quadric is irreducible since its polar form is nonsingular of rank six.

We describe this elementary matrix algebra explicitly. Put
$A_1=G_{13},B_1=G_{24}, A_2=G_{14},B_2=G_{23}$.
By (8),

```math
A_i^2=B_i^2=0,\qquad A_iB_i+B_iA_i=I ,
```

and different pairs commute. The abstract algebra with these relations is $\operatorname{Mat}_4(K)$: one pair gives the two off-diagonal matrix units of $\operatorname{Mat}_2(K)$ and their products give the diagonal units; words reduce to their span. Take the tensor product for two commuting pairs.

For the model put $L_{ij}=E_{kl}+E_{lk}$ when $\{i,j,k,l\}=\{1,2,3,4\}$ and $L_{ii}=0$. Put

```math
\Gamma_{ij}=J L_{ij}.
```

These four-by-four blocks satisfy (8). For example they arise from $M(x)=Jx(x+e_1)^{\mathsf T}$: summation against $x_i x_j$ picks the complementary pair, and this test attains (1). Thus the four cross blocks $\Gamma_{13},\Gamma_{24},\Gamma_{14},\Gamma_{23}$ realize the displayed full matrix algebra. After a single simultaneous conjugation the G cross blocks are these model blocks tensored with $I_U$, for $d=4\dim U$. This follows directly by splitting a module by the four diagonal matrix units and identifying their images by the other units.

Both $G_{12}$ and $\Gamma_{12}\otimes I_U$ have commutator with each cross block equal to that cross block, by (8). Their difference is therefore $I_4\otimes D$ by the matrix units, and $D^2=D$ by idempotence. On the image of D this changes $\Gamma_{12}$ into $I+\Gamma_{12}$. But the joint image of $\Gamma_{12},\Gamma_{13},\Gamma_{14}$ spans three dimensions, while replacing the first block by $I+\Gamma_{12}$ gives four. By (7) at $a=e_1$, D must vanish. Consequently the full list is

```math
G_{ij}=\Gamma_{ij}\otimes I_U . \tag{9}
```

## 5. Recovering the two decompositions

Multiply the test on the left by $J\otimes I_U$ temporarily. Thus the prescribed sum is $J\otimes I_U$, and the G blocks in (9) become $L_{ij}\otimes I_U$. Continue to use A and B for the new factorization. Split B horizontally into four maps $B_i:U\to E$.

On $\ker A$, the common kernel of the four maps $A x_l$ is exactly $\operatorname{im}B$, by equality in the dimension bound of §4. Consequently

```math
x_i B_i\in\operatorname{im}B,\qquad x_i B_j+x_j B_i\in\operatorname{im}B,
```

where membership denotes that the map takes values in that space. Indeed their images under $A x_l$ vanish by the alternating four-index tensor $L_{li}$. Moreover, modulo $\operatorname{im}B$ the six maps $x_iB_j$ for $i<j$ give an injection of $U^6$ into the quotient: applying the maps $A x_l$ places each input in distinct ordered complementary positions. In particular all coefficient comparisons below hold as identities of maps on U.

Write $x_iB_i=\sum_j B_j C_{ji}$. Multiply by $x_i$ and use $x_i^2=x_i$. Independence modulo $\operatorname{im}B$ gives $C_{ji}=0$ except when $j=i$; write $C_i=C_{ii}$. Then $C_i^2=C_i$. Put $D_i=I+C_i$. For $i\ne j$, writing $x_iB_j+x_jB_i$ in the B slots and multiplying by $x_i$ gives, modulo $\operatorname{im}B$, the single component $x_iB_jD_i$. Doing the same with $x_j$ gives the full formula

```math
x_i B_j+x_j B_i=B_jD_i+B_iD_j .
```

Multiply this exact formula by $x_i$ again. After cancelling $x_iB_j D_i$ it reads

```math
(x_iB_j+x_jB_i)C_i=B_i C_iD_j .
```

The left side is $B_iD_jC_i$, so the $D_i$ commute.

Their simultaneous binary eigenspaces decompose U; denote the associated projections by $Q_t$ for $t\in X$. At the summand $E_x$, the four maps $B_i$ restricted to $Q_t U$ are zero when $x_i=t_i$, and identical for all i with $x_i\ne t_i$, by the two displayed B identities. Thus the point map $B_x$ factors through

```math
\mathcal R_x=\sum_t (x+t)^{\mathsf T}\otimes Q_t:
                         K^4\otimes U\longrightarrow U.
```

Here the subscript x on a point map always denotes projection to or inclusion of $E_x$, not a block of four. Applying the same argument to the transpose, whose $L_{ij}$ blocks are identical, gives projections $P_s$ and a factorization of $A_x$ through the output map

```math
\mathcal L_x=\sum_s (x+s)\otimes P_s:
                         U\longrightarrow K^4\otimes U.
```

The block with output $P_s U$ and input $Q_t U$ therefore has the form

```math
(x+s)(x+t)^{\mathsf T}\otimes H_{st}(x).
```

**Quadratic observation.** Any such block of degree at most two has a constant choice of $H_{st}$. By translating and changing the four binary coordinates, and making the corresponding constant left and right changes on the four-dimensional factors, take $s=0$ and $t=0$ or $e_1$. For any two distinct positions among 2,3,4 the corresponding entry is $x_i x_j H_{st}(x)$, supported on $x_i=x_j=1$. The degree bound makes this a constant multiple of $x_i x_j$, by multilinear expansion. The three constants agree by overlap. Subtract the resulting constant model. Each diagonal entry at positions 2,3,4 can now be nonzero at most at the two points with just that one bit set among those positions. A degree-at-most-two scalar polynomial cannot be supported on those two points unless zero: restrict the first bit, leaving at most one point of a three-cube. Hence the only possible remaining points are 0 and $e_1$, ruled out by the same argument on every entry.

It follows that the test is $\mathcal L_x H\mathcal R_x$ with H constant. Applying $\Lambda$ gives $J\otimes H$, hence $H=I_U$. Here we used that every coefficient of an affine function is killed by $\Lambda$, and $\Lambda(xx^{\mathsf T})=J$. The latter follows either from the weight polynomial or directly from complementary pairs. The point rank is now the rank of $\mathcal L_x$ restricted to $\ker Q_x$, since $\mathcal R_x$ has precisely that image. The kernel of $\mathcal L_x$ is $P_xU$. Thus

```math
\operatorname{rank}M(x)\ge e-\operatorname{rank}P_x-\operatorname{rank}Q_x,
```

with equality precisely when $Q_xP_x=0$. The sum on the right is $14e=m$, giving (3). Restoring J on the left proves (4) for one block.

## 6. Point images and their preserving operators

Two elementary observations let us iterate without assuming that the test factors over its blocks.

**Images of a slice.** For any sharp test, summing out any selection of blocks gives a sharp test in the remaining ones, and every slice obtained by fixing some blocks is sharp or zero. Indeed apply the averaging inequality [R, (1)] in either order; all deficits are nonnegative. Here and below a zero prescribed sum with equality forces the entire matrix to vanish. By induction on the blocks summed out, the span of the point images on each slice equals the image of its prescribed sum, and the analogous row space assertion holds. This follows from the rectangular one-block statement in §§3–4, summing one block at a time. In particular the zero padding may always be removed.

**Preserving operators in characteristic two.** For the one-block model $M(x)=(J\otimes I)\mathcal L_x\mathcal R_x$ satisfying (3), the endomorphisms preserving every point image are exactly

```math
I_4\otimes C,\qquad C\text{ commuting with every }P_s,Q_t. \tag{10}
```

The same is true for endomorphisms preserving every point kernel. To see the image assertion omit J by conjugating the operator, which leaves the claimed answer unchanged. The point image is $\mathcal L_x(\ker Q_x)$. Suppose T preserves all of these. For $u\in Q_t U$ and $x\ne t$ we then have

```math
(I_4\otimes P_s)T\mathcal L_xu\ \in\ (x+s)\otimes P_s U .
```

The left side is affine in x. Any such affine function taking values parallel to $x+s$ except possibly at one vertex has the form $(x+s)\otimes z$ with z constant. Indeed the two-coordinate cross products have degree at most two and vanish except possibly at that vertex, hence vanish everywhere. Translate s to zero. Evaluating at $e_i,e_j,e_i+e_j$ shows the constant term belongs to every two-coordinate plane tensored with the coefficient space and is therefore zero. The same evaluations make the four proportionality factors equal.

Adding over s and t gives $T\mathcal L_x=\mathcal L_x C$ for all x with a fixed C. Comparing linear coefficients in x yields $T=I_4\otimes C$. Comparing constant terms gives commutation with each $\sum_s s_i P_s$, hence with their simultaneous eigenprojections $P_s$. Now $C$ preserves $\ker Q_x$, since $\ker\mathcal L_x=P_x U\subseteq\ker Q_x$. This for every x is equivalent to commuting with all $Q_x$, by intersecting the kernels other than each designated one. The converse is immediate. Transposing gives the kernel assertion: after removing the harmless J factor, the two projection families exchange roles and are transposed.

For the r-block model (4), once shown sharp, the corresponding two algebras are again both $I_{4^r}\otimes C$ with C commuting with every projection. Indeed by the slice observation, preserving all images implies preserving the images of the matrices obtained by summing out all but any given block. These latter matrices are the one-block models with extra identity factors, because different-block projections commute. Apply (10) for every block. The intersection requires identity tensor factors at every four-dimensional slot, as is seen by commutation with the individual matrix units. The same reasoning holds for kernels, or use row spaces. Conversely every operator displayed preserves all point images and kernels.

## 7. Tensor length and possible couplings

First check sufficiency. Formula (2) is sharp by [R]. For (4) the prescribed sum is the identity, using commutation and the one-block calculation. Fix the point x and temporarily omit the output J factors. The product of the input maps $\mathcal R_{i,x_i}$, consuming one four-dimensional slot at a time, maps onto $\bigcap_i\ker Q_{i,x_i}$. Indeed split U by the joint Q projections: on each summand the contraction is onto or zero according as every $t_i\ne x_i$ or not. Likewise the combined output maps $\mathcal L_{i,x_i}$ have common product kernel $\sum_i P_{i,x_i} U$. They may be grouped outside the input maps by cross-block commutation. Therefore the point rank is

```math
\operatorname{rank}\prod_i (I-P_{i,x_i})(I-Q_{i,x_i}).
 \tag{11}
```

For clarity, the product of $I-Q_{i,x_i}$ projects onto the input image and the product of $I-P_{i,x_i}$ has the output kernel. Each paired factor in (11) is itself an idempotent by (3). For fixed indices of all other blocks the image of their product is stable under both families of the remaining block. Restricting to that image and summing ranks over the last index multiplies its dimension by 14, just as in §5. Iteration gives $14^r e$, proving sharpness. This also justifies the last paragraph of §6.

For necessity use induction, taking $r\ge2$, with padding discarded. Write one variable as x and the others as y. Integrate out y. The resulting one-block test is sharp; use constant changes on the entire matrix to put it in the normalized form of §3 or §5.

Away from characteristic two the slice image and row space assertions give

```math
M(x,y)=\tfrac14 v(x)v(x)^{\mathsf T}\otimes N_x(y).
```

For fixed y all entries of $N_x(y)$, and their products by every sign character of weight at most two, have degree at most two in x. Thus $N_x(y)$ is independent of x. In fact any nonconstant character in its expansion has weight one or two, and multiplying by a suitable character on disjoint positions moves it to weight three. Orthogonality is valid since 16 is invertible. Now the prescribed sum over x is $I_5\otimes N(y)$. Hence N is sharp and induction proves (2).

In characteristic two the first marginal is $(J\otimes I)\mathcal L_x\mathcal R_x$. Again apply both slice assertions. Removing J on the left, the block with output $P_s U$ and input $Q_t U$ has the form of the quadratic observation in §5 for each y. Consequently

```math
M(x,y)=(J\otimes I)\mathcal L_x N(y)\mathcal R_x, \tag{12}
```

where N has the required polynomial degrees in y: the prescribed sum over x in (12) is $I_4\otimes N(y)$. Thus N is sharp and normalized. Here U initially has dimension $d/4$; it will split into the remaining four-dimensional slots and the final multiplicity space.

It remains to check that the first projections cannot mix the remaining slots. For fixed y the span of point images as x varies is $K^4\otimes\operatorname{im}N(y)$. For $u\in Q_t U$, any $x\ne t$ admits $u$ in the image of $\mathcal R_x$. Hence $\mathcal L_x N(y)u$ belongs to this span (removing J preserves the span). Subtract $x\otimes N(y)u$; this proves that each $\sum_s s_i P_s$ preserves $\operatorname{im}N(y)$, since the $Q_t U$ span U. Their simultaneous projections $P_s$ preserve it too. Transposing proves that $Q_t$ preserves $\ker N(y)$.

By induction put N in the normalized model by simultaneous similarity, conjugating the first projections by the same change. The last paragraph of §6 makes both families of first projections identity on the remaining four-dimensional slots and commuting with all their projection families on the multiplicity space. This proves exactly (3) and (4); it also shows why no a priori tensor-product hypothesis was needed.
