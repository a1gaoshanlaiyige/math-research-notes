# The exact reach of rank certificates for the four-bit margin problem

*Research manuscript. No priority claim is intended.*

> **导读。** 对每个格点指定一个矩阵。如果每个矩阵元只看得到题设的边际和，那么加权矩阵和是已知的，用秩就能给出所需支撑数的下界。允许任意域、任意大小的长方形矩阵、各块之间任意耦合，能否把一块的秩下界从 5 改到 6？答案是否定的：在任意块数 $r$ 上，特征非二时这类方法的最优值是 $5^r$，特征二时甚至只有 $(32/7)^r$。证明还给出 Clebsch 图补图在每个域上的分数 Haemers 数。它不排除使用整数性或其他条件得到更强的真实下界。

## 1. A sharp rank bound

Write $X=\{0,1\}^4$. For a positive integer $r$, the signed margin problem on $X^r$ asks for integer weights $w(x)$ whose sum is one on each fiber obtained by prescribing two bits in every block. Put $A_r=\min\sum_x |w(x)|$. See [Exponential gaps between cyclotomic length and stable length](stable-gap.md), §5, for the length interpretation. One solution is $b^{\otimes r}$, with b equal to $-1$ on the zero vector, $+1$ on the four vectors of weight one and the vector of weight four, and zero elsewhere.

Over any field K use the space $\mathcal P_r$ of K-valued functions on $X^r$ spanned by these fiber indicators. Equivalently it is the space of squarefree polynomials of degree at most two **in each block separately**: expand the indicators using $x_i,1-x_i$, and conversely sum over unprescribed positions. A constant function is included. Write

```math
\Lambda_r(f)=\sum_{x\in X^r} b^{\otimes r}(x) f(x).
```

This is unchanged if b's tensor power is replaced by any feasible w, since every generating indicator is assigned the value one. Apply $\Lambda_r$ entrywise to a matrix M with entries from $\mathcal P_r$.

**Theorem.** For arbitrary rectangular matrices as above, put

```math
c_K=\begin{cases}5&\operatorname{char}K\ne 2,\\
                   32/7&\operatorname{char}K=2.\end{cases}
```

Then

```math
\operatorname{rank}\Lambda_r(M)
     \ \le\ (c_K/16)^r\sum_{x\in X^r}\operatorname{rank}M(x)
     \ \le\ c_K^r\max_x\operatorname{rank}M(x). \tag{1}
```

Both constants are sharp over every field.

Indeed, in characteristic different from two take

```math
v(x)=(1,(-1)^{x_1},\ldots,(-1)^{x_4})^{\mathsf T},
 \qquad M(x_1,\ldots,x_r)=\bigotimes_{i=1}^r v(x_i)v(x_i)^{\mathsf T}
```

with $x_i$ in the second formula denoting a whole block. Then every matrix has rank one and the prescribed sum is $4^r I_{5^r}$.

In characteristic two take the **one-block** test $M(x)=x(x+e_1)^{\mathsf T}$ using x as a column of four bits. It has rank one at fourteen points and zero at the other two. Its prescribed sum has zero diagonal and ones off the diagonal: linear terms have prescribed sum zero. This four-by-four matrix is invertible since its square is the identity. Thus the first inequality is sharp. To make the ranks constant, take the direct sum of the sixteen tests $M(x+t)$ as t runs through X. Each translation permutes the fiber indicators and therefore preserves the prescribed sum. This gives rank 14 at every point and prescribed rank 64. Tensor powers give simultaneous equality for all r.

It suffices to prove (1) for $r=1$: integrating out one block leaves entries of the prescribed type in the rest, so the average-rank inequalities iterate. No tensor structure on M is required.

For comparison, a certificate by rank subadditivity alone gives

```math
|\operatorname{supp} w|\ \ge\
 \operatorname{rank}\Lambda_r(M)/\max_x\operatorname{rank}M(x)
```

when the denominator is positive. Thus these certificates stop exactly at $5^r$ even if the choice of field is free. The same applies to a certificate lower-bounding the positive support by spanning with positive-semidefinite test matrices whose prescribed sum is positive definite. In that setting the signed total $4^r$ further gives $A_r\ge 2\cdot5^r-4^r$. The actual integer problem can be stronger: [the two-block computation](two-block-minimum.md) gives $A_2=36>34$ even with the lower bound obtained from parity constraints alone. We make no assertion about the exact growth rate of $A_r$.

## 2. A dimension inequality on the folded five-cube

Use the graph on $\mathbf F_2^4$ joining vectors differing by a member of a five-element set of generators with sum zero and every four independent. This is the Clebsch graph (the folded five-cube). For each vertex t suppose a subspace $U_t$ of dimension d is given over **any** field, in a common space of dimension m, with

```math
U_t\cap\sum_{u\sim t} U_u=0. \tag{2}
```

Then

```math
16d\le5m. \tag{3}
```

Here is a submodularity proof. For a set of vertices S let $R(S)$ be the dimension of the sum of their spaces, averaged over translates and permutations of the five generators. It is monotone and submodular; for a star on the center and any subset of its neighbors the rank is d plus the rank of the leaves, by (2).

Take the generators to be $1,2,4,8,15$ in binary notation, writing $15=f$. Concatenation in subscripts means a set of vertices. Use the abbreviations

```math
\begin{array}{c|cccccccc}
 S&12&124&1248&034&1348&1234&12348&01356\\
 R(S)&a&b&c&u&v&h&k&j
\end{array}
```

and let $e=R(1248f)$. We use eight inequalities:

```math
\begin{array}{rll}
1.&d+b\le j,& 2.\quad h\le k,\\
3.&d+u\le 2a,&4.\quad u+j\le 2h,\\
5.&c\le e,&6.\quad 2d+v\le 2u,\\
7.&a+v\le 2b,&8.\quad d+a\le h .
\end{array} \tag{4}
```

A ninth inequality is

```math
b+k\le c+v. \tag{5}
```

To check the types here, leaves about any center are interchangeable. A vertex neither the center nor a neighbor is obtained from the center by adding two generators, uniquely. It is adjacent to exactly the two leaves with those labels. Thus a star with a further isolated vertex has a unique orbit for a fixed number of leaves not exceeding three. In particular $u,v$ are an edge with one or two isolated vertices, with the latter configuration taken as displayed; $h,j$ are stars with two or three leaves and one additional isolated vertex. In a single edge with an isolated vertex all choices are equivalent.

Inequalities 1, 2, 5 and 8 are monotonicity and the star rule. For 3 take two nonadjacent pairs obtained from an edge and an isolated vertex by deleting either endpoint. For 4 delete either of two leaves from the three-leaf star with its isolated vertex, keeping the third leaf. For 6 take the two triples in $1348$ containing the edge $13$. For 7 take the triples $148,348$, both images of $124$ by translates and generator permutations: the common center for $348$ is $12$ in decimal notation. Finally apply submodularity to $1248,1348$ for (5).

Multiply (4) in order by $1,5,3,1,5,2,3,3$, and (5) by 5. Adding gives $11d\le5e$. The full star has rank $d+e\le m$, proving (3).

This also computes the fractional Haemers bound of the **complement** of the Clebsch graph over every field: it equals $16/5$. In the [Bukh–Cox formulation, Proposition 5](https://arxiv.org/pdf/1802.00476#page=3), the bound is the infimum of $m/d$ for two maps per vertex $B_t:K^d\to K^m,\ A_t:K^m\to K^d$, with $A_t B_t=I$ and $A_t B_u=0$ for adjacent vertices of the original graph. Taking $U_t=\operatorname{im} B_t$ gives (2). Conversely m equal to 16 and d equal to 5 are achieved by embedding at each vertex onto its five neighbor coordinates and projecting back. Adjacent vertices have disjoint neighborhoods since the graph is triangle-free.

## 3. Applying the graph away from characteristic two

Work with a single block. Write $d=\operatorname{rank}\Lambda_1(M)$. Compressing all matrices by the same left and right maps, we may assume $\Lambda_1(M)=I_d$; no rank on the right of (1) increases. Factor $M(x)=A_x B_x$ through a space $E_x$ of dimension $\operatorname{rank} M(x)$. Write

```math
E=\bigoplus_x E_x,\quad m=\dim E,
```

and concatenate the $A_x$ horizontally into A and the $B_x$ vertically into B. A scalar function on X also denotes the diagonal operator on E with those values.

Suppose that $2\ne0$ in K. For a vector t in the binary four-space let $D_t$ be the diagonal sign $(-1)^{t\cdot x}$. Since M depends entrywise on monomials involving at most two bits,

```math
AB=4I_d,\qquad A D_t B=0 \quad(|t|=3\text{ or }4).
```

The first equality follows on each fiber indicator by counting its four points. The five vectors of weights three and four are a generating set of the stated graph type. Consequently $U_t=D_t\operatorname{im} B$ has dimension d and satisfies (2): apply $A D_t$, which kills all the neighboring spaces and is injective on $U_t$. This proves (1) in this case.

## 4. A different argument in characteristic two

Keep the same factorization. Now

```math
AB=0,\qquad A x_i B=0,\qquad
 A Q B=I_d,\qquad Q=\sum_{i<j}x_i x_j .
```

The first two identities follow because every polynomial monomial in the summation misses a bit. The last follows since b reduces modulo two to $1+Q$. The polar form of Q has zero diagonal and ones elsewhere, an invertible matrix over the binary field. By a binary change of the four variables, Q becomes $x_1x_2+x_3x_4$ up to an affine function: choose a symplectic basis for its polar form, and the remaining function has zero polarization after subtracting its constant. Use these new bit coordinates below.

Form the four-by-four block matrix

```math
G_{ij}= A x_i x_j B,\qquad R=\operatorname{rank}G .
```

It has zero diagonal and $G_{ij}=G_{ji}$ as matrices, without transposing their entries. First,

```math
m\ge 2d+R. \tag{6}
```

In fact $\operatorname{im} B$ has dimension d and lies, along with all $x_i\operatorname{im} B$, in $\ker A$ of dimension $m-d$. On that kernel the map with components $A x_i$ kills $\operatorname{im} B$; its image contains the image of G, proving (6).

The sharper bound in characteristic two now comes from the following elementary block rank observation. We can extend scalars to an algebraic closure, so the field is infinite; ranks are unchanged. Write $V=K^d$, and for $a,b\in K^4$ put

```math
G(a,b)=\sum_{i,j=1}^4 a_i b_j G_{ij},\qquad
 S_a=\sum_{b\in K^4}\operatorname{im}G(a,b)\subseteq V .
```

The form G is symmetric in a and b, with $G(a,a)=0$. Put $p=\max_a\dim S_a$; similarly use q for the maximum obtained with the transpose matrices $G_{ij}^{\mathsf T}$.

First,

```math
p+q\le R. \tag{7}
```

Indeed factor the whole block matrix through $K^R$, writing $G_{ij}=P_i Q_j$, where the vertical concatenation of the $P_i$ is injective and the horizontal concatenation of the $Q_j$ surjective. Put $P(a)=\sum_i a_iP_i$ and $Q(a)=\sum_i a_iQ_i$. Then $S_a=\operatorname{im}P(a)$ and the transpose version is $\operatorname{im}Q(a)^{\mathsf T}$, by symmetry. The two ranks are simultaneously maximal for general a, since each maximum is attained on a nonempty Zariski open. The equality $P(a)Q(a)=0$ gives (7).

For a general pair a,b we have

```math
S_a+S_b=V,\qquad \operatorname{rank}G(a,b)\ge d/2.
```

Both conditions are open, and each holds somewhere: the first at $e_1,e_3$ since $G_{12}+G_{34}=I_d$; the second at one of the pairs $e_1,e_2$ and $e_3,e_4$ by the same identity. But $\operatorname{im}G(a,b)\subseteq S_a\cap S_b$. Consequently

```math
2p-d\ge d/2 .
```

The same proof for the transpose matrices gives $2q-d\ge d/2$. Thus $R\ge3d/2$ by (7), and (6) gives $m\ge7d/2$, exactly the remaining case of (1). No Walsh diagonalization in characteristic two has been used.
