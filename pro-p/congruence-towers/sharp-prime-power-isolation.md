# The sharp exponent for isolated fixed points in prime-power degree

*Research manuscript.*

> **导读。** 一群元素同时置换许多块，每块有同样多的点。问：若每一块都有至少 $\delta$ 的机会成为唯一出现不动点的块，最多能有多少块？块长为素数幂 $k$ 时，答案的量级恰为 $(1+\log(1/\delta))^{k-1}$。不要求各块由对称性互换，也不限制置换群。关键是只记录非可解层的一个主因子：只在少数块出现的类型产生独立运动，重复使用的类型则缩短模 $p$ 置换模的过滤。最后应用到群的幂商统计，去掉相对素数幂次数下的全部伽罗瓦闭包限制。

## 1. Statement

Let a finite group J act transitively on each of r sets $\Omega_i$ of the same size $k$. The actions need not be faithful. Suppose that for uniform $g\in J$,

```math
\Pr\left(\operatorname{Fix}_{\Omega_i}(g)\ne\varnothing,\quad
   \operatorname{Fix}_{\Omega_j}(g)=\varnothing\text{ for all }j\ne i\right)
 \ge\delta>0\qquad(1\le i\le r).
 \tag{1}
```

Write $L=1+\log(1/\delta)$, and write $P_i$ for the permutation image on $\Omega_i$.

**Theorem.** For $k=p^a$, p prime and $a\ge1$,

```math
r\ll_k L^{k-1}.
 \tag{2}
```

The exponent is best possible even for abelian J. More precisely the following exceptional counts hold:

```math
\begin{aligned}
 \#\{i:P_i\text{ is nonsolvable}\}&\ll_k L^{5k/8-1},\\
 \#\{i:P_i\text{ is solvable and }\mathbf F_p[\Omega_i]
      \text{ is not uniserial on a Sylow }p\text{-subgroup of }P_i\}
     &\ll_k L^{k-2}.
 \end{aligned}
 \tag{3}
```

Uniserial means that the submodules are linearly ordered by inclusion. The estimates in (3) are savings, not assertions of optimal exceptional exponents.

For sharpness take $k-1$ rows of m coordinates each in $\mathbf Z/k$. Their direct product acts on one copy of $\mathbf Z/k$ per choice of a coordinate in each row, by translation by the sum of the chosen coordinates. For any choice give its coordinates value zero and all others value one. The sum is zero just for that choice, so (1) holds with $\delta=k^{-(k-1)m}$ and $r=m^{k-1}$.

The prime-power hypothesis is essential to the upper bound; see [Matching vectors and auxiliary degree](matching-vectors-and-auxiliary-degree.md), hereafter [M], §6. That manuscript uses private chief factors and estimates in smaller degrees. Simply recording all chief factors, however, can give a large loss in the exponent. We record only **one at each nonsolvable layer** of a maximal block chain. The same layer will pay for the exponent spent counting these records.

The proof of (2)–(3) is given below independently of the number-field application. Its only group-theoretic input beyond elementary finite group theory is Hall's theorem for solvable groups.

## 2. Polynomial separation and Hall subgroups

For a finite p-group S on a finite set X let $\ell_S(X)$ be the shortest length of an S-stable filtration of $\mathbf F_p[X]$ on whose successive quotients S acts trivially. Equivalently it is the smallest u such that every product of u operators $s-1$, $s\in S$, vanishes: in the reverse direction use the powers of the augmentation ideal. It is at most $|X|$, by successively taking a nonzero fixed vector on each nonzero quotient (count orbits on nonzero vectors). Equality is equivalent to uniseriality. Indeed a shortest augmentation filtration of length $|X|$ has one-dimensional layers, and any submodule meeting a layer nontrivially modulo the next contains that layer by nilpotence of the augmentation ideal. Conversely a trivial-action quotient of dimension at least two would allow incomparable submodules.

We recall the needed entropy bound from [Auxiliary fields and rate gaps](auxiliary-fields-and-rate-gaps.md), hereafter [A], §5. If subsets $Y_i$ of $\mathbf F_p^n$ have density at least $\eta>0$, and polynomials of degree at most d equal one on their own subset and zero on the others, then

```math
\#\{i\}\ll_{p,d}(1+\log(1/\eta))^d .
 \tag{4}
```

For completeness put $0<z<1$, $\gamma=\log_p(1+\cdots+z^{p-1})$. Let $h_j(Y)$ be the dimension of the restrictions of polynomials of degree at most j, and $H(Y)=(1-z)\sum_{j\ge0}z^jh_j(Y)$. Then $H(Y)\ge |Y|^\gamma$. Indeed, ordering the last-coordinate fibers $Y(c_i)$ by decreasing size starting with $i=0$, multiply independent restrictions on each by $\prod_{s<i}(X_n-c_s)$. Triangularity gives $H(Y)\ge\sum_i z^iH(Y(c_i))$. For the induction from $n=0$ it suffices that $\sum z^iw_i^\gamma\ge1$ for any decreasing probability vector of length p. By concavity reduce to the vectors uniform on initial segments. Then $1+\cdots+z^{u-1}\ge u^\gamma$ for $1\le u\le p$, by interpolation: the logarithm of $(1-z^u)/(1-z)$ is concave in $\log u$, its derivative being $v/(e^v-1)$ with $v=-u\log z$.

On the whole space $H=(1+\cdots+z^{p-1})^n$ by the reduced monomial basis. Multiplying restrictions on the $Y_i$ by their separating polynomials gives $H\ge z^d\sum_i H(Y_i)$. Thus $\#\{i\}\,z^d\eta^\gamma\le1$. Taking $z=(2+\log(1/\eta))^{-1}$ proves (4).

**Hall lemma.** Suppose $N\triangleleft J$ has index at most D and its joint image on the given sets is solvable. Let S be a Sylow p-subgroup of N. If every $\ell_S(\Omega_i)\le u$, then

```math
r\ll_{k,D} L^{u-1}
 \tag{5}
```

for $1\le u\le k$.

Pass to the joint image so that N itself is solvable, without changing its Sylow images. Choose for each i a coset of N where its success event (1) has conditional probability at least $\delta$, and retain a common coset $gN$ for at least $r/D$ indices. For each retained i there is a point $x_i$ accounting for conditional probability at least $\delta/k$ of that event with $x_i$ fixed.

All N-orbits on $\Omega_i$ have the same size dividing k by normality. Thus $N_{x_i}$ has p-power index. By [P. Hall's theorem, e.g. Craven, Proposition 2.9](https://web.mat.bham.ac.uk/D.A.Craven/docs/lectures/finitegroups2010.pdf#page=31), a Hall $p'$-subgroup of $N_{x_i}$ is a Hall $p'$-subgroup of N and is conjugate in N to a fixed such H. **Conjugation by N preserves the uniform law on $gN$ and the exclusive success event.** We may therefore move each chosen point separately in its N-orbit so that the same H fixes every $x_i$, without losing any of those lower bounds.

A uniform element of $gN$ is $gsh$ with s and h independent uniform in S and H, by the order formula. On the selected points its fixed-point tests are exactly

```math
s x_i=g^{-1}x_i .
```

For each i the event that just its equation holds has probability at least $\delta/k$ in S. No claim of independence of these equations is needed.

Parametrize S bijectively by $\mathbf F_p^n$ as an ordered product $s_1^{t_1}\cdots s_n^{t_n}$, using a subgroup chain of successive index p. All matrix entries in the given permutation modules are polynomials in the $t_j$ of total degree at most $u-1$: expand each factor as $\sum_{e<p}\binom{t_j}{e}(s_j-1)^e$, and all terms involving u or more differences vanish. The matrix entry from $x_i$ to $g^{-1}x_i$ separates the corresponding exclusive equation event. Now (4) gives (5).

Deleting actions can only increase probabilities in (1). Applied to the subfamily with solvable images, the Hall lemma with $N=J$ gives (2) for this subfamily, and with $u=k-1$ gives the second bound in (3) on the indicated smaller subfamily. Indeed a subgroup of a product of solvable groups is solvable, and Sylow subgroups map onto Sylow subgroups under surjections.

## 3. Which chief factors to record

For each action write $P=P_i$. Choose a maximal chain of P-invariant partitions

```math
\mathcal B_0\prec\mathcal B_1\prec\cdots\prec\mathcal B_s
```

from points to the whole set, and let $K_j$ be the kernel of the action on $\mathcal B_j$. Each block $\Delta\in\mathcal B_j$ has $b_j$ children in $\mathcal B_{j-1}$, with $\prod_{j=1}^s b_j=k$. The setwise stabilizer $P_\Delta$ acts primitively on these children: a proper nontrivial invariant partition there would transport to an intermediate partition of the full set. The group $K_j/K_{j-1}$ embeds in the product of the child permutation groups over all such $\Delta$.

Mark j precisely when $K_j/K_{j-1}$ is nonsolvable. At a marked level each local child group is nonsolvable, since they are conjugate and their product contains this factor. In particular $b_j\ge B$, where B is the smallest power of p at least five. Choose a single nontrivial minimal normal subgroup

```math
E_j\triangleleft P/K_{j-1},
                \qquad E_j\le K_j/K_{j-1}.
```

Its projection on every child set is nontrivial by conjugacy and is normal in the primitive child group, hence transitive. No assumption that $E_j$ itself is nonsolvable is made.

The **type** of a chief factor of a permutation image is its group together with the action of the original J by conjugation, up to J-equivariant group isomorphism. Let $\mathcal T_i$ be the set of types of the selected $E_j$, suppressing repeats. Write $\mathcal S_i$ for the full set of chief types of $P_i$. Thus

```math
\mathcal T_i\subseteq\mathcal S_i,\qquad
        |\mathcal S_i|\le b_*=\lfloor\log_2(k!)\rfloor .
```

The full list with multiplicities is independent of a chief series: distinct minimal normal subgroups commute, and their product gives their two J-factors in either order, reducing to smaller quotients. The joint image on any set of indices has only types in the union of their full lists. Indeed projecting away the last coordinate has kernel identified with a J-invariant normal subgroup in the last image; refine a series through that subgroup. All groups under consideration are images of J, so J-invariance means normality there. These are the groups-with-operators observations of [M, §3].

Restrict temporarily to any subfamily. Let $D_i\triangleleft P_i$ be the subgroup induced by elements acting trivially on all other members of this subfamily. Call a type at i private if absent even from the **full** lists of the other members. If $E_j$ has private type then

```math
D_i K_{j-1}/K_{j-1}\ \supseteq\ E_j .
 \tag{6}
```

Otherwise the intersection is trivial by minimality, so $E_j$ survives as a chief factor in $P_i/(D_i K_{j-1})$. But $P_i/D_i$ is a quotient of the joint image off i, a contradiction.

It follows that $D_i\cap K_j$ is transitive on every child set at level j in (6): a representative lifting an element of $E_j$ can be chosen in $D_i$, and it necessarily belongs to $K_j$. Along the chain of blocks containing a given point, the successive indices of their stabilizers in $D_i$ therefore include a factor $b_j$ for each such j. In particular,

```math
\text{if v distinct recorded types at i are private, every }
      D_i\text{-orbit there has size at least }B^v.
 \tag{7}
```

The private types may act at different levels, and their contributions multiply; it is not necessary to split their extensions.

## 4. Counting the records without counting the full lists

We argue by induction on prime-power degree for (2), including degree one where $r\le1$. Assume (2) in all smaller powers of p. We show that for $t\ge1$ the number of distinct records $\mathcal T_i$ of size t is

```math
\ll_k L^{\sum_{v=1}^t k/B^v}.
 \tag{8}
```

First take n indices for which v recorded types at each index are private within this subfamily. The joint image contains the product $\prod_iD_i$ acting independently, by definition of $D_i$. On the set of $D_i$-orbits the induced action is transitive of degree $d_i\mid k$, with $d_i\le k/B^v$ by (7). Call i active when this induced permutation has a fixed orbit.

Condition on a coset of the product. The active set is fixed, and the fixed-point events on the original actions are conditionally independent. At an active index their conditional probability is at least $1/k$, since on a preserved orbit the expected number of fixed points is one by transitivity. Put $b=\lceil1+k\log(2/\delta)\rceil$. If more than b indices are active, a prescribed exclusive success has conditional probability at most $(1-1/k)^b\le\delta/2$. Hence for each i,

```math
A_i=\{i\text{ active and at most b indices active}\}
          \quad\text{satisfies}\quad \Pr(A_i)\ge\delta/2 .
```

Thin independently with retention probability $1/b$. Given that i is retained, the expected fraction of $A_i$ on which it alone is active among retained indices is at least $(1-1/b)^{b-1}\ge1/e$. This fraction is in $[0,1]$; with probability bounded below by an absolute constant it is at least $1/(2e)$. The normalization by $\Pr(A_i)$ here avoids losing a factor of $\delta$. Thus some thinning gives $\gg n/b$ retained indices each with exclusive success at least $\delta/(4e)$ on the **orbit actions**. Delete other indices and pass to a common degree $d\le k/B^v$ for a fraction bounded below in terms of k. By the induction hypothesis

```math
n\ll_k L\cdot L^{d-1}\le L^{k/B^v}
                   \quad\text{up to a constant depending only on k}.
 \tag{9}
```

Now group some records of size t by requiring a common subset of $t-v$ specified types. Take a maximal packing of pairwise disjoint remaining v-element sets, using one index per member. Draw an arrow from index i to a different packed index j if the full $\mathcal S_i$ contains any of j's remaining types. Outdegree is at most $b_*$ by disjointness. In every induced subgraph some vertex has undirected degree at most $2b_*$, so one can keep at least a fraction $1/(2b_*+1)$ with no arrows between them. For these indices all v remaining types are private and (9) bounds the packing size by $O_k(L^{k/B^v})$.

Every remaining set meets the union of the packing by maximality. Branch on one of those $O_k(L^{k/B^v})$ types to enlarge the specified subset by one. Starting with $v=t$ and ending at $v=0$, where there is only one possible record, gives (8).

## 5. The filtration saved by a shared record

Fix a class of indices with the same record $\mathcal T$, of size t. Let $N\triangleleft J$ be the intersection of kernels of the conjugation actions on the types in $\mathcal T$. Its index is bounded solely in terms of k, since the automorphism groups of at most $b_*$ groups of order at most $k!$ suffice. By the use of J-types, N acts trivially on every chosen $E_j$ in the class. Write $N_i$ for its image in $P_i$.

At a marked level the image of the **setwise stabilizer** $(N_i)_\Delta$ on the children of $\Delta$ centralizes the transitive projection of $E_j$. The centralizer of a transitive permutation group acts freely, since an element in it fixing a point fixes every point. This stabilizer image is also normal in the primitive child group. Consequently it is either trivial or regular. In the latter case it is an elementary abelian group of order $b_j=p^{a_j}$: the center of a nontrivial p-group is nontrivial and characteristic, so must itself act transitively, and the same argument then applies to the subgroup killed by p. Thus the whole normal image $N_i$ is solvable. Indeed, intersect it with the series of $K_j$; unmarked factors are solvable and at marked levels the resulting factors embed in products of the regular or trivial groups just described. The joint image of N on the class is therefore solvable as well.

Let S be a Sylow p-subgroup of N. In the regular case the filtration length on the children under the S-stabilizer of a block is at most

```math
u_j=1+a_j(p-1).
```

This follows from the augmentation filtration of the regular module, the truncated polynomial ring in $a_j$ variables with each p-th power zero. Restriction to a subgroup preserves the filtration. Take $u_j=1$ in the trivial case and $u_j=b_j$ on unmarked levels.

In the regular case the primitive child group normalizes the regular elementary abelian group and hence lies in $\operatorname{AGL}_{a_j}(p)$: after composing with a translation, an element of the normalizer acts by a group automorphism. Nonsolvability rules out $a_j=1$, and also $a_j=2$ if $p=3$, since the projective group of $\operatorname{GL}_2(3)$ embeds in $S_4$. If $p=2$ one already has $a_j\ge3$. At each marked level, including the trivial case,

```math
\frac{u_j}{b_j}\le
      \begin{cases}
       1/2,&p=2,3,\\
       (2p-1)/p^2\le9/25,&p\ge5.
      \end{cases}
 \tag{10}
```

Indeed $(1+a(p-1))/p^a$ decreases with a.

Here the filtration lengths can be multiplied:

```math
\ell_S(\Omega_i)\le\prod_j u_j
                  = k\prod_{j\text{ marked}}\frac{u_j}{b_j}.
 \tag{11}
```

To see this for one step, transport a stabilizer filtration on the children of one block in each S-orbit to all blocks of that orbit. Pad with repetitions to equalize lengths. Taking direct sums gives layers on which the block stabilizers act trivially on their individual fibers. Each such layer is therefore a direct sum of copies of permutation modules on orbits of blocks, by transporting a basis. Each of those modules has filtration length at most that on the full block set. Refining every layer and iterating proves (11). This works for intransitive S, including singleton orbits.

There are at least t marked levels. If $t\ge2$, (11) is at most $k/4$; the exponent in (8) is at most $k/(B-1)\le k/4$. The Hall lemma on each class, summed using (8), gives at most $O_k(L^{k/2-1})$ indices for this t. If $t=1$, the class-count exponent is $k/B$. For $p=2,3$ use $B\ge8$, giving total exponent at most $k/2-1+k/8$; for $p\ge5$ use $9/25+1/5<5/8$ in the coefficient of k. A nonsolvable image has at least one mark, and there are boundedly many t. This gives the first bound of (3), and together with §2 completes the induction for (2).

## 6. Recognizing the surviving Sylow actions

There is a direct test for the uniserial condition. For one transitive action of degree $p^a$, a Sylow p-subgroup S of its image is transitive: choose it to contain a Sylow p-subgroup of a point stabilizer and compare orders, then use conjugacy. Label the set by $\mathbf F_p^a$ so that S acts by

```math
x_j\longmapsto x_j+f_{j,s}(x_1,\ldots,x_{j-1}),
                      \qquad 1\le j\le a .
 \tag{12}
```

Indeed all triangular maps of this form give a Sylow subgroup of the symmetric group, their order being $p^{1+p+\cdots+p^{a-1}}$. Put

```math
\chi_j(s)=\sum_{x_{<j}} f_{j,s}(x_{<j}).
```

The sum is over all prefixes of length $j-1$, including the empty prefix for $j=1$. These are homomorphisms to the additive prime field, by the composition rule.

**Proposition.** The permutation module is uniserial on S if and only if no $\chi_j$ is identically zero. A permutation $s\in S$ is a full $p^a$-cycle if and only if all $\chi_j(s)$ are nonzero.

For the first assertion use the function basis $x^d=\prod x_j^{d_j}$ with $0\le d_j<p$, ordered by $d=\sum_jd_jp^{j-1}$. Precomposition with s minus the identity strictly lowers this order. If $j$ is the first nonzero digit of d, the coefficient at $d-1$ in this difference is

```math
d_j(-1)^{j-1}\chi_j(s).
```

In fact one must lower digit j by exactly one, leave all higher digits unchanged, and take the top monomial in the reduced representative of $f_{j,s}$. The coefficient of that monomial is $(-1)^{j-1}$ times the sum of the values, by summing powers over the field. A product of $k-1$ such differences can be nonzero precisely when every adjacent step is possible, because each step must lower the order by exactly one. The definition of filtration length now proves the claim. For the second assertion induct on the prefix length: once the first $j-1$ coordinates form a single cycle, returning to the initial prefix translates the next coordinate by $\chi_j(s)$.

Consequently, for $a\le p$ uniseriality is equivalent to containing a full cycle: the group cannot be covered by at most p proper kernels of these nonzero homomorphisms, by counting and their common identity. For $a\ge p+1$ the converse from uniseriality to a cycle can fail. On the full triangular group the map $(\chi_1,\ldots,\chi_a)$ is surjective by assigning a single nonzero value of one function at a time. Take the inverse image of the plane whose coordinates on $(x,y)$ are $y$ and $x+ty$ for all $t\in\mathbf F_p$, repeating y as needed. Every coordinate homomorphism is nonzero but each element has a zero coordinate. This subgroup is indeed transitive: the uniserial module cannot be a sum of two nonzero orbit modules.

## 7. Consequence for power quotients

We use [A, Theorem 1] and [M, §§1–2, 6] for this application only. Briefly, take the paired torsion-free finitely generated class-two groups there, with equal limiting log-order laws on ordinary fixed marks in the quotient of second homology by commuting-pair classes. Their parameters are

```math
q_i=2^{s_i}\ge4,\qquad R=\prod_{i=1}^t(q_i-1),\qquad
         Q=\prod_{i=1}^t q_i>2^{t+1}.
```

A polynomial test of degree $Rk$ measures a difference of logarithmic rates of exceptional power-quotient counts, as defined in [M, §1]. For nonzero gap the root field has relative degree k over a fixed Galois base of degree R.

**Corollary.** For every fixed prime power $k\ge2$, with no restriction on the relative normal closure, every such gap is at most

```math
C_k\exp(-c_k R^{1/(k-1)}).
 \tag{13}
```

The exponent is sharp: along the common sequence of [M, §6] the maximum gap is $\exp(-\Theta_k(R^{1/(k-1)}))$. If the Galois group of the relative normal closure is nonsolvable one may replace the exponent $1/(k-1)$ in the upper bound by $1/(5k/8-1)$. For a solvable relative image with nonuniserial Sylow module one may use $1/(k-2)$ when $k>2$.

Indeed by [M, §2], any nonzero gap is bounded by the common exclusive fixed-point probability for R degree-k actions of the Galois group of the splitting field over that base. Their permutation images are conjugate copies of the relative image. Thus (2) and (3) give the assertions on upper bounds. For the lower bound [M, §6] gives cyclic relative tests with gap at least $Q^{-1}k^{-(k-1)R^{1/(k-1)}}$ on a sequence with $Q\ll R$. The result concerns those paired groups and that statistic; it does not assert a universal rate bound over arbitrary class-two groups.
