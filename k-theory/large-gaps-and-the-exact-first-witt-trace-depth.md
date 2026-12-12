# Large gaps and the exact first Witt trace depth

> **导读**　给定幂零长度和允许的 Jordan 块长，第一层 Witt 迹最早在根理想的第几次幂里出现？本文补齐大空档的情形。与前两篇合并，任意反射对称的块长表都有了精确答案。最大的空档在中心，和它成对出现在两侧，会给出不同的公式。
>
> 中央大空档只需一个互补子式恒等式。两侧大空档更微妙：把两端消去以后，奇数阶的迹有一项可能多走几步。证明把这项送回外侧两块，逐次交换矩阵，直到两个越过中心的因子相遇。反方向则在分辨的最左一列沿数轴推走所有正次回路。本文是未经同行评议的研究稿。

## 1. The answer for every nonempty symmetric set

Let $12\le H<p$, $p$ prime, and let $C$ be a nonempty subset of $\{1,\ldots,H-1\}$ closed under reflection $i\mapsto H-i$. Over any field $k$ of characteristic $p$, write $\lambda_C$ for the least $l$ for which there is a square matrix $X$ with

```math
X^H=0,\qquad
   S(X)=\big(\operatorname{tr}(X^p)-(\operatorname{tr}X)^p\big)/p\ne0
```

over a commutative local Artin $k$-algebra with residue field $k$ and radical $\mathfrak n$ satisfying $\mathfrak n^{l+1}=0$, the Jordan lengths of $X\bmod\mathfrak n$ belonging to $C$. Division precedes reduction. Multiplicities are free.

Let $g$ be the largest gap between consecutive points of $C\cup\{0,H\}$, and write $B=H-g$. Call a gap central if its open interval contains $H/2$.

**Theorem.** Suppose $3g\ge H$.

* If a largest gap is central, put $q=B/2$. Then

```math
\lambda_C=\lceil p/q\rceil .            \tag{1}
```

  In this case the two lengths $q,H-q$ suffice.
* If a largest gap is not central, write $p=cB+r,\ 0<r<B$. Then

```math
\lambda_C=2c+1+\mathbf1_{r>g}.           \tag{2}
```

  If the chosen gap is $(u,v)$ in the lower half, it is enough to keep $u,v,H-v,H-u$, omitting 0 and $H$ and ignoring duplications.

In both cases the construction can be taken over the prime field with $\lambda_C$ copies of each retained length. When both cases apply, the three equal gaps give the same answer. Together with [*A three-chain obstruction for missing Jordan lengths*](a-three-chain-obstruction-for-missing-jordan-lengths.md), which treats $3g\le H$, this covers all the stated input sets.

For instance take $p=73,\ H=17$, with permitted lengths $1,7,10,16$. Then $g=6,\ B=11,\ 73=6B+7$, so the answer is 14. Moving the internal gaps to the two ends, keeping just 6 and 11, gives the same answer. By contrast at the same prime and length bound, retaining 5 and 12 gives a central gap of seven and the answer 15.

We will use:

* [S: *Square-root thickness for one finite flat transfer*, §5](square-root-thickness-for-one-finite-flat-transfer.md);
* [T: *Two Jordan lengths give linear rank*, §§2–3](two-jordan-lengths-give-linear-rank.md);
* [G: *Which Jordan lengths see the first nonzero Witt trace?*, §§2, 4–5](jordan-gaps-and-the-first-nonzero-witt-trace.md).

## 2. Polynomial matrices and the central gap

Lift the residue chains by choosing starting vectors and taking their successive images up to the last vectors. They form a basis by Nakayama. Equip each block index with its length, denoted by the same letter as the index, allowing repetitions. On the last vector of a chain $j$ the matrix has entries $q_{iju}\in\mathfrak n$ at position $u$ of chain $i$, for $0\le u<i$, starting at zero. Form

```math
Y=I-\left(\sum_{0\le u<i}q_{iju}z^{i-u}\right)_{ij},
 \qquad Z=Y^{-1}.
```

Then

```math
\det(1-zX)=\det Y,\qquad
       \deg Y_{ij}\le i,\qquad \deg Z_{ij}\le H-j.               \tag{3}
```

Indeed, factor off the pure shifts in $1-zX$ and switch the rectangular factors in the remaining determinant, reducing to the last vectors. For the inverse, the coefficient at $z^b$ is the entry of $X^{b+j-1}$ from the first vector of chain $j$ to the last of chain $i$. Decompose a walk at every visit to a last vector: the first visit takes $j-1$ steps and successive visits give the geometric series for $Z$.

For $l<p$, in computing a lower bound we may assume $\mathfrak n^{l+1}=0$ and use

```math
S(X)=-[z^p]\log\det Y .               \tag{4}
```

The logarithm is cut after power $l$. To check (4), first work with integral indeterminates and discard ordinary degrees at least $p$ in the last-vector coefficients. In characteristic zero the trace logarithm gives exactly the first term defining $S$, and the subtracted term has ordinary degree $p$. The surviving logarithmic denominators are prime to $p$, proving (4) by reduction. Likewise all uses of $\log\det=\operatorname{tr}\log$ and of additivity on determinants below are polynomial identities through the indicated order.

For a central gap, take $L$ the indices of length at most $q$ and $R$ those of length at least $H-q$. Jacobi's identity, equivalently block elimination, gives

```math
\det Y=\det Y_{LL}/\det Z_{RR}.
```

All entries on the right have degree at most $q$. Every surviving term in the logarithms has degree at most $lq$. Hence (1) is a lower bound, including when $q=1$.

## 3. Cutting at an off-center gap

Use a gap $(u,v)$, $v-u=g,\ v\le H/2$, and put

```math
m=H-v,\qquad B=m+u,\qquad H=B+g,\qquad
 L=\{i\le u\},\quad M=\{v\le i\le m\},\quad R=\{i\ge H-u\}.
```

These are sets of block indices. In particular $u\le H/6$, $v\ge2u$, $m\ge H/2$. The outside indices form $O=L\cup R$. Put

```math
A=Y_{MM}-Y_{ML}Y_{LL}^{-1}Y_{LM},
 \qquad
 A^{-1}=Z_{MM}-Z_{MR}Z_{RR}^{-1}Z_{RM}.
```

The inverse formula follows by eliminating $R$ in $Z$ and then reading the middle block of the inverse of the resulting principal matrix. Thus

```math
\log\det Y=\log\det Y_{LL}-\log\det Z_{RR}
                                      +\operatorname{tr}\log A . \tag{5}
```

Empty blocks are allowed. For $l\le2c+1$, the first two terms have degrees at most $lu$, at most $cB$ since $m\ge2u$. Here $2c+1\le p-2$ since $B\ge H/2\ge6$.

Write $P=A-I,\ Q=A^{-1}-I,\ W=P+Q=-PQ$. Each of $P,Q$ expands into terms of order at least $s$ and degree at most $m+(s-1)u$, $s\ge1$, by the two geometric series. For $W$ the same bound holds starting at $s=2$: its linear pieces come from $Y_{MM}+Z_{MM}-2I$, which already lies in $\mathfrak n^2$ and has degree at most $m$. Through degrees less than $p$ one can write

```math
\log A=\sum_j c_j(P-Q)W^j .            \tag{6}
```

Indeed in the single variable $P$ the terms on the right change sign under $1+P\mapsto(1+P)^{-1}$ and start with $2P^{2j+1}$. Subtract successive odd terms of the logarithm; any first discrepancy has odd degree by the sign rule. Thus all needed coefficients exist in $k$.

If $l\le2c$, only $j<c$ occurs and each term has degree at most $(j+1)m+(l-j-1)u\le cB$. For $l=2c+1$ the terms with $j<c$ still have degree at most $cB+u\le cB+g$. The remaining term is, up to a scalar, the trace of $U^{2c+1}$, where

```math
T=Y-I \pmod{\mathfrak n^2},\qquad U=T_{MM}.
```

We calculate this last term in the associated graded of the radical. This is the only use of a leading-term replacement: its order is $2c+1=l$. Since $T=I-Z$ in order one, and $T^2=Y+Z-2I$ in order two, we have

```math
\deg T_{ij}\le\min(i,H-j),\qquad
 \deg(T^2)_{ij}\le\max(i,H-j).                                 \tag{7}
```

The next section proves, from (7) alone,

```math
\deg\operatorname{tr}U^{2c+1}\le cB+g .   \tag{8}
```

This will prove the lower bound (2).

## 4. The odd trace bound

All matrices in this section have polynomial entries over a commutative ring. A degree bound is entrywise unless a trace is specified. Put

```math
T=\begin{pmatrix} U&S\\ R'&Z'\end{pmatrix}
          \quad\text{in the order }M,O,\qquad J=R'S .
```

Write $G=(T^2)_{MM}$, so $U^2=G-SR'$. First we have

```math
\operatorname{tr}U^{2c+1}\equiv
          (-1)^c\operatorname{tr}\big((R'US)J^{c-1}\big),
                    \qquad \text{modulo degrees }\le cB+g .   \tag{9}
```

In fact on middle indices put $K=m-v,\ x_i=i-v$. An entry of $U$ costs at most $m-\max(K-x_i,x_j)$ in degree; one of $G$ costs $m-\min(K-x_i,x_j)$. One of $SR'$ costs at most $B-\min(K-x_i,x_j)$, by summing through low or high indices. In a closed product with one $U$ and $c$ further slots, each $G$ therefore saves an additional $u$. The sum of the min and max penalties is at least $K$: the function $d(x,y)=\min(K-x,y)$ satisfies the directed triangle inequality on $[0,K]$, and $d(y,x)+\max(K-x,y)=K$. Thus a term containing $G$ costs at most

```math
m+cB-u-K=cB+g.
```

This proves (9) by expanding without any commutativity assumption on the factors themselves.

For the rest of the proof measure an entry $i,j$ by its **adjusted degree**

```math
\deg_{ij}^*=\deg_{ij}+(j-i)/2 .
```

The adjustments telescope. At each outside index use coordinates $a=i$ on the low side and $a=H-i$ on the high side. For a pair $a,b$ put $s=(a+b)/2,\ e=|a-b|/2$; thus $s+e\le u$. Use subscripts 0 and 1 on outside matrices for the same-side and opposite-side parts. Write $Z'=Z_0+N$ in these two parts, and set $F=(T^2)_{OO}$. The following table gives upper bounds for adjusted degrees:

```math
\begin{array}{c|cc}
     &0&1\\ \hline
 Z'&s&H/2-e\\
 F&H-s&H/2+e\\
 J&m+s&H/2+s\\
 (T^2)_{OM} S,\ R'(T^2)_{MO}&H+e&m+H/2+e\\
 [N,J]&H+e&m+H/2+e .
 \end{array}                                                   \tag{10}
```

Here $[N,J]$ denotes the matrix commutator. To check the table, (7) in adjusted degrees says $H/2\mp|i+j-H|/2$ for $T,T^2$. In a product through a middle index $k$, the quantity $|i+k-H|$ equals $H-k-a$ on the low side and $k-a$ on the high side. For $J$ subtract half the sum of the two absolute values from $H$; for the penultimate row use half their difference, bounded in magnitude by $e$ or $m-H/2+e$. For the last row use

```math
[Z',J]=(T^2)_{OM}S-R'(T^2)_{MO}
```

and the bound $m+s+u\le H$ for a product with $Z_0,J$. Also

```math
N^2=F_0-J_0-Z_0^2
                     \quad\text{costs at most } H-s,             \tag{11}
```

since $m+2u\le H$.

Any product of $j\ge1$ specified factors $J,J_0,J_1$ has adjusted degree at most

```math
jB-u+s-\epsilon(m-H/2),                      \tag{12}
```

where $\epsilon=1$ if at least one crossing is required, zero otherwise. This follows by adding the bounds in (10) and using $a\le u$ at every internal vertex. In particular, inside a trace with that product an extra allowance $e$ on the returning entry is absorbed by $u-s$. If there are no other factors the returning entry is diagonal and $e=0$.

Now $R'US=(T^2)_{OM}S-Z'J$. The first term in a trace against $J^{c-1}$ costs at most $H+(c-1)B=cB+g$ by (10)–(12): a crossing must be balanced by a crossing. The $Z_0$ part of the second term costs at most $u+cB$. It remains to bound $\operatorname{tr}N J^c$.

Expand at the first crossing, discarding the zero trace with no crossing, to get terms

```math
\operatorname{tr}N J_0^i J_1 J^{c-1-i}.
```

Move $N$ past the $J_0$'s. Each error uses $[N,J_0]=[N,J]_1$ and $c-1$ remaining $J$-factors including a crossing, so (10)–(12) bound it by $H+(c-1)B$. Rotate the trace to put $N J_1$ first, and use

```math
N J_1= N F_1-N^2 Z_0-N Z_0 N.
```

The first two terms cost at most $H+e$ by (10)–(11) and the triangle inequality, hence suffice. For the last, rotate and move one $N$ through all intervening $J$-factors to meet the other, giving a term with $N^2 Z_0$ or $Z_0N^2$, already bounded. An error contains $[N,J]$ or $[N,J_0]$, a second $N$, a $Z_0$, and $c-2$ remaining $J$-factors. The product complementary to that commutator costs at most

```math
(c-2)B+H/2+s .
```

Indeed assign to the other factors their costs $m+s$ for $J$-factors, $s$ for $Z_0$, and $H/2-e$ for $N$. Eliminate the $N$ by the triangle inequality $x/2-|x-y|/2\le y/2$ at an adjoining endpoint, then sum the remaining half-endpoint weights. Combining with the commutator bound $m+H/2+e$ and $s+e\le u$ proves the claimed estimate for every error. This proves (8).

## 5. Starting the homological comparison

We recall the precise input of [T, §2]. Write

```math
P_i=k[x]/x^i,\qquad
  \Pi=\underline{\operatorname{End}}_{k[x]/x^H}
         \Big(\bigoplus_{i=1}^{H-1}P_i\Big),\qquad
  e=\sum_{i\in C}e_i,\quad A_C=e\Pi e .
```

One divides by maps through free modules and assigns degree $2d-i+j$ to the monomial $i\leftarrow j,\ 1\mapsto x^d$. The involution $\Omega$ from taking syzygies reflects the vertices and interchanges the up and down counts. Given **any** witness of order at most $p-2$, the least order $l=\lambda_C$ satisfies

```math
HH_{l-1}(A_C;(A_C)_{\Omega^l})_{lH-2p}\ne0.         \tag{13}
```

The right action is twisted. Moreover the least order is realized with $l$ copies of each retained length over the prime field. We apply this only after supplying an initial witness.

If some retained length $h$ satisfies $3\le h\le H/2$, use the example in [S, §§3–6] with that $h$, which has zero $2h$-th power and order at most $2\lfloor p/h\rfloor+1\le p-2$. This also covers the off-center case with only the four indicated lengths: $v\ge H/3$.

For (1) with $q=2$ an asymmetric variant of [S, §5] will do. Here are the details. Use two letters $a,b$, killing words containing $a^2$ or $b^{H-2}$, and put $v'=b-a$. In length $p$ take a trace on cyclic words supported on two orbits, one with $j=\lfloor p/2\rfloor$ copies of $a$, the other with $j-1$. For each, place one $b$ between successive copies of $a$ and distribute the remaining one or three $b$'s in distinct gaps. Neither word is killed. The trace values can be chosen over the prime field so that

```math
\tau(a(v')^{p-1})=0,\qquad
        \tau\big(Z(-a,b)\big)\ne0 ,
```

where $Z$ sums one representative of each mixed necklace of length $p$. Indeed a word with $i$ copies of $a$ contributes $i(-1)^{i-1}$ and $(-1)^i$, respectively, per unit trace. The two coefficients are independent across the chosen orbits. Also $\tau((v')^p)=0$ by the orbit lengths. Finally $Z(a,v')=-Z(-a,b)$ in the cyclic quotient by the integral mixed-power identity, so its trace is nonzero as well.

For clarity, in the commutative label construction [S, §5] mark positions of $v'$, leaving $a$ elsewhere. The weights given by $\tau$ vanish with more than $p-2$ marks or two consecutive unmarked positions. Their sum over all choices within any interval of length at least $H-2$, keeping the outside fixed, is zero by inserting $b=a+v'$. Use $p-2$ labels, generic matrices $Q_1,Q_2$ of weights 1, 2, and impose zero for the coefficients of $(I-Q_1z-Q_2z^2)^{-1}$ above $H-2$, cutting off weights above $p$ and ordinary orders above $p-2$. The labeled trace on a simple cycle is its marked weight divided by the falling factorial of the number of labels, and zero otherwise. The same cancellation of internal labels as in [S] reduces an inverse relation of weight $j>H-2$ to the sum over the $j-1\ge H-2$ internal positions. Thus the logarithmic coefficient of weight $p$ is nonzero. The companion matrix of lengths 2 has zero $H$-th power: after $H$ steps from a starting vector the coefficient at the last position is the inverse coefficient of index $H-1$, and that at the first is $Q_2$ times the coefficient of index $H-2$, zero by the recurrence at $H$. Formula (4) proves the required starting example.

For (1) with $q=1$ we do not use (13). Over $k[x_1,\ldots,x_p]/(x_1^2,\ldots,x_p^2)$ take the diagonal matrix with entries $x_i$. The coefficient at $\prod x_i$ in $S$ is $-(p-1)!$, nonzero. Add $p$ pure shift blocks of length $H-1$ if desired. The lower bound was $p$, proving (1) in this case.

## 6. Upper bound for a central gap

Take only $q,H-q$ with $q\ge2$. As in [T, §3], their corner algebra is the tensor product of the two-vertex algebra with the two opposite arrows of square-zero radical, and $k[z]/z^q$. The only change is that the arrows have degree $g=H-2q$ instead of $q$; their products are still zero since $g\ge q$. The loop $z$ has degree two, and $\Omega$ exchanges vertices and arrows, fixing $z$.

In the Künneth sum computing (13), let $j$ be the homological degree on the truncated polynomial factor. If $j=2b$, the two degrees together are at most

```math
(l-2b)g+2bq+2(q-1)\le lg+2(q-1);
```

if $j=2b+1$, they are at most

```math
(l-2b-2)g+2bq+2(q-1)\le lg+2(q-1).
```

Indeed each normalized bar slot of the first factor is an arrow, and the outside slot is an arrow precisely for even $j$, by twisted closure. The second factor has the degrees in [T, (7)], by the two-periodic resolution. Consequently $lH-2p\le lg+2(q-1)$, or $l\le\lceil p/q\rceil$. The construction on this pair suffices also for the larger set.

## 7. Upper bound for an off-center gap

Keep only $u,v,H-v,H-u$ as in the theorem. The largest gap is still $g$, since $u<g$ and $H-2v\le g$. We give the argument for any such symmetric set with a largest off-center gap. In particular $g\le H/2$.

Use [G, §4] with $M_i=e\Pi e_i,\ N_j=e_j\Pi e$, as left and right modules over $A_C$. We need

```math
\operatorname{Tor}^{A_C}_\nu(N_j,M_i)
                 \text{ has degrees at most }H-2+\nu w,         \tag{14}
```

where $w$ is the width of the gap containing $i$, or zero at a retained vertex. This is exactly [G, (9)–(10)] with the individual gap width. Although stated there in a narrower range, the proof uses only $2w-2\le H-2$: in degree zero multiplication has image of degrees at most $H-2$ and kernel of degrees at most $2w-2$. The successive syzygies stay in the same gap and cost $w$ each.

Cutting the three-step resolution and taking hyper-Tor as in [G, §5], for (13) to hold there must be a term with column $j=3b+d,\ 0\le d\le2$, and row $\nu$, with

```math
\begin{split}
 j+\nu&=l-1,\\
 lH-2p&\le bH+d+H-2+\nu w ,\\
 2p-(l-1)B&\ge2+b(3g-H)+d(g-1)+\nu(g-w).
 \end{split}                                                    \tag{15}
```

The last line implies $l\le\lceil2p/B\rceil$. This suffices unless $B/2<r\le g$ and $l=2c+2$. In that case the left side equals

```math
2r-B\le 2g-B=3g-H\le g .
```

Thus $b=d=0,\ \nu=l-1$ is odd, and **only the zeroth column** can contribute. Any central gap has width at most $H-2g$, so $g-w\ge3g-H$ there; no such term contributes. Retained vertices have zero positive Tor.

We check that the first differential into column zero removes every remaining term in this degree. Put

```math
\mathcal T=\operatorname{Tor}^{A_C}_\nu(\Pi e,e\Pi).
```

Column zero is the direct sum of the diagonal components $e_i\mathcal T e_i$; there is no twist since $l$ is even. The differential from column one gives the differences $a y-y a$ for single arrows $a$ and opposite components $y$ of $\mathcal T$. Indeed the degree-one bimodule differential is $a\otimes1-1\otimes a$, so the induced maps on Tor are precisely the two outer multiplications. We do not assume exactness of an underived tensor after cutting the resolution.

Consider a lower-half gap $(s,s+w)$ and $i,j$ strictly inside it. Let $\Pi_w$ denote the line algebra on its interior, with the old indexing (the corresponding summand of $\Pi/\Pi e\Pi$). We have a surjection, natural in the left index $j$ for arrows inside the gap,

```math
e_j\Pi_w e_i[(\nu+1)w]
                          \longrightarrow e_j\mathcal T e_i .   \tag{16}
```

Here brackets raise path degree. To verify it, let $i'=2s+w-i$. By [G, (10)] the $\nu$-th syzygy of $M_i$ is $M_{i'}[\nu w]$, since $\nu$ is odd. Positive Tor consists of the kernel of the map from $N_j\otimes_{A_C} M_{i'}$, with that shift, into the tensor with the preceding projective. Before the shift this map factors as multiplication to $e_j\Pi e_{i'}$, then precomposition with the surjection

```math
P_s\oplus P_{s+w}\to P_{i'} .
```

That precomposition is injective: all lengths involved are at most $H/2$, so none of these ordinary Hom spaces is changed by taking stable maps. Thus the desired kernel is exactly the multiplication kernel. The presentation proof in [G, §4] gives the surjection onto it from $e_j\Pi_w e_i[w]$, by precomposing with the two fixed endpoint maps. This also shows naturality under postcomposition in the target, proving (16).

Our degree exceeds the shift in (16), since

```math
lH-2p-lw\ \ge\ lB-2p=2(B-r)>0 .
```

Every positive-degree loop at an interior vertex of $\Pi_w$ factors as the downward arrow from the next vertex followed, in matrix order, by a path in the reverse direction. Indeed the loop has equal positive up and down counts, each strictly below both distances to the ends. By (16) a term on the diagonal of $\mathcal T$ is therefore a sum of $a y$ with $a:i\leftarrow i+1$. Modulo the first differential it can be moved to $y a$ at $i+1$. Continue to the last interior vertex, where there is no such positive-degree loop. Reflection gives the same argument in the upper half. Thus nothing survives in column zero, contradicting (13) in the last possible exceptional case. This proves (2).

The conclusions concern exactly the first nonzero depth with the prescribed special lengths. In particular the estimates on traces of blocks do not require a bound on the total matrix size. They do not address nonsymmetric sets of lengths or the minimum multiplicity of any one allowed length.
