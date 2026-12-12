# The exact radical depth of a nilpotent Witt trace

> **导读**　设一个矩阵的 $H$ 次幂为零。它的普通迹落在根理想里，特征 $p$ 的第一位 Witt 迹又会落到第几次幂？如果不限制矩阵的大小，答案有一个三步周期，主项恰为 $3p/H$。
>
> 这把一张有限平坦推前所需的第一层厚度上界从 $4\sqrt p+O(1)$ 降到 $2\sqrt{3p}+O(1)$。这里要区分两个问题：矩阵问题的深度是精确值；原来的推前问题还要同时控制两端的根理想，本文对它只给出新上界。证明把所有 Jordan 链长放到同一个变形问题里，再用换基不变性找出真正的循环边界。本文为未经同行评议的研究稿。

## 1. The depth and its application

Let $k$ be a field of characteristic $p$, and $6\le H<p$. Let $A$ be a commutative local Artinian $k$-algebra, with residue field $k$ and radical $\mathfrak n$ satisfying $\mathfrak n^p=0$. For a square matrix $X$ over $A$, write

```math
S(X)=\frac{\operatorname{tr}(X^p)-(\operatorname{tr}X)^p}{p}.
```

This is the integral polynomial evaluated after division and then reduction. It is the first positive Witt coordinate of the sum of the Teichmüller lifts of the characteristic roots.

**Theorem A.** Write $p=aH+b$ with $0<b<H$, and put

```math
L=3a+1+\mathbf1_{2b>H}.                     \tag{1}
```

For every matrix size,

```math
X^H=0\quad\Longrightarrow\quad
                              S(X)\in\mathfrak n^L.
```

There is an example of size $LH(H-1)/2$ with $\mathfrak n^{L+1}=0$ and $S(X)\ne0$. It can be defined over the prime field.

For example $H=6,\ p=11$ gives depth five, while $H=7,\ p=11$ still gives five and $H=8,\ p=11$ gives four. The constant 3 is not the answer one gets by working at the middle Jordan block alone.

**Corollary B.** In the first-layer test of [*Square-root thickness for one finite flat transfer*](square-root-thickness-for-one-finite-flat-transfer.md), a single sufficient transfer exists with

```math
D=H+L+1,\qquad \operatorname{rank}=H+LH(H-1)/2
```

whenever $D\le p$. In particular the minimum thickness for large $p$ is at most $2\sqrt{3p}+O(1)$.

Indeed take the example and let $C=A[x]/x^H$, acting on the column module $M$ through $X$. Take the commutative square-zero extension $B=C\ltimes M$. The radical of $C$ is killed in power $H+L$, that of $B$ in power $H+L+1$. Multiplication by $x$ on $B$ adds only the nilpotent shift on $C$. Its $S$ is nonzero, all higher Witt coordinates vanish by §2 of the linked paper, and the transfer supplies the missing Cartier operator on tangent spaces. This applies in particular to the actual relative $K_0$ pushforward for formal Jacobians over finite fields. Take $H$ within one of $\sqrt{3p}$.

We give the proof of Theorem A. The picture is as follows.

1. The first nonzero order $l$ of a universal cyclic trace exists below $p-1$, by the one-length construction in the linked paper.
2. Linearized deformations at **all** lengths are described by a skew polynomial algebra over the preprojective algebra $\Pi$ of type $A_{H-1}$. The actual equations satisfy a filtered basis theorem.
3. Change of basis forces a nonzero cyclic class of homological degree $l-1$, polynomial degree $l$, and path degree $lH-2p$. The three-step twisted bimodule resolution of $\Pi$ forces $l=L$.
4. A trace on noncommuting words is realized over an ordinary commutative finite algebra by using distinct labels at the vertices of each cycle.

## 2. The two gradings on the stable endomorphism algebra

Set $R=k[x]/x^H,\ P_i=R/x^iR,\ P=\bigoplus_{1\le i<H}P_i$, with $J$ multiplication by $x$. Write $K=\prod_{1\le i<H}k e_i$ for the vertex algebra. All tensor paths over $K$ have matching indices: a factor with indices $i,j$ followed by one with $j,k$ has indices $i,k$. An $i,j$ entry of an endomorphism goes from $P_j$ to $P_i$. Arrow words in the coefficient algebra use exactly this matrix multiplication order.

Let $\Pi=\underline{\operatorname{End}}_R(P)$, i.e. quotient by maps through free modules. Its $i,j$ basis consists of the maps $1\mapsto x^u$ with

```math
\max(i-j,0)\le u<\min(i,H-j).
```

Composition adds exponents, with zero outside the upper bound. The path degree is $\delta=2u-i+j$. It lies in $[0,H-2]$. Taking the kernels of the covers $R\to P_i$ gives the involutive automorphism

```math
\Omega:i\mapsto H-i,\qquad u\mapsto u+j-i
```

on these entries. It preserves $\delta$.

Use the skew polynomial algebra

```math
B=\Pi[t;\Omega],\qquad t f=\Omega(f)t .
```

Its polynomial degree is denoted by $m$; put $\delta(t)=0$. Give $B$ parity $m\bmod 2$, **without** imposing supercommutativity. In the $i,j$ position of $B_m$ one has stable maps $\Omega^m P_j\to P_i$. For later reference the trace weight of such a basis element is

```math
w=\frac{mH+i-j-\delta}{2}.                     \tag{2}
```

Both $w$ and $\delta$ add under nonzero products. For $m=1$, the maps are $x^u$ with

```math
\max(0,i+j-H)\le u<\min(i,j),\qquad w=i-u>0.
```

For $m=2$ the basis is as in $\Pi$, with $w=H+i-j-u$.

## 3. The equations of the slice

All words below can be cut off at length $p-1$; using formal series first gives the same answers. Write $E=\operatorname{End}_k(P)$, and consider the alternating complex

```math
E\xrightarrow{d_0}E\xrightarrow{d_1}E\xrightarrow{d_0}E,
 \quad d_0Y=[J,Y],\quad
 d_1Y=\sum_{a=0}^{H-1} J^aYJ^{H-1-a}.
```

The identities follow from $J^H=0$. In odd degree take representatives $V$ for $\ker d_1/\operatorname{im}d_0$, and in even positive degree $W$ for $\ker d_0/\operatorname{im}d_1$. Specifically:

* $V$ is a copy of $B_1$. Its $i,j,u$ matrix sends the last basis vector $x^{j-1}$ of $P_j$ to $x^u$ of $P_i$, all else to zero.
* $W$ is a copy of $B_2$. Its representatives are the indicated $R$-linear monomials.

Indeed modulo $d_0$ an entry $Y:P_j\to P_i$ is measured by

```math
\sum_{a=0}^{j-1} x^{j-1-a}Y(x^a)
                                      \pmod{x^jP_i}.           \tag{3}
```

This kills the image, is onto, and has target dimension $\min(i,j)=\dim\ker d_0$ in that entry. On the last-vector representatives $d_1$ sends 1 to $x^{H-j+u}$, giving both assertions.

Use noncommuting variables $v_\alpha$, one per basis element $\alpha$ of $B_1$, of the same indices and weight, and form the universal matrix $v=\sum_\alpha\alpha v_\alpha$ using the representatives in $V$. The coefficient algebra is the path algebra over $K$, completed by its arrow ideal. Thus a matrix entry of block $i,j$ uses coefficients in $e_i(-)e_j$. Denote word length by order.

Choose complements

```math
E=\operatorname{im}d_0\oplus V\oplus C_1,\qquad
 E=\operatorname{im}d_1\oplus W\oplus C_2
```

for the odd and even positions respectively. Make all choices by indices and by weight: a matrix unit $x^a\mapsto x^b$ in block $i,j$ is given weight $d+i-j+a-b$, with $d=0,1,H,H+1$ in the four successive places. The maps preserve these labels and so does multiplication when the values of $d$ are added.

There is a unique $c(v)$ in $C_1$ of order at least two such that

```math
Y=v+c(v),\quad X=J+Y,\qquad
      \operatorname{pr}_{\operatorname{im}d_1} X^H=0.
```

Solve one order at a time by the isomorphism $d_1:C_1\to\operatorname{im}d_1$. Write $X^H=o+z$, with components in $W,C_2$. Let $U$ be the quotient by the components $o_\beta$, $\beta$ in the basis of $B_2$. In $U$ we have $X^H=0$: before quotienting,

```math
d_0 z=-[Y,o+z].                         \tag{4}
```

Since $d_0$ is injective on $C_2$, applying a left inverse and iterating expresses $z$ as a sum of terms linear in the displayed relations with at least one extra arrow on the sides.

This slice suffices for arbitrary multiplicities. With coefficient blocks of any sizes over a nilpotent radical, conjugate a perturbation of $J$ successively by identity plus matrices of orders $1,2,\ldots$ to kill its $\operatorname{im}d_0$ components, using the linearized commutator. If its $H$-th power was zero, uniqueness of $c$ and vanishing of $o$ give a representation of $U$. This works as well with noncommuting coefficient blocks. Length-$H$ blocks may first be split off: lifted starting vectors generate a copy of $C^a$, $C=A[x]/x^H$, split as an $A$-module by reduction of the chain basis. It splits also over $C$, since $\operatorname{Hom}_C(-,C)=\operatorname{Hom}_A(-,A)$ via the coefficient of $x^{H-1}$. The complement is $A$-free. The split blocks are shifts and do not affect $S$.

## 4. A filtered basis theorem

Write $I$ for the arrow ideal of $U$. The associated graded for this ideal, in orders $<p$, is the path algebra with quadratic relations

```math
r_\beta=\sum_{\alpha\alpha'=\beta}
                                      v_\alpha v_{\alpha'}.    \tag{5}
```

Here and below a product in an index is taken in $B$, and only nonzero products count.

First, (5) is the quadratic part of $o_\beta$. The linear term in $c$ projects to zero. For two last-vector jumps $j\to k\to i$ with exponents $u',u$, the coefficient on input 1 after $H$ steps has exponent $u+u'+H-k-j$; the jump times exist because $u'\ge k+j-H$. This is precisely the product under the twist $\Omega$, modulo maps through a free module. The order-two coefficient is $R$-linear by (4).

Next there are actual syzygies lifting the cubic overlaps. Project (4), or equivalently $[J+Y,o+z]=0$, to (3), then to the $V$ summand there. The part with one arrow and one relation has, for each basis entry $\gamma$ of $B_3$, the expression

```math
\sum_{\alpha\beta=\gamma} v_\alpha o_\beta
                -\sum_{\beta\alpha=\gamma} o_\beta v_\alpha.   \tag{6}
```

The remaining terms in this identity have one relation with at least two more arrows, using the expansion of $z$ in (4). To see the products in (6), if a right $R$-linear monomial $P_j\to P_k$ of exponent $b$ is followed by a last-vector jump, (3) adds $j-k+b$ to the exponent of the jump. In the reverse order one simply composes on the left. This also proves the same formula with an ordinary $R$-linear map in degree zero instead of a degree-two entry: the action on $V$ is the $B_0$ action on $B_1$.

Here is the reduction argument in detail. Call the arrows corresponding to $e_i t$ unit arrows. In each (5) exactly one word starts with a unit arrow, with coefficient 1. Use $o_\beta$ to replace this word by the negative of the remaining terms. At any fixed cutoff, order shorter words first and at equal length use lexicographic order with unit arrows before the others. Reductions replace a word by later words, hence terminate. The only overlaps have two consecutive initial unit arrows followed by one arbitrary arrow. The two principal terms of (6) for the corresponding $\gamma$ are precisely the two reductions on this overlap. All other terms of (6), expanded as multiples of relations, have later leading words: in length three either the first or the second arrow is nonunit. The higher terms have larger length. Thus by reverse induction on the ordered words both reductions give the same normal form. Disjoint occurrences commute, and cutting off high orders creates no other ambiguity since lengths never decrease. Normal words have no unit arrow except possibly at the last place. Applying the same argument to the quadratic terms proves the asserted associated graded description.

## 5. A first surviving trace and the open-cut condition

Work modulo $I^p$. In the **vector space** $U/[U,U]$ define $Z$ by taking the matrix trace of one representative of each mixed necklace in $J,Y$ of length $p$, and summing. The trace is cyclic in this quotient. The weight of every term is $p$ by the telescoping of the matrix indices. On an ordinary block representation as in §3, applying the remaining trace on the multiplicity spaces gives $S(X)$. Indeed in the integral expansion all mixed orbits have size $p$, and the omitted pure perturbation contributes $S(Y)$ of ordinary degree $p$, zero here.

There is a least $l$ such that $Z$ survives modulo $I^{l+1}$ and commutators, and $l\le p-2$. To see this put $h=\lfloor H/2\rfloor,\ s=2\lfloor p/h\rfloor+1\le p-2$. The matrix in [*Square-root thickness*, §§3–6](square-root-thickness-for-one-finite-flat-transfer.md) has $X^{2h}=0,\ S(X)\ne0$, with radical power $s+1$ zero. Only that matrix calculation is needed; no assumption on the thickness of the subsequent square-zero extension is required. Bring it to the slice. This proves the claim. Also $l>1$, since no arrow has weight $p$.

Choose a representative for $Z$ of order at least $l$ and weight $p$, and call its component of order $l$ the word sum $W_l$. It is nonzero modulo commutators and (5); otherwise one could remove it by subtracting commutators and multiples of the actual relations, contrary to the choice of $l$. Pair words with tensors of basis elements of $B_1$ in the **same order**. In this way $W_l$ is nonzero on some rotation-invariant sum of composable cyclic $l$-tensors killed by every adjacent multiplication. This follows by finite-dimensional duality: annihilating commutators requires closed paths and invariance under cyclic rotation; annihilating (5) is taking the kernel of the dual multiplication in every adjacent pair. Replacing $W_l$ by its cyclic average is allowed since $l<p$.

The extra condition that will matter is

```math
\left\langle W_l,\;
       (h b_1,b_2,\ldots,b_l)-(b_1,\ldots,b_{l-1},b_l h)
                  \right\rangle=0.                            \tag{7}
```

Here $h\in B_0=\Pi$, the $b$'s lie in $B_1$, and the formula is linear on sums of composable tensors $h\otimes b_1\otimes\cdots\otimes b_l$ closing up cyclically. We require that the sums be killed by all internal multiplications $b_i b_{i+1}$, **not** by multiplication across the cut containing $h$.

To prove this, lift a basis $h$ to an $R$-linear map and introduce an extra arrow $\theta$ of its indices, freely noncommutative with all the old arrows, but killing all words containing two copies of $\theta$. Keep the old relations and count order by old arrows only. Conjugate $X$ by $1+h\theta$. This fixes $J$. Restore the slice by further conjugation $1+T$, where $T$ contains $\theta$ and has old order at least one: remove the $\operatorname{im}d_0$ terms in increasing order, as in §3. The resulting substitution into $U$ is

```math
v\longmapsto v+\operatorname{pr}_V[h\theta,v]
                       +\text{terms of old order at least two}.
```

At linear order the extra conjugation just removes the coboundary. The products in the projection are those in $B$ by §4.

The cyclic trace $Z$ is unchanged. For clarity, a first variation $\Delta Y$ containing the marker $\theta$ gives

```math
\operatorname{tr}\big(\Delta Y(X^{p-1}-Y^{p-1})\big)
                                  \pmod{\text{commutators}},
```

by cutting each mixed necklace at the varied position. Here $\Delta Y=[h\theta+T,X]$ has old order at least one, so the second term vanishes and the first is a trace of a commutator. Taking $Z$ in the chosen representative and extracting order $l$ gives the same vanishing for the linear variation of $W_l$.

Words with one marker modulo commutators are ordinary paths cut at that marker, with the old relations only along the path. Indeed each marked word rotates uniquely to start at the marker, and every relation in it lies in the remaining path after this rotation. Their associated graded is therefore given by §4. Pair the variation with a sum as in (7). Each of the $l$ slots in the cyclic average contributes the same difference of the two end products, since only the two ends can meet the marker. The factor $l$ is invertible. This proves (7).

## 6. Why the full cyclic complex intervenes

Use unnormalized relative chains over $K$, i.e. sums of cyclically composable tensors in $B$. The chain degree of $(b_0,\ldots,b_q)$ is $q$. Let $\lambda$ move the last entry to the front with sign

```math
(-1)^q(-1)^{m_q(m_0+\cdots+m_{q-1})}.
```

Use consecutive multiplications with alternating signs ($b'$), and include also the first multiplication after $\lambda$ to get the Hochschild differential $b$. Write $L_q=C_q/(1-\lambda)C_q$ for the cyclic quotient with the induced differential. In this section work at total polynomial degree $l$ and total path degree

```math
d=lH-2p,                         \tag{8}
```

as required by (2) on a cyclic word with $l$ arrows. The parity sign is important: on $l$ entries of polynomial degree one, cyclic rotation has positive sign.

**Claim.** $H_{l-1}(L)\ne0$.

The all-positive subcomplex has at most $l$ entries. The tensor detected in §5 gives a cycle in its top degree. Its nonzero pairing with $W_l$ is well-defined in cyclic coinvariants. We check what additional boundaries appear on allowing degree-zero entries.

Filter by the number of degree-zero entries. On the associated graded, only products of two positive entries remain in the differential. With at least one zero, choose one as the start of the word. We then have zero entries interspersed with **linear** positive bar complexes, possibly empty. Forgetting the starting zero means taking cyclic coinvariants of the marked descriptions, with the indicated signs. For a fixed number $j$ of zeros this is exact if $j<p$, by averaging. Equivalently one may first work with a chosen zero and then average over the $j$ choices. The internal differential in each stretch is the ordinary bar differential, up to the degree sign of its position.

Here a nonempty linear bar complex of $B_{>0}$ at polynomial degree $a$ has homology only at $a$ entries. To see this, expand a basis entry of degree $b\ge1$ uniquely as $b-1$ unit arrows followed by an arbitrary last arrow, using the twist. Thus a tensor is an expanded word of length $a$ with bars between its factors. Filter by the sum of $(a-i)\delta_i$ over the expanded positions $i$. When two factors multiply, the path degree of the first moves to the last position of the second, unless the product is zero. This strictly decreases the sum if the first ends with a nonunit. Otherwise the expanded word is unchanged and the bar is deleted. For each expanded word, bars after nonunits are mandatory and the other bars are optional. The graded differential deletes optional bars with alternating signs. This is contractible if there is an optional position (insert a bar at a fixed such position), and otherwise has only the term with $a$ entries. This proves the assertion also with fixed endpoints.

Suppose now a chain of $l+1$ entries has boundary equal to our all-positive cycle. If the maximum number $j$ of zeros is at least two, the part with $j$ zeros is a graded cycle with fewer than $l$ positive entries. By the preceding calculation it can be removed by a boundary. Repeat. All these uses of averaging have $j\le l<p$. With one zero left we necessarily have $l$ positive entries, each of degree one. Its internal differential must vanish; the distinct places for the single resulting degree-two entry show that every internal multiplication kills the tensor sum. The two end products in the full boundary give exactly (7), because moving the last positive entry past the others has total sign $(-1)^l(-1)^{l-1}=-1$. Thus this boundary pairs to zero, a contradiction. The claim follows.

## 7. A degree bound via a skew polynomial algebra

We need a comparison in the stated bidegree:

```math
\dim H_q(L)\ \le\
    \dim HH_q\big(\Pi;\Pi_{\Omega^l}\big)_d,\qquad 0\le q\le l-1.
                                                                 \tag{9}
```

The subscript $\Omega^l$ twists the right module action. We give the argument to track both the signs and the characteristic.

First, projection $C\to L$ has a chain section. On a cyclic word sum its rotations, with the signs of $\lambda$, weighting each rotation by the polynomial degree of its first entry divided by $l$. Merging two entries away from the start leaves the weight unchanged; when the merged entry is first the two possible starting weights add, including the wrap-around product. The rotation signs are precisely those for the graded permutation and the alternating boundary, so this commutes with $b$.

In our range the usual norm $N=1+\lambda+\cdots+\lambda^q$ identifies coinvariants with invariants. The two exact sequences obtained by factoring

```math
0\longrightarrow (L,b)\xrightarrow{N}(C,b')
      \xrightarrow{1-\lambda}(C,b)\longrightarrow(L,b)
      \longrightarrow0
```

therefore give

```math
\dim HH_q(B)=\dim H_q(L)+\dim H_{q-1}(L).          \tag{10}
```

Indeed $b'N=Nb,\ b(1-\lambda)=(1-\lambda)b'$, the middle $b'$ complex contracts by insertion of the starting vertex unit, and the projection has the section above. For the formula through $q=l-1$ only chain indices at most $l$ are needed, where $l+1<p$. Homology in negative degree is zero. The Hochschild notation on the left uses the super sign and the bidegree $(l,d)$. The relative bar resolution computes ordinary bimodule homology with a sign twist: in total polynomial degree $l$, the wrap sign in addition to $(-1)^q$ is $(-1)^{(l-1)m_q}$. Thus one twists the **left** coefficient action by $b\mapsto(-1)^{(l-1)m_b}b$. The relative resolution is projective since $K$ is split semisimple.

Next put $T=\Pi t$, the invertible bimodule with right twist $\Omega$ in polynomial degree one. There is an exact sequence of ordinary bimodules

```math
0\to B\otimes_\Pi T\otimes_\Pi B
       \to B\otimes_\Pi B\to B\to0 ,
```

using the difference of multiplying to the left and right. Indeed at each polynomial degree the cuts of a word and the differences of consecutive cuts give the augmented interval complex. Resolve the two induced bimodules using projective $\Pi$-bimodule resolutions of $T,\Pi$; induction is exact and preserves projectives since $B$ is free on both sides over $\Pi$. On tensoring with the twisted Hochschild coefficients above, the two rows in total polynomial degree $l>0$ have equal homology dimensions in every degree $q,d$, namely

```math
\dim HH_q(\Pi;\Pi_{\Omega^l})_d.
```

In the second row the coefficient is $B_l=\Pi_{\Omega^l}$. In the first, use the same resolution with right action twisted by $\Omega$ and coefficient $B_{l-1}$. Moving the twist across the tensor product adds one $\Omega$ to the left coefficient action (its inverse is the same), giving the same bimodule after applying $\Omega$ to the coefficient. The sign twist is trivial on $\Pi$; it may affect the map **between** the rows, which we need not compute.

Let $a_q$ be the dimension of the cokernel of the map between these two homologies at $q,d$, hence also its kernel dimension. The long exact sequence gives $\dim HH_q(B)=a_q+a_{q-1}$. Comparing with (10) inductively yields $\dim H_q(L)=a_q$, proving (9).

## 8. The three-step clock

The algebra $\Pi$ is the preprojective algebra of type $A_{H-1}$. We recall the relevant three steps of the Schofield resolution; compare [Etingof–Eu, §4.1](https://arxiv.org/pdf/math/0609006#page=4). Their homology computations are in characteristic zero. The following elementary verification works over our field.

The arrows on the doubled line are the upward maps $i\to i+1$ of exponent one and the downward maps $i+1\to i$ of exponent zero. The two backtracks at an interior vertex are equal, and the lone backtrack at each end is zero. This gives a presentation: exchanging consecutive opposite steps orders a path in either direction or kills it at an end. A surviving path starting at $j$ and ending at $i$ with $u$ up steps must have $u$ and its down count nonnegative, $u<H-j$ and $u<i$. Conversely these paths give the basis in §2, one per exponent.

Write $E_1$ for the span of the arrows. The first three bimodule terms, in increasing homological degree, are

```math
P'_0=\Pi\otimes_K\Pi,\qquad
 P'_1=\Pi\otimes_K E_1\otimes_K\Pi,\qquad
 P'_2=\Pi\otimes_K\Pi[2],
```

where brackets raise path degree. Map the arrow $a$ to $a\otimes1-1\otimes a$, and the generator at vertex $i$ of $P'_2$ to the formal derivative of its backtrack relation, using $D(ab)=a\otimes b\otimes1+1\otimes a\otimes b$. Choose opposite signs for a backtrack and its reversal. Exactness at the first two terms is the presentation of the bimodule of relative differentials: the kernel of multiplication is generated by the differences of the arrows subject to the differentiated relations. Indeed differentiating any product of words with a defining relation leaves only its differentiated relation after passing to the quotient.

For the kernel at $P'_2$, let $\epsilon$ sum the coefficients of the paths of degree $H-2$. These go from $i$ to $H-i$. Each monomial from $j$ to $i$ has a unique complementary monomial from $i$ to $H-j$ making a longest path, with exponent $H-j-1-u$. Thus $\epsilon$ is a perfect Frobenius functional; $\epsilon(ab)=\epsilon(b\Omega a)$ follows on arrows and idempotents by the same complementary paths. The kernel equation on $z=\sum x\otimes y$ is

```math
\sum x a\otimes y=\sum x\otimes a y
```

for every arrow $a$, read at its reverse arrow in the middle slot, and for idempotents by matching vertices. Here use the matching-vertex inclusion into the tensor product over $k$. Via $f(w)=\sum x\epsilon(yw)$ the equations say $f(w)a=f(w\Omega a)$. Hence $f(w)=c\Omega(w)$ for a unique $c\in\Pi$, with outer action $c\mapsto a c\Omega(b)$. This proves that the kernel is $\Pi_\Omega[H]$, the shift including the two degrees of the relation. Repeating the exact sequence with the right twist gives $P'_{3n+r}=(P'_r)_{\Omega^n}[nH]$ for $0\le r<3$.

Take $q=l-1=3n+r$. By §§6–7 the term in (9) is nonzero. At this spot the coefficient twist after removing the $n$ repetitions is $\Omega^{l+n}=\Omega^{r+1}$. The degree range therefore gives

```math
nH+r\le d\le nH+r+H-2.                \tag{11}
```

For $r=2$ one must in fact have $d=nH+H$. Indeed the second differential with coefficient $\Pi_\Omega$ has kernel the families $z_i\in e_i\Pi e_{H-i}$ satisfying $a z_i=z_j\Omega(a)$ on arrows $a:i\to j$. This follows by reading the differentiated relation at the reverse arrow. At homogeneous coefficient degree $d'=d-nH-2$, the possible components have

```math
i_0=(H-d')/2\le i\le H-i_0,\qquad u_i=i-i_0;
```

there are none unless $i_0$ is integral. If $i_0>1$, the down arrow $i\to i-1$ composes nontrivially with the basis map of exponent $i-i_0$ at every such $i$. Starting at $i_0$ the equations thus force all coefficients to vanish. Hence only $i_0=1$ is possible, as claimed. By (8) this would imply $p=(n+1)H$, impossible.

For $r=0,1$, inserting (8) into (11) gives respectively

```math
\begin{array}{ll}
  l=3n+1:& nH+1\le p\le nH+H/2,\\
  l=3n+2:& nH+H/2+1/2\le p\le(n+1)H-1/2 .
 \end{array}
```

These disjoint possibilities force exactly (1). Since the universal trace has a representative in $I^L$, the slice and trace argument proves the containment for every matrix size.

## 9. Commutative realization with labels

We finish by showing that the universal cyclic value is visible over commutative coefficients. Take a linear functional $\tau$ on $U/(I^{L+1}+[U,U])$ supported in weight $p$ with $\tau(Z)\ne0$. Replace every arrow variable $v_\alpha$ by an $L$-by-$L$ matrix of independent **commuting** entries, between $L$ copies at its two vertices. Use the quotient $A$ of their polynomial ring by all monomials of ordinary degree $>L$ or weight $>p$, and by the entries of the matrix relations $o_\beta$. This is finite local and the resulting $X=J+v+c(v)$ has $X^H=0$.

For completeness a dual functional on this commutative quotient is as follows. View each variable as a directed edge from the row vertex with its label to the column vertex with its label. Give a monomial value zero unless it has weight $p$, degree at most $L$, and is a single directed cycle with distinct labeled vertices before the return. Otherwise for its cyclic arrow word $w$ give it value

```math
\tau(w)\Big/\prod_i(L)_{a_i},\qquad
         (L)_a=L(L-1)\cdots(L-a+1),
```

where $a_i$ counts occurrences of vertex $i$ along the cycle. These denominators are units.

To test a matrix entry of $o_\beta$ times an outside monomial, the outside edges must form a complementary simple path; if there are none the designated endpoints must coincide. Count once the labels already fixed along this path including both ends, or the single anchored label in the empty case. If $f_i$ labels at vertex $i$ are fixed, then every contributing term has

```math
\prod_i (L-f_i)_{a_i-f_i}
```

choices for its internal labels. The ratio to the preceding denominator is $1/\prod_i(L)_{f_i}$, independent of the intervening word. Thus summing gives the functional on the corresponding relation with its outside path, times a constant, hence zero. Degrees exceeding the cutoff already give zero in the source of $\tau$. This proves descent.

On the trace of each cyclic monomial the distinct labelings cancel the denominator exactly, so the value on $S(X)$ is $\tau(Z)\ne0$. The matrix size is $L\sum_{i=1}^{H-1} i$. Every step may be made with $k=\mathbf F_p$, and extension of scalars preserves the nonzero value. This completes Theorem A.
