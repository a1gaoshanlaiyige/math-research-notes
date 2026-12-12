# At exactly half rank: independent dualities in sixteen-label blocks

**中文导读。** 饱和传递关系格的带标号切秩重构中，严格小于半秩的条件不能改成小于等于。维数 $g=16m$、关系秩 $8m$ 时，每个十六标号块都能独立取正交补而不改变任何切秩。只允许逐坐标变号并允许一次整体取正交补时，还剩 $2^{m-1}$ 类；若可任意置换坐标则只有一类。这些例子能选在同一有限域和同一 Frobenius 数域内，所有正次扩域后仍两两不等源。源幂阈值本身在这里全是 $1$。

*Internal research note. Labelled reconstruction, not an unlabelled classification or a claim of priority.*

## 1. The boundary statement

For an ordinary geometrically simple abelian variety of dimension $g$ over $\mathbf F_Q$, choose and label one root $\alpha_i$ in each conjugate pair of its Frobenius roots. At extension degree $t$ use
$$
 \Gamma_t=\{z\in\mathbf Z^g:\prod_i(\alpha_i/\sqrt Q)^{t z_i}=1\}.
$$
At modulus $N\ge2$ consider the indicator tensor of the image of $\Gamma_t$ in $(\mathbf Z/N)^g$, with one leg for each fixed label. A cut rank is the matrix rank across a specified subset of those labels against its complement. We do not add a marking of the Galois action, Frobenius values or embeddings of the field.

**Theorem.** For every prime $p$ and every integer $m\ge2$ there is a family indexed by $\epsilon\in\{0,1\}^m$ of ordinary geometrically simple principally polarized abelian varieties over one finite field of characteristic $p$, of dimension $16m$. Their Frobenius elements and all their positive powers generate one and the same number field. The varieties for distinct indices remain pairwise nonisogenous over every finite extension.

One can choose labellings with the following properties at **every** $t$:

1. Each lattice is saturated, signed-transitive, independent of $t$ and has rank $8m$. All labelled cut ranks agree at every $N$, over every coefficient field. All ordinary tensor spectral points in characteristic zero also agree.
2. Up to independent coordinate signs there are $2^m$ distinct labelled lattices. Allowing also the orthogonal complement of the **whole** lattice leaves $2^{m-1}$ classes.
3. If arbitrary coordinate permutations are allowed in addition to signs, these lattices belong to **one** class. In fact in each of them the vectors of maximum norm at most $1$ generate integrally. Thus the threshold $J_t$ of [A single modulus and the duality obstruction, §1](a-single-modulus-and-the-duality-obstruction.md) [D] is always $1$.

This shows why the strict inequality in [The strict half-rank exchange lemma](the-strict-half-rank-exchange-lemma.md) matters even for the Frobenius application. The ambiguity in (2) comes from independent dualities on different summands. No analogous claim is made here for a connected row matroid. Nonisogeny is a separate calculation, not a consequence of the number of labelled classes.

## 2. A sixteen-label block

Put $A=\{1,-1\}^5$, identify its character group with subsets of $\{1,2,3,4,5\}$ by $x_I=\prod_{i\in I}x_i$, and write subsets by concatenation. Odd functions on $A$, meaning $f(-x)=-f(x)$, have the sixteen odd subsets as their character basis. Choose representatives $x_5=1$ of $A/\{\pm1\}$. The dot product on the sixteen values is one half of the dot product on $A$.

Let $r$ rotate indices $1,2,3,4$ by one step and fix $5$. Define
$$
 \mathcal S=\{1,2,3,4,125,235,345,145\},\qquad
 U=\operatorname{span}_{\mathbf Q}\{x_I:I\in\mathcal S\}.
$$
Write $\mathcal S'$ for the other eight odd subsets, so $U^\perp$ has basis $\mathcal S'$. Neither space contains a nonzero vector supported on one or two of the sixteen positions. Indeed the rows giving its equations have no zero column, and no two columns are proportional. For $\mathcal S$ this follows because the differences of its characters span all even subsets: they include $12,13,14,25$. Two sign vectors indistinguishable up to an overall sign therefore differ only by simultaneous negation. The assertion for $\mathcal S'$ follows by the involution below.

There is a signed permutation taking $U$ to $U^\perp$. On the character group use the binary linear map
$$
 d(i)=1234\mathbin{\triangle}\{i\}\quad(1\le i\le4),\qquad
 d(5)=235 ,
$$
where $\triangle$ is symmetric difference. It fixes pairs among the first four indices and squares to the identity. It preserves parity and carries the four edge characters in $\mathcal S$ to $135,5,245,12345$ respectively. Hence it interchanges the two lists. The dual map on $A$ commutes with negation, and on odd functions in representative coordinates its pullback is a signed permutation.

In contrast, **signs alone** cannot take $U$ to $U^\perp$. Such a map would multiply by an even sign function on $A$. Choose any nonzero Fourier coefficient of that function, indexed by an even subset $D$. Multiplication of each $x_I$ by the function would require $\mathcal S\triangle D=\mathcal S'$, meaning simultaneous translation of the list. If $D$ is a pair among $1,\ldots,4$, two singletons are interchanged; if it is $1234$, opposite edge characters are interchanged; the empty set does not work either. If $D$ contains $5$ and one other index, translate a neighbouring singleton to an edge character. If it contains $5$ and three other indices, remove a singleton to leave an adjacent pair with $5$. Each case gives an intersection, a contradiction.

Both integral lattices $U\cap\mathbf Z^{16}$ and $U^\perp\cap\mathbf Z^{16}$ are generated at width one. It suffices to check $U$. In the representatives set $u_i=(1-x_i)/2$ for $1\le i\le4$. The functions of $U$ are precisely the expressions
$$
 c+\sum_i a_i u_i+\sum_i b_i u_i u_{i+1},\qquad
 4c+2\sum_i a_i+\sum_i b_i=0,                                 \tag{1}
$$
with cyclic indices: these are the permitted constant, singleton and edge terms with zero mean. Integral values are equivalent to integral coefficients, by evaluation at the origin, unit vectors and adjacent pairs. Differences of the $u_i$ and differences of the $u_i u_{i+1}$ move each coefficient sum to the first position. The two remaining generators can be taken as $2u_1-1$ and $2u_1u_2-u_1$, since $\sum b_i$ is even by (1). All these functions have width at most one.

## 3. Sign tables and independent dualities

The following two odd functions take values only in $\{1,-1\}$:
$$
 f_0=(x_1+x_3+x_{125}-x_{235})/2,\qquad f_1=r f_0.           \tag{2}
$$
In fact the product of the four signed terms before division is $-1$. The Fourier supports of $f_0,f_1$ differ, and each support under the four rotations covers $\mathcal S$.

Use $m$ blocks indexed by $\mathbf Z/m$. The group
$$
 G=A^m\rtimes(C_4\times C_m)
$$
acts on the $32m$ oriented positions $(j,x)$: translations in $A$ independently in each block, simultaneous rotation by $r$, and cyclic shift of the blocks. Let $c_*$ be negation in all blocks at once and $H$ the stabilizer of the position $(0,\mathbf1)$. For $\epsilon\in\{0,1\}^m$ put $F_\epsilon(j,x)=f_{\epsilon_j}(x)$. The rational span of its translates is $U^{\oplus m}$. Indeed negation in a single block and subtraction isolate that block; averaging its translates by signs against a character extracts its Fourier term, and rotation completes the list.

Section 4 realizes these tables with relation lattice $(U^\perp\cap\mathbf Z^{16})^{\oplus m}$ in the original labelling. **Now choose the labelling for each variety:** in exactly those blocks with $\epsilon_j=1$, apply the signed permutation from §2. This gives $U\cap\mathbf Z^{16}$ in those blocks instead. The resulting lattice is still signed-transitive, by conjugation. The last two assertions of the theorem follow from §2. In particular complementing the entire lattice negates every binary choice, whereas changing signs negates none.

For the first assertion, the two block lattices are saturated integral orthogonal complements. Their reductions modulo any $N$ are exact annihilators by [D, §2]. Thus their cut ranks agree by the rectangle formula there, including when the coefficient characteristic divides $N$. A cut of a direct product has rank the product of the corresponding cut ranks. In characteristic zero one can also interchange any selected blocks by Fourier transforms on their legs, up to an overall scalar, after adjoining a primitive $N$-th root. The bounded-overhead descent in [D, §2] applies unchanged: in every tensor power expand each leg map over the original field in a fixed extension basis and extract the coefficient of one, then take roots of the resulting two-sided bounds. This concerns ordinary spectral points, not arbitrary imposed metrics.

## 4. Simultaneous arithmetic realization

We give the field construction to control both the action and the comparison of different tables. Choose an odd prime $\eta\ne p$. There is a totally real Galois extension $B/\mathbf Q$ with group $C_4\times C_m$ in which $p,\eta$ both split completely. For $a=4,m$ use separate prime conductors $l$ with $l\equiv1\bmod 2a$ and with $p,\eta$ both $a$-th powers modulo $l$. Then the degree-$a$ subfield of $\mathbf Q(\zeta_l)$ works, and the two are disjoint by the cyclotomic product formula. Such $l$ exist by taking split primes of the splitting field of $(X^{2a}-1)(X^a-p)(X^a-\eta)$. Only infinitude of completely split primes is needed here and below: for a primitive integral generator of a normal number field with minimal polynomial $P$, infinitely many primes divide values $P(n)$, since $P(MP(0))/P(0)$ is an unbounded integer polynomial congruent to $1$ modulo $M$ for $P(0)\ne0$. Take $M$ divisible by any proposed finite list. Outside the discriminant a linear factor gives a split prime by normality and [Dedekind's theorem](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=146).

Put $D=B^{C_4}$. Choose totally negative $\theta\in B$ and $\psi\in D$. Require both to be squares locally everywhere above $p$ and to have square class $\eta$ everywhere over $\eta$. Choose two further distinct odd rational primes $u,v$ splitting completely in $B$ and different from $p,\eta$. Impose valuation one for $\theta$ at a single place of $B$ above $u$, and zero at every other place over $u,v$. Likewise impose valuation one for $\psi$ at a single place of $D$ over $v$, and zero at all other places over $u,v$. These conditions hold simultaneously by weak approximation; square classes are open also at $p=2$.

Adjoin square roots of all $4m$ conjugates of $\theta$ and all $m$ conjugates of $\psi$ to $B$, obtaining $F$. These $5m$ square classes over $B$ are independent: the places above $u$ separately detect each conjugate of $\theta$, and those above $v$ detect each conjugate of $\psi$, since $v$ splits completely. The sign group is therefore $A^m$. The base automorphisms lift by permuting the chosen radicals, since the only needed relations are their separate square equations. Their action is exactly the simultaneous rotation and shift above, with the conjugates of $\psi$ in the fifth positions. Thus $\operatorname{Gal}(F/\mathbf Q)=G$, complex conjugation is the central $c_*$, the field is CM, $p$ splits completely and inertia at $\eta$ is exactly $\langle c_*\rangle$.

Fix a prime $\mathfrak p$ of $F$ above $p$ and choose $(\gamma)=\mathfrak p^b$ with $b>0$, using class-group finiteness. Put $Q=p^b$, and for every table take
$$
 \pi_\epsilon=\prod_{a\in G:\ F_\epsilon(a^{-1}H)=1}a\gamma
       \ \in K=F^H .
$$
We have $\pi_\epsilon\bar\pi_\epsilon=Q$ by oddness and the positive norm of $\gamma$. As in [D, §8], normalizing the valuation at $w\mathfrak p$ by $v(Q)=1$ gives
$$
               2v(h\pi_\epsilon)-1=F_\epsilon(w^{-1}hH).        \tag{3}
$$
Every integral relation in any positive power annihilates the centered rows of (3). Conversely an integral vector annihilating them has even sum, and in its product each $w\gamma$ occurs exactly half that sum times. Thus the normalized product is one already before taking a power. This proves the claimed saturated lattice, since the row space is $U^{\oplus m}$.

By §2 there is no nonzero relation of support at most two. Hence the conjugates of $\pi_\epsilon$ remain distinct under every positive power, including the two opposite orientations of each pair. It follows that $\mathbf Q(\pi_\epsilon^t)=K$ for every $t\ge1$. The $2g$ conjugates have complex absolute value $\sqrt Q$ and exactly $g$ are $p$-adic units. Their monic polynomial is integral, $Q$-symmetric and its middle coefficient is a unit at $p$ by the unique all-unit term. [Ordinary Honda–Tate, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) gives an ordinary variety of dimension $g$, geometrically simple by irreducibility in every power. Inertia at $\eta$ belongs to $\langle H,c_*\rangle$ and meets $H$ trivially, so $K/K^+$ ramifies there; [Howe, Theorem 1.1](https://arxiv.org/pdf/2001.05111#page=2) gives a principally polarized representative in each isogeny class over the same field.

Finally, if two powers at the same $t$ were conjugate then for some oriented positions $hH,h'H$ the two right sides of (3), with indices $\epsilon,\epsilon'$, would agree for every $w$. The positions must be in the same block: otherwise an independent sign translation negating just one block contradicts equality. Shift their common block to any prescribed $j$ and vary the translation there. This says that $f_{\epsilon_j}$ and $f_{\epsilon'_j}$ agree up to a translation in $A$. But such translations preserve Fourier support and the two supports in (2) differ. Thus $\epsilon=\epsilon'$, proving the nonisogeny assertion independently of the relabelling.
