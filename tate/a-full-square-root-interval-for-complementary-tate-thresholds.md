# A full square-root interval for complementary Tate thresholds
## A three-column obstruction, two integral lifts and a central twist

> **导读**　在同一个有限基域、同一个伽罗瓦 CM 域上，让维数 $g=64m$，其中 $m$ 是任意充分大的奇数。对从 1 到 $c\sqrt m$ 的每个整数 $j$，各有一对普通、几何单、主极化的阿贝尔簇，所有扩域后的 Tate 源幂阈值都是 $j$ 对 1。每对内部，未截断关系码的全部有标号割和零特征普通谱值都一致；不同 $j$ 之间不作此断言。关键区别是宽一向量能有满秩，却不一定生成整个整数格。最后有一个 2112 维、2 对 1 的手算例。本文为研究稿，未经同行评议。

An abelian translation symmetry on the labelled coordinates forces a loss below the square root in the [translation-pair problem](the-logarithmic-loss-for-abelian-translation-pairs.md). Remove that hypothesis and there is **no such loss, even up to constants**. In fact *every* integer in an initial interval of square-root length occurs opposite threshold one. All pairs for the interval can be made at once, on one Galois CM field, over one finite field. The Galois group is nilpotent. The uniform construction has just 64 positions per step of an odd cycle.

### 1. Statement

For an integral lattice L in labelled coordinates use

```math
J(L)=\min\{j\ge1:\langle L\cap[-j,j]^g\rangle_{\mathbf Z}=L\}.
```

For an ordinary geometrically simple abelian variety of dimension g over a finite field of size Q, select one root $\alpha_i$ from each complex conjugate pair of Frobenius roots. Use

```math
L_t=\left\{b\in\mathbf Z^g:
        \prod_i(\alpha_i/\sqrt Q)^{tb_i}=1\right\},\qquad J_t=J(L_t).
```

By the [signed-count criterion](quadratic-extension-amplification.md), §1, this is the source self-product threshold for rational arithmetic Tate classes, allowing linear combinations, cup products and homomorphism pullbacks and pushforwards with unrestricted intermediate powers, after an extension of degree t. The self-product exponent j and the field extension degree t are different parameters.

**Theorem.** There are absolute constants $c_0>0,m_0$ with the following property. Fix any prime p and any odd $m\ge m_0$, and put $g=64m$. There is one finite field of characteristic p and one Galois CM field of degree $2g$ such that, for **each**

```math
1\le j\le\lfloor c_0\sqrt m\rfloor ,
```

there is a pair of ordinary geometrically simple principally polarized abelian varieties of dimension g over this finite field satisfying the following.

* All their positive Frobenius powers generate the specified CM field. The varieties in the entire collection, two for each j, are pairwise nonisogenous even over the algebraic closure.
* In the labelling below the two relation lattices are saturated integral orthogonal complements of rank $g/2$. Each contains a full independent system of width one.
* For **every** $t\ge1$ the two thresholds are $j,1$. At every modulus the unfiltered relation-code tensors within the pair have identical labelled cut ranks and identical ordinary tensor spectral values over any characteristic-zero coefficient field.

Here complementary means that each lattice consists of **all** integer vectors orthogonal to the other. The last tensor conclusion follows from [the square-root exponent paper](the-square-root-exponent-at-half-rank.md) [H], §§2,8: modulo every positive integer the two images are exact annihilators, so ordinary Fourier duality applies. It is not a statement about priced tensors, images of the width filtration, or comparisons across different j.

In particular the supremum $R_p(D)$ of [H, §1], for the complementary problem in dimension at most D, satisfies

```math
R_p(D)\asymp\sqrt D                   \tag{1}
```

uniformly in p. Take the largest odd $m\le D/64$; the converse bound is the entropy argument of [H, §2]. The construction does not require a claim of this form in every exact dimension. Section 7 gives a separate hand-checkable example in dimension 2112 with thresholds 2 and 1.

### 2. A cycle and an exact prescribed mean

Write

```math
R=\mathbf Z[X]/(X^m-1),\quad \Phi=\sum_{h=0}^{m-1}X^h,\quad
 \Delta=1-X,\quad T=1+X+X^2=3-(2+X)\Delta.
```

The star means $X\mapsto X^{-1}$, and the maximum norm on R is on **coefficients**. Use $R_{\mathbf Q}=R\otimes\mathbf Q$. For the moment suppose only that m is odd, $m>3$, and $A\in R$ has all coefficients $1$ or $-1$, with $3\mid A(1)$.

For the asymptotic family we can insist that

```math
A(1)=6j-3,\qquad |A(\rho)|\ge A(1)\quad(\rho^m=1).             \tag{2}
```

Here is the uniformity argument. By [Balister, Bollobás, Morris, Sahasrabudhe and Tiba](https://annals.math.princeton.edu/2020/192-3/p06), for every sufficiently large m there is a Littlewood polynomial P of degree $m-1$ with

```math
\delta\sqrt m\le |P(z)|\le C\sqrt m\qquad(|z|=1)
```

for absolute positive constants, absorbing the change from $m-1$ to m. Change its overall sign to make $P(1)>0$, and take $c_0\le\delta/12$. The number $k=(P(1)-(6j-3))/2$ is a nonnegative integer of size $O(\sqrt m)$, since m is odd. Flip k of its positive coefficients. They can be chosen so that every nonconstant m-th Fourier coefficient changes by $o(\sqrt m)$.

Indeed select the k indices uniformly without replacement among the $h=(m+P(1))/2$ positive positions. At a nontrivial m-th root the expected change is $-kP(\rho)/h=O(1)$. For either real or imaginary part, exposing the k locations successively gives a martingale of conditional expectations with differences bounded by 4: two choices at one stage can be coupled by transposing them in the remaining random ordering, changing at most one summand in the selected set. A centered variable of absolute value at most 4 has exponential moment at argument u bounded by $\cosh(4u)\le e^{8u^2}$ by convexity, also conditionally. Iteration and the exponential tail bound give deviation probability at most $2e^{-s^2/(32k)}$ at threshold s for each part when k is positive. Take $s=\sqrt{100k\log m}$ and sum over the two parts and the roots. Thus a choice exists with the required error, uniformly in j. This proves (2) since the prescribed mean is at most $\delta\sqrt m/2$. No simultaneous choice of the flipped set for different j is needed.

### 3. A row constraint with eight slots

Index the eight columns and rows by the three-bit binary words, written as the integers 0 through 7. Addition of indices is bitwise XOR, denoted $\oplus$, and the dot product is binary. The following are complementary row spaces over $R_{\mathbf Q}$, using the ordinary real inner product on all coefficient positions:

```math
\begin{aligned}
 U&=\{(Au,\Delta u,Tu,d,e,f,0,0):u,d,e,f\in R_{\mathbf Q}\},\\
 V&=\{(a,b,c,0,0,0,d,e): A^*a+\Delta^*b+T^*c=0\}.
 \end{aligned}                                                    \tag{3}
```

For example, testing against every shift of the first generator is exactly the starred identity. The two spaces have rank four at each complex m-th root, since $\Delta,T$ have no common zero. In U the last two active expressions $\Delta u,Tu$ in the constrained triple, if integral, force $3u\in R$ and all coefficients of u congruent modulo the integers. Conversely $3\mid A(1)$ makes every such u admissible. Thus the parameter of an integral triple runs through

```math
R+\mathbf Z\,\Phi/3 .                  \tag{4}
```

**The easy syzygies.** All integral triples in V are generated by shifts of three triples of width one. To see this choose B with coefficients $B_h\in\{-1,0,1\}$ solving

```math
B_h-B_{h+1}\equiv (A^*)_h\bmod 3
```

around the cycle, possible since $3\mid A(1)$. Put

```math
C=(A^*-\Delta^* B)/3,\qquad D=B+(2+X^{-1})C.
```

Then $A^*=\Delta^*D+T^*C$. Both C and D have width at most one. In fact $C_h=1$ requires $B_h=-1,\ B_{h+1}=1$, so $C_{h+1}=0$ or $-1$, giving $D_h=1+C_{h+1}$; the negative case reverses signs. If $C_h=0$ and $C_{h+1}\ne0$ then $B_h=0$: the next B is an endpoint and its difference from $B_h$ has absolute value one. The remaining case is immediate. The triples are

```math
(1,-D,-C),\qquad (0,T^*,-\Delta^*),
                             \qquad (0,\Phi,0).                   \tag{5}
```

After using the first, solve $\Delta^* b+T^* c=0$. This says $b-(2+X^{-1})c$ is constant modulo three, so write it as $k\Phi+3w$. Then $c=-\Delta^*w$, $b=k\Phi+T^*w$, proving generation over the integers.

### 4. The exact integral transform

The group for the eight slots consists of the 128 signed matrices

```math
\mathcal P=\{\pm W_{s,t}\},\qquad W_{s,t}e_j=(-1)^{t\cdot j}e_{s\oplus j}.
```

Indeed $W_{s,t}W_{a,b}=(-1)^{t\cdot a}W_{s\oplus a,t\oplus b}$. Put $\Gamma=\mathcal P\times C_m$, with central element $\iota=(-I,1)$, using multiplicative notation for $C_m=\langle X\rangle$. An odd function on $\Gamma$, negated by $\iota$, is recorded as $64m$ numbers $F_{s,t}(h)=f(W_{s,t},X^h)$. Form the matrix

```math
M=\sum_{s,t} F_{s,t} W_{s,t},\qquad
 M_{s\oplus j,j}=\sum_t(-1)^{t\cdot j} F_{s,t},\qquad
 F_{s,t}=\frac18\sum_j(-1)^{t\cdot j}M_{s\oplus j,j},             \tag{6}
```

where $F_{s,t}$ is the polynomial with those coefficients. This is a similarity of Euclidean spaces up to the factor $\sqrt8$, by Walsh orthogonality. Left translation of f acts by left matrix multiplication and cycle shift; its rational linear span uses every left matrix over $R_{\mathbf Q}$, since the 64 unsigned representatives form a basis. Similarly right translation acts on the right, possibly by the inverse depending on convention. Write $\Lambda_U,\Lambda_V$ for the integer F with **every row of M** in U or V, respectively. They are saturated orthogonal complements, both of rank $32m$.

**Integral gluing lemma.** For either space, F is integral if and only if $M=4N$ for an integral matrix N and

```math
\sum_j N_{s\oplus j,j}\equiv0\bmod 2
                      \quad\text{for every }s.                     \tag{7}
```

These are coefficientwise congruences in R, with no prime inverted.

Only divisibility by four needs proof, by (6). Suppose F is integral. On each diagonal of displacement s, all eight M entries are congruent modulo two by (6). At least one column is zero, so they are all even. Put $m_j=M_{s\oplus j,j}/2\bmod2$, fixing s for now. By inversion in (6) the total of the $m_j$'s and each bit sum $\sum_{j:\mathrm{bit}_a(j)=1}m_j$ vanish over the binary coefficient ring: for the latter subtract the inversion formula for the a-th bit character from that for the trivial character, before reducing. In U the high and middle bit sums give $m_4=m_5,\ m_2=m_3$, since columns 6 and 7 are zero. In V they give $m_6=m_7,\ m_2=0$, since columns 3,4,5 are zero. In both cases $m_0=m_1$ by the total sum.

For U write $v_i=3u_i/2$ for the parameter of row i after division by two and multiplication by three. It is integral by (4). Modulo two $A=\Phi$, so $m_0=m_1$ for all s gives

```math
\Phi v_s=\Delta v_{s\oplus1}.
```

Evaluating at 1 gives $v_s(1)=0$, since m is odd. Thus each $v_s$ is annihilated by $\Delta$, hence is a constant coefficient vector, and again by oddness it is zero modulo two. This kills $m_0,m_1,m_2$; the bit sums kill the rest.

For V write $v_i=M_{i,0}/2\bmod2$. Then $M_{i,1}/2$ reduces to $v_{i\oplus1}$, and column 2 after halving vanishes modulo two. The starred equation gives $\Phi v_i=\Delta^*v_{i\oplus1}$ modulo two. The identical argument kills every $v_i$, and the low bit sum kills $m_7$, hence also $m_6$. This proves the lemma.

**Exact widths.** In (7) a triple in one row, with all other triples zero, places its three entries on different diagonals. At each displacement and coefficient fill **one free column** with 0 or 1 to make the sum even. A triple of width h therefore lifts to F of width at most $\lceil h/2\rceil$, since the extra unit is needed only on odd entries. If all triples are zero, the remaining free entries on each diagonal at each coefficient form the even-sum lattice on two or three slots. It is generated by $e_i\pm e_j$ for distinct free slots: move everything to one slot by differences, then use a sum and a difference to make twice its unit vector. These also lift at width one.

Consequently (5) proves $J(\Lambda_V)=1$. On the other side,

```math
J(\Lambda_U)
  =\min_{w\in R+\Phi/3}
       \left\lceil\frac12
          \max\{\|Aw\|_\infty,\|\Delta w\|_\infty,\|Tw\|_\infty\}
       \right\rceil .                                             \tag{8}
```

In fact the triples in a row of N are given by (4). Those for integral u are generated by shifts of the triple at 1, of width one. One more lift in the specified coset in each row suffices. Conversely the coset occurs by (7); any generating family must project nontrivially in at least one row modulo the integral parameters, so after optional negation it exhibits a w in that coset. Every entry of N has width at most twice that of F by (6). This proves the equality.

Under (2) every such w has Euclidean norm at least $\sqrt m/3$. Parseval gives $\|Aw\|_\infty\ge\|Aw\|_2/\sqrt m\ge A(1)/3$. Equality in the maximum in (8) occurs at $w=\Phi/3$, since $\Delta w=0,\ Tw=\Phi$. Therefore

```math
J(\Lambda_U)=\lceil A(1)/6\rceil=j,
                         \qquad J(\Lambda_V)=1 .                  \tag{9}
```

### 5. Two actual sign tables

The lattices alone are not sufficient for an ordinary realization. We require a **single** odd sign function for each space whose left translates span that space over the rationals, and for which all oriented columns stay distinct. Here are the signs in the coordinates (6). At each pair $(s,h)$, place precisely one pulse $+1$ or $-1$ in

```math
(M/8)_{s\oplus j,j}(h)
```

for some j and put zero in the other seven slots. Then all $F_{s,t}(h)$ are signs by (6). Write $P_0=\Phi-2$; this is a sign sequence nonvanishing at every m-th root, since $m>3$.

* For U, place the triple $(A,\Delta,T)$ in row 0 of $M/8$, through displacements 0,1,2. Place $P_0$ at each of the following pairs $(s,j)$:

```math
(4,3),\quad (6,4),\quad(3,5).
```

  At every unfilled pair $(s,h)$ put a positive pulse in column 3.
* For V, place the triples

```math
(\Delta^*,-A^*,0)\ \text{in row 0},\qquad
            (T^*,0,-A^*)\ \text{in row 4}
```

  of $M/8$. The occupied displacements are contained in $\{0,1\}$ and $\{4,6\}$, disjoint. Place $P_0$ at $(3,6),(5,7)$. At every unfilled pair put a positive pulse in column 6.

Here only the nonzero coefficients of a triple are pulses. No placement conflicts occur. At every m-th root the free columns in U have a triangular pivot on rows 7,2,6, in that order: only the first free column receives any filler. In V the analogous rows are 5,2. None of the pivot rows carry triples. The constrained parts in U have rank one, and in V rank two since $A^*$ is nonzero at every m-th root. Thus the row spaces are exactly (3) after specialization at every root. By the factorization of $X^m-1$ over the complex numbers, or scalar extension and dimension, the left translates span the claimed rational spaces. This also proves full independent rank of their sign vectors.

To check the columns, two evaluations on $\Gamma$ agreeing on every left translate must agree on the rational space just found. A single arbitrary free column at one matrix entry and a single cycle coefficient separates distinct displacement or cycle positions by (6). For fixed s and h, an evaluation on an oriented label has coefficients

```math
\epsilon(-1)^{t\cdot j}/8
```

on those entries, with orientation $\epsilon=\pm1$. The entries there can be tested separately for each active j: put a triple in its row with the desired coefficient nonzero, using (3) or the two displayed syzygies and a shift. The other entries in that row have different displacements. For U the active indices are $0,1,2,3,4,5$; for V they are $0,1,2,6,7$. Both include zero and span all three bits. Hence equality forces the same orientation and the same t. This is the full oriented test, not just absence of a literal period of the unsigned rows.

Finally no two of the sign tables under consideration are right translates of one another. Right translations would give a signed coordinate permutation on the left orbit spaces and hence also on their integral orthogonal complements. The ordered pair of widths distinguishes different j, using the complementary width when the space itself has width one. To distinguish the two sides even at $j=1$, note that right multiplication by a signed matrix in $\mathcal P$ and a cycle shift preserves the number of columns that are individually free in the row space. These counts are exactly three and two: the nonzero coefficient polynomials in the constraint for V exclude all three constrained columns from being free, and in U no unit column in the triple can occur since A is invertible over $R_{\mathbf Q}$ and $\Delta,T$ have no common zero. The counts differ.

### 6. One CM field for the entire interval

Choose an odd prime $\eta\ne p$. The group $\Gamma$ is nilpotent, a 2-group times a cyclic group. By [Fehm–Legrand, Theorem 1.1 and §2.3](https://arxiv.org/pdf/2011.07536#page=1) take a Galois extension of the rationals with this group, totally split at $p,\eta,\infty$. In particular it is totally real; no restriction such as $p\nmid 128m$ is required. Adjoin an imaginary quadratic field split at p and ramified at $\eta$, by choosing a negative rational square class locally square at p and of valuation one at $\eta$. This is possible by elementary approximation, also at $p=2$ using $1+8\mathbf Z_2$.

From the resulting direct product with the quadratic group take the quotient

```math
(g,\epsilon)\longmapsto g\,\iota^\epsilon,
                           \qquad \epsilon\in\mathbf Z/2 .
```

In the corresponding Galois field E with group $\Gamma$, complex conjugation and the generator of inertia at $\eta$ both act by $\iota$. In particular E is CM: the central conjugation is nontrivial, and its fixed field is totally real. The prime p is totally split. **One** choice of a prime $\mathfrak p$ of E over p and a principal power $\mathfrak p^a=(\gamma)$ works simultaneously for all sign tables. Its absolute norm is $Q=p^a$; the norm of $\gamma$ is positive since E is CM.

For each such odd sign f use the algebraic integer

```math
\pi_f=\prod_{u\in\Gamma:\ f(u^{-1})=1}u\gamma.
```

Oddness gives $\pi_f\bar\pi_f=Q$. The normalized valuations of its conjugates are given by

```math
2v_{w\mathfrak p}(h\pi_f)-1=f(w^{-1}h),
                      \qquad v_{w\mathfrak p}(Q)=1 .                \tag{10}
```

Indeed only $u=h^{-1}w$ in the defining product can contribute. These are precisely the translate columns in §5. They are all distinct, and multiplying all unnormalized valuations by a positive integer preserves distinctness. Thus each positive power of $\pi_f$ generates E. Conjugacy of equal positive powers from two different tables would force those tables to differ by right translation in (10), already excluded.

Pick the representatives $(W_{s,t},X^h)$ of the conjugate pairs. A relation on the normalized roots must annihilate all rows of (10) restricted to these representatives. Conversely, for such an integral annihilator b, its coordinate sum is even by reducing any sign row modulo two. In the product of the conjugates with multiplicities b, each $w\gamma$ has exponent **exactly** half this sum, by (10) and the defining product. The product is $Q^{\sum b_i/2}$, even when b has negative entries. Thus no root-of-unity correction remains, before or after extension. The arithmetic relation lattices for the sign tables of U and V are respectively $\Lambda_V,\Lambda_U$, in this **reverse** order.

The minimal polynomial of $\pi_f$ is monic integral, of degree $128m=2g$, Q-reciprocal by its paired roots, each of complex modulus $\sqrt Q$. At the chosen prime precisely g roots have valuation zero, the others positive. Thus its middle coefficient has a unique unit term. The [ordinary Honda–Tate criterion, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) gives an ordinary isogeny class of dimension g over $\mathbf F_Q$. Its characteristic polynomial after every finite extension is still irreducible, so the varieties are geometrically simple. An isogeny over the algebraic closure would be defined over some finite extension, contradicting the distinctness across tables. For each of these simple classes $\mathbf Q(\pi_f)=E$ has finite ramification over its maximal real subfield, by the inertia $\langle\iota\rangle$ at $\eta$. Hence [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) gives a principally polarized representative **over the same finite field**. This use of the criterion is about the isogeny class; no self-duality of a preassigned integral endomorphism order is assumed. Together with (9) this proves the theorem.

### 7. An example with twelve marked positions

For an explicit example not depending on the absolute flatness constant, take $m=33$ and make A negative exactly on

```math
0,2,8,9,10,11,14,15,17,21,25,30 .
```

Then $A(1)=9$. Counting ordered differences of these positions gives 12 at zero, 5 at $\pm6,\pm8$, and 4 at every other residue. Hence

```math
A^*A=32+\Phi+4(X^6+X^{-6}+X^8+X^{-8}).
```

In particular $|A(\rho)|^2\ge16$ at every nonconstant frequency. This suffices for §5, but is weaker than (2), so we check (8) directly.

Taking $w=\Phi/3$ gives the upper bound two. If the width were one, some $w\in R+\Phi/3$ would satisfy $\|Aw\|_2^2\le132$. Put $z=w(1)$. By the spectral inequality just proved,

```math
\|Aw\|_2^2\ \ge\ 16\|w\|_2^2+\frac{65}{33}z^2 .
```

Each coefficient u belongs to $1/3+\mathbf Z$, so $(u-1/3)(u+2/3)$ is zero at $1/3,-2/3$ and at least two otherwise. If there is even one exception to those two values, the last lower bound is at least

```math
16(22/3-z/3+2)+\frac{65}{33}z^2>132
```

by completing the square. Otherwise $w=\Phi/3-\mathbf1_S$ for a set S of size s. The displayed autocorrelation, with the four extra shifts contributing nonnegative terms on $\mathbf1_S$, gives

```math
\|3\Phi-A\mathbf1_S\|_2^2
             \ge297-54s+32s+s^2=176+(s-11)^2.
```

Both alternatives contradict width one. Thus $J(\Lambda_U)=2$ and $J(\Lambda_V)=1$ in dimension 2112, realizable in every characteristic by §6. No minimal-dimension claim is intended.
