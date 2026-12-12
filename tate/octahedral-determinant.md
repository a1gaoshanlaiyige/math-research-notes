# One determinant detects the fourth-root construction
## Gluing the edges of a tetrahedron and the exact maximum in degrees two modulo four

> **导读**　一般上界只给出二次主项，然而饱和的系数已无余地可供扰动。把四面体相邻面的边粘合后，提升相位只需看一个行列式模八的值。据此得到扩域次数为二模四时的精确极值 $10b^2-b$，适用于前文指定的正密度特征集。本文为研究稿，未经同行评议。

### 1. Result

Use [Three relations](three-relations.md) [T] and [An octahedral fourth root](octahedral-fourth-root.md) [O]. We consider ordinary geometrically simple abelian varieties of dimension $g=24b$ with angle defect three, in fixed characteristic p but over arbitrary finite fields of that characteristic. For the extension of degree t, $J_t$ is the source power needed to generate the rational Tate classes on all powers with the operations of [T, §1].

**Theorem.** For $t\equiv2\bmod4$, all sufficiently large b and every characteristic,

```math
J_t\le 10b^2-b .                          \tag{1}
```

The bound is attained with a principal polarization in every characteristic of the positive-density set of [O, §5], with a threshold independent of the characteristic.

The example reaching (1) has many coefficients right on the boundary of the allowed interval. There is no room to round towards a chosen congruence class. Instead we show that on a regular branch with two equal rows, one determinant equal to four modulo eight suffices for the fourth-root phase. This is a sufficient condition, not a claim of necessity among all possible constructions.

### 2. A lifting test without unused space

Keep the notation $G,\rho,s_j,s,\tau,r,C,E_0,K,\widetilde K$ of [O, §§1–4]. For $d=\sum_{h\in G}d_h h\in\mathbf Z[G]$ put

```math
M=\rho(d),\qquad M'=\rho'(d),\qquad
                \rho'(h)=\det(\rho(h))\,\rho(h).
```

Thus $M=M_++M_-$ and $M'=M_+-M_-$, separating even from odd permutations of the axes. Inversion in the group ring is denoted by $\ast$. The signed sum is $\sum_h (2d_h-b)h$.

**Lemma.** Suppose $b\ge3$, all coefficients of d are in $[0,b]$, at least one strictly inside, and the signed sum is invertible on the three representations of the quotient $S_3$. Suppose also

```math
M=\begin{pmatrix}u'\\u'\\w'\end{pmatrix},\qquad
             \operatorname{rank}_{\mathbf F_2}(M\bmod2)=2,\qquad
                        \det M'\equiv4\bmod8 .                       \tag{2}
```

In the characteristics of (1) giving equality, namely the set of [O, §5], these data, possibly with the last row negated, can be realized as in [O, §6] with a phase of order four. In particular if X is a primitive right kernel of M with absolute coordinates $A\ge B\ge D$ in decreasing order, the resulting $J_t$ is $A+B,\ A,\ (A+B+D)/2$ for t odd, two modulo four, or zero modulo four, respectively. We keep the 24 group slots in the construction before any compression of labels. The calculation [T, (5)–(6)] on those slots still applies if some labels agree up to sign: no distinctness of the absolute coordinates of X, or nonvanishing of each coordinate, was used in the matrix-coefficient calculation.

Modulo two the matrix M is a sum of permutation matrices, so every row and column sum has the same parity. This parity is odd: otherwise the left kernel contains both $(1,1,0)$ and $(1,1,1)$. Hence every entry of $w'$ is odd and X has exactly two odd entries. Put $x=(1,-1,0)^{\mathsf T}$.

**The group-ring calculation.** We claim there is an integral $W\in\mathbf Z[G]$ such that

```math
d^\ast E_0=W(1+s)E_0 .                      \tag{3}
```

Here is a geometric presentation proving this with no denominators. For $V=\{1,s_1,s_2,s_3\}$, the left ideal $\mathbf Z[G]E_0$ is spanned by $v r^j E_0$, $v\in V,\ j=0,1,2$, since $\tau E_0=-E_0$. For each v the three generators sum to zero since $C E_0=0$. By [O, (9)], their image under $\rho$ records the vectors $v r^j x$, with a common nonzero row factor.

Regard V as the four vertices with coordinates $v(1,1,1)^{\mathsf T}/2$. Start with separate oriented edge groups on each triangular face, modulo the oriented boundary of that face. On the face omitting v, send the three edges

```math
v s_{2+j}\longrightarrow v s_{1+j}\quad (j=0,1,2)
```

to $v r^j E_0$, with indices modulo three. This surjects onto the left ideal. Edge displacements are precisely $v r^j x$. The copy of the same edge on the adjacent face, oppositely directed, has label $v s_{3+j}r^j E_0$; adding the two labels gives $v r^j(1+s)E_0$. After these identifications the edge group modulo triangular boundaries injects into the displacement space: choose a reference vertex, express every edge as a difference of two edges from that vertex, and use the linear independence of those three displacements. Now $\rho(d^\ast E_0)=0$ since $M^\mathsf T x=0$. Any expression for $d^\ast E_0$ in the separate face groups must therefore be a sum of the edge identifications. This gives (3).

Put $x'=(1,1,-2)^{\mathsf T}$. Since $\rho'(E_0)x'=3x'$ and $(1+s)x'=-4 e_3$ in the twisted representation, (3) gives

```math
F=(M')^{\mathsf T},\qquad
           \beta=\rho'(W)e_3=-F x'/4\ \in\mathbf Z^3 .              \tag{4}
```

Modulo two, $\operatorname{adj}F=xX^{\mathsf T}$ by the rank condition. Applying the adjugate to (4) proves

```math
X^{\mathsf T}\beta\equiv\det F/4\equiv1
                                    \pmod2 .                          \tag{5}
```

The sum of the entries of $\beta$ has the parity of the augmentation of W. We may make this sum even. Indeed, replacing d by $b\sum_h h-sd$ replaces each coefficient by the complement of a permuted coefficient and multiplies the signed sum by $-s$ on the left. It negates the last row of both M and $M'$, preserving (2) and the right kernel. The new (4) changes $\beta$ by $-F e_3$, which is all ones modulo two since $w'$ is odd. Apply (3) to the changed data if required.

**The arithmetic calculation.** Recall from [O, (6)] the anti-invariant divisor $A_0=E_0 B_0$ on K and the element $u\in\widetilde K^\times$ with

```math
\operatorname{div}_{\widetilde K}u=(1+s)A_0,\qquad
                Su=\pm i u,\qquad Tu=\bar u=u^{-1}.
```

Here S and T are lifts of s and $\tau$; the central involution z negates u. For any group-ring expression on G, a tilde indicates arbitrary termwise lifts to the real double cover. Two choices have the same action on u up to a sign, and lifting a product or multiplying lifts makes no difference up to that sign. Write $u^R=\prod_h h(u)^{R_h}$.

Since W has even augmentation, $y=u^{\widetilde W}$ belongs to K. It has norm one over the real field and divisor $d^\ast A_0$ by (3). To compute its phase, write

```math
Z(Y)=\sum_{h\in G}\tfrac12(1,1,1)\rho(h)Y\,h
```

for an integral column Y with even sum. Then

```math
u^{\widetilde{Z(Y)}}\in\{\pm i^{Y_3}\}.       \tag{6}
```

Indeed the even-sum lattice is generated by $e_1-e_3,e_2-e_3,2e_3$. For the first two vectors the exponents are $C(1+\tau)(s_j-s_3)$, $j=1,2$. In each case, with $S_j$ a lift of $s_j$, the ratio $V_j=S_j(u)/S(u)$ satisfies $V_j T(V_j)=\pm i$: T exchanges the first two axes and $S_2^{-1}S_1$ is a lift of s. The C factor cubes the result. For $2e_3$ the exponent is $C(1+\tau)(1+s_3-s_1-s_2)$. The element $u S(u)/(S_1(u)S_2(u))$ is taken to its inverse up to a sign by T, so the result is a sign. This proves (6).

Now $Z(X)W=Z(\rho(W)^\mathsf T X)$ by coefficient comparison. The third coordinate of the new column is odd by (4)–(5), since the two representations coincide modulo two. Hence $y^{Z(X)}=\pm i$. Complete the construction exactly on the fixed prime set of [O, §5]: write

```math
\mathfrak P-\bar{\mathfrak P}=A_0+\operatorname{div}v_0,\qquad
         v_0\bar v_0=1,\qquad D_*=\bar\pi^b y\,v_0^{d^\ast}
```

for the indicated prime over p and Gaussian prime below it. We have $D_*\bar D_*=p^b$, the prescribed exponents $d_h$, and $D_*^{Z(X)}=\pm i$, because $Z(X)d^\ast=0$ and $Z(X)$ has augmentation zero. Use [Two relations, §5](two-relations.md) with sufficiently large field exponents one modulo four; p splits so the even-b condition is automatic. The signed sum has rank two on the natural block and is invertible on every other simple component, by (2) and the quotient assumption; see [The exact quadratic laws, §2](three-relations-exact.md). Thus the defect is three and [T, (6)] gives the phase order and widths in the lemma.

### 3. The half-integer loss

At $t\equiv2\bmod4$, the only cases approaching $10b^2$ in [T] have type II with $k\|L\|_\infty=1$, binary rank two with odd row sums, and original phase order four. Here k is the gcd of the two-rowed minors and L a primitive left kernel. For clarity, if the phase has disappeared the eventual geometric maximum is $9b^2-3b-4$ by [The exact quadratic laws](three-relations-exact.md). Otherwise, on type II the residual phase has order two and the primitive right kernel has two odd coordinates, so $J_t$ is its largest absolute coordinate. For $k\|L\|_\infty\ge2$, [T, (8)–(9)] bounds it by $9b^2$. At product one, even row sums would force all three coordinates odd. Type I and the remaining branches have a strict quadratic gap by [T, §7] and the removal of the order-four phase down to at most two.

The left kernel therefore has two nonzero entries equal to signs. After row signs and permutations M has rows $u',u',w'$ as in (2), though we impose **no** determinant congruence for this upper bound. In particular $w'$ is odd entrywise. The column $u'\times w'$ is primitive. To bound any one minor, arrange the relevant columns first and second with $r_0=|w'_1|\le t_0=|w'_2|$. For the geometric inequalities a column permutation is harmless: it preserves or exchanges the cyclic and anticyclic families.

Write the two projections as follows, by rows:

```math
M_+=(a,b',c),\qquad M_-=(B',A,C').
```

Thus after swapping the first two rows in the second projection both use the cyclic triples. Put $N=2b$. In each triple

```math
(a_i,b'_{i+1},c_{i+2}),\qquad
            (A_i,B'_{i+1},C'_{i+2})
```

the three entries have common parity and any two absolute values sum to at most N, by [The exact quadratic laws, §2](three-relations-exact.md). As $c_i+C'_i=w'_i$ is odd, corresponding entries in the two families have opposite parity. Put

```math
P=(a_1+A_1)/2,\quad R=(b'_1+B'_1)/2,\quad
 H=(a_2+A_2)/2,\quad K_*=(b'_2+B'_2)/2 .
```

All four are strict half-integers. By equality of the first two rows of M,
$u'_1=P+R,\ u'_2=H+K_*$. Averaging the pair constraints gives

```math
|P|+|K_*|\le N,\qquad |R|\le N-t_0/2,\qquad
                       |H|\le N-r_0/2 .
```

In the minor, $P,K_*$ have weights $t_0,r_0$, respectively. Even at the best endpoint one cannot set $K_*=0$. Therefore

```math
\begin{aligned}
 |u'_1w'_2-u'_2w'_1|
     &\le 2Nt_0-t_0^2/2+Nr_0-r_0^2/2-(t_0-r_0)/2\\
     &=\tfrac52N^2-\tfrac12N-
                 \tfrac12\{\delta(\delta-1)+\eta(\eta-1)\},
\end{aligned}
```

where $\delta=2N-t_0,\ \eta=r_0-N$ are integers. This proves (1).

### 4. A sharp box example

Set $h=1$ for even b and $h=-4$ for odd b. Take

```math
M_+=\begin{pmatrix}
 2b&1-b&1\\ 1&0&h\\ b+1&2b-1&0
 \end{pmatrix},\qquad
 M_-=\begin{pmatrix}
 0&-1&h-1\\ 2b-1&-b&0\\ b&2b&1
 \end{pmatrix}.
```

For explicit coefficients take the triples in the order of §3, including the preliminary swap on the second matrix. For each triple give the coefficients on the signs $+++,+--,-+-,--+$ in the order of the three entries of the triple. This is just a permutation of the four sign representatives. The last entry after the vertical line is the sum of the coefficients minus $2b$.

```math
\begin{array}{c|rrrr|r}
 & +++ & +-- & -+- & --+ & \text{centered sum}\\ \hline
 +,1& b& b&0&0&0\\
 +,2& (b+h+1)/2&0&(b+h-1)/2&b&h\\
 +,3& b&0&0&b-1&-1\\ \hline
 -,1& b&b&0&1&1\\
 -,2& (b+h-1)/2&0&(b+h-1)/2&b&h-1\\
 -,3& b&0&0&b&0
\end{array}
```

These coefficients are integral in $[0,b]$ for all $b\ge5$, and some are strict. The two totals of centered sums are $h-1,h$, neither equal nor opposite. The squared moduli of the two nontrivial cyclic Fourier coefficients differ by $4h-2$, nonzero, so the whole permutation quotient is invertible by [The exact quadratic laws, §2](three-relations-exact.md). Also

```math
\det(M_+-M_-)=-4(b-h)\equiv4\bmod8 .
```

The repeated row of M is $(2b,-b,h)$, the remaining one $(2b+1,4b-1,1)$. Their cross product is

```math
(-b-(4b-1)h,\ (2b+1)h-2b,\ 10b^2-b)^{\mathsf T}.
```

It is primitive: for even b the second entry is one; for odd b the first two are $15b-4,-10b-4$, whose gcd divides 20 and is prime to 10. In both cases M has binary rank two. The last coordinate dominates for $b\ge5$. The lemma now gives equality in (1). The construction itself works for $b\ge5$; only the reduction to the competing branches in the upper bound requires the unspecified eventual threshold.
