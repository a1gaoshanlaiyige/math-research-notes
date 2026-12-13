# Opposite parity at the four-step transfer cut

> **导读。** 在最短候选厚度的四步情形，若某个实际乘法块有精确零因子对的结构，它的最长链必须顶到允许的最大长度。证明用同一条流的所有切口：两枚外侧箭头只剩一个共同的标量，乘上两相邻长度的重数和。于是重数必须隔项相等，和奇数高度要求的镜面对称相冲突。研究稿，未经同行评议。

## 1. The conclusion

Use the first Frobenius test on commutative smooth formal groups over a finite field of characteristic $p$, retaining all pullbacks on radical-valued points and one finite flat transfer. The $D$-th powers of the radicals are zero on both sides. Invisibility means that the transfer adds no restriction on tangent maps. For formal Jacobians this is the ordinary transfer on relative $K_0$. Put
```math
 p\ge4096,\qquad W=\lceil\sqrt{12p}\rceil,\qquad
 D=W-2,\qquad \Delta=W^2-12p\le W-4 .
```
The unrestricted threshold is $D$ or $D+1$.

We use the stopping argument in the following papers:

* [R: *Long stationary runs or an exact pair of zero divisors*](long-stationary-runs-or-an-exact-pair-of-zero-divisors.md), §§1–6;
* [C: *A necessary resonance for the shortest level transfer*](a-necessary-resonance-for-the-shortest-level-transfer.md), §§2 and 4;
* [M: *Raising a Jordan line by three*](raising-a-jordan-line-and-the-moving-matrix-minimum.md), §3;
* [L: *A first-order obstruction to short Gorenstein transfers*](a-first-order-obstruction-to-short-gorenstein-transfers.md), §5.

At a stopping order for a non-invisible transfer, [R] gives integers $a,H,r$ with
```math
       p=(a+1)H-r,\quad H+3(a+1)=W,\quad
       12r=\Delta-(W-6(a+1))^2 .
```
Choose the witness on one indecomposable radical ideal $V$ as in [R], with generic special element $x$ and $d=\max\{j:V^j\ne0\}$. In particular $2\le H-d\le 2r$. We sharpen the alternative of [R] at $r=2$, **without any hypothesis on isolated directions**.

**Theorem.** One may take the stopping argument so that at $r=2$ the exact-pair branch of [R, §4] requires
```math
                               d=H-2.                              \tag{1}
```
In particular if $r=2$ and $d<H-2$, the large-multiplicity conclusion of [R, (3)–(4)] is necessary. In that case none of the pairs in [R, (8)] can act invertibly.

Here and below a stopping argument includes the leading relations with valid lifts specified in the proof. We do not discard a term solely because one of its chain lengths is absent. We do not assert that either remaining possibility is realized by a finite flat algebra.

## 2. Two degrees of an infinitesimal multiplication

Work in the split local situation of [R] over an algebraically closed field $k$. Write $A\to B$ for the finite free map with radicals $\mathfrak n,I$, $B_0=B/\mathfrak n B$, and $\mathfrak b=\operatorname{rad}B_0=V\oplus V'$ with $VV'=0$. Put $S=\operatorname{ann}_{B_0}\mathfrak b,\ S_V=S\cap V,\ Q=\operatorname{End}_{B_0}(V)$. At the order $l=3a+2$, use the enlarged switch
```math
        m_{\hat x}=\mathcal R T,\quad Y=T\mathcal R,\quad J=Y_0,\quad
        \mathcal R_0:F_0\twoheadrightarrow\mathfrak b,\quad
        \ker J=\mathcal R_0^{-1}S,\quad \mathcal R_0J=x\mathcal R_0 .
```
As usual $\hat x$ lifts $x$. Number positions from the bottom 0. Non-top vectors shift up by one. Top vectors of length $j$ jump to position $u$ of length $i$ by a matrix $q_{ij,u}$ over $\mathfrak n$, where $0\le u<\min(i,j)$. Let
```math
 Z_{ij}=(Y^{H-1})_{\text{top }i,\text{bottom }j},
       \qquad U_i=-\sum_{j<H-i}q_{ij,0} Z_{ji}.
```
Each $U_i$ has order at least three.

Suppose $r=2,\ d\le H-3$, and some pair of [R, (8)] acts invertibly. By [R, §§3–4] the algebra $Q$ is local with residue field $k$, and
```math
 \begin{gathered}
  Qx=V,\quad V^2=xV,\quad S_V=\ker(x|_V)\subseteq V^2,\\
  h_j=h_{H-j},\qquad h_2=h_{H-2}=0,
 \end{gathered}                                                     \tag{2}
```
where $h_j$ counts the chains of length $j$ on $V$ for multiplication by $x$. Put $\mathcal T=V/V^2$, filtered by $\mathcal T_j$, the image of $\ker(x^j|_V)$. The length-$j$ multiplicity space of $J$ for $j\ge3$ is exactly
```math
 M_j=\mathcal T_j/\mathcal T_{j-1}\ \xrightarrow[\ \sim\ ]{\eta_j}\
 C_j=(S_V\cap V^j)/(S_V\cap V^{j+1}),\qquad [w]\mapsto [x^{j-1}w].
```
These identifications respect $Q$. Length 2 has zero active part and can have external vectors. Length 1 need not be controlled here.

There is a distinguished isomorphism $\psi:\mathcal T\to S_V$ given by multiplication by an element of $\mathfrak b$, namely $z_\mu$ for a type I direction $\mu$ in the invertible pair of [R, §4]. It commutes with $Q$, and
```math
                     \psi(\mathcal T_j)=S_V\cap V^{H-j}.           \tag{3}
```
In fact if $x^jw=0,\ j\le d$, then the first-order value of $\hat x^{H-1}\tilde w$ in that direction is in $V^{H-j}$: first divide $\hat x^j\tilde w$ by the infinitesimal parameter and then multiply by $x^{H-1-j}$. The coefficient after division is radical by augmentation. Equality follows by (2) and dimensions.

Now take any type II direction $\delta$ of [C, §2] supplied by an entry of a stationary $U_i,\ i\ge2$. Thus
```math
          \delta(b)=\lambda(m'\beta b)\quad (b\in\mathfrak n),
      \qquad m'\in\mathfrak n^{l-4},\quad \beta=(U_i)_{st},
      \quad\lambda:A\longrightarrow k\text{ linear}.
```
One may also take linear combinations. In this augmented deformation over $k[\epsilon]/\epsilon^2$, the image of $I^H$ is zero. Since $x^{H-2}=0$ by the strict depth assumption, define
```math
        z^-_\delta=\epsilon^{-1}\hat x^{H-2}\in\mathfrak b,
        \qquad \Psi_\delta(w)=z^-_\delta w\in S_V\quad(w\in V).      \tag{4}
```
Division means extracting the coefficient of $\epsilon$ when the special value is zero. The map kills $V^2$ and commutes with $Q$, since $z^-_\delta\mathfrak b^2=0$ and this is multiplication on $V$.

The image of $Q$ on $\mathcal T$ is a commutative local algebra acting regularly there, by [R, §4]. Consequently the $Q$-linear map $\psi^{-1}\Psi_\delta$ is multiplication by a member of that algebra. In particular (3) gives the extra step of depth
```math
             \Psi_\delta(\mathcal T_j)\subseteq S_V\cap V^{H-j},    \tag{5}
```
not merely degree $H-1-j$.

## 3. The two outer jumps

A jump $q_{ij,u}$ has counts $(u,v)$, with $v=H-i-j+u$. We shall use only $v\ge1$ outside the triples. In type II, write an evaluated jump with superscript $\delta$.

**Lemma.** For $i,j\ge2$,
```math
               q_{ij,0}^{\delta}=0\qquad(i+j=H-1).                \tag{6}
```
For $i,j\ge3$ with $i+j=H$, write $B^\delta_{ij}=q^\delta_{ij,1}$. Then
```math
               \eta_i B^\delta_{ij}[w]=[\Psi_\delta(w)] .
                                                                         \tag{7}
```

**Proof.** Start with a length-$j$ bottom vector and write $w$ for its image by $\mathcal R_0$. The active component satisfies $x^jw=0$ since $x^{j-1}w\in S$. The external component contributes zero to $z^-_\delta w$: for $w'\in V'$ extract the first-order coefficient of $\hat x\tilde w'$ and multiply by $x^{H-3}$, giving zero since the coefficient is radical and $d<H-2$.

Let $b\in F_0$ be the total evaluated jump from this chain. Then
```math
    J^{H-1-j} b=0,\qquad
    \mathcal R_0 J^{H-2-j} b=\Psi_\delta(\operatorname{pr}_V w).
                                                                         \tag{8}
```
Indeed $Y^j$ of the lifted bottom becomes $\epsilon b$. After applying $\mathcal R$ this computes $\hat x^j$ times the image of that bottom. Multiplication by $x^{H-2-j}$ gives the second identity. The same calculation places the image in $S$, which implies the first identity by the kernel formula. This works whenever $j\le d$; otherwise there are no inputs.

If $i+j=H-1,\ i\ge3$, the second formula of (8), reduced in degree $i$, gives $\eta_i q_{ij,0}^\delta=0$ by (5). In fact after $i-1$ shifts only top components remain, and longer chains contribute terms in $V^{i+1}$. If $i=2$, the bottom is entirely external. The image of the evaluated jump in $\mathfrak b$ is the first-order product of the special socle top with $x$, up to a vector of $x\mathfrak b$, by [C, §2]. That socle top lies in $V$; the external projection of this product belongs to $S$, because the operator associated to the socle top is $B_0$-linear and $V' x=0$. Hence there is no external bottom coordinate of length 2, by [R, §3]. This proves (6).

If $i+j=H,\ i,j\ge3$, after $i-2$ shifts in (8) only tops remain. The length-$(i-1)$ term is zero by (6). All lengths exceeding $i$ have images of degree at least $i+1$, so the degree-$i$ component is exactly (7). $\square$

For two such directions the composites
```math
                  B^{\delta'}_{ij} B^\delta_{ji}:M_i\to M_i,
                         \qquad j=H-i,
                                                                         \tag{9}
```
are induced by **one member of $Q$** as $i$ ranges from 3 to $H-3$. Indeed write $\Psi_\delta=\psi r_\delta$ on $\mathcal T$ using §2, and lift $r_\delta$ to $Q$. On graded pieces (7) is the same as the type I complementary jump of $\psi$ from [R, (9)], preceded by this lift. That type I jump is $Q$-linear by (3), since $\eta_i$ is $Q$-linear. Its twofold composition in complementary lengths is induced by a common element of $Q$, again by [R, (9)]. This proves the assertion.

## 4. A common coefficient before dualizing

For $3\le i\le H-3,\ j=H-i$, take the actual traces
```math
              P_i=\operatorname{tr}\left(
                      U_i^a q_{ij,1} q_{ji,1}\right)\in A.          \tag{10}
```
Then the vector $(P_i)_i$ belongs to $A\cdot(h_i)_i$, with the integers read in $k$. We give the simultaneous tensor argument because changing a multiplier separately at each length would not give this conclusion.

Apply any $k$-linear functional $\lambda$ to the ordered products of $a$ entries of stationary matrices $U_s$ with two entries of jumps of counts $(1,1)$, leaving **all** their indices independent across slots. For each stationary slot the slices of this tensor lie in the space of tuples
```math
       (\lambda'(mU_s))_{3\le s\le H-3},
               \qquad m\in\mathfrak n^{l-3},
```
taking linear span and arbitrary $\lambda'$. This follows since each other stationary factor has order at least three, and $l=3a+2$. For each jump slot the slices are tuples $B^\delta$ for type II directions, since at least one $U_s$ occurs. By choosing bases extending bases of the respective subspaces, the tensor lies in their tensor product. On every pure tensor the indicated matrix contractions and traces thus give the trace of a common element of $Q$ on all $M_i$, by (9) and [R, (10)]. Since the radical acts nilpotently, the answer is a scalar times $h_i$, including the zero-dimensional cases. Varying $\lambda$ proves the assertion.

We specify the additional relations in the order argument. Work with all formal lengths at each step, as in [R, §6] and [C, §4]. At a candidate order of this kind one may impose any linear combination of the leading terms of (10) whose coefficients annihilate $(h_i)_i$. Here formal trace means a cyclic word, with no projection to an individual entry. The lift is the same combination of the actual full expressions: its evaluation vanishes by (10) and the assertion just proved; it has order at least $l$, homogeneous step weight $aH+H-2=p$, and contains a full $Y^{H-1}$ block in every term. Thus, as in [C, §4], it vanishes on all later shorter slices. This permission includes deletion of an entire (10) with $h_i=0$.

In the same way, a word with a designated stationary cubic may be killed if it has, outside that cubic, a jump of counts $(0,1)$ whose two lengths are at least 2. With the other $l-4$ letters fixed, (6) applied to type II proves the vanishing on the actual input. The full cubic lift guarantees the same shorter-slice property. We use this rule for stationary lengths at least 2. Likewise a stationary cubic at length 2 with arbitrary outside letters may be killed by [R, (10)] since its active quotient is zero. These additions do not change the earlier representative or the adjacent-kernel condition.

## 5. Computing the same flow on every edge

At a surviving order the dual tensor of cyclic strings annihilates adjacent products and the additional relations. It has a nonzero flow $\mathcal F$, independent of the edge $q,q+1$ for $3\le q\le H-3$, by [M, (9)–(11)], with the cap replacement of [L, §5]. We recall the parts of that calculation needed here. Read the last letter $y$, then the reflected first letter $\Omega x_0$, then the $a$ capped triples. Each path has two nonnegative counts, down and up; the totals are two each. Vertices are read in matrix order. Before reflection the two outer letters are
```math
         y:i\leftarrow j,\quad x_0:j\leftarrow g,
       \quad\text{with counts }(u,v),\ (u',v'),\quad v,v'\ge1 .
```
Thus the actual path of $y$ starts at $i$ and ends at $H-j=i-u+v$. The weight on the edge is $[i\le q]-[H-j\le q]$.
Write
```math
              P=u+v',\quad Q'=v+u',\quad
              g=i-P+Q',\qquad 1\le P,Q'\le2 .
```
Whenever $P<i,\ Q'<H-i$, the outer product is nonzero and its factorizations sum to zero, by the adjacent kernel at the wrap. This also holds after grouping the other slots: the triple operations do not depend on the factorization of this outer product. At a crossing all exposed vertices are between $q-1$ and $q+2$. All but at most two triples are stationary, and $a>2$. On a stationarity slot the grouped cap gives the leading cubic of $U_i$ at its vertex $i$, up to the same sign, by [C, §4]. This substitution holds with other letters fixed. These facts justify applying the relations of §4 within the grouped sums.

Since $u\le1$ and $v\ge1$, the last path never decreases. For a crossing we have $i=q$ or $q-1$.

* If $P=Q'=1$, there is only one allowed factorization and the adjacent kernel kills it. Here $i=q$.
* If $P=1,\ Q'=2$, the last path has displacement 1 or 2. At $i=q$ both cross, so the sum is zero. At $i=q-1$ the only crossing has $y$ of counts $(0,2)$ followed by $x_0$ of counts $(0,1)$, with $j=H-q-1\ge2,\ g=q$. It vanishes by (6) and the stationary-slot rule.
* If $P=2,\ Q'=1$, the only crossing is $i=q$ with $y$ of counts $(0,1)$, and $j=H-q-1\ge2$. The same rule applies.

Only $P=Q'=2$ remains. All triples are stationary at $g=i$; if $i=2$ the stationary-slot rule kills the term. For $3\le i\le H-3$ the outer product is nonzero and its four factorizations are
```math
 \begin{array}{c|cccc}
       y &(0,1)&(1,2)&(0,2)&(1,1)\\
       x_0 &(1,2)&(0,1)&(0,2)&(1,1).
 \end{array}                                                        \tag{11}
```
At $i=q$ the first three cross and therefore contribute the negative of the fourth. At $i=q-1$ only the third crosses; replace it by the negative of the other three. Here the first two vanish by (6), since their common intermediate length is $H-i-1\ge2$. This leaves again the negative of the fourth.

The last column, summed over the capped slots, is precisely the pairing with the leading cyclic expression (10), up to a common sign. By §4 these pairings as a vector are proportional to $(h_i)_i$. At $i=2$ set the pairing to zero in accord with $h_2=0$. Hence for a single $\kappa\in k$
```math
              0\ne\mathcal F=\kappa(h_q+h_{q-1})
                      \qquad(3\le q\le H-3).                     \tag{12}
```
In particular $h_3\ne0$ in $k$, and subtraction shows $h_i=0$ in $k$ at every even index from 2 to $H-3$. But $H$ is odd since $(a+1)H=p+2$. Thus $H-3$ is even and $h_{H-3}=h_3$ by (2), a contradiction. This proves (1).

The strict depth in this argument is essential to (4). At $d=H-2$ the power $\hat x^{H-2}$ has a nonzero special value. Its multiplication on lifted radical vectors can still give first-order socle values, but they need not arise by multiplication by a special radical element. We have not imposed (5) at that boundary.
