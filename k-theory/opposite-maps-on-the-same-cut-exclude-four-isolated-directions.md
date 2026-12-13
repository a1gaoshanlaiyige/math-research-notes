# Opposite maps on the same cut exclude four isolated directions

> **导读。** 对应关系原本把一个乘法算子送到远处的反向算子。切向代数的 Gorenstein 性把远处的秩搬回原地：同一对相邻分次上有两个等秩、相互复合为零的映射。于是一个方向的秩最多只占这两层总维数的四分之一。再用一般超平面截面的初等估计，中点以前最多有 47 维，而必要下界为 49。这排除特征 223、厚度 50 的真实推前中恰有四个孤立方向的分支。五个及以上尚未由此排除。研究稿，未经同行评议。

## 1. Local inputs

Consider the first Frobenius test on radical-valued points of smooth commutative formal groups over a finite field, with all pullbacks and a genuine finite flat transfer. Non-invisibility means that the transfer imposes a further condition on tangent maps. For formal Jacobians this is pushforward on relative $K_0$.

**Theorem.** In characteristic 223, with both radicals having zero fiftieth power, a geometric split local component carrying a nonzero crossing cannot have exactly four isolated socle directions in its special fibre.

Here the number of isolated directions is the dimension of the special socle modulo its intersection with the square of the special radical. This theorem does not exclude five or more such directions.

Suppose there are four. We recall the precise inputs over the algebraically closed residue field $k$.

* [G: A forced Gorenstein tangent algebra](a-forced-gorenstein-tangent-algebra.md), (1)–(2).
* [C: A two-periodic complex at the bottom corner](a-two-periodic-complex-at-the-bottom-corner.md), (1), (6) and §5.
* [B: The bottom corner](the-bottom-corner-and-a-nonprincipal-tangent-algebra.md), (2) and (6)–(7), for the local operator calculation also used in [C]. Only that calculation is used, not a large-prime bound or a statement assuming no isolated directions.

The tangent algebra $T$ of the active ideal $V$ is commutative local Gorenstein, with maximal ideal $\mathfrak m$ of embedding dimension four. Write
```math
 A_i=\operatorname{im}(\ker(x^{23-i}|_V)\to T),\quad T=V/V^2,\quad
 H_i=A_i/A_{i+1},\quad h_i=\dim H_i,\qquad t_i=\dim T/A_i .
```
The descending ideals satisfy
```math
 \begin{gathered}
 A_0=T,\quad A_1=A_2=\mathfrak m,\quad
 A_{21}=k t_0^*,\quad A_{22}=0,\quad
 \mathfrak m A_i\subseteq A_{i+1},\\
 h_i=h_{21-i},\qquad t_{11}=\tfrac12\dim T\ge49 .
 \end{gathered}                                                    \tag{1}
```
Here $t_0^*$ denotes the nonzero socle vector called $t_0$ in [C].

Use any linear combination $(c,N)$ of the lowering multipliers and their paired raising operators from [C]. The $c$'s generate $\mathfrak m$ as an ideal, and a general such $c$ satisfies
```math
 \dim\mathfrak m^2/\mathfrak m^3\le5,\qquad
           \dim\mathfrak m^2/(c\mathfrak m+\mathfrak m^3)=1        \tag{2}
```
by [G]. Also $N(\mathfrak m)\subseteq\mathfrak m$ and
```math
 \begin{split}
 N(A_j)&\subseteq A_{j-1}\quad(1\le j\le21),\\
 N(t)u&=N(u)t,\qquad N(tu)\equiv N(t)u\pmod{A_{21}}
                                    \quad(t,u\in\mathfrak m).
 \end{split}                                                       \tag{3}
```
In this note all ranks are over $k$; we do not need a complex to remain exact under any specialization of a coefficient ring.

## 2. Two opposite maps on the same pair of grades

We have
```math
                          A_j A_{22-j}=0 .                         \tag{4}
```
Indeed [C, (1)] identifies $T$ with the active socle by a $Q$-linear isomorphism $\psi$, where $Q$ is the special endomorphism algebra of $V$, with $Qx=V,\ V^2=xV$. Now $\psi(A_{22-j})\subseteq V^{24-j}=x^{23-j}V$. Represent an element of $A_j$ by $P x$ killed by $x^{23-j}$, $P\in Q$. For $v=P'x\in V$ with $P'\in Q$,
```math
              P(x^{23-j}v)=x^{22-j}v\,P x=P'(x^{23-j}P x)=0
                     \qquad(1\le j\le21),
```
by special linearity. Thus $P$ annihilates $\psi(A_{22-j})$, proving (4); the endpoints are immediate.

Use a perfect multiplication pairing on $T$, from any linear functional nonzero on its socle. By (1) and (4), $A_{22-j}$ is the exact orthogonal complement of $A_j$. Thus $H_j$ and $H_{21-j}$ are perfectly paired, and multiplication by $c$ from $H_i$ to $H_{i+1}$ is transpose to multiplication from $H_{20-i}$ to $H_{21-i}$.

On the other hand [B, (6)] identifies the latter map, by fixed isomorphisms at both ends, with $N:H_{i+1}\to H_i$. In detail, in the ascending indexing of [B] set $j=23-(i+1)$; the source of its $N$ is $G_j=H_{i+1}$, and that of its $c$ is $G_{25-j}=H_{20-i}$. This identification works for linear combinations because [B, (2)] is independent of the direction. Consequently the two maps
```math
                 H_i\xrightarrow{\ c\ }H_{i+1}
                     \xrightarrow{\ N\ }H_i
```
have the **same** rank $r_i$.

Moreover both compositions vanish for $1\le i\le 19$. For $u\in A_i$ and $v\in A_{i+1}$,
```math
      N(cu)\equiv N(c)u\pmod{A_{21}},\qquad cN(v)=N(c)v .
```
Since $N(c)\in\mathfrak m$, these lie in $A_{i+1}$ and $A_{i+2}$, respectively. This conclusion uses (3) on a single pair of grades, not the vanishing of ungraded compositions. We obtain
```math
                 2r_i\le\min(h_i,h_{i+1}),\qquad
                 4r_i\le t_{i+2}-t_i .                            \tag{5}
```

## 3. An elementary hyperplane bound

Let $D$ be any quotient of $T$ by a proper ideal. Put $s=\dim\mathfrak m_D/\mathfrak m_D^2$, $n=\dim D/cD$ for general $c$. We claim
```math
          n\ge5\quad\Longrightarrow\quad
                       \dim D\ge\binom{n-1}{2}+2.                 \tag{6}
```
The cases $s=0,1$ have $n=1$; otherwise $2\le s\le4$. Write $B=\operatorname{gr}_{\mathfrak m_D}D$ and $y$ for the linear term of $c$. The degree-two part of $B/yB$ has dimension at most one by (2). In a standard graded commutative algebra with that property every later part also has dimension at most one. Indeed, if the degree-two part is nonzero it is spanned by a square $z^2$, by polarization. Hence $z^2$ times each linear form is a multiple of $z^3$, and induction applies.

The algebra $B/yB$ maps onto the associated graded of $D/cD$. Its degrees zero and one have total dimension $s$, so its degree
```math
                            d=n-s+1\ge2
```
is nonzero. All degrees through $d$ are then nonzero. We check that
```math
                         \dim B_j\ge j+1\quad(0\le j\le d).       \tag{7}
```
There are no characteristic issues: $\mathfrak m^{22}=0$ by (1). In any positive degree $j\le d$, take a nonzero functional on $B_j$ killing $yB_{j-1}$. It is nonzero on some $z^j$ for $z\in B_1$, since these powers span by polarization. The rank of multiplication by $y$ in this degree is maximal by genericity: the $c$'s span the cotangent space. Along $y+t z$ the chosen functional thus extends to a rational family $\lambda_t$ of annihilators regular at $t=0$, by solving with a minor nonzero there. Hence
```math
        \lambda_t(y^a z^{j-a})=(-t)^a\lambda_t(z^j)
                                         \qquad (0\le a\le j).
```
The last factor is not identically zero, so these $j+1$ vectors are linearly independent over $k$. This proves (7). Summing, retaining $s$ in degree one, gives
```math
              \dim D\ge\binom{n-s+3}{2}+s-2
                              \ \ge\ \binom{n-1}{2}+2,
```
as asserted.

## 4. The cuts and the missing rank

Now take $D=T/A_{i+2}$, and choose $c$ generally for all the finitely many cuts. Multiplication by $c$ on $D$ has nullity $n$, and already on $A_i/A_{i+2}$ it has nullity $t_{i+2}-t_i-r_i$. By (5)
```math
                   n\ge\left\lceil\tfrac34(t_{i+2}-t_i)\right\rceil .
                                                                    \tag{8}
```
Because $A_2=\mathfrak m$ we have $\mathfrak m^2\subseteq A_3$ and $t_3\le5$. Combining (6) and (8) gives
```math
 \begin{array}{c|ccccc}
 i&3&3&5&7&9\\ \hline
 t_i\text{ at most}&4&5&12&21&33\\
 t_{i+2}\text{ at most}&12&13&21&33&47 .
 \end{array}                                                       \tag{9}
```
For instance, in each column one can use the largest integer $n$ satisfying $n\le4$ or $\binom{n-1}{2}+2\le t_i+\lfloor4n/3\rfloor$, then add $\lfloor4n/3\rfloor$ to the given bound on $t_i$.

The only possibility not already contradicted by (9) and $t_{11}\ge49$ is
```math
                   t_3=5,\qquad t_5=13 .
```
Then $A_3=\mathfrak m^2$. By (6), $n\le6$ at this cut, so $r_3\ge8-6=2$. By (5) we have $r_3=2$ and $h_3=h_4=4$. But
```math
        \mathfrak m^3\subseteq A_4,\qquad
              \dim A_4/\mathfrak m^3
                    =\dim\mathfrak m^2/\mathfrak m^3-h_3\le1
```
by (2). Formula (3) gives $N(\mathfrak m^3)\subseteq\mathfrak m^3+A_{21}\subseteq A_4$. Thus $N:H_4\to H_3$ has rank at most one, the final contradiction. $\square$
