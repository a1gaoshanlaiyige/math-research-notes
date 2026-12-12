# A colored circle for arbitrary Jordan lengths

> **导读**　不再把允许的块长和它的反射伙伴捆在一起。固定块长表以后，任意尺寸、任意系数环上的第一层 Witt 迹问题，等价于一张有限的圆排列线性方程表。一个标记有两条方向相反的禁令：向后不能留太多空位，向前把一段任意填满再求和必须给零。块长和它的补数正好分管这两条禁令。判别不需要先计算分辨或寻找环。
>
> 对相邻的两个长度，上一文的四边形能沿一条对角线切成两个三角形，分别接收两种标记。这给出完整闭式；有时两种长度单独都不够，混用却能整整提早一层。本文是未经同行评议的研究稿。

## 1. The question and an exact case

Let $p$ be an odd prime, $2\le H<p$, and let $C\subseteq\{1,\dots,H-1\}$ be nonempty. Over a field $k$ of characteristic $p$ allow arbitrary commutative local Artin $k$-algebras with residue $k$ and radical $\mathfrak n$. Let $\lambda_C$ be the least $l$ admitting any size square matrix with

```math
X^H=0,\qquad \mathfrak n^{l+1}=0,\qquad
 S(X)=\frac{\operatorname{tr}(X^p)-(\operatorname{tr}X)^p}{p}\ne0 ,
```

and with Jordan lengths modulo $\mathfrak n$ in $C$. The polynomial is formed over the integers before reduction.

Set $h=\max C,\ d=H-\min C,\ A=\lfloor(p-1)/h\rfloor,\ B=\lfloor(p-1)/d\rfloor$. Then

```math
\min(p,A+B+1)\ \le\ \lambda_C\ \le\ p .                 \tag{1}
```

We give a finite exact criterion for every $C$ and prove:

**Theorem A.** If $C=\{h-1,h\}$, then

```math
\boxed{\displaystyle
        \lambda_C=\min\left(p,1+\left\lfloor\frac{p-1}{h}\right\rfloor+
                          \left\lfloor\frac{p-1}{H-h+1}\right\rfloor\right).}
                                                                    \tag{2}
```

For $s=A+B+1<p$, one can take $\min(s,2A+1)$ blocks of length $h$ and $\min(s,2B+1)$ blocks of length $h-1$, over the prime field.

For $p=29,H=13$, each of the lengths 7 and 8 alone gives depth 9, by [U: *One Jordan length and two unequal nilpotence bounds*](one-jordan-length-and-two-unequal-nilpotence-bounds.md). The pair gives depth 8. More generally take $h=\lfloor p/4\rfloor+1,\ d=\lfloor p/5\rfloor+1,\ H=h+d-1$. For primes $p\ge29$ the right side of (2) is 8, whereas both individual depths are at least 9. Mixed lengths can help even when both are on the same side of the midpoint, as they are in this family for all sufficiently large primes.

The method of [U] will also give (1). In particular the same lower bound applies regardless of how many lengths are present. If some adjacent pair in $C$ already reaches it by (2), it is exact for $C$. We do not assert this happens for all sets.

## 2. The colored-circle criterion

Use the algebra

```math
{\cal A}=k\langle a,(v_i)_{i\in C}\rangle/
      \left(v_i a^i,\ b^{H-i}v_i\ \middle|\ i\in C\right),
       \qquad v=\sum_{i\in C}v_i,\qquad b=a+v .
```

Give every letter length one, write $J=(v_i:i\in C)$, and take the vector space quotient by the linear span of commutators. Let $Z$ sum one representative of each mixed necklace in $a,v$ of length $p$, expanding the $v$'s in colors.

**Theorem B.** For $1\le l<p$,

```math
\lambda_C\le l
   \quad\Longleftrightarrow\quad
         Z\ne0\ \text{modulo }[{\cal A},{\cal A}]+J^{l+1}.       \tag{3}
```

More precisely, suppose a functional detecting it on this quotient vanishes on all necklaces with more than $n_i$ marks of any color $i$, with $1\le n_i\le l$. Then $n_i$ blocks of each respective length suffice. Thus one can always use at most $l$ per length, independently of $k$.

Here is a direct finite computation of (3). The unknowns are one scalar per cyclic list

```math
((i_1,t_1),\ldots,(i_j,t_j)),\quad
    1\le j\le l,\quad i_r\in C,\quad
              1\le t_r\le i_r,\quad \sum t_r=p .                \tag{4}
```

A pair is a mark of color $i_r$ followed by $t_r-1$ blank sites. Give zero to all lists violating a bound. With any designated mark of color $i$, keep it and the sites outside the $H-i$ positions immediately preceding it fixed, and sum over all fillings of those $H-i$ sites by blanks or arbitrary colors. Impose zero on each such sum. Finally require that the sum of the unknowns, once per cyclic list, be one. This is exactly duality in (3): the first set of relations is built into the gap bounds, the second is the stated sum, and the final equation is the evaluation on $Z$, normalized. Every mixed necklace in length $p$ has trivial stabilizer, so each coloring occurs once, not with an extra multiplicity. One can omit the all-blank word, which plays no role. These equations are over $\mathbf F_p$, and have a solution over $k$ exactly when they have one there.

### From a matrix to a functional

As in [U, §2], lift starting vectors and use their iterates up to the final position in each block. For the set of all block indices let $E_i$ be the diagonal projection onto indices of length $i$. Denote by $Q_t$ the matrix of one return to final positions, taking $t$ steps: its row of length $i$ records jumps from a final position into position $i-t$ of that row's block, counted from zero. In particular $E_iQ_t=0$ for $t>i$. Then, with $Q(z)=\sum_{t\ge1}Q_tz^t$,

```math
\begin{split}
 \det(1-zX)&=\det(1-Q(z)),\\
 (1-Q(z))^{-1}&=\sum_{j\ge0}H_jz^j,\qquad
                       H_j E_i=0\quad(j>H-i).                 \tag{5}
 \end{split}
```

The determinant follows by removing the pure shifts, then switching the rectangular factors. For the second identity the columns in $H_j E_i$ are last coordinates of the corresponding starting vectors after $i-1+j$ steps. Conversely these vanishing conditions imply $X^H=0$: on the $H$-th images of the starting vectors all subsequent last coordinates vanish, hence every coordinate vanishes by shifting.

Evaluate a colored list by

```math
\operatorname{tr}(E_{i_1}Q_{t_1}\cdots E_{i_j}Q_{t_j}).
```

This vanishes on lists longer than $l$ and those with too long a gap. On filling a stretch of $H-i$ positions before mark $i$, extend the stretch backwards over the preceding fixed blanks, up to the closest fixed mark. The gap from there to the designated mark has length $u>H-i$. If that mark itself is the closest fixed mark after a full turn, take $u=p$. First sum over all fillings of the entire interior of the gap, giving a factor $H_u E_i=0$. Subtract all terms with marks in the extra positions: fixing the first such mark in cyclic reading order and all earlier sites again gives zero by (5). This proves the stated relations for the trace values.

Their sum once per list is

```math
[z^p]\sum_{j=1}^l
                     \frac{\operatorname{tr} Q(z)^j}{j}=S(X).   \tag{6}
```

Indeed there are $j$ initial marks per list and the integral logarithm comparison through ordinary degree $l<p$ is [U, (5)]. Apply a $k$-linear functional on the coefficient algebra not killing this value to obtain (3).

### From a functional to a matrix

Use $n_i$ labels at vertex $i$ and take generic matrices $Q_t$ of commuting entries, imposing the row zeros in (5), that is, $E_iQ_t=0$ for $t>i$. Give the entries weight $t$. Impose zero on weights greater than $p$, ordinary degrees greater than $l$, and all entries of $H_j E_i$ for $j>H-i$. The resulting finite local algebra and the corresponding companion matrix satisfy (5).

On a weight-$p$ monomial which is a single directed cycle on distinct labeled vertices, read each entry from row to column, with the color of the row and the indicated step length. Give the monomial its list value divided by

```math
\prod_{i\in C}(n_i)_{a_i},
```

where $a_i$ is the number of vertices of color $i$ and the parentheses are falling factorials. Give zero on other monomials. In testing a relation, any outside path fixes a number $f_i$ of distinct vertices of each color, including both endpoints, or a single anchored vertex when the path is empty and the endpoints coincide. For each compatible sequence of internal vertices the count $\prod_i(n_i-f_i)_{a_i-f_i}$ reduces the denominator to $\prod_i(n_i)_{f_i}$, independent of the filling. Omitted terms vanish by the assumed color bounds, total order or gap bounds. The numerator summed over the interior is zero since it contains the required stretch immediately before the target. Thus the functional descends, exactly as in [U, §5]. In (6) labelings cancel the whole denominator and the trace value is nonzero. This proves Theorem B.

## 3. The general lower bound

In the matrix calculation (6) use the polynomial

```math
P(T)=[z^p]\operatorname{tr}\big(
                        Q(z)(1-TQ(z))^{-1}\big).
```

Its degree is at most $l-1$, and its integral from zero to one is $S(X)$. The maximal degrees in $z$ of $Q$ and $Q(1-Q)^{-1}$ are at most $h,d$ respectively, by (5). Expand at zero and at one as in [U, §2]. The polynomial is divisible by $T^A(1-T)^B$, proving the left side of (1). The right side follows from the square-zero scalar perturbations in [U, §5] using any one length.

## 4. Cutting the quadrilateral into two triangles

Take now $C=\{h-1,h\}$, so $d=H-h+1$ and $h,d\ge2$. We may assume $s=A+B+1<p$. Use the two $p$-site spaces of [U, §3] with bases $e_t,f_t$, and the alternating form $W=w\wedge u'$ there (or $u\wedge w'$). Its bidegree is $(2A+1,2B+1)$. It vanishes if $h-1$ consecutive $e$-vertices or $d-1$ consecutive $f$-vertices are missing. Its variation by simultaneous rotation is $u\wedge u'$, divisible by the covector $\sigma$ equal to one on all $2p$ basis vectors.

Set $C_f=\sum f_t\wedge f_{t+1}$. With variables for each position and color form

```math
\begin{split}
 K_t^+ &=(e_t-f_{t+1})\wedge(e_{t+1}-f_{t+1}),\\
 K_t^- &=(e_t-f_{t+1})\wedge(f_{t+1}-f_t),\\
 M &= C_f+\sum_t(X_{t,h}K_t^++X_{t,h-1}K_t^-),\qquad
             G=\langle W,M^s/s!\rangle .
\end{split}                                                      \tag{7}
```

Both triangles are killed by contraction with $\sigma$. So is $C_f$, by telescoping. Hence $G$ is invariant under cyclic rotation, by the variation formula for $W$. Each position enters with total degree at most one: even the product of the two triangles at one position vanishes, since they share the factor $e_t-f_{t+1}$. The value assigned to a colored word is its monomial coefficient, taking the variable of each mark and no variable at blank sites.

When the two variables at each site are identified with $X_t$, one has

```math
K_t^++K_t^-=(e_t-f_{t+1})\wedge(e_{t+1}-f_t),
```

so (7) becomes exactly the polynomial [U, (8)]. Its sum over mixed necklaces after identifying the variables, i.e. the sum of the uncolored monomial coefficients once per mixed orbit, is $A!B!/s!\ne0$ by [U, (9)]. This equals the sum over all colored lists, since no mixed necklace has a nontrivial stabilizer.

Here are the two checks of the colored relations. Read $a$ at a site by setting both variables to zero, $b$ by setting both to one, and $v_i$ by differentiating in $X_{t,i}$. After differentiation both variables at that site can be set **arbitrarily**, since any two triangles there wedge to zero.

* For $v_i a^i$ starting at $t$, set both variables also to zero at $t$. Each interior $e$-vertex in the resulting stretch of $i+1$ zero sites is missing except possibly for the differentiated triangle. For $i=h$ that triangle can restore only $e_{t+1}$ among these; for $i=h-1$ it restores none. Thus at least $h-1$ consecutive $e$-vertices are missing.
* For $b^{H-i}v_i$ ending at $t$, set both variables also to one at $t$. The interior $f$-vertices in the resulting stretch of $H-i+1$ one sites are missing before insertion of the differentiated triangle: the $f$-edges cancel and the joining terms telescope, as in [U, (8)]. For $i=h-1$ the triangle can restore only $f_t$ among these, and for $i=h$ it restores none. At least $d-1$ consecutive $f$-vertices are missing.

Thus both differentiated polynomials vanish identically regardless of all remaining arguments. They give precisely the required relations, including if other marked sites are read by differentiation. Finally every $K^+$ uses at least one $e$-vertex, every $K^-$ at least one $f$-vertex. The bidegree of $W$ therefore gives the two color bounds in Theorem A. Theorem B now proves (2).
