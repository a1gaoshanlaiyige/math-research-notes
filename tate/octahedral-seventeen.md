# Seventeen with a missing square
## Rigidity within half a linear term of the odd-degree maximum

> **导读**　奇次扩域的大值区间并不连续。离上界最近的一段里，矩阵的二十四个系数都被迫确定，只留下一个整数 $c$。极值从 $17b^2-4b$ 再减去一个平方。对前文的特征集，余差至多是对数平方；若干剩余类上给出等号。本文为研究稿，未经同行评议。

### 1. The statement

Let $J_t$ be the source power of [Three relations](three-relations.md) [T], for ordinary geometrically simple abelian varieties with angle defect three. Thus we generate rational Tate classes on all powers over a degree-t extension, allowing linear combinations, cup products, pullbacks and pushforwards along homomorphisms, with unrestricted intermediate powers. Fix the characteristic p but not the size of the field. Put $g=24b$ and restrict t to be **odd**.

The term after the main term $17b^2$ is not found by simply rounding the continuous optimum. Near the optimum a common divisor would leave only a tiny primitive vector. Moving a single unit between two of the constraints avoids this, at a loss of $4b$. Thereafter the only remaining loss is a square.

**Theorem.** In every characteristic and for all sufficiently large b,

```math
J_t\le17b^2-4b-\mathbf 1_{2\mid b}
                            -4\mathbf 1_{b\equiv5\bmod 6}.             \tag{1}
```

If $p\in\mathscr P_0$ of [An octahedral ideal test](octahedral-ideal-test.md) [I], then

```math
\max J_t=17b^2-4b-c_{\min}^2,\qquad
                 0\le c_{\min}^2=O((\log b)^2).                     \tag{2}
```

The minimum is given explicitly below, using the finite ideal test **per field** in [I]. We give no bound on the set of fields to test. In (2) we may require a principal polarization without changing the answer. All constants and thresholds here are independent of p and t.

The set $\mathscr P_0$ contains the positive-density family of [An octahedral fourth root](octahedral-fourth-root.md). For any p in $\mathscr P_0$, the upper bound (1) is attained, in particular, on each of these progressions or unions of progressions:

```math
\begin{array}{c|c}
 \text{condition}&\text{signed choice of }c\\ \hline
 b\equiv2\bmod4 &-1\\
 b\equiv0\bmod4,\quad5\nmid 2b-1 &1\\
 b\equiv1\bmod4,\quad b\not\equiv 2\bmod3 &0\\
 b\equiv 11\bmod12 &-2 .
\end{array}                                                         \tag{3}
```

These are sufficient cases, not an assertion that the bound fails elsewhere.

Here is the minimum in (2). Take all integers c satisfying

```math
c^2\le b/2,\qquad z=3b+c\text{ odd},\qquad
                            \gcd(3+2c,2b-1)=1.                      \tag{4}
```

For each c use the unique coefficient list d of §4. Retain c if it passes [I, (5)] for some admissible field, labeling and prime over p. Then $c_{\min}$ is the least absolute value of a retained c. The calculation simplifies in one residue class: for $b+c\equiv1\bmod4$ the ideal test is precisely membership in $\mathscr P_0$, with no additional condition. We will prove that this residue class alone supplies the error bound in (2).

### 2. The exact deficiency

We classify **all** values with

```math
J_t\ge17b^2-\tfrac92 b.                    \tag{5}
```

Use the notation of [T, §§4–7]. For large b this forces the regular type II, phase order four and $k\|L\|_\infty=1$. Indeed all other branches have a strict gap in the leading constant: in particular, type I and phases of order at most two are bounded by $10b^2$ or less there. The projected matrix M has rank two modulo two, with odd row and column sums, and the primitive left kernel has exactly two nonzero entries, both signs. After row operations M has rows $u,u,w$, with w odd entrywise. The cross product $u\times w$ is primitive. The number $J_t$ is the sum of its two largest absolute entries.

By row and column permutations and sign changes arrange

```math
\begin{gathered}
       x=u_3\ge0,\qquad z=w_3\ge0,\qquad y=u_2-u_1,\\
                     J_t=x(w_1-w_2)+zy .
 \end{gathered}
```

Indeed, after choosing the last column and the row signs, the two other column signs can make both selected entries nonnegative. These operations correspond to multiplying the group-ring element d on either side by group elements, with a global negation handled by complementing the coefficients in $[0,b]$. Such changes preserve existence of the certificate in [I, (4)] at some prime in the field. For left multiplication see [I, §5]. On replacing d by dh on the right, replace the certificate element v by $h^{-1}v$ in additive notation and the column X by $\rho(h)^{-1}X$; the identity $Z(\rho(h)^{-1}X)=Z(X)h$ gives the same phase.

Split M into its even and odd parts, and as in [One determinant](octahedral-determinant.md) [D, §3] denote the rows by

```math
M_+=(a,b',c'),\qquad M_-=(B',A,C').
```

Each of the families has three cyclic triples
$(a_i,b'_{i+1},c'_{i+2})$ and $(A_i,B'_{i+1},C'_{i+2})$, indices modulo three. Within each triple any two absolute entries sum to at most $N=2b$, and the three entries have the same parity. Corresponding triples in the two families have opposite parities, by the odd entries of w.

Use the strict half-integers

```math
\begin{array}{lll}
 U=(a_3+A_3)/2,& V=(b'_3+B'_3)/2,\\
 P=(a_2+A_2)/2,& Q=-(b'_1+B'_1)/2,\\
 R=w_1/2,& S=-w_2/2 .
\end{array}
```

We have $x=U+V$ and

```math
y=P+Q+(b'_2+B'_2)/2-(a_1+A_1)/2 .
```

Put $r=N-V-R,\ s=N-U-S$. Both are nonnegative integers by the pair inequalities. Also

```math
\begin{aligned}
 P&\le\min(N-V,N-R)=b+r/2-|V-b+r/2|,\\
 Q&\le\min(N-U,N-S)=b+s/2-|U-b+s/2|.
 \end{aligned}
```

The two remaining signed terms of y are at most $N-z/2$ each. Consequently for an integer $\lambda\ge0$, the sum of the four slacks,

```math
\begin{gathered}
   H=|U-b+s/2|+|V-b+r/2|,\qquad
   y=3N-z-D,\qquad D=H+\lambda-(r+s)/2,\\
   d_x=x-N,\qquad c=z-3b,\qquad D\equiv d_x\pmod2 .
 \end{gathered}
```

The parity follows from $x+y$ odd and z odd. Substitution of $w_1-w_2=2(2N-x-r-s)$ gives the exact identity

```math
\boxed{\quad
   17b^2-J_t=c^2+2d_x^2+(2x-z/2)(r+s)+z(H+\lambda).
  \quad}                                                            \tag{6}
```

### 3. Where the one necessary unit goes

First $2x>z$, since otherwise the last case of the bound for $\beta$ in [T, §6] gives $J_t\le (4b)^2$: for normalized $z_0=z/(4b)$ that bound is $z_0+z_0\min(1/2,1-z_0)\le1$. Now all terms in (6) are nonnegative. In particular

```math
x=2b+O(\sqrt b),\quad z=3b+O(\sqrt b),\quad
                              2x-z/2=5b/2+O(\sqrt b).
```

Under (5), $r+s$ cannot exceed one.

If $r+s=0$, then H is a positive integer, so (5)–(6) require $H=1,\ \lambda=0$. Thus $U,V=b\pm1/2$, and $d_x$ is odd by the parity of D. The signs are equal. Hence $R=S$, $P=Q$, and the two remaining terms of y both attain their bounds. This gives $w_1=-w_2,\ u_1=-u_2$. The cross product has two equal entries and a zero. It cannot be primitive and satisfy (5).

Therefore $r+s=1$. Now H is a strict half-integer at least $1/2$; (5)–(6) force $H=1/2,\ \lambda=0$. Swapping and negating the first two columns interchanges $r,s$, so suppose $s=1,\ r=0$. Then $U=b-1/2,\ V=b\pm1/2$. Since $D=0$, we must have $d_x=0,\ V=b+1/2$. Put

```math
m=(z-1)/2,\qquad l=m+1 .
```

All four bounds for y are attained, yielding

```math
\begin{gathered}
 u=(m-3b,3b-l,2b),\qquad w=(2b-1,1-2b,z),\\
 J=J_t=17b^2-4b-c^2,\qquad
                  u\times w=\big((J-z)/2,(J+z)/2,2b-1\big).         \tag{7}
 \end{gathered}
```

The gcd is $\gcd(2b-1,z)=\gcd(2b-1,3+2c)$, since $J=4b(2b-1)+z(6b-z)$ and $2b-1$ is odd. This proves (4).

In particular if b is even, c is odd; if $b\equiv5\bmod6$, the choice $c=0$ is excluded by the prime three and c must be even. This proves (1), since values outside (5) satisfy it automatically for large b.

### 4. The split into coefficient families is forced

Even with M fixed, it matters how it splits: the ideal test depends on **all** coefficients of d. We claim there is only one possibility up to the row swap fixing M. The two parts are

```math
M_+=\begin{pmatrix}
       l-2b&b-1&b\\
       -b&2b-l&b+1\\
       b-1&-b&l
      \end{pmatrix},\qquad
 M_-=\begin{pmatrix}
       -b-1&2b-m&b\\
       m-2b&b&b-1\\
       b&1-b&m
      \end{pmatrix}.                                                 \tag{8}
```

To prove this, parametrize the three triples from the even part by

```math
\begin{array}{ccc}
  l-2b+\epsilon&2b-l-\delta& l+h\\
  b+X_0&b+Y_0&b+Z_0\\
  b+U_0&-b-V_0&-b-W_0 .
 \end{array}
```

The three triples from the odd part must then be

```math
\begin{array}{ccc}
  m-2b+V_0&2b-l-X_0&m-h\\
  b+\delta&b-U_0&b-1-Z_0\\
  b-Y_0&-b-1-\epsilon&-b+1+W_0 .
 \end{array}
```

Apply the pair constraints within each row of these arrays, taking signed sums:

```math
h\le\delta\le U_0\le -V_0\le h,\qquad
 h\le\epsilon\le Y_0-1\le-X_0-1\le h .
```

Thus all are equalities. The second triples give
$\max(h-1,-h-1)\le Z_0\le-h-1$, and the third give
$\max(-h-2,h)\le W_0\le h$. Therefore $-1\le h\le0$, $Z_0=-h-1,\ W_0=h$. The choices $h=0,-1$ give (8) and its row swap (which exchanges the two triple arrays).

In each triple some pair of absolute values sums to $2b$. By [The exact quadratic laws, §2](three-relations-exact.md) [E], the four coefficients are

```math
d_\epsilon=(2b+\mu+\epsilon\cdot T)/4,\qquad
                \epsilon_1\epsilon_2\epsilon_3=1,                    \tag{9}
```

where T is that triple in its listed order and the signs are taken in the same order. The range of the four dot products is $4b$, forcing the centered sum $\mu$. For (8) their lists are

```math
\mu^+=(2b-l,1-b,-b),\qquad
            \mu^-=(2b-m,-b,1-b).
```

Inserting them in (9), the four coefficients in order $+++,+--,-+-,--+$ are

```math
\begin{array}{c|rrrr}
 +,1& b&0&2b-l&b\\
 +,2& b&0&1&0\\
 +,3& 0&b&0&0\\
 -,1& b&0&2b-m&b\\
 -,2& b&0&0&0\\
 -,3& 0&b&0&1 .
 \end{array}                                                        \tag{10}
```

These are integral box coefficients, some strict, for every sufficiently large b and every c in (4).

The two totals of centered sums are $-m,1-m$; the difference of the squared moduli of their nontrivial cyclic Fourier coefficients is $2(m-3b+1)$ by direct calculation. Thus the permutation quotient is invertible for large b by [E, §2]. Finally

```math
\det(M_+-M_-)=4(b+1-m)=2(3-b-c).                       \tag{11}
```

This too is nonzero in our range. The whole complementary part is now accounted for.

### 5. Which squares occur?

By the preceding sections a value in (5) requires a c from (4) and the coefficient list (10), up to transformations preserving existence of the certificate in [I, (4)]. That certificate is necessary by [I, §5]. Conversely, for any c in (4) the cross product (7) is primitive. The matrix has binary rank two and the first two absolute coordinates in (7) are the largest for large b. Equations (8)–(11) verify all required conditions on the box. By [I, §§2, 5] success in its test (5) is therefore sufficient, with a principal polarization. This proves the exact description of **every** value in (5) for arbitrary p, not only for $p\in\mathscr P_0$.

By (11) the determinant is four modulo eight if and only if $b+c\equiv1\bmod4$. For these choices [I, §4] gives the simplification asserted in §1. In particular direct substitution of each c in (3) verifies the claimed equality in (1).

For general b take an odd prime

```math
\lambda\equiv5-2b\bmod8,\qquad \lambda\nmid2b-1,
          \qquad \lambda=O(\log b).
```

Such a prime exists for large b: by the [prime number theorem in arithmetic progressions, Theorem 5](https://kskedlaya.org/18.785/dirichlet.pdf#page=5), the product of the primes up to $8\log b$ in any one of the four reduced classes modulo eight has logarithm $(2+o(1))\log b$. It cannot divide $2b-1$. Now $c=(\lambda-3)/2$ satisfies (4) and $b+c\equiv1\bmod4$. Thus for every $p\in\mathscr P_0$ at least one retained c exists, with square $O((\log b)^2)$. The maximum lies in (5), so the exact formula (2) follows.
