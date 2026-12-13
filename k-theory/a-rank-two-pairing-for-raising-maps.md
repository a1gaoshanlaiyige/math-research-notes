# A rank-two pairing for raising maps
## The four-isolated-direction branch has just one longest chain

> **导读。** 两个降阶生成元和一个二重截面看起来只限制了最初几层，其实它们控制每一层的反向算子。把平衡关系抬到平面上的二重覆盖，再沿一条曲线切下，反向算子的秩就可以用一个行列式计算。秩至多二；若恰为二，左右两层都只能是二维。用这一点连切五次，中点的长度至多 47，而真实推前要求 49。这样，特征 223、厚度 50、四个孤立方向时的两条最长链就全部排除了。还没有决定厚度 50 能否达到。研究稿，未经同行评议。

## 1. The statements

All lengths in the proof are dimensions over an infinite field $k$ of characteristic different from two. Let $T$ be a commutative local Artin $k$-algebra with residue field $k$. Suppose
```math
             J=(y,z),\qquad T/J\simeq k[E]/(E^2).
```
Consider ideals $J\supseteq A\supseteq A'$ with $JA\subseteq A'$. A $k$-linear map $N:J\to T$ is to satisfy
```math
 \begin{split}
        z N(y)&=y N(z),\\
        N(yu+zv)&\equiv u N(y)+v N(z)\pmod A
                              \qquad (u,v\in T),\\
        N(A')&\subseteq A .
 \end{split}                                                       \tag{1}
```
It induces a map on $A/A'$ with values in $(0:_{T/A}J)$, by balance.

**Rank theorem.** This induced map has rank at most two. If the rank is two, then
```math
                \dim A/A'=\dim(0:_{T/A}J)=2.                       \tag{2}
```
We do not assume $N(J)\subseteq J$, or that $T$ is Gorenstein.

**Application.** In the first Frobenius test for smooth commutative formal groups over a finite field, use all pullbacks and one genuine finite flat transfer. For formal Jacobians the transfer is pushforward on relative $K_0$. Non-invisibility means that the transfer gives an additional condition on tangent maps. Suppose the characteristic is 223 and both radicals have zero fiftieth power. On a geometric split local component carrying a nonzero crossing, if the special fibre has exactly four isolated socle directions then the active ideal has **just one** longest chain, of length 23.

This strengthens [One kernel factor](one-kernel-factor-and-four-isolated-directions.md), (1)–(2). The only other input for the application is the pair of operator identities in [Weighted sections](weighted-sections-and-the-two-generator-obstruction.md), §§1–2, before the embedding dimension is specialized. In particular we need neither the exclusion by weighted sections nor the subsequent stability theorem for this proof.

## 2. Cut by one relation on a double cover

Write $R=k[[Y,Z]]$, with maximal ideal $\mathfrak q$, acting through $y,z$. Lift the class of $E$ to $T$. Then $1,E$ generate $T$ over $R$ by nilpotence of $J$. Write $E^2$ in these two generators, with coefficients in $\mathfrak q$. Translating $E$ by a member of $\mathfrak q$ to complete the square gives a surjection
```math
              B=R[E]/(E^2-g)\longrightarrow T,\qquad g\in\mathfrak q.
```
Since $g\in\mathfrak q$, this is also the complete local power series presentation of $B$ in three variables with one equation. We use $E$ for the translated generator.

Choose lifts $u,v$ in $B$ of $N(y),N(z)$. Then
```math
              P=Zu-Yv=P_0+E P_1\in\ker(B\to T),
                        \qquad P_0,P_1\in\mathfrak q.
```
We can and do arrange
```math
          P_0,P_1\ne0,\quad \gcd(P_0,P_1)=1,\qquad
                      \Delta=P_0^2-gP_1^2\ne0.                    \tag{3}
```
Indeed we can add arbitrary sufficiently high $\mathfrak q$-order terms to each coefficient by altering $u,v$ in orders one lower, without changing their images. First make $P_1\ne0$; then add to $P_0$ a scalar times a high power of a linear form not dividing $P_1$. Only finitely many scalars must be avoided, using unique factorization in $R$.

We may further require that $\Delta$ be **squarefree**. Here it is important that the double cover itself is only a lift. Choose a linear form $W$ dividing neither $P_1$ nor $\Delta$, and put $D_0=W^m P_1^2$ for an arbitrarily large $m$ nonzero in $k$. Vary $g$ by $-s W^m$ with $s\in k$; this changes nothing in $T$, and the expression $Zu-Yv$ has the same two coefficients in the new cover. The elements $\Delta+sD_0$ are pairwise coprime. A repeated factor would divide
```math
                 D_0\,\partial_W\Delta-\Delta\,\partial_W D_0 .
```
This element is nonzero by its order $m-1$ along $W$, using a second linear coordinate for the derivative. Hence only finitely many scalars fail. We keep the notation $B,g,\Delta$ for the resulting choice.

Let $S=B/(P)$ and denote by $L$ the inverse image of $A$ in $S$. This is an ideal of finite colength contained in $\mathfrak q S$. We have an injection of $R$-modules
```math
 \rho:S\longrightarrow R/(\Delta),\qquad
                  b_0+E b_1\longmapsto P_1 b_0-P_0 b_1 .            \tag{4}
```
Indeed $P,EP$ map to zero; before reduction the value on $EP$ is $-\Delta$. After adjusting by a multiple of $EP$, zero image gives an exact syzygy in $R$ and thus a multiple of $P$, by (3). Moreover
```math
                    \rho(b)\rho(b')=P_1\rho(bb')\pmod\Delta.
```
In particular every two-rowed minor of a matrix of products $a_i b_j$ vanishes modulo $\Delta$ after applying (4) entrywise, as long as the products are in $S$ and the two-rowed minors vanish in $S$.

Choose a linear form $w=\alpha Y+\beta Z$ not dividing $\Delta$. It is regular on $S$ by (4). In $S[1/w]$ put
```math
          \theta=(\alpha u+\beta v)/w,\qquad
                       \theta Y=u,\quad\theta Z=v .
```
Then the induced map in (1) has the same rank as
```math
                  L\longrightarrow S/L,\qquad a\longmapsto\theta a . \tag{5}
```
Indeed $L\subseteq\mathfrak q S$, so $\theta L\subseteq S$. Write $a=Y a_1+Z a_2$; the result modulo $L$ is exactly (1) on its image in $A$. In particular the values lie in the annihilator of $J$ in $T/A$.

## 3. The product pairing

Let $L^{-1}=\{b\in S[1/w]:bL\subseteq S\}$ and choose $t=w^m\in L$ for a sufficiently large positive integer $m$. Then
```math
                 S\subseteq L^{-1}\subseteq t^{-1}S.
```
There is a perfect $S$-balanced pairing
```math
           S/L \ \times\ L^{-1}/S\ \longrightarrow k,
                   \qquad (a,b)\longmapsto\lambda(tab\bmod tS),     \tag{6}
```
where $\lambda:S/tS\to k$ is nonzero on the socle. To justify this, $E^2-g,P,t$ is a regular sequence in $k[[Y,Z,E]]$: $P$ is regular on $B$ by its norm (3), and $t$ is regular on $S$. The finite quotient has one-dimensional socle, by computing its third Tor with $k$ over the three-variable ring in two ways. The Koszul resolution in the equations gives dimension one; the resolution in the variables gives the socle. Thus the multiplication pairing against $\lambda$ is perfect since every nonzero ideal meets the socle. The orthogonal complement of $L/tS$ is its annihilator $tL^{-1}/tS$, proving (6).

Consequently (5) has rank equal to the rank of the bilinear form
```math
                  (a,b)\longmapsto\lambda(t\theta ab\bmod tS)
                        \qquad(a\in L,\ b\in L^{-1}).                \tag{7}
```
It reads only the product $ab$ modulo $\mathfrak q S$, since $\theta\mathfrak q S\subseteq S$.

If $L$ is principal, its generator is regular, since it divides $t$. Both $L$ and $L^{-1}$ are then generated over $R$ by at most two elements because $S$ is. This proves the claims in this case: $A/A'$ is a quotient of $L/\mathfrak q L$, and the dual of the annihilator in (2) is a quotient of $L^{-1}/\mathfrak q L^{-1}$ by (6).

Now suppose $L$ is not principal. No product $ab$ in (7) is a unit: otherwise $L=a S$ by multiplication by $b$. Thus all products have image in the line $kE$ modulo $\mathfrak q S$. The bilinear form (7) is a scalar times the coefficient of $E$ on that line. Let its rank be $r>0$; then the scalar is nonzero. Choose $a_1,\ldots,a_r\in L$ and $b_1,\ldots,b_r\in L^{-1}$ giving a nonsingular pairing matrix. Lift the matrix of products to
```math
                         V+E U,\qquad U,V\in M_r(R).
```
In particular $U$ is invertible. We may suppose that $a_1,b_1$ are units in $S[1/w]$: adjust them respectively by scalar multiples of $wt$ and of $1$, before taking the lifts. These changes do not affect any pairing since $L\subseteq\mathfrak q S$ and $tL^{-1}\subseteq S$. Only finitely many scalars have to be avoided: $S[1/w]$ is Artinian by (4) and the fact that $\Delta\ne0$, or by finiteness over $k[[w]]$.

## 4. The square of the norm and the equality case

Put $D=P_1V-P_0 U$. For $r\ge2$ all two-rowed minors of $D$ are divisible by $\Delta$, by (4). Hence
```math
                            \Delta^{r-1}\mid\det D .                \tag{8}
```
Indeed, at each irreducible factor of $\Delta$ at most one Smith exponent is zero. The assertion follows from squarefreeness. Reducing (8) modulo $P_1$ gives
```math
                 P_0^{2r-2}\mid (-P_0)^r\det U\quad\bmod P_1 .
```
But $P_0$ is a nonunit and a nonzero divisor modulo $P_1$ by (3). Thus $r\le2$.

For $r=2$ the same argument gives
```math
                        \det D=\Delta\cdot\text{unit in }R :
```
the quotient is congruent to $\det U$ modulo $P_1$. For any $a\in L$ append the row $ab_1,ab_2$ to the products and lift its image under (4) to $R$. By (4) all minors with this new row are again divisible by $\Delta$. Hence Cramer's rule expresses the new row as an $R$-linear combination of the old two. By injectivity of (4) this expresses the products themselves with the same coefficients, and cancellation of $b_1$ in $S[1/w]$ expresses $a$ in $a_1,a_2$. The column argument, cancelling $a_1$, proves the same generation statement for $L^{-1}$. As at the end of the principal case, this proves both bounds needed for (2). The rank theorem follows. $\square$

## 5. Five cuts

In the setting of the application the quoted results give a local tangent algebra $T$ over the algebraic closure and a descending filtration by ideals
```math
      A_0=T,\quad A_{22}=0,\quad H_i=A_i/A_{i+1},
               \qquad t_i=\dim T/A_i .
```
If there are two longest chains, then $A_1=J$ is two-generated, $T/J$ is the dual numbers, $JA_i\subseteq A_{i+1}$, and $t_{11}=49$. For each type II direction there is a multiplier $c$ and a raising operator $N$, satisfying [Weighted sections, (3)–(4)]. Choose two such $c$'s as $y,z$; linear combinations of the pairs preserve those identities. Put $\ell=21-i$. Then
```math
        c:H_i\to H_{i+1},\qquad N:H_\ell\to H_{\ell-1}
```
are identified by fixed isomorphisms at the ends. In particular their ranks are equal. For $0\le i\le20$ take $A=A_\ell$, $A'=A_{\ell+1}$. Conditions (1) follow because the multiplication error belongs to $A_{21}\subseteq A_\ell$. Since $H_{\ell-1}$ is contained in $(0:_{T/A}J)$, the rank theorem gives
```math
 \operatorname{rank}(c:H_i\to H_{i+1})\le1
        \quad\text{or}\quad \dim H_i=\dim H_{i+1}=2.                \tag{9}
```

For a general linear combination $c$ write $n=\dim T/(A_{i+2},c)$. We use
```math
                     \left\lfloor (n+1)^2/4\right\rfloor
                                 \le t_{i+2}.                      \tag{10}
```
In fact any finite length module $M$ on at most two generators over $R$ satisfies this bound with $n$ its length modulo a general linear form. Present it as a quotient of $R^2$. Among the initial forms of the kernel for the ordinary degree filtration, take the earliest at degree $a$, and the earliest independent of it over $k(Y,Z)$ at degree $b$. Both exist by finite length. In degrees below $a$ there are no initial relations; in degrees $a$ through $b-1$ their space projects injectively to one coordinate over $k$, since all are on one line over the fraction field. Therefore
```math
            \dim M\ \ge\ \binom{a+1}2+\binom{b+1}2 .
```
On a general line the two lifted relations have determinant of order $a+b$, so $n\le a+b$. Minimizing the displayed bound proves (10).

On $T/A_{i+2}$ multiplication by $c$ has nullity $n$. Already on $A_i/A_{i+2}$ it has nullity $\dim H_i+\dim H_{i+1}$ minus the rank in (9). Thus
```math
     t_{i+2}-t_i\le\max(4,n+1)
              \le\max\big(4,\sqrt{4t_{i+2}+1}\big).                 \tag{11}
```
Here (10) gives the square-root bound because the square of an integer is zero or one modulo four. Starting at $t_1=2$, the successive upper bounds at $3,5,7,9,11$ are
```math
                             7,\ 14,\ 23,\ 34,\ 47 ,
```
using $t_{i+2}\le t_i+2+\sqrt{4t_i+5}$. This contradicts $t_{11}=49$. Since more than two longest chains were already excluded, the application follows. $\square$
