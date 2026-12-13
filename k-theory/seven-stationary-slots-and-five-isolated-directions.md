# Seven stationary slots and five isolated directions

> **导读。** 在特征 223、厚度 50 的真推前问题中，非停步的那一块也能充当预留因子，因此两类迹都可以直接测试七个停步。七个因子不一定都是标量。把一个幂零因子作为额外列填入子式，再与余子式作用比较，会得到符号相反的两个关系。这样，五个孤立方向下最长活动链至多两条；若恰有两条，切向代数长度必须为 296。仅为必要条件，尚未判定 50 或 51。

## 1. The question and the estimates

Consider the first Frobenius test on radical-valued points of smooth commutative formal groups over a finite field, with all pullbacks and one genuine finite flat transfer. For formal Jacobians this is pushforward on relative $K_0$. Non-invisibility means an additional condition on tangent maps. Suppose the characteristic is 223 and both radicals have zero fiftieth powers. Use a geometric split local component carrying a nonzero crossing as in [K: One kernel factor](one-kernel-factor-and-four-isolated-directions.md), §1. Work over the algebraically closed residue field $k$.

Assume there are exactly **five** isolated directions: the special-fibre radical $\mathfrak b$ with socle $S$ satisfies
```math
 O=S/(S\cap\mathfrak b^2),\qquad e=\dim O=5 .
```
By [K] there is a nonzero one-slot scalar and an invertible type I pair. With $V$ the active ideal and $x\in V$ the distinguished element, let
```math
 T=V/V^2,\qquad C=x^{22}V,\qquad h=\dim C,\qquad k_V=\dim T .
```
The image of the special endomorphism algebra acts regularly on $T$, making it commutative local with $1=[x]$ and maximal ideal $\mathfrak m$. Use the ideals
```math
 A_i=\operatorname{im}(\ker(x^{23-i}|_V)\to T),\quad 0\le i\le22,\qquad
 J=(c_\delta:\delta\text{ of type II}),\qquad u=\dim\mathfrak m/\mathfrak m J .
```
Use all type II slices specified in §2. They give lowering multipliers $c_\delta$. We have
```math
 A_0=T,\quad C=T/A_1,\quad A_{22}=0,\quad JA_i\subseteq A_{i+1},
 \quad \dim T/A_{11}=k_V/2 .                                     \tag{1}
```
Here $h$ counts the chains of length 23 on $V$.

**Theorem.** One has $h\le2,\ u+h\le6,\ k_V\ge98$. If $h=2$, necessarily
```math
             k_V=296,\qquad u=4,\qquad J=A_1,\qquad
                        \dim J/\mathfrak m J=3 .                  \tag{2}
```
Thus the component in the theorem has rank at least $6+25\cdot98/2=1231$, or at least 3706 for $h=2$. Neither bound asserts existence.

In addition to [K], the local inputs are:

* [D: Two adjacent cuts](two-adjacent-cuts-and-the-last-joint-packet.md), §§2–5;
* [R: A necessary resonance](a-necessary-resonance-for-the-shortest-level-transfer.md), §2;
* [E: An embedding-dimension cost](an-embedding-dimension-cost-for-isolated-directions.md), §§2–5, and [I: The filtration ideal](the-filtration-ideal-excludes-two-isolated-directions.md), §2;
* [B: A determinant budget](a-determinant-budget-for-the-isolated-trace.md), §§2–3;
* [W: Weighted sections](weighted-sections-and-the-two-generator-obstruction.md), §§1–2, [S: Raising operators](the-raising-operators-preserve-the-lowering-ideal.md), §2, and [P: A rank-two pairing](a-rank-two-pairing-for-raising-maps.md), §§1,5.

We use their indicated identities with the hypotheses checked below, not any numerical exclusions outside their range.

## 2. The seventh slot

Write $\mathfrak n$ for the base radical and use the enlarged switch of [D], with $H=25,\ l=26,\ a=8$. In the coefficient construction of [E, §2] reserve an entry $\beta$ of **any** $U_{ig},V_{ig}$ of [D, (2)] with $i,g\ge2$. Thus the asymmetric blocks $X,R$ and their exchanges in [D, (4)] are eligible as well. Take the graded commutative coefficient ring given by the symmetric algebra on $\mathfrak n/\mathfrak n^2$ modulo the homogeneous annihilator of
```math
          (b_1,\ldots,b_{21})\longmapsto
                     \lambda(\beta z b_1\cdots b_{21}),
       \qquad z\in\mathfrak n^2,\qquad\lambda\text{ linear}.        \tag{3}
```
In particular the seven positions to be tested each have coefficient degree three.

Here is why no stationary assumption on the reserve is needed. By [R, (3)–(4)] in the switched basis,
$\beta\in\mathfrak n^3$ and $\beta\mathfrak n^{l-3}\subseteq\operatorname{soc}A$ for the base algebra $A$. Thus any one-slot outside multiplier $m$ lies in $\mathfrak n^{l-3}$ and kills $\mathfrak n^4$. Each one-variable slice is exactly of type II in [R, §2]: it kills the intersection of the base radical with the target radical square and gives a first-order deformation killing the twenty-fifth target power. The proof there uses the complementary identities only after including the last input. The one-slot common action uses the complementary calculation for the **tested** diagonal block at order $l-3$, not for the reserve. These are the properties used in [K, §§2,4], [E, §§2–4] and [B, §2]: the type I rows for an actual order-25 product still use $m\in\mathfrak n^{l-3}$; the two- and three-jump computation uses in addition $m\mathfrak n^4=0$. In particular for polarization the reserve is fixed, not differentiated. The proofs of (1) and the reflections in [W] use the invertible type I pair already supplied by [K], and these same type II properties. One can adjust the isolated lifts for the full span of directions at once, as in [B, §2] and its polarized-trace input: the scalar to be subtracted for each isolated lift is a linear functional on that span.

Over each coefficient ring the one-slot action on $C$ is multiplication by $f-n$ where $f$ is the cubic scalar, $n\in C^+=\mathfrak m/A_1$ has cubic coefficients. We suppress extension of scalars. We claim that on some ring (3)
```math
                  f^{7-i}n^i\ne0\qquad\text{for some }0\le i\le7.
                                                                    \tag{4}
```
Indeed suppose all those products vanish. Split the simultaneous stationary tuples into the scalar times the identity and the radical part, by fixed linear operations as in [K, §4]. In a trace with eight stationary slots and two jumps, if all slots are scalar use seven, reserving the eighth. Otherwise keep one radical slot aside, and compose the other seven. Their action on $C$ is zero after contraction, by (3) with the spare entry and the two jumps. On the central grades the composition therefore comes from the kernel of the action on $C$. This and the radical slot kill the trace by [K, (3)].

For a trace with seven stationary slots and another cubic, take the endpoints in [D, (11)]. The extra cubic is now the reserve. All seven stationary slots together give the kernel, which kills the adjacent first offset by the invertible-pair calculation in [K, §2], using [D, (5)] to move the offset if necessary. The separate tensor restrictions on the paired jumps and the spare slot hold by fixing the other slots first, as in [K, §2]. Thus [D, (12)–(13)] give cancellation on the two cuts. Only full traces and their full sums are used as leading relations. The resulting vanishing of the crossing contradicts the choice of component, proving (4).

## 3. The two signs of a marked minor

We record the precise linear algebra over (3). In a local quotient of $T$ we also write elements for their multiplication matrices. By [E, (6),(8)–(9)], [I, §2] and [B, (2)–(6)], we have
```math
 \begin{gathered}
 W:C\to O,\quad \alpha:O\to\mathfrak m,\quad
 \bar\alpha:O\to C^+,\quad \eta\in O,\quad
 n=\bar\alpha(\eta),\qquad L=f1_C-n=R'W,\\
       \bar\alpha W=0,\quad B_\eta W=Wn,\qquad
         \operatorname{tr} B_\eta^j=b f^j\quad(j\ge1),\\
                -44b=25(k_V-12)+36\quad\text{in }k.              \tag{5}
 \end{gathered}
```
Here $B_o$ is the isolated multiplication matrix, $R'$ has degree two, as does $\eta$, and $W,\alpha,c$ have degree one, with $c\in J$. Powers beyond the coefficient range are interpreted as zero. There are two row matrices $A$ we shall use; for these write $F$ for the free source of rank $r$.
```math
 \begin{array}{c|c|c|c}
        A&F&\text{target}&r\\ \hline
        \alpha\bmod J&O&\mathfrak m/J&5\\
        [\,\alpha\ \ c\,]\bmod\mathfrak mJ&O\oplus k&
                           U=\mathfrak m/\mathfrak m J&6
 \end{array}                                                       \tag{6}
```
One may further project either target to any $T$-module quotient. In both cases the columns of $W$ lift to columns $W'$ killed by $A$, by [I, (3)] (the first row matrix needs no extension). The image of $A$ contains the column given by $\alpha(\eta)$ and the columns of multiplication by $f-\alpha(\eta)$ on the target. For the latter use [E, (6)] modulo the indicated ideal. The elementary minor consequences, writing $I_j$ for minors of order $j$, are
```math
 \begin{gathered}
 f^i\in I_i(A),\quad f^j\in I_j(L)\subseteq I_j(W),\quad
                    I_i(A)I_j(W)=0\quad(i+j>r).                  \tag{7}
 \end{gathered}
```
The first two memberships require the corresponding target dimensions at least $i,j$, respectively. The third is the exterior contraction in [E, §5].

We also need a marked version. If the target maps onto $C^+$ and $i$ lies between $h-1$ and its dimension, then for $h=2,3$, coordinatewise,
```math
 h=2:\quad f^{i-1}n\in I_i(A),\qquad
 h=3:\quad f^{i-2}(fn+n^2)\in I_i(A).                            \tag{8}
```
In fact on $C^+$ use the column $n$ in place of one column of $f-n$. The resulting determinants are the coordinates of the adjugate times $n$, which gives the displayed expressions before the extra powers of $f$, since multiplication by $n$ is strictly triangular. Take the other $i-h+1$ columns in the kernel of the projection to $C^+$, where the action of $f-\alpha(\eta)$ is triangular with diagonal $f$. Taking the matching rows proves (8) by the determinant of a block triangular matrix.

For a row matrix in (6) with target dimension $i$, and $i+h\le r$, put $\omega=\bigwedge^h W$ in fixed coordinates. For every maximal minor $\Delta$ of $A$,
```math
              \deg_z\big(\det(1+zB_\eta)\,\Delta\omega\big)
                          \le r-i-h .                            \tag{9}
```
This is [B, (9)–(11)]. To recall the hypotheses, on $F$ there is an operator $T_\eta$ projecting to $B_\eta$, with trace $bf$, satisfying $A T_\eta=M_{\alpha(\eta)}A$ for multiplication on the target. In the second case this is the induced socle operator of [B, §3], with last column zero. In the first case use $B_\eta$ directly, by [E, (8)] modulo $J$. Kernel columns lift as above; the argument contracts the complementary wedge of the rows, and only after projection uses the stability of $\omega$ under $\bigwedge^h(1+zB_\eta)$. It does not require a scalar power to survive. Newton's identities give coefficient $\binom b j f^j$ in the determinant for $j\le 6$, since all the denominators are units.

Finally if $i=r-1$, even for $h>1$ we have
```math
                      f^i Wn=bf^{i+1}W .                         \tag{10}
```
Indeed the column of signed maximal minors has $T_\eta$-action equal to its trace times that column: the infinitesimal action on the rows has trace zero since $M_{\alpha(\eta)}$ is strictly triangular. Each maximal minor times any column of $W'$ is a multiple of the cofactor column by the adjugate identity, without dividing by that minor. Project to $O$, use $B_\eta W=Wn$, and apply (7). The sign in (10) will give a difference $fn-n^2$, in contrast to (8).

## 4. Three or more longest chains

Fix a ring and a surviving term in (4). Suppose first $h\ge4$. Use the five-column matrix in (6), projected to $C^+$, of dimension $h-1$. From (7) we have
```math
       f^6=0,\quad f^4 I_2(\bar\alpha)=0,\qquad
                    f^{6-j} I_j(L)=0\quad(3\le j\le6).
```
A minor of excessive order is simply zero. Also $f^5 n^2=0$. Indeed $f^5 n\wedge (n-f)t=0$ for all $t\in C^+$. Since $f^6=0$, contract $f^5 n\wedge nt$ by summing over a basis $t$ against its dual. The result is $f^5(n^2-n\operatorname{tr}M_n)=f^5 n^2$. For $3\le j\le h-1$, the degree-$j$ coefficient of $\operatorname{adj}(1+zL)$ has entries in $I_j(L)$; it is $n^j$ plus terms $f^{j-u}n^u$, $0\le u<j$, with scalar coefficients, by expanding the inverse. For $j=7$ the minor vanishes by size of $O$. Multiplying by $f^{7-j}$ and inducting through $j=7$, using also $n^h=0$, contradicts (4).

Suppose next $h=3$. Use (9) on $C^+$ with $i=2,\ r=5$. Its degree-one term and (8) give
```math
                 b f^6=0,\qquad b f^4(fn+n^2)=0 .
```
Multiply the latter by $n$, using $n^3=0$. Hence $b f^5 n^2=0$, and (4) gives $b=0$, **even if $f^6=0$**.

The space $\mathfrak m/J$ has dimension exactly two. Indeed, if it had at least three dimensions, use $i=3$ in (7)–(8) with $f^3\in I_3(W)$. This gives $f^6=0,\ f^4(fn+n^2)=0$, the same contradiction. Thus $J=A_1$.

If $u\ge5$, use the six-column matrix with $i=4$ in (7)–(8), giving
```math
                       f^7=0,\qquad f^6 n+f^5 n^2=0 .
```
Pass also to a five-dimensional $T$-module quotient of $U$, which exists by a composition series. Equation (10) with $i=5$ gives $f^5 Wn=0$. Applying $R'$ and taking the value at $1\in C$ gives $f^6 n-f^5 n^2=0$. The characteristic is odd, so this contradicts (4). Thus $u\le4$, and $J$ has at most two generators, since
```math
          g:=\dim J/\mathfrak mJ=u+1-t,\qquad t:=\dim T/J.         \tag{11}
```

With $b=0$, (5) gives $k_V\equiv296\bmod446$: the integer $25(k_V-12)+36$ is an even multiple of 223 and $k_V$ is even. In particular $\dim T/A_{11}\ge148$. The estimate for $t=3,\ g\le2$ in §6 below contradicts this. We conclude $h\le2$.

## 5. The remaining determinant budget

Let $h=1$ or $2$. Then $f^6\ne0$ by (4), so (5) and Newton's identities in degree six give $b\in\{0,1,\ldots,5\}$. We claim
```math
                            u+h+b\le6 .                           \tag{12}
```
Use the six-column matrix. For $h=1$ we have $f^7\ne0$, and [B, (8)] applies. For $h=2$, if $u\ge5$ then $I_5(A)I_2(W)=0$, so $f^7=f^6 n=0$ by (7)–(8), impossible. Now use (9) for $i=u$ and $j=7-u-h$. We have $u\ge1$ because $C^+$ is one-dimensional. If $b\ge j$, the coefficient of $z^j$ gives $f^j I_u(A) I_h(W)=0$. Using (7)–(8) gives again $f^7=f^6 n=0$. This proves (12).

In particular $u\ge1$ also for $h=1$, by $k_V\ge2h$ from (1) and the complementary end grades. Put $e'=5-b\ge1$. Equation (5) gives
```math
 \begin{array}{c|ccccc}
 e'&1&2&3&4&5\\ \hline
 k_V\bmod446&396&148&346&98&296 .
 \end{array}                                                       \tag{13}
```
Indeed $25(k_V-2-2e')+6(e'+1)$ is divisible by 446. This proves $k_V\ge98$; the component has dimension at least $1+5+25k_V/2$ by the complementary multiplicities as in [K, §5].

Now take $h=2$. Write $B=T/A_{11}$. Counting monomials in the $g$ generators of $J$, since $J^{11}\subseteq A_{11}$,
```math
            49\le \dim B=k_V/2\le t\binom{10+g}{g}.              \tag{14}
```
We have $u\le4,\ t\ge2,\ g+t=u+1$. For $g=0$ or 1 the upper bound is at most 44. For $g=2,\ t=2$, (14) gives at most 132, and we can apply [P, §5] to get at most 47. In fact $J=A_1$ and $T/J$ is the dual numbers, with the raising and reflection identities of [W, (3)–(4)]. Those identities use the invertible type I pair and the type II conditions of §2, not the number of isolated directions. Thus [P, (9)] applies at every cut, and (10)–(11) there give the same five upper bounds $7,14,23,34,47$ starting at $t_1=\dim T/A_1=2$; they do not use equality $k_V=98$.

The possibilities left are $(t,g)=(3,2),(2,3)$. In either case $u=4,\ b=0$ by (12), so $\dim B\ge148$. Section 6 excludes the first pair and bounds the second by 330. By (13) this leaves only $k_V=296$, proving (2).

## 6. Two short quotients

We prove the two bounds used above:
```math
 \begin{array}{c|c}
 (t,g)&\dim T/A_{11}\text{ at most}\\ \hline
 (3,\le2)&143\\
 (2,3)&330 .
 \end{array}                                                       \tag{15}
```
We need only consider $g=2,3$, respectively. Assume for contradiction that the indicated bound fails. Then $A_{11}\subseteq J$. Otherwise the degree-zero part of $B$ for the $J$-filtration has dimension at most $t-1$, so (14) with $t-1$ on the right gives 132 or 286 respectively.

For a type II direction write $N$ for its **raising** map, not multiplication by $n$ of §3. By [W, (3)–(4)] one has
```math
 \begin{gathered}
 N(A_i)\subseteq A_{i-1}\ (1\le i\le21),\qquad
 N(y)z=N(z)y,\qquad
 N(yv)\equiv N(y)v\pmod {A_{21}}\quad(y,z\in J,\ v\in T).
 \end{gathered}                                                      \tag{16}
```
The identified opposite maps of $N$ are the maps of $c_\delta$. To spell out the only issue when $J\ne A_1$: the balance and congruence hold with the indicated inputs from $A_1$, hence on $J$ as well, by the proof in [W, §2] using representatives killed by $x^{22}$. The fixed identifications on the two ends are the full-grade isomorphisms from the invertible pair, independent of $J$. Thus [S, (3)] still holds.

If every $N$ preserves $J$, use the stable-ideal calculation [S, §2] with $g$ generators. For $i\le10$ we have $A_{21-i}\subseteq A_{11}\subseteq J$. Writing $N$ on generators as a matrix over $T$ and iterating $g$ times costs errors in $A_{22-g}$ by (16). Cayley–Hamilton then gives $N^g A_{21-i}\subseteq A_{22-i-g}$. Reflecting the grades and polarizing (the characteristic exceeds $g$) gives
```math
                        J^g A_i\subseteq A_{i+g+1}.
```
For $g=2$ use $i=0,3,6$, then two single steps, to get $J^8\subseteq A_{11}$. The upper bound becomes $3\binom92=108$. For $g=3$ use $i=0,4,8$ to get $J^9\subseteq A_{12}$, giving $2\binom{11}3=330$.

Otherwise choose a generator $y$ with $N(y)\notin J$, extending to generators of $J$. This is possible by (16) and $A_{21}\subseteq J$; a unit value would force $J=(y)$ by balance, though we do not need this exclusion. In the associated graded algebra for $J$ on $B$, write $\xi\ne0$ for the image of $N(y)$ in $T/J$. For each other generator $z$, (16) gives
```math
                 \xi z=(N(z)\bmod J)y .
```
Use a basis of $T/J$ containing $\xi$. In any degree $j\le10$ all monomials with coefficient $\xi$, other than $\xi y^j$, can be eliminated: the displayed relation increases the number of $y$'s, so reduction terminates. The total bound is therefore
```math
                        (t-1)\binom{10+g}{g}+11 .
```
It equals 143 or 297 respectively, the final contradiction. $\square$
