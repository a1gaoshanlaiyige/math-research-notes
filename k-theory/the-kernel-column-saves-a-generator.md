# The kernel column saves a generator

> **导读。** 真推前的第二乘积层里有一列看似只提供非零子式，其实它落在另一个矩阵的列空间。把这一列放进混合行列式，再用一次收缩，恰好能省一个生成元。配合孤立乘积的迹与五次截面计数，这排除了特征 223、厚度 50 的第五个孤立方向分支。于是如果 50 足够，承载非零项的分量中必须至少有六个孤立方向。这里说的是必要条件，不是 50 与 51 的判定。

## 1. The setting

Use the first Frobenius test on radical-valued points of smooth commutative formal groups, with all pullbacks and a genuine finite flat transfer. For formal Jacobians the transfer is pushforward on relative $K_0$. Non-invisibility means that the transfer imposes an additional condition on tangent maps.

**Theorem.** In characteristic 223, with both radicals having zero fiftieth power, a geometric split local component carrying a nonzero crossing cannot have exactly five isolated directions in its special fibre.

Together with the preceding exclusions this gives the lower bound six on the number of isolated directions. No upper bound on that number is imposed by the test.

We use the following local results:

* [S: Seven stationary slots](seven-stationary-slots-and-five-isolated-directions.md), §§1–5, and [M: A marked compound](a-marked-compound-and-the-second-longest-chain.md), §§1–5.
* [E: An embedding-dimension cost](an-embedding-dimension-cost-for-isolated-directions.md), §§2–4, and [B: A determinant budget](a-determinant-budget-for-the-isolated-trace.md), §2.
* [D: Two layers](two-layers-at-the-price-of-one-determinant.md), §§2–5; [C: A two-periodic complex](a-two-periodic-complex-at-the-bottom-corner.md), §2; [R: Raising operators](the-raising-operators-preserve-the-lowering-ideal.md), §2.

In [D], [C] and [R] we use only the indicated local identities and algebra arguments, not the exclusions for smaller numbers of isolated directions.

Work over the algebraically closed residue field $k$. Suppose the special radical $\mathfrak b$, with socle $S_0$, satisfies
```math
             O=S_0/(S_0\cap\mathfrak b^2),\qquad \dim O=5 .
```
By [S] and [M] there is an invertible type I pair and a **unique** longest chain on the active ideal $V$ for the distinguished $x\in V$. Write
```math
 T=V/V^2,\quad 1=[x],\quad \mathfrak m=\operatorname{rad}T,\quad
 A_i=\operatorname{im}(\ker(x^{23-i}|_V)\to T),\qquad t_i=\dim T/A_i .
```
Here $T$ is commutative local via the regular endomorphism action. For the lowering ideal $J=(c_\delta)$ of [S, §§1–2] use
```math
 U=\mathfrak m/\mathfrak mJ,\quad u=\dim U,\quad
 s=\dim\mathfrak m/\mathfrak m^2,\qquad
 g=\dim J/\mathfrak mJ,\qquad t=\dim T/J .
```
The estimates and identities of [S, (1),(4),(12)–(13)] read
```math
 \begin{gathered}
 A_0=T,\quad A_1=\mathfrak m,\quad A_{22}=0,\quad JA_i\subseteq A_{i+1},
 \qquad t_{11}=\tfrac12\dim T,\\
 1\le s\le u\le 5-b,\quad t+g=u+1,\qquad
 t_{11}\ge \begin{cases}148& b=0,\\49& b\ne0.\end{cases}            \tag{1}
 \end{gathered}
```
Here $b\in\{0,\ldots,4\}$ is the trace parameter. In the simultaneous commutative graded coefficient ring of [S, §2], the cubic scalar $f$ satisfies $f^7\ne0$ by uniqueness of the longest chain. We do not use specialization to a point of this coefficient ring.

## 2. A mixed determinant

We give the linear algebra separately. Work over any commutative ring. Let $F$ be free of rank $n$, let $A$ be an $a$-rowed matrix on $F$, $0\le a<n$, and let $I_i$ denote the ideal of minors of size $i$. Assume
```math
 f^{n+1}\ne0,\qquad f^i\in I_i(A)\quad(1\le i\le a).
```
Let $K$ have $v$ columns in $F$, $B_0:F\to R^v$ be a matrix over the ring $R$, $W\in F,\ \lambda\in F^*$, and suppose
```math
 AK=0,\quad AW=0,\quad \lambda W=f,\qquad
 D=B_0K,\quad f1_v=C+D,\qquad I_{r+1}([\,C\ \ B_0 W\,])=0           \tag{2}
```
for $0\le r\le a$. Then
```math
                         v\le r+n-a-1 .                             \tag{3}
```

Put $d=n-a$. If $v\ge m=r+d$, compress the square matrices to the same $m$ rows and columns, taking the corresponding rows of $B_0$ and columns of $K$. Thus $m\le n$. The exterior contraction of [D, §2] gives
```math
       f^{n+1-j}I_j([\,K\ \ W\,])=0\qquad(d+1\le j\le n+1).         \tag{4}
```
Indeed an $(n+1-j)$-minor of $A$ kills every such $j$-minor since the columns lie in the kernel. For $j=n+1$ use size.

Define
```math
 X_j=f^{n+1-j}\operatorname{tr}(\bigwedge^jD)\quad(0\le j\le m),
                 \qquad D_W=(B_0 W)(\lambda K).
```
The terms $X_j$ with $j>d$ vanish by (4). We now remove $X_d$ as well. For $d\le j\le m$,
```math
      f^{n-j}[z]\operatorname{tr}\big(\bigwedge^j(D+zD_W)\big)=X_j . \tag{5}
```
In fact for any $j$ columns with wedge $\omega$ in $K$, (4) gives $f^{n-j} W\wedge\omega=0$. Contracting by $\lambda$ yields
$f^{n-j} W\wedge\iota_\lambda\omega=f^{n+1-j}\omega$.
The left wedge makes the sum of the single replacements of a column $K_i$ by $W\lambda K_i$. Apply $\bigwedge^j B_0$ and take principal coefficients to obtain (5).

Now
```math
      [y^{d-1}z]\det(C+yD+zD_W)=0 .
```
Every summand uses $r$ columns from $C$ and one from the multiples of $B_0 W$, so this follows from (2). Multiply by $f^{n-m}$, substitute $C=f1-D$, and expand in principal minors. By (5) the result is
```math
                 0=\sum_{j=d}^{m}(-1)^{j-d}\binom{j-1}{d-1}X_j=X_d .
```
The factor $\binom{j-1}{d-1}$ extracts $y^{d-1}$ from $(y-1)^{j-1}$ up to the indicated sign. In particular the argument did not spend the cost of the kernel contraction a second time for the $r$ unmarked columns.

Finally the traces of the compounds of $C=f1-D$ of orders $q=r+1,\ldots,m$, multiplied by $f^{n+1-q}$, give
```math
            \sum_{j=0}^{d-1}(-1)^j\binom{m-j}{m-q}X_j=0.
```
The coefficient matrix is unimodular: take successive differences of the binomial polynomials of degrees $0,\ldots,d-1$ at consecutive integers. Thus $X_0=f^{n+1}=0$, a contradiction. This proves (3).

## 3. The extra column is a product

Let
```math
 Z=\mathfrak mJ/\mathfrak m^2J,\quad v=\dim Z,\qquad
 r=\operatorname{rank}\big(c_*:\mathfrak m/\mathfrak m^2\to Z\big)
```
for a general linear combination $c_*$ of the $c_\delta$. We prove
```math
                       v-r\le 5-u-[b\ne0].                         \tag{6}
```
This uses a kernel column already present in [E, (8)], but retains its image one product layer further.

Extend the vector spaces in the following homogeneous identities to the simultaneous coefficient ring of §1. Use [S, (5)–(7)], [E, (6),(8)] and [B, (2)–(5)]. In their notation $\alpha:O\to\mathfrak m$ and $c\in J$ have degree one, as does the linear form $\ell(o)=\operatorname{tr}B_o$ from the isolated product $B_o$. There are a quadratic vector $\eta\in O$ and quadratic maps $E:\mathfrak m\to O,\ \theta:\mathfrak m\to T$, linear in their inputs, with
```math
 \begin{split}
 (f-\alpha(\eta))z&=-\alpha(E(z))-c\theta(z)\qquad(z\in\mathfrak m),\\
 \ell E&=0,\qquad \ell(\eta)=bf.                                   \tag{7}
 \end{split}
```
For the single longest chain [S, (5)] has $n=0$ in its notation. Thus its column $w=W(x^{23})\in O$ admits a row $\lambda_0$ with $\lambda_0 w=f$. We have
```math
                   \ell(w)=0,\qquad
                   \alpha(w)+cN1=0\quad\text{in }T               \tag{8}
```
by [B, (4)] and [E, (8)] on $x$, equivalently [C, (5)]. The last identity precedes any reduction modulo $\mathfrak m J$.

Take $F=O\oplus k$, so in §2 we have $n=6$. Use the linear matrix $A$ obtained by reducing $[\,\alpha\ \ c\,]$ to $U$ and, **only if $b\ne0$**, appending the row $[\,\ell\ \ 0\,]$. Thus $a=u+[b\ne0]\le5$. With $\operatorname{res}$ denoting scalar term, use the columns
```math
                 K(z)=(-E(z),-\operatorname{res}\theta(z)).
```
On a linear section of $U$ the top $u$ rows of $A K$ are the triangular multiplication by $f-\alpha(\eta)$ with diagonal $f$, and the optional last row is zero. This gives $f^i\in I_i(A)$ for $i\le u$ in a basis adapted to radical powers. When the last row is present append the column $(\eta,0)$: its pairing with that row is $bf$, giving the remaining membership $f^{u+1}\in I_{u+1}(A)$ since $b$ is a unit.

For the matrix $K$ of §2 take $K(z)$ on a linear section of $Z$ in $\mathfrak mJ$. Thus $AK=0$. Project $[\,\alpha\ \ c\,]$ to $Z$ by any linear extension of reduction on $\mathfrak mJ$, giving $B_0$. As in [D, §3], (7) gives $f1_Z=B_0K+C$, where the columns of $C$ are the reductions of
$-c(\theta(z)-\operatorname{res}\theta(z))$.
Use
```math
            W=(w,\operatorname{res} N1),\qquad \lambda=(\lambda_0,0).
```
Then $AW=0,\ \lambda W=f$ and, crucially,
```math
                 B_0 W=-c(N1-\operatorname{res}N1)
                                      \bmod\mathfrak m^2J          \tag{9}
```
by (8). Thus **all** columns of $[\,C\ \ B_0 W\,]$ factor through the same multiplication by $c$ from $\mathfrak m/\mathfrak m^2$ to $Z$. Its $(r+1)$-minors vanish, since the corresponding polynomials on the space of directions vanish identically over $k$; this is the one-variable slice condition in [S, §2]. All hypotheses of §2 hold since $r\le s\le u$. This proves (6).

## 4. At most three generators in the first quotient

We record two length bounds. If $g=0$ then $J=0$, so $\dim T=1+u\le6$, impossible. If $g=1$, the $J$-filtration and $J^{11}\subseteq A_{11}$ give $t_{11}\le11t=11u$, again impossible by (1), using $u\le4$ for $b\ne0$. Hence $g\ge2$, and $s\ge2$ since all ideals are principal in a commutative local $k$-algebra with residue $k$ and embedding dimension one.

For $i\le10$ we have
```math
                    J^s A_i\subseteq A_{i+s+1}.                  \tag{10}
```
Here we apply the generator argument of [R, §2] to the **maximal ideal**, not assuming the raising operators preserve $J$. To check this directly, the identities of [C, (6)] and [D, (10)] hold because there is one longest chain and the tangent algebra is not principal. Namely the raising operators $N=N_\delta$ preserve $\mathfrak m$, send $A_j$ into $A_{j-1}$ for $1\le j\le21$, and satisfy
```math
         N(y)z=N(z)y,\qquad N(yv)\equiv N(y)v\pmod{A_{21}}
                           \quad(y,z\in\mathfrak m,\ v\in T).
```
Their maps on grades opposite to $c_\delta:H_i\to H_{i+1}$, where $H_i=A_i/A_{i+1}$, are identified by fixed isomorphisms, with intermediate double identifications acting by a common unit, as in [C, §5]. Write the outputs on $s$ generators of $\mathfrak m$ by a matrix over $T$. On $A_{21-i}\subseteq\mathfrak m$, computing $N^j$ by its $j$-th matrix power costs errors only in $A_{22-j}$ for $1\le j\le s$. Cayley–Hamilton gives $N^s A_{21-i}\subseteq A_{22-i-s}$; reflecting back and polarizing gives (10).

For $u\le4$ we get $\mathfrak m J^8\subseteq A_{11}$ by two long steps from $A_1$, each using $s$ generators, and $8-2s$ single steps. If $g=2$ then
```math
                    t_{11}\le 36t+9 ,                             \tag{11}
```
since $T/J^8$ has length at most $t\sum_{i=0}^7(i+1)$ and $J^8/\mathfrak mJ^8$ has length at most nine.

Now assume $u\le3$. When $g=2$, we have $t\le2$. If $t=1$, $J=\mathfrak m$, so (11) gives $45<49$. If $t=2$, two of the lowering multipliers generate an ideal of colength two. In this case [D, §§4–5] gives $t_{11}\le47$. To recall the hypotheses, for such a pair generating $I\subseteq J$ take $A=A_{21-i}, A'=A_{22-i}$, $i=1,3,5,7,9$. We have $IA\subseteq A'$, $N(A'\cap I)\subseteq A$, the balance and multiplication identities above on $I$, and reflection. Thus [D, (9)–(11)] applies with at most one total dimension lost by restricting to $I$, since $\dim\mathfrak m/I=1$; its five upper bounds $7,14,23,34,47$ use only $t_1=1$. This contradicts (1).

If $g\ge3$ here, necessarily $g=u=s=3,\ J=\mathfrak m$. By (6), $v\le5$. Thus the degree-two part of the ordinary associated graded of $T$ has a nonzero quadratic relation on three variables. Choose two linear combinations of the lowering multipliers cutting out a tangent line where this quadratic does not vanish. In the quotient the maximal ideal has square equal to its cube, hence zero square. This again gives an ideal of colength two generated by two such combinations, impossible by the preceding argument.

## 5. One missing product direction

It remains to consider $u=4,5$. If $v=r$, Nakayama gives $\mathfrak m J=c_*\mathfrak m$ for a general $c_*$, whence $\mathfrak m J^i=c_*^i\mathfrak m$. All consecutive quotients of this last filtration have dimension at most $u$. Since $\mathfrak mJ^{10}\subseteq A_{11}$,
```math
                          t_{11}\le1+10u ,
```
contrary to (1) in both cases. Thus (6) leaves only $u=4,\ b=0,\ v=r+1$, and $t_{11}\ge148$. If $g=2$ then $t=3$ and (11) gives $117$. We may assume $g\ge3,\ t\le2$.

Pass to $D=T/(c_*)$ for a general $c_*$. Use bars for images in $D$. Then
```math
 \dim D/(\bar{\mathfrak m}\bar J)=u,\qquad
       \bar{\mathfrak m}\bar J\ \text{is principal}.
```
Indeed $c_*$ is nonzero modulo $\mathfrak mJ$, and the minimal number of generators of the product ideal in $D$ is at most $v-r=1$. Every $\bar{\mathfrak m}\bar J^i$, $i\ge1$, is also principal. In the nonzero case choose a generating product $ab$ for $\bar{\mathfrak m}\bar J$ with $a\in\bar{\mathfrak m}, b\in\bar J$ by Nakayama; then $a\bar J=(ab)$, so $\bar{\mathfrak m}\bar J^i=(ab^i)$. Thus successive quotients for $i\ge1$ have length at most $t$.

Starting from $A_1=\mathfrak m$, (10) and single steps give
```math
  \begin{array}{c|ccccc}
    j & 3&5&7&9&11\\ \hline
    d_j:\ \mathfrak m J^{d_j}\subseteq A_j&2&4&5&7&8 .
  \end{array}
```
Indeed four single costs suffice for an advance of five at any used starting index, since $s\le4$. Therefore the nullity of multiplication by $c_*$ on $T/A_j$ satisfies
```math
           \nu_j=\dim T/(A_j,c_*)\le u+(d_j-1)t .
```
On $A_{j-2}/A_j$ this multiplication squares to zero, so $t_j-t_{j-2}\le2\nu_j$. Summing gives
```math
               t_{11}\le 1+2(6+10+12+16+18)=125<148 .
```
This final contradiction proves the theorem. $\square$
