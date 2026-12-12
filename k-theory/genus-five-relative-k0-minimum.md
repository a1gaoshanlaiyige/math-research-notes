# The first failure of pointwise relative $K_0$ is in genus five

> **导读**　把一条曲线放到每个有限局部底环上，取约化以后消失的向量丛 $K_0$ 类。只保留每次测量所得的抽象群，不记录测试环之间的箭头。这些数据在亏格至多四时能恢复雅可比簇的几何 $p$ 阶群概形；亏格五时就不再够了。
>
> 反例是两条 $\mathbf F_5$ 上的超椭圆曲线。两边所有 Frobenius 幂的整初等因子都相同，然而模 5 后，$F^3$ 和 $V^3$ 的两条像直线在一边重合、另一边不同。只加一张箭头 $T\mapsto T^5$ 就能看出差异，最短的这种圆盘是 $\mathbf F_5[T]/T^{26}$。这里的最小亏格限于**相对**群；这两条曲线的绝对 $K_0$ 本来就不同。本文未经同行评议。

## 1. The measurements and the result

For a smooth projective geometrically connected curve $X$ over a finite field $k$ of characteristic $p$, let $J_X$ be its Jacobian. For a finite commutative local $k$-algebra $R$ with residue field $\kappa$, record the abstract group
```math
H_X(R)=\ker\{K_0(X_R)\longrightarrow K_0(X_\kappa)\}.
```
Here $K_0$ is ordinary integral $K$-theory of vector bundles. The isomorphisms between two lists of measurements need not form a natural transformation.

**Theorem.**

1. For genus at most four, the pointwise measurements determine $J_X[p]$ over $\bar k$, as a group scheme without polarization. In fact the underlying linear-algebra statement works for every principally polarized abelian variety of dimension at most four.
2. The bound is best possible. Over $k=\mathbf F_5$, let $C,D$ be the smooth projective models of $y^2=f(x)$ with the following coefficient lists, **constant term first**:
```math
\begin{array}{c|rrrrrrrrrrrrr}
 &0&1&2&3&4&5&6&7&8&9&10&11&12\\ \hline
 C&4&4&4&3&4&2&3&4&1&1&0&0&1\\
 D&3&3&1&3&2&2&3&0&4&0&1&0&1
\end{array}
```
These are genus-five curves with $H_C(R)\simeq H_D(R)$ for every test $R$. Their geometric $5$-torsion group schemes are not isomorphic.
3. On $k[T]/T^h$, add the pullback by $T\mapsto T^5$ to the measurement. The smallest $h$ that distinguishes this pair is $26$.

The measurements in part 2 remain equal after every finite extension of the constant field. They do **not** include $J_X(\kappa)$. Already $\#J_C(k)=3076$ and $\#J_D(k)=3856$, as follows by evaluating the polynomials in §3 at 1.

We recall the input from [*One infinitesimal test for the point groups of a Barsotti–Tate group*, Theorem A and §7](universal-infinitesimal-probes-and-newton-inversion.md). Determinant and the formal Picard group identify $H_X(R)$ with the kernel of reduction on Jacobian points. For fixed genus, all its pointwise isomorphism types are equivalent to the elementary divisors of all $F^m$ on the contravariant Dieudonné lattice $M$ of $J_X[p^\infty]$. Equivalently one can use
```math
L(m,t)=\operatorname{length}_{W(k)} M/(F^m M+p^t M),\qquad m,t\ge1.
\tag{1}
```
The genus itself is read on the dual numbers. Extending a perfect field does not change these lengths. In our examples we will obtain the single formula
```math
L(m,t)=\min\{5m,\ 10t,\ 2m+5t-2\}.
\tag{2}
```

## 2. The lower bound

Work over an algebraically closed field. By [Kraft's classification, as recalled by Pries–Ulmer, §3.2](https://ftp.gwdg.de/pub/EMIS/journals/NYJM/j/2021/27-27p.pdf#page=6), the module modulo $p$ is described by a multiset of primitive cyclic binary words of total length $2g$. We read in the direction of the arrows: a 0 gives a forward $F$-edge, a 1 a backward $V$-edge. All indicated coefficients can be taken to be 1. Duality interchanges the two letters, so the multiset is invariant under simultaneous complementation. Constant one-letter words occur in pairs and split off integrally by the connected–étale splitting and its dual. Their multiplicity is detected by the stable rank of $F$ modulo $p$; remove them.

The ranks modulo $p$ of $F^m$ count all-zero windows of length $m$. Successive differences give the lengths of the zero runs, and the one runs have the same lengths by duality. For remaining half-height at most four, the only ambiguities are the following, where a comma denotes direct sum. We give bounds on
```math
r_m=\operatorname{rank}\big((F^m/p)\bmod p\big)
```
for $m$ longer than all zero runs. These ranks count the elementary divisors of valuation exactly 1.

| Half-height | Zero runs | Words | $r_4$ | $r_5$ when needed |
|---|---|---|---|---|
| 3 | 2,1 | 0011, 01 | 0 or 1 | |
| 3 | 2,1 | 001, 011 | 2 | |
| 4 | 2,1,1 | 0011, 01, 01 | 0 or 1 | |
| 4 | 2,1,1 | 001, 011, 01 | 2 | 1 |
| 4 | 2,1,1 | 00101101 | 2 | 0 |
| 4 | 3,1 | 000111, 01 | 2 or 3 | |
| 4 | 3,1 | 0001, 0111 | 4 | |

Here is a direct check of exhaustiveness. One run is forced; equal-length runs give repetitions of the same primitive word. With two distinct lengths, placing both zero runs on a single cycle cannot be self-dual: the two distinguished long runs would have to be interchanged by a half-turn, impossible on the four runs in cyclic order. On different cycles the two pairings give the table. With lengths $2,1,1$, if the two long runs belong to the same cycle it must be self-dual; it either has two runs or all six, with the long runs opposite. If it has two runs the others are alternating. The other possibility is that the long runs belong to separate dual cycles; each then pairs with a single short run. This gives the three entries.

To verify the bounds for **arbitrary integral lifts**, lift each source (a transition from 1 to 0) freely. Along the zeros use its successive $F$-images up to, but not including, the sink; along the ones use its successive $V$-images backwards including the sink. These vectors are a basis by reduction. Now $F$ uses the canonical edges with costs 0 and 1, the latter meaning a factor $p$, since $FV=p$. Only at the last zero of each run can it also make an arbitrary jump with cost at least 1. The same description applies to iterates because Frobenius preserves valuations.

A cost-one path without jumps gives a distinct pivot for each window with exactly one 1. If the source column has $j$ consecutive zeros ahead and the destination row has $a$ consecutive zeros just behind, such an entry has $j+a=m-1$. A path with one jump requires $j+a\ge m$: the step spent jumping was itself the last zero. Thus the indicated pivots give a triangular minor, unaffected by jumps. When the longest zero run has length two and is unique, the only possible jump entry for $m=4$ is from the start to the end of that run. In the rows of the table with two canonical pivots one of these pivots already uses that column or that row, so the extra entry cannot raise the rank. No jump is possible for $m=5$. For the length-three case and $m=4$, the column with $j=3$ and row with $a=3$ together cover all possible jump entries except the single entry $j=a=2$. In the penultimate row the two canonical pivots also lie in that column or row. In the last row there are four canonical pivots; the possible jumps lie in the corresponding four rows or columns, since the unique length-three run is in 0001. This proves the table. Its entries distinguish every ambiguity, proving part 1.

## 3. A short certificate on the two curves

Both polynomials are squarefree (Euclidean algorithm against the derivative). The degree and the two points over infinity give genus five. Write
```math
P_X(T)=\det(1-TF\mid M[1/5])=\sum_{i=0}^{10} c_iT^i .
```
Over the prime field the operator is linear. We use the usual Weil polynomial of the Jacobian: $P_X$ is the numerator of the zeta function of the curve. One can also use just the annihilating polynomial supplied by Frobenius on the Jacobian: the Newton slopes below force both degree-five factors on $M[1/5]$, since $v_5(\det F)=5$.

For $i=1,\dots,5$ the values $\#X(\mathbf F_{5^i})-(5^i+1)$ are
```math
 C:(0,0,0,0,-250),\qquad D:(0,10,0,50,-250).
```
For reproducibility these counts require only the following finite loop. For $i=1$ use the prime field; for $i=2,3,4,5$ respectively use $Z^i=b_i(Z)$ with $b_i=3+Z,2+Z,2+Z+Z^2,2+Z$. Irreducibility can be tested by division by all monic polynomials of degree at most $\lfloor i/2\rfloor$. In each field, start the sum at 1 for the extra point at infinity. For every polynomial representative of degree less than $i$, add 0 if the value of $f$ is zero and otherwise add its $(5^i-1)/2$ power, read as the integer $+1$ or $-1$.

By the logarithmic derivative and the functional equation,
```math
\begin{array}{c|rrrrrr}
 & c_0&c_1&c_2&c_3&c_4&c_5\\ \hline
 C&1&0&0&0&0&-50\\
 D&1&0&5&0&25&-50
\end{array}
\qquad c_{10-i}=5^{5-i}c_i\quad(0\le i\le5).
\tag{3}
```
The slopes are $2/5$ and $3/5$, each with multiplicity five.

For the mod-5 computation identify the Dieudonné module with de Rham cohomology by [Oda's theorem](https://sanathdevalapurkar.github.io/files/frobenius-de-rham.pdf#page=2). Put $Q=H^1(X,\mathcal O_X)$, with basis $x^{-j}y$, $1\le j\le5$, on the two affine charts above the complements of $\infty,0$. The forms $x^{i-1}dx/y$ are the dual basis up to a common scalar. They identify the Hodge subspace $\operatorname{im}\bar V=\ker\bar F$ with $Q^\vee$. Bars denote reduction modulo 5. We use $\langle \bar F u,w\rangle=\langle u,\bar Vw\rangle$ with the alternating cup pairing.

Write $b=f^2$, with subscripts denoting coefficients and with missing coefficients zero. The action $H$ of $\bar F$ on $Q$ and the map $K$ from $\ker H$ into the Hodge subspace induced by $\bar F$ are
```math
 H_{ij}=b_{5j-i},\qquad
 K_{ij}=\sum_{a=0}^{i}(i-a+a/2) f_a b_{5j+i-a}.
\tag{4}
```
The second matrix is used only on $\ker H$ and a common sign or scalar is immaterial. Indeed the fifth power of the $j$-th cocycle is $x^{-5j}b\,y$. On a combination in $\ker H$ the middle negative powers $-1,\ldots,-5$ vanish. The derivative of the nonnegative part times $y$ gives the form, since the total differential is zero. Differentiating $x^h y$ gives $(hx^{h-1}f+x^hf'/2)dx/y$. This is the two-chart calculation of the [Hasse–Witt triple, Proposition 5.1](https://academic.oup.com/imrn/article/2024/23/14369/7848949).

Here are small checks on (4). Use column vectors and let $e_i$ be the coordinate vectors. In both cases the ranks of $H,H^2,H^3$ are $3,1,0$. Choose $X_0,Y_0$ as in the table. The vectors $X_0,HX_0,H^2X_0,Y_0,HY_0$ are a basis, $H^2Y_0=0$. Write $v=K H^2 X_0$ and $z=K H Y_0$.
```math
\begin{array}{c|cc}
 & C & D \\ \hline
 X_0&e_2&(4,4,0,0,0)^t\\
 Y_0&e_1&(4,1,3,2,3)^t\\
 v&(0,1,3,0,0)^t&(1,4,2,1,0)^t\\
 z&(2,0,0,2,2)^t&(1,3,4,2,4)^t\\
 K H^2&vv^t&vz^t
\end{array}
\tag{5}
```
In particular $\operatorname{im}\bar F^3$ is the line of $v$. By adjointness $\operatorname{im}\bar V^3$ is the line of $v$ on $C$ and the line of $z$ on $D$. Their intersection dimensions are 1 and 0, a geometric distinction.

Choose lifts $x_0,y_0$ of $X_0,Y_0$ in $M/5M$. After adjustments preserving the displayed Jordan chains up to a change of generators we have
```math
 \bar F^3x_0=-\bar V^j x_0,\qquad
 \bar F^2 y_0=-\bar V^k y_0,\qquad
 (j,k)=\begin{cases}(3,2)&C,\\(2,3)&D.\end{cases}
\tag{6}
```
Indeed adjointness and (5) give the equality with exponent 3 directly. For the other equality it suffices first to test against $w\in\ker H^2$, using $\langle w,\bar V^2 u\rangle=\langle \bar F^2w,u\rangle$ and $\bar F^2w=K H w$ in the Hodge subspace. For $C$ this says $w^tz=Y_0^t K H w$; for $D$ it says $w^tv=X_0^t K H w$. Both follow on the basis $HX_0,H^2X_0,Y_0,HY_0$. The possible error is therefore in the line of $\operatorname{im}\bar V^3$. For $C$ add a suitable multiple of $\bar F x_0$ to $y_0$; for $D$ add a suitable multiple of $\bar V y_0$ to $x_0$. This kills the error because $\bar F\bar V=\bar V\bar F=0$.

## 4. Where the two slopes are glued

The step from (6) to *all* integral Smith data is essential. The binary words by themselves only give ranks modulo $p$.

In this section $p=5$. Each slope factor of (3) is irreducible over $\mathbf Q_p$, since a root has valuation of denominator 5 and each slope occurs five times. Thus $M[1/p]$ is the sum of two one-dimensional spaces over totally ramified degree-five fields, with $F$ acting by field multiplication. Write $P_i,Q_i$ for the tails of valuation at least $i$ on the first and second spaces, respectively. These subscripts refer to **integral** valuations, with $p$ of value 5. Normalize the two spaces separately so the minima on projecting $M$ are both zero. Each graded piece is one-dimensional over $\mathbf F_p$, and $F,V$ increase the two valuations by $(2,3)$ and $(3,2)$ respectively. In particular on the first space
```math
 \frac{F^5}{p^2}\equiv -\frac{c_5}{p^2}=2
             \pmod{\text{maximal ideal}} .
\tag{7}
```
Indeed, in the characteristic polynomial of $F$ only $F^{10}$ and $c_5 F^5$ have the minimum value 20.

Lift the adjusted sources of (6) to $x,y\in M$. Then
```math
 F^3x=-V^j x+pR,\qquad F^2y=-V^k y+pS,
 \qquad
 \begin{pmatrix}R\\S\end{pmatrix}
 \equiv\begin{pmatrix}a&b\\ c&d\end{pmatrix}
       \begin{pmatrix}x\\y\end{pmatrix}
                  \pmod{FM+VM}.
\tag{8}
```
The coefficients on the right are in $\mathbf F_p$, since the sources give a basis of $M/(FM+VM)$ by the Jordan chains in §3. Terms in $FM+VM$ have both values at least 2.

Write $\nu_1,\nu_2$ for the valuations and put $u=\nu_1(x),v'=\nu_1(y)$. Then $\min(u,v')=0$. In the second relation of (8), the first-space values of $F^2y,V^k y$ are $4+v',3k+v'$. Thus $v'\ge1$ and $u=0$. In the first relation $6$ and $3j$ are both at least 6, so $\nu_1(R)\ge1$, giving $a=0$. If $\nu_1(R)\ge2$, applying $F^2$ to that relation shows
```math
      F^5x\equiv -{\bf1}_{j=2}\,p^2x\pmod{P_{11}}
```
on the first space, contradicting (7). Thus $\nu_1(R)=1$, $b\ne0$, and $v'=1$. Now $\nu_1(S)=0$, so $c\ne0$. Applying $F^2$ once more to the first relation gives the more precise residue
```math
                      bc=2+{\bf1}_{j=2}.
\tag{9}
```
In fact $pF^2R$ equals $b pF^2y$ modulo $P_{11}$, and the latter equals $bc p^2 x$ there.

For the second space, $F^3x,V^j x$ have values $9+\nu_2(x), 2j+\nu_2(x)$. For $C$ this gives $\nu_2(R)=1+\nu_2(x)$. Therefore $\nu_2(y)$ cannot be zero, since $a=0,b\ne0$; it follows that $\nu_2(x)=0$ and $\nu_2(y)=1$. For $D$ we have $5+\nu_2(R)=4+\nu_2(x)$, so $\nu_2(x)\ge1$, $\nu_2(y)=0$, and $\nu_2(R)=0$. Hence $\nu_2(x)=1$. In these arguments a zero projection has infinite value; the conclusions also exclude this possibility by the minimum-zero condition and $b\ne0$.

We claim
```math
 P_2\oplus Q_2\subset M\subset P_0\oplus Q_0,
 \qquad M/(P_2\oplus Q_2)\ \text{is the graph of an isomorphism}\
 P_0/P_2\longrightarrow Q_0/Q_2 .
\tag{10}
```
The graph assertion follows from the values of $x,y$ once the inclusion is proved. At simultaneous grade 2 the images of $Fx$ and either $Vx$ for $C$ or $Vy$ for $D$ give the two coordinate directions. At grade 3 for $C$ use $Fy,Vy$. For $D$ the two elements $Fy,Vx$ both have values $(3,3)$; suppose $Fy-\lambda Vx$ has both values at least 4 for a scalar unit $\lambda$. Applying $V$ gives
```math
                  p y-\lambda V^2 x\in P_7\oplus Q_6 .
```
The second projection of $F^3x=-V^2x+pR$ then gives $b\lambda=1\bmod p$. But on the first projection this cancels the entire grade 6 in the same relation, impossible since $\nu_1(F^3x)=6$. This proves independence. Applying $F$ to a pure leading first coordinate and $V$ to a pure leading second coordinate now gives the corresponding directions two grades higher. By completeness all simultaneous tails from grade 2 on are in $M$, proving (10).

## 5. Counting the overlap

We give the length calculation for clarity. The first projection of $F^mM$ is $P_{2m}$ and the pure second-coordinate intersection is $Q_{3m+2}$ by (10); similarly for the other coordinate. The corresponding indices for $p^tM$ are translated by $5t$.

If $2m+2\le5t$, one can erase the first component of every element of $p^tM$ with a pure element of $F^mM$. Thus
```math
 F^mM+p^tM=F^mM+(0\oplus Q_{5t}),\qquad
 L(m,t)=5m-(3m+2-5t)_+ .
```
If $3m\ge5t+2$, erase the second component in the opposite direction to obtain
```math
 L(m,t)=10t-(5t+2-2m)_+ .
```
Both agree with (2) in the indicated ranges. Otherwise $2m\ge5t-1$ and $3m\le5t+1$, forcing $m\le2$. The only positive integral pair is $(2,1)$, for which $\bar F^2$ has rank $\operatorname{rank}H=3$, giving length 7. This finishes (2) and part 2.

## 6. The shortest disk with the fifth-power substitution

We use [*Sharp Verschiebung cutoffs and two pullbacks on a single disk*, §2](linear-verschiebung-rigidity-and-two-pullbacks.md). Over the prime field the marked group for $h=p^{r-1}+1$ determines $(M/V^rM,V)$, and for $h\le p^r$ all summands of the marked group are given by such quotients of lengths at most $r$. Here our $p$-divisible groups are connected, since all slopes are positive. The covariant curve lattice agrees with our $M$ by the principal polarization and the triviality of coefficient Frobenius on $\mathbf F_p$.

For $r=2$ the data are the same. Indeed the two successive quotients are copies of $Q=M/VM$, and for basis lifts $u_i$, with $v_i=Vu_i$, the entire presentation is
```math
 Vu_i=v_i,\quad Vv_i=pv_i=0,\quad
 pu_i=\sum_j H_{ji}v_j .
```
There are no additional relations by order, and $H$ has the same Jordan form on both sides. Thus no $h\le25$ works.

At $r=3$, solving $Vw=pu$ in $M/V^3M$ recovers $F$ on $M/V^2M$: the ambiguity in $w$ is exactly $V^2M/V^3M$. Since $H^3=0$ the data therefore yield
```math
         D_0:Q\longrightarrow Q,\qquad D_0=V^{-1}F^3,
\tag{11}
```
where $V^{-1}$ is applied to $VM/V^2M$ with values in $M/VM$. This is well defined since $F^3(VM)\subset V^2M$. Write $X,Y$ for the classes of the adjusted $x,y$ in $Q$. By (8) and $a=0$,
```math
 D_0 X=b H Y+\eta H^2X,\qquad D_0Y=c H^2X,
 \qquad D_0(HQ)=0
```
for some scalar $\eta$. Indeed $D_0 X=FR\bmod VM$, $D_0Y=F^2 S\bmod VM$, and $D_0$ commutes with $H$.

There are now two intrinsic maps between lines
```math
 Q/\ker H^2 \ \longrightarrow\
 (\ker H\cap HQ)/H^2Q \ \longrightarrow\ H^2Q .
```
The first is induced by $D_0$; the second sends $H w$ to $D_0w$. The displayed formulas show that they are well defined, as $D_0$ kills $\ker H+HQ$. Their composite is $bc$ times the canonical isomorphism $H^2$. By (9) the scalar is 2 on $C$ and 3 on $D$. This separates the two marked groups at $h=26$, proving part 3.
