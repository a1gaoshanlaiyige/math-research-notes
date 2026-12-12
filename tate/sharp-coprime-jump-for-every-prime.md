# A sharp coprime jump for every prime extension degree
## Integer triples and cubic, quintic, and higher phases on simple ordinary varieties

> **导读**　对任意固定素数 r，即使把维数限为与 r 互素，r 次扩域仍可把生成算术 Tate 类所需的自幂门槛从 1 提到与维数平方根同阶。本文处理 r≥5：三个点组成的子集与两个点组成的子集之间的关联矩阵，产生恰好一个 r 阶余类；再通过圆分方向投影避免非零相位相互抵消。本文为研究稿，未经同行评议。

Fix a prime r. Can extension of the base field by degree r make it much harder to generate the arithmetic Tate classes on self-powers, even in **dimension prime to r**?

Use $J_t(X)$ for the least positive integer j such that, after extending the finite field by degree t, the rational $\ell$-adic arithmetic Tate classes on $X,\ldots,X^j$ generate those on all self-powers. We require that $\ell$ differ from the characteristic. Use linear combinations, cup products, and pullbacks and pushforwards by homomorphisms over the indicated field. Intermediate powers are unrestricted. Arbitrary correspondences are not inputs. This is a generation question, not a claim about algebraicity.

**Theorem.** For every prime r there is a positive integer $c_r$ prime to r such that the following holds. For every sufficiently large m prime to r, in dimension $g=c_r m$ there are ordinary principally polarized geometrically simple varieties over a positive-density set of prime fields with

```math
J_t(X)=
           \begin{cases}
                 1 & r\nmid t,\\
                 J_r(X) & r\mid t,
           \end{cases}
              \qquad              J_r(X)\asymp_r\sqrt g.             \tag{1}
```

All positive powers preserve distinctness of the Frobenius roots. In particular the homomorphisms do not increase on extension. For $r\ge5$ we can take

```math
c_r=\frac{r-1}{2}\,\frac{(r+2)!}{r}\,b^2,
 \qquad
       \operatorname{Gal}(K/\mathbf Q)=S_{r+2}\times
                  \mathbf F_r^\times\times C_m\times C_b^2,            \tag{2}
```

where K is the Frobenius splitting field and b is a sufficiently large fixed prime depending on r. For these r a common positive-density prime set works for any finite list of the indicated m.

The cases $r=2,3$ are the [odd-dimensional quadratic construction](odd-dimension-nonsolvable-jump.md) and the [ordered-edge cubic construction](coprime-cubic-full-jump.md). We prove (1) for all $r\ge5$. The growth order is sharp by the [general square-root bound](quadratic-extension-amplification.md), §2. In contrast, for [solvable splitting groups](coprime-dimension-obstruction.md) even a strict increase in this coprime situation is impossible for $r\ge5$.

**What must be arranged.** A single missing congruence class will cost order $\sqrt m$. This needs three ingredients. First, the lattice of relations on triples on $r+2$ points has a discriminant group of order r at r. Second, a cyclic character of a point stabilizer detects its generator, even though the total number of labels is prime to r. Finally, the $r-1$ Galois conjugations on the r-th roots of unity have to be accounted for: allowing independent residues in the different directions would let large contributions cancel in the original field, spoiling $J_1=1$. One signed projection isolates precisely the direction seen by the character.

## 1. A lattice on triples

Write $n=r+2$, $G=S_n$ acting on
$I=\mathbf F_r\sqcup\{a,b_0\}$. Use $h:i\mapsto i+1$ fixing the two extra points,
$H=\langle h\rangle$, $\kappa=(a\,b_0)$, and $\Lambda=G/H$.
Denote the two-element and three-element subsets by $\mathcal P,\mathcal T$.
Let D send a triple to the sum of its three pairs, and put

```math
M=\ker(D:\mathbf Z^{\mathcal T}\to\mathbf Z^{\mathcal P}),
       \qquad U=M\otimes\mathbf Q.
```

Use the dot product and write $M^*$ for the dual lattice inside U. A subscript $(r)$ means localization at r.

**Triple lemma.** The quotient $M^*_{(r)}/M_{(r)}$ has order r. The radical of the dot product on $M/rM$ is the constant line $\mathbf F_r\mathbf1$ in the triple coordinates. If $c\in M$ has nonconstant reduction, its G-translates span $M_{(r)}$ over $\mathbf Z_{(r)}$.

To see this, let B send a pair to the sum of its points. We have

```math
DD^{\rm t}=(n-4)I+B^{\rm t}B,\qquad
   BB^{\rm t}=(n-2)I+\mathbf1\mathbf1^{\rm t}.
```

Thus the three eigenvalues of $DD^{\rm t}$ are $n-4,2(n-3),3(n-2)$, the last one simple. The determinant has r-adic valuation one. D is surjective over $\mathbf Z_{(r)}$: the square of the gcd of its full minors divides this determinant by Cauchy–Binet. Hence projecting the ambient unimodular lattice onto U gives $M^*_{(r)}$, with kernel $D^{\rm t}\mathbf Z_{(r)}^{\mathcal P}$. Indeed M is primitive and every functional on it extends; the transpose image is primitive by surjectivity. Applying D identifies the resulting discriminant quotient with the cokernel of $DD^{\rm t}$. Its order proves that the radical is one-dimensional; the constant vector belongs to it since each pair lies in exactly r triples and $D^{\rm t}\mathbf1=3\mathbf1$.

For three disjoint transpositions $(i_j\,k_j)$, form the alternating sum of the eight triples obtained by choosing one point in each pair. Such vectors belong to M and generate it over the integers. Here is a short triangular proof. Number the points $1,\ldots,n$. For every triple $s_1<s_2<s_3$ with $s_j\ge2j$, pair each $s_j$ successively to an unused smaller point outside the triple. The triple itself is the unique largest term with coefficient one in its alternating sum. The number of these triples is $\binom n3-\binom n2$, by reflecting a binary word at the first prefix with more chosen than unchosen entries. The unit triangular minor and the rank of M prove the assertion. For c as in the lemma some alternating sum pairs with c nontrivially modulo r. Applying the corresponding product of $1-(i_j\,k_j)$ to c gives that alternating sum times this unit, up to sign. All such sums are G-conjugate up to sign. This proves the lemma.

### Two copies with different symmetries

Take $C_+,C_-\in M^H$ as follows.

* Put $d_{ij}=\mathbf1_{i-j=\pm1}-\mathbf1_{i-j=\pm2}$ for distinct finite points. Use $C_-(i,j,a)=d_{ij}$, $C_-(i,j,b_0)=-d_{ij}$, zero elsewhere.
* On finite triples take X to be the difference of the two H-orbit indicators of $\{0,1,2\}$ and $\{0,1,3\}$. Put $C_+=2X$ on these finite coordinates,
$C_+(i,j,a)=C_+(i,j,b_0)=-\sum_k X(i,j,k)$, and zero on triples containing both extra points. As usual repeated indices contribute zero.

The two finite orbits are distinct even for $r=5$. In the second construction the total of X is zero, so its sum at each finite point is zero by transitivity. This proves the incidence conditions; the first construction uses $\sum_j d_{ij}=0$. Both vectors have nonconstant reduction, and $\kappa C_\pm=\pm C_\pm$.

Let J on $\mathbf Z^\Lambda$ denote right multiplication by $\kappa$, commuting with the left G-action. Use the maps

```math
f(u)_{gH}=\langle u,g C_+\rangle,\qquad
         X_-(z)=\sum_{gH}z_{gH}\,g C_- .                             \tag{3}
```

Then f is injective, $Jf=f,\ X_-J=-X_-$. Their range and domain here are over $\mathbf Q$ unless integral conditions are indicated. The coordinate sum of $f(u)$ vanishes because $\sum g C_+$ is invariant and belongs to U.

## 2. Detecting the missing class with an actual character

Fix representatives $k_i$ for $i\in\Lambda$. Use $\chi:H\to\mathbf F_r$, $\chi(h)=1$, additively, and put

```math
s(g,i)=\chi(k_{gi}^{-1} g k_i).
```

For a weight vector S on $\Lambda$ define $\epsilon(g)=\sum_i S_i s(g,i)$.
We construct a nonnegative integral S, fixed by H and $\kappa$, giving the following properties:

```math
\begin{gathered}
   \epsilon(g)\text{ depends only on }gH,\qquad
   \epsilon(g\kappa)=\epsilon(g),\\
   A(e_{gH})=gS\quad\Longrightarrow\quad A J=A,\qquad A f=0,\\
   u\longmapsto \epsilon f(u)\quad\text{identifies}\quad
                      M^*_{(r)}/M_{(r)}\simeq\mathbf F_r .             \tag{4}
 \end{gathered}
```

The last expression means the dot product of the residue row with $f(u)$ reduced at r.

First choose an integral vector d on triples supported on $\{0,1,2,a,b_0\}$. On this five-point set use coefficient $-2$ if a triple contains zero or two extra points, and 1 if it contains one. Then $Dd=-6e_{\{a,b_0\}}$. Consequently $(1-h)d$ belongs to M. By the triple lemma we may multiply d by an integer prime to r, continuing to denote it by d, so that

```math
(1-h)d=\sum_i n_i g_i^{-1} C_+,\qquad n_i\in\mathbf Z .
```

In particular $\sum d_T\not\equiv0\bmod r$. Start with

```math
S=(1+\kappa)\sum_i n_i\sum_{u\in H} e_{u g_iH}.
```

Add a sufficiently large multiple of $\mathbf1$ to make S nonnegative. This addition does not affect $\epsilon$, since $\sum_i s(g,i)$ is a homomorphism $S_n\to\mathbf F_r$, necessarily zero. Nor does it affect $Af$.

The sums over H count multiplicities. On each free H-orbit the cocycle exponents for the generator sum to zero by $h^r=1$, and fixed points occur with multiplicity r. Thus $\epsilon(h)=0$. Similarly $\epsilon(\kappa)=0$ by invariance of S and invertibility of two. The cocycle relation proves both invariances of $\epsilon$. We have $AJ=A$. In the H coordinate of $Af(u)$, the vector paired with u is

```math
2\sum_{v\in H}v\sum_i n_i g_i^{-1} C_+
                       =2\sum_{v\in H}v(1-h)d=0 ;
```

this follows by inverting the double cosets with multiplicities, using $\kappa C_+=C_+$. Equivariance proves $Af=0$.

Finally form $V=\sum_{gH}\epsilon(g)\,g C_+$ modulo r, or lift its coefficients arbitrarily to obtain an element of M. We claim

```math
V\equiv 2\sum_{x\in\Lambda} k_x
                   \sum_{u\in H}\chi(u)\,u(1-h)d
        \equiv 2\sum_{g\in G}g d
        = 2\cdot 3!(r-1)!\left(\sum_T d_T\right)\mathbf1\bmod r.       \tag{5}
```

For the first equality, expand the term belonging to $g_i$. Replace $s(g,v g_i H)$ by
$\chi(k_{g v g_i H}^{-1}g v g_i)-\chi(k_{v g_i H}^{-1}v g_i)$.
The second part vanishes after summing $g C_+$. In the first part $g v g_i$ runs through G exactly once as $g=k_x$ and $v\in H$ vary. Write it as $k_y u$; then $g C_+=k_y u g_i^{-1} C_+$. The additional $\kappa$ contribution gives the same answer. This proves the first equality. For the second use $\sum\chi(u)u(1-h)=\sum u$ modulo r in the H group ring. The last equality uses transitivity on triples.

The result is a nonzero vector of the radical. Pairing any lift of V with $M^*_{(r)}$ gives a well-defined map modulo r, zero on $M_{(r)}$ and not identically zero: V is not in $rM_{(r)}$. This proves (4).

## 3. A single residue, despite all the cyclotomic conjugates

Let $\alpha$ generate $\mathbf F_r^\times$, $q=(r-1)/2$. The q coordinates indexed by $i=0,\ldots,q-1$ are understood by signed continuation: $u_{i+q}=-u_i$. Write $W u_i=u_{i+1}$, so $W^q=-1$, and use an independent cyclic shift $Z u_j=u_{j+1}$ on $j\in C_m$.

We need to separate the r-local obstruction from all other integral restrictions. Define full lattices in U:

```math
M_-=X_-(\mathbf Z^\Lambda),\qquad
 N=\{u:f(u)\in\mathbf Z^\Lambda\},\qquad
 N_0=\{u:\exists z\in\mathbf Z^\Lambda,\ 
                   (1+J)z=f(u),\ X_-(z)=0\}.
```

We have $2N\subset N_0\subset N$ by taking $z=f(u)$; $J$ permutes the labels in pairs with no fixed point. Thus

```math
(M_-)_{(r)}=M_{(r)},\qquad (N_0)_{(r)}=N_{(r)}=M^*_{(r)}
```

by the triple lemma. The image under $X_-$ of the integral kernel of $1+J$ is exactly $2M_-$, because that kernel is $(1-J)\mathbf Z^\Lambda$. Choose an integer $d_0>0$ prime to r with $d_0N\subset 2M_-[1/r]$, by clearing denominators away from r.

Take an integer polynomial $E(W)$ of degree less than q reducing modulo r to

```math
q^{-1}\sum_{i=0}^{q-1}\alpha^i W^i .
```

On the signed coordinates in characteristic r this is the projection to the line $(\alpha^{-i})_{i=0}^{q-1}$: its value at index k is $\alpha^{-k}q^{-1}\sum_i\alpha^i u_i$. This works since $\alpha^q=-1$.

Choose $Q(Z)=\sum_{j=2}^{m-3}\sigma_j Z^j$ with coefficients $\pm1$ and $|Q(\rho)|\asymp\sqrt m$ on the unit circle by the [flat Littlewood theorem of Balister et al.](https://annals.math.princeton.edu/2020/192-3/p06). Set

```math
P=d_0\bigl(1-Z E(W)+r Q(Z)\bigr).
```

On the simultaneous cyclic and signed modes the absolute values of P are $\asymp_r\sqrt m$ for sufficiently large m.

For integer arrays z on $\Lambda\times\{0,\ldots,q-1\}\times C_m$ consider the equation

```math
f X_-(z)=P(1+J)z.                         \tag{6}
```

The maps in (3) act on individual rows (a fixed i and j). We have

```math
(1+J)z=f(u),\qquad X_-(z)=P u                     \tag{7}
```

for unique u with rows in N, since P is invertible and f injective. Every row of z has total zero by (7).

Here are the precise conditions on u. First $X_-(z)=P u$ lies in
$M_-\cap 2M_-[1/r]=2M_-$. We may subtract an integral vector in the kernel of $1+J$ to set $X_-$ to zero, so $u\in N_0$ rowwise. Conversely for such u, equation (7) has an integral solution if and only if $P u\in 2M_-$ rowwise. Indeed take lifts defining $N_0$ and then add the required kernel vectors. This last membership is already true away from r by the choice of $d_0$, and at r it simply tests the discriminant quotient (4).

Write $\delta(u)=\epsilon f(u)$. Modulo r the test becomes

```math
(1-Z E(W))\delta(u)=0
    \quad\Longleftrightarrow\quad
              \delta(u_{i,j})=\alpha^{-i}d\quad(d\in\mathbf F_r
                                  \text{ independent of }i,j).       \tag{8}
```

The equivalence follows by applying the projection and its complement. All d occur, since $N_0$ maps onto the quotient at r. For any lift z one has

```math
\epsilon z_{i,j}=\tfrac12\delta(u_{i,j}),\qquad
              \sum_{i,j}\alpha^i\epsilon z_{i,j}=\tfrac12qm d ,
                                                                         \tag{9}
```

using $\epsilon J=\epsilon$. This last quantity is nonzero exactly when d is nonzero.

### Width consequences

If d is nonzero, every row of u is nonzero in a fixed lattice. Parseval for the two commuting shifts in (7) gives

```math
\sum_{i,j}\|X_-(z_{i,j})\|^2
        \gg_r m\sum_{i,j}\|u_{i,j}\|^2\gg_r m^2,
      \qquad              \max|z|\gg_r\sqrt m .
```

Conversely for $d=1$ choose fixed representatives of the q residues in $N_0$, repeated in j. Since $Q(1)=O(\sqrt m)$, the target values $P u\in 2M_-$ are $O_r(\sqrt m)$. Lift a lattice basis of $2M_-$ in $\ker(1+J)$ and extend linearly. Together with the fixed $N_0$ lifts this gives a solution of width $O_r(\sqrt m)$.

For $d=0$, u varies independently by row in the single lattice $N_0\cap\ker\delta$. Use a fixed basis of this lattice in single rows. The output $P u$ for each such input takes values in a fixed finite set, since every coefficient of P is bounded independently of m. Lift them as above, taking zero for zero. Add any fixed integral basis for the common row kernel of $1+J,X_-$. Thus all zero-residue solutions of (6) are generated in some width $B_0(r)$ independent of m.

## 4. Signs and width one

Fix a positive integer l independent of m, to be specified in §5. Let

```math
\mathcal L=f X_- - P(1+J).
```

This is a matrix of bounded integral coefficients with cyclic and signed shifts. Define integers $L_{d,i,e}$, $d\in\Lambda,\ 0\le i<q,\ 0\le e<m$, by

```math
(\mathcal L z)_{H,0,0}
                          =\sum_{d,i,e} L_{d,i,e}\,z_{d,i,e}.
```

Other rows are its left G-translates and cyclic and signed shifts. For $i\ne0$ the coefficients are supported on $e=1$. The flat segment $2\le e\le m-3$ has, at $i=0$,

```math
L_{d,0,e}=-d_0 r\,\sigma_e
                        (\mathbf1_{d=H}+\mathbf1_{d=\kappa H}).
```

Take a positive multiple C of l exceeding $l\max|L_{d,i,e}|$ uniformly in m.

Add two square coordinates x and y in $C_b$ for a new prime b. The following rule specifies a mask N of zeros and ones on the enlarged array. Choose b greater than $r,B_0(r),2C,\max S_i$, and so large that $b-1>2C|\Lambda|$.

* In the **vertex row** $e=m-1,\ i=0$ select the first $S_{a^{-1}H}$ x-values $1,\ldots,S_{a^{-1}H}$ for $d=aH$. This is independent of the representative since S is H-invariant. Other i at that e are empty.
* At all remaining indices, use a nonempty mask only if $i=0$ or $e=1$. In these cases put

```math
n_{d,i,e}=C+l L_{d,i,e}.
```

Select the values $1,\ldots,n_{d,i,e}$ in the x coordinate except for $e=m-2$ where we use y. These sizes are multiples of l in $[1,2C]$.
* At $d=H,i=0$ only, replace the last selected value by zero when $e=m-2$, and when $2\le e\le m-3,\ \sigma_e=+1$.

In all cases the unused axis is unrestricted. Put $\mathcal S=2N-1$ on the q indicated directions and extend it by $\mathcal S_{i+q}=-\mathcal S_i$. This rule for negative signs applies to the sign table, **not** to the zero-one mask. Consider the lattice $\mathcal W$ of integer arrays w orthogonal to all translates

```math
\mathcal S(a^{-1}d,i-i',j-j',x-x',y-y')\qquad
       (a\in G,\ i'\in\mathbf Z/(2q),\ j'\in C_m,\ x',y'\in C_b).      \tag{10}
```

Pair on one set of q directions.

**Sign lemma.** An array belongs to $\mathcal W$ exactly if each square at $d,i,j$ has all row and column sums equal to a common integer $z_{d,i,j}$, and z solves (6).

**Proof.** We give the details because the signed directions are important. A shift in the second slot of (10) acts on counts by W with the stated sign on wrapping around. Use Fourier modes $\omega^q=-1$, $\rho^m=1$ on these and the cyclic slots, and ordinary b-th roots for x and y. Modes nonconstant in both x and y are invisible.

For a nontrivial x frequency $\beta$ with trivial y frequency, ignore the common scalar $2b$ from signs and the y sum. Each flat row contributes a square matrix on $\Lambda$ given by the x sums of $\beta^x$ over its mask, evaluated at $a^{-1}d$ with one a per $aH$. The flat rows have only the $i=0$ term, so the same two matrices $M_+,M_-$ work for all $\omega$. As polynomials in $\beta$ they have constant coefficients I and zero, respectively, by the replacement rule at H. The two determinant polynomials for $M_+\pm M_-$ have constant coefficient one and degree at most $2C|\Lambda|<b-1$. Their values are nonzero at every nontrivial b-th root. The full transformed matrix is

```math
\tfrac12(M_++M_-)\sum_{e=2}^{m-3}\rho^e
                  +\tfrac12(M_+-M_-)Q(\rho)+O_r(1).
```

The exceptional rows have bounded norm independently of m, including the vertex row. At $\rho=1$ the first term dominates; at any other m-th root the first sum is bounded by four and the second term dominates. All the fixed matrices needed here have singular values bounded below away from zero uniformly over the finite set of $\beta$. At a nontrivial y frequency with x trivial, the single matrix in row $m-2$ is invertible by the same constant-coefficient argument. This kills every nonconstant single-axis mode on the counts. Equivalently, the square margins are constant as stated, and the total in each square is $b z_{d,i,j}$.

For constant x and y frequencies the coefficients on z are $2n_{d,i,e}-b$, with the analogous formula using the vertex counts, and $-b$ at empty entries. Average over G. The scalar polynomial on the row totals at $\rho=1$ is

```math
m\left(2C-b\sum_{i=0}^{q-1}\omega^i\right)
                       +O_r(\sqrt m).
```

Its leading coefficient is nonzero because the sum is $2/(1-\omega)$ of absolute value at least one. At $\rho\ne1$ the constant lists cancel, leaving

```math
-4l d_0 r\, Q(\rho)/|\Lambda|+O_r(1),
```

also nonzero. All row totals therefore vanish. The remaining equations are

```math
l f X_-(z)=l P(1+J)z-Z^{m-1} A z.                       \tag{11}
```

Indeed the vertex coefficient at $aH$ on the column $gH$ is $S_{g^{-1}aH}$, the matrix of A.

Use $A=A(1+J)/2$. The operator $P-Z^{m-1}A/(2l)$ is invertible, since P has least singular value $\gg_r\sqrt m$ and A is fixed. It acts on arrays in the image of f simply as P by (4). Solving (11) gives $(1+J)z=P^{-1}fX_-(z)$, which is (6). Conversely (6) gives zero totals and $Az=0$, hence (11) and all of (10). This proves the sign lemma.

It follows that the zero-residue sublattice of $\mathcal W$ is generated in width one: lift each generator from §3 using $|z_{d,i,j}|\le B_0(r)<b$ disjoint cyclic permutation matrices of the indicated sign in each square. The remaining kernel in each square is generated by two-by-two rectangles with alternating entries $1,-1,-1,1$, as seen by clearing all positions off the last row and column. Every nonzero-residue vector has width $\gg_r\sqrt m$ by the margin bound, and a residue-one vector of width $O_r(\sqrt m)$ is obtained by lifting onto the diagonal. Moreover no two columns of (10) agree or are opposite: no nonzero square supported on at most two entries can have constant row and column sums when $b>2$.

## 5. A totally real symmetric field and a class with two norm conditions

We supply the arithmetic data without an inverse Galois hypothesis. There is a totally real G-extension E of $\mathbf Q$, split at r, with every inertia group of order prime to r.

Indeed choose three distinct primes $u,v,w>n$. Let $f_0(X)=\prod_{j=1}^n(X-a_j)$ with distinct integers $a_j$ chosen by the Chinese remainder theorem so that modulo u the polynomial is $X^{n-1}(X-1)$, and modulo v it has one double root at zero and $n-2$ distinct nonzero roots. Its derivative has simple roots since the $a_j$ are distinct and real. Choose a rational t by weak approximation with

```math
v_u(t)=v_v(t)=1,\qquad v_w(t)=-1 ,
```

and sufficiently close to zero at infinity, at all primes $\le n$, and at all other primes dividing the discriminant of $f'_0$ outside the three prescribed ones. At these places $f_0(X)-t$ splits completely by continuity or Hensel's lemma.

At u the $n-1$ roots near zero have valuation $1/(n-1)$ and the remaining simple root lifts. This follows either by the Newton polygon or by comparing the valuation of the product of the $n-1$ small factors with one. Thus inertia contains an $(n-1)$-cycle. At v one gets a transposition by the same argument, and at w an n-cycle by valuation $-1/n$. In all three cases inertia is tame since the residue prime is greater than n; the denominator shows transitivity on the indicated roots even over the maximal unramified field. A transitive group containing an $(n-1)$-cycle is doubly transitive, so the transposition gives $S_n$.

At every remaining prime with t integral, simple reduction of $f'_0$ leaves root multiplicities at most two, hence inertia of 2-power order. At a remaining prime with t nonintegral, adjoining an n-th root of a uniformizer to the maximal unramified extension suffices: rescale the variable to reduce to $X^n$ minus a nonzero residue unit, with simple roots. Thus inertia order divides n. These checks prove the assertion for the splitting field E.

Let $F=\mathbf Q(\zeta)$ with $\zeta$ a primitive r-th root and let $\eta$ act by $\zeta\mapsto\zeta^\alpha$. Then $\eta^q$ is the bar. Total ramification at r shows that E and F are disjoint. Write $L=E^H$. The cyclic extension $EF/LF$ of degree r is unramified at all finite primes, since the inertia orders in both E and F are prime to r.

We claim there exist $v_0\in EF$, a fractional ideal $\mathfrak C$ of EF, and $a_0\in\mathbf F_r^\times$ with

```math
\begin{split}
 v_0\bar v_0=1,\qquad h v_0=\zeta^{a_0}v_0,\qquad
 (v_0)&=\frac{N_{EF/LF}\mathfrak C}{\overline{N_{EF/LF}\mathfrak C}},\\
                 N_{EF/F}\mathfrak C&\text{ principal}.
 \end{split}                                                         \tag{12}
```

Ideals in identities are extended as necessary. In particular this does not require F to have class number one.

Take a nonzero eigenvector y with $h y=\zeta y$ by a normal basis, and let $v_1=\bar y/y$, whose character exponent is $-2$. Its principal ideal descends to LF by invariance and unramifiedness. The descended ideal is anti-invariant under the bar, say $\mathfrak D/\bar{\mathfrak D}$. This ideal has two useful properties.

* Its Artin symbol in $EF/LF$ vanishes, since the bar commutes with H.
* Its norm to F is principal. Indeed $\prod_{i\in\Lambda} k_i v_1$ is fixed by G: the exponent introduced by g is $-2\sum_i s(g,i)=0$ as in §2. Taking ideals gives the norm, since the product uses each F-embedding of LF once.

Use $\mathfrak D'=\mathfrak D/\bar{\mathfrak D}$ as the target norm class. Its class is a norm from EF: the extension $EF/LF$ lies inside the Hilbert class field of LF, and we may take a prime of LF with the prescribed ideal class by Chebotarev. It splits in EF by the first property. Choose a prime $\mathfrak C$ above it, so $N_{EF/LF}\mathfrak C=(c)\mathfrak D'$ for some $c\in(LF)^\times$. By the second property its norm to F is principal. Put $v_0=v_1^2 c/\bar c$; this proves (12) with $a_0=-4$, nonzero for our r. See [Milne, Class Field Theory, V.3](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=168) for the Hilbert class field convention.

**Take l in §4 to be the ideal class order of $\mathfrak C$** and choose $\xi$ with $(\xi)=\mathfrak C^l$. These choices and b are independent of m.

## 6. Realizing the signs over prime fields

Take three independent totally real cyclic extensions $R_m,R_x,R_y$ of degrees $m,b,b$, with generators $\lambda,\sigma,\tau$, independent also of EF. Use the cyclotomic subfields of distinct fresh prime conductors congruent to one modulo twice their respective degrees. Ramification at each fresh conductor gives the required disjointness. Put $R=R_mR_xR_y,\ K=EFR$. It has the Galois group in (2).

Choose a degree-one prime $\mathfrak P$ of K in the extended class of $\mathfrak C$, over a rational prime p split completely in K and away from the support of the fixed ideals. The p include a positive-density Chebotarev set: in the normal closure over $\mathbf Q$ of the Hilbert class field of K, lift the prescribed class automorphism fixing K and take its conjugacy class. Choose the prime realizing the given lift. The prime $\mathfrak P_F=\mathfrak P\cap F$ is principal by (12), since its class is the $[K:EF]$-th power of the indicated norm class. Choose

```math
(\pi)=\mathfrak P_F,\quad
       (\gamma)=\mathfrak P/\mathfrak C,\quad
       \Gamma=\gamma/\bar\gamma,\quad \Xi=\xi/\bar\xi,\qquad
       \pi_0=\prod_{i=0}^{q-1}\eta^{-i}\bar\pi .
```

Here $\pi\in F,\gamma\in K$. We have $\pi_0\bar\pi_0=p$ since $N_{F/\mathbf Q}\pi=p$. For every $0\le i<q$, the valuation of $\eta^i\pi_0$ at $\mathfrak P$ is zero.

For the vertex row use

```math
Y=v_0^b N_{K/LFR_mR_x}\Gamma,\qquad
          V_0=\lambda^{-(m-1)}
               \prod_{j\in\Lambda}\prod_{t=1}^{S_j}\sigma^{-t} k_j Y .
```

The divisor of Y is the contracted prime in $LFR_mR_x$ divided by its conjugate, extended to K: in the ideal norm the b copies of $N_{EF/LF}\mathfrak C$ cancel by (12). Moreover

```math
g k_jY=\zeta^{a_0 b s(g,j)} k_{gj}Y
                              \qquad(g\in G).                         \tag{13}
```

Thus $V_0$ is H-invariant by §2.

For an ordinary nonempty mask from §4 at $(d,i,e)$, let T be its selected set on the active coordinate. Write $(\nu,\nu')=(\sigma,\tau)$ for x active and $(\tau,\sigma)$ for y active. Choose $a_dH=d$. Put

```math
U_{d,i,e}=
 \left(\prod_{t\in T}\prod_{u\in H}\prod_{j=0}^{b-1}
       u a_d^{-1}\eta^{-i}\lambda^{-e}\nu^{-t}(\nu')^j\Gamma\right)
       \left(\prod_{u\in H} u a_d^{-1}\eta^{-i}\Xi
                                      \right)^{b|T|/l}.               \tag{14}
```

Group elements act on the field element immediately following them. Each expression is H-invariant and independent of the representative. The exponent is integral and the last factor exactly cancels the extra divisors from the class in the first factor, since $(\Xi)=(\mathfrak C/\bar{\mathfrak C})^l$.

Let

```math
\Pi=\pi_0\,V_0\prod U_{d,i,e},\qquad
 \Pi_{gH,i,e,x,y}=g\,\eta^i\lambda^e\sigma^x\tau^y\Pi ,
```

the first product extending over ordinary nonempty masks. All factors except $\pi_0$ have norm one under the bar. The only possible support of the divisor is over p. At the distinguished prime one has

```math
\operatorname{ord}_{\mathfrak P} \Pi_{gH,i,e,x,y}
                          =N(gH,i,e,x,y)\qquad(0\le i<q).             \tag{15}
```

Indeed for the vertex row one must have $i=0,\ e=m-1$, and $g k_j u=1$ for some $u\in H$, forcing $j=g^{-1}H$. The x-coordinate then selects exactly the prescribed range. In (14) the test requires the cyclic row to match, $g u a_d^{-1}=1$ for the unique matching u when $gH=d$, and the active coordinate to lie in T. The unrestricted coordinate contributes once. The cyclotomic index must agree: the difference of two indices in $[0,q-1]$ cannot equal q modulo $2q$, so no conjugate denominator contributes. These tests are exact because p splits completely in K.

Since $\Pi\bar\Pi=p$, the remaining directions give complementary entries, and all p-adic valuations are zero or one. This proves ordinarity and integrality; every complex absolute value is $\sqrt p$.

For a finite list of m, first choose the field for their least common multiple $m_*$ and take the prime there. Norm it down to each K: it remains degree one, in the extended class of $\mathfrak C^j$ where $j=m_*/m$. Replace $\mathfrak C,\xi,v_0$ in the formulas by their j-th powers without changing l. The exponent $a_0$ in (13) is multiplied by j, still a unit modulo r. This proves the simultaneous version of the prime choice.

## 7. Exact cancellation, and the jump

The centered valuation relations are exactly (10) by (15) and translation. The distinctness result in §4 excludes any collisions under positive powers, including collisions with a conjugate orientation. The field of $\Pi^t$ for each $t>0$ is $K^H$; the splitting field is K since H has trivial core in G. By [ordinary Honda–Tate theory, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) this gives an ordinary geometrically simple class over $\mathbf F_p$ of dimension (2), with multiplicity one. The quadratic extension of the maximal real subfield of $K^H$ is ramified at r, since the cyclotomic factor is totally ramified there and E and R are unramified there. Thus [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) gives a principally polarized representative. The centralizers of Frobenius on first cohomology are unchanged under extension, so [Tate's homomorphism theorem](https://pazuki.perso.math.cnrs.fr/index_fichiers/Tate66.pdf#page=1) gives the assertion on homomorphisms, integrally as well by torsion-freeness.

For $w\in\mathcal W$ with margins z and residue d in (8), the total signed count is zero. The **actual product**, not just its ideal, is

```math
\prod_{gH,i,e,x,y}\Pi_{gH,i,e,x,y}^{\,w_{gH,i,e,x,y}}
                  =\zeta^{\,a_0 b^2 q m d/2},                        \tag{16}
```

with exponents on the right read in $\mathbf F_r$. To check this:

* The row totals vanish separately for each i and e, removing $\pi_0$. In the vertex factors (13) gives the character contribution
$\zeta^{a_0 b^2\sum_{i,e}\alpha^i\epsilon z_{i,e}}$, because summation over a whole square gives b times its common margin, and $\eta^i$ acts by the i-th power of $\alpha$ on exponents. This is the right side of (16) by (9). The remaining formal exponents of shifted $k_jY$ vanish: for any fixed x shift, each selected tag contributes the same margin, so these exponents are the entries of $Az_{i,e}$, which vanish by (4) and (7).
* For an oriented translate $c\eta^{i'}\lambda^{e'}\sigma^{x'}\tau^{y'}\Gamma$ in (14), the formal exponent is the signed translate sum on w of the ordinary masks N, extended oddly in the cyclotomic index. In detail, a term at orientation i requires a mask at $i-i'$ reduced modulo q; if it wraps, the use of $\eta^q\Gamma=\Gamma^{-1}$ contributes the minus sign. The mask label is $c^{-1}gH$, its cyclic row is $e-e'$, and its selected coordinate is $x-x'$ or $y-y'$, respectively. The unused coordinate supplies its unique group term. Hence this exponent vanishes by (10): the constant parts of the signs sum to zero by the row totals, and the vertex sums vanish separately by $Az=0$.
* For fixed c and $i'$, sum those last exponents over $e',x',y'$ and divide by l. The result is the formal exponent of $c\eta^{i'}\Xi$, because each selected tag has b copies on the unused axis. All the class corrections cancel as well.

The [signed-count criterion](quadratic-extension-amplification.md), §1, applies at every extension. Indeed with no collisions, the source power is the least positive width generating the lattice of even-total signed counts whose normalized product to the t-th power is one. The valuations force the counts into $\mathcal W$, and there the total is already zero. In (16) the coefficient of d is a unit modulo r. Therefore we need exactly the zero-residue lattice for $r\nmid t$ and the whole lattice for $r\mid t$. The width bounds of §4 prove (1).
