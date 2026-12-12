# A cubic extension can have the full square-root cost in dimension prime to three
## Fifty-six ordered edges, one missing residue, and simple ordinary examples

> **导读**　维数与 3 互素时，可解分裂群只允许三次扩域把一次幂门槛提到两次。去掉可解性后，同样的互素条件已允许从一次幂跳到与维数平方根同阶，甚至在普通、主极化、几何单的素域例子上。关键是一个 28 阶矩阵像格所漏掉的模 3 余数；这里把它实现为实际 Frobenius 根的相位。本文为研究稿，未经同行评议。

A field extension may give us more homomorphisms to generate Tate classes with, but it can also give us many more classes to generate. Here the second effect has the largest possible order, although **none of the homomorphisms change**.

For an abelian variety X over a finite field let $J_t(X)$ be the least positive integer j such that after extension by degree t, the arithmetic Tate classes on $X,\ldots,X^j$ generate the classes on all self-powers. Use rational $\ell$-adic cohomology, for $\ell$ different from the characteristic, and allow linear combinations, cup products, and homomorphism pullbacks and pushforwards over the indicated field. Intermediate powers are unrestricted. This question does not assume the classes algebraic and does not allow arbitrary correspondences as inputs.

**Theorem.** There is an absolute prime $b>3$ with the following property. For every sufficiently large positive integer m prime to three, put $g=56b^2m$. For a positive-density set of primes p there is an ordinary, principally polarized, geometrically simple abelian variety $X/\mathbf F_p$ of dimension g with

```math
J_t(X)=
           \begin{cases}
                 1&3\nmid t,\\
                 J_3(X)&3\mid t,
           \end{cases}
             \qquad J_3(X)\asymp\sqrt g .                             \tag{1}
```

Any finite list of these m can use a common positive-density prime set. There is no requirement that b be prime to m. The Frobenius splitting group is

```math
\operatorname{PSL}_2(\mathbf F_7)\times C_m\times C_b^2\times C_2.
```

No distinct roots have equal positive powers. The constants in (1) are absolute, not optimized.

This contrasts with the [solvable case](coprime-dimension-obstruction.md): for ordinary geometrically simple X with solvable Frobenius splitting group, if $3\nmid g$ then $J_3\le\max(J_1,2)$. The bounded exception [really occurs](singer-cubic-exception.md). In (1) the same coprimality allows an unbounded increase, in a positive-density set of dimensions, with the nonabelian simple factor fixed. The [general upper bound](quadratic-extension-amplification.md), §2, is $J_3\le\lceil120\sqrt g\,J_1\rceil$.

**Idea of proof.** On the 28 edges of an eight-point set there is an integer matrix T whose image omits just one residue modulo three in its rational span. We pair the two orientations of an edge to obtain two channels, one on either side of T. A cyclic equation forces the missing residue to be constant from row to row. Its nonzero values cost order $\sqrt m$, but its zero value admits bounded local generators. A fixed square array of extra labels turns bounded generators into generators of width **one**, without identifying any two Frobenius roots. Finally the residue is realized by a genuine cubic phase: a character at a projective point in a totally real field. Producing only the correct valuations, without this phase, would give the wrong answer.

## 1. One row and the missing residue

Let

```math
G=\operatorname{PSL}_2(\mathbf F_7),\qquad
 \Omega=\mathbf P^1(\mathbf F_7),\qquad
 d_0=(0,\infty),\quad A=\{0,\infty\}.
```

Write $\Lambda$ for the 56 ordered pairs of distinct points, $\mathcal E$ for the 28 unoriented edges, $H=G_{d_0}$. Thus $\Lambda=G/H$. We identify an antisymmetric array with its entries $r_{ij}$ in increasing order, taking infinity last. Symmetric arrays are identified likewise. Let $D$ take an unoriented edge to the sum of its two endpoint vectors.

Here is a G-equivariant map T from antisymmetric to symmetric arrays. Its row at A has the following coefficients on oriented edges, with $\chi_2$ the quadratic character modulo seven:

```math
T_{A,(0,j)}=\chi_2(j),\qquad T_{A,(\infty,j)}=-\chi_2(j),\qquad
    T_{A,(j,2j)}=-\chi_2(j)\qquad(j\in\mathbf F_7^\times).
```

Reverse the sign on reversed edges and put zero elsewhere. Sum over **one** orientation per edge in applying the row to r. Translate by G to obtain every row; this is well defined since multiplication by a square and $x\mapsto-1/x$ preserve the prescription.

Choose $w_i=(i,1)^{\rm t}, w_\infty=(1,0)^{\rm t}$. Let log denote the discrete logarithm to base 3 in $\mathbf F_7^\times$, reduced modulo three. Define

```math
\epsilon_{\{i,j\}}=-\log\det(w_i,w_j)\in\mathbf F_3.
```

It is independent of the orientation since $\log(-1)=0$. For $a\in G$, write $s(a,i)=\log c$ where $aw_i=cw_{ai}$ using a determinant-one lift. Then

```math
\epsilon_{aA}=s(a,0)+s(a,\infty),\qquad
           s(ag,i)=s(a,gi)+s(g,i).                                  \tag{2}
```

**Row lemma.** Put $M=(T\mathbf Q^{28})\cap\mathbf Z^{28}$. Then

```math
\operatorname{rank}M=8,\qquad DM=0,\qquad
 T\mathbf Z^{28}=\{u\in M:\epsilon u=0\},\qquad
                       \epsilon M=\mathbf F_3 .                     \tag{3}
```

Under the increasing-edge identification the map T on reductions of M is the identity modulo two.

Here are small integer checks proving the lemma; §8 reproduces them. One has

```math
DT=0,\quad TT^{\rm t}T=63T,\quad
 \operatorname{tr}(TT^{\rm t})=504,\quad
 T^2\equiv T\bmod2,\quad \epsilon T=0\bmod3.
```

Thus $TT^{\rm t}/63$ is a projection of rank eight. Number the edges lexicographically starting at zero. For columns $0,1,2,3,4,5,7,9$ the minor on the same rows is $-21$, and on rows $0,1,2,3,4,7,8,9$ it is $-9$. Hence the image has index dividing three in M. With

```math
v=(-2,-1,0,0,-2,-1,0,-2,0,1,0,\ldots,0)^{\rm t},
              \qquad u_*=Tv/3
```

the vector $u_*$ is integral and $\epsilon u_*=1\bmod3$ (integer dot product 10 with residues $0,1,2$). This proves (3). The odd index and $T^2\equiv T$ give the last assertion.

## 2. The cyclic equation

Write $Z z_j=z_{j+1}$ for the shift on rows $j\in C_m=\mathbf Z/m$. Set

```math
Q(Z)=\sum_{e=2}^{m-3}\sigma_e Z^e,\qquad
   P(Z)=3+2(1-Z)+6Q(Z)=\sum_e P_e Z^e .
```

Choose $\sigma_e=\pm1$ by the [flat Littlewood theorem of Balister et al.](https://annals.math.princeton.edu/2020/192-3/p06) so that $|Q(\rho)|\asymp\sqrt m$ on the unit circle. The same is true for P once m is sufficiently large.

An integer array $z_{ij,k}$ on $\Lambda\times C_m$ gives symmetric and antisymmetric rows

```math
u_{ij,k}=z_{ij,k}+z_{ji,k},\qquad
          r_{ij,k}=z_{ij,k}-z_{ji,k}\quad(i<j).
```

The only condition before imposing our equation is $r\equiv u\bmod2$. Consider

```math
Tr=P(Z)u .                            \tag{4}
```

Every row of u lies in M by invertibility of P on cyclic arrays, so $D u=0$ and the sum of z in each row is zero. By (3) and $P(Z)\equiv2(1-Z)\bmod3$,

```math
\delta=\epsilon u_k
          \quad\text{is independent of }k\text{ in }\mathbf F_3.       \tag{5}
```

The lifting rule is exact. For integral u with rows in M and (5), $P(Z)u$ is rowwise in the image of T. By the last assertion of the lemma and $P(Z)\equiv1\bmod2$, the vector $P(Z)u-Tu$ is even. Its half is still in $T\mathbf Z^{28}$ in each row by the odd index in (3) and saturation of M. We may therefore take

```math
r=u+2q,\qquad Tq=(P(Z)u-Tu)/2.
```

In particular the constant sequence $u_*$ gives $\delta=1$.

For any solution with $\delta\ne0$, every row of u is nonzero. Parseval in (4) gives

```math
\sum_k\|Tr_k\|_2^2\gg m\sum_k\|u_k\|_2^2\ge m^2 .
```

Since the T matrix is fixed, $\max|z_{ij,k}|\gg\sqrt m$.

In contrast the solutions with $\delta=0$ have a generating set of bounded width, independent of m and the choice of the signs. Indeed u can be generated by single-row inputs $T e_i$ with $e_i$ coordinate vectors. In the lifting rule all right-hand sides then range over a fixed finite list, since the coefficients of P have absolute value at most six. Choose one integral lift for every entry of that list, zero for zero. For $u=0$ take any fixed lattice basis of $\ker_{\mathbf Z}T$ as single-row q inputs. The corresponding z generate the required lattice. Fix an absolute integer $B_0$ bounding their widths.

## 3. Turning the equations into signs

We step up to $\Lambda\times C_m\times C_b\times C_b$. The last two coordinates will be denoted by x and y. Let l be a fixed positive integer (a class order specified in §5, unrelated to the coefficient prime). Put

```math
C=7l,\qquad b>\max(B_0,56\cdot13l+1)
```

with b prime. All these choices are independent of m. At each label $(d,e,x,y)$ prescribe a value $N(d,e,x,y)$ of zero or one. The desired sign is $2N-1$.

* In row $e=m-1$, the **vertex row**, put $N=1$ exactly if $\infty$ is an endpoint of d. This is independent of both x and y.
* In every other row put

```math
n_{d,e}=C+l\bigl(\mathbf1_{e=0}T_{A,d}
                             -P_e\mathbf1_{\{|d|=A\}}\bigr),         \tag{6}
```

where $|d|$ is the unordered edge. These numbers are multiples of l between l and $13l$: the T coefficient vanishes when $|d|=A$. Use the x coordinate except in row $m-2$, where we use y. For the chosen coordinate the set of values giving $N=1$ is $1,\ldots,n_{d,e}$, subject to the next rule.
* At $d=d_0$ only, replace the **last** selected value by 0 in row $m-2$ and also in every row $2\le e\le m-3$ with $\sigma_e=+1$.

Every row depends on at most one of x and y. For integer counts $w_{d,j,x,y}$, let W be the lattice of relations

```math
\sum_{d,j,x,y}w_{d,j,x,y}
        \bigl(2N(a^{-1}d,j-k,x-u',y-v')-1\bigr)=0                  \tag{7}
```

for all $a\in G,\ k\in C_m,\ u',v'\in C_b$.

**Sign lemma.** The relations (7) say exactly that:

1. for each $d,j$ the square matrix $(w_{d,j,x,y})_{x,y}$ has all row sums and all column sums equal to a common integer $z_{d,j}$;
2. this z satisfies (4).

**Proof, nonconstant frequencies.** Take the discrete Fourier transform in the three cyclic variables. Frequencies nontrivial in both x and y are undetected, as required. At a nontrivial x frequency $\beta$ and trivial y frequency, for fixed e consider the matrix with entries

```math
\sum_{x:N(a^{-1}d,e,x,0)=1}\beta^x .
```

Columns are indexed by d; for rows choose one representative a for each $a d_0\in\Lambda$. Ignore a common nonzero factor from summing over y and passing to signs. In the flat segment $2\le e\le m-3$ there are just two such matrices $M_+,M_-$ according to $\sigma_e$. Regard them as polynomials in the variable $\beta$, taking the indicated x representatives in $[0,13l]$. The constant coefficient of $M_+$ is the identity, and that of $M_-$ is zero. Thus both $M_++M_-$ and $M_+-M_-$ have nonzero determinant at every nontrivial b-th root: the determinant polynomial has constant term one and degree at most $56\cdot13l<b-1$.

At row frequency $\rho$, the matrix for the x frequency is consequently

```math
\frac{M_++M_-}{2}\sum_{e=2}^{m-3}\rho^e
        +\frac{M_+-M_-}{2} Q(\rho)+O(1).
```

The error has bounded operator norm, from the two exceptional x rows. At $\rho=1$ the first matrix dominates since $|Q(1)|=O(\sqrt m)$. At every other m-th root the first sum is bounded by four and the second matrix dominates since $|Q(\rho)|\gg\sqrt m$. The least singular values used here have a positive lower bound because b is fixed. Inverting roots of unity under the alternate Fourier convention changes nothing.

For a nontrivial y frequency the only contribution is from row $m-2$; its constant matrix coefficient in the frequency variable is again the identity. The same degree argument proves invertibility, up to the nonzero scalar row phase. This proves the first assertion by Fourier inversion. In particular the sum in each square is $b z_{d,j}$.

**Proof, constant frequencies.** With these equal margins, a nonvertex row contributes the coefficients $2n_{d,e}-b$ on z. The vertex row contributes $b(2\mathbf1_{\infty\in|d|}-1)$. Sum over all translates by G. Up to a nonzero factor the polynomial acting on row totals is

```math
(56C-28b)\sum_{e=0}^{m-1}\rho^e
           -2lP(\rho)+(14b-56C)\rho^{m-1}.
```

Here fourteen ordered pairs contain infinity. This is nonzero at 1 by the term of order m, and at all other m-th roots by the lower bound for P. So each row total vanishes.

The remaining equations, divided by two, now read

```math
l\,(Tr-P(Z)u)_{aA,k}
                +b\,(Du_{k+m-1})_{a\infty}=0
                            \qquad(a\in G,\ k\in C_m).
```

The first term depends on an **unordered** edge; the second uses one endpoint. Both orientations occur. Subtracting them shows that the entries of $Du$ are all equal in each row. They sum to zero by the row totals, and therefore vanish. This leaves (4). Conversely (4) already implies these vanishing conditions, proving the lemma.

## 4. Why the smaller lattice has width one

Every integral z lifts to squares with constant margins z, for example using the diagonal. Write $W^0$ for the kernel of $\delta$ on W via the sign lemma.

* In every generator of the zero-residue lattice from §2, the absolute values of z are at most $B_0<b$. Each square with margin z can be filled using $|z|$ disjoint cyclic permutation matrices with the common sign of z. This gives a lift of width at most one.
* The kernel on each square is generated by the elementary rectangles supported at two rows and two columns with entries $1,-1,-1,1$. Indeed these clear the square outside the last row and last column. These generators have width one as well.

Thus $W^0$ is generated in width one. On the other hand the residue map on W is onto, and every generating set must include a vector with nonzero residue. Such a vector has $\max|w|\ge\max|z|/b\gg\sqrt m$.

No two columns of (7) agree or are opposite. Otherwise the sum or difference of two coordinate vectors would lie in W; a nonzero square with support at most two cannot have constant row and column sums, since $b>2$ and a nonempty square with zero margins requires at least four entries.

## 5. A real simple group and a cubic eigenvector

We give the arithmetic input explicitly. Let E be the splitting field of

```math
f(X)=X^7-10X^6-4X^5+187X^4-373X^3+211X^2-12X-1 .
```

This is the specialization $(1,5,1,-4)$ of [Malle, Theorem 4.3](https://agag-malle.math.rptu.de/~malle/download/pargal.pdf#page=6), so its splitting group embeds in $\operatorname{GL}_3(\mathbf F_2)\simeq G$. The specialization is separable. Signs alternate at
$-16,-1,0,1/2,1,2,4,16$, giving seven real roots. The factor degrees modulo 2 and 5 are respectively (7) and (1,2,4), so the order is divisible by 28. This gives the full group: a proper subgroup would have index at most six, impossible by simplicity and $7\nmid6!$.

For the ramification check one has

```math
\operatorname{disc} f=9957782057^2,\qquad
       \operatorname{Res}(f,f''/2)=9773712574933584011183 ,
```

which are coprime. Consequently at every finite prime the reduction has no root of multiplicity three or more, using the second divided derivative. Inertia permutes roots with the same reduction, hence is a 2-group. E is unramified at 3.

Let $F=\mathbf Q(\zeta)$ for a primitive cube root $\zeta$; E and F are disjoint. The bar denotes complex conjugation. Take $B=G_\infty$ of order 21 and set $L=E^B$. The character $h\mapsto s(h,\infty)$ surjects onto $\mathbf F_3$, identifying the abelianization of $B=C_7\rtimes C_3$. The extension $EF/LF$ is unramified at all finite primes: the inertia in $EF/\mathbf Q$ still has 2-power order and intersects B trivially.

Choose $y_0\in(EF)^\times$ satisfying $h y_0=\zeta^{s(h,\infty)}y_0$ for $h\in B$, by Hilbert 90, or by the character projection in a normal basis. Set $v=\bar y_0/y_0$. Then

```math
v\bar v=1,\qquad h v=\zeta^{s(h,\infty)}v,       \tag{8}
```

since $-2\equiv1\bmod3$. The principal ideal of v is B-invariant and therefore descends to LF by unramifiedness. It is anti-invariant under the bar, so has the form $\mathfrak D/\bar{\mathfrak D}$ there (and we extend ideals to larger fields without special notation).

We may arrange that

```math
\mathfrak D=N_{EF/LF}\mathfrak C
              \quad\text{for a fractional ideal }\mathfrak C
                        \text{ of } EF .                            \tag{9}
```

Here is why. The Hilbert class field of LF meets EF in the maximal abelian subextension over LF, cyclic of order three. The ideals $\mathfrak D,\bar{\mathfrak D}$ have the same Artin symbol there since the bar commutes with B. Replace $\mathfrak D$ by $\mathfrak D^2\bar{\mathfrak D}$. This leaves its ratio to its conjugate unchanged and makes that symbol trivial. Hence the new class is a norm: in the compositum of the Hilbert class field with EF, choose by Chebotarev a prime of LF whose Frobenius has the prescribed class-field action and is trivial on EF. A prime over it in EF then has that prime as its ideal norm. Replacing $\mathfrak D$ by this norm changes it by $(a)$, $a\in(LF)^\times$; multiply v by $a/\bar a$, preserving (8). This proves (9). For the class-field facts see [Milne, Class Field Theory](https://www.jmilne.org/math/CourseNotes/CFT.pdf), chapters V and VII.

**Now choose l in §3 to be the order of the class of $\mathfrak C$** and fix $\xi\in EF$ with $(\xi)=\mathfrak C^l$. This fixes the choice of b before m is chosen.

## 6. A prime field with exactly the requested signs

Choose totally real cyclic fields $R_m,R_x,R_y$ of degrees $m,b,b$ with compositum R linearly disjoint from EF and with independent cyclic generators $\lambda,\sigma,\tau$, respectively. For example take their cyclotomic realizations at distinct fresh prime conductors congruent to one modulo twice the corresponding degree, avoiding 3 and the primes ramified in E. Put $K=EFR$.

Take a degree-one prime $\mathfrak P$ of K in the extended class of $\mathfrak C$, over a rational prime p unramified in K and away from the support of the fixed ideals. Such p contain a positive-density Chebotarev set: in the normal closure over $\mathbf Q$ of the Hilbert class field of K lift the class automorphism over K, take its conjugacy class, and choose the place realizing the lift. In particular p splits completely in K. Choose

```math
(\gamma)=\mathfrak P/\mathfrak C,\qquad
     \Gamma=\gamma/\bar\gamma,\qquad
     \Xi=\xi/\bar\xi,\qquad
     (\pi_F)=\mathfrak P\cap F.
```

The last choice uses that F has class number one; $\pi_F\bar\pi_F=p$.

For the vertex contribution put

```math
Y=v^{b^2}N_{K/LFR_m}\Gamma .
```

Equations (8) and (9) give

```math
hY=\zeta^{b^2 s(h,\infty)}Y\quad(h\in B),\qquad
     (Y)=\frac{\mathfrak P\cap LFR_m}{\bar{\mathfrak P}\cap LFR_m}
                   \quad\text{after extension to K}.                \tag{10}
```

For the ideal identity, the group norm on ideals in K multiplies the B-conjugates of $\mathfrak C$ exactly $b^2$ times; their product extends the norm (9). The prime contracts with residue degree one. Choose $h_i\in G$ taking $w_\infty$ exactly to $w_i$ in a determinant-one lift, $h_\infty=1$. Then

```math
a h_iY=\zeta^{b^2s(a,i)} h_{ai}Y .
```

The element

```math
V=\lambda^{-(m-1)}\prod_{i\in A} h_i Y
```

is H-invariant by (2). At the prime $\mathfrak P$, the valuation of $a\lambda^j\sigma^x\tau^y V$ is one precisely when $j=m-1$ and $\infty\in aA$, and zero otherwise. Indeed $a h_i h=1$ for some $h\in B$ precisely when $ai=\infty$. The prime splits completely, so no other stabilizer enters.

For an ordinary (nonvertex) row e and $d=a_d H$, let $S_{d,e}$ be the selected subset of one cyclic axis from §3. Write $(\nu,\nu')=(\sigma,\tau)$ for an x row and $(\tau,\sigma)$ for a y row. Define

```math
U_{d,e}=
 \left(\prod_{t\in S_{d,e}}\prod_{h\in H}\prod_{i=0}^{b-1}
       h a_d^{-1}\lambda^{-e}\nu^{-t}(\nu')^i\Gamma\right)
          \left(\prod_{h\in H} h a_d^{-1}\Xi\right)^{b n_{d,e}/l}.     \tag{11}
```

Here group elements act on the field element immediately following them. The exponent is integral by (6). The expression is H-invariant and unchanged on replacing $a_d$ by another representative. The last factor cancels the entire extra divisor from $\mathfrak C/\bar{\mathfrak C}$ in the first factor: for each h it occurs $b n_{d,e}$ times with negative sign, and $(\Xi)=(\mathfrak C/\bar{\mathfrak C})^l$.

The remaining valuation of $a\lambda^j\sigma^x\tau^y U_{d,e}$ at $\mathfrak P$ is one precisely when $aH=d,\ j=e$ and the chosen coordinate belongs to $S_{d,e}$, zero otherwise. For example in an x row the contribution requires

```math
a h a_d^{-1}=1,\quad j=e,\quad x=t,\quad y+i=0
```

with the unique matching h, t and i. The conjugate divisors lie over the opposite F-branch. All V and U have norm one under conjugation.

Set

```math
\alpha=\bar\pi_F\,V\prod_{d,e:\,e\ne m-1}U_{d,e},\qquad
 \alpha_{aH,j,x,y}=a\lambda^j\sigma^x\tau^y\alpha .
```

The preceding checks give $\alpha\bar\alpha=p$ and

```math
\operatorname{ord}_{\mathfrak P}(\alpha_{d,j,x,y})
                        = N(d,j,x,y).                              \tag{12}
```

There is no support outside p. By translation all valuations over p are zero or one, so these are integral ordinary p-Weil numbers.

For a finite list of m take a common cyclic $R_{m_*}$ for their least common multiple $m_*$, and choose the prime in the largest field as above. For each m, taking the norm down to K gives a degree-one prime in the extended class of $\mathfrak C^a$, $a=m_*/m$. Use $\mathfrak C^a,\xi^a,v^a$ in place of $\mathfrak C,\xi,v$, keeping l unchanged. This simply multiplies the cubic character exponent by a, a unit modulo three.

## 7. Exact phase and Tate generation

Equation (12) shows that the centered valuation relations are exactly W. The remaining valuations, with the conjugate F-branch, just negate the centered rows. By the last paragraph of §4 all roots and their conjugates remain distinct after every positive power. Thus each power of $\alpha$ generates $K^H$ of degree $2g$, and the splitting field is K since H has trivial core in G. By [ordinary Honda–Tate theory, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) these roots give an ordinary geometrically simple isogeny class over $\mathbf F_p$, with multiplicity one. The quadratic extension of the maximal real subfield of $K^H$ is ramified at 3 by the choices of E and R, so [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) gives a principally polarized representative. By [Tate's theorem on homomorphisms](https://pazuki.perso.math.cnrs.fr/index_fichiers/Tate66.pdf#page=1) the rational homomorphism spaces do not grow under extension, since the Frobenius centralizers do not grow. This also gives the integral assertion by torsion-freeness.

Here is the exact computation for $w\in W$, using z and $\delta$ from §§2–4:

```math
\prod_{d,j,x,y}\alpha_{d,j,x,y}^{w_{d,j,x,y}}
                    = \zeta^{\,b^3 m\delta}.                        \tag{13}
```

The normalization by the square root of p is immaterial because the total count is zero. We give the cancellations explicitly; an equality only up to roots of unity would not be sufficient.

* The factor $\bar\pi_F$ cancels by total count. The exponents of the translates $\lambda^k h_iY$ from V, after the character is extracted, are the entries of $b D u_{k+m-1}$, all zero. By (2) and (10) the character factor is $\zeta$ to the power $b^2\sum w_{d,j,x,y}\epsilon_{|d|}=b^3\sum_j\epsilon u_j=b^3m\delta$.
* For (11), first look at the formal coefficient of an individual translate $c\lambda^k\sigma^{u'}\tau^{v'}\Gamma$ in the multiplicative product. It equals

```math
\sum_{d,j,x,y:\,j-k\ne m-1}
          w_{d,j,x,y} N(c^{-1}d,j-k,x-u',y-v').
```

Indeed in an x row the matching ordered label in (11) is $c^{-1}d$, and the selected tag must be $x-u'$; the free axis supplies the prescribed y exponent once. The y case is the same with the axes interchanged. This sum is zero by (7), zero total count, and the vanishing vertex contribution $bDu$.
* For a fixed c, sum those formal coefficients over $k,u',v'$ and divide by l. The result is precisely the formal coefficient of $c\Xi$, since each selected tag has b copies in (11). Thus all corrections cancel as well.

This proves (13). In the simultaneous version the exponent is multiplied by $m_*/m$, with no change in the kernel.

Apply the [signed-count criterion](quadratic-extension-amplification.md), §1. With distinct roots of multiplicity one at every extension, $J_t$ is the least positive integer bounding the widths of generators of the lattice of even-total signed counts whose normalized product to the t-th power is one. Every such count is in W by the valuations; W already has total zero. As $3\nmid bm$, (13) cuts the lattice down to $W^0$ when $3\nmid t$ and imposes no condition when $3\mid t$.

Section 4 gives width one for $W^0$ and the lower bound for W. For a direct upper bound, use the constant sequence $u_*$ from §1. In the lift from §2, $q$ can be taken of size $O(\sqrt m)$, since the right side lies in the fixed image lattice and has size $O(1+|P(1)|)=O(\sqrt m)$: lift a fixed lattice basis and extend linearly. The corresponding z lifts to squares by the diagonal. This provides one vector of residue one, which together with $W^0$ generates W. Since $g=56b^2m$ with b fixed, (1) follows.

## 8. Finite certificate for the row lemma

The following standalone JavaScript checks the equalities and the two minors in §1. All arithmetic on the displayed small integers is exact. The point 7 denotes infinity.

```js
const check=x=>{if(!x)throw Error("certificate failed")};
const X=[0,1,2,3,4,5,6,7], A=X.flatMap(i=>X.slice(i+1).map(j=>[i,j]));
const mod=(x,p=7)=>(x%p+p)%p, inv=X.map(x=>X.find(y=>x*y%7===1));
const Q=x=>[1,2,4].includes(x)?1:-1;
const log=x=>[1,3,2,6,4,5].indexOf(mod(x))%3;
const eps=A.map(([i,j])=>mod(-log(j===7?-1:i-j),3));
function base(x,y) {
  if(x===0||x===7) return y===0||y===7?0:(x===0?1:-1)*Q(y);
  if(y===0||y===7) return -base(y,x);
  return 2*x%7===y?-Q(x):2*y%7===x?Q(y):0;
}
const G=[];
for(const a of X.slice(0,7))for(const b of X.slice(0,7)){
  if((a||b)<1||(a||b)>3)continue;
  for(const c of X.slice(0,7))for(const d of X.slice(0,7)){
    if(mod(a*d-b*c)!==1)continue;
    G.push(X.map(x=>{
      let [u,v]=x===7?[a,c]:[mod(a*x+b),mod(c*x+d)];
      return v?u*inv[v]%7:7;
    }));
  }
}
check(G.length===168);
const T=A.map(([i,j])=>{
  const rows=G.filter(g=>g[i]+g[j]===7&&(g[i]===0||g[i]===7))
              .map(g=>A.map(([x,y])=>base(g[x],g[y])));
  check(rows.length===6&&rows.every(r=>r.join()===rows[0].join()));
  return rows[0];
});
const tr=M=>M[0].map((_,j)=>M.map(row=>row[j]));
const dot=(x,y)=>x.reduce((s,v,j)=>s+v*y[j],0);
function mul(M,N){const R=tr(N);return M.map(row=>R.map(c=>dot(row,c)))}
const D=X.map(x=>A.map(e=>+e.includes(x)));
check(mul(D,T).flat().every(v=>v===0));
check(mul([eps],T)[0].every(v=>v%3===0));
const V=mul(T,tr(T)), U=mul(V,T), W=mul(T,T);
check(V.reduce((s,r,i)=>s+r[i],0)===504);
check(T.every((r,i)=>r.every((v,j)=>U[i][j]===63*v&&(W[i][j]-v)%2===0)));
function det(M){
  if(!M.length)return 1;
  return M[0].reduce((s,v,j)=>s+(j%2?-v:v)*det(M.slice(1)
                  .map(r=>r.filter((_,k)=>k!==j))),0);
}
const I=[0,1,2,3,4,5,7,9], J=[0,1,2,3,4,7,8,9];
const minor=R=>det(R.map(i=>I.map(j=>T[i][j])));
check(minor(I)===-21&&minor(J)===-9);
const v=[-2,-1,0,0,-2,-1,0,-2,0,1,...Array(18).fill(0)];
const u=T.map(r=>dot(r,v)/3);
check(u.every(Number.isInteger)&&dot(eps,u)===10);
console.log(G.length,minor(I),minor(J),dot(eps,u));
```

The output is `168 -21 -9 10`.
