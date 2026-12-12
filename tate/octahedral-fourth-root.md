# An octahedral fourth root and two sharp arithmetic constants
## A real double cover, a quadratic norm at two, and Tate generation on all powers

> **导读**　几何上要九份，算术上却可能要十份乃至十七份：这里的“份”指维数参数 $b=g/24$ 的平方对应的主项。文中构造一个正密度的特征素数集，分别达到奇次扩域和二模四次扩域的两个上界主项。关键是造出四次根相位。本文为研究稿，未经同行评议。

The geometric and arithmetic generator problems for three relations differ even in their leading terms. We isolate the case in which the dimension is divisible by 24. The two new sharp constants require the same fourth-root phase, but **different** shapes of matrices.

### 1. Statement

We use [Three relations](three-relations.md), abbreviated [T], and [The exact quadratic laws](three-relations-exact.md), abbreviated [E]. Fix the characteristic p but allow the size of the finite field to vary. Consider ordinary geometrically simple abelian varieties of dimension $g=24b$ with angle defect three: the multiplicative group of the normalized Frobenius roots has free rank $g-3$. Write $J_t$ for the least positive source power sufficient to generate the rational $\ell$-adic Tate classes on all powers after a degree-t extension, using linear combinations, cup products, pullbacks and pushforwards along homomorphisms over the extension, with arbitrary intermediate powers and $\ell\ne p$. This concerns classes in cohomology, not their algebraicity.

**Theorem.** There is a fixed set of rational primes $p\equiv1\bmod8$ of positive natural density among the primes such that for each p in the set and all sufficiently large b,

```math
\max J_t=
 \begin{cases}
 17b^2+O(b),& t\text{ odd},\\
 10b^2+O(b),&t\equiv2\bmod4,\\
 9b^2-3b-4,&4\mid t .
 \end{cases}                                                         \tag{1}
```

The same holds with a principal polarization required. All constants and thresholds are uniform in p and t. The first two upper bounds, without the error terms, hold eventually in **every** characteristic. We do not assert that all primes congruent to one modulo eight work.

The upper bounds come from [T, §§6–7, (13)], since the scale there is $g/6=4b$, the phase order on the two regular branches divides four, and the other branches cost $O(g)$. The last line, valid for every p, is [E, (1)]. To reach each of the first two bounds we construct varieties of type II in [E, §1].

Write G for the group of signed coordinate permutations in three dimensions with product of the signs equal to one, and $\rho$ for this representation. It is $S_4$ by the action on the four sign triples of product one. Let $s_j$ fix axis j and negate the other two, $s=s_3$, and let $r=(123),\ \tau=(12)$ permute the axes. The $s_j$ are double transpositions, while $\tau,s\tau$ are disjoint transpositions. Use

```math
C=1+r+r^2,\qquad Q=3-C,\qquad E_0=-(1-\tau)rQ\quad\text{in }\mathbf Z[G].
```

The method is related to the [tetrahedral construction](fourth-root-at-the-tetrahedral-maximum.md) but has a further reflection constraint. A transposition has to invert the special element while one double transposition acts on it by $i$. The class-group step is consequently over $\mathbf Q(\sqrt{-2})$, not over the Gaussian field.

### 2. An explicit real double cover

We first produce a totally real Galois field E with group G and a totally real central double cover $\widetilde E$. At odd primes the inertia groups in the cover will have odd order. At two the completions will be

```math
E_v=\mathbf Q_2(\sqrt2),\qquad
 \widetilde E_{\tilde v}=\mathbf Q_2(\sqrt2,\sqrt{-5}).               \tag{2}
```

Here and below the local fields are viewed in a fixed algebraic closure of the relevant completion.

Set $q=2189=11\cdot199$ and take the splitting field B of

```math
f(x)=x^3-qx-18q .
```

The polynomial is Eisenstein at 11 and 199 with discriminant $8q^2$. Thus B is totally real with group $S_3$, and its quadratic field is $\mathbf Q(\sqrt2)$. At the two odd ramified primes the inertia has order three: the cubic is totally ramified and the quadratic subfield is unramified.

For each root x put

```math
\begin{gathered}
 A_*=\begin{pmatrix}-45&18&33\\18&-22&62\\33&62&67\end{pmatrix},\\
 v(x)=\big((2x+22)(2x-67)-62^2,\ 36x+840,\ 66x+1842\big)^{\mathsf T},\\
 d(x)=v(x)^{\mathsf T}v(x)=6232x^2+315216x+4010248 .
 \end{gathered}                                                       \tag{3}
```

The characteristic polynomial of $A_*$ is $8f(X/2)$. The displayed column is the first column of the adjugate of $2xI-A_*$, hence an eigenvector. Number the roots $x_j$, write $d_j=d(x_j)$, and form

```math
E=B(\sqrt{d_1},\sqrt{d_2},\sqrt{d_3}),\qquad
 U=\big(v(x_j)/\sqrt{d_j}\big)_{j=1}^3,\qquad\det U=1 .
```

The determinant condition fixes the product of the signs, since the columns are orthogonal. In particular the product of the three d's is a square in B. Modulo 23 the roots are $9,15,22$; at 9 the column is $(15,14,21)^{\mathsf T}$, with squared length 11, a nonsquare. Thus the space of square classes they span has dimension exactly two: the permutation module over $\mathbf F_2$ modulo its all-ones line is irreducible. Consequently the action on U by right multiplication gives every proper signed permutation matrix. Identify this group with G via

```math
h\longmapsto \det(\rho(h))\,\rho(h).
```

In particular the action on $\sqrt2$ is the sign of the axis permutation. The distinction between this rotation representation and $\rho$ will matter for the lift.

At any odd place the projector onto the x-eigenline, meaning the eigenvalue $2x$, is

```math
\frac{v(x)v(x)^{\mathsf T}}{d(x)}
       =\frac{\operatorname{adj}(2xI-A_*)}{4 f'(x)} .
```

Away from q the right side is integral with trace one. At 11 and 199 the valuation in B of $f'(x)$ is two, and all three entries of v are units by (3). Taking minima on the left shows the valuations of d are even at every odd place. Thus $E/B$ is unramified there. The entries of U are integral away from $2q$ and have valuation $-1$ at the places over q.

Set

```math
\lambda=q(1+\operatorname{tr}U),\qquad
               \widetilde E=E(\sqrt\lambda).
```

Here is a verification of the double cover. A unit quaternion $a=a_0+a_1\mathbf i+a_2\mathbf j+a_3\mathbf k$ representing U by conjugation satisfies

```math
4a_0^2=1+\operatorname{tr}U,\quad
 4a_j^2=1+2U_{jj}-\operatorname{tr}U,\quad
 4a_0a_1=U_{32}-U_{23}
```

and the cyclic variants. The first right side cannot vanish: otherwise the four sign conjugates of the trace would all be $-1$, though they sum to zero. Thus $\lambda$ is totally positive and the coefficients of $\sqrt q\,a$ generate $\widetilde E$ over E. Every conjugate of this scaled quaternion is its right product with a lift of a proper signed permutation. Those lifts have coefficients in $\mathbf Q(\sqrt2)$: one can use $\mathbf k$ for s, $(1+\mathbf i+\mathbf j+\mathbf k)/2$ for r, and $(\mathbf i-\mathbf j)/\sqrt2$ for $\tau$. This proves normality. Either lift of s squares to negation of the scaled quaternion, so the extension is nontrivial. Write z for this central negation.

The preimage of the even sign changes is quaternion of order eight. Choose lifts $S,T,R$ of $s,\tau,r$, with R the lift of order three. We have

```math
S^2=z,\qquad T^2=1,\qquad TST^{-1}=S^{-1},\qquad TRT^{-1}=R^{-1}. \tag{4}
```

For the second identity the transposition also negates $\sqrt2$, reversing the sign of its quaternion lift; for the third its rotation negates the third axis. The last follows by uniqueness of the odd-order lift. At odd places the four sign conjugates of $\lambda$ have the same valuation parity, by normality of the quadratic extension over E. Their minimum valuation equals that of q plus the minimum of the valuations of 1 and the diagonal entries of U, by inversion of the four sign sums. This gives zero away from q and $3-1=2$ over q, proving that no odd inertia order has been enlarged.

**Dyadic certificate.** Write $a=\sqrt2$ temporarily. The even root $x_1$ of f is $149414\bmod 2^{20}$, by substitution and the odd derivative. The other roots are

```math
-x_1/2\pm a w,\qquad w^2=(q-3x_1^2/4)/2 .
```

We can choose $w=3949\bmod2^{14}$: the square congruence holds modulo $2^{15}$, so Hensel's lemma applies. Use the plus sign for $x_2$. In $\mathbf Z_2[a]$, (3) gives

```math
\begin{array}{c|c|c}
 &\text{residue modulo }4096&\text{a square root modulo }4096\\ \hline
 d_1/8&489&301\\
 d_2/32&1875+2314a&2033+469a .
 \end{array}
```

The precision follows also from the reduced quadratic in (3), whose linear coefficient and derivative are divisible by 16. Each displayed root lifts with the same residue modulo 2048, by the unit square-root test. Thus all three d's are local squares in $\mathbf Q_2(a)$. Using these roots multiplied respectively by $2a,4a$, the first two columns of $2U$ are

```math
\begin{pmatrix}115a&55+114a\\16a&28+75a\\91a&17+110a\end{pmatrix}
                                      \pmod {128}.
```

The third column of $4U$ is the cross product of the two displayed columns. Hence $4\lambda\equiv70+32a\bmod128$. In particular $2\lambda\equiv3\equiv-5\bmod8$, giving (2). The dyadic decomposition group in G has order two and acts nontrivially on $\sqrt2$, so it is generated by a transposition. All six transpositions occur by conjugacy.

### 3. An eigenvector with a reflection condition

Put $i=\sqrt{-1}$, $K=E(i)$, $\widetilde K=\widetilde E(i)$. Write c for complex conjugation and a bar for its action. All elements of the real Galois groups are extended by fixing i. Then $\operatorname{Gal}(K/\mathbf Q)=G\times\langle c\rangle$, and the roots of unity in K form $\mu_8$: the maximal abelian subfield is exactly $\mathbf Q(\sqrt2,i)=\mathbf Q(\zeta_8)$.

Use the subfields

```math
M=K^{\langle s,\tau c\rangle},\qquad
       M^+=K^{\langle s,\tau,c\rangle},\qquad
       F'=\mathbf Q(\sqrt{-2})\subset M .
```

Thus M is CM. We claim that there is a $u\in\widetilde K^\times$ with

```math
Su=i u,\qquad Tu=\bar u=u^{-1}.                   \tag{5}
```

First take $v\in\widetilde K^\times$ with $Sv=i v,\ Tc(v)=v$. Indeed the rule prescribing the two ratios is a multiplicative cocycle of $\operatorname{Gal}(\widetilde K/M)=\langle S,Tc\rangle$: the order-four generator fixes i, and the reflection inverts both S and i. Use [Hilbert 90, II, 1.22](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=76). Now $v\bar v\in M^+$. We show that it is a norm from M.

At real places there is positivity. At odd finite places the extension $\widetilde K/M^+$ is unramified since its group is a two-group and all odd-place inertia in $\widetilde K/\mathbf Q$ has odd order. At an inert place of $M/M^+$, the valuations of v and its conjugate upstairs agree, since the primes over the unique intermediate prime are conjugate over M and the cocycle takes unit values. The product thus has even valuation and is a norm from the unramified quadratic extension. Split places impose no condition.

At two we give a local choice of v for comparison. The completion of $\widetilde K$ is $\mathbf Q_2(\sqrt2,\sqrt{-5},i)$, of degree eight; the three square classes are independent. Both c and z are in the decomposition group. Inside $\langle S,Tc\rangle$ the local group is generated by z and, only when the projected transposition is $\tau$ or $s\tau$, by $S^jTc$, with $j=0$ or 1 respectively. This follows by intersecting with the preimage of the transposition group, since the local degree is eight. The element $w_0=\sqrt{-5}$ in the real field completion is negated by z and fixed by c. The optional generator sends $w_0$ to $\pm w_0$ and sends $\zeta_8=(1+i)/\sqrt2$ to $i\zeta_8$. Therefore $v_{\rm loc}=w_0\zeta_8^k$ gives the required local ratios, choosing k to make the second ratio $i^j$ when needed. The quotient $v/v_{\rm loc}$ is in the completion of M. Finally

```math
v_{\rm loc}\bar v_{\rm loc}=-5
        =(\sqrt{-7}+\sqrt{-2})(\sqrt{-7}-\sqrt{-2})
```

is a norm there, since $-7$ is a square in $\mathbf Q_2$ and $F'\subset M$.

By the [Hasse norm theorem](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=243) for the quadratic extension $M/M^+$, multiplying v by a suitable element of M gives (5).

### 4. Lifting the divisor through a specified group-ring element

For a CM field L put

```math
{\cal M}(L)=
 \{A\text{ a finite divisor on }L:\bar A=-A\}/
 \{\operatorname{div}(v):v\in L^\times,\ v\bar v=1\}.
```

This is a quotient of the ideal class group under $P\mapsto P-\bar P$, since anti-invariant divisors are supported on pairs of distinct primes. Norms commute with these quotient maps. Subscript 2 denotes the two-primary part.

The divisor of u descends to an anti-invariant divisor Y on M. Indeed the cocycle is unit-valued, the extension is unramified at the odd places, and the divisor vanishes above two because c belongs to every dyadic decomposition group. We will show that, after replacing u by an odd power and multiplying it by a norm-one element of M, there is an anti-invariant divisor A on K with

```math
\operatorname{div}_{\widetilde K}u=(1+s)A,\qquad A=E_0 B_0,\qquad
             [A]\in{\cal M}(K)_2,\qquad Su=\pm i u .                 \tag{6}
```

Here $B_0$ is another anti-invariant divisor on K. Divisors in a comparison are extended to a common field. We retain $Tu=\bar u=u^{-1}$. The key point is the surjectivity

```math
N_{K/M}rQ:{\cal M}(K)_2\longrightarrow
                                        {\cal M}(M)_2 .             \tag{7}
```

Suppose otherwise. Choose a nonzero binary character of ${\cal M}(M)$ killing the image, and view it as a character of the class group. By [Hilbert class field theory](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=168) it gives an unramified quadratic extension $M'/M$. Its pullback along the norm gives $L=K M'$ over K, by Frobenius compatibility. It is nontrivial: the inertia groups in $K/M$ above two include $\langle\tau c\rangle$ and $\langle s\tau c\rangle$, generating the four-group of that extension. Indeed the completion of K over the rationals is the totally ramified field $\mathbf Q_2(\zeta_8)$, and one can use either transposition above two.

The resulting nonzero character $\chi$ of ${\cal M}(K)$ is invariant under $s,\tau c$ and satisfies $\chi r Q=0$. Since $rQ=3r-C$, this says $\chi r=\chi C$ over $\mathbf F_2$, hence $\chi$ is also r-invariant. These elements generate

```math
\operatorname{Gal}(K/F')=\{h c^{\delta(h)}:h\in G\}\simeq S_4 ,
```

where $(-1)^{\delta(h)}=\det\rho(h)$. Thus $L/F'$ is a central extension of this group by a group of order two.

In this extension all lifts of transpositions are involutions: an inertia subgroup over two maps isomorphically to a transposition subgroup since $L/K$ is unramified. Also lifts of disjoint transpositions commute: for the pair $\tau c,s\tau c$ this follows from $L=KM'$, with $K/M$ and $M'/M$ abelian, and other pairs are conjugate. Consequently the central extension splits. Indeed lift the three adjacent transpositions along the path on four letters, multiplying the second and then the third lift by the central sign if necessary to make successive products have order three. These are precisely the Coxeter relations of $S_4$.

A splitting gives a quadratic character nontrivial on the central kernel. Its extension of $F'$ is unramified away from two, since inertia there has odd order. At the unique dyadic prime of $F'$ we can make it unramified as well: multiply if necessary by the sign character of $\operatorname{Gal}(K/F')$, which is nontrivial on that inertia. This is impossible, since $F'$ has class number one (its integer ring is norm Euclidean). This proves (7).

For an anti-invariant $B_0$ we have, as actual divisors on K,

```math
(1+s)E_0B_0=-(1+s)(1+\tau c)rQB_0
                            =-\operatorname{ext}_{K/M}N_{K/M}rQB_0 .
```

Raise u to an odd power to remove the odd part of $[Y]$, then choose $B_0$ of two-primary class lifting its negative in (7). The remaining difference on M is the divisor of a norm-one element, which adjusts u as required in (6).

### 5. A fourth-root certificate stable under perturbations

For multiplicative action write $y^D=\prod_h h(y)^{D_h}$, so $(y^D)^W=y^{WD}$. The involution $\ast$ on the integral group ring inverts each group element. Use

```math
\begin{gathered}
   f_0=3-E_0+Q(1+s)E_0,\qquad Z_0=C(1+\tau)(s_1-s_3),\\
   \widetilde C=1+R+R^2,\qquad D_0=u^{3(3-\widetilde C)} .
 \end{gathered}
```

Then

```math
D_0\in K^\times,\qquad D_0\bar D_0=1,\qquad
    \operatorname{div}_K D_0=f_0 A,\qquad D_0^{Z_0}=\pm i .           \tag{8}
```

Indeed z negates u and the exponent has augmentation zero. The identities $\tau A=-A,\ CA=0$ follow from $A=E_0B_0$; they give $E_0 A=3A$. Hence $f_0A=3Q(1+s)A$, as required by (6).

To check the phase put $S_1=RSR^{-1}$, $S_2=R^{-1}SR$, and $V=S_1(u)/S(u)$. In the lifted group ring

```math
\widetilde C(1+T)(S_1-S)\widetilde C=0 ,
```

since T normalizes the rotation subgroup of order three and $S_1$ is the indicated conjugate of S. By (4), $TS_1T^{-1}$ is a lift of $s_2$, whereas $TST^{-1}=S^{-1}$. Thus

```math
V T(V)=\pm S_1(u)/S_2(u)=\pm i ,
```

using $Tu=u^{-1}$ and the fact that $S_2^{-1}S_1$ is a lift of s. This gives $D_0^{Z_0}=(VT(V))^{9\widetilde C}=\pm i$.

Write $x=(1,-1,0)^{\mathsf T},\ y=(1,0,-1)^{\mathsf T}$. The natural representation gives

```math
\rho(E_0)=3xy^{\mathsf T},\qquad
 M_0=\rho(f_0^\ast)/3=I-yx^{\mathsf T}
           =\begin{pmatrix}0&1&0\\0&1&0\\1&-1&1\end{pmatrix}.       \tag{9}
```

In particular $M_0 y=0$. For a column X with even sum put

```math
Z(X)=\sum_{h\in G}\tfrac12(1,1,1)\rho(h)X\,h .
```

This has integral coefficients and augmentation zero. The coefficient at h in $Z(X)d^\ast$ for $d\in\mathbf Z[G]$ is $(1,1,1)\rho(h)\rho(d)X/2$. Also $Z(y)=Z_0$, so $Z_0 f_0=0$.

Let $2^\nu$ be the order of $[A]$ in (6) and choose a norm-one $U_0$ with $\operatorname{div}_K U_0=2^\nu A$. Fix a positive odd integer j with $3j\equiv1\bmod 2^{\nu+5}$. Choose a rational prime p split completely in K with a prime $\mathfrak P$ above it such that

```math
\mathfrak P-\bar{\mathfrak P}=A+\operatorname{div}_K v_0,
                  \qquad v_0\bar v_0=1 .
```

Such p contain a fixed positive-density set: prescribe any class mapping to $[A]$, take its automorphism in the Hilbert class field of K, and use [Chebotarev](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=148) over the rationals. The Hilbert class field is normal over the rationals by uniqueness, and a prime can be chosen giving that representative of the conjugacy class. Since K contains $\zeta_8$, these p are one modulo eight. Write $\pi$ for a generator of the Gaussian prime below $\mathfrak P$.

Suppose $d=\sum d_h h$ and X satisfy

```math
\begin{gathered}
     0\le d_h\le b,\quad d^\ast\equiv j f_0\bmod2^{\nu+2},\\
     M=\rho(d),\quad MX=0,\quad X\equiv y\bmod8 .
 \end{gathered}                                                       \tag{10}
```

Put $Z=Z(X)$ and

```math
D=\bar\pi^b D_0^j U_0^{(d^\ast-j f_0)/2^\nu}
                                          v_0^{d^\ast}.
```

Then $D\bar D=p^b$ and

```math
\operatorname{div}_K(D/\bar\pi^b)=d^\ast(\mathfrak P-\bar{\mathfrak P}).
```

Thus D is integral and $v_{\mathfrak P}(hD)=d_h$. Moreover $D^Z=\pm i$. In fact the factors involving $\pi,v_0$ disappear by the augmentation and $Zd^\ast=0$. Since $Z\equiv Z_0\bmod4$, the ratio to $(D_0^{Z_0})^j$ is a fourth power of a norm-one element of K. By the divisor identity that element is a unit, hence belongs to $\mu_8$ by Kronecker's theorem. Its fourth power is a sign. This proves the assertion by (8).

### 6. Two extremal matrices

Here we construct d satisfying (10), with all coefficients strictly between 0 and b, such that M has rank two and the signed sum $\sum_h(2d_h-b)h$ is invertible on all complementary simple components. The rows of M will be $u',u',w'$, and $X=u'\times w'$ will be primitive.

The construction works for each fixed rational leading matrix $V$ belonging to the body in [T, (7)]:

```math
M=4m V+M_0,\qquad m=b-O(1).
```

Take m sufficiently divisible by fixed integers. By [T, §5], the leading part is realized by a sum of group elements with coefficients between 0 and m, all divisible by $2^{\nu+2}$; indeed use a rational decomposition into the two permutation bodies there, and clear denominators before imposing divisibility. Add $j f_0^\ast$, giving the constant matrix $3j M_0$. Adjust to $M_0$ without changing the congruence: the required differences are divisible by $2^{\nu+5}$, and twice every matrix unit is a sum of two signed representatives. Finally add a common multiple of $2^{\nu+2}$ to the coefficients and test a bounded number of multiples of $2^{\nu+2}$ times a fixed integral multiple of the rational central idempotent for the complementary components. The common translation preserves M, and the determinant on the complement is a nonzero polynomial in the test integer of degree at most 24. All corrections are bounded absolutely. Taking the common translation sufficiently large and then choosing m with a sufficiently large fixed gap below b ensures strict interior coefficients. This is the congruence version of [T, §7].

**The odd degrees.** Put $m=2n$ where n is divisible by 5 and by a sufficiently large fixed power of two. Use

```math
u'=(3n,1-3n,4n),\qquad w'=(1-4n,4n-1,6n+1).
```

Indeed V is the average of the following matrix in $C_+$ and its first-two-row swap in $C_-$:

```math
\begin{pmatrix}1/4&-1/2&1/2\\1/2&-1/4&1/2\\-1/2&1/2&3/4\end{pmatrix}.
```

The cross product is

```math
X=(-34n^2+7n+1,\ -34n^2+n,\ 4n-1)^{\mathsf T}.
```

Its gcd divides both $6n+1$ and $4n-1$, hence 5; since $5\mid n$ this gcd is one. Also $X\equiv y\bmod8$.

**Degree two modulo four.** Now take

```math
u'=(2m,1-m,0),\qquad w'=(2m+1,4m-1,1)
```

for sufficiently divisible m. Here V is the average of

```math
\begin{pmatrix}1&-1/2&0\\0&0&0\\1/2&1&0\end{pmatrix}\in C_+
```

and its first-two-row swap. The cross product

```math
X=(1-m,\ -2m,\ 10m^2-3m-1)^{\mathsf T}
```

is primitive since the first two coordinates are coprime for even m. Again $X\equiv y\bmod8$.

Apply the [relative norm lemma](two-relations.md) of *Two relations*, §5, in each case with K, D and $Q_0=p$, taking sufficiently large field exponents congruent to one modulo four. The even-b local condition is automatic because p splits completely. This yields ordinary geometrically simple principally polarizable classes of dimension $24b$ with the prescribed block products raised to that exponent. Their signed block slopes are $2d_h-b$ in the convention of [T, (4)]. Thus [T, §4] gives exactly defect three, and the primitive right kernel X has two odd coordinates. Normalization does not affect the product with exponent Z as its augmentation is zero. Hence (10) and the fourth-root calculation give phase order exactly four by [T, (6)].

For the first family the sum of the two largest absolute coordinates is $68n^2-8n-1=17b^2+O(b)$, which is $J_t$ for odd t. For the second family the largest is $10m^2-3m-1=10b^2+O(b)$, which is $J_t$ for $t\equiv2\bmod4$. This proves (1).
