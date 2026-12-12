# A sign without a fourth root
## Sharp odd-degree Tate generation on a positive-density family of characteristics three modulo four

> **导读**　四次根相位消失后，负号仍能把奇次扩域的最大源幂推到 $10b^2-b$。对同一正密度的三模四素数族，偶次扩域的极值降为 $9b^2-3b-4$。两个等号可由不同品种实现；证明里保留了一个中途不能删去的五上除子。本文为研究稿，未经同行评议。

### 1. The two successive maxima

Fix the characteristic p and vary the size of the finite field. For ordinary geometrically simple abelian varieties of dimension $g=24b$ with angle defect three, use the invariant $J_t$ of [Three relations](three-relations.md) [T]. It is the least positive source power for rational Tate classes over the extension of degree t, allowing linear combinations, cup products and both pullbacks and pushforwards along homomorphisms, with unrestricted intermediate powers.

**Theorem.** For $p\not\equiv1\bmod4$ and all sufficiently large b we have

```math
J_t\le
       \begin{cases}
         10b^2-b,&t\text{ odd},\\
         9b^2-3b-4,&t\text{ even}.
       \end{cases}                                                   \tag{1}
```

There is a single set of primes $p\equiv3\bmod4$ of positive natural density for which both lines are sharp. The second line is sharp everywhere in the stated range of p. All thresholds can be taken independent of p and t. In each attainment statement one may require a principal polarization, and the two lines need not use the same variety.

In [An octahedral fourth root](octahedral-fourth-root.md) [O], the first arithmetic constant changes to seventeen on a different set of primes. Here order four is impossible. The problem is to attain the remaining nontrivial phase, a sign. A direct substitution in the fourth-root construction would impose a false vanishing condition on a norm. We keep a compensating divisor over the primes above five, and remove it only after the last group-ring operation.

### 2. Excluding a second branch at the top

By [T, (6), (13)] phase order four is excluded on the regular branches. For t even they now have the geometric widths, so [The exact quadratic laws](three-relations-exact.md) [E] gives the second line of (1), including attainment. All nonregular branches cost $O(g)$ uniformly. For odd t we need only bound those costs that exceed the geometric maximum. By [T, §§5–7], type I has a strict gap. In type II, let k be the gcd of the two-rowed minors of the projected matrix M and $h_L$ the largest absolute entry of its primitive left kernel. For $k h_L=1$ the only remaining case has two equal rows after signs and permutations, with column sums odd, and cost the largest absolute entry of the primitive right kernel. The estimate of [One determinant](octahedral-determinant.md) [D, §3] applies verbatim to give $10b^2-b$; it used only those matrix conditions.

If $k h_L\ge2$, the largest-entry estimate is at most $9b^2$. The only other possibility for a nontrivial phase is the sum of the two largest absolute entries, for a primitive right kernel with exactly **one** odd coordinate. This requires even k: rank two modulo two would force the binary kernel to be either the all-ones line (even row sums) or a line of even weight (odd row sums). The bounds for $\beta$ in [T, (9)–(12)] leave a strict quadratic gap unless $k=2$ and L is a coordinate vector up to sign.

In that last case arrange the rows as $u,v,0$. As in [T, §5], sign and permute to give

```math
x=u_3\ge z=v_3\ge0,\qquad
           2J_t=x(v_1-v_2)+z(u_2-u_1).
```

The factor two is the gcd k. Put $N=2b$. Write the two cyclic and anticyclic families **without** any row interchange, using superscripts $+,-$. The rows satisfy the common parity and pair bounds of [E, §2] on triples
$(u^+_i,v^+_{i+1},w^+_{i+2})$ and $(u^-_i,v^-_{i-1},w^-_{i-2})$, with $w^-=-w^+$. Set

```math
\begin{array}{lll}
 u^+_3=N-r,& v^+_1=r-i,& -v^+_2=N-Q,\\
 u^-_3=N-s,& -v^-_2=s-j,& v^-_1=N-P .
\end{array}
```

All of $r,s,i,j,P,Q$ are nonnegative; $i,j$ are even, and $P\equiv Q\bmod2$ by $w_3^++w_3^-=0$. The bounds

```math
-u_1^+\le Q,\qquad u_2^-\le P,\qquad
 u_2^+\le N-v_3^+,\qquad -u_1^-\le N-v_3^-
```

all have even slacks, with sum d. Thus, for $\Delta=r+s=2N-x,\ \epsilon=z-N$,

```math
2J_t=5N^2-\Delta^2-\epsilon^2
                     -(x-z)(P+Q)-x(i+j)-zd .                         \tag{2}
```

If $J_t\ge10b^2-b$, then $x=2N+O(\sqrt b)$, $z=N+O(\sqrt b)$. By evenness (2) forces $P=Q=i=j=d=0$ for large b.

This is impossible on the regular branch. Write $a=w^+_1,\ a'=w^+_2$; the entry $w^+_3$ is zero since $v^+_2=-N$. Every triple is saturated by its first two entries, so the centered sums of its four coefficients are forced by [E, (2)]. They are

```math
(0,-a,-a')\quad\text{and}\quad(-a',0,-a)
```

in the order of the triples above. For example a saturated pair of signed sum N forces the remaining signed entry with the product sign to be negated in the centered sum; this also works if one summand is zero. The two totals coincide, so the sign representation of the permutation quotient is singular. This contradicts defect three on the regular branch and proves the upper bound.

### 3. A real octahedral field and its local groups

Use $G,\rho,s_j,s=s_3,\tau,r,C,Q,E_0$ as in [O, §1], with r now the rotation of order three, $C=1+r+r^2,\ Q=3-C,\ E_0=-(1-\tau)rQ$. The group G is $S_4$, represented by all signed permutations of the three axes with product of signs one. In $S_4$, the elements $\tau,s\tau$ are disjoint transpositions. Write $\varepsilon(h)=\det\rho(h)$.

Let E be the splitting field of

```math
f(X)=X^4+2X^3-34X^2-44X+144,\qquad
             \operatorname{disc}(f)=2^9\cdot3\cdot787^2 .
```

There are four real roots, by signs at $-6,-5,-2,2,6$. Modulo seven there is no root and the discriminant is a nonsquare, giving a four-cycle. Modulo 139 the factorization is

```math
(X+63)(X^3-61X^2+56X+42)
```

with root-free cubic, giving a three-cycle. Hence the group has order divisible by twelve and is not alternating, so it is G. Its quadratic field is $\mathbf Q(\sqrt6)$.

At three the reduction is $X(X-1)^2(X+1)$, giving two rational local roots. At two, 4 and 6 give polynomial values $-192,384$ with derivatives $36,628$, so each lifts by Hensel's lemma and the two lifts are distinct. Thus at both places the local splitting field is precisely the ramified quadratic field given by $\sqrt6$; inertia is generated by a transposition. At 787 the reduction is $(X-221)^3(X-122)$; inertia fixes one root and acts evenly, hence has odd order. The other finite primes are unramified.

Put

```math
\begin{gathered}
 F=\mathbf Q(\sqrt{-139}),\quad K=EF,\quad
 F'=\mathbf Q(\sqrt{-834}),\qquad c=\text{complex conjugation},\\
 G'=\operatorname{Gal}(K/F')=\{h c^j:(-1)^j=\varepsilon(h)\}\simeq S_4,\\
 H=\langle s,\tau c\rangle,\qquad M=K^H,\qquad
 M^+=K^{\langle H,c\rangle}.
 \end{gathered}                                                       \tag{3}
```

Here G acts by fixing F. We also write a bar for c. The quadratic F is unramified and inert at two and three, so the decomposition groups there in K are $\langle\sigma,c\rangle$, with inertia $\langle\sigma\rangle$, where any transposition $\sigma$ can occur by conjugacy. At 139 the decomposition group is generated by c and a three-cycle, with inertia $\langle c\rangle$. In particular:

* All inertia in $K/F'$ has odd order, and $K/M$ is everywhere unramified.
* For either of $\sigma=\tau,s\tau$, the prime in M below such a prime over two or three is c-fixed, with completion equal to that of $F'$; its Frobenius in $K/M$ is $\sigma c$. Indeed the decomposition group intersects H precisely in $\langle\sigma c\rangle$.
* The primes of M over 139 are c-fixed of relative degree three over $F'$, by the trivial intersection of their decomposition groups with H.

### 4. Making the transfer vanish in the right quotient

First find $u\in K^\times$ with

```math
s u=-u,\qquad \tau u=\bar u=u^{-1}.                \tag{4}
```

By [Hilbert 90, II, 1.22](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=76) we can find v with $s v=-v,\ \tau c v=v$, using the character of H with those signs. Now $v\bar v\in M^+$. We check it is a norm from M. At real places this follows from positivity. At an unramified inert place of $M/M^+$ the two valuations upstairs agree, since the primes of K over the single prime of M are conjugate under H and the ratios of conjugates of v are units. As $K/M$ is unramified, the product has even valuation downstairs and is a norm. Split places cause no condition.

At the remaining places, only two, three and 139 need consideration. At a chosen prime of K compare v with a local element having the same ratios under the local subgroup of H; their quotient belongs to the completion of M. Use 1 if the subgroup is trivial or generated by $\tau c$. If it is generated by $s\tau c$ use $\sqrt{-139}$. The product of the latter element with its conjugate is 139. At three this is a square. At two the completion of M is
$\mathbf Q_2(\sqrt{-834})=\mathbf Q_2(\sqrt{-2})$, and $139=3(139/3)$ is a norm since $139/3\equiv1\bmod8$ and $3=1^2+2\cdot1^2$. In these local comparisons c is in the decomposition group. By the [Hasse norm theorem](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=243) we may adjust v by an element of M to obtain (4).

The divisor of u descends to a divisor Y on M, since it is H-invariant and $K/M$ is unramified. It is anti-invariant under c. For a CM field L write

```math
\mathcal M(L)=
 \{\text{anti-invariant finite divisors of }L\}/
 \{\operatorname{div}v:\ v\in L^\times,\ v\bar v=1\}.
```

This group is finite, a quotient of the class group by $I\mapsto I-\bar I$. Norms and extension of divisors induce maps on these groups.

Take the product W of $g(u)$ over representatives of the six left cosets $gH$ in $G'$. It is defined up to a sign and

```math
\operatorname{div}_K W
                     =\operatorname{ext}_{K/F'}N_{M/F'}Y .
```

The character $g(W)/W$ of $G'$ is the sign character. Indeed a transposition in $G'$ fixes two cosets, one for each of $\tau c,s\tau c$ in H, since each has centralizer of order four and $|H|=4$. Their signs on u multiply to minus one, and the two-cycles contribute one. Also $W\bar W=1$. In particular W is **not** in $F'$, so vanishing in $\mathcal M(F')$ cannot be inferred from this divisor formula.

Here is the required correction. Write $a=\sqrt{-834}$ and set

```math
W_0=\sqrt6\,\frac{30+a}{102},\qquad
        \xi=4+a,\qquad \delta=W_0\,\xi/\bar\xi .
```

Then $W_0,\delta$ have norm one under conjugation and the same sign character as W under $G'$. Let
$Z=\mathfrak q-\bar{\mathfrak q}$
over five in $F'$, choosing the prime where $a\equiv1\bmod5$. We claim

```math
\operatorname{div}_K\delta=2\operatorname{ext}_{K/F'}Z,
        \qquad [N_{M/F'}Y]=2[Z]=6[Z]\quad\text{in }\mathcal M(F').
                                                                        \tag{5}
```

Indeed $30^2+834=6\cdot17^2,\ 4^2+834=2\cdot5^2\cdot17$. At 17 the two numerators vanish at opposite primes, since the roots are $4,-4$. Thus their contributions to $\delta$ cancel; at two and three the divisor of a norm-one element of $F'$ vanishes, and the divisor of $W_0$ there vanishes by the first norm identity or by the same assertion on $W_0^2$. At five the displayed square gives exactly $2Z$. Since $W/\delta$ and $\delta^2$ are norm-one elements of $F'$, this proves (5).

### 5. The full two-primary norm calculation

Put $Y'=Y-\operatorname{ext}_{M/F'}Z$. We prove

```math
[Y']_2\in
      N_{K/M}\,r Q\big(\mathcal M(K)_2\big)\ \subseteq\ \mathcal M(M)_2,
                                                                        \tag{6}
```

where the subscript takes the two-primary component. It is important to check **all** characters of two-power order, not just quadratic characters.

Let $\chi_M$ be any such nonzero character annihilating the image, viewed as a character of the class group of M. We use additive notation for its values. It vanishes on all c-fixed primes. Let $M'/M$ be its cyclic unramified extension by [class field theory](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=168). Then $M'\cap K=M$: any character of H arising from that intersection would vanish at both $\tau c,s\tau c$ by the c-fixed primes over two in §3, and they generate H. Thus $\chi_K=\chi_M\circ N_{K/M}$ has the full order of $\chi_M$, with corresponding field $L=K M'$.

The character $\chi_K$ is H-invariant and kills $rQ=3r-C$, hence is invariant under r as well by division by three. The two subgroups generate $G'$. Consequently $L/F'$ gives a central extension of $S_4$ by a cyclic two-group. Its restriction to H splits, being the compositum over M of two disjoint Galois extensions. Therefore every transposition has an involutive lift, and lifts of disjoint transpositions commute. This central extension splits: choose involutive lifts of the three successive adjacent transpositions. For two neighboring lifts the cube of their product is central and inverted by either of them, hence has order at most two. Multiply the second lift and then the third by central signs if needed to make both neighboring products cube to one. The Coxeter relations give a section.

There is thus a character of $\operatorname{Gal}(L/F')$ extending the prescribed character on $\operatorname{Gal}(L/K)$, trivial on this section. It gives an unramified character $\chi_0$ over $F'$, since $L/K$ is unramified and all inertia in $K/F'$ has odd order. By Frobenius compatibility
$\chi_M-\chi_0\circ N_{M/F'}$
factors through H. The two c-fixed prime choices above two give this difference the same value on the two transpositions in H: both primes have relative degree one and the prime below in $F'$ is unique. This character of H is either trivial or the restriction of the sign of $G'$. In the second case add that sign to $\chi_0$, again unramified, obtaining in either case

```math
\chi_M=\chi_0\circ N_{M/F'} .
```

In fact $\chi_0$ factors through $\mathcal M(F')$. It vanishes at the ramified rational places two, three and 139 by the c-fixed primes of odd relative degree in §3. Inert prime ideals are principal, and conjugate pairs sum to principal divisors. Thus it vanishes on invariant divisors, which suffices: if $I-\bar I=\operatorname{div}v$ with $v\bar v=1$, write $v=w/\bar w$ by Hilbert 90 and use $I-\operatorname{div}w$. Now (5) gives

```math
\chi_M([Y'])=\chi_0([N_{M/F'}Y]-6[Z])=0 .
```

The characters of the finite quotient separate its elements. This proves (6).

Raise u and $\delta$ to the same odd power n to remove the odd part of $[Y']$. By (6) choose an anti-invariant divisor $B_0$ on K of two-primary class with

```math
-[N_{K/M}rQ B_0]=n[Y'] .
```

On K one has $(1+s)E_0B_0=-\operatorname{ext}_{K/M}N_{K/M}rQ B_0$ by anti-invariance and the definition of H. Thus after multiplying the new u by a norm-one element of M, and retaining the letters $u,\delta$ for the new elements, (4) still holds and

```math
\begin{gathered}
   A_0=E_0B_0,\qquad (1+s)A_0=\operatorname{div}_K u-Z_0,\qquad
          Z_0=n\,\operatorname{ext}_{K/F'} Z,\\
   \operatorname{div}_K\delta=2 Z_0,\qquad
                  h Z_0=\varepsilon(h)Z_0\quad(h\in G).
 \end{gathered}                                                       \tag{7}
```

Here the last identity uses that G fixes F, not $F'$. The element $\delta$ is still fixed by the Klein four-group of even sign changes.

### 6. Realizing the sign

**A set of characteristics.** Choose p split completely in K with a prime $\mathfrak P$ above p such that

```math
\mathfrak P-\bar{\mathfrak P}=A_0+\operatorname{div}_K v_0,
            \qquad v_0\bar v_0=1,\qquad p\equiv3\bmod4 .              \tag{8}
```

This is possible on a positive-density set. As in [O, §5], prescribe an ideal class mapping to $[A_0]$ in the Hilbert class field over K. The further condition in (8) is independent: $K(i)/K$ is ramified above two. Indeed the dyadic completion of K has the three quadratic subfields given by $6,-139,-834$, none in the square class of $-1$. Adjoining i increases the local degree to eight but the residue degree remains two, since the local Galois group over the rationals has exponent two. Thus we can specify the nontrivial action on i and the indicated ideal class at once. The compositum is Galois over the rationals, and [Chebotarev](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=148) supplies the primes, choosing the indicated representative within its conjugacy class.

For these primes the prime of F below $\mathfrak P$ has a generator $\pi$ of norm p. Indeed $N_{K/F}A_0=0$ by $A_0=E_0B_0$, so (8) implies that the square of the ideal class is trivial. There is no nontrivial class of order two in F. For if an ideal and its conjugate are equivalent, Hilbert 90 applied to a generator of their ratio gives an invariant representative. Inert primes, conjugate pairs and the sole ramified prime, generated by $\sqrt{-139}$, are all principal.

**The coefficient list.** Take the d of [D, §4] for $b\ge5$, viewed in $\mathbf Z[G]$. We recall exactly which properties are used. The coefficients lie in $[0,b]$, some strictly inside. The natural matrix $\rho(d)$ has two equal first rows and binary rank two, with primitive right kernel X having two odd coordinates and largest absolute coordinate $10b^2-b$. The determinant of the sign-twisted matrix is four modulo eight, and the signed sum is invertible on the permutation quotient. For any integral column Y of even sum put

```math
Z(Y)=\sum_{h\in G}\tfrac12(1,1,1)\rho(h)Y\,h .
```

This is separate notation from the divisor Z of §4. Invert the group elements by $\ast$, and let $e_j$ denote the coordinate columns.

By [D, §2, (3)–(5)], after complementing and permuting coefficients if needed, we have an integral group-ring element R satisfying

```math
d^\ast E_0=R(1+s)E_0,\qquad
       \sum_h R_h\equiv0\bmod2,\qquad
                        X^\top\rho(R)e_3\equiv1\bmod2 .              \tag{9}
```

These assertions in [D] are purely integral and do not require a choice of field. The possible change negates the last row of the natural matrix, preserving X and all the required properties.

For multiplicative group-ring action $u^R=\prod_h h(u)^{R_h}$, put

```math
j=\sum_h\varepsilon(h)R_h,\qquad y=u^R\delta^{-j/2}.
```

The exponent is integral by (9). Equation (7) gives

```math
\operatorname{div}y=d^\ast A_0,\qquad y\bar y=1 .
```

Here is exactly where the correction over five disappears. It does not affect the phase either, since $Z(X)$ sums to zero on every coset of the four-group fixing $\delta$.

In place of the fourth-root formula of [D], we have

```math
u^{Z(Y)}=(-1)^{Y_3}.                     \tag{10}
```

For $Y=e_j-e_3$, $j=1,2$, the exponent is $C(1+\tau)(s_j-s)$. The ratio $s_j(u)/s(u)$ multiplied by its $\tau$-conjugate is $s_j(u)/s_{3-j}(u)=-1$ by (4), and C cubes this sign. For $Y=2e_3$ the exponent is $C(1+\tau)(1+s-s_1-s_2)$; the factor $u s(u)/(s_1(u)s_2(u))$ is sent to its inverse by $\tau$. These three vectors generate the even-sum lattice. Since
$Z(X)R=Z(\rho(R)^\top X)$,
(9) and (10) imply $y^{Z(X)}=-1$.

Finally

```math
D_*=\bar\pi^b y\,v_0^{d^\ast}
```

is integral, $D_*\bar D_*=p^b$, and the valuation of $h(D_*)$ at $\mathfrak P$ is $d_h$. This follows directly from (8) and the box bounds. We still have $D_*^{Z(X)}=-1$ by $Z(X)d^\ast=0$ and zero augmentation. Apply the [relative norm lemma](two-relations.md) of *Two relations*, §5, with initial field size p and sufficiently large odd field exponents. Complete splitting ensures its even-b condition. As in [D, §2], the natural rank and the invertible complementary factors give exactly three relations. The character has order two since it is nontrivial on the parameter $(1,1,1)$ and order four is excluded. Thus [T, (6)] gives $J_t=10b^2-b$ for odd t. This proves (1) with the stated attainments.
