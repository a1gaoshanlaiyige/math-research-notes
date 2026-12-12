# The exceptional residue class modulo sixty
## Optimal slopes for the upper Tate-source spectrum

> **导读**　从哪一个斜率开始，所有较大的源幂都落在二次特征给出的数列里？除一类特征外，最优斜率恰是最大斜率的一半。特征模 60 余 11 时，五次单位根带来一列额外的奇数。本文为研究稿，未经同行评议。

The [upper-spectrum theorem](upper-spectrum-and-stability.md), abbreviated [S], describes a range in which the arithmetic Tate-source threshold $J(X)$ must be a multiple of the number of roots of unity of one split imaginary quadratic field. It also gives a unique two-orbit test and a field-extension rule in this range. We find the optimal **linear coefficient** of the cutoff in each characteristic.

As in [S], X ranges over g-dimensional abelian varieties over finite fields of characteristic p with abelian Frobenius splitting field. The operations on rational $\ell$-adic arithmetic Tate classes are linear combinations, cup products and homomorphism pullbacks and pushforwards over the base field, for $\ell\ne p$. Recall $C_2=8,\ C_3=12,\ C_p=6$ otherwise. Define

```math
w=\begin{cases}
 6&p\equiv1\bmod3,\\
 4&p\equiv5\bmod12,\\
 2&\text{otherwise},
 \end{cases}
 \qquad
 \mathcal E_p=
 \begin{cases}\{4,6\}&p\equiv1\bmod12,\\ \{w\}&\text{otherwise}.\end{cases}
```

**Theorem.** Both the interval and the stability statements of [S] hold with the following threshold in place of T:

```math
T_*=\begin{cases}
 \max\{C_p,wg/2\} & w=4,6,\\
 \max\{C_p,g,\ 3\lfloor(g-2)/2\rfloor-2\} & p\equiv11\bmod60,\\
 \max\{C_p,g\}&\text{otherwise}.
 \end{cases}                                                              \tag{1}
```

In particular, **outside the exceptional residue class**, for $w=2$ and $g\ge C_p$ the possible values above g are exactly the even integers in $(g,2(g-3)]$.

Each linear coefficient in (1) is best possible, even for principally polarized examples. More precisely, take the largest value of J not divisible by any member of $\mathcal E_p$ in exact dimension g, or zero if none exists. Its limsup after division by g is $w/2$ outside $p\equiv11\bmod60$, and $3/2$ in that residue class. In the latter case the actual floor expression in (1) is attained by excluded odd values in infinitely many dimensions.

The upper bounds require work only for $w=2$. The obstruction giving the exceptional slope comes from fifth roots of unity, not the order of a phase in a split quadratic field.

## 1. An improved pair budget

Use the notation of [S], §1. For a pair sharing a quotient U of order $2m$, its usual even valuation relation z and the m translates up to sign have entries on i bounded after normalization by $D_j=g_j/m$. The analogous bound holds on j. Their phase is in the field of U, completely split at p. We show that for $w=2,\ m\ge2$ the normalized row cost can be kept at **$2g_j$** on i, and the individual cost at $g_j$ except for one case at $m=2$. All estimates are simultaneous on both sides.

Complex conjugation is $\iota$. We use repeatedly that a half-sum or half-difference of two translates of z is integral and even by [S], §3. A phase in the field of U has order prime to three, with two-part at most two, since at these characteristics p does not split in the Eisenstein or Gaussian field. Consequently $3I-\tau$, with $\tau$ cubing the phases, always gives an exact correction of cost at most four preserving a translation-stable span.

**Even m at least four.** If $2S=\iota$ in U, write S also for its operator. Use $(I-S)z/2$ and its translates. They span the original translate space since $S^2=-I$ there. At any row the m absolute entries before correction sum to at most $mD_j/2$: the translates pair under S and each pair of real values $a,b$ is replaced, up to signs, by $(a-b)/2,(a+b)/2$, of total absolute value $\max(|a|,|b|)$. Apply $3I-\tau$. This proves the row bound, and $4D_j\le g_j$.

If no such S exists, U has an involution S different from $\iota$, since its Sylow two-subgroup is not cyclic. Use the two families $(I\pm S)z/2$, each with $m/2$ translates up to the indicated stabilizing signs. Their joint span is the original one. The same two-value calculation gives total row cost at most $mD_j/2$ before correction, and the same estimates follow.

**Odd m.** Order at most two is handled by multiplication by the phase order. Otherwise let r be the odd part of the phase order. Since $\varphi(r)\mid2m$, r is a power of a prime $l\equiv3\bmod4,\ l\ge7$. Let H be the odd part of U, so $U=\langle\iota\rangle\times H$. The action of H on the r-th roots is precisely the subgroup of squares in $(\mathbf Z/r)^\times$, since the full action is surjective and the square subgroup has odd order and index two.

There are two nonzero squares $a,b\bmod r$, both units, with $a+b=-2\bmod r$. Indeed $x^2+y^2=-2$ modulo l has $l+1$ solutions by the norm from $\mathbf F_{l^2}$, of which at most four have a zero coordinate. Lift a remaining solution by Hensel's lemma. Choose $S_a,S_b\in H$ with those actions. Use as generator and take all translates of

```math
v=\tfrac12(2I+S_a+S_b)z .
```

This is even integral, and its phase has odd order: write it as $2z$ plus two half-differences $(S-I)z/2$. Each half-difference has zero sum of translates under the odd-order cyclic group generated by S, so the product of the conjugate phases is one. An odd number of equal two-primary signs can give one only when the sign is trivial. Now $\theta(v)^2=1$ by the choice of a and b, so v is exact. The correcting operator is invertible: simultaneous eigenvalues of $S_a,S_b$ have odd order and cannot both be $-1$. Its absolute coefficient sum is two. This gives row cost at most $2g_j$ and individual cost at most $2D_j\le g_j$.

**The four-element quotient.** When $m=2$, a phase of order exceeding two forces $U=C_4$ with field $\mathbf Q(\mu_5)$, and the phase order divides five by [S], §3. Since p splits there and $w=2$, this requires $p\equiv11\bmod60$. Use $2I-S$ with S squaring the phase. It interchanges the two antipodal pairs as a quarter-turn. If their original signed values are $a,b$, the row sum after correction is bounded by

```math
|2a+b|+|2b-a|\le4D_j=2g_j .
```

This follows by convexity on the square $[-D_j,D_j]^2$. The individual bound is $3D_j$, improved to $3D_j-2$ unless both entries have absolute value $D_j$, by their common parity.

Only the case $D_j=\lfloor(g-2)/2\rfloor$ with both entries saturated needs further work for (1). Then $g_i=2$, since $g_i$ is positive even and the remaining dimension is at most three. On i the two entries are signs because $D_i=1$. On both orbits the valuation functions are inflated from sign patterns on $C_4$; the four antipodally odd sign patterns there are translates of one another. Thus up to sign there are two independent columns with repetitions. Neither orbit can share any active character outside this pair, since at most one other dimension is available and both characters have order four. Use two sum-zero paths as in [The arithmetic source threshold in every dimension](complete-dimension-law.md), §2, abbreviated [A]. This isolated part costs at most six individually and twelve in row total.

## 2. Internal rows

For $w=2$ we claim that the internal rational basis in a nonsupersingular orbit of dimension $g_i$ may be taken to have width at most six and normalized row total at most $2g_i$, with just one possible exception: a two-dimensional pure quadratic orbit may cost six instead of four. In this section write d for its oriented label count, b for multiplicity, t for its number of active characters and $r=d-t$.

For $b\ge2$ use [A], (10): $(4r+8)/b\le2bd$. For $b=1,t=1$ use the path bound twelve at $d\ge6$, the costs $0,6,6$ at $d=1,3,5$, and the bound eight at four from [Strict linear range](rigidity-strict-linear-range.md), (3). At two it must be pure by the parity of its quadratic projection, and costs at most six. For $b=1,t=2$ the path and triangle basis of that same reference, (2), costs at most twelve, sufficient at $d\ge6$. The only smaller possibilities are $d=2,4$, with costs zero and at most eight by [A], §7.

Suppose now $b=1,\ t\ge3$. Charge each inactive primitive block of order h a baseline of twice its dimension $\varphi(h)$, using the estimates of [A], §4.

* At powers of two of order at least four there is no excess. For other $h>2$, the cost $3\cdot2^{\omega(h)-1}$ is at most $2\varphi(h)$ except at $h=6$. Indeed the ratio $2^{\omega(h)-1}/\varphi(h)$ for even h is a power-of-two factor at most one times the product of $2/(l^{a-1}(l-1))$ over odd prime powers $l^a\Vert h$. Outside the stated exception this is at most one half for a non-two-power.
* At order six the phases are odd by [A], (9), and each has order one, three or seven. The only odd primes with cyclotomic degree dividing six are three and seven. A ninth root cannot occur since $3\mid u^2-u+1$ forces $u\equiv-1\bmod3$ and then $u^2-u+1\equiv3\bmod9$; use (9) of [A]. Both primes cannot occur in the same degree-six field. If the phases have order dividing three, correct by $I-S$ for S of order three in the cyclic quotient. It fixes the cube roots when present and acts without fixed vectors on the primitive block. The path basis costs at most four after correction. The seven case may cost six, but occurs on at most one block: its degree-six fixed field must be $\mathbf Q(\mu_7)$, which determines the orbit of primitive characters.
* The inactive quadratic blocks together cost at most twice their number plus six: only the Eisenstein and Gaussian fields can cost six and four, respectively. If these two highest costs both occur, a seven case in the preceding bullet is impossible. Indeed the orbit field would contain $\mathbf Q(\mu_{84})$, forcing $24\mid 2d$. For the two quadratic sign vectors $v_1,v_2$, their half-difference is then integral and even, since exactly $d/2$ oriented signs disagree. Its phase belongs to $\mathbf Q(\mu_{12})$, as it is fixed by the intersection of the two character kernels. Its square would be the ratio of phases of orders six and four and hence have order twelve, impossible in that field.

If the two highest quadratic costs do not both occur, the quadratic excess is at most four and the seven case adds at most two. Thus the total bound is $2r+6\le2d$, proving the claim.

## 3. Using the new budgets

Take $w=2$. Repeat [S], §§2–5, with target $T_*$. All individual nonquadratic edges now fit by §1; the cost on any row outside an endpoint of the exceptional internal estimate is at most $2g$. Isolated supersingular or path clusters have total at most twelve. Remove in advance each isolated cluster of pure orbits for the same quadratic character and use its sum-zero path; it has no frequency in common with another cluster.

For the two-dimensional pure orbit in §2 one must absorb two extra units. When using all edges, it has a nonpure neighbour or it was removed. The cost of an edge with that neighbour saves at least four because its absolute quadratic projection is at most its dimension minus two. Any discarded edge saves at least two against the full budget. Thus the full rounding step still works. This also handles the case in which the large quadratic character has an alternative edge sharing more than one frequency.

In the remaining large-character case let j be the large orbit, write $a=|A_j|>T_*/2$, and use the notation $S,W_0,Z_i$ of [S], §4. In particular $g_j\ge a\ge4$, and j cannot be the exceptional two-dimensional orbit. The only new issue is the lift on a small endpoint $i\in S$. The rounded contribution from the basis of $W_0$ there is at most $g-g_j+1$, instead of $g-g_j$, if i is exceptional. In either half-edge argument of [S], the rational representative adds at most a. When j is nonpure this is at most $g_j-2$, absorbing the extra unit.

When j is pure, the cluster was either removed or it has a nonpure neighbour. Its only frequency is quadratic. The concentrated label relation in [S], §4, gives $q\le |A_i|$ for **any** chosen neighbour i: this argument uses no uniqueness of i. Also [S], (9), applies without uniqueness, since it only uses the action on the j-projection. Hence for any intermediate lattice in (10) of [S] the positive projection generator d is at most $2|A_i|$. In the single-edge lift using $\lambda=d/P_j(Z_i)$, one has

```math
\lambda e_i\le2/g_j\le1/2 .
```

The lift costs at most two on i before rounding, and at most $g_i$ on j. This fits even with the extra unit on i, and disposes of the pure case directly.

All tests and base-extension arguments of [S] now apply unchanged: $T_*\ge g$ suffices for uniqueness of the large quadratic character and for the half-edge comparison. The closer-to-the-top assertion (3) of [S] already follows from its original range, since there $a\ge4g/5$. The lower constructions of [S], §7, apply to the additional integers too. This proves (1).

## 4. A quartic pair with an odd large threshold

Let $p\equiv11\bmod60$, let $D\ge3$ be odd and put $g=2D+2$. We exhibit a principally polarized product with

```math
J=3D-2=3g/2-5 .                               \tag{2}
```

Set $K=\mathbf Q(\zeta)$ for a primitive fifth root and let $S\zeta=\zeta^2$, so $S^2$ is complex conjugation. The prime p splits completely. A prime over p has a generator $\gamma$ of norm p: the Minkowski bound $(4/\pi)^2(4!/4^4)\sqrt{125}<2$ gives class number one. Set

```math
\Pi=\gamma S\gamma,\qquad Q=p^D,\qquad
 \alpha=\zeta\Pi^D,\qquad
 \beta=-\zeta\Pi^D\,\overline{S\gamma}/S\gamma .
```

The norms $\Pi\bar\Pi=p,\ \alpha\bar\alpha=\beta\bar\beta=Q$ and the displayed prime factors show that these are integral Weil numbers. In cyclic order starting at $(\gamma)$ the slopes of $\alpha,\beta$ are respectively

```math
(1,1,0,0),\qquad(1,1-1/D,0,1/D).
```

The patterns have trivial stabilizer and are not translates, and the same remains true for all positive powers. Since p splits completely, [Honda–Tate, Remark 2.3](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) gives simple multiplicities one and D, unchanged under extension. Thus the two factors are geometrically simple, nonisogenous even geometrically, and of dimensions two and $2D$. Both isogeny classes admit principal polarizations by [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2), since K ramifies over its real subfield at five.

Use the four oriented labels $\alpha,S\alpha;\beta,S\beta$. The rational valuation kernel has basis

```math
v=(D-1,-1;-D,0),\qquad Sv=(1,D-1;0,-D).
```

Indeed the two $\alpha$-columns are independent, and the identity

```math
\big(\Pi^D\,\overline{S\gamma}/S\gamma\big)^D
                   =(\Pi^D)^{D-1}\overline{S(\Pi^D)}
```

gives both relations after normalization. In a combination $xv+ySv$ integrality first implies $Dx,Dy\in\mathbf Z$. The first two coordinates then force x and y integral since their matrix has determinant $(D-1)^2+1$, coprime to odd D. The two basis vectors have even sum. Direct substitution gives

```math
\theta(v)=-\zeta^2,\qquad
                       \theta(Sv)=\theta(v)^7 .
```

The first phase is primitive of order ten. Thus exactness says $x-3y\equiv0\bmod10$. Equivalently $x+iy\in(3+i)\mathbf Z[i]$, because the two quarter-turn generators satisfy the congruence and their determinant is ten.

The first two coordinates are the real and imaginary parts of $(D-1-i)(x+iy)$. For $x+iy=3+i$ they are $3D-2,D-4$; the normalized last two coordinates in absolute value are three and one. This vector and its quarter-turn generate the lattice in width $3D-2$. Any nonzero Gaussian multiple other than a unit multiple has first-pair maximum at least

```math
\sqrt{10}\sqrt{(D-1)^2+1}>3D-2 ,
```

by the Euclidean norm (the squared difference is $(D-4)^2$, positive for odd D). This proves (2). For example $p=11,\ \gamma=1+2\zeta,\ D=7$ gives dimension sixteen and $J=19$.

One may increase g by one without changing (2) by adjoining the ordinary elliptic factor with trace one over $\mathbf F_p$, extended to the given field. The quartic cyclic field K has only a real quadratic subfield, so the extra quadratic character is independent and its signed coordinate must vanish. Thus the floor in (1) is sharp along both parities for infinitely many g.

## 5. The other coefficients

For any p use an imaginary quadratic F split at p with $w$ roots of unity. Take $\gamma$ generating a principal power of one p-prime and $\epsilon\in F$ of order $w/2$. For odd $B\ge5$ take u and v with $(B-2)u+Bv=1$. The even-dimensional construction of [Two factors change the scale](mixed-abelian-characteristic.md), §8, with the smaller phase

```math
\alpha=\epsilon^u\gamma^B,\qquad
                 \beta=\epsilon^v\gamma\bar\gamma^{B-1}
```

gives principally polarized examples of dimension $B+1$ with $J=(w/2)(B-2)$. This is not divisible by any element of $\mathcal E_p$: for $w=2$ it is odd, for four it is twice an odd integer, and for six it is three times an odd integer, even when four is another allowed order. Together with (2) and the upper interval, this proves the claimed optimality. ∎
