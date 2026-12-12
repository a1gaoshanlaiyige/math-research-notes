# One isogeny measures the missing Tate classes
## A cut on actual self-powers, with an exact integral index and a growth law

> **导读**　不借未知代数循环，只用对角类与一个固定同源的拉回，就能把漏掉的 Tate 空间维数和关系余类数变成真正的切秩。前者的价格差给出各条独立关系出现的门槛，后者在有限幂读出整指数。本文为研究稿，未经同行评议。

The [code calculation](gaussian-cuts-and-tate-source-powers.md) used finite groups of signed Frobenius counts. Here no auxiliary copy of a symbol is required. We take the diagonal cycle on a self-power and apply a rational linear combination of pullbacks by iterates of **one isogeny** to the first factor. Its cut is taken between the two actual powers.

The first probe counts the missing **dimension** at any degree. In the middle degree its logarithmic rank comparison measures the rank defect and, when that vanishes, the remaining integral index up to exponentially small error. A second probe counts the missing **cosets**, giving the integral index exactly at a bounded power. Both probes are algebraic classes made out of already generated inputs. We separate these witnesses from an actual missing class: the distinction matters because high rank alone does not imply nongeneration.

### 1. Grades and the question

Let X be an abelian variety of positive dimension g over $\mathbf F_Q$, of characteristic p, with Q-power Frobenius endomorphism F. Take arithmetic Tate classes in rational $\ell$-adic cohomology, $\ell\ne p$. Let $J(X)$ denote the least positive j for which all Tate classes on all powers are generated from those on $X,\ldots,X^j$ by linear combinations, cups, and pullbacks and pushforwards by homomorphisms defined over the base field. The powers used in between are unrestricted. We do not allow auxiliary correspondences or assume algebraicity of these classes.

Take one $\alpha_i$ from each **distinct nonreal** pair of Frobenius eigenvalues on first cohomology. Write r for the number of pairs, $b_i$ for the multiplicity of either member, and

```math
\|z\|_b=\max_i |z_i|/b_i .
```

The zero-dimensional norm is zero. Over a splitting field give an exterior eigenmonomial the grade $z\in\mathbf Z^r$ whose entries are its counts at $\alpha_i$ minus those at $\bar\alpha_i$. The lattice $\Gamma$ consists of z for which there are parities $\epsilon_+,\epsilon_-\in\{0,1\}$, set to zero for absent real eigenvalues $+\sqrt Q,-\sqrt Q$, such that

```math
\sum_i z_i+\epsilon_++\epsilon_-\equiv0\bmod2,\qquad
   (-1)^{\epsilon_-}\prod_i(\alpha_i/\sqrt Q)^{z_i}=1.                   \tag{1}
```

These parities are unique if they exist, and addition of grades adds the parities modulo two. Thus forgetting the parities on admissible grades is injective. Write

```math
d=\operatorname{rank}\Gamma,\qquad
    L=L_j=\langle z\in\Gamma:\|z\|_b\le j\rangle_{\mathbf Z}.
```

This lattice and $\Gamma$ are stable for the action of absolute Galois by signed permutations. For instance, represent the test in (1) by a monomial of even degree, so that the normalizing power of Q is integral and is fixed. Galois can exchange the two real labels without affecting the projected lattice.

We will use two consequences of the [signed-count criterion](quadratic-extension-amplification.md), §1:

```math
J(X)\le j\quad\Longleftrightarrow\quad L=\Gamma,\qquad
  \text{every generated class is supported in grades in }L.            \tag{2}
```

For clarity, pullback preserves grades, cup adds them and pushforward preserves them by duality since the top grade is zero. Every admissible grade of width at most j occurs on $X^j$: take the excesses and the indicated real parities. The real multiplicities are even by the alternating pairing. For the converse one can place the wedge factors independently within the separate eigenspaces by [Tate's homomorphism theorem](https://pazuki.perso.math.cnrs.fr/index_fichiers/Tate66.pdf#page=1) and polynomial density of genuine pullbacks. Indeed integral homomorphisms are Zariski dense in their linear span, and exterior pullback is polynomial, so taking linear spans of pullbacks permits all equivariant block maps. Represent a sum of available grades in disjoint slots, including negative grades, then add opposite pairs and pairs at real eigenvalues until the unsigned counts agree with the target plus the top counts of a common number of extra copies. Reposition and project away those copies. This works for every target monomial of grade in L. All these span tests descend by linear algebra.

**One degree suffices for the grade set.** For H a positive integer put $q_H=\lfloor gH/2\rfloor$, and let $V_H$ be the Tate space in

```math
H^{2q_H}(X^H_{\overline{\mathbf F}_Q},
                                      \mathbf Q_\ell(q_H)).
```

The grades present in this space are precisely

```math
S_H=\Gamma\cap\{\|z\|_b\le H\}.
```

In fact a minimal monomial for z has even degree $e=\sum_i|z_i|+\epsilon_++\epsilon_-\le gH$. After its choice one can still insert $gH-e$ balanced pairs: at each nonreal pair there are $Hb_i-|z_i|$ such slots, and at a real eigenvalue of multiplicity b there are $Hb/2-\epsilon$. This suffices to attain $2q_H$. Thus we need neither a mixture of cohomological degrees nor variable ambient powers to represent the grades in $S_H$.

### 2. The same isogeny separates counts in every degree

There is a positive integer m for which the distinct numbers

```math
m-\beta,\qquad \beta\text{ a root of }F ,
```

are multiplicatively independent, using **both** roots of each nonreal pair and any real roots. Indeed, take a common finite Galois splitting field. For each rational orbit choose a different rational prime splitting completely in this field, avoiding all root differences and p; this is possible by [Chebotarev](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=148). Over this prime select a prime ideal and impose that m reduce to the representative root there. These are rational residue conditions, so the Chinese remainder theorem gives such m, which we can take greater than $\sqrt Q$. At the chosen prime ideal only that representative has positive valuation after subtraction from m. Conjugating gives a private valuation for every root, proving independence.

Fix the isogeny $\phi=[m]-F$. Its action on first cohomology has the nonzero eigenvalues above, and on a self-power we use the diagonal action $\phi^{\times h}$ on h copies. An exterior monomial with unsigned counts $a_\beta$ has pullback eigenvalue $\prod_\beta(m-\beta)^{a_\beta}$, also on the Tate-twisted geometric cohomology: this is a pullback of varieties, not the Galois action on the coefficient twist. Distinct unsigned count lists give distinct eigenvalues. This holds simultaneously for all h.

It follows that every Galois-stable condition on the unsigned counts, in any fixed power and degree, gives a projector polynomial with **rational coefficients** in the pullback by this isogeny. Interpolate the values 0 and 1 on the distinct eigenvalues using the polynomial of degree less than their number. Galois stability and uniqueness make its coefficients rational. Frobenius is semisimple, hence so is the operator being used. Applying the polynomial is a linear combination of pullbacks by actual iterates, including the identity. In particular it is an allowed operation. No claim of a low interpolation degree is needed.

### 3. Two legs: the missing dimension

Write $Y=X^H$, $n=gH$, and $V_{H,q}$ for the Tate subspace in degree $2q$, twist q. Let $V_{H,q}(M)$ be its subspace supported in grades in M, where $M\subseteq\Gamma$ is a Galois-stable subgroup, and put

```math
R_M(H,q)=\dim V_{H,q}(M).
```

In particular $V_{H,q}(\Gamma)=V_{H,q}$ and $V_{H,q}(L)$ is precisely the generated subspace by §1.

Start with the diagonal class of Y. On the first factor use §2 to project to the simultaneous conditions of degree $2q$, Tate eigenvalue $Q^q$ for F, and grade in M. The grade and eigenvalue tests use the unsigned counts in this degree. Denote this output by $D_M$. Only one Künneth summand survives. Pairing distinct Frobenius eigenspaces by duality shows that $V_{H,q}$ pairs perfectly with $V_{H,n-q}$. By the diagonal identity,

```math
D_M\in V_{H,q}\otimes V_{H,n-q},\qquad
    \operatorname{rank} D_M=R_M(H,q),\qquad
    \operatorname{rank}(D_\Gamma-D_L)=R_\Gamma(H,q)-R_L(H,q).         \tag{3}
```

Indeed the associated endomorphisms on $V_{H,q}$ are exactly the indicated projectors. In particular the last rank is the dimension of the missing space, even if one does not know any explicit non-generated class.

These are **rational algebraic cycle classes**: the only operations applied to the diagonal were rational combinations of actual isogeny pullbacks. Moreover the diagonal itself is obtained from the top class by diagonal pushforward; the top class of Y is obtained by external products from X. All these outputs are generated from the first power. The test does not claim their nongeneration. Nor is it a method to produce an algebraic representative for an arbitrary Tate class.

For the spectral interpretation fix any ordinary spectral system on a whole Euclidean flat over the coefficient field, and place the two legs at distance one. The value on any nonzero matrix of rank R is $\log_2 R$. Indeed invertible row and column changes and the deletion or insertion of zero directions identify it up to mutual restriction with the indicator of the diagonal subgroup of a cyclic group of order R. Apply the [Gaussian cut formula, Appendix A](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6481-L6533). The linear changes here are only to **evaluate** the cut, not additional operations permitted in generation. We never take a logarithm of the zero tensor.

### 4. The gap in cut prices, uniformly in the degree

On the signed space use the Euclidean metric with squared norm $\sum_i z_i^2/b_i$, and let $\operatorname{cov}_b M$ denote covolume in the real span for this metric, with value 1 in rank zero. Set

```math
e=d-\operatorname{rank} L,\qquad
           t=\frac q{gH},\qquad u=Ht(1-t).
```

For fixed X and j, uniformly as $u\to\infty$, we have

```math
\boxed{\displaystyle
  \frac{R_\Gamma(H,q)}{R_L(H,q)}
   =(4\pi u)^{e/2}\frac{\operatorname{cov}_b L}{\operatorname{cov}_b\Gamma}
          \big(1+O(1/u)\big).}                                         \tag{4}
```

If $e=0$ the right side can be sharpened to

```math
[\Gamma:L]+O(\exp(-c u))                         \tag{5}
```

for some $c>0$. This is a comparison between the prices of **two** nonzero tensors after taking the binary logarithm, not the price of their difference. Both spaces contain a balanced class in every codimension.

At $q=q_H$ the price difference consequently equals

```math
\frac e2\log_2(\pi H)
        +\log_2\frac{\operatorname{cov}_b L}{\operatorname{cov}_b\Gamma}
        +O(1/H).
```

The slope as a function of $\log_2 H$ reads the entire sequence of successive rank thresholds: the first j for which it is at most $(d-i)/2$ is the first j yielding i independent relations. After the slope becomes zero, the limiting intercept is the binary logarithm of the remaining index. Thus the limit is zero if and only if $J(X)\le j$.

**Proof of (4)–(5).** List all distinct roots separately, including the real ones. Write s for their number, $b=(b_\beta)_\beta$ for the corresponding multiplicity vector and $B=\operatorname{diag}(b_\beta)$. For M equal to L or $\Gamma$, let $\Lambda_M$ be the lattice of integer unsigned count lists with total **zero**, signed projection in M and prescribed parities at real roots as in (1). These formal count lists may have negative entries. Put $a_0$ equal to one balanced pair, either one of each of a nonreal pair or two at a real root. The lists of total $2q$ specifying our monomials are exactly

```math
a\in q a_0+\Lambda_M,\qquad 0\le a_\beta\le H b_\beta .
```

Every z in M admits a lift to $\Lambda_M$: first take counts with the right signs and real parities, then correct the even total with multiples of $a_0$. The common kernel is $\Lambda_0$, consisting of integer combinations of balanced pairs with coefficients summing to zero. In particular

```math
\operatorname{rank}\Lambda_M=s-r-1+\operatorname{rank}M,
     \qquad b-g a_0\in\Lambda_0.                                        \tag{6}
```

The dimension $R_M$ is the sum over these lists of $\prod_\beta\binom{Hb_\beta}{a_\beta}$.

Use $E(x)=\exp(2\pi i x)$. Let $K_M\subset(\mathbf R/\mathbf Z)^s$ annihilate $\Lambda_M$, with Haar probability measure. Binomial expansion and character orthogonality give

```math
R_M(H,q)\, t^{2q}(1-t)^{2gH-2q}
 =\int_{K_M} E(-q a_0\cdot x)
                \prod_\beta(1-t+t E(x_\beta))^{Hb_\beta}\,dx .        \tag{7}
```

For $0<t<1$ the absolute value of the integrand is at most
$\exp(-2u\sum_\beta b_\beta\sin^2(\pi x_\beta))$.
Thus outside a fixed small ball at zero it is $O(\exp(-c u))$.

Write $U=\mathbf R\Lambda_M,\ V=U^\perp,\ h=\dim V=r+1-\operatorname{rank}M$, using the ordinary dot product. Near zero the domain is a ball in V. The linear phase vanishes by (6), since $Ht b-q a_0=(q/g)(b-g a_0)$. The quadratic term in the exponent is $-2\pi^2u\,x^\top Bx$. The cubic term is odd and purely imaginary, bounded by $C u|x|^3$, with remainder $O(u|x|^4)$. These bounds are uniform up to both endpoints in t: after the linear term the derivatives of $\log(1-t+t E(y))$ of orders two through four have a factor $t(1-t)$ on a fixed neighborhood of zero. On $|x|\le u^{-2/5}$ expand the last exponential to first order in the cubic term. That term integrates to zero, and integrating $O(u|x|^4+u^2|x|^6)$ against the Gaussian gives relative error $O(1/u)$. The omitted annulus is exponentially small in $u^{1/5}$.

For clarity we give the measure factor. Put $\Lambda^{\rm sat}=U\cap\mathbf Z^s$. The identity component is $V/(V\cap\mathbf Z^s)$ and the number of components is $[\Lambda^{\rm sat}:\Lambda_M]$, by Smith form. The Euclidean covolume of $V\cap\mathbf Z^s$ equals that of $\Lambda^{\rm sat}$: their primitive top exterior products are Hodge dual up to sign, since each has relatively prime coordinates and their spans are orthogonal complements. Hence the local measure is Euclidean measure divided by $\operatorname{cov}(\Lambda_M)$. The Gaussian integral in (7) is therefore, up to relative error $O(1/u)$,

```math
\frac{(2\pi u)^{-h/2}}{\operatorname{cov}(\Lambda_M)\sqrt{\det(B|_V)}}
 =\frac{(2\pi u)^{-h/2}}{\sqrt{\det B}\ \operatorname{cov}_{B^{-1}}(\Lambda_M)} .
                                                                        \tag{8}
```

Here the restricted determinant uses an orthonormal basis, and the equality follows by the complementary principal minor identity in an orthonormal basis adapted to $U\oplus V$.

Finally, inside the hyperplane of total zero, the $B^{-1}$-orthogonal projection of a lift of z away from $\mathbf R\Lambda_0$ has entries $z_i/2,-z_i/2$ at each nonreal pair and zero elsewhere. Its squared length is $\sum_i z_i^2/(2b_i)$. Taking volumes in the exact sequence of (6) gives

```math
\operatorname{cov}_{B^{-1}}(\Lambda_M)
   =\operatorname{cov}_{B^{-1}}(\Lambda_0)\,
      2^{-\operatorname{rank}M/2}\operatorname{cov}_b M .
```

The ratio of (8) for the two groups gives (4). In equal rank their identity components coincide and their measures there differ by the exact factor $[\Gamma:L]$. Every other component is exponentially small, even after dividing by the leading power of u. This proves (5).

### 5. Four legs grouped into two: exact coset counts

Return to the middle degree $q_H$, and set $D=D_\Gamma$ from (3). For an optional modulus $N\ge0$, put

```math
B_N=L+N\mathbf Z^r,\qquad
 T_{H,N}=\operatorname{im}(S_H\longrightarrow\mathbf Z^r/B_N),
 \qquad m_{H,N}=|T_{H,N}|.
```

The choice $N=0$ means no reduction. Each finite set $T_{H,N}$ is stable under negation and contains zero. It need not be a subgroup.

On $Y^4$ take $D\boxtimes D$, using copies 1 and 2 for the first diagonal and 3 and 4 for the second. Apply §2 on **copies 1 and 3 together**, leaving the other two unchanged, to test whether the sum of their grades belongs to $B_N$. This is a Galois-stable count test on a fixed degree. Let the corresponding projector be P and form the two classes

```math
A=P(D\boxtimes D),\qquad
                  C=(1-P)(D\boxtimes D).
```

For the cut $12\mid34$,

```math
\operatorname{rank} A=m_{H,N},\qquad
        \operatorname{rank} C=
        \begin{cases}
             0 & m_{H,N}=1,\\
             m_{H,N} & m_{H,N}>1 .
        \end{cases}                                                      \tag{9}
```

Indeed over the splitting field decompose $D=\sum_{b\in T_{H,N}} D_b$ by the grade coset on its first copy. The $D_b$ are independent: each is a nonzero identity on a distinct direct summand. Therefore the two matrices in these bases are the negation permutation and the all-ones matrix minus this permutation. The latter has the rank of the all-ones matrix minus the identity, which gives (9) in characteristic zero. The ranks descend. At distance one we have a price of $\log_2 m_{H,N}$ on each nonzero output.

Only the first powers and allowed operations were used to make A and C. In particular (9) is **not** based on a monotonicity of cut rank under allowed maps. The synchronization of copies 1 and 3 takes a sum of products of maps across the displayed cut.

**A separate test that outputs missing classes.** On $Y^2$ take a Tate class $v\in V_H$ twice instead of using the two coevaluations, and apply the same 1 minus projector to $v\boxtimes v$. This vanishes for all j-generated v. For general v it has the second rank of (9), now between the two copies of Y. In fact after splitting coefficients all the finitely many coset projections of a general v are nonzero and independent; rational $\ell$-adic points avoid the finite union of proper linear subspaces by infinitude of the field. Whenever the output is nonzero it is a genuine non-generated class: all its total grades lie outside $B_N\supseteq L$. Equivalently this is contraction of the two dual legs of C against v. The v used to witness failure is not an extra free input to generation. In particular the construction does not deduce algebraicity of the missing classes from that of C.

### 6. An exact stopping power

Suppose first that $\operatorname{rank}L=d>0$. Choose d independent grades $w_i$ of width at most j in L and let D here denote the absolute value of any nonzero d-row minor of their column matrix. Then

```math
\boxed{\displaystyle
  m_{H,0}=m_{H,D}=[\Gamma:L]\quad
                \text{for }H\ge\max(1,\lceil dj/2\rceil).}             \tag{10}
```

Indeed Cramer's rule gives $D(\mathbf R\Gamma\cap\mathbf Z^r)\subseteq L$, whence $\Gamma\cap B_D=L$. For any element of $\Gamma$, expand it in the $w_i$ and reduce each coefficient to $[-1/2,1/2]$ by subtracting integer multiples. The resulting element represents the same coset and has width at most $dj/2$. This proves (10), and if all multiplicities are one the ceiling can be replaced by a floor because widths are integral. The same representative argument gives $m_{H,N}=|(\Gamma\bmod N)|/|(L\bmod N)|$ at this power for every positive N. If $d=0$, every test has one coset and $J(X)=1$.

When $e>0$ an independent collection of d target grades already supplies a witness: at least one lies outside $\mathbf Q L$. At a power covering their widths use $N=0$, or any prime not dividing a nonzero d-row minor of this collection. The images of the collection have rank d there while the images of L have rank at most $d-e$. Thus the second rank of (9) is positive. In general there is no requirement that a given small modulus detect the failure.

There is also a counting interpretation parallel to (4). Put $L'=\Gamma\cap\mathbf R L$, and let P now denote the projection of the closed unit width ball in $\mathbf R\Gamma$ to $\mathbf R\Gamma/\mathbf R L$. Normalize volume there by the quotient lattice $\bar\Gamma=\Gamma/L'$. For $e>0$ we have

```math
m_{H,0}=[L':L]\operatorname{vol}_{\bar\Gamma}(P)\,H^e
                                +O(H^{e-1}).                           \tag{11}
```

To see this, each projected point in $HP\cap\bar\Gamma$ sees at most $[L':L]$ cosets. If it is in $(H-c)P$, all those cosets occur, since one can lift it first over the reals and then in each coset within bounded distance by rounding a basis of L along the kernel. Choose c equal to a covering bound in the width norm. The lattice point count in each of the two projected polytopes differs from volume by $O(H^{e-1})$, by covering the boundary with translates of one fixed fundamental domain. This proves (11). The full slope e for the coset count differs from the half-slope in (4), which weights cosets by their cohomological dimensions.

In fact $m_{H,0}$ is eventually a quasipolynomial. Include $(0,0)$ and take all pairs $(H,z)$ with $z\in S_H$. This is a finitely generated monoid: its real cone is generated by finitely many rational rays, which may be scaled into the lattice, and subtracting integer multiples of those generators leaves a lattice point in a bounded region. Its image in $\mathbf N\times(\Gamma/L)$ is likewise finitely generated, and $m_{H,0}$ counts distinct elements of height H in that image. For each choose the lexicographically least exponent vector in a fixed finite generating set of positive heights $h_i$. The nonchosen exponent vectors form an upward-closed subset, with finitely many minimal vectors: any infinite sequence of vectors has a coordinatewise nondecreasing subsequence by selecting successively in each coordinate. Inclusion-exclusion on their upper orthants gives a counting series with denominator $\prod_i(1-T^{h_i})$, proving the assertion by taking a common multiple of the heights.

### 7. A numerical certificate over the field of thirteen elements

Use the two ordinary threefolds of the [code calculation, §3](gaussian-cuts-and-tate-source-powers.md). On $X(n)$, for $n=4,6$, the selected roots are $\pi_n,\zeta_n\pi_n,\zeta_n^2\pi_n$ with $\pi_4=3+2i,\ \pi_6=3+\zeta_6$. These examples have identical signed-coordinate Gaussian cut profiles at every source level and modulus, over the original field.

The integer **m = 6** works at every power for both examples. For the selected roots the norms of $6-\beta$ in their respective quadratic fields are

```math
(13,73,85),\qquad(7,37,79).
```

All prime factors are split and occur with exponent one in their respective list; conjugating exchanges the two primes above each. Thus the private valuations of §2 exist directly. There is no need to avoid the characteristic prime in a certificate where the valuations have been verified.

At $j=2$ we have

```math
\Gamma(n)=\mathbf Z U+\mathbf Z V_n,\qquad
       U=(1,-2,1),\quad V_n=(n/2,0,-n/2).
```

For $n=4$, $L=\Gamma$. For $n=6$, $L=\mathbf Z U$. The coefficient of $V_6$ is $(x-z)/6$ on a grade $(x,y,z)$. Thus for $n=6$

```math
m_{H,0}=2\lfloor H/3\rfloor+1 ,
```

since each permitted coefficient occurs on a multiple of $V_6$ alone. At $H=3$, reduction modulo 9 sees all three cosets: $aV_6$ belongs to $L+9\mathbf Z^3$ precisely when 3 divides a, by the middle coordinate and then the first. Reduction modulo 3 sees only one coset.

For the two-leg test use $H=3,\ q=4$, i.e. degree 8 on the first power $Y=X^3$ and degree 10 on its partner. On $X(6)$ precisely two grades are missing, $\pm V_6$. Each uses all the slots of the first and last pairs in their prescribed directions. The middle pair supplies one balanced pair, with three choices at each root. The missing dimension is therefore **18**. All dimensions can be checked by summing, over the allowed grades, the coefficients of $t^8$ in

```math
\prod_{i=1}^3
          \sum_{a-b=z_i}\binom3a\binom3b\,t^{a+b},
                   \qquad 0\le a,b\le3 .
```

The two-leg ranks $(R_\Gamma,R_L,R_\Gamma-R_L)$ are $(4050,4050,0)$ for $X(4)$ and $(3420,3402,18)$ for $X(6)$. The nonzero missing-dimension probe on $X(6)$ has price $\log_2 18$, whereas its coset probe in (9) has price $\log_2 3$. These numbers measure different losses, both invisible to the natural coordinate cuts of the filtered code.
