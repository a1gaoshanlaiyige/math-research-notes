# One pole and the field of pure Mahler type
## An inverse theorem for approximation in a fixed number field

*Candidate proof. Not externally refereed or formally verified.*

> **导读**　把一个越来越准的代数近似序列固定在同一个数域中，再考察极限的所有代数函数值。只要最小逼近次数没有上升，对应的代数曲线就必须是有理曲线，而且原变量只能有一个极点。若进一步要求别的固定次数都不能反复逼得任意准，这些超越数加上底域，恰好构成一个单变量有理函数域。生成元把原变量写成多项式，多项式的次数由相邻两次近似的间隔控制。
>
> 次数界可以取到等号。反之，单看最小次数，即使平方根和立方根各自都达到了最小值，把两者相加却可能离开这一类。

### 1. Which algebraic functions keep the smallest degree?

For an algebraic number use the height H given by the largest absolute coefficient of the primitive minimal polynomial over the integers, with a lower cutoff at 2. For a vector take the maximum height of its entries. At our chosen complex embedding use the maximum norm. For a number field L and a vector v with at least one transcendental coordinate, put

```math
\mathscr D_L(\mathbf v)=
 \left\{d\ge1:
   \begin{array}{l}
     \text{there are algebraic vectors b with }
     [L(\mathbf b):L]=d,\quad H(\mathbf b)\to\infty,\\
     -\log\|\mathbf v-\mathbf b\|/\log H(\mathbf b)\to\infty
   \end{array}\right\}.                                                \tag{1}
```

We use exact degrees. In the scalar case over the rationals the minimum, if finite, is the Mahler U-type. Call a number **pure of type h** if its set (1) over the rationals is precisely $`\{h\}`$. For real targets restricting to real approximants will give the same sets here.

Fix a number field $`K\subset\mathbb R`$ of degree $`h\ge2`$; total reality is not required. Suppose $`\alpha_i\in K`$ have a common denominator (some fixed positive integer times each is integral), and converge to a real number $`\alpha`$. Require

```math
\begin{aligned}
 &|\sigma(\alpha_i)|\longrightarrow\infty
                   &&\text{for every embedding }\sigma\ne{\rm id},\\
 & X_i=\prod_{\sigma\ne{\rm id}}\max(1,|\sigma(\alpha_i)|),\quad
     L_i=-\log|\alpha_i-\alpha|<\infty,\\
 & \log X_i=o(L_i),\qquad
                   \log X_{i+1}=O(L_i).
 \end{aligned}                                                         \tag{2}
```

In (2) count complex embeddings separately. Assume the $`\alpha_i`$ are distinct and the $`L_i`$ eventually increasing. The latter assumption can be replaced by
$`\log X_{i+1}/\log X_i\to\infty`$, as will follow below.

Set $`F=\overline{K(\alpha)}`$ inside $`\mathbb C`$. For any number field L let $`M=LK`$ and $`h_L=[M:L]`$. Write

```math
\Lambda=\liminf_i\frac{\log X_{i+1}}{L_i}.
```

**Theorem 1.** Under (2) with the stated sequence conditions, $`\alpha`$ is transcendental and $`1\le\Lambda<\infty`$. The following assertions hold simultaneously for all L.

1. For every finite vector v in F with a transcendental entry, $`\mathscr D_L(\mathbf v)`$ is a nonempty finite set of multiples of $`h_L`$, none exceeding $`h_L[M(\alpha,\mathbf v):M(\alpha)]`$.
2. If $`h_L\in\mathscr D_L(\mathbf v)`$, then

```math
M(\alpha,\mathbf v)=M(w),\qquad
                 \alpha=B(w),\quad B\in M[T].                       \tag{3}
```

In particular $`\alpha`$ has just **one geometric pole** on the smooth projective curve of this field. No restriction on the other degrees in (1) is needed.
3. The set

```math
\mathcal P_L=M\ \cup\
     \{v\in F\setminus\overline{\mathbb Q}:\mathscr D_L(v)=\{h_L\}\}
```

is a field, and for **one** w and polynomial B depending only on the field,

```math
\mathcal P_L=M(w),\qquad \alpha=B(w),\qquad
       \deg B=[\mathcal P_L:M(\alpha)]\le [M:K]\Lambda .             \tag{4}
```

In particular the field of pure type h, with K adjoined, has degree at most $`\Lambda`$ over $`K(\alpha)`$, and equals $`K(\alpha)`$ if $`\Lambda<2`$.

This is a restriction on the field generated **together with** the input, not on the degree of an arbitrarily chosen plane equation. In part 3 the qualifier “in F” is essential. Part 2 will be proved even for sporadic occurrences of the small degree, by using the sample just *before* each such occurrence, whether or not that sample has small degree.

Here is the realization in the reverse direction.

**Theorem 2.** Let $`B_1,\ldots,B_t\in\mathbb Z[T]`$ be nonconstant polynomials with positive leading coefficients. Choose any finite real numbers $`\lambda_j\ge\deg B_j`$ and any $`\omega>0`$. There are sequences as in (2) with $`\alpha_i`$ integral and $`\alpha`$ arbitrarily large, and with an index $`j(i)`$ cycling through $`1,\ldots,t`$, such that

```math
L_i=\omega X_i+o(1),\qquad
 \frac{\log X_{i+1}}{L_i}=\lambda_{j(i+1)}+o(1).                    \tag{5}
```

Take $`w_j`$ to be the large positive inverse of $`B_j`$ at $`\alpha`$. For all the vectors and fields of Theorem 1,

```math
\boxed{\displaystyle
   \mathscr D_L(\mathbf v)
       =\left\{h_L[M(w_j,\mathbf v):M(w_j)]:1\le j\le t\right\}.}    \tag{6}
```

Thus $`\mathcal P_L=\bigcap_j M(w_j)`$. In particular **every** positive integral degree in (4) for $`L=\mathbb Q`$ can occur with equality, including for any specified single polynomial as above. One may impose a common positive scale on $`X_i`$ in (5) by adjusting $`\omega`$.

The only companion input is [A common set of inputs for exact Mahler types](a-common-set-of-inputs-for-exact-mahler-types.md), below [U]. We use its elementary specialization device, Lemma 3, for Theorem 2. Theorem 1 is independent of that device.

### 2. All sufficiently accurate approximations

The norm of a nonzero difference of two algebraic numbers of bounded degree is bounded below after clearing the leading coefficients of their primitive minimal polynomials. Since all conjugates have size $`O(H)`$ and these leading coefficients are at most H, we have, with the exponent depending only on the degree bound,

```math
|a-b|\ge(H(a)H(b))^{-C}\quad (a\ne b).
```

The same bound holds for unequal vectors of fixed length and bounded degree. In particular $`H(\alpha_i)\le X_i^C`$ for late i by (2) and the common denominator, so $`\alpha`$ is transcendental. Taking the norm over K of $`\alpha_i-\alpha_{i+1}`$ gives

```math
L_i\le \log X_i+\log X_{i+1}+O(1).              \tag{7}
```

This uses monotonicity of the errors. If instead the log ratio tends to infinity then $`L_{i+1}\gg\log X_{i+2}\gg\log X_{i+1}`$ with the second ratio tending to infinity. The norm thus forces (7) also in that case, and $`L_{i+1}/L_i\to\infty`$. In either formulation we now have

```math
\log X_{i+1}/\log X_i\longrightarrow\infty,\qquad
    \log X_{i+1}\asymp L_i,\qquad L_{i+1}/L_i\longrightarrow\infty.
```

For $`v\in F`$ use the analytic branch at $`T=\alpha`$ of its minimal equation over $`K(T)`$ corresponding to v. This is well-defined since $`\alpha`$ is transcendental and characteristic is zero. Denote its value at $`\alpha_i`$ by $`v[i]`$ for late i. Identities on any fixed finite list of elements specialize simultaneously, with constants fixed: one may take a primitive element over $`\overline{\mathbb Q}(T)`$ for their finite extension there and then use rational expressions on its branch. Nonzero denominators remain nonzero. All entries of a fixed vector specialize with bounded degrees, $`H(\mathbf v[i])\le X_i^C`$, and

```math
\|\mathbf v[i]-\mathbf v\|\ll e^{-L_i}
                                     \ll X_{i+1}^{-a}\quad(a>0).    \tag{8}
```

For the height assertion, the coefficients of monic equations have conjugates and common denominators of polynomial size in $`X_i`$, by the norm bound for inverses. Clearing on the roots gives the assertion. For a real value the local branch is real on real inputs, by conjugation and simplicity for the equation over K.

We recall the gap argument of [U, §§5–6]. Fix a bound on the absolute degree of b, let $`H=H(\mathbf b)`$, and choose $`C_0`$ such that the norm bound above gives
$`\|\mathbf b-\mathbf v[i]\|\ge (H X_i)^{-C_0}`$ unless they are equal. Take the first late i with $`X_{i+1}\ge H^D`$ for fixed $`D>4(C_0+1)/a`$. Then $`X_i<H^D`$, and (8) is smaller than half this lower bound for large H. Thus all approximations beyond a fixed exponent and height **are** specializations. Conversely their heights tend to infinity for v with a transcendental entry (finiteness at bounded degree and height), and (8) with $`\log X_i=o(L_i)`$ gives unbounded exponent. Consequently

```math
\mathscr D_L(\mathbf v)=
        \{d:[L(\mathbf v[i]):L]=d\text{ for infinitely many }i\}.   \tag{9}
```

In applying this equality one can fix any one d on the left, hence an absolute degree bound. The assertion about the scalar polynomial definition of U-type follows also from [U, end of §6], by taking minimal polynomials in one direction and a nearest root in the other.

**Recovering K.** For transcendental v one has $`K\subset\mathbb Q(v[i])`$ eventually. Otherwise along a subsequence some fixed nonidentity embedding $`\sigma`$ of K extends, for each i, to an automorphism of $`\overline{\mathbb Q}`$ fixing $`v[i]`$. With f the monic minimal equation over $`K(T)`$, the resultant in Z of

```math
f(T,Z),\qquad f^\sigma(T',Z)
```

is a nonzero rational function in the independent variables $`T,T'`$. Indeed every monic absolute factor over $`\overline{\mathbb Q}(T)`$ uses T, since a constant algebraic root would force v algebraic by irreducibility. These factors remain irreducible over a purely transcendental extension, and the two one-variable rational function fields over $`\overline{\mathbb Q}`$ intersect only in constants. But the resultant would vanish at $`(\alpha_i,\sigma(\alpha_i))`$. After clearing denominators the leading coefficient in the second variable tends to a nonzero value by transcendence of $`\alpha`$, and the second argument escapes to infinity. This is impossible.

Thus $`L(\mathbf v[i])=M(\mathbf v[i])`$ eventually, and (9) gives the desired divisibility and finiteness. Taking a primitive element of $`M(\alpha,\mathbf v)/M(\alpha)`$ and specializing gives the upper bound of part 1. In particular

```math
\begin{array}{rcl}
 h_L\in\mathscr D_L(\mathbf v)&\Longleftrightarrow&
                      \mathbf v[i]\in M^b\text{ infinitely often},\\
 \mathscr D_L(\mathbf v)=\{h_L\}&\Longleftrightarrow&
                      \mathbf v[i]\in M^b\text{ eventually},
 \end{array}                                                        \tag{10}
```

where b is the vector length.

### 3. Ruling out two poles, even on a sparse subsequence

Take $`E=M(\alpha,\mathbf v)`$ with $`h_L\in\mathscr D_L(\mathbf v)`$. Call the indices on the first line of (10) at which all entries specialize into M good. The algebraic constants of E are exactly M: for any such constant write it as a rational expression in the generators and specialize at large good indices. Since the constant specializes to itself it lies in M.

Use the smooth projective model C of this one-variable field over M, geometrically integral since M is relatively algebraically closed and perfect. The nonconstant function $`\alpha`$ gives a finite map to the projective line. Its inverse image of the affine line is the affine curve with coordinate ring the integral closure of $`M[\alpha]`$ in E. These are the usual normalization facts for curves: one may construct C by normalizing the two affine charts of the projective line in E and gluing. Its deleted geometric points are precisely the poles of $`\alpha`$.

Fix a finite generating set for the affine ring over $`M[\alpha]`$. At every sufficiently late good index these generators specialize into M and give a point on the affine curve, by specialization of their expressions and the finitely many defining relations. The points are distinct since the $`\alpha_i`$ are. Moreover these are S-integral points for fixed finite S: use the monic equations of the generators over $`M[\alpha]`$ and the fixed denominator of the $`\alpha_i`$. Thus **Siegel's theorem** gives genus zero and at most two deleted geometric points; see [Alvanos, Bilu and Poulakis, §1, Theorem 1.1](https://arxiv.org/pdf/0907.2097). There is an M-point, so C is the projective line over M (e.g. [Stacks, Proposition 53.10.4](https://stacks.math.columbia.edu/tag/0C6U)).

Suppose there are two deleted points. Take a finite extension $`M'/M`$ over which both are defined. On $`C_{M'}`$ take a degree-one coordinate z with zero and pole at these two points. Both z and its inverse lie in the affine ring after extending constants. Therefore at all sufficiently late good i the numbers $`z[i]\in M'`$ are units outside a fixed finite set of places. They have height at most $`X_i^C`$. Write

```math
z[i]=\zeta_i\prod_{\ell=1}^a e_\ell^{b_{i\ell}},
                       \qquad |b_{i\ell}|\ll\log X_i ,            \tag{11}
```

with fixed nonzero algebraic numbers $`e_\ell`$, roots of unity $`\zeta_i`$ from a finite set and integer exponents. To see the quantitative assertion, at the finite places there are only fixed possible supports, with valuations $`O(\log X_i)`$ by the height bound. Use a fixed basis for the subgroup of valuation vectors of such units and lift its basis to generators. The remaining ordinary unit has logarithmic height $`O(\log X_i)`$, and Dirichlet's unit theorem gives the bound for its exponents by the lattice of logarithms. Zero or redundant factors can be omitted.

Now $`z[i-1]`$ need **not** belong to $`M'`$. But its absolute degree is bounded and its absolute logarithmic height is $`O(\log X_{i-1})`$. Both values tend to the same nonzero z, and the two are unequal since $`\alpha`$ is rational in z over $`M'`$ and specializes to distinct values. Hence

```math
0<|\log(z[i]/z[i-1])|\ll e^{-L_{i-1}}                         \tag{12}
```

for the logarithm near one. On the other hand the linear form in (12) consists of (11) in logarithms, a multiple of $`\log(-1)`$ of size $`O(\log X_i)`$ in the integer coefficient to adjust branches, and one moving logarithm with coefficient of absolute value one. The root of unity may be absorbed in the latter by using $`z[i-1]/\zeta_i`$. All individual determinations may be principal before adjusting the sum. The moving argument cannot be 1 for large i since z is transcendental.

Use **Matveev's bound with scaled coefficients**, as stated in [Ziegler, Lemma 2, p. 9](https://link.springer.com/content/pdf/10.1007/s40590-022-00450-7.pdf#page=9). For a nonzero linear form in n logarithms, bounded field degree D and bounded n, use

```math
A_j\ge\max(1,D h_{\rm abs}(a_j),|\log a_j|),\qquad
 B=\max(1,\max_j|b_j|A_j/A_n)
```

with $`h_{\rm abs}`$ the absolute logarithmic Weil height, $`a_j`$ the arguments and $`b_j`$ the integer coefficients. The logarithm of the modulus is at least
$`-C_{D,n}A_1\cdots A_n\log(eB)`$. The degrees here are bounded since all but the one moving argument are in a fixed field. Put that argument **last**, with $`A_n=C\log X_{i-1}`$; the other A's are constant. We get

```math
\log|\log(z[i]/z[i-1])|
     \ge -C'\log X_{i-1}
               \log\left(2+\frac{\log X_i}{\log X_{i-1}}\right)
       =-o(\log X_i).                                                \tag{13}
```

This contradicts (12). Replacing B by the maximum unscaled exponent would not suffice for all gaps in (2).

The sole pole is therefore rational over M. Choose the coordinate w on C sending it to infinity. Then $`\alpha=B(w)`$ is a polynomial, proving (3).

### 4. One field and its degree

By (10), membership of an element of F in $`\mathcal P_L`$ is exactly eventual specialization into M. This holds also for algebraic constants. Compatibility with any finite number of field operations proves that it is a field. In particular it contains $`M(\alpha)`$.

For any finitely generated subextension $`E/M(\alpha)`$ inside this field, part 2 applies to a generating vector with $`\alpha`$ included. Write $`E=M(w)`$ as there, $`d=\deg B=[E:M(\alpha)]`$, with $`w_i=w[i]\in M`$ for all late i. The polynomial equation $`B(w_i)=\alpha_i`$ gives a **fixed denominator** for all these $`w_i`$: divide by the leading coefficient, and for a common multiple of the denominators of the resulting monic coefficients, that multiple times each root is integral. Also for each embedding $`\tau`$ of M one has

```math
|\tau w_i|\ll \max(1,|\tau\alpha_i|)^{1/d}
```

by the leading term of the fixed polynomial. The regular branch chosen at $`\alpha`$ satisfies $`|w_{i+1}-w_i|\ll e^{-L_i}`$. Taking the M-norm of this nonzero difference gives

```math
1\ll e^{-L_i}(X_i X_{i+1})^{[M:K]/d}.               \tag{14}
```

Hence $`d\le[M:K]\Lambda`$. Choose a subextension of maximal finite degree. Adjoining any further element of $`\mathcal P_L`$ could not increase this degree, so the subextension is the whole field. This proves (4).

For instance, if $`K=\mathbb Q(\sqrt2)`$, $`\alpha_i=m_i-\sqrt2\,x_i`$ with $`m_i,x_i`$ integers, $`x_i`$ increasing and unbounded, $`L_i=\omega x_i+O(\log x_i)`$, and $`\log x_{i+1}=(\omega+o(1))x_i`$, then the entire field of pure type two in F, with K included, is $`K(\alpha)`$. Indeed $`X_i\asymp x_i`$ and the log-ratio version of (2) applies.

### 5. Arithmetic realization

We give two details of the construction before the recursion.

**Congruence tests.** Fix an integral primitive element $`\gamma`$ for K, so $`\mathbb Q(\gamma)=K`$. Write $`W=\sum_{j=0}^{h-1}U_j\gamma^j`$ with independent parameters $`U_j`$. For any monic irreducible polynomial $`f(W,Z)`$ over $`K(W)`$ depending on W, form

```math
\prod_{\sigma:K\hookrightarrow\overline{\mathbb Q}}
              f^\sigma\left(\sum_{j=0}^{h-1} U_j(\sigma\gamma)^j,Z\right).
                                                                         \tag{15}
```

It is irreducible over $`\mathbb Q(\mathbf U)`$: extension from the single linear form to all parameters is purely transcendental over K, and the linear forms for any two embeddings are independent by their first two entries. The argument for the resultant in §2 gives coprimality of the conjugates. Any rational monic factor containing a root of the identity factor must contain that entire factor by irreducibility over $`K(\mathbf U)`$, hence all conjugates. This is [U, Lemma 4] with extra free coordinates.

Enumerate all these tests f. By [U, Lemma 3] on (15), one can require the same full specialized degree over the rationals by prescribing $`\mathbf U`$ modulo a positive integer, avoiding any previously used primes. Include all denominator exclusions (using norms) and combine successive tests by the Chinese remainder theorem. For each i retain an initial segment of at most i tests with combined modulus $`M_i\le e^i`$, of length tending to infinity; the empty list is allowed. The same list works for every label.

**Small intervals.** For large Y, a residue class in $`\mathbb Z[\gamma]`$ modulo $`M_i\mathbb Z[\gamma]`$, and a bounded real target c, we can find w in this class such that

```math
|w-c|\ll M_i/Y,\qquad
                |\sigma w|\asymp M_i Y^{1/(h-1)}\quad(\sigma\ne{\rm id}).
                                                                         \tag{16}
```

Indeed the lattice of logarithms of units of K contains a vector at bounded distance from the vector with entries $`-\log Y`$ in the distinguished place and $`(\log Y)/(h-1)`$ elsewhere, with complex coordinates counted twice. This is Dirichlet's unit theorem (see e.g. [MIT 18.785, Lecture 14](https://math.mit.edu/classes/18.785/2015fa/LectureNotes14.pdf)). Let u be the corresponding unit. Choose fixed $`D\ge1`$ with $`D\mathcal O_K\subset\mathbb Z[\gamma]`$. Inside the prescribed class take a coset of
$`M_i D u\mathcal O_K`$, which as a lattice has a basis obtained from a fixed integral basis by this multiplication. In the distinguished and remaining embeddings a fundamental box therefore has widths $`O(M_i/Y)`$ and $`O(M_i Y^{1/(h-1)})`$, respectively, with the former width in the chosen embedding only. Approximate the target c in the chosen place and targets of modulus a sufficiently large constant times $`M_i Y^{1/(h-1)}`$ in every other place by rounding in this basis, respecting conjugacy. This gives both bounds.

**Recursion.** Work in a small closed real interval sufficiently far to the right that every $`B_j`$ has a simple positive increasing inverse branch there. Begin with a large $`Y`$ in (16) and apply $`B_{j(1)}`$ to the result, targeting the inverse at an interior point. This gives $`\alpha_1`$ in the interval with $`X_1`$ arbitrarily large. Having chosen $`\alpha_i`$, take $`j=j(i+1)`$, $`d_j=\deg B_j`$, and set

```math
\log Y=(\lambda_j/d_j)\omega X_i+X_i^{2/3}.
```

Target in (16) the inverse under $`B_j`$ of $`\alpha_i+e^{-\omega X_i}`$, using the modulus for step $`i+1`$. Denote the resulting number by $`b_{i+1}`$, and put $`\alpha_{i+1}=B_j(b_{i+1})`$. These are integral and

```math
\begin{split}
 \alpha_{i+1}-\alpha_i&=e^{-\omega X_i}+O(M_{i+1}/Y),\\
 \log X_{i+1}&=d_j\log Y+O(i+1).
 \end{split}                                                        \tag{17}
```

The constants are uniform by finiteness. Taking $`X_1`$ large, the second line ensures growth faster than squaring, so the first error is $`o(e^{-\omega X_i})`$, uniformly small relative to its main term from the start. All points stay in the interval and the successive positive increments sum to a finite limit difference. The first omitted increment gives (5), and all other embeddings escape by (16).

### 6. Reading all degrees at once

Fix one j and restrict to its visits. The number $`b_i`$ of (16) then equals $`w_j[i]`$ for late i, by the simple positive branch. For a vector v as in Theorem 1 and a primitive element $`\delta`$ for L over the rationals, take

```math
z=c_0\delta+\sum_\ell c_\ell v_\ell
```

with rational coefficients so that z is transcendental and generates $`M(w_j,\mathbf v)`$ over $`K(w_j)`$. Such choices exclude only a finite union of proper rational subspaces: separate the embeddings of the finite extension, and avoid the subspace of combinations that are algebraic numbers. Write f for the monic minimal equation of z over $`K(w_j)`$, using $`w_j`$ as the variable W. This equation depends on W. At all sufficiently late visits of label j the corresponding test (15) was imposed, so

```math
[\mathbb Q(z[i]):\mathbb Q]=h\deg_Z f
                           =h[M(w_j,\mathbf v):K(w_j)] .
```

We have $`\mathbb Q(z[i])\subset L(\mathbf v[i])`$ by the linear combination. Conversely the left field already contains $`K(z[i])`$, since the latter has absolute degree at most $`h\deg_Z f`$; as $`w_j[i]\in K`$, the rational expressions for the generators then give $`\delta,\mathbf v[i]\in\mathbb Q(z[i])`$. Dividing by $`[L:\mathbb Q]`$ proves the stated relative degree on all late visits of this label, since $`w_j`$ is transcendental. This proves (6) by (9). The intersection assertion follows as well, since the only algebraic numbers in $`M(w_j)`$ belong to M. No choices in the recursion depended on L or v.

There is a useful specialization. For $`B_j(T)=T^{d_j}`$, set $`g=\gcd_j d_j`$. We have

```math
\mathcal P_L=M(\alpha^{1/g}),\qquad
   \mathscr D_L(\alpha^{1/r})=
                  \{h_L\, r/\gcd(r,d_j):1\le j\le t\}
                             \quad(r\ge1),                          \tag{18}
```

using positive roots. Indeed with $`N=\operatorname{lcm}(r,d_1,\ldots,d_t)`$ and $`T=\alpha^{1/N}`$, the subfields $`M(T^a)`$ for $`a\mid N`$ have bases over $`M(T^N)`$ consisting of powers $`T^i`$ with $`0\le i<N,\ a\mid i`$. Their intersections follow by taking common basis elements, and composita follow by Bézout.

For $`d_1=2,d_2=3`$ the two positive radicals $`\sqrt\alpha,\sqrt[3]\alpha`$ have respective degree sets $`\{h,2h\}`$, $`\{h,3h\}`$ over the rationals. The sum has set $`\{2h,3h\}`$, since either radical together with the sum gives both. Thus minimum type h alone does not even give closure under addition in this one-variable algebraic closure. The pure field here is $`K(\alpha)`$.

Finally, part 2 of Theorem 1 is a necessary geometric test, not a sufficient one: with the single polynomial $`B_1(T)=T`$, the square-root map on a positive input gives one pole for the original variable, but the value has only degree $`2h`$ over the rationals in (1). $`\square`$
