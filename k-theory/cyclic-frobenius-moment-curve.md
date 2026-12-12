# Cyclic Frobenius and the trigonometric moment curve

> **中文导读。** 在特征 $p$ 下，长度 $p$ 的混合循环词先求和，再把每个词重复 $m=p^{r-1}$ 次。若两个字母各自幂零，最少要保留几次字母之差，才看得见这个和？下文给出第二层及更高层在最低可能次数 $m$ 上的精确门槛；第一层则给出不必使用循环同调的几何证明。关键是把等距点放到三角矩曲线上，用包含原点的单形构造循环迹。结论在非交换循环词空间中成立；并没有把高层的迹变成有限平坦推前。本文为研究稿，未经同行评议。

## 1. The symbol and its order

Let $p$ be an odd prime, $k$ a field of characteristic $p$, $m=p^{r-1}$, $r\ge1$, and $L=pm$. Use the algebra

```math
A_h=k\langle a,v\rangle/(a^h,(a+v)^h),\qquad h\ge2 .
```

We use its vector space of cyclic words, the quotient by the **linear span** of commutators. Filter it by the images of powers of the ideal $(v)$. A class is visible through order $b$ if it is nonzero after killing the image of $(v)^{b+1}$.

Let $Z_m$ be the sum of the classes of $w^m$, for one representative $w$ of each rotation orbit of mixed words of length $p$ in $a,v$. These classes have length $L$. Equivalently, $Z_m$ is the cyclic Frobenius iterate of $Z_1$: modulo commutators the $p$-power is additive, by grouping mixed products into cyclic orbits, and it kills commutators by additivity and rotation of $(xy)^p$. The subscript refers to the repetition count, not the layer number.

**Theorem A.** For $r\ge2$, $Z_m$ is visible through order $m$ if and only if

```math
h\ge \left\lceil{2pm\over m+1}\right\rceil
                  =\begin{cases}2p-1&r=2,\\ 2p&r>2.\end{cases} \tag{1}
```

No smaller order can see it, for any h.

Here is a broader statement that also explains the first layer.

**Theorem B.** Define $b_0=2\lfloor(L-1)/h\rfloor+1$.

* The class $Z_m$ is invisible through every order $b<b_0$.
* For each odd $1\le s<p$ satisfying $ms\ge b_0$, it is visible through order $ms$.

In particular, at $m=1$, $3\le h<p$, this gives the exact order $2\lfloor p/h\rfloor+1$, as in [*Square-root thickness*, Theorem B](square-root-thickness-for-one-finite-flat-transfer.md), by a different proof. For higher layers the two bounds need not coincide away from (1). We make no assertion that all intermediate orders are settled. Nor does visibility here by itself yield a matrix over a commutative ring: in the passage of [*Square-root thickness*, §5](square-root-thickness-for-one-finite-flat-transfer.md) the falling factorial used to label a cycle is not invertible at length $p$.

## 2. A coefficient at a long period

Set $U=a+Tv$ with a central indeterminate T. In the cyclic word space,

```math
Z_m=\sum_{j=1}^{p-1}\frac1j [T^{mj-1}]\,[vU^{L-1}]. \tag{2}
```

Indeed, a word containing $mj$ marked letters $v$ and having minimal period $d$ contributes $d j/p$ rotations with a marked initial letter. The period divides $L$ and is greater than one. Thus only period $p$ survives, and each such orbit contributes $j$ times before division. This argument uses the free algebra and then passes to the quotient.

Subtracting from $U^h$ its linear interpolation at zero and one shows that $U^h\in(v)^2[T]$, since both endpoint values are zero and the terms of degrees zero and one in T disappear on subtraction. Hence $vU^{L-1}\in(v)^{b_0}[T]$, proving the first part of Theorem B. For odd $b$ one has

```math
b\ge b_0\quad\Longleftrightarrow\quad
                               (b+1)h\ge 2L . \tag{3}
```

Since $Z_m$ is visibly in the image of $(v)^m$, Theorem A follows from Theorem B with $s=1$, once its second part is proved.

## 3. An enclosing-simplex cocycle

Fix an odd $s<p$ with $b=ms\ge b_0$. The case $b=1$ would require $h\ge L=p$. It can be handled directly: in cyclic degree p with at most one v the only nontrivial relation from the endpoints when $h=p$ is $p[va^{p-1}]=0$, already true. Assume henceforth $b=2t+1\ge3$.

Take $L$ sites, cyclically numbered $0,\ldots,L-1$. Place site i at the real point

```math
P_i=\big(\cos(2\pi ji/L),\sin(2\pi ji/L)\big)_{1\le j\le t}
                 \ \in\ \mathbf R^{2t}.
```

Every b sites are affinely independent: a nonzero affine equation gives a trigonometric polynomial of degree at most t, hence at most $2t$ zeros on a period. Furthermore **zero lies in no affine hyperplane through $2t$ sites**. Indeed, writing $\xi=\exp(2\pi\mathrm i/L)$ and multiplying a trigonometric equation by $z^t$, the polynomial through these sites is proportional to $\prod_{i\in I}(z-\xi^i)$, for $|I|=2t$. Its middle coefficient is nonzero: modulo $1-\xi$ it is

```math
(-1)^t {ms-1\choose (ms-1)/2}\not\equiv0\pmod p .
```

Here the residue field is $\mathbf F_p$ since the cyclotomic polynomial takes the value p at 1. To check the binomial, use $(1+X)^{ms-1}=(1+X^m)^{s-1}(1+X)^{m-1}$ modulo p; the two required coefficients are $\binom{s-1}{(s-1)/2}$ and $(-1)^{(m-1)/2}$. A hyperplane through zero would have vanishing middle coefficient.

For every b-subset I put $u_I=1$ if its simplex contains zero and $u_I=0$ otherwise. Let $E=k^L$ with basis $e_i$, write $e_I$ for the exterior product in increasing order, $u=\sum_I u_I e_I$, $\sigma=\sum_i e_i$, and R for cyclic shift by one site. Then

```math
Ru=u,\qquad \sigma\wedge u=0 . \tag{4}
```

The shift acts with positive signs in odd exterior degree, and rotates the point set by linear rotations. For the second assertion, every increasing b-tuple has the same orientation: move its angles continuously in the ordered simplex of distinct angles, using affine independence. Given $b+1$ sites, their convex representations of zero, if any, form a closed interval on an affine line in barycentric coordinates. Any endpoint omits exactly one site by general position; a representation omitting just one site extends in one direction because the unique affine dependency has no zero coefficient. The two omitted sites have opposite signs in that dependency. Those signs alternate, by the equal orientations of increasing b-tuples and the cofactor formula. Thus the alternating sum of the enclosing tests is zero, which proves (4) already over the integers.

**The gap bound.** If $u_I=1$, then the largest cyclic spacing of consecutive members of I is at most $L/(t+1)$. Otherwise center an empty arc at angle zero, with half-length $\alpha>\pi/(t+1)$. Use the polynomial

```math
(\cos\theta-\cos\alpha)
        \left|\sum_{j=1}^t \sin(j\pi/(t+1))\,e^{\mathrm i j\theta}\right|^2 .
```

It has degree at most t, is nonpositive at the selected sites, and has positive circle average. Indeed the ratio of the cosine-weighted to unweighted average of the squared modulus is $\cos(\pi/(t+1))$, by the sine addition identity with both endpoints zero. But the circle average of **every** trigonometric polynomial of degree at most t equals its weighted average on I for the barycentric weights of zero. This is a contradiction. In view of (3), all these spacings are at most h.

## 4. Descending the cocycle to a cyclic trace

For a Boolean string $X=(X_i)_{i\in\mathbf Z/L}$ put $Y_i=X_i-X_{i+1}$. Define

```math
{\cal B}(w)(X)=\sum_{|I|=b} w_I\prod_{i\in I}Y_i,
                      \qquad w\in\bigwedge^b E .
```

This is a Boolean function represented by a multilinear polynomial of degree at most b, using $X_i^2=X_i$.

We have ${\cal B}(\sigma\wedge z)=0$ for every $z\in\bigwedge^{b-1}E$. It suffices to take $z=e_J$. If any $Y_j=0$ for $j\in J$, all terms vanish. Otherwise $X_j+X_{j+1}=1$ for those j. In the gaps between the selected edges, the alternating sums of the unselected $Y_i$'s telescope, with the sign changing at each selected edge. The result is the alternating sum of $X_j+X_{j+1}$ over the even number $|J|$ of selected edges, hence zero. By (4), $u=\sigma\wedge z$ for some z (extend $\sigma$ to a basis), so ${\cal B}(u)=0$.

On each rotation orbit of b-subsets solve

```math
(R-1)w=u . \tag{5}
```

Every orbit size is a positive power of p greater than one, since $0<b<L$. The entry of u is constant on each orbit, so successive subtraction solves (5) in k. Set w zero on orbits where u is zero. In particular $w_{RI}=w_I-u_I$ and $R^p w=w$.

Consequently $g={\cal B}(w)$ is rotation invariant, and vanishes whenever h consecutive letters of X coincide: these letters yield $h-1$ consecutive zero differences, and an enclosing set meeting none would have a spacing at least h. That is impossible, because $L/(t+1)<h$: equality would give $t+1\mid L$, whereas $t+1>1$ and $p\nmid t+1$ (at $m=1$ use $s<p$).

Define a linear functional in degree L by evaluating a word in $a,a+v$ at its string of zeros and ones, using g as its value. It kills both power relations and commutators by the preceding paragraph. Its value on a word in $a,v$ with v at S is the coefficient of $X_S=\prod_{i\in S}X_i$ in the multilinear representative of g: substituting $v=(a+v)-a$ takes precisely this finite difference. In particular the functional kills $(v)^{b+1}$.

## 5. Periodic strings and the value of the trace

It remains to evaluate this functional on $Z_m$. First restrict g to p-periodic strings, writing $X_i=x_{i\bmod p}$. In the formula for ${\cal B}(w)$, an orbit of subsets under $R^p$ contributes zero unless fixed: the products coincide, $R^pw=w$, and each nontrivial orbit has size divisible by p. Fixed subsets are full preimages of s-subsets J of the p sites. Write $\tilde J$ for such a preimage. Since $Y_i^m=Y_i$ on Boolean strings,

```math
g_{\rm per}(x)=\sum_{|J|=s} w_{\tilde J}
                        \prod_{j\in J}(x_j-x_{j+1}). \tag{6}
```

The coefficient of $x_A$ in its multilinear representative is the value on the m-fold repetition of the length-p word having v at A: expand the multilinear representative of g before restriction. Again the nonfixed subsets cancel under $R^p$, now by rotation invariance of g. Thus the desired value is the sum of these coefficients, one per mixed orbit.

Moreover $u_{\tilde J}$ is exactly the enclosing test on the p-site moment curve with frequencies $1,\ldots,(s-1)/2$. Indeed average barycentric weights over shifts by p. Only frequencies divisible by m survive; after dividing by m these are precisely the stated frequencies. Conversely any weights on J satisfying the shorter list can be lifted equally along the fibres. This argument is over the reals. At $s=1$ the test is identically one. In that case (6) and (5) give the desired coefficient $w_{\widetilde{\{0\}}}-w_{\widetilde{\{p-1\}}}=-1$.

For $s=2d+1\ge3$, use the following calculation on a p-cycle. Let $\partial_0$ denote the finite difference in $x_0$ (value at one minus value at zero), and let $E_T$ mean averaging each other Boolean variable independently with weights $1-T,T$; this is just polynomial evaluation of the multilinear representative. Then the required sum over mixed orbits is

```math
\int_0^1 E_T(\partial_0 g_{\rm per})\,dT . \tag{7}
```

Indeed a monomial orbit with j marks contributes $jT^{j-1}$ times its common coefficient, and the degree of (6) is at most $s<p$. Integration uses only invertible integers.

For an s-set J of edges on a p-cycle, decompose it into runs of consecutive edges. The average of the product of the differences on a run of length $2a$ equals $(-1)^a[T(1-T)]^a$; for length $2a-1$ it is zero. This follows by considering the two alternating assignments of its vertices. Different runs have disjoint vertex sets. Thus only J with exactly one odd run contribute to (7), and only when vertex zero lies in that run. If its length is $2a-1$ and vertex zero is in position j from its start, $0\le j<2a$, the differentiated average of the full product is

```math
(-1)^{d+j}[T(1-T)]^d .
```

Indeed the odd run has exactly a vertices of each type before the differentiation, which removes one factor of each type from its weight in the difference of the two conditional averages.

Choose a representative with the odd run starting at zero. The contributing rotations are $R^{-j}J$; by (5) the corresponding weights are $w_{\tilde J}+j u_{\tilde J}$. The constant term in j cancels, and the alternating sum of j is $-a$. It follows that (7) equals

```math
(-1)^{d+1}\frac{(d!)^2}{(2d+1)!}
                          \sum_{[J]} a(J)\,u_{\tilde J}, \tag{8}
```

where the sum is over s-subset orbits with exactly one odd run and $a(J)$ is half its number of vertices on that run. The integral is the elementary beta integral reduced modulo p, with denominator prime to p.

**The last sum is one, as an integer.** Take the convex hull of the p sites in real dimension $2d$. The origin is interior since the equal weights are positive and the sites affinely span. All sites are vertices, by the first harmonic. Every facet has exactly $2d$ vertices, and these are precisely the sets that can be paired into d pairs of cyclically consecutive sites. Indeed a trigonometric equation through $2d$ sites has simple roots there and alternates sign between consecutive zeros. It supports the hull exactly when the unused sites are all on one side, equivalently when alternate gaps between roots contain no unused site.

Fix a distinguished site i. The ray from it through zero exits the polytope in the relative interior of a unique facet not containing i: otherwise zero is in the affine span of at most $2d$ sites, excluded in §3. Hence exactly one enclosing simplex consists of i and a facet not containing i. Conversely, each enclosing simplex of this form is counted in this way. For a given J this means deleting i from J leaves runs of even sizes. This happens precisely for a unique odd run, with i at one of the $a(J)$ alternating sites on it. We have counted p pairs $(i,J)$. The rotation action on them is free and the rotation action on the proper nonempty sets J is also free. Division by p in the integer count proves the assertion.

Thus (8) is nonzero. This finishes Theorem B and hence Theorem A.
