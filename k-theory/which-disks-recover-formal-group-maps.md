# Which disks recover formal group maps? A digit test for prime-field automorphisms

> **导读**　用长一点的盘，并不总能让更多结论成立。只看盘上的点群与可逆换元，如果在某个长度恢复了全部形式群同态，在下一个长度反而可能混进不来自形式群的映射。本文精确分类哪些长度没有这样的额外映射。
>
> 判据只需从左到右读盘的顶次数的 $p$ 进位。以 $p=5$ 为例，区间 $5^r\le N<5^{r+1}$ 内恰有 $10+6(r-1)$ 个顶次数满足普遍完全忠实性（$r\ge2$）。失败的原因除了每层开头的特殊区间，全部已经出现在一维加法群上。本文是未经同行评议的研究稿。

## 1. Statement

Let $p\ge5$ be prime and $k=\mathbf F_p$. Put $I=Tk[T]/T^{N+1}$, $\Gamma_N=\operatorname{Aut}_k(k[T]/T^{N+1})$ for $N\ge1$. The disk has length $N+1$, not $N$. For finite-dimensional smooth commutative formal Lie groups over $k$, consider evaluation

```math
 \operatorname{Hom}(\operatorname{bud}_N G,\operatorname{bud}_N G')
   \longrightarrow \operatorname{Hom}_{\Gamma_N}\big(G[I],G'[I]\big).
 \tag{1}
```

Buds and their maps are taken through **total degree** $N$. The right side consists of additive maps commuting with all invertible substitutions. No filtration is part of the data.

Call $N$ **good** if (1) is bijective for every source and target. Also consider the **restricted** version, in which the operator $H$ induced by Cartier $F$ on the source tangent space has no eigenvalue 2. Our convention is $V\gamma(T)=\gamma(T^p)$ on typical curves.

**Digit test.** Write $p^r\le N<p^{r+1}$ and read the base-$p$ expansion starting with its most significant digit. The following are necessary and sufficient.

1. If $r\ge2$, require
```math
 \begin{array}{ll}
 N\ge p^r+3p^{r-2}&\text{in the unrestricted case},\\
 N\ge p^r+2p^{r-2}+\lfloor p^{r-2}/p\rfloor
                              &\text{in the restricted case}.
 \end{array}
 \tag{2}
```
2. At each nonempty prefix, including the full number, use its residue modulo $p-1$:
   * Residue 0 forces all remaining digits to be 0.
   * For prefixes of at least three digits, residues 1 and 2 are forbidden. Residue 3 forbids the **next** digit 0, if there is a next digit.
   * At two digits only, residues 1 and 2 are allowed just for the numbers $p,p+1$, respectively. Residue 3 forbids the next digit 0 except at the number $p+2$.

There are no other tests. In particular all one-digit numbers are good.

**Counting.** In each version the good numbers have density zero. For $p=5$, the respective counts in $[5^r,5^{r+1})$ for $r\ge2$ are

```math
                     10+6(r-1),\qquad 10+7(r-1).
```

For $p\ge7$, each count on $[p^r,p^{r+1})$ is asymptotic to a positive constant times $\lambda_p^r$, where

```math
                    \lambda_p+\lambda_p^{-1}=p-3,\qquad\lambda_p>1 .
```

We use [*Sharp disk lengths for every Frobenius layer using only automorphisms*](all-frobenius-layers-from-prime-field-automorphisms.md), denoted by [A], for the cutoffs (2), and [*Sharp buds*, §2](sharp-buds-for-supersingular-abelian-varieties.md), denoted by [B], for the conventions on typical curves. In particular buds have exactly the same Hom sets throughout $[p^r,p^{r+1})$, by restriction, and an equivariant map preserves the order filtration by [A, §2]. Thus (2) suffices for recovery **after passage to the quotient at the cutoff**. We ask for more: that the entire map on the given disk come from a bud. The difference already occurs at $p=5$: 28 is good but 29 is not.

## 2. The detection degrees

Use the notation $[m]_p=p^{v_p(m)}$ for $m>0$. An **index** will mean a positive integer $n$ congruent to 1 modulo $p-1$ but not a power of $p$. Define

```math
 a=[n]_p,\quad b=[n-a]_p,\quad D=n+a+b,\quad L=n+(p-1)a.
```

Thus $a,b$ are the smallest two powers appearing when $n$ is written as a sum of powers of $p$ according to its digits, including repetitions. Put

```math
 \boxed{\quad
 B(n)=
 \begin{cases}
 D+\lfloor a/p\rfloor & b\le pa,\\
 D+b/p & b>pa .
 \end{cases}\quad}
 \tag{3}
```

We prove the following equivalent version of the theorem:

* In addition to (2), require $B(n)\le N$ for every index $n\le N$.
* Irrespective of (2), the inequalities $B(n)\le N$ alone are necessary and sufficient for (1) on the pair $\widehat{\mathbf G}_a,\widehat{\mathbf G}_a$. In fact the dimension of its cokernel over $k$ is the number of violated inequalities.

The distinction $b>pa$ in (3) is important: a higher monomial can cancel the first failed test and a second monomial can cancel the error from the first correction.

We give an elementary elimination over the prime field. For any $w=c+dT+\cdots\in k[[T]]$ set

```math
 \begin{split}
  P_n(w)&=T^n\big(1+(1+Tw)^n-(2+Tw)^n\big),\\
  h(X,Y)&=(X^p+Y^p-(X+Y)^p)/p,\\
  Q_n(w)&=T^{L}\big(h(1,1+Tw)-h(1,1)\big)^a .
 \end{split}
 \tag{4}
```

Here $h$ is formed over the integers before reducing. Only $P_n$ is needed for additive groups; $Q_n$ will account for the first carry of a general source. A leading degree refers to functions of $w$, not just to polynomials in an indeterminate. In particular the first coefficient, a function of $c,d$, is required to be nonzero at some choice in $k$.

The leading term of $P_n$ is $q_n c^2 T^D$, where, writing $t=n/a$ and $m=(n-a)/b$,

```math
             q_n=\begin{cases}
                 \binom{t}{2}/2 & a=b,\\
                 m/2 & a<b.
                 \end{cases}
 \tag{5}
```

Both coefficients are nonzero. Indeed the coefficient of $(Tw)^l$ in the parentheses is $\binom nl(1-2^{n-l})$ for $l>0$. A singleton power of $p$ gives zero and the smallest contributing $l$ is $a+b$. At that exponent $1-2^{n-l}=1/2$. Similarly a sum of three digit powers gives $3/4$ in place of $1/2$.

**Elimination lemma.** There are triangular linear combinations $\widetilde P_n$ of $P_n$ and terms of strictly larger index, with nonzero diagonal, whose leading degrees are the pairwise distinct $B(n)$.

First suppose $b\le pa$. If $a=1$ take $\widetilde P_n=P_n$. Otherwise put $e=a/p$. The index $n'=D-2e$ is larger, with its lowest two powers both $e$, and $n'/e\equiv-2\bmod p$. Take

```math
               \widetilde P_n=P_n-\frac{q_n}{3/2}P_{n'} .
 \tag{6}
```

The $T^D$ terms cancel. The first series has only degrees divisible by $a$. In the second the coefficient at $D+e$ is $3(cd-c^3)$, with no intervening term, by the coefficients at $2e,3e$ in (4). This proves (3) in this case.

For $b>pa$ put $v=b/p$, $d_0=n-a+b=D-2a$. Thus $v>a$, and $d_0$ is divisible by $pv$. Use

```math
 n_1=d_0-v+a,\qquad n_2=d_0+v-a,\qquad
 \widetilde P_n=m^{-1}P_n+P_{n_1}-P_{n_2}.
 \tag{7}
```

These are strictly increasing indices following $n$; the lowest two powers are $a,v$ and $a,a$ respectively. The following computation gives all terms through $T^{D+v}$ after dividing (7) by $T^D$:

```math
 \tfrac12(w^b-w^v)w^a
       +\tfrac12 T^{v-a}(w^{2v}-w^{2a})
       +\tfrac34 T^v(w^{2v+a}+w^{3a}) .
 \tag{8}
```

Indeed the digit at $v$ in $n_1$ is $-1\bmod p$, while $n_2/a\equiv-1\bmod p$. In the first two series the digit at $a$ occurs just once; the next possible exponents after $a+v$ in the second are $2v,2v+a$. This accounts for all terms. The coefficient at $T^v$ in (8) is $3(c^3-cd)/2$ and the lower ones vanish. This proves the asserted order. Distinctness is verified below with the carry terms.

## 3. Extra columns for the first carry

For $b>a$ include $Q_n$ in the list of functions. We use the following modified columns:
```math
 \widetilde Q_n=
 \begin{cases}
 P_n+2m Q_n & b=pa,\\
 Q_n & b>pa,\ a=1,\\
 Q_n+P_{L+2a-2a/p}/6 & b>pa,\ a>1 .
 \end{cases}
 \tag{9}
```

Their leading degrees are respectively

```math
 J(n)=
 \begin{cases}
 L+3a & b=pa,\\
 L+2a+\lfloor a/p\rfloor & b>pa.
 \end{cases}
 \tag{10}
```

In fact $h(1,1+z)-h(1,1)=-z^2/4+z^3/4+O(z^4)$. When $b=pa$, $D=L+2a$, and the terms of $P_n/T^D$ through degree $a$ are just $mw^{a+b}/2$. Thus (9) has coefficient $m(c^3-cd)/2$ at $L+3a$ after cancellation. When $b>pa$ and $a>1$, the correction in (9) uses exactly the same pair of lowest digits as the correction in (6).

**There are no collisions** among all degrees in (3) and (10). Here is a decoding rule for a degree $z$.

* If $z\equiv3\bmod(p-1)$, it comes from $B$ with $b\le pa,\ a=1$ or $J$ with $b>pa,\ a=1$. Put $a=1$, $D'=z$.
* Otherwise $z\equiv4\bmod(p-1)$. Let $l=[z]_p$. If $z/l\equiv2\bmod p$, it comes from (7), with $a=l$ and $v=[z-2a]_p$ since $z-2a=d_0+v$. This recovers $n$. If $z/l\equiv3\bmod p$, it comes from the first line of (9), with $a=l$ and $L=z-3a$. This again recovers $n$.
* In the remaining case $z/l\equiv1\bmod p$, coming from (6) or the last line of (9), put $a=pl$, $D'=z-l$.

For either branch with $D'$ defined, if $D'/a\not\equiv2\bmod p$ it is the repeated-digit case $n=D'-2a$. Otherwise $n=D'-(p+1)a$. Recomputing $b$ distinguishes the ordinary and carry columns. These alternatives apply also when $p=5$.

In particular the $\widetilde P_n$ alone have distinct leading degrees, completing the proof of the elimination lemma.

## 4. The additive case, with defect multiplicities

On the additive group a map commuting with all substitutions is determined by its value $\delta(T)$ on $T$, since every element of $I$ is a difference of two parameters (series of order one). Here and below “all substitutions” in a condition on (1) means all **invertible** ones. Tame scalings force the exponents in $\delta$ to be congruent to 1 modulo $p-1$. The $p$-power monomials are exactly the basis of additive buds, by the base-$p$ digit expansion of the binomial theorem.

Test additivity at $T,(1+Tw)T$, whose sum is also a parameter. Modulo $T^{N+1}$ the corresponding linear combination of $P_n$ must vanish. In the triangular basis (6)–(7), all coefficients at $B(n)\le N$ therefore vanish. We can omit any monomial above the cutoff in making these changes of basis. This gives the upper bound on the defect.

For the reverse direction, replace every $P_i$ in $\widetilde P_n$ by $T^i$, obtaining a polynomial $\delta_n=\sum_i e_i T^i$. When $B(n)>N$ its rule on parameters is the restriction of the following linear map. For $s\in k$, $u\in I^2$ use
```math
  sT+u\longmapsto
    \sum_i e_i\left(sT^i+\sum_{p^j<i}
                \binom{i}{p^j}T^{i-p^j}u^{p^j}\right).
 \tag{11}
```

Indeed for $s\ne0$ the constant and singleton terms in $\delta_n(sT+u)$ give (11). In checking all remaining terms set $u=T^2w$. In (6), before degree $B(n)$ the only possible nonsingletons are the two-digit terms at $D$, and they cancel because $w^{p^j}\equiv c\bmod T^{p^j}$. In (7) before $D+v$ only the first two terms of (8) can occur; these vanish to the stated precision. In both computations all relevant exponents $l$ of $u$ are sums of **two** digit powers, so passing from the calculation with $P_i$ to the actual expansion simply replaces the common factor $1/2$ by $s^{-1}$. This proves the parameter rule at the required precision.

Since the parameter rule is substitution of $\delta_n$, (11) commutes with $\Gamma_N$ on parameters and hence everywhere by linearity. Its first term on $T$ has degree $n$. These maps are independent modulo buds by triangularity. This proves the exact dimension formula in §2.

## 5. Passing to arbitrary formal groups

Suppose (2) and every test in (3) hold. We recall why (2) is necessary in the first place. The two sharp examples in [A] have nonisomorphic order-$p^r$ buds but equivariantly isomorphic point groups through one less than the respective cutoff. The isomorphisms descend to all shorter disks. For $N\ge p^r$ such an isomorphism cannot come from a bud map, since it induces an isomorphism on tangent spaces and would have a formal inverse. No assumption on faithfulness for a larger disk is being used here.

For $r\ge2$, by [A] an intertwiner in (1) agrees at the appropriate cutoff with a unique bud map, which by [B] extends uniquely through $N$. Subtract that map. For $r=1$ do the same at $p$: the only possible exponents of weight one through order $p$ are 1 and $p$, and the only possible additivity obstruction is the degree-$p$ Witt carry, detected by a pair of constant slopes as in [A, §3]. For $r=0$ the same argument has just the linear term and no carry, proving the assertion outright.

We are left with a map $\phi$ whose image is in order $\ge m_0$, where $m_0$ is one more than the cutoff just used. Thus $pm_0>N$. In coordinates given by sums of typical curves of the target the image law is ordinary addition: all its carries have degree at least $pm_0$. Write $W$ for the target tangent space. For **every** source typical curve $\gamma$ put

```math
  \delta_\gamma(T)=\phi(\gamma(T))
       =\sum_{m_0\le n\le N} x_n(\gamma)T^n,\qquad
           x_n:\mathcal M/p\mathcal M\longrightarrow W ,
 \tag{12}
```

where $\mathcal M$ is the module of typical curves. The $x_n$ are linear by additivity and the exponent-$p$ target. Again all exponents have weight one under tame scalings; now they are all indices since there is no power of $p$ in range. On parameters $f$ the value is $\delta_\gamma(f)$.

We give the needed error estimate, keeping the relation between the coefficients on $\gamma$ and on $F\gamma$. In the Witt sum formula [B, (4)] write $S_j$ for the carries, of degree $p^j$, with $S_1=h$. For $u\in I^2$,
```math
 \phi(\gamma(u))=\delta_\gamma(T+u)-\delta_\gamma(T)
            +\sum_{j\ge1}\phi\big((F^j\gamma)(S_j(T,u))\big).
 \tag{13}
```
Every new argument has order at least $\operatorname{ord}(u)+p^j-1$, so iteration terminates. Now use parameters $f=T,\ g=(1+Tw)T$ and apply (13) to the terms on the right of
```math
 \delta_\gamma(f)+\delta_\gamma(g)-\delta_\gamma(f+g)
               =\sum_{j\ge1}\phi\big((F^j\gamma)(S_j(f,g))\big).
```

Subtract the identity for $w=0$. The result, as an identity of functions of $\gamma,w$, is
```math
    \sum_n x_n P_n-\sum_{b>a}(x_n F) Q_n+\sum_n R_n=0
                                 \pmod{T^{N+1}},
 \tag{14}
```
where order bounds on the remainders are
```math
 \begin{array}{ll}
  a=b: &\operatorname{ord} R_n\ge L,\\
  b>a: &\operatorname{ord} R_n\ge L+(p-1)a,\qquad
                  R_n=0\ \text{if }x_n F=0 .
 \end{array}
 \tag{15}
```
Also $R_n=0$ if $x_n=0$, in either case. Indeed the first possible term in $(T+u)^n-T^n$ is $(n/a)T^{n-a}u^a$. On the first carry, for $b>a$, the scalar $n/a$ equals 1 in $k$, giving exactly $Q_n$ after subtracting at $w=0$. All later binomial terms have exponents of $u$ at least $2a$. Any further iteration or higher initial carry has argument of order at least $1+2(p-1)$. Its coefficient involves $x_n F^i$ for some $i\ge1$. This proves (15) even if the source is not of finite height.

Rewrite the first two sums of (14) in the columns $\widetilde P_n,\widetilde Q_n$. First replace the $Q_n$ using (9); this keeps the same index for $b=pa$ and introduces only a higher index for $b>pa$. Then make the triangular replacements (6)–(7). We record explicitly why the remainders cannot disturb their first nonzero test:

* For $b>a$, the coefficient of $\widetilde Q_n$ is a nonzero scalar times $x_n F$. By (15) its remainder is strictly later than $J(n)$.
* For $a=b$, if $x_n\ne0$ some modified column with nonzero coefficient must contain $P_n$ in its expansion. Every such column has leading degree at most $D+a$: this includes its own, the corrections in (6) and (9), and the correction $n_2$ in (7), whose leading test is exactly $D+a$ in the notation for the corrected index. Since $L=D+(p-3)a>D+a$, its remainder is again strictly later.

It follows that if the smallest leading degree among modified columns with nonzero coefficient were at most $N$, its coefficient could not cancel in (14). This uses distinctness from §3 and the fact that the leading response, whether a multiple of $c^2$ or $c^3-cd$, is not the zero function. This argument is valid also for the vector space of coefficients in (12). Therefore every modified column with leading degree at most $N$ has zero coefficient.

All $\widetilde P_n$ have now disappeared by hypothesis. For $b>pa$, $J(n)<B(n)$, so those $\widetilde Q_n$ have disappeared too. The only possible survivors are the **unmodified combinations**
```math
             P_n+2mQ_n,\qquad b=pa,\qquad
                L+2a\le N<L+3a.
 \tag{16}
```
In particular for each such surviving index the raw $x_n F$ is nonzero. Their values of $L$ are distinct: if two had the same $L$, the larger $a$ would be at least $p$ times the smaller and the two intervals in (16) would not intersect.

Finally return to the identity **before** subtracting the constant slopes. Use $f=T,\ g=sT$ with $s\in k^\times\setminus\{-1\}$. The left side is zero by weight one. The lowest surviving $L$ gives on the right just
```math
                      (x_n F)\, h(1,s)^a T^L
```
at that degree, by (13). No other index contributes. Some such $s$ has $h(1,s)\ne0$: the nonzero polynomial $h(1,Y)$ has degree $p-1$ and vanishes also at $0,-1$. This excludes the last survivors. Hence (12) vanishes, and $\phi=0$ because parameter values generate as in [A, §2]. The uniqueness on the left of (1) follows from the same coordinate curves. This proves the characterization by (2)–(3).

## 6. Turning the inequalities into digits

For the inequalities $B(n)\le N$ **alone**, the following is an exact test. At a prefix $x=\lfloor N/p^i\rfloor>0$:
* If $x\equiv0\bmod(p-1)$, all $i$ remaining digits must vanish.
* Let $y$ be the largest integer $\le x$ congruent to 1 modulo $p-1$. If $y$ is not a power of $p$, require
```math
                   N\ge (y+2)p^i+\lfloor p^i/p\rfloor .
 \tag{17}
```
* For $r\ge2$ impose the **restricted** cutoff in (2), even when testing only the additive group.

For necessity of the first rule, if the suffix is nonzero, $i\ge1$ and $n=xp^i+1$ is an index with $a=1,\ b\ge p^i$. Hence $B(n)>N$. For (17) use $n=yp^i$ with $b\ge a\ge p^i$. The cutoff follows from $n=p^r-p^{r-1}+p^{r-2}$, whose detection degree is the restricted cutoff.

Conversely let $n\le N$ be an index. If $a=b$, look at the prefix obtained by dividing by $a$. The largest eligible $y$ is at least $n/a$; if it is greater, the gap of at least $p-1$ already suffices. Otherwise use (17). For $b>a$, put $d_0=n-a+b$ as before. We have
```math
         d_0-b<n<d_0,\qquad d_0<B(n)<d_0+b .
```
If $N<d_0$, the prefix obtained by dividing by $b$ is $d_0/b-1\equiv0\bmod(p-1)$ with nonzero suffix, impossible. If $d_0\le N<d_0+b$, the prefix is $d_0/b\equiv1\bmod(p-1)$, so (17) forces it to be a power of $p$. Thus $d_0=p^r$, with $b\le p^{r-1}$ and $a\le b/p$. In this case $B(n)$ is at most the restricted cutoff: for $b=pa$ this follows directly, and for $b>pa$ use $2a+b/p\le(1+2/p)p^{r-2}$. Here necessarily $r\ge2$ since $n-a$ is positive and divisible by $(p-1)b$. This proves equivalence.

Condition (17) says to exclude residues 1 and 2 and, in residue 3, exclude a following zero if present. Its exceptions $y=p^j$ occur at the first digit, the first two digits $p,\dots,2p-2$ as numbers, and possibly at three digits starting with $p^2,\dots,p^2+p-2$. In the latter case (2) already enforces the same rules. At four or more digits the exception is impossible since the cutoff forces the first three digits to represent at least $p^2+2$. This proves exactly the test in §1.

## 7. Counts

After three digits the active residues are $3,\ldots,p-2$ and there is a terminal residue 0. From each active residue there is one choice to terminate and one to each active residue, plus a second way to stay put unless the residue is 3. Indeed the new digit ranges from 0 through $p-1$; only its residue 0 occurs twice. The terminal residue has only its zero continuation.

For completeness set $C=(p-1)(p-3)+2$. At two digits the surviving numbers have multiplicities $p-1$ in each of residues $0,3,\ldots,p-2$ and one in each of 1 and 2. In fact the first digit $p-1$ can only be followed by 0; among the other starting digits there is one duplicate for every nonzero residue before exclusion of the cases in residues 1 and 2. At three digits the initial count vector is
```math
 \begin{array}{c|ccc}
  &0&3&4,\dots,p-2\ \text{(each)}\\ \hline
 \text{unrestricted}& C&C-(p-1)&C\\
 \text{restricted}& C&C-(p-2)&C .
 \end{array}
```
For residue 3 there is still the exceptional duplicate from $p+2$; the continuation from $p$ to $p^2+2$ occurs only in the restricted case. This gives the displayed vector directly.

At $p=5$ the sole active state perpetuates itself once and adds one terminal path, proving the linear counts. For $p\ge7$ the active transition matrix is the all-ones matrix plus $\operatorname{diag}(0,1,\ldots,1)$. On functions constant on the states other than 3 its matrix is
```math
          \begin{pmatrix}1&p-5\\1&p-4\end{pmatrix}.
```
It has determinant 1 and trace $p-3$, and the other active eigenvalues are 1. The initial vectors have a positive component on the largest eigenline; summing the terminal contributions gives the same exponential rate. This proves the counting assertion and the density claim.
