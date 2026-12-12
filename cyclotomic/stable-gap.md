# Exponential gaps between cyclotomic length and stable length

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 一个圆分整数写成单位根之和，最少需要多少项？如果允许把很多份一起写，再平均到每一份，答案可以小得多。四个充分大的不同奇素数就能让两种代价之比趋近 $3/2$。把四位构造分块后，这个比值可以随素因子数指数增长。证明的难点是排除所有不按分块模式写出的更短表示；我们把它们也转回有限布尔立方体上处理。

## 1. Statement

For a cyclotomic integer $x$, write $\ell(x)$ for the least number of roots of unity summing to $x$, with repetitions allowed, and put

$$
             \ell_{\rm st}(x)=\lim_{k\to\infty}\frac{\ell(kx)}k.
$$

The limit exists by subadditivity. Write $Q(x)$ for the average squared modulus over all embeddings. Let $N$ be odd and squarefree, $K_N=\mathbb Q(\zeta_N)$, where $\zeta_n=\exp(2\pi i/n)$, and $d=\omega(N)$.

**Theorem 1.** For each fixed $r\ge1$, take $d=4r$. As the smallest prime divisor of $N$ tends to infinity, there are $x=x_N\in\mathbb Z[\zeta_N]$ with

$$
 \begin{aligned}
     &\mathbb Q(x^k)=K_N \quad\text{for every }k\ge1,\\
     &4^r\ell_{\rm st}(x)\sim \ell(4^r x)\sim N,\qquad
       \sqrt{\varphi(N)Q(x)}\sim N/4^r,\\
     &\ell(x)/\ell_{\rm st}(x)\ \longrightarrow\ \alpha_r,\qquad
        2(5/4)^r-1\ \le\ \alpha_r\ \le\ (3/2)^r .                \tag{1}
 \end{aligned}
$$

The constant $\alpha_r$ has the finite description in §5. In particular $\alpha_1=3/2$, so with four primes the ordinary length is asymptotic to $3N/8$ and the stable length to $N/4$. No comparability between the prime sizes is needed.

In the other direction every $x$ in this ring satisfies

$$
 \ell(x)\le\prod_{p\mid N}\frac{2(p-1)}p\,\ell_{\rm st}(x),
 \qquad
 \ell(x)\le
      \prod_{p\mid N}\sqrt{\frac{2(p-1)}p}\,
               \sqrt{\varphi(N)Q(x)}.                           \tag{2}
$$

Thus both ratios can grow exponentially in $d$, and at most exponentially. The two bases in (1) are not claimed to coincide. In this paper $r$ is held fixed before the primes tend to infinity.

## 2. Arrays, lengths and the trace norm

Let $\Omega=\prod_{i=1}^d\mathbb F_{p_i}$ with $N=\prod p_i$. A real table $f$ represents the vector

$$
               V(f)=\sum_{s\in\Omega} f(s)\prod_i\zeta_{p_i}^{s_i}
$$

in $K_N\otimes_{\mathbb Q}\mathbb R$. Integer tables represent the integer lattice. The kernel, over either the integers or the reals, is the sum of all spaces of functions missing one coordinate. Indeed, choose an anchor on each axis, denote by $T_i$ substitution of that anchor on axis $i$, and apply $\prod_i (I-T_i)$. The result represents the same vector and is zero on the anchor slices. The unanchored steps form a lattice basis by the prime relations and the cyclotomic degree, proving the assertion.

For $x\in\mathbb Z[\zeta_N]$, ordinary length is the minimum of $\sum_s |f(s)|$ over its integer representatives. To see that unrestricted roots cannot do better, start with any expression and a common order divisible by $2N$. If a prime occurs to exponent at least two, grouping by its top extension of degree $p$ shows that all nonzero residue groups sum to zero and can be dropped. Here one writes powers of a primitive $p^a$-th root in the basis of powers $0,\ldots,p-1$ over the field with that exponent lowered by one. If an odd prime $p\nmid N$ remains to exponent one, group instead over the field omitting it. All the coefficients of $\zeta_p^i$ for $1\le i<p$ are equal by the prime relation. Replace these groups by the negative of any one stripped group, using that the remaining order is even. Neither operation increases the number of terms. Iterating leaves only $2N$-th roots, exactly the signed $N$-th roots. For stable length the same minimum holds over real tables: the linear program has a rational optimizer, and clearing its denominators attains its cost per copy.

In what follows $\|f\|_j$ refers to **probability** norms on the indicated uniform finite set. Let $P=\prod_i(I-E_i)$, where $E_i$ averages over an axis. Then

$$
          \frac{\sqrt{\varphi(N)Q(V(f))}}{N}=\|P f\|_2,\qquad
          \ell_{\rm st}(x)\le\sqrt{\varphi(N)Q(x)}.             \tag{3}
$$

Indeed, on a prime axis the Gram matrix of the averaged conjugate inner product has diagonal one and off-diagonal entries $-1/(p-1)$, hence equals $p(I-E_i)/(p-1)$. The matrices tensor by the Chinese remainder theorem. The second assertion follows by using $Pf$ as a real representative and applying Cauchy–Schwarz.

For the first bound in (2), take a real optimizer and apply the anchored operation above with independent uniform anchors. The result is integral since applying the same operation to an integer representative gives the identical table. Each axis increases the expected sum of absolute values by a factor at most $2(p-1)/p$, by the triangle inequality on unequal ordered pairs.

For the second bound write $x=\sum_{i=0}^{p-1}\zeta_p^i x_i$ with $x_i\in\mathbb Z[\zeta_{N/p}]$. For every $j$, the differences $x_i-x_j$ can replace $x_i$. Also

$$
                 \sum_{i\ne j} Q(x_i-x_j)=2(p-1)Q(x),
$$

where the left side sums over ordered pairs, by the same Gram matrix. Induct on the prime factors, starting with ordinary integers. Average the length bound over $j$ and apply Cauchy–Schwarz to the $p(p-1)$ differences. After dividing by $\sqrt{\varphi(N)Q(x)}$ for nonzero $x$, the additional factor is at most $\sqrt{2(p-1)/p}$, as asserted.

## 3. Transferring finite optimization problems

Fix distinct nonempty subsets $S_1,\ldots,S_b$ of $[d]=\{1,\ldots,d\}$. A bit $X_a$ will be generated by a table on the axes in $S_a$. Put

$$
              T_i=\{a:i\notin S_a\}.
$$

For a ring $R$ write $\Gamma_R$ for the additive group of functions on $\{0,1\}^b$ of the form $\sum_i g_i(X_{T_i})$, with values in $R$. For an integer function $f$ on the bit cube set

$$
    D_R(f)=\min_{g\in\Gamma_R} 2^{-b}\sum_{X\in\{0,1\}^b}|f(X)+g(X)|,
                \qquad R=\mathbb Z\text{ or }\mathbb R .
$$

Let $f_\perp$ denote orthogonal projection onto the complement of $\Gamma_{\mathbb R}$ in the uniform cube. This retains precisely the Walsh characters $\prod_{a\in J}(-1)^{X_a}$ for which $\bigcup_{a\in J} S_a=[d]$.

**Transfer lemma.** One can choose the bit tables, independently of $f$, so that for each fixed integer $f$, writing $\widetilde f(s)=f(X(s))$ and $x=V(\widetilde f)$,

$$
 \frac{\ell(x)}{N}\longrightarrow D_{\mathbb Z}(f),\qquad
 \frac{\ell_{\rm st}(x)}{N}\longrightarrow D_{\mathbb R}(f),\qquad
 \frac{\sqrt{\varphi(N)Q(x)}}{N}\longrightarrow\|f_\perp\|_2.    \tag{4}
$$

The integer lower bound is the central point. An arbitrary correction depending on all physical axes but one can see much more data than just the visible bits. We first give the construction, then in §4 show why the extra data do not decrease the limiting cost.

### Choosing the tables

Put $l=\lfloor\sqrt{\min_i p_i}\rfloor$. Colour each physical axis by $l$ colours with multiplicities differing by at most one. A uniform index gives a distribution at total variation distance $O(l/p_i)$ from the uniform colour law. Choose a table of independent fair bits on the colour tuples in each $S_a$, independently across $a$. For fixed $d,b$ the following properties hold simultaneously with probability tending to one.

1. For every nonempty $J$ and every axis $i\in\bigcup_{a\in J}S_a$, the sign $\prod_{a\in J}(-1)^{X_a}$ has average $o(1)$ on every line parallel to $i$, uniformly. For fixed colours of the other axes, the $l$ products are independent fair signs, since at least one table varies. The exponential deviation bound for independent signs at tolerance $l^{-1/4}$ beats any fixed power of $l$. Replacing the uniform colour law by its actual law costs $o(1)$.
2. On the scope $S=S_a$, the sign of $X_a$ has discrepancy $o(1)$ against products of indicators of proper subfaces:

$$
 \sup_{B_i}
   \left|\mathbb E_{s_S}(-1)^{X_a(s_S)}
                 \prod_{i\in S}\mathbf1_{B_i}(s_{S\setminus\{i\}})\right|
                      =o(1).                                   \tag{5}
$$

For uniform colours, there are at most $2^{|S|l^{|S|-1}}$ such tests. The same deviation bound has exponent at least a constant times $l^{|S|-1/2}$, proving the claim by a union bound. For tests on individual indices rather than colours, first choose one random representative from each colour class on each axis. Conditional on these choices, every test restricts to a test on colours. Draw colours with their actual probabilities and then average over representatives. The change from uniform colour weights is $o(1)$.

Choose tables satisfying these conclusions. Property 1 implies that the joint bit law tends to the uniform law by Walsh expansion. A function in $\Gamma_R$ lifts to a table in the kernel of $V$, so the two upper bounds for length in (4) follow. Also

$$
               \|P\widetilde f-\widetilde{f_\perp}\|_\infty=o(1),   \tag{6}
$$

since the discarded characters miss an axis and every nonempty averaging term on a retained character is uniformly small. This proves the third limit via (3). For stable length take a dual optimizer $g$ on the bit cube: $\|g\|_\infty\le1$, $g\perp\Gamma_{\mathbb R}$ and $\mathbb E fg=D_{\mathbb R}(f)$, by finite-dimensional norm duality. Then $P\widetilde g$ annihilates the physical kernel, has supremum norm at most $1+o(1)$ by (6), and pairs with $\widetilde f$ to give $D_{\mathbb R}(f)+o(1)$ in probability normalization. This proves the stable lower bound.

## 4. Why arbitrary integer corrections do not help

We give the elementary finite approximation argument needed for the first limit of (4).

**Sampling claim.** On independent uniform axes, in addition to the distinguished bits satisfying (5), take any fixed finite list of further labels of fixed finite alphabets, each a function of the axes in a specified subset. Up to arbitrarily small total variation error for sufficiently large axis sizes, their joint law can be simulated as follows. Each distinguished bit is a separate independent fair coin. A further label of scope $A$ is a function of the coins with $S_a\subseteq A$ and of auxiliary randomness independent of all the coins. The auxiliary randomness may be shared. The approximation is uniform in the choices of the additional label functions.

**Proof.** Process scopes in descending order of size. At the current scope $A\ne\varnothing$, combine all current labels on exactly $A$ into one finite colour $Z$. For a tolerance $\eta>0$, partition the tuples on $A$ using a bounded number of binary tests, each missing at least one axis of $A$, so that for each colour value $z$ the residual

$$
       \mathbf1_{\{Z=z\}}-\mathbb E[\mathbf1_{\{Z=z\}}\mid\mathcal P]
$$

has correlation at most $\eta$ in absolute value with every product of proper-subface indicators as in (5). To obtain the partition, start with the trivial partition. At any violation adjoin all the tests in a witnessing product. The sum over colours of the squared $L^2$ norms of the conditional means increases by at least $\eta^2$ by orthogonal projection and Cauchy–Schwarz. It never exceeds one, so the number of tests is bounded independently of the axis sizes and of the tables.

Replace $Z$ by a fresh sample from its law conditional on the partition. In the joint distribution with the other current labels, each atom changes by at most $\eta$: fix the indices outside $A$, and the indicators for all other current labels become tests on proper subfaces, since no remaining scope strictly contains $A$. Multiple tests on the same subface can be combined. If $Z$ includes a distinguished bit, there is at most one. Make it an independent fair coin first, then sample the remaining components conditionally on it and the partition, with arbitrary choices on null events. This costs $o(1)$ in total variation. Indeed each partition atom is a product of proper-subface indicators, and its unnormalized bias is $o(1)$ by (5); there are boundedly many atoms.

Record this sampling rule and remove $Z$, adding its binary partition tests as labels on smaller scopes. Continue, treating empty scopes as constants. The earlier sampling rules can be applied in reverse order, each with fresh independent randomness. They do not increase total variation error. At each stage choose $\eta$ small enough for the current bounded product of alphabet sizes and a prescribed fraction of the final error; this gives finite bounds for the next stage. There are at most $2^d$ stages, so the bounds are uniform even if very large. Each rule only uses smaller scopes and its own randomness, proving the claim.

**Applying the claim.** Choose an odd integer $M>2\sum_X|f(X)|+1$. On $\mathbb Z/M\mathbb Z$ use the cost of a residue given by the least absolute value of a representative. The minimum total cost of $f+\Gamma_{\mathbb Z/M\mathbb Z}$ is exactly $2^b D_{\mathbb Z}(f)$. For the nontrivial direction, lift an optimizer to the least absolute representatives $g(X)$; its total cost is at most $\sum_X|f(X)|$. In the unique multilinear expansion on the Boolean cube, every coefficient of $g-f$ has absolute value at most $2\sum_X|f(X)|$ by inclusion-exclusion. A function belongs to $\Gamma_R$ exactly when every monomial not supported in any $T_i$ has coefficient zero. This follows by expanding each summand, and conversely assigning each permitted monomial to one such $T_i$. Thus the forbidden coefficients vanish modulo $M$, and by the bound vanish integrally. This proves the asserted equality.

Take any integer representative of $x$. Its difference from $\widetilde f$ is a sum of integer tables missing one physical axis each. Reduce those tables modulo $M$ and use them as the further labels in the sampling claim. Freeze all auxiliary randomness in the simulated law. Each correction is now a deterministic function of just the bits in $T_i$ for its missing axis $i$. The independent fair bits therefore give mean residue cost at least $D_{\mathbb Z}(f)$. Unfreezing preserves the bound, and the arbitrarily small total variation error costs arbitrarily little since $M$ is fixed. Actual integer absolute values dominate residue costs. This gives the lower bound uniformly over representatives and proves (4).

## 5. Four-bit blocks and a signed array problem

Partition the $4r$ physical axes into $r$ blocks of four. Put one bit at each index, generated from the **other three** axes of that block. Thus in block $g$ a correction missing its $j$th physical axis can see all bits of the other blocks but only bit $j$ in block $g$.

For one block of bits $X=(X_1,\ldots,X_4)$, write $k=\sum X_j$ and $\chi(X)=(-1)^k$. Set

$$
           F(X)=\frac{\chi(X)-1+2k}{4}-1 .
$$

As $k$ runs from zero to four these values are $-1,-1,0,0,1$. On the $r$ blocks take $f=\prod_g F(X_g)$ and $\chi_*=\prod_g\chi(X_g)$. Over the reals $f$ is congruent to $4^{-r}\chi_*$ modulo $\Gamma_{\mathbb R}$, since each other product term is constant or linear in at least one block. Moreover $f_\perp=4^{-r}\chi_*$ and $\chi_*$ itself is a dual witness. Thus $D_{\mathbb R}(f)=4^{-r}$. The congruence $4^r f\equiv\chi_*$ holds already over the integers. In particular $\ell(4^r x)\le N$; the matching lower asymptotic follows from stable length.

For the integer minimum consider the following **finite** problem. On the $16^r$ bit strings choose arbitrary signed integers $w(X)$. Require that whenever two positions in each block are selected and their $2r$ bit values prescribed, the sum of $w$ over the remaining bits be exactly one. Let $A_r$ be the least possible $\sum_X |w(X)|$. We claim

$$
          16^r D_{\mathbb Z}(f)=A_r,\qquad \alpha_r=A_r/4^r .      \tag{7}
$$

Indeed the margin constraints mean precisely that $\sum_X w(X)=4^r$ and the Walsh sums vanish for all nonconstant characters with at most two selected positions in each block. Multiplication by $\chi_*$ sends the characters of $\Gamma_{\mathbb R}$ to those with at least three positions in some block. Thus the solutions are exactly $w=\chi_*(f+g)$ with $g\in\Gamma_{\mathbb R}$. For integer $w$ the correction $g$ is integer-valued, and then lies in $\Gamma_{\mathbb Z}$ by the multilinear-coefficient argument in §4. Equation (7) follows.

For a single block the displayed function $F$ has total absolute value six. Its product gives $A_r\le6^r$. For the lower bound use the real column

$$
          v(X)=\bigotimes_{g=1}^r
                  (1,(-1)^{X_{g1}},\ldots,(-1)^{X_{g4}})^{\mathsf T}.
$$

Each product of two entries involves at most two bits per block. The constraints therefore give

$$
                  \sum_X w(X)v(X)v(X)^{\mathsf T}=4^r I_{5^r}.
$$

The vectors with positive weight must span: on their orthogonal complement the left hand side is negative semidefinite. There are at least $5^r$ such strings, each with integer weight at least one. Since the signed total is $4^r$,

$$
                         A_r\ge2\cdot5^r-4^r .
$$

This proves the length and mean-square assertions in (1). Products of feasible signed arrays also give $A_{r+s}\le A_r A_s$. In particular $\lim_{r\to\infty}\alpha_r^{1/r}$ exists and lies between $5/4$ and $3/2$.

## 6. Keeping every power primitive

We can make two additional choices without changing any preceding limit.

First, take the balanced colouring of each physical axis $\mathbb F_p$ to admit no nonidentity affine permutation $s\mapsto as+b$, $a\ne0$, permuting its colour classes. Indeed a nonidentity affine permutation has at most one fixed point and hence at most $(p+1)/2$ cycles. For any prescribed permutation of the colours, at most $l^{(p+1)/2}$ colourings intertwine it. The total number of balanced colourings is at least $l^p/(p+1)^l$, since balanced class sizes maximize the multinomial coefficient. Therefore the fraction excluded is at most

$$
                   p^2 l!\,(p+1)^l l^{-(p-1)/2}=o(1),
$$

uniformly for $p\ge l^2$ as $l\to\infty$.

Second, make the sign $\chi_*$ on colour tuples have distinct slices on each axis. For any two colours on one axis, condition on all bit tables except one involving this axis. Equality of the two slices would prescribe the products of the two signs of that table on each of the $l^2$ choices for its other two axes: just fix the remaining colours arbitrarily. These products are independent fair signs, so probability at most $2^{-l^2}$ suffices for a union bound. This extra property is thus compatible with §3.

Now $4^r x=V(\widetilde{\chi_*})$, and (6) gives $\|P\widetilde{\chi_*}-\widetilde{\chi_*}\|_\infty=o(1)$. If a Galois automorphism $\sigma$ fixes a positive power of $x$, then $\sigma x=\xi x$ for a root of unity $\xi$ in $K_N$, hence $\xi\in\{\pm\zeta_N^j\}$. The latter standard fact also follows by comparing the degrees for $N$ and the least common multiple of $N$ with the order of $\xi$.

On the step indices, $\sigma$ acts by nonzero coordinate dilations, and multiplication by an $N$-th root acts by translations. Since $P$ commutes with these permutations, equality gives a symmetry of $P\widetilde{\chi_*}$ up to a common sign under a coordinatewise affine permutation. Rounding to the nearer sign gives the same symmetry of $\widetilde{\chi_*}$ itself. On each axis equality of slices is precisely equality of colours, by the second choice. The affine permutation must therefore permute the classes on each axis. By the first choice it is the identity. Its linear part forces $\sigma=1$, proving the field assertion.

## 7. Intermediate numbers of primes

For completeness the exponential lower bounds for the two ratios need not be confined to multiples of four. Take $r=\lfloor d/4\rfloor\ge1$ blocks as above. For each remaining prime $p$ multiply by $\beta=\sum_{j=1}^{(p-1)/2}\zeta_p^j$. If $y$ belongs to the previous field and $m=(p-1)/2$, then

$$
      \ell(\beta y)=m\ell(y),\qquad
      \ell_{\rm st}(\beta y)=m\ell_{\rm st}(y).
$$

In fact any expression grouped over this new axis has coefficient values $y+z$ on the chosen $m$ indices and $z$ on the others, for a common $z$ in the previous integer ring. Apply the triangle inequality to $m$ disjoint pairs, using invariance of length under negation. The reverse bound is immediate and the stable formula follows by limits. Finally $Q(\beta y)=Q(y)(p+1)/4$ by the Gram matrix and independence of the embeddings, so the second ratio changes by a factor tending to one. This padding assertion concerns the two length ratios only.
