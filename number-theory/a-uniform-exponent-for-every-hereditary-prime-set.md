# A uniform exponent for every hereditary prime set
## Averaging the sieve over the costs of a word

*Research draft. Uses the dyadic log window bound [W], not a distribution hypothesis or any result on stationary sources. No external verification or priority claim.*

> **导读**　若一个素数在集合中，就要求它减一的每个素因子也在集合中。令 B 为该集合的欧拉积。目标是把前篇在有限窗口得到的幂次节约 $`c/B`$ 推到所有尺度，不再限制一层里能走多长的链。难点是下降链的乘子既可长时间很小，又可偶尔突然变大。我们把同一条链放在许多不同模数上计数。每个素因子在全部尺度上支付的字长总和至多是它自身字长的常数倍；可是密集的一段链在很多尺度都能作筛的靶子。这样得到的节约比位置选择的费用多出一个对数因子。证明在有限整数上进行，不把同余可行性当成素性。

### 1. The statement and the input

Suppose S is a proper subset of the primes such that every prime divisor of $`p-1`$ belongs to S whenever $`p\in S`$. Write

```math
 \mathcal S=\{m\ge1:p\mid m\Longrightarrow p\in S\},\qquad
 B=\sum_{m\in\mathcal S}1/m=\prod_{p\in S}(1-1/p)^{-1}.
```

Here and below p denotes a prime. All logarithms are natural. Unless specified, constants are absolute. The product is finite.

**Theorem.** For absolute $`a>0,\ C<\infty`$, uniformly over S,

```math
 \sum_{p\in S}\frac{p^{a/B}-1}{p}
    +\frac1B\sum_{m\in\mathcal S}m^{-1+a/B}\le C,\qquad
 \Pr(N\in\mathcal S)\le C X^{-a/B}.                                  \tag{1}
```

Here $`X\ge3`$ and N can be uniform in the integers or in the primes, either through X or in $`(X,2X]`$.

[Ford, Theorem 1](https://arxiv.org/pdf/1212.3498v2#page=1) gives a power saving with constants depending on a missing prime. The estimate here is in terms of B and includes the prefactors in (1). For the probability estimate the scale B cannot be replaced uniformly by $`o(B)`$, as seen by taking all primes through $`2X`$. In particular (1) is not a statement identifying the median or the normal order of a height.

We use [W, *Dyadic log windows for hereditary prime sets*](dyadic-log-windows-for-hereditary-prime-sets.md), Theorem 1, (10) and (16). For clarity, the precise consequences used below are these. Put $`b\ge B,\ b\ge 2`$. For fixed $`D\ge1`$, on primes with $`\log p\le e^{Db}`$ one may take $`\beta=\beta_D>0`$ such that

```math
 \sum_{\substack{p\in S\\ \log p\le e^{Db}}}
       \frac{p^{2\beta/b}-1}{p}\ll 1,\qquad
 \sum_{\substack{m\in\mathcal S\\p\mid m\Rightarrow\log p\le e^{Db}}}
                            m^{-1+2\beta/b}\ll B.                    \tag{2}
```

Indeed the exponent function in [W] at x is $`\log x/\max(B,\log(2+\log x)/100)`$, before multiplication by an absolute constant. The probability estimate in (1) also holds for $`\log X\le e^{Db}`$ with b replacing B and a constant in the exponent depending on D. We shall take $`b=\max(B,b_*)`$ for a sufficiently large **absolute** $`b_*`$. In particular passing from b back to B costs only an absolute factor in the exponent.

For a letter $`m\ge2`$, write $`F_m(x)=1+mx,\ g(m)=\lceil\log m\rceil`$, so $`g/2\le\log m\le g`$. In a word $`m_1,\ldots,m_n`$ the transformations are applied **in the written order**, from the lower to the higher prime. Write $`F_{m_n}\circ\cdots\circ F_{m_1}(x)=Ax+C`$, with $`A=\prod m_i,\ 0\le C<A`$. Cost means $`G=\sum g(m_i)`$; mass means the sum over the words in question of $`1/A`$. Call the word reduced if on **every contiguous subword** its coefficients satisfy $`(A,C)=1`$. For a reduced word the pair $`(A,C)`$ determines the word: $`m_n=(A,C-1)`$ since $`C-1=m_n C'`$ with $`(C',A/m_n)=1`$. This works also at the single letter. Peel repeatedly.

Write $`Q(t)=\prod_{\log p\le t}p`$. Admissibility at a set of primes requires all states, including the initial one, to be units there. The initial residues may be arbitrary prescribed units. When using an upper bound allowing **some** initial residue modulo $`Q(t)`$, a payment $`Q(t)`$ converts existence to the average over initial residues. We record two bounds.

* For a prescribed part of each letter on the primes with $`\log p>t`$, summing just the reciprocals of the remaining parts over words admissible for some initial residue at $`Q(t)`$ costs at most $`Q(t)`$. This does not require reducedness. Indeed sum backwards. For a given final unit r, let $`d=(r-1,Q(t))`$. The small part must have radical d; there are $`\phi(d)`$ predecessor units for each such choice. Their total weighted multiplicity is at most $`(\phi(d)/d)\prod_{p\mid d}(1-1/p)^{-1}=1`$. Sum over final units. This is the cancellation of [Ford–Konyagin–Luca, §2](https://arxiv.org/pdf/0904.0473#page=7), or [W] (11).
* Call a letter ordinary when $`g\le w=e^b`$. For words of n ordinary letters in $`\mathcal S`$, admissible for some initial residue at $`Q(t_0)`$, $`t_0=\max(1,B/128)`$, the sum of $`A^{-1+\beta_1/b}`$ is at most

```math
                         Q(t_0) C_1^{n+1}.                           \tag{3}
```

Use (2) at $`D=1`$ and [W] (10), decreasing $`\beta_1`$ if necessary. The average there is over the lower endpoint, and $`B/t_0\le128`$. We take $`b_*`$ large enough that $`t_0\le b/128`$.

We first give a local test on an interval of a word. Its two sources may put their mass on quite different sorts of integers. The first type is handled by the additive large sieve; the second by an elementary bound for products of large prime factors. We then sum the **logarithms** of the mass bounds over different tests of the same family, keeping one description of the costs throughout.

### 2. A signed test of many forbidden residues

Use a scale R tending to infinity, and put

```math
 Z=e^R,\qquad W=Z R^4,\qquad \mathcal T_R=\{p:Z^8<p\le Z^9\}.
```

In this proof W without brackets is a number, not the reference. Consider a fixed target word, total cost at most $`W^3`$, and choose t distinct steps in it, $`1\le t\le 2W`$. At a test prime remove the test if a letter is a nonunit, or if two chosen steps forbid the same input modulo p. Each chosen step forbids exactly one input at a remaining prime: it is the input giving zero at that step. The forbidden inputs are distinct over the rationals, since the successive $`C_i/A_i=\sum_{j\le i}1/A_j`$ increase strictly. The sum of reciprocals of the removed primes is $`O((1+t^2)W^3/Z^8)=o(1)`$, by taking the prime divisors of the product of the letters and the nonzero numerators of the differences. The same holds with a preceding fixed gap of cost at most $`W^3`$, by including it in the word but not among the chosen steps.

At the input y put

```math
       x_p=t/p-1_{\{y\ {\rm forbidden}\}},
```

and put $`x_p=0`$ for a removed prime. We can additionally switch off every prime dividing the product of preceding source letters of total cost $`O(W)`$. Thus the remaining sum $`\mu=\sum t/p`$ satisfies $`c t\le\mu\le C t`$, by Mertens, even with this switch. Let r be the largest even integer at most $`\kappa W/R`$, with a small fixed $`\kappa>0`$. We use the elementary symmetric polynomial $`E_r`$ in the $`x_p`$.

If $`t\ge C' W/R`$ with a sufficiently large absolute $`C'`$, on avoidance
$`E_r\ge(c t/r)^r`$: in ordered sampling with no replacement, the total weight lost at each pick is at most $`r t/Z^8`$. Everywhere

```math
                             E_r\ge-(C t/r)^{r/2}.                  \tag{4}
```

Here are details. Write $`s=\sum x_p=\mu-H,\ V=\sum x_p^2\le\mu+H`$, with H the number of hits. If $`|s|\ge10(\sqrt{rV}+r)`$, Newton's identities show successively for $`1\le j\le r`$ that $`E_j/E_{j-1}`$ has the sign of s and modulus at least $`|s|/(2j)`$. In $`jE_j=sE_{j-1}-\sum x_p^2 E_{j-2}+\cdots`$, after division by $`E_{j-1}`$, the later terms together have modulus at most $`V\sum_{k\ge1}(2r/|s|)^k\le |s|/2`$. Thus $`E_r>0`$. Otherwise $`H\ll t,\ |s|\ll\sqrt{rt}`$. On the circle of radius $`\sqrt{r/t}\le1/2`$ the product $`\prod(1+z x_p)`$ has modulus at most $`\exp(O(r))`$, by taking logarithms. This proves (4).

Each summand of $`E_r`$ with support product d, before the additional source switch, has an expansion over **unit** a modulo d in characters $`e_d(ay)=\exp(2\pi i ay/d)`$. This follows from the zero constant term at each p. The coefficients satisfy

```math
 \begin{split}
    e^{7.9\kappa W}\le d\le e^{9\kappa W},\qquad
    |c_{d,a}|\le t^r/d\le e^{-6.8\kappa W},\\
    \#\{(d,a)\}\le e^{18\kappa W}.                                 \tag{5}
 \end{split}
```

The additional switch just inserts $`1_{(d,A)=1}`$ for the relevant source products. All estimates with fixed parameters hold from a sufficiently large R onwards.

Consequently, if the integral of $`E_r`$ over a positive source measure of mass at most M has absolute value at most $`e^{-\kappa W}`$, one obtains an upper bound for the mass passing the test of

```math
        (1+M)\exp\{-c'(W/R)\,[\log(1+Rt/W)-C']_+\}.                 \tag{6}
```

This follows by moving the negative part in (4) to the other side and dividing by the value on avoidance. Constants in (6) may depend on a **fixed finite** list of choices of $`\kappa`$. For small t we just use the mass bound. In particular we evaluate the main mass using the original restrictions, not with the losses incurred in estimating the signed term.

### 3. When the large factors carry appreciable cost

Here is the mixing estimate needed for the signed term. Fix $`A_0=10^5`$. A rough integer has only prime factors with $`\log p>A_0 R`$; 1 is allowed. In a word of cost at most W write $`m_i=s_i u_i`$ where $`u_i`$ is its rough part. Fix all the $`s_i`$, the positions of nontrivial $`u_i`$, and for each such position a dyadic interval
$`[V_i,2V_i)`$ containing its rough part. Write $`G_i=\log V_i`$. Use the product **subprobability** giving weight $`1/u_i`$ to each rough integer in this interval, independently; the total weight per interval is at most 1. Call this the reference measure. We work only with specifications arising from actual words of cost at most W; all words in the product enlargement have log product at most $`2W`$. Assume

```math
       \sum G_i\ge 10^6\kappa W,\qquad \max G_i\le\delta W,
       \qquad 0<\delta<10^{-6}\kappa^2.                            \tag{7}
```

Take $`\kappa<10^{-9}`$. Let M be a squarefree product of test primes with $`\log M\le18\kappa W`$, all $`s_i`$ units modulo M; let $`q\mid M`$ with $`\log q\ge0.1\kappa W`$. For any character $`\chi`$ of the units modulo M, any a coprime to q, and any starting x, under the reference measure

```math
           \left|\int\chi(A)e_q(a(Ax+C))\right|
                                      \le e^{-80\kappa W}.           \tag{8}
```

We will also use (8) with $`x=0`$. There is no non-principal requirement on $`\chi`$.

**Proof.** On the primitive additive frequencies modulo q use the basis $`e_q(ax)`$ indexed by units a, with Euclidean norm on the coefficients. Composition with $`F_m`$ acts as the permutation $`a\mapsto ma`$ after the diagonal multiplication by $`e_q(a)`$. A slot with variable $`u_i`$ thus contributes a convolution by its twisted measure on the units, followed in the matrix product by the fixed part of that slot. All norms are at most 1. The overall matrix is the product in time order (rightmost applied first). Evaluation at x costs at most $`\sqrt q`$.

In the multiplicative character basis the variable convolution is diagonal. At most $`q^{.02}`$ entries exceed $`e^{-.001 G_i}`$ in modulus. To see this take $`h=\lceil(\log q)/G_i\rceil`$, so $`hG_i\le 1.01\log q,\ \log h\le2R`$. A product of h possible rough integers has at most $`h^{\Omega}`$ ordered representations, where $`\Omega`$ is its number of prime factors with multiplicity. This is at most
$`\exp\{(\log h)h(G_i+\log2)/(A_0R)\}`$.
In one residue class modulo q there are at most $`1+(2V_i)^h/q`$ possible integer products, each tuple weighted by at most $`V_i^{-h}`$. Since $`G_i\ge A_0R-\log2`$, the largest mass in a residue class in the h-fold convolution is at most $`q^{-1+.005}`$. Taking absolute values first gives the same upper bound for the twisted convolution. Character orthogonality therefore bounds the sum of the $`2h`$-th powers of the diagonal moduli by $`q^{.005}`$, proving the assertion.

Split each variable matrix as $`U_i+L_i`$, keeping the large entries in $`U_i`$. There are $`O(W/R)`$ such matrices, so factors exponential in their count are $`e^{o(W)}`$. In a term of the expansion, if the slots using $`L_i`$ have sum of $`G_i`$ at least $`5\cdot10^5\kappa W`$, their norms give at most $`e^{-500\kappa W}`$. Otherwise the number of $`U_i`$'s is at least $`5\cdot10^5\kappa/\delta`$.

Between consecutive U's count the total log cost using the upper ends $`2V_i`$ for rough parts, also including the fixed factors of the endpoint letters. The sum of these costs is at most $`5W`$. Thus at most $`500W/\log q`$ gaps cost more than $`.01\log q`$. By (7) there are at least 5000 **disjoint pairs** of consecutive U's with short gaps. In these gaps alone expand each L back as the full convolution minus U. In each resulting term and in each chosen pair there are still two successive U's, possibly a new pair, separated only by genuine convolution matrices and fixed parts. Freeze these intervening variables, averaging over them at the end.

The fixed operator between the two U's, apart from a scalar of modulus at most 1, is a permutation by multiplication and a diagonal phase $`e_q(ad)`$. The integer d is positive and at most $`2q^{.01}`$. Indeed it is the constant term of a composition beginning with $`x\mapsto1+s_i x`$ from the left slot, with subsequent letters in the gap, and in the empty gap it is 1. Hence even a subgap works. In the multiplicative character basis each matrix entry has modulus at most

```math
                         \frac{\sqrt{q(d,q)}}{\phi(q)}
                                      \le q^{-.48}.
```

This follows by CRT: at p not dividing d the character sum is bounded by $`\sqrt p`$ (square the sum and substitute the ratio of the two units); at p dividing d use $`p-1`$. Here $`\phi(q)=q^{1-o(1)}`$. Between the two coordinate sets of size at most $`q^{.02}`$ the norm is therefore $`\le q^{-.45}`$. The disjoint pairs give a bound $`q^{-2250}`$. Averaging, summing the two expansions at cost $`e^{o(W)}`$, and allowing for evaluation proves (8).

**A domination detail.** For a fixed length, let $`\nu`$ be reciprocal mass on any subset of words of cost at most W which are admissible at $`Q(R)`$ for some initial residue. Assume (7) for each retained specification. We may dominate this measure by the sum of the reference measures, with coefficients $`\prod_i 1/s_i`$ for the specifications used. The sum of coefficients is $`e^{o(W)}`$. In fact the count of possible choices of slots and interval indices is $`e^{o(W)}`$: there are $`O(W/R)`$ positive indices with sum $`O(W)`$, and at most W slots. To sum over the fixed factors take any fixed $`\xi>0`$, replace $`1/s_i`$ by $`s_i^{-1-\xi}`$, at total cost at most $`e^{\xi W}`$. On the variable slots the extra Euler sum costs $`\zeta(1+\xi)^{O(W/R)}`$. On each intervening run of fixed letters retain admissibility at $`Q(t_1)`$ for some initial residue, for fixed $`t_1=t_1(\xi)`$ so large that
$`\prod_{\log p>t_1}(1-p^{-1-\xi})^{-1}\le e^\xi`$.
The first row estimate of §1 then costs $`Q(t_1)`$ per run and $`e^\xi`$ per letter, by leaving the small parts untilted. Let R tend to infinity and then $`\xi`$ to zero. The same argument without variable slots bounds the original mass of **any** such set of admissible words by $`e^{o(W)}`$, uniformly. This domination is used on nonnegative expressions, not on a signed integral.

### 4. Two sources for the signed test

Consider two consecutive source words U and V, followed by a fixed target as in §2. The starting x is prescribed. We shall apply (6) with the product of two reciprocal measures $`\nu_U,\nu_V`$; each can be restricted to its own set of reduced words of fixed length and cost in $`[W/4,W/3]`$, admissible for some initial residue modulo $`Q(R)`$. Every letter in a source has cost $`<\delta W`$. For each source separately allow one of the following alternatives, for the same $`\kappa`$.

* **Small:** the part on $`\log p>R`$, counted with multiplicity over all letters, has total logarithm at most $`.001\kappa W`$.
* **Large:** the rough parts in §3 satisfy (7).

Then the signed integral is at most $`e^{-\kappa W}`$ in absolute value, for R sufficiently large. The two measures need not be probability measures. In (6) one can take for M any upper bound on the product of their masses.

To prove this put

```math
       U_d(a)=\int 1_{(A,d)=1} e_d(a(Ax+C))\,d\nu_U,\qquad
       S_d=\sum_{a\bmod d}^{*}|U_d(a)|^2 .
```

The star restricts to units, and d runs over the supports in (5). We have

```math
   S_d\le e^{.3\kappa W}\quad\text{for each d},
    \qquad \sum_d S_d\le e^{.01\kappa W}
                                  \quad\text{if U is small}.         \tag{9}
```

For a small source there are at most $`e^{.001\kappa W+o(W)}`$ possible slopes A: the rougher part is bounded as stated, and the exponents on $`p\le Z`$ take at most $`(1+2W)^{\pi(Z)}=e^{o(W)}`$ lists. For fixed A the constants C are distinct integers in $`[0,A)`$, each weighted by $`1/A`$. The reduced fractions $`a/d`$ are separated modulo one by $`e^{-18\kappa W}`$, while $`A\ge e^{W/8}`$. Thus the sum of squared Fourier coefficients over all these fractions is $`O(1)`$. For example integrate the squared trigonometric polynomial on disjoint intervals of length $`1/A`$ about the sample points; the difference between its value squared and the local average is bounded by the integral of the absolute derivative of the squared modulus. Parseval and Cauchy give the bound since the coefficient square sum is at most $`1/A`$. The phase from $`Ax`$ and the mask cause no increase. Sum over A by the triangle inequality in Euclidean norm.

For large U, dominate the residue distribution with $`(A,d)=1`$ by §3. In each specification the mask is fixed, since a variable rough integer is a unit at all test primes. The sum over **all** frequencies modulo d of the squared Fourier coefficients of the resulting reference distribution is $`\le e^{.25\kappa W}`$: frequencies of order below $`e^{.1\kappa W}`$ number at most $`e^{.2\kappa W}`$, and for all others apply (8) with trivial twist. Parseval in the residue variable allows the positive domination, and the coefficient sum $`e^{o(W)}`$ is harmless. This proves (9).

Using $`A,C`$ now for V, the expression to integrate against $`\nu_V`$ is

```math
    \Psi=\sum_{d,a}^{*} c_{d,a}1_{(A,d)=1}
                      e_d(a C)\, U_d(aA),                          \tag{10}
```

where masked terms are set to zero. If V is small, fix A and again use the bound $`O(1)`$ on the sum of squares for C. The other factor in Cauchy is bounded in square by
$`e^{-13.6\kappa W}\sum_d S_d\le e^{(-13.6+9+.3)\kappa W}`$.
Summing over slopes proves the claim.

If V is large use Cauchy against its original measure, then §3 to dominate the integral of $`|\Psi|^2`$. In each reference specification expand the square. For pairs whose frequency difference $`a/d-a'/d'`$ has order below $`e^{.1\kappa W}`$, each index has at most $`e^{.2\kappa W}`$ partners. At every allowed slope the absolute contribution is bounded by
$`e^{.2\kappa W}e^{-13.6\kappa W}\sum_d S_d`$.
For every other pair, put $`M=[d,d']`$. The mask either vanishes or the slope is a unit throughout. The product involving the two U's is a function of that unit, bounded by $`e^{o(W)}`$; expand in multiplicative characters with at most M coefficients of this same bound. Apply (8) to each term at the order of the difference. There are at most $`e^{36\kappa W}`$ ordered pairs before this expansion. The resulting bounds, including the square root and $`e^{o(W)}`$ losses, prove the assertion.

We also need a single large letter as an alternative to U and V together. Suppose its cost g is prescribed, $`g\ge\delta W`$, and the starting x is a unit at the test primes. One may replace its restrictions by **all** integers of this cost, retaining the remaining fixed target and gap. Use no source switch here. For each unit a the sum of $`m^{-1}e_d(a(1+mx))`$ over this interval is $`O(d e^{-g})`$, by complete periods and partial summation. Taking fixed $`\kappa<\delta/100`$ in (5) proves (6), with $`M\le 3`$. Even if the chosen letter is itself divisible by a test prime, its output is still $`1+mx`$, which is all this argument requires.

**Choosing the constants.** Fix three $`\kappa`$'s, the largest $`<10^{-9}`$, successive ratios less than $`10^{-13}`$, and take $`\delta`$ as in (7) for the smallest. A two-source specification is adequate if in each source the cost on $`R<\log p\le A_0 R`$ is at most $`\epsilon W`$, where $`\epsilon`$ is a sufficiently small fixed number. Here and later cost on a set of primes is logarithmic, with multiplicity. It suffices to have the sums on $`\log p>R`$ recorded to a factor of two, with an upper estimate between the true sum and twice that sum. For either source at most one of the three parameters has the upper estimate strictly between $`.001\kappa W`$ and $`10^7\kappa W`$. Choose a parameter missed by both open intervals in this test. Above the larger threshold subtract the medium cost and the $`O(W/R)`$ dyadic rounding loss in §3 to obtain (7). This explains the gap between the two alternatives. The single-letter case uses one further fixed parameter. From here on all these constants are absolute.

### 5. Recording positions without paying for them afresh at every scale

Let N in §§5–8 denote a large **integer parameter**, not the random sample in (1). Set

```math
 D=2^{N+4},\qquad G_*=\exp(20Db),\qquad E_*=\exp(4Db).
```

Use only letters from $`\mathcal S`$, of cost $`g\le G_*`$. The letters with $`w<g\le G_*`$ are called markers; they are still transformations $`1+mx`$, not separators in the actual arithmetic. Let $`G_o,G_m`$ be the ordinary and marker costs, $`G=G_o+G_m`$. We work with reduced words of fixed total cost and prescribed starting unit residues, admissible at **all** primes with $`\log p\le 10Db`$. We claim that for an absolute choice of N and all sufficiently large b their mass, uniformly in the starting residues, is at most

```math
                            \exp(E_*-c_2 G/b).                      \tag{11}
```

Whenever restricting to a consecutive segment we may require reducedness just there. A bound uniform in the starting residues multiplies over successive segments, since all later residues are determined by earlier letters. In particular there is no payment for choosing a new test residue after a letter divisible by a test prime.

The test scales R come in two ranges:

```math
  R=b\,2^{-7-j}\ \ (j\ge0,\ R\ge\sqrt b),
            \qquad R=2^{4+j}b\ \ (0\le j<N).
```

Call them low and high. Thus $`R_{\max}\le Db`$. Constants below are independent of N except when subscripted; $`o_N(1)`$ means as $`b\to\infty`$ for fixed N. All scales tend to infinity.

**One record for all scales.** Break each ordinary run into cells. A letter of cost $`>b^{10}`$ is a single cell. In between, stop on reaching $`b^{10}`$, starting anew after each stop; allow a shorter last cell. Record the cost g and length n of each cell. Each marker gets a single position in this record with its cost. For each cell and each marker record the number $`a_s`$, with multiplicity, of prime factors whose logarithms are in $`(s,2s]`$, for dyadic s starting at the smallest R and continuing up to $`G_*`$. Use the same grid $`b\,2^\mathbb Z`$, including the unused scales. A record specifies the order of all these objects. Write

```math
 y_R=\sum_{R\le s\le A_0 R} 2s\,a_s,\qquad
 Y=\sum_{\text{markers}}\sum_{s\le A_0 D b}s\,a_s .
```

The first quantity is used additively on intervals. It bounds the medium cost in §4; the upper estimate for all factors above R uses all $`s\ge R`$. We have

```math
 \sum_R\sum_{\text{cells and markers}} y_R\le C(G_o+Y),            \tag{12}
```

since the intervals of s overlap boundedly. The number of objects is $`O(1+G/b^{10})`$, including the short remainders. Each uses at most $`O_N(b^2)`$ bits, as there are $`O_N(b)`$ bands and each recorded number has $`O_N(b)`$ bits. Hence at fixed G the logarithm of the number of records is $`O_N(b^2+G/b^8)`$. The proof until the last step of (11) is for one record, allowing any **subset** of its admissible words by positivity before applying the tests.

For an ordinary cell I of cost g and length n put

```math
   h_I=\log(1+b n/g),\qquad
   L_R(I)=C_3\sum_{s\ge R,\ a_s>0} a_s(1+\log(1+n/a_s)).
```

Here $`C_3`$ is sufficiently large and absolute. The mass of a sequence of whole objects admissible modulo $`Q(R)`$ for some initial residue is at most

```math
       Q(R)\ B^{\#\mathrm{markers}}
                         \exp\Big(\sum_{\rm cells} L_R(I)\Big).       \tag{13}
```

Indeed one can first fix all parts with $`\log p>R`$ at every letter. For an ordinary cell, allocating $`a_s`$ occurrences among n positions costs at most $`\binom{n+a_s-1}{a_s}`$; for each such allocation the sum of reciprocal weights is at most $`C^{a_s}`$ by Mertens, even counting ordered lists at a position. The corresponding sum on a marker is at most B with no restrictions on its large part apart from belonging to $`\mathcal S`$. Use the first row estimate of §1 on the remaining parts of **all** letters. In particular (13) remains valid across markers. We have not passed to independently admissible pieces inside a cell.

The crucial linear bill is

```math
       \sum_R R L_R(I)\le C g(1+h_I+N).                            \tag{14}
```

For the low scales alone omit N. Indeed the weights of the scales up through s have sum at most $`2\min(s,R_{\max})`$. Put $`x_s=s a_s/g,\ z_s=s n/g`$, so $`\sum x_s\le1`$. For $`s\le R_{\max},\ z_s\le1`$, use $`x_s\log(1+z_s/x_s)\le z_s`$ and geometric summation. For $`s\le R_{\max},\ z_s>1`$ there are $`O(1+\log(1+R_{\max} n/g))`$ bands. Use
$`x_s\log(1+z_s/x_s)\le x_s\log(1+z_s)+x_s\log(1/x_s)`$,
the last term at most 1. Above $`R_{\max}`$ use the same inequality with the additional geometric factor $`R_{\max}/s`$. This gives (14). Recording the positions only at the scale currently being tested would not give this estimate.

**How to apply a pair test.** At a fixed R use disjoint successive pairs of intervals, the first interval providing a source and the second a target. Each interval is a union of whole objects, with ordinary cost between W and $`2W`$, and the chosen target steps are its t ordinary letters. Require total true cost in each interval at most $`W^3`$. For the source use either

1. a single letter of cost at least $`\delta W`$, or
2. if every letter has smaller cost, two final consecutive segments, each of cost in $`[W/4,W/3]`$. Take whole objects from the end until first reaching $`W/4`$, twice. This works because a non-singleton cell has cost $`\le2b^{10}`$, and all letters have cost $`<\delta W`$. Require $`y_R\le\epsilon W`$ on the source interval.

The choice between the cases and the two segments is made on the record. In the first case take the last such large letter. Fixing the intervening part leaves a gap as in §2. The estimate for a single large letter only needs its cost, which the record gives.

For either pair one may use (13), increasing the factor $`Q(R)`$ to $`C_4 Q(R)^6`$, and **subtract from the logarithm** the quantity

```math
          c_4(W/R)\,[\log(1+Rt/W)-C_4]_+.                         \tag{15}
```

To check this first fix the prefix of the source before the chosen slot or segments, retaining the unit condition at the test primes at its end. Fix also the target word and any gap. On the two segments keep separate reducedness and separate admissibility at $`Q(R)`$ for some initial residue. This is a positive enlargement prior to the signed estimate; in particular the two measures are now independent. The test primes need only detect a failure at a target step. A genuine path passes all those not switched off. For the main masses in (6) use (13) separately; the absolute error term there is bounded without dividing by a possibly small mass, since each right hand side of (13) is at least one. The same argument in the single-letter case uses the full cost interval, with mass $`\le3`$. The prefix, gap and target costs are bounded by (13), with no dependence on the prescribed test residues. This proves (15). If the bracket vanishes, just use (13).

### 6. The low scales give a bound for an ordinary run

Write P for the mass under consideration, with starting units fixed as in (11). We first prove on **any ordinary run of whole cells** of total cost V, for its given record,

```math
                   \log P\le C_5 V/b+O(e^{b/4}).                   \tag{16}
```

We may assume positive mass. At a low scale R exclude from the partition into test intervals each cell of cost at least $`\delta W`$; each such cell is a singleton. In the stretches between them group whole cells until reaching W, and repeat; there is at most one incomplete last interval in each stretch. Each complete interval has cost in $`[W,2W]`$. A target interval is eligible when it is complete, has a preceding complete interval in the same stretch and the latter has $`y_R\le\epsilon W`$. Use (15) on alternating pairs, then on the other parity, and average the two upper bounds on the log mass, using (13) for unpaired pieces. Concretely, if a pair is ineligible it can be counted by (13) instead; isolated leftovers and excluded cells also use (13). There are $`O(1+V/W)`$ pieces, with constant allowed to depend on $`\delta`$. Thus

```math
 \log P\le \sum_I L_R(I)+C(1+V/W) Z
         -c\sum_{\rm eligible}(W/R)[\log(1+Rt/W)-C_4]_+.            \tag{17}
```

Here $`\log Q(R)\ll Z`$ by Chebyshev. Call a cell bad at R if it is neither in an eligible target nor an excluded singleton. Let $`d_I`$ count its bad scales. Then

```math
                         \sum_I g_I d_I\ll V+\sum_R W.             \tag{18}
```

For an excluded cell of cost g, the losses from adjacent end pieces over all $`R`$ with $`\delta W\le g`$ are $`O(g)`$ by geometric growth. The excluded cell itself might lie outside the partition at many scales; it is not charged in $`d_I`$. It has length one and then $`R/g\le R/(\delta W)`$, which gives no positive reward below. Each source failing the medium bound spoils at most one target and pays for it by (12). The last term in (18) accounts for the ends of the run.

We detail the possible loss when the average density of a target is small. Write $`x_I=n_I/g_I`$. Choose an absolute $`C_6`$ so large that, for any complete target with $`R t/W\ge C_6`$, its bracket in (17) times W is at least

```math
             \tfrac14\sum_{I\ \mathrm{in\ target}}
                          g_I \log(1+R x_I).
```

This follows from concavity and its cost in $`[W,2W]`$. On the remaining eligible targets the sum **over all scales** of the displayed cell weights without $`1/4`$ is $`O(V)`$. Indeed, for each cell in such targets take the largest R so occurring. The sum of the weights for that cell is at most twice this R times its length. To sum the latter costs, take the small-average intervals in descending order of R, selecting each if disjoint from all already selected. Assign each unselected interval to an intersecting selected one with at least its R. In a selected interval of scale R, all assigned cells inside it charge at most $`2R t\ll W`$, using once per cell the interval of its largest scale. For assigned cells outside, at each smaller scale only the at most two intervals crossing the endpoints of the selected interval can contribute. Each costs at most a constant times its own W. These W's sum geometrically. The selected intervals are disjoint, proving the assertion.

Multiply (17) by R and sum. The positive terms are at most
$`C\sum_I g_I(1+h_I)+O(b e^{b/4})`$
by (14), since $`RZ/W=R^{-3}`$ and $`R\le b/128`$. The negative terms, in absolute value, are at least

```math
            c\sum_I g_I (h_I-C-Cd_I)_+^2 - C V .                   \tag{19}
```

In fact for large $`h_I`$ the first $`\lfloor h_I/(4\log2)\rfloor`$ low scales each have $`\log(1+R x_I)\ge h_I/2`$. They exist because $`h_I\le\log(1+b)`$; excluded singletons cannot occur in these scales. Lose at most $`d_I`$ of them, then use the small-average estimate. Finally $`C(1+h)-c(h-C'-C'd)_+^2\le C''(1+d)`$ for all nonnegative h and d. Apply (18) and $`\sum_R R\asymp b`$ to prove (16).

### 7. The high scales and the sparse stretches

In each ordinary run group cells from the beginning, stopping each time the cost reaches $`e^{b/2}`$. Keep a final shorter group too, if present. Call these groups packets. Their costs are at most $`2e^b`$, and their count is at most

```math
                  1+G_o e^{-b/2}+G_m e^{-b}.
```

A packet of cost V and length n is sparse if $`n<\gamma V/b`$, and dense otherwise. Fix $`\gamma>0`$ so small that $`C_1^n e^{-\beta_1 V/(2b)}\le e^{-\beta_1 V/(4b)}`$ on sparse packets, with (3). Write $`G_s,G_d`$ for the total ordinary costs in the two types.

On a sparse packet (3) bounds the mass by $`C_1 Q(t_0)e^{-\beta_1 V/(4b)}`$. On a dense packet use (16). Multiplying and allowing mass B on each marker proves

```math
       b\log P\le C_7 G_d-c_7 G_s+o_N(1)G_m+O(b e^{b/4}),           \tag{20}
```

enlarging $`C_7`$ and decreasing $`c_7`$ for sufficiently large b. None of the constants $`C_7,c_7`$ depend on N. It is important here that these packets contain no markers.

At a high scale, associate a run of consecutive markers to the next packet, keeping them in their original positions. Any trailing markers are counted separately. Group these extended packets, stopping when the **ordinary** cost reaches W; thus each complete interval has ordinary cost in $`[W,2W]`$. There may be a last incomplete one. Mark as ineligible any target without a complete preceding interval; also if it or its preceding interval has true cost exceeding $`W^3`$, or its preceding interval has $`y_R>\epsilon W`$. In all other cases §5 applies: a large letter, even a marker, can itself supply the test. If there is no large letter, use only the last two segments of the source described there. The number of intervals and extra end pieces is $`O(1+G_o/W)`$. As before take both parities of pairing and average. This gives (17) with $`V=G_o`$, with the extra term $`(\#\mathrm{markers})\log B`$ on the right, and with I now running over ordinary cells only.

The sum over high scales of the ordinary costs in ineligible targets, including incomplete intervals, is at most

```math
        C(G_o+Y)+o_N(1) G_m + C\sum_{R\ {\rm high}} W.              \tag{21}
```

Indeed apply (12) to the medium failures. At each scale the long intervals and their successors cost at most $`4(G_o+G_m)/W^2`$ in ordinary volume. Use the end allowance for the other intervals. In particular a large marker with few medium factors is not charged for its full log size by this estimate.

For each eligible target and $`R=2^{4+j}b`$, concavity as in §6 gives

```math
 W[\log(1+Rt/W)-C_4]_+
    \ \ge\ c(j+1)\sum_{\text{dense packets in target}} V - C W .
```

Indeed the packet averages satisfy $`\log(1+R n/V)\ge\log(1+2^{4+j}\gamma)`$ on dense packets. Summing over scales, the reward terms after multiplication by R therefore contribute at least

```math
       c N^2 G_d - C (N+1)(G_o+Y)
           - o_N(1)G_m - O_N\big(\exp(2Db)\big),                   \tag{22}
```

using (21); constants in the first two terms do not depend on N.

Now sum the tests for **the same P**. For each low scale use (17) on each ordinary run and pay $`\log B`$ on each marker. In (18) the extra end costs after summing over the runs are at most
$`C(1+G_m e^{-b})\sum_{\rm low} W`$.
The same factor for the run count applies to the end costs $`O(\sum RZ)`$. Use the high-scale version just proved on the entire word. Multiplying by R and adding gives, with $`D'=b^{-1}\sum_R R`$,

```math
 D' b\log P\le C_8(N+1)(G_o+Y)-c_8N^2 G_d
                +o_N(1)G_m + O_N\big(\exp(2Db)\big).               \tag{23}
```

In detail, the position bill for all scales is at most $`C\sum g_I(1+N+h_I)`$ by (14). Absorb the $`h_I`$'s against (19) and (18), as for (16). The high-scale reward is (22). The other terms $`RZ/W`$ are summable, and $`D'b(\#\mathrm{markers})\log B=o_N(1)G_m`$. This establishes (23) with absolute $`C_8,c_8`$.

Add $`C_9(N+1)`$ times (20) to (23), with $`C_9`$ large enough to pay for $`G_s`$, and **then fix N** large enough that the quadratic saving pays all linear costs on $`G_d`$. Division gives, for positive constants depending only on this choice,

```math
 b\log P\le -a_1G_o+C_{10}Y+o_N(1)G_m + O_N\big(\exp(2Db)\big).
                                                                    \tag{24}
```

The marker term Y has not yet been paid.

For $`m`$ of cost in $`(w,G_*]`$ let $`Y(m)`$ denote its contribution to Y. For fixed $`\lambda=1/(16 A_0 D)`$, and $`\beta=\beta_{20D}`$ small in (2),

```math
 \sum_{\substack{m\in\mathcal S\\w<g(m)\le G_*}}
          \frac{\exp(\beta g(m)/b+\lambda Y(m))}{m}\le 1             \tag{25}
```

for sufficiently large b. To see this, take the Euler product with exponent $`2\beta/b`$ and allow the extra exponent $`\lambda`$ at every prime with $`\log p\le 2A_0Db`$. This covers Y with multiplicity. Without the extra exponent use (2); the increase in the logarithm of the product is at most
$`O_N(\sum_{2\le l\le \exp(2A_0Db)} l^{-1+2\beta/b+\lambda})=O_N(e^{b/4})`$,
even summing over integers l. On the other hand $`2\log m-g(m)\ge w-2`$. The resulting factor $`e^{-\beta(w-2)/b}`$ proves (25).

Use (25) on markers and (16) on ordinary runs. It follows that

```math
 b\log P\le C_{11}G_o-\tfrac12\beta G_m-b\lambda Y+O(b e^{b/4}).
```

Take a sufficiently small fixed positive proportion of this inequality and the complementary proportion of (24). For sufficiently large b the Y coefficient is nonpositive, and both ordinary and marker costs have strictly negative coefficients. Summing over the records costs only $`\exp(O_N(b^2+G/b^8))`$, which is absorbed, decreasing the absolute constant in (11). This proves (11).

### 8. From words to primes

Here the cap $`G_*`$ is removed. We give the details because a cap on a single multiplier would not follow from a cap on its prime divisors. Fix N as above, increase $`b_*`$ if necessary and put $`K_i=2^i G_*/b`$. Choose $`a_0>0`$ sufficiently small in terms of (2) at $`20D`$ and (11). We construct nonincreasing $`a_i\ge a_0/2`$ such that

```math
        \sum_{\substack{p\in S\\G_*<\log p\le b K_i}}
                        p^{-1+a_i/b}
               \le (1-2^{-i})e^{-10E_*}.                          \tag{26}
```

The start is empty. The semigroup $`\mathcal M_i`$ on primes in S with $`\log p\le b K_i`$ has sum of $`m^{-1+a_i/b}`$ at most $`C B`$ by (2), (26) and Euler products. The mass at that tilt of letters of cost **above** $`G_*`$ is at most

```math
           C B\{e^{-10E_*}+e^{-\beta G_*/(2b)}\}
                                  \le e^{-8E_*}.                    \tag{27}
```

For a letter involving a prime beyond $`e^{G_*}`$ sum over one such divisor by (26); otherwise use (2) at the larger exponent, with $`a_0\le\beta`$.

A stretch of capped letters, reduced and admissible for prescribed starting units at all primes of logarithm at most $`10Db`$, has total tilted mass, **summed over all lengths**, at most

```math
             \sum_{G\ge0} e^{E_*-c_2 G/b+a_0 G/b}\le e^{2E_*},
```

by (11), taking $`a_0<c_2/2`$. Interleave arbitrary letters from (27), using only continuations with unit states. Since the stretch bound is uniform in the starting residues, the geometric sum gives total mass $`\le e^{3E_*}`$ with no cap at all.

For $`p\in S,\ bK_i<\log p\le2bK_i`$, descend repeatedly to the prime factor of the current prime minus one having logarithm $`>bK_i`$, as long as there is one. It is unique. At the terminal prime r we have $`r-1\in\mathcal M_i`$. In the reverse order the transformations are $`x\mapsto1+mx`$, $`m\ge2`$ in $`\mathcal M_i`$, since each multiplier is smaller than $`e^{bK_i}`$. The lower input r fixes all the test states. All intermediate states are genuine primes bigger than the multipliers, so each subword is reduced: a common divisor of its slope and constant would divide its prime output. All the required small-prime unit tests hold. The word and r determine p and
$`p^{-1+a_i/b}\le (r-1)^{-1+a_i/b} A^{-1+a_i/b}`$.
Consequently the entire new shell costs at most $`CB e^{3E_*}`$ at the old exponent. Set

```math
              a_{i+1}=a_i-(16E_*+2i+2)/K_i .
```

The shell now costs at most $`2^{-i-1}e^{-10E_*}`$; the total decrease is $`O(b E_*/G_*)<a_0/2`$, uniformly for b sufficiently large. This proves (26).

We obtain the first estimate in (1) at exponent $`a_0/(2b)`$ by monotone convergence and (2). For $`\log X\le G_*`$ the probability estimate was already noted after (2). Above this, counting with reciprocal weight on $`(X,2X]`$ costs a further factor $`O(B\log X)`$ at worst, by the elementary prime dyad estimate or the prime number theorem; this is absorbed by decreasing the exponent. Sum dyads down to $`\sqrt X`$ for the samples through X and bound the rest trivially. Since $`b/B\le b_*`$, this proves (1). $`\square`$

The argument uses the forward determinism only of **congruences** in the word estimates. The final passage uses actual primality, heredity, and the fact that the large child in one shell is unique. It asserts neither that admissible words lift to prime chains nor that a particular comparison function for the height of a prime has the correct leading constant.
