# The cost of short outputs at the last orders of independence

*内部研究稿。未经外部评审或形式化，不作优先性主张。*

输入有 $`m`$ 位，键一共有 $`n=2^m`$ 个。要求任选 $`k`$ 个不同的键，它们的输出都精确独立且均匀。每次抽出的函数可以单独设计电路，按支撑中最贵的一张电路计费。这里不要求共用一张带种子的电路。

当只输出一位，且 $`k=\lfloor n/m\rfloor`$ 时，把等长输出电路的其余导线丢掉，给出的上界是 $`O(k)`$。但这时需要的门数其实只有 $`\Theta(k\log m/m)`$。省下来的部分来自接线：预先算好一部公用的函数表，每个槽只要接一根线，就能选定表中的一个函数。难点是同一批槽要经得起全部带标记的奇偶检验。这里先用原始支撑统一控制投影的碰撞，再允许每层各自丢掉不同的标记。

短输出的新证明在最后一段阶数上是独立的。接上等长情形后，得到全部阶数及很宽的输出范围。末节说明输出极长时，为什么不能把每多一位都当成必须多花一个门。

## 1. Size and scope

Logs are to base two. Let $`s(m,b,k)`$ be the least possible maximum number of Boolean gates among the functions in the support of a law on maps $`\{0,1\}^m\to\{0,1\}^b`$ giving exactly independent uniform values on any $`k`$ distinct inputs. Gates have fan-in at most two; wires, constants and fan-out are free. In particular outputs may be repeated without cost. There is no charge for sampling the circuit. No uniformity of the weights on the support is required.

Set

```math
n=2^m,\qquad t=\log(n/k),\qquad
 D=\sum_{j=0}^{\lfloor k/2\rfloor}\binom nj,\qquad
 F(m,b,k)=m+b+\frac{k(b+t)}{\log(2+m+b+k)} .
```

**Theorem 1.** For every $`m\ge1,\ 2\le k\le n,\ 1\le b\le D`$,

```math
s(m,b,k)=\Theta(F(m,b,k)).                    \tag{1}
```

In particular this covers all output lengths $`1\le b\le m`$, including scalar output all the way to the full truth table. The constants are absolute.

**Theorem 2.** The following estimates allow *every* output length $`b\ge1`$.

* For each fixed $`k\ge2`$, $`s(m,b,k)=\Theta_k(m+\min(b,D))`$.
* For $`k\ge(1/2+\epsilon)n`$, $`0<\epsilon<1/2`$ fixed,

```math
s(m,b,k)=\Theta_\epsilon(F(m,\min(b,2^n),k)).         \tag{2}
```

The general case beyond $`D`$ is not asserted in (1).

The only earlier manuscript needed is [L, *Linear size through logarithmic independence*](linear-size-through-logarithmic-independence.md), Theorem 1, in the reduction below. In particular §§2–4 give a separate elementary proof of (1) in the range

```math
k\ge 2^{.95m},\qquad 1\le b\le m.             \tag{3}
```

The decimal exponents just keep the costs of the auxiliary circuits well apart. For bounded $`m`$, the claims in bounded ranges of $`b`$ follow by truth tables and the impossibility of zero cost: projection and constant wires alone cannot give the value one at the all-zero input and zero at the all-one input on the same output bit.

Here is the reduction for the upper bound in (1). If $`b\ge m`$, pad the input with zeroes to length $`b`$ and use [L] at length $`b`$, at cost $`O(b+bk/\log(2+b+k))`$. If $`b\le m`$ and $`k<2^{.95m}`$, project the output of [L] at length $`m`$. Since $`t>.05m`$, this costs $`O(F)`$ as well. Neither of these upper bounds requires $`b\le D`$.

## 2. Three costs that cannot be avoided

First, any specified output bit changes with probability $`1/2`$ on the pair consisting of zero and each of the $`m`$ singletons. Some circuit therefore has an output depending on at least $`m/2`$ inputs. Its cost is at least $`m/2-1`$, giving $`\Omega(m)`$ with the observation for bounded lengths.

Second, regard an output bit as a length-$`n`$ column, indexed by keys. The bitwise difference of two distinct output positions is itself uniform on any $`k`$ keys. For this difference column $`Z`$, sum the signs

```math
(-1)^{\sum_{x\in I}Z(x)},\qquad |I|\le\lfloor k/2\rfloor.
```

The expected square of the sum is $`D`$, by orthogonality, while its square on column equality is $`D^2`$. Hence the expected number of equal unordered column pairs is at most $`b(b-1)/(2D)`$. For $`b\le D`$ some circuit has at least $`b/2`$ distinct columns, and a circuit with $`s`$ gates can give at most $`m+2+s`$. Together with the first bound this gives $`s(m,b,k)\gg m+b`$.

Third, the support has size at least $`2^{kb}`$ by looking at just $`k`$ keys. It also has size at least $`D`$, by taking the same orthogonal functions as above on a single output column. With $`r=\lfloor k/2\rfloor`$,

```math
\log D\ge r\log(n/r)\ge k(t+1)/3 .
```

Thus the log support size is $`\Omega(k(b+t))`$. A topological list of $`s\le k(m+b)`$ gates, including the choice of output wires, costs $`O((s+b+m)\log(2+m+b+k))`$ bits. Larger $`s`$ already suffices for the lower bound. This proves the lower bound of (1); this last counting argument by itself does not charge for a large number of repeated outputs.

## 3. Projections that see a marked support

Assume (3) and take $`m`$ sufficiently large throughout §§3–4. Put

```math
A=k(b+t),\quad d=2^{\lfloor m/5\rfloor},\quad R=2^r,
 \qquad r=\left\lceil\log\frac{10^4 A}{m d}\right\rceil,\qquad q=m-r .
```

Then $`10^4 A/m\le dR\le 2\cdot10^4 A/m`$ and

```math
.74m\le r\le .81m,\qquad .19m\le q\le .26m.         \tag{4}
```

Indeed $`2^{.95m}\le A\le 2m\,2^m`$. Use the decomposition $`x=(u,z)\in\mathbb F_2^r\times\mathbb F_2^q`$.

**Lemma 3.** There are linear maps $`h_i(u,z)=u+L_i z`$, $`1\le i\le d`$, and vectors $`v_i\in\mathbb F_2^b`$ as follows. For every family of masks $`a_x\in\mathbb F_2^b`$ with

```math
T=\{x:a_x\ne0\},\qquad w=|T|\ge 2^{.90m},
```

the number of pairs $`(i,y)`$ for which some $`x`$ satisfies $`h_i(x)=y,\ a_x\cdot v_i=1`$ is at least $`dR/18`$.

*Proof.* Choose maps so that every nonzero binary frequency on the keys belongs to the row spaces of at most a fraction $`2^{-.12m}`$ of the maps. To see existence, take the matrices $`L_i`$ uniformly and independently. A nonzero frequency $`(\alpha,\psi)`$ with $`\alpha=0`$ never belongs; otherwise membership means $`L_i^{\mathsf T}\alpha=\psi`$, of probability $`2^{-q}`$. With $`j=\lceil d\,2^{-.12m}\rceil`$, the probability of $`j`$ or more memberships is at most

```math
\binom dj 2^{-qj}\le(e\,2^{.12m-q})^j .
```

By (4) the union bound over all frequencies is less than one. Also choose vectors $`v_i`$ so each nonzero $`b`$-bit vector pairs to one with at least a third of them; independent uniform choices work by the binomial tail bound and $`2^b\le2^m`$.

Take $`X`$ uniform on $`T`$ and write $`P_i(y)=\Pr(h_i(X)=y)`$. For a probability law $`\mu`$ on binary vectors put $`\widehat\mu(\xi)=\mathbb E_\mu(-1)^{\xi\cdot X}`$. Parseval and full row rank give

```math
\frac1d\sum_i R\sum_y P_i(y)^2
 =1+\frac1d\sum_i\sum_{0\ne\xi\in{\rm row}(h_i)}
                       |\widehat{\mathcal L(X)}(\xi)|^2
 \le 1+2^{-.12m}n/w\le2.                                             \tag{5}
```

Let $`B_i=h_i(\{x:a_x\cdot v_i=1\})`$. Averaging first over $`X`$ and then the vectors gives $`\sum_i P_i(B_i)\ge d/3`$. Hence

```math
d^2/9\le\left(\sum_i |B_i|\right)\sum_{i,y}P_i(y)^2 .
```

This proves the lemma. In particular the projection estimate in (5) was applied to the same set $`T`$ for all layers, not to a different set of surviving keys at each layer. $`\square`$

## 4. A common library and the exact law

Fix a list of $`2^{\lfloor m/2\rfloor}`$ Boolean functions $`G_j(z)`$ of the $`q`$ suffix bits such that on every nonempty subset $`U\subseteq\mathbb F_2^q`$

```math
\left|\mathbb E_j(-1)^{\sum_{z\in U}G_j(z)}\right|
                       \le2^{-.05m},                               \tag{6}
```

with $`j`$ uniform on the list. For independent uniform truth tables the signs for a fixed nonempty $`U`$ are independent fair signs. The failure probability for that $`U`$ is at most $`2\exp(-c 2^{.4m})`$ by the bounded independent tail bound. Even the union over $`2^{2^q}`$ subsets works by (4). Evaluate the entire list once from $`z`$ by ordinary truth tables, using $`O(m\,2^{m/2+q})=o(A/m)`$ gates.

Choose independent uniform indices $`J_{i,y}`$ for all $`dR`$ pairs and use the random function

```math
f(x)=\sum_{i=1}^d v_i G_{J_{i,h_i(x)}}(z).          \tag{7}
```

For each layer, the $`R`$ leaves of a binary selector are wires to the designated members of the library. At each internal node a selector of two bits using one address bit costs a constant number of gates. Thus one layer costs $`O(m^2+R+b)`$ gates including the address and adding its contribution to the output. The indices are choices of wires in a sampled circuit; (7) does not compute a multiplexer with a random index supplied as an input. The total gate cost is $`O(A/m)`$.

Write $`\chi_a(f)=(-1)^{\sum_x a_x\cdot f(x)}`$. For the masks of Lemma 3, at least $`dR/18`$ indices are each tested on a nonempty set of **distinct** suffixes: $`h_i(x)`$ and $`z`$ together determine $`x`$. Independence of the choices and (6) give

```math
|\mathbb E\chi_a(f)|\le 2^{-.05m\,dR/18}\le2^{-10A}.         \tag{8}
```

Add to (7), independently, a uniform polynomial of degree less than $`\lceil 2^{.90m}\rceil`$ over the field with $`2^m`$ elements, evaluated at the key in a binary basis and projected onto $`b`$ coordinates. Such a field can be taken as the roots of $`X^{2^m}-X`$ in its splitting field: the roots are distinct and closed under field operations. By interpolation any list of at most the indicated number of evaluations is independent uniform. Binary basis multiplication costs $`O(m^3)`$ gates even by direct expansion, so Horner evaluation is $`o(A/m)`$. Denote the resulting law by $`\nu`$. Its biases for nonzero masks of smaller support are zero, and adding an independent function does not worsen (8).

For completeness, the last change is of probability weights alone. Let $`\mathcal M`$ consist of all masks of support at most $`k`$, including zero. Then

```math
|\mathcal M|\le 2^{bk}(en/k)^k\le2^{3A}.
```

Indeed use $`(1+k/n)^n\le e^k`$ in the binomial sum. The Gram matrix

```math
H_{a,c}=\mathbb E_\nu\chi_{a+c},\qquad a,c\in\mathcal M
```

has ones on the diagonal, and (8) or zero off the diagonal. Its difference from the identity has maximum absolute column sum less than $`1/4`$. Consequently $`\gamma=H^{-1}e_0`$ satisfies $`\|\gamma-e_0\|_1<1/2`$ by the geometric series. Weight $`\nu`$ by $`\sum_a\gamma_a\chi_a`$; the weight is strictly positive, integrates to one, and every nonzero mask in $`\mathcal M`$ has expectation zero under the new law. Binary Fourier inversion on any $`k`$ outputs gives the desired exact independence. We have paid $`O(A/m)`$, which proves the remaining upper bound in (1) since $`\log(2+m+b+k)\asymp m`$ in (3). $`\square`$

## 5. Very long outputs

We prove Theorem 2. For fixed $`k`$, put $`r=\lfloor k/2\rfloor`$, and use the binary features

```math
(1,x,x^3,\ldots,x^{2r-1})
```

where each field coordinate uses $`m`$ bits. Any at most $`k`$ distinct feature columns are independent over the binary field. Indeed a nonempty dependence must have even size $`a\le 2r`$ by the first coordinate. Vanishing of the odd power sums and squaring give all vanishing power sums of degrees 1 to $`a-1`$; degree zero also vanishes. This contradicts Vandermonde invertibility.

A uniform binary linear form on the features thus gives the requisite scalar law. All $`2^{1+rm}`$ possible forms can be computed together: with each new feature bit, add it to each old form to obtain the new half of the list. The resulting cost, including feature evaluation, is $`O_k(D)`$, since $`D\asymp_k n^r`$. To produce any $`b`$ outputs sample the forms independently and connect their wires. For $`b>D`$ a matching lower bound follows by projection onto $`D`$ outputs. For $`b\le D`$ use (1), noting $`k`$ is fixed.

Now suppose $`k\ge(1/2+\epsilon)n`$. On a sampled function let $`\mu`$ be the empirical probability measure of its $`b`$ columns in the binary cube of dimension $`n`$. For every nonempty mask of weight at most $`k`$,

```math
\mathbb E|\widehat\mu(a)|^2=1/b,                \tag{9}
```

since different output bits give independent fair signs on these tests. The expectation here is over the sampled function. On the other hand, pointwise for every function,

```math
0\le \frac{2^n}n\sum_z\sum_{j=1}^n\mu(z)\mu(z+e_j)
          =\sum_a (1-2|a|/n)|\widehat\mu(a)|^2.                      \tag{10}
```

This is Parseval after averaging a single bit flip. Above weight $`k`$ the multiplier is at most $`-2\epsilon`$; hence the sum of squares there is at most $`1/(2\epsilon)`$ times the sum through weight $`k`$. By (9) and Parseval again,

```math
\mathbb E\sum_z\mu(z)^2
          \le (1+1/(2\epsilon))(2^{-n}+1/b).
```

Some member therefore has $`\gg_\epsilon\min(b,2^n)`$ distinct columns. Apply the gate and counting arguments of §2 at output length $`\min(b,2^n)`$, projecting first if necessary. This proves the lower bound of (2).

The upper bound through $`b=2^n`$ already follows from the reduction in §1 and the construction in §§3–4, which have no restriction $`b\le D`$. For $`b>2^n`$ compute all Boolean functions on the keys in $`O(2^n)`$ gates: compute all singleton indicators, then all their binary sums by the same doubling construction. Each output can independently pick a uniform function by its wire. This proves (2). $`\square`$

In particular neither the count of possible circuits nor the per-function cost here should be read as a bound for a common evaluation circuit with the choice of function supplied at run time.
