# Finite p-groups violating the Ingleton inequality
## A single displaced coordinate in a wreath product

*Research draft. Proposed proof; not externally reviewed or formally verified. No priority or minimality claim. All constructions and counts below are self-contained.*

> **导读**　Craven 问：能违反 Ingleton 不等式的有限群，可不可以是奇数阶？可不可以是幂零群？同一个例子就能回答这两个问题。取 27 份最简单的三阶上单位三角矩阵群（系数模三），再让一个循环群轮换这 27 格。四个子群里有两个只在第零格被改了一下。这个改动让三项两两交集保留所有轮换，而另三项只容许原地不动。最后五项乘积的比是 $`27/9=3`$，超过了允许的 $`1`$。计算不需要列出这个大群。
>
> 第 2 节已经完成证明。第 3 节是可以直接运行的独立计数。第 4 节把同一个想法推广到任意一对乘积不可交换的子群；第 5 节把三元例子从 $`3^{84}`$ 阶缩至 $`3^{59}`$ 阶，并算出后一个群的幂零类为七。第 6 节另用一次双计数，证明第一个或第二个子群若是阿贝尔群，就绝不可能违反不等式。

### 1. Statement and context

For four subgroups $`H_1,H_2,H_3,H_4`$ of a finite group $`G`$, write $`H_S=\bigcap_{i\in S}H_i`$, abbreviating $`H_{\{i,j\}}`$ as $`H_{ij}`$, etc. The group Ingleton inequality requires
$$
 r=\frac{|H_{12}|\,|H_{13}|\,|H_{14}|\,|H_{23}|\,|H_{24}|}
         {|H_1|\,|H_2|\,|H_{34}|\,|H_{123}|\,|H_{124}|}\le1.    \tag{1}
$$
Indeed $`X_i=gH_i`$ for a uniform group element $`g`$ has $`H(X_S)=\log[G:H_S]`$. The information inequality
$$
 I(X_1;X_2\mid X_3)+I(X_1;X_2\mid X_4)+I(X_3;X_4)-I(X_1;X_2)\ge0
$$
then has left side $`-\log r`$. We use $`r`$ as the product ratio, not a normalized log score.

[Craven, *The Ingleton inequality holds for metacyclic groups and fails for supersoluble groups*](https://doi.org/10.1007/s00013-026-02308-0), Question 1.5 and Question 5.2(i)–(ii), asks about violators of odd order and nilpotent violators; see also the [preprint, p. 12](https://arxiv.org/pdf/2505.22565#page=12). The closing list of the published paper also asks in (iv) whether all pair intersections can have odd order. The following construction gives affirmative answers to these three existence questions. Independently, Proposition 4 in §6 gives a negative answer to the remaining item (iii) on abelian $`H_1`$. Thus the four answers, in order, are **yes, yes, no, yes**. The result of [Paajanen, Corollary 2.13](https://arxiv.org/pdf/1308.2069#page=8) excluding $`p`$-groups of nilpotency class less than $`p`$ is consistent with these examples.

**Theorem 1.** For every prime $`p`$ and integer $`m\ge2`$, the regular wreath product
$$
                         \mathrm{UT}_3(\mathbb F_p)\wr C_m
$$
has four subgroups generating it jointly with $`r=m/p^2`$. In particular, taking $`m=p^3`$ gives a $`p`$-group of order $`p^{3p^3+3}`$ with ratio $`p`$. For fixed $`p`$ the ratios from such $`p`$-groups are unbounded as $`m`$ runs over powers of $`p`$.

The special choice $`p=3,\ m=27`$ gives order $`3^{84}`$ and ratio $`3`$. All subgroup orders are odd. Trivial intersections have odd order one; if nontrivial pair intersections are desired, take the direct product with $`C_3`$, adjoining that same factor to all four subgroups. This does not change (1).

### 2. The construction and all ten counts

Write an upper unitriangular matrix as $`(x,y,z)`$ with entries in positions $`(1,2),(2,3),(1,3)`$ respectively. Thus in $`K=\mathrm{UT}_3(\mathbb F_p)`$ we have
$$
       (x,y,z)(x',y',z')=(x+x',y+y',z+z'+xy').
$$
Let $`a=(1,0,0),\ b=(0,1,0)`$ and $`A=\langle a\rangle,\ B=\langle b\rangle`$. Put $`T=C_m=\mathbb Z/m\mathbb Z`$ and index the $`m`$ base coordinates by $`T`$. The shift is $`(k f)_i=f_{i-k}`$, so in $`G=K^T\rtimes T`$
$$
                    (f,k)(g,l)=((f_i g_{i-k})_i,k+l).
$$
Write $`u,v`$ for base words equal to the identity except at zero, where they are $`a,b`$ respectively. Take
$$
  H_1=A^T\rtimes T,\qquad H_2=B^T\rtimes T,\qquad
  H_3=uH_2u^{-1},\qquad H_4=vH_1v^{-1}.                           \tag{2}
$$
The first two generate $`G`$ since $`a,b`$ generate $`K`$ (the commutator supplies the third entry). Each subgroup has order $`mp^m`$.

At a fixed shift $`k`$, set $`\delta_i=1[i=0]`$, $`\eta_i=1[i=k]`$, $`d_i=\delta_i-\eta_i`$, as field elements. The allowed entries of the base word in coordinate $`i`$ are
$$
\begin{array}{c|c}
 H_1&(x_i,0,0)\\
 H_2&(0,y_i,0)\\
 H_3&(d_i,y_i,\delta_i y_i)\\
 H_4&(x_i,d_i,-\eta_i x_i).
\end{array}                                                       \tag{3}
$$
In every row each free coordinate ranges independently over $`\mathbb F_p`$. For example the third entry in the table is obtained by multiplying $`a^{\delta_i}(0,y_i,0)a^{-\eta_i}`$. The last row uses $`b^{\delta_i}(x_i,0,0)b^{-\eta_i}`$. The right conjugating word is shifted, which is why $`\eta_i`$ need not equal $`\delta_i`$.

* For $`H_{12}`$ there is one word per shift, the identity word. For $`H_{13}`$ there is again one, obtained by taking $`y_i=0`$ in the third row, and for $`H_{24}`$ one, by taking $`x_i=0`$ in the fourth row. Thus all three orders are $`m`$.
* For $`H_{14}`$ the second component forces $`d_i=0`$ everywhere, hence $`k=0`$. Now the third component forces $`x_0=0`$, with every other $`x_i`$ free. Similarly for $`H_{23}`$ only $`k=0`$ is allowed, and $`y_0=0`$. These two orders are $`p^{m-1}`$.
* For $`H_{34}`$ equality of the first two components requires $`x_i=y_i=d_i`$. At a nonzero shift the third components at $`i=0`$ would then be $`1`$ and $`0`$. At the zero shift only the identity word works. Thus $`|H_{34}|=1`$.
* The pure shifts $`H_{12}`$ can be in $`H_3`$ or $`H_4`$ only at $`k=0`$. Hence $`|H_{123}|=|H_{124}|=1`$.

Consequently
$$
             r=\frac{m^3 p^{2m-2}}{m^2p^{2m}}=\frac{m}{p^2}.
                                                                    \tag{4}
$$
This proves Theorem 1, including the $`p`$-group assertion since $`|G|=p^{3m}m`$ and finite $`p`$-groups are nilpotent. The count also works in characteristic two.

For $`p=3,\ m=27`$, the five factors upstairs in order are $`3^3,3^3,3^{26},3^{26},3^3`$, and downstairs $`3^{30},3^{30},1,1,1`$. The comparison is $`3^{61}>3^{60}`$. Neither $`H_1`$ nor $`H_2`$ is abelian: a nontrivial shift moves a word supported at zero.

### 3. Independent finite check

Here is a check directly from cosets, not using the four formulas in (3). In a given shift an entry $`g_i`$ stabilizes the system of left cosets $`c_i U`$ precisely when $`g_i c_{i-k}\in c_i U`$. In (2), $`U`$ is one of the two axes and $`c`$ is an identity word or a one-coordinate word. All local choices are independent once the shift is fixed, so the program sums products of local counts, using only the elementary multiplication table.

```python
from itertools import product
from math import prod
def check(p,m):
 K=list(product(range(p),repeat=3))
 def mul(g,h):
  x,y,z=g; a,b,c=h
  return ( (x+a)%p,(y+b)%p,(z+c+x*b)%p )
 identity=(0,0,0)
 A=[(a,0,0) for a in range(p)]
 B=[(0,b,0) for b in range(p)]
 a=A[1]; b=B[1]
 subsets=('1','2','12','13','14','23','24','34','123','124')
 def slice_num(s,k,i):
  # tuple(g_i,k) on a left translate. Stabilizes cU iff g_i c_{i-k} in c_i U.
  active=[(A,identity),(B,identity),(B,a),(A,b)]
  def compatible(j,g):
   S,c=active[j-1]
   old=c if i==k else identity
   new=c if i==0 else identity
   return mul(g,old) in {mul(new,t) for t in S}
  return sum(all(compatible(int(j),g) for j in s) for g in K)
 W={s:sum(prod(slice_num(s,k,i) for i in range(m)) for k in range(m)) for s in subsets}
 print(p,m,W)
 assert list(W.values())==[m*p**m,m*p**m,m,m,p**(m-1),p**(m-1),m,1,1,1]
 L=prod(W[t] for t in ('12','13','14','23','24'))
 R=prod(W[t] for t in ('1','2','34','123','124'))
 assert L*p*p==R*m
 print('numerator, denominator, ratio:',L,R,L/R)
check(3,27)
check(2,8)

```

The two exact integer comparisons returned are
$$
\begin{aligned}
127173474825648610542883299603&>42391158275216203514294433201,\\
8388608&>4194304.
\end{aligned}
$$
No floating-point operation is needed for the assertions.

### 4. What makes the displacement work?

The obstruction at the zeroth coordinate has nothing special to do with matrices.

**Proposition 2.** Let $`A,B`$ be subgroups of a finite group $`K`$ with $`AB\ne BA`$ as sets. Choose $`a\in A,b\in B`$ such that $`a^{-1}b\notin BA`$. Such a choice exists since $`|AB|=|BA|`$. Write $`r_0`$ for the ratio (1) of the ordered four subgroups
$$
              A,\quad B,\quad aBa^{-1},\quad bAb^{-1}
$$
in $`K`$. Then (2) in $`K\wr C_m`$ gives $`r=m r_0`$ for every $`m\ge2`$. The four subgroups generate if $`A,B`$ generate $`K`$.

*Proof.* Use the same two one-coordinate words. At shift zero the orders multiply coordinatewise. The zeroth coordinate contributes $`r_0`$ and each other coordinate contributes the ratio of $`(A,B,B,A)`$, which is one. For a nonzero shift $`k`$ put $`c=|A\cap B|`$. Each of $`H_{12},H_{13},H_{24}`$ has $`c^m`$ choices at shift $`k`$, the same as at shift zero. For instance $`H_{13}`$ has choices $`a(A\cap B)`$ at zero, $`(A\cap B)a^{-1}`$ at $`k`$, and $`A\cap B`$ everywhere else. Similarly $`H_{24}`$ uses $`b(A\cap B)`$ and $`(A\cap B)b^{-1}`$. Each of the single subgroups has the same count at every shift as at zero.

On the other hand $`aB\cap bA=\varnothing`$, and $`a\notin B`$, $`b\notin A`$. The first fact rules out $`H_{34}`$ at nonzero shift. The second and third rule out $`H_{23},H_{14}`$ and therefore both triple intersections there. Thus the numerator gets three factors of $`m`$ and the denominator two. Generation follows coordinatewise. $`\square`$

### 5. A smaller group of controlled nilpotency class

**Proposition 3.** There is a group of order $`p^{2p^3+5}`$ and nilpotency class $`3p-2`$ with four subgroups generating it jointly and giving ratio $`p`$. In particular the group has order $`3^{59}`$ and class seven for $`p=3`$, or order $`2^{21}`$ and class four for $`p=2`$.

*Proof.* Replace the cyclic shifts by translations of $`W=\mathbb F_p^3`$, still of size $`m=p^3`$. In $`R=\mathbb F_p[W]`$ write $`e_i`$ for its basis element at $`i\in W`$ and put
$$
J=\{x\in R:\textstyle\sum_i x_i=0\},\qquad
Z=\mathbb F_p\oplus W,\qquad v_i=(1,i),\qquad
\beta(x,y)=\sum_i x_i y_i v_i.
$$
Let $`N=J\times J\times Z`$ with multiplication
$$
 (x,y,z)(x',y',z')=(x+x',y+y',z+z'+\beta(x,y')).
$$
This is a group by bilinearity, with inverse $`(-x,-y,-z+\beta(x,y))`$. Translation by $`k`$ acts on the two copies of $`J`$ by $`e_i\mapsto e_{i+k}`$ and on $`Z`$ by $`(c,w)\mapsto(c,w+ck)`$. Since $`v_i`$ is carried to $`v_{i+k}`$, this action respects the group law. Set $`G=N\rtimes W`$. Its order is $`p^{2(m-1)+4+3}`$. For odd $`p`$ the group $`N`$ has exponent $`p`$ by the usual power formula with central term $`\binom p2\beta(x,y)`$, so the exponent of $`G`$ divides $`p^2`$.

Take $`H_1,H_2`$ to be the first and second $`J`$-axes respectively, each extended by all translations. Use the same construction with $`R`$ in place of $`J`$ as an ambient group for two conjugations: conjugate $`H_2`$ by $`(e_0,0,0)`$ to get $`H_3`$, and $`H_1`$ by $`(0,e_0,0)`$ to get $`H_4`$. At translation $`k`$ the base components are
$$
\begin{array}{c|c}
 H_1&(x,0,0)\\
 H_2&(0,y,0)\\
 H_3&(e_0-e_k,y,y_0 v_0)\\
 H_4&(x,e_0-e_k,-x_k v_k),
\end{array}\qquad x,y\in J.                                      \tag{5}
$$
These identities follow directly by multiplying the three factors. As $`e_0-e_k\in J`$, the conjugated subgroups really lie in $`G`$. Moreover $`H_1,H_2`$ generate $`G`$: for any three distinct indices $`i,j,l`$ the commutator of the two axes on $`e_i-e_j`$ and $`e_i-e_l`$ supplies $`v_i`$, and the $`v_i`$ span $`Z`$.

In $`H_{34}`$ a nonzero shift would require $`x=y=e_0-e_k`$ and hence $`v_0=v_k`$, impossible. At shift zero $`H_{34}`$ is trivial. The three intersections $`H_{12},H_{13},H_{24}`$ still have one element per shift. Both triples are trivial. The intersections $`H_{14},H_{23}`$ allow only shift zero and impose one further independent scalar constraint ($`x_0=0`$ or $`y_0=0`$) on $`J`$, so their orders are $`p^{m-2}`$. The single orders are $`mp^{m-1}`$. This gives $`r=m/p^2=p`$.

It remains to check the class. Put $`D=3(p-1)`$. In coordinates for a basis $`b_1,b_2,b_3`$ of $`W`$, the ring $`R`$ is the truncated polynomial ring on $`t_j=e_{b_j}-1`$ with relations $`t_j^p=0`$: the map is onto, and the two dimensions are $`p^3`$. Here $`J=(t_1,t_2,t_3)`$, so $`J^{D+1}=0`$, and $`J^D`$ is spanned by the constant word $`\mathbf1=\sum_i e_i`$ (it is nonzero and annihilated by $`J`$, hence translation-invariant).

Modulo $`Z`$, the $`s`$th lower central term $`\gamma_s(G)`$, starting with $`\gamma_1(G)=G`$, has image $`J^s\times J^s`$ for every $`s\ge2`$. Indeed the base is now abelian, so the first commutators take the two augmentation ideals to their products with $`J`$, and further commutators repeat this multiplication. Thus each element of $`\gamma_D(G)`$ has zero shift and its first two components are constant. Commuting it with the base has central component in $`0\oplus W`$, since the scalar component of $`\beta(\mathbf1,y)`$ or $`\beta(x,\mathbf1)`$ vanishes for $`x,y\in J`$. Commuting it with translations also takes values there by the shear on $`Z`$. Hence $`\gamma_{D+1}(G)\subseteq 0\oplus W`$, which is central in $`G`$. This inclusion is nontrivial: choose an element of $`\gamma_D(G)`$ lifting $`(\mathbf1,0)`$ and commute it with the second axis at $`e_i-e_0`$, $`i\ne0`$. The resulting central element is $`v_i-v_0`$ up to sign. This proves the class assertion. $`\square`$

### 6. Why the first subgroup cannot be abelian

This is a separate counting argument, valid in every finite group. It strengthens the cyclic exclusion in [Craven, Corollary 2.8](https://doi.org/10.1007/s00013-026-02308-0) (numbering of the published article). Two subgroups *permute* if their set products in the two orders coincide, equivalently if their product is a subgroup.

**Proposition 4.** If (1) fails, then no two of $`H_{12},H_{13},H_{14}`$ permute, and no two of $`H_{12},H_{23},H_{24}`$ permute. In particular neither $`H_1`$ nor $`H_2`$ can be abelian.

*Proof.* Write
$$
\begin{aligned}
 A&=H_1,\quad B=H_2,\quad C=H_3,\quad D=H_4,\\
 R&=A\cap B,\quad X=A\cap C,\quad Y=A\cap D,\quad
 S=B\cap C,\quad T=B\cap D.
\end{aligned}
$$
Let $`N`$ count the pairs $`(x,y)\in X\times Y`$ with $`xy\in R`$. Equivalently $`N`$ counts triples $`(u,x,y)\in R\times X\times Y`$ with $`uxy=1`$. Thus $`N`$ is symmetric in the three subgroups: cycle the factors, or invert them and reverse their order.

If any two permute, we may therefore compute $`N`$ with those two in the last positions. For example, if $`XY`$ is a subgroup, every member of $`XY`$ has exactly $`|X\cap Y|`$ representations, and
$$
 N=|R\cap XY|\,|X\cap Y|
   =\frac{|R|\,|X|\,|Y|}{|R(XY)|}
   \ge\frac{|R|\,|X|\,|Y|}{|A|}.                                \tag{6}
$$
Only the inclusion $`R(XY)\subseteq A`$ is needed in the last step; $`R(XY)`$ need not be a subgroup. By symmetry the same lower bound holds if either other pair permutes.

Return to the original ordering. For every counted pair take all $`s\in S`$ and $`t\in T`$, and map
$$
                 (s,x,y,t)\longmapsto(sx,yt)\in C\times D .
$$
The product of the two output entries belongs to $`B`$, since $`xy\in R`$. There are at most $`|B|\,|C\cap D|`$ possible outputs: fix the product in $`B`$ and count its representations in $`C D`$. Each output has at most $`|S\cap X|\,|Y\cap T|`$ preimages by separately factoring its two entries. Hence
$$
 N\,|S|\,|T|\le |B|\,|C\cap D|\,|S\cap X|\,|Y\cap T|.              \tag{7}
$$
Combining (6) and (7) is exactly (1). Interchanging $`H_1,H_2`$ gives the other assertion. $`\square`$

The necessary condition concerns products *inside* each of the two distinguished subgroups. It is distinct in formulation from requiring $`H_1 H_2`$ not to be a subgroup. In fact (7), which needed no permutability, gives the quantitative bound
$$
 r\le \frac{|R|\,|X|\,|Y|}{|A|\,N}
$$
and its counterpart for $`B`$. Thus a violation needs fewer solutions of $`uxy=1`$ than the uniform ambient count in each of the two distinguished subgroups.
