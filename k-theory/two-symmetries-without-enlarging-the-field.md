# Two symmetries without enlarging the field: a sharp first obstruction

> **导读**　底域不动，只允许对一个有限局部环做可逆换元。要从环上的形式群点读回截断加法律，能不能少看几个换元？取 $n\ge2$ 个变量，在总次数不超过 $q^n-q^{n-1}$ 的范围内，两个换元恰好够用，一个一定不够。再多留一阶，连全部换元一起看也会多出原本不存在的同态。
>
> 这里精确判定的是**第一次失去全忠实性**，不声称之后每一阶都失败，也不把额外自同构误作两个不同对象。这是一份未经同行评议的研究稿。

## 1. A fully faithful test over the given field

Fix $k=\mathbf F_q$, of characteristic $p$. For $n\ge2,\ N\ge1$ put

```math
R=k[x_1,\ldots,x_n]/(x_1,\ldots,x_n)^{N+1},
 \quad I=(x_1,\ldots,x_n),\quad D=q^{n-1}(q-1).
```

For a commutative formal Lie group $G/k$ of finite dimension, let $G[I]$ be its group of points in the nilpotent ideal. In coordinates these are tuples of elements of $I$, with addition given by the formal law. The order-$N$ bud is the law through total degree $N$. Maps of buds are pointed series through that same degree preserving the law. The arguments also make sense for laws satisfying the group axioms only to this order.

**Theorem.** For every $1\le N\le D$ there are two explicit $k$-algebra automorphisms $A,B$ of $R$, independent of the formal groups, such that evaluation gives a bijection

```math
\operatorname{Hom}_k(\operatorname{bud}_N G,\operatorname{bud}_N G')
   \ \longrightarrow\
 \operatorname{Hom}_{A,B}(G[I],G'[I]).                       \tag{1}
```

On the right we only require homomorphisms of abelian groups intertwining the two indicated operators. A single automorphism never suffices uniformly, even in dimension one. At $N=D+1$ the right side can be strictly too large **even with all automorphisms** and even if we ask only about isomorphisms from the additive group to itself.

There is also a version for every $N$, with no numerical restriction: take all automorphisms, and mark the subgroup of points with coordinates in $x_1 k[x_1]$. Require homomorphisms to respect this one subgroup. Then (1) again holds. The subgroup is intrinsic to the embedded axis algebra, since pointed coordinate changes preserve it. Except when $(n,q)=(2,2)$ the same two automorphisms below suffice in this version too.

The proof will be elementary. Two facts explain the choice of ring. Regular parameters (elements with nonzero linear part) form a single orbit, so the image of one parameter controls many points. The first invariant that can involve the transverse variables has degree $D$. At this degree additivity still eliminates it.

## 2. Recovering all substitutions from regular parameters

Write $x=x_1,\ y=x_2$. Suppose that a subgroup $\Gamma$ of the automorphism group is transitive on regular parameters, and that
$\Phi:G[I]\to G'[I]$ is additive and $\Gamma$-equivariant.

Choose coordinates of $G$ in which a tuple $(a_1,\ldots,a_g)$ is the formal sum of its axis curves $u_i(a_i)$. Such coordinates result by taking the sum of the original axes as a change of parameters: its linear part is the identity. Use any coordinates for $G'$. If $\Phi u_i(x)=v_i(x)$ lies on the axis algebra for every $i$, transitivity gives

```math
\Phi u_i(t)=v_i(t)
                     \qquad(t\text{ regular}).
```

Define the pointed series $h(\mathbf a)=\sum_i v_i(a_i)$, using formal addition in $G'$.

We prove simultaneously, by induction on $L=1,\ldots,N$, that $\Phi=h$ modulo $I^{L+1}$ on all points and that $h$ is a homomorphism through total degree $L$. Assume the claims below $L$. The difference

```math
h(z+w)-h(z)-h(w)
```

is taken with the indicated formal laws. Its degree-$L$ part is a tuple $E(z,w)$ of ordinary homogeneous polynomials, vanishing if either argument is zero. Hence the difference vanishes modulo $I^{L+1}$ if one of the two tuples has entries in $I^2$.

For such a tuple $z$, take $w$ with every coordinate regular, for instance all equal to $x$. Both $w$ and $z+w$ have all coordinates regular. Consequently $\Phi(z)=h(z)$ modulo $I^{L+1}$. Values on individual axes now agree for every input, and their sums give agreement on every point. Applying this to $u_i(x)$ and $u_i(y)$ proves

```math
E(u_i(x),u_i(y))=0                   \tag{2}
```

in degree $L$, an actual polynomial identity since $x,y$ are independent and $L\le N$. This proves preservation of addition on each axis to that degree. To see that it suffices, sum the pairs $u_i(z_i)+u_i(w_i)$ over $i$. Their linear parts have disjoint coordinate supports. The defect $E$ vanishes on disjoint supports by the very definition of the coordinates and $h$, so repeated addition of these pairs introduces no further error to order $L$. This proves the induction. Uniqueness follows by evaluating each axis at $x$.

In this argument no preservation of the $I$-adic filtration by $\Phi$ was assumed. The argument also works up to a smaller order if the given axis values agree with one-variable series just through that order, still evaluating $\Phi$ on the original ring. This observation will matter at the endpoint.

## 3. What the stabilizer fixes

Assume also that the stabilizer of $x$ in $\Gamma$ maps onto the stabilizer of $x$ in the linear group. We recall the first-degree calculation for Dickson invariants, including the proof. In $s$ variables let

```math
C_s(X)=[Z^{q^{s-1}}]\prod_{a\in k^s}(Z+a\cdot X).
```

It is invariant and homogeneous of degree $q^{s-1}(q-1)$, and on any coordinate axis it is the negative of that power of the coordinate.

No nonconstant homogeneous linear-group invariant has smaller degree, and at equality the invariant space is one-dimensional. For $s=1$ this follows by scaling. For $s>1$, invariance under all translations $X_i\mapsto X_i+a X_s,\ i<s$, makes the polynomial a polynomial in $X_s$ and $X_i^q-X_i X_s^{q-1}$. Indeed one divides successively by the monic orbit polynomial in each variable: an invariant remainder of degree $<q$ is constant in that variable, by its values at the $q$ distinct translates of zero over the fraction field. Thus the restriction to $X_s=0$ is the $q$-th power of an invariant in $s-1$ variables. In the degrees under consideration restriction is injective: if it vanishes, scaling forces divisibility by $X_s^{q-1}$, and linear changes give the product over all projective linear forms, each to that power. The resulting degree $q^s-1$ is too high. Induction proves the assertion.

For the linear stabilizer of $x$, first use the same translations to write its invariants in terms of $x$ and $Y_i=x_i^q-x_i x^{q-1}$, $2\le i\le n$. The remaining group acts as the full linear group on the $Y_i$. Thus below degree $D$ all invariants are polynomials in $x$; in degree $D$ only one extra direction occurs, represented by $C_n$, which is not a polynomial in $x$ alone. This also controls the nonlinear stabilizer: remove pure powers of $x$ successively and apply the linear assertion to the first remaining homogeneous term.

It follows that for $N<D$ we are in §2. At $N=D$, using ordinary vector notation in the top degree, the only possible extra terms are

```math
\Phi u_i(t)=v_i(t)+\alpha_i C_n
                   \qquad(t\text{ regular}),               \tag{3}
```

where $v_i$ is a one-variable series and $\alpha_i$ a constant vector. Indeed $C_n$ in the top degree is invariant under every substitution with invertible linear part. By §2 we have agreement and additivity below $D$. In the induction step at $D$, the two regular tuples $w,z+w$ carry the same top correction $\sum_i\alpha_i C_n$, so the proof of agreement on $z$ of order at least two is unchanged. In particular

```math
u_i(x)+u_i(y)-u_i(x+y)
```

has its predicted image under $h$. Replacing each of the three images on the other side by (3) leaves the single extra term $\alpha_i C_n$. Restrict the resulting identity to the $x$-axis. All the terms built from $h$ and $v_i$ cancel, whereas $C_n$ restricts to $-x^D$. Hence $\alpha_i=0$, including in characteristic two. Section 2 now finishes the proof.

At $N=D+1$ consider $G=G'=\widehat{\mathbf G}_a$. The automorphism

```math
z\longmapsto z+C_n z
```

of the additive group of $I$ intertwines every ring automorphism: only the linear part of a substitution enters the last term. But the image of $x$ is not a polynomial in $x$ alone. This is an extra isomorphism, not a claim about two distinct isomorphism classes.

Finally the centralizer of a single linear operator on an $\mathbf F_p$-space of dimension $d$ has dimension at least $d$, by taking independent polynomials on the cyclic summands of rational canonical form. Put $q=p^f$. For the additive group the dimension of $I$ over $\mathbf F_p$ is $f(\binom{n+N}{n}-1)$; that of the bud endomorphisms is only $f(1+\lfloor\log_p N\rfloor)$. Indeed an additive one-variable polynomial through that order has only $p$-power exponents, by the binomial theorem. The first number is strictly larger for $n\ge2$.

## 4. From quadratic substitutions to all automorphisms

Here and below products denote compositions of ring maps, acting on polynomials from the rightmost map first. Variables not mentioned are fixed. Write $T_{ij}(a)$ for $x_i\mapsto x_i+a x_j$ with $i\ne j$. Let

```math
U:\ x_1\mapsto x_1+x_1x_2 .
```

We show that the linear group and $U$ generate all automorphisms. In fact it is enough for a subgroup to contain the linear group and to have $x_1x_2\partial_1$ among the leading quadratic changes of maps tangent to the identity.

For $m\ge2$, a substitution equal to the identity in degrees $<m$ has a leading change in degree $m$, written as a vector field $\sum f_i\partial_i$ with $f_i$ homogeneous of degree $m$. Changes add under composition at that level, and taking a commutator of levels $a,b\ge2$ induces the vector-field bracket up to sign at level $a+b-1$. Indeed, as operators on polynomials, the two differences from the identity raise degree by $a-1,b-1$, with leading operators the corresponding derivations; subtract the two orders of composition and compose with the inverse. Conjugation by uniform scaling multiplies quadratic changes by arbitrary nonzero scalars. Permutation, and adding $x_j$ to $x_i$ in $x_ix_j\partial_i$, supply off-diagonal squares $x_j^2\partial_i$. Adding a third variable to $x_i$ supplies the mixed terms with three different indices. Adding $x_i$ to $x_j$ gives

```math
x_i(x_j+x_i)(\partial_i-\partial_j),
```

so diagonal squares are available too.

We give the bracket check in every characteristic. Assume all fields of degree $m-1$ available, $m\ge3$. For the target $x^\alpha\partial_i$, if two distinct variables outside $i$ occur, choose a quadratic divisor $x_a x_b$ outside $i$, allowing $a=b$. We may arrange for $\beta=\alpha-e_a-e_b$ not to have all entries congruent to $-1\bmod p$. If a variable is absent this is automatic. Otherwise, if both chosen outside exponents are one, removing them works; if one is at least two, the choices $x_a x_b$ and $x_a^2$ with $a\ne b$ cannot both fail. For some $j$,

```math
[x_a x_b\partial_j,\ x^{\beta+e_j}\partial_i]
                   =(\beta_j+1)x^\alpha\partial_i
```

then gives the required term with nonzero coefficient.

It remains to use two variables $x,y$, with target $x^a y^b\partial_x$. If $b\ge2$, bracketing $y^2\partial_x$ or $y^2\partial_y$ with the appropriate monomial times $\partial_x$ gives coefficients $a+1$ or $b-1$. Also for every $b\ge1$ the bracket with $xy\partial_x$ of $x^a y^{b-1}\partial_x$ gives $a-1$. In odd characteristic this settles $b\ge2$. For $b=0,1$ we have $a\ge2$, and

```math
[x^2\partial_y,\ x^{a-2}y^{b+1}\partial_x]
 =(b+1)x^a y^b\partial_x-2x^{a-1}y^{b+1}\partial_y .
```

The last term has outside exponent $a\ge2$, so this finishes odd characteristic and handles $b=0$ in characteristic two. In characteristic two the remaining case has both $a,b$ odd. Use

```math
[xy\partial_y,\ x^{a-1}y^b\partial_x]
     =b x^a y^b\partial_x-x^{a-1}y^{b+1}\partial_y .
```

The last term has even exponent on its own variable and is already available by the $a-1$ argument with exchanged variables, or by the pure-power case. Arbitrary coefficients can be inserted in the bracket inputs. Thus all changes in each degree occur. Successively correcting degrees through $N$ proves generation.

## 5. Two explicit generators

Write $P:x_i\mapsto x_{i+1}$ with indices cyclic. All formulas below truncate in $R$. An automorphism tangent to the identity has $p$-power order, by the finite filtration of §4.

**Case $q>2$.** Take $a$ generating $k^\times$, let $L$ multiply $x_1$ by $a$, and use

```math
A=LU,\qquad B=P T_{n1}(1).
```

The factors of $A$ commute and have relatively prime orders, so both are recovered. The conjugate $B L B^{-1}$ takes $x_1$ to $x_1+(1-a)x_2$ and $x_2$ to $a x_2$. Commuting with $L$ gives a nonzero shear $T_{12}(b)$; conjugating by $L$ gives every such shear. Conjugation of $T_{12}(1)$ by $B^{-1}$ yields $T_{n1}(1)$, so $P$ too is recovered. Cyclic elementary shears generate all elementary shears by commutators, and $L$ supplies the determinants. Now apply §4.

**Case $q=2,\ n\ge3$.** Use $L:(x_1,x_2)\mapsto(x_2,x_1+x_2)$ and

```math
\begin{split}
 A&=L U_*,\qquad B=P,\\
 U_*:\quad (x_1,x_2)&\longmapsto
          (x_1+x_2x_3,\ x_2+(x_1+x_2)x_3).
 \end{split}
```

Again the two factors commute, with the first of order three. The linear group is generated by $L,P$: for $a=L,\ b=PLP^{-1}$ the word $abbababb$ is $T_{12}(1)$, as checked on the first three variables. To verify the quadratic span, put
$v=(x_2x_3,(x_1+x_2)x_3,0)^t$ and $X=(x_1,x_2,x_3)^t$.
The following four binary matrices satisfy

```math
\sum_{M} M^{-1} v(MX)=(x_1x_2,0,0)^t,\qquad
  M\in\left\{
   \begin{pmatrix}0&1&1\\0&1&0\\1&0&0\end{pmatrix},
   \begin{pmatrix}1&0&1\\1&1&0\\1&0&0\end{pmatrix},
   \begin{pmatrix}0&0&1\\1&0&1\\1&1&1\end{pmatrix},
   \begin{pmatrix}1&1&1\\1&0&0\\1&0&1\end{pmatrix}
  \right\}.
```

This identity follows by expansion over $\mathbf F_2$; each term is a linear conjugate of the quadratic change of $U_*$. Extend by the identity on the other variables and apply §4.

**Case $q=n=2$.** The range of the two-operator theorem is $N\le2$. With $L$ as above, use

```math
A=L V_*,\qquad B=P U,\qquad
       V_*:(x,y)\longmapsto(x+y^2,\ y+x^2+y^2).
```

The linear parts generate $\mathrm{GL}_2(\mathbf F_2)$. For $N=2$ the commuting factors of $A$ give $V_*$, whose first change is $y^2$; conjugating by $B$ gives first change $x^2+y^2$. The first change of $B^2$ is $xy$. Thus the kernel on linear parts can correct the first coordinate by any quadratic. This gives both transitivity on regular parameters and surjectivity from the stabilizer of $x$ onto its linear stabilizer. These are exactly the hypotheses of §§2–3, and they are immediate for $N=1$. For unrestricted $N$ with a marked axis, $L,P,U$ suffice by §4.

## 6. What changes for curves

For a smooth projective geometrically connected curve $C/k$, take the kernel of reduction from $K_0(C_R)$ to $K_0(C)$. By the determinant and the formal Picard group this kernel with its pullbacks is the group of formal Jacobian points in $I$; see [*Pointwise tests and one pullback*, §2](pointwise-k0-and-one-pullback.md) for the comparison and the Cartier conventions. Thus (1) measures all maps of the corresponding formal Jacobian buds, not just an equality of orders or a comparison of abstract groups. The obstruction in §3 uses the additive formal group; it is not asserted to give a new pair of curves.

The number of variables can be taken to be

```math
\max(2,1+\lceil\log_q(N/(q-1))\rceil).
```

The tradeoff with [*Two automorphisms of one disk*](two-automorphisms-recover-all-bud-maps.md) is literal: that construction keeps one variable and enlarges the residue field, whereas here the residue field stays fixed. For instance, over $\mathbf F_5$ through degree $25$, three variables suffice with the two indicated substitutions. Two variables already admit a spurious additive endomorphism at degree $21$; this last observation alone says nothing about degree $25$.
