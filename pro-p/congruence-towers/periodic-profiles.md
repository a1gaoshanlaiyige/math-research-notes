# Any periodic binary staircase, with no residual torsion

*Research manuscript, 12 December 2026. Exact rank-one towers at an arbitrary prime.*

## 1. Statement

Fix an arbitrary prime p. Let $`\epsilon_1,\epsilon_2,\ldots`$ be any periodic sequence of zeros and ones, not identically zero. Put

```math
                       w(m)=\sum_{j=1}^m\epsilon_j.
```

There exists a class-two Lie lattice L over $`O=\mathbf Z_p`$, with saturated derived lattice, for which

```math
        \boxed{\qquad B_\infty=O,\qquad B_m=O/p^{w(m)}O
                         \quad(m\ge1).\qquad}                          \tag{1}
```

All the transition maps and the maps from the limit are the ordinary reductions, simultaneously. Here $`B_\infty`$ denotes second homology modulo commuting classes for $`p^hL`$ or $`\exp(p^hL)`$, and $`B_m`$ the corresponding quotient at power depth $`h+m`$, where $`h\ge1`$ for odd p and $`h\ge2`$ at two. The same lattice works in both conventions and at every permitted scale. In particular there are no spare finite factors anywhere, even at the smallest primes.

The proof has three parts. A delayed rank-one block realizes one lower envelope function. A free choice of the off-diagonal entries glues blocks by taking the **maximum** of their exponents. Finally, a large residue field is used for interpolation, but only one $`O`$-line, not the whole line over the extension ring, is allowed in the resulting kernel.

## 2. The target profiles

Let a period have length b and sum a, with $`1\le a<b`$. The all-ones case is treated at the end. Extend w to all integers by $`w(m+b)=w(m)+a`$. Define

```math
 F(m)=a\lfloor m/b\rfloor+\min(a,m\bmod b)
 \quad(0\le m\bmod b<b).
```

It gives the largest possible increase in m nonnegative steps for such a periodic sequence. For integers $`0\le k\le a-1,\ \ell\ge0`$, put

```math
 \begin{split}
       F_{k,\ell}(m)
       &=\min_{d\in\mathbf Z_{\ge0}}\max(0,ad-k,\ m-\ell-(b-a)d)\\
       &=\max(0,F(m+k-\ell)-k)\qquad (m\ge0).                         \tag{2}
 \end{split}
```

For $`m+k-\ell\ge0`$ this follows by taking the two nearest integers to $`(m+k-\ell)/b`$, and otherwise d zero suffices. Each profile has increments zero or one and starts at zero.

For each $`1\le s\le b`$ with $`c=w(s)>0`$, take

```math
                            k=a-c,\qquad \ell=s-c .
```

Then

```math
                      w(m)=\max_s F_{a-w(s),s-w(s)}(m).               \tag{3}
```

Indeed the untruncated expression in (2) is $`c-F(s-m)`$, using $`F(a+t)=a-F(-t)`$. For $`m\le s`$ this is at most w by the maximal-increase property, and for arbitrary m replace m by $`m-Nb\le s`$, noting that both sides decrease by $`Na`$, to get the same inequality. Equality holds on the residue class of s. Residues with $`w(s)=0`$ in the first period are also covered: if these are $`s=1,\ldots,r`$, then $`r\le b-a`$, and the block $`s=b`$ gives $`F(s'+a-b)=0`$ at all $`0\le s'\le r`$, before truncation. Its translates give equality on all those residues.

## 3. A shifted block over a discrete valuation ring

Let $`O'`$ be the ring of integers in a finite unramified extension $`K'/\mathbf Q_p`$, with residue field cardinality greater than b. Use $`v(p)=1`$. Matrix columns are indexed by $`0,x,A,B`$, rows by

```math
           r_0,\ldots,r_b,\quad u_0,\ldots,u_{2a},\quad
                                  y_0,\ldots,y_{2a},\quad v .
```

In a rank-one matrix denote the column factors by $`c_0,c_x,A,B`$ and the row factors by their index letters. To avoid confusion write $`\nu`$ for valuation below. Each of the following is a linear equation on the matrix entries:

```math
 \begin{gathered}
      r_i c_x=p^{\delta_i}r_{i+1}c_0,\quad
                  \delta_i=\mathbf1_{0\le i<k},\quad 0\le i<b,\\
      u_0c_0=r_a A,\quad u_0c_x=r_{a+1}A,\quad
                y_0c_0=r_a B,\quad u_0B=y_0 A,\\
                 v c_0=p^\ell r_b B,\qquad v A=0 .                    \tag{4}
 \end{gathered}
```

With $`q_j=c_x`$ for $`j<a`$ and $`q_j=c_0`$ for $`j\ge a`$, impose also

```math
    p^{\tau_j}u_j A=u_{j+1}q_j,\qquad
    p^{\tau_j}y_j B=y_{j+1}q_j,\qquad
    \tau_j=\mathbf1_{a-k\le j<a},\quad 0\le j<2a.                       \tag{5}
```

Write $`G`$ for entry $`u_0B`$.

**Valuation claim.** If an integral rank-one matrix with primitive column-index factor satisfies (4)–(5) modulo $`p^m`$, then $`\nu(G)\ge F_{k,\ell}(m)`$.

Assume $`g=\nu(G)<m`$, so $`\nu(y_0A)=g`$ as well. If $`m\le\ell`$ the bound is immediate. Put $`\gamma=\nu(c_0),\xi=\nu(c_x),Q_i=r_iAB`$. At indices from a onwards the recurrence is unscaled, and modulo $`p^m`$

```math
    Q_i c_x=Q_{i+1}c_0\quad(a\le i<b),\qquad
           Q_a=Gc_0,\quad Q_{a+1}=G c_x,\quad p^\ell Q_b=0 .            \tag{6}
```

If $`\gamma=0,\ \xi>0`$, the recurrence **before** a gives

```math
                          \nu(Q_a)\ge\min(m,a\xi-k).
```

In fact each of the first k steps divides the multiplier $`c_x/c_0`$ by p and hence uses an integral multiplier, with error in $`p^{m-1}O'`$; at least one undivided step then multiplies all these errors by $`c_x/c_0`$, restoring precision m. This also handles $`c_x=0`$, when the resulting lower bound contradicts $`g<m`$. From (6), $`g\ge a\xi-k`$ and $`m\le g+\ell+(b-a)\xi`$, as required by (2). If $`\xi=0`$, use (6) backwards to get $`g\ge m-\ell`$, giving the bound with $`d=0`$.

Otherwise both $`\gamma,\xi>0`$, so A or B is a unit. In (5) use the chain for a unit marker and read backwards. All divided multipliers are integral, and $`\tau_0=0`$, so the last backward step restores precision m exactly as above. Thus

```math
                          g\ge a(\gamma+\xi)-k                         \tag{7}
```

and both valuations are finite. If $`\xi\ge\gamma`$, forward recurrence from a to b loses at most $`\gamma`$ digits since $`c_x/c_0`$ is integral; (6) gives

```math
                  m\le g+\ell+2\gamma+(b-a)(\xi-\gamma)
                        \le g+\ell+(b-a)(\gamma+\xi).
```

If $`\xi<\gamma`$, backward recurrence gives $`m\le g+\ell+2\xi`$, sufficient for the same conclusion. When the indicated precision is nonpositive these bounds hold trivially. Taking $`d=\gamma+\xi`$ in (2) proves the claim.

## 4. Exact decomposable generators and integral interpolation

Set $`T_i(t)=p^{-\min(k,i)}t^i`$ for $`i\ge0`$. For $`t\in K'`$ and $`A,B\in\{0,1\}`$, define $`P(t,A,B)`$ by the column factors $`(1,t,A,B)`$ and the row factors

```math
  r_i=T_i(t),\qquad u_j=A\,T_{(a-j)_+}(t),\qquad
           y_j=B\,T_{(a-j)_+}(t),\qquad v=p^\ell B\,T_b(t).            \tag{8}
```

The three choices $`AB=0`$ obey (4)–(5). With matrix units denoted by E, set

```math
 \mu=E_{u_0,B}+E_{y_0,A},\qquad
     \mathcal D=\{E_{u_j,B},E_{y_j,A}:1\le j\le2a\}.
```

These also satisfy (4)–(5). Let $`R_0`$ be the saturated integral form of the $`K'`$-span of the three axial families and $`\mathcal D`$. Then $`G(R_0)=0,\ G(\mu)=1`$, and $`R_0\oplus O'\mu`$ is saturated.

**Integral generation.** The entire $`O'`$-module $`R_0`$ is spanned by integral rank-one matrices in it. Indeed expand

```math
      X(t)=P(t,0,0),\qquad Y(t)=P(t,1,0)-X(t),\qquad
                              Z(t)=P(t,0,1)-X(t).
```

The coefficient matrices of all three polynomials have disjoint supports from each other and from $`\mathcal D,\mu`$: X uses the first two columns on the r rows, Y uses column A there and columns $`0,x,A`$ on the u rows, and Z uses column B there and columns $`0,x,B`$ on the y and v rows. Every occupied entry is a single monomial. For each degree $`0\le i\le b`$, the least coefficient valuation within each of the three degree-i matrices is $`-\min(k,i)`$. It is attained in the slot $`r_i c_0,\ r_i A,\ r_i B`$, respectively. Extra entries multiplied by t or by $`p^\ell`$ cannot have lower coefficient valuation. At degree $`b+1`$ there are only the two separate positions $`r_b c_x`$ and $`v c_x`$, whose matrix units already belong to $`R_0`$ as rank-one integral elements.

For each of X,Y,Z take $`t=pz`$, and also take $`p^k`$ times its value at $`t=z`$, for integral z. All these matrices are sums of integral rank-one axial matrices with signs. Subtract the terms in degree $`b+1`$, using the two matrix units. Interpolation on $`b+1`$ distinct residue representatives z has unit Vandermonde determinant, so we obtain each degree-i coefficient multiplied by both $`p^i`$ and $`p^k`$. The smaller exponent precisely normalizes its content. By the disjoint supports these primitive coefficients and $`\mathcal D`$ generate the saturated module, proving the assertion.

## 5. The sharp value and the reason for allowing off-diagonal matrices

For $`t=p^d`$ with integer $`d\ge0`$, the identity

```math
 \begin{aligned}
 P(t,1,1)={}& P(t,1,0)+P(t,0,1)-P(t,0,0)+T_a(t)\mu\\
     &+p^\ell T_b(t)E_{v,A}
                +\sum_{j=1}^{2a}T_{(a-j)_+}(t)(E_{u_j,B}+E_{y_j,A})
 \end{aligned}                                                        \tag{9}
```

follows entry by entry. Multiply by

```math
     p^u,\qquad u=\max\{0,\ k-ad,\ m-\ell+k-bd\}.
```

The matrix on the left is then integral rank one: at $`d=0`$ we have $`u\ge k`$, and at $`d\ge1`$ every $`T_i(t)`$ is integral. The same holds for the axial matrices after multiplication. The exceptional term $`E_{v,A}`$ has coefficient in $`p^mO'`$, and the coefficient of $`\mu`$ is

```math
                         p^{\max(ad-k,0,m-\ell-(b-a)d)} .
```

Choosing d to minimize (2) therefore gives an integral rank-one matrix in $`p^{F_{k,\ell}(m)}\mu+R_0+p^m\mathrm{Mat}(O')`$.

Use one block for each s in (3), taking the direct sum of the row spaces and the direct sum of the column spaces over $`O'`$. Inside the large rectangular matrix module let $`R_{\rm ax}`$ consist of the block-diagonal $`R_{0,s}`$ together with **every** off-diagonal entry. This is saturated and generated by rank-one matrices over $`O'`$. Put $`\mu_*=\sum_s\mu_s`$. We will retain only the following O-submodule, not its full $`O'`$-span:

```math
                              R=R_{\rm ax}\oplus O\mu_* .             \tag{10}
```

It is saturated over O, since $`R_{\rm ax}`$ is already saturated over $`O'`$ and one tested coordinate of $`\mu_*`$ is 1. More explicitly $`R_{\rm ax}\oplus O'\mu_*`$ is saturated and $`O'/O`$ is O-torsion-free.

At level m the previous paragraph provides a rank-one matrix on each diagonal block. Multiply the row factors in block s by $`p^{w(m)-F_s(m)}`$, using $`F_s=F_{a-w(s),s-w(s)}`$. Concatenate all row-index vectors and all column-index vectors, then take the outer product. This gives a **single** integral rank-one matrix congruent to

```math
                       p^{w(m)}\mu_*+R_{\rm ax}\pmod {p^m}.            \tag{11}
```

The cross terms pose no condition because all off-diagonal entries are free. Conversely any integral rank-one matrix in $`R+p^m\mathrm{Mat}(O')`$ tests on each diagonal block. If a column-index vector in a block is not primitive, move its common power of p to the row factors; a zero matrix requires no test. Thus the valuation claim in §3 and (3) force the common coefficient of $`\mu_*`$ modulo $`p^m`$ to have valuation at least $`w(m)`$.

## 6. Restriction of scalars and the Lie lattice

Let $`V'=U'\oplus W'`$ be the sum of the two large free modules over $`O'`$; identify the matrices with the middle block in $`\Lambda^2_{O'}V'`$. Let V be the underlying O-module and use the natural surjection

```math
                  q:\Lambda^2_O V\longrightarrow\Lambda^2_{O'}V'.
```

Its kernel is generated over O by $`z\wedge\alpha z`$, $`z\in V,\ \alpha\in O'`$. Indeed these vanish under q. Modulo their span, expansion with $`z=x+y`$ gives $`x\wedge\alpha y=\alpha x\wedge y`$; expansion on an $`O'`$-basis now leaves only wedges of distinct basis vectors with a single coefficient in $`O'`$. These map independently to the target in the sense of the direct sum of one copy of $`O'`$ for each ordered basis pair $`i<j`$. This proves the claim, including at two.

Define

```math
             L=V\oplus \big((\Lambda^2_{O'}V')/R\big),\qquad
                    [x,y]=q(x\wedge y)\bmod R
```

with central second summand. By (10) this is a finite free O-lattice with derived submodule equal to that summand. The class-two exterior computation, killing all wedges with a central slot and then the decomposable kernel of q, identifies $`B_m`$ with

```math
 \begin{split}
      & R/(R\cap D_m),\\
 D_m={}&\langle x\wedge_{O'} y:x,y\in V',\
        x\wedge_{O'}y\in R+p^m\Lambda^2_{O'}V'\rangle_O .             \tag{12}
 \end{split}
```

Indeed $`p^m\Lambda^2_{O'}V'\subset D_m`$. The exact formula uses membership in R itself. For the group at every scale this follows from [T, (3)–(4)], where the Jacobi terms vanish after killing central wedges; it is also the direct Lie computation. All of $`R_{\rm ax}`$ lies in $`D_\infty`$: each integral $`O'`$-multiple of one of its rank-one generators is itself an O-input wedge after applying q. It is crucial not to apply this assertion to $`O'`$-multiples of $`\mu_*`$, which need not belong to R.

To justify the lower bound for (12), let a near wedge have content $`p^j,\ j<m`$, and divide it by that content. The result is rationally decomposable and belongs to $`R+p^{m-j}\Lambda^2_{O'}V'`$ by saturation over O. Its outside blocks are divisible by $`p^{m-j}`$, and some cross entry is a unit. The four-index Plücker identity gives all two-by-two cross minors divisible by $`p^{2(m-j)}`$. Using the pivot column times the pivot row divided by the unit therefore replaces its cross entries by a genuine integral rank-one matrix modulo $`p^{m-j}`$. The conclusion of §5 now applies. Before dividing, the common coefficient tested in any fixed block must have valuation at least $`j+w(m-j)\ge w(m)`$, using the binary increments. Content at least m is harmless. This bound persists under O-linear combinations, and in particular on $`R\cap D_m`$. The reverse containment for $`p^{w(m)}\mu_*`$ follows from (11), since its other terms are in $`R_{\rm ax}`$ or divisible by $`p^m`$. We have proved

```math
          R\cap D_m=R_{\rm ax}\oplus p^{w(m)}O\mu_*,
                     \qquad R\cap D_\infty=R_{\rm ax}.
```

This gives (1), with ordinary reductions in the single fixed coordinate $`\mu_*`$.

For the all-ones sequence take instead $`V=O^4,\ R=O(e_1\wedge e_2+e_3\wedge e_4)`$, with central target $`\Lambda^2 V/R`$. No nonzero reduction of the primitive generator is decomposable. Dividing a near wedge by its content shows that every such wedge is in $`p^m\Lambda^2V`$, giving $`B_m=O/p^mO,\ B_\infty=O`$. This completes the proof.

**Companions.** [T] [*Schur multipliers of scaled Lie modules with torsion*](schur-comparison.md). For the general recurrence see [*Exact dilation and intrinsic slopes of commuting-quotient towers*](exact-dilation.md). The proof here requires no asymptotic recurrence result: both the interpolation and the valuation lower bound hold at every integer depth.
