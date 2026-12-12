# Projective moments and the cost of separating congruence slopes

*Research manuscript, 12 December 2026. Pairwise distinct rational slopes need not split integrally, even on a thin subsequence.*

## 1. Statement

Let $`p`$ be any prime, $`O=\mathbf Z_p,\ K=\mathbf Q_p,\ d\ge1,\ b=d+1`$. As in [D], use second homology modulo commuting classes of a scaled Lie lattice or its uniform group, at power depths $`m+h`$ for $`m\ge1`$, scaling by $`p^h`$ with $`h\ge1`$ for odd p and $`h\ge2`$ for p two. Denote these quotients by $`B_\infty,B_m`$.

**Theorem.** There is a class-two Lie lattice L with saturated derived lattice, of rank $`2+\binom{d+3}2`$, for which $`B_\infty=O^d`$, the maps to $`B_m`$ are surjective, and their kernel lattices $`\Gamma_m`$ have the following properties.

1. Put $`D=\operatorname{diag}(p,p^2,\ldots,p^d)`$. For each $`0\le r<b`$ there is a fixed lattice $`N_r\subseteq O^d`$ such that

```math
                \Gamma_{bq+r}=D^qN_r+p^{bq+r}O^d
                              \qquad(q\ge0,\ bq+r\ge1).                         \tag{1}
```

The second term is redundant for sufficiently large q. The slopes are $`1/b,2/b,\ldots,d/b`$.
2. At $`r=0`$ the lattice N is the projective moment lattice

```math
                 N=N_0=\langle (x^i y^{b-i})_{1\le i\le d}:
                                      (x,y)\in O^2\text{ primitive}\rangle_O .
```

The Smith exponents of $`O^d/N`$, in increasing order, are

```math
             \boxed{\quad
          \lambda_i=\sum_{j\ge1}\left\lfloor
                     \frac{i+1}{(p+1)p^{j-1}}\right\rfloor
                              \qquad (1\le i\le d).\quad}                       \tag{2}
```

3. If $`d\ge p`$, no fixed K-basis diagonalizes the lattices $`\Gamma_{bq}`$ on **any infinite subsequence**. More quantitatively, let $`H_q`$ be lattices diagonal in one fixed K-basis, with $`\Gamma_{bq}\subseteq H_q`$ for q in an infinite subset. Then on that subset

```math
              \liminf_{q\to\infty}\log_p[H_q:\Gamma_{bq}]
                          \ \ge\ \sum_{i=1}^d\lambda_i .                         \tag{3}
```

Equality is attained at every sufficiently large q by $`H_q=D^qO^d`$. Thus the optimal defect is $`p\,d^2/(2(p^2-1))+O_p(d\log(d+1))`$ in length. If $`d<p`$, the lattices on this progression already split.

For example at $`p=2,d=2`$, the two slopes are $`1/3`$ and $`2/3`$, but for every $`q\ge1`$

```math
             \Gamma_{3q}=\{(2^q u,2^{2q}v):u,v\in O,\ u\equiv v\bmod2\}.
```

The congruence survives however far one goes out the tower. No finite ambiguity in the starting depth explains it.

## 2. Two overlapping rows

Take $`V=O^2\oplus O^b`$ and write the cross block of $`\Lambda^2 V`$ as two-by-b matrices. Let R be the saturated submodule consisting of the matrices

```math
           \begin{pmatrix}
              a_0&a_1&\cdots&a_{d-1}&a_d\\
              a_1&a_2&\cdots&a_d&0
           \end{pmatrix}.
```

The intended convention for $`d=1`$ is $`\left(\begin{smallmatrix}a_0&a_1\\a_1&0\end{smallmatrix}\right)`$. Put $`L=V\oplus(\Lambda^2 V/R)`$ with second summand central and bracket $`x\wedge y\bmod R`$ on V. The rank is $`d+3+\binom{d+3}2-(d+1)=2+\binom{d+3}2`$.

Only the $`a_0`$-line consists of exact decomposables, since a rank-one matrix has proportional rows or zero first row, and the last zero forces every later $`a_i`$ to vanish. As in [P, §6], after killing wedges with a central entry we get $`B_\infty=O^d`$ with coordinates $`a_1,\ldots,a_d`$. The kernel at level m is the projection to these coordinates of

```math
 R\cap\langle z=x\wedge y:\ x,y\in V,\ z\in R+p^m\Lambda^2 V\rangle_O .
```

All transition maps are the evident reductions because $`p^m\Lambda^2 V`$ is in the indicated span. This applies to the group as well by the class-two case of [T].

The cross block of every generating near wedge can be replaced modulo $`p^m`$ by an integral rank-one matrix (or zero). Indeed divide by the content $`p^j`$ when $`j<m`$. The two outside blocks are then zero modulo $`p^{m-j}`$, and a unit pivot in the cross block exists. All two-row cross minors are divisible by $`p^{2(m-j)}`$ by Plücker. The pivot column times the pivot row divided by that pivot works, after multiplying back by $`p^j`$. Conversely every integral rank-one matrix in the cross block is itself an integral wedge.

Write the two rows of a rank-one matrix as $`uC,vC`$, taking $`(u,v)`$ primitive and C an integral row. The relations modulo $`p^m`$ are $`vC_i\equiv uC_{i+1}`$ for $`0\le i<d`$, and $`vC_d\equiv0`$. If v is a unit, backward substitution gives zero modulo $`p^m`$. Otherwise u is a unit. Set $`t=v/u,\ a_0=uC_0`$; then $`a_i\equiv a_0t^i`$ and $`a_0t^b\equiv0`$. Conversely these moment vectors are obtained from the rows $`a_0(1,t,\ldots,t^d)`$ and t times that row. The case of a unit t may be included, as then $`a_0`$ is zero modulo $`p^m`$. With $`\nu(p)=1`$ this proves

```math
  \Gamma_m=p^m O^d+
       \left\langle p^{(m-b\nu(t))_+}(t^i)_{i=1}^d:
                                                   0\ne t\in O\right\rangle_O .   \tag{4}
```

## 3. Normalizing the residue classes

Write $`w(x,y)=(x^i y^{b-i})_{1\le i\le d}`$. Then the lattice occurring in (1) is

```math
       N_r=\langle w(x,y):\ x\in pO,\ y\in O^\times\rangle_O+p^rN .
                                                                                \tag{5}
```

To see this put $`m=bq+r`$, apply $`D^{-q}`$ to (4) and write $`t=p^q z`$. For $`z\in pO`$ the normalized vector is $`w(z,1)`$. For unit z it is $`p^r w(z,1)`$. If $`\nu(z)=-l<0`$, then $`1\le l\le q`$ and the vector is $`p^r`$ times a unit times $`w(1,1/z)`$, since $`p^{bl}z^b`$ is a unit. These charts cover every primitive pair up to a unit multiple except $`(1,y)`$ with $`\nu(y)>q`$, and then $`D^q p^r w(1,y)`$ is already in $`p^{bq+r}O^d`$. This proves (1).

All $`N_r`$ have full rank by ordinary Vandermonde interpolation at distinct nonzero integral arguments. Thus $`D^{-q}p^{bq+r}O^d\subseteq p^{q+r}O^d\subseteq N_r`$ for large q, and the slopes are as claimed. In fact, by (2) and $`p^rN\subseteq N_r`$, it is enough to take $`q\ge\lambda_d`$.

## 4. Smith theory from two marked points of the projective line

Fix $`1\le k\le d`$. For primitive pairs $`(x_j,y_j)`$, $`1\le j\le k`$, the minimum valuation over all k-row minors of the column matrix of $`w(x_j,y_j)`$ is

```math
     \nu\left(\ \prod_{j=1}^k x_jy_j\
                    \prod_{1\le l<j\le k}(x_j y_l-x_l y_j)\right).             \tag{6}
```

Every minor is divisible by this polynomial over O. Indeed first remove the common $`x_j y_j`$ from each column. Each pairwise determinant then divides the alternating minor: one can invert the $`y_j`$'s and use ordinary Vandermonde divisibility, and then remove the localization by coprimality. The pairwise determinant factors are distinct primes in the polynomial ring.

For the reverse bound take a finite unramified extension of large enough residue cardinality that there exists a linear form $`\ell(X,Y)`$ with unit value at every chosen primitive pair. After removing $`x_j y_j`$, our rows are all monomials of degree $`d-1`$. Take their integral linear combinations corresponding to

```math
                   \ell(X,Y)^{d-k} X^iY^{k-1-i},\qquad 0\le i<k .
```

The resulting determinant is the pairwise Vandermonde times a unit. As it is a linear combination of the original minors over that extension, with no change in their valuations, the bound is sharp. If a collision or a marked point makes the product zero the assertion follows from divisibility alone.

Adjoin the two marked pairs $`(0,1),(1,0)`$. Now (6) is the sum of valuations of all pairwise determinants of $`n=k+2`$ projective points, the two marked points included. At each level j, two primitive pairs have determinant divisible by $`p^j`$ precisely when the corresponding points have the same reduction modulo $`p^j`$. There are

```math
                          h_j=(p+1)p^{j-1}
```

possible reductions, from the two charts $`x/y\in O`$ and $`y/x\in pO`$. If their occupancies are $`n_\alpha`$, their contribution at that level to (6) is $`\sum_\alpha\binom{n_\alpha}{2}`$. This is minimized by occupancies differing by at most one, with minimum

```math
                         \sum_{l=0}^{n-1}\lfloor l/h_j\rfloor .
```

All minima occur simultaneously. At level one balance the n points across $`p+1`$ classes, retaining the two marked points in different occupied classes. At each later level divide each parent occupancy as evenly as possible among its p children, keeping the prescribed child of each marked point occupied. Since parent counts differ by at most one, so do all child counts. When all occupancies are at most one, lift the unmarked points arbitrarily. This gives a configuration in the original O, not just in an extension.

The least valuation of a k-minor of N thus equals

```math
                       \sum_{j\ge1}\sum_{l=0}^{k+1}\lfloor l/h_j\rfloor .
```

Taking consecutive differences proves (2). Summation of the geometric series in the denominators, with a bounded error per nonzero summand and per omitted tail for each i, gives $`\lambda_i=p(i+1)/(p^2-1)+O_p(\log(i+1))`$, hence the estimate in (3).

## 5. A lower bound for every fixed basis

For q sufficiently large we have $`\Gamma_{bq}=D^q N`$. Every coordinate projection of N is all O, using $`w(1,1)`$. Thus $`D^qO^d`$ gives an upper lattice of the asserted index.

For the lower bound it suffices to work on a subsequence where the lengths $`\log_p[H_q:\Gamma_{bq}]`$ are bounded, say by C. Write

```math
                 H_q=\bigoplus_{i=1}^d p^{a_i(q)}O v_i
```

in the given fixed K-basis. Let $`l_i`$ be the last nonzero coordinate of $`v_i`$. Then

```math
        D^q N\subseteq H_q\subseteq p^{-C}D^q N\subseteq p^{-C}D^q O^d
                              \quad\Longrightarrow\quad
                       a_i(q)\ge q l_i-O(1).
```

On the other hand the determinant volumes give $`\sum_i a_i(q)=q\sum_{i=1}^d i+O(1)`$. Sorting the $`l_i`$ increasingly gives $`l_i\ge i`$ by linear independence. Therefore $`l_i=i`$ and $`a_i(q)=q i+O(1)`$ for all i. Pass to a further subsequence on which $`a_i(q)-qi=t_i`$ is constant. The columns

```math
                           D^{-q}p^{a_i(q)}v_i
```

converge to $`p^{t_i}(v_i)_i e_i`$. The limit matrix is invertible, so the lattice spanned by the columns is eventually the diagonal limit lattice, by openness of $`\mathrm{GL}_d(O)`$. As this lattice contains N and all of N's coordinate projections are O, it contains $`O^d`$. The claimed index bound follows; applying the argument to a subsequence of minimal recurrent length proves (3).

Finally $`\lambda_d>0`$ exactly when $`d\ge p`$. The displayed two-adic example follows from $`x y^2\equiv x^2y\bmod2`$ and index two in (2). Thus the failure is inherent in the family of actual kernels, not merely in a particular choice of their rational eigenbasis.

**Dependencies.** [P] [*Any periodic binary staircase, with no residual torsion*](periodic-profiles.md), §6, and [T] [*Schur multipliers of scaled Lie modules with torsion*](schur-comparison.md), for the class-two identification. [D] [*Exact dilation and intrinsic slopes of commuting-quotient towers*](exact-dilation.md) provides notation and comparison, but neither its analytic input nor the general recurrence theorem is needed here.
