# The sharp gap between independent and integral Tate generation
## Every defect and every prescribed last independent threshold

> **导读**　找齐 d 个线性无关的关系，和找齐整个整数格，到底能差多远？固定最后一个独立方向出现的自积幂次 B，答案精确到一格。极值可在任给特征的普通、几何单、主极化阿贝尔簇上达到，且同一例在每个有限扩域都取等。本文为研究稿，未经同行评议。

A full set of independent relations need not generate the integral lattice. How far apart can the two tests be? Among ordinary geometrically simple abelian varieties, the answer for a fixed angle defect d and last independent threshold B is

```math
\left\lfloor\frac{dB-1}{2}\right\rfloor
                         \qquad(d\ge3).
```

There is a one-unit improvement on the nearest-parallelepiped bound when dB is even. Both the lost unit and the remaining gap are necessary. For example, every independent relation threshold can be one while a source power of order d is still required.

### 1. Statement and conventions

Let X be ordinary and geometrically simple of dimension g over a finite field of cardinality Q and characteristic p. Choose one Frobenius root $\alpha_i$ from each complex conjugate pair on first cohomology. These roots and their conjugates are distinct, nonreal, and remain distinct under every positive power. Indeed geometric simplicity gives simplicity on every finite extension. In the ordinary case a simple class has irreducible Frobenius polynomial: in the [Honda–Tate criterion](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5), a single irreducible orbit already has slopes zero and one and qualifies without a multiplicity. Apply the [finite-field isogeny theorem](https://pazuki.perso.math.cnrs.fr/index_fichiers/Tate66.pdf#page=1) to exclude repeats or a second orbit.

For a **field extension of degree t** put

```math
\Gamma_t=\left\{z\in\mathbf Z^g:
             \prod_i(\alpha_i/\sqrt Q)^{t z_i}=1\right\},\qquad
 d=\operatorname{rank}\Gamma_t.
```

Here d is the angle defect and does not depend on t. The equations at a prime above p have coefficients $1,-1$ after normalization, so every such z has even coordinate sum. Write

```math
\begin{aligned}
 L_{i,t}&=\min\{h\ge1:
      \dim_{\mathbf Q}\operatorname{span}_{\mathbf Q}
             (\Gamma_t\cap[-h,h]^g)\ge i\},\\
 J_t&=\min\{h\ge1:\langle\Gamma_t\cap[-h,h]^g\rangle_{\mathbf Z}=\Gamma_t\}.
 \end{aligned}                                                        \tag{1}
```

The h in (1) is a **self-product power**, not a field extension degree. By the [signed-count criterion](quadratic-extension-amplification.md), §1, $J_t$ is the least source bound for generating all rational Tate classes on all powers from those on the first h powers, using linear combinations, cup products and homomorphism pullbacks and pushforwards over the extended base. Intermediate powers are not restricted. We are not claiming the classes are algebraic. See also [Every independent Tate relation has a scale](all-successive-thresholds.md) for the independent thresholds.

**Theorem.** Fix any prime p, integer $d\ge3$, integer $B\ge1$ and positive field extension degree t. Over all dimensions g and all finite base fields of characteristic p, subject to the above hypotheses and $L_{d,t}=B$,

```math
\max J_t=\left\lfloor\frac{dB-1}{2}\right\rfloor.    \tag{2}
```

One can require a principal polarization. For each $p,d,B$, one and the same principally polarized example has $L_{i,t}=B$ for every $1\le i\le d$ and attains (2) for **every** $t\ge1$. Its lattice is saturated; the loss does not come from a residual root of unity. For d equal to one or two there is never a gap: $J_t=L_{d,t}$. For $d=0$ there are no independent thresholds and $J_t=1$.

### 2. Why equality in the naive upper bound fails

Fix t and write $\Gamma=\Gamma_t$. Take independent $w_1,\ldots,w_d$ of sup norm at most B in $\Gamma$. Centering the coefficients of an arbitrary element of $\Gamma$ in this real basis leaves a representative of the same coset modulo $\sum_i\mathbf Z w_i$ in

```math
\left\{\sum_i u_iw_i: |u_i|\le1/2\right\}.
```

Thus $J_t\le\max(B,\lfloor dB/2\rfloor)$. This proves the low-rank assertion and the upper bound in (2) for dB odd. When $d\ge3$, dB even, put $m=dB/2$; necessarily $B\le m-1$.

Suppose the elements of norm at most $m-1$ do not generate $\Gamma$. Take a representative outside their subgroup and center as above. Its norm is at least m, so every coefficient has absolute value $1/2$. Every change of the coefficient signs differs by a combination of the $w_i$, and therefore still lies outside the subgroup. It follows that

```math
\left\|\frac12\sum_i\epsilon_i w_i\right\|_\infty=m
                           \quad(\epsilon_i=\pm1).                      \tag{3}
```

For every coordinate a record the row $v_a=(w_1(a),\ldots,w_d(a))$, with both signs allowed. Equality in the triangle inequality in (3) forces the signed row list to include **all** vertices of $[-B,B]^d$.

There cannot be any other rows. The rational Galois action permutes all oriented roots transitively and preserves $\Gamma$: the parity already proved makes the normalizing power of Q integral. Thus the rows viewed in the dual of the relation space, in these basis coordinates, form one finite orbit. An invariant positive definite inner product there is obtained by averaging. All rows have the same length in it. Every nonvertex of the cube has strictly smaller length than the vertices by strict convexity of the squared norm, a contradiction.

In particular every $(w_i+w_l)/2$ is integral. Each of these half-sums has normalized product phase $+1$ or $-1$, since its double lies in $\Gamma$. On the three pairs from any three distinct indices the phases multiply to one, so at least one pair has phase $+1$. Its half-sum belongs to $\Gamma$ and has norm at most B. Subtract it from the all-positive representative of (3). The remainder has norm at most $(d-2)B/2\le m-1$, a contradiction. This proves the exact upper bound. Notice both uses of integrality: we needed a genuine half-sum in $\Gamma$, not just a vector in its saturation, and the excluded endpoint had to be an integer.

### 3. The extremal lattice

Let G be the group of all signed permutations in d coordinates, $c=-I$, and let $\Omega$ be the orbit of v, where

```math
s=\begin{cases}1 & dB\text{ odd},\\ 2 & dB\text{ even},\end{cases}
       \qquad
    v=(\underbrace{B,\ldots,B}_{d-s},
              \underbrace{B-1,\ldots,B-1}_{s}).
```

Regard opposite points as two orientations of one label. Let $n=|\Omega|/2$. The map

```math
x\longmapsto (\omega\cdot x)_{\omega\in\Omega/\{\pm1\}}     \tag{4}
```

uses one representative per pair; the remaining values are their negatives. It is injective because the orbit spans. The inverse image of the integer lattice in (4) is

```math
\Lambda=\mathbf Z^d+
                                      \mathbf Z(1/2,\ldots,1/2).        \tag{5}
```

Indeed single sign changes give $2Bx_i,\,2(B-1)x_i$ integral and hence $2x_i$ integral; for $B=1$ the first condition suffices. Modulo two the row supports of odd entries are all subsets of one fixed, positive, even size strictly below d. This uses $s=2$ when B is even and $d-s$ even when B is odd. The sum of the $2x_i$ on every such subset must be even. Comparing subsets differing by one exchange makes all $2x_i$ congruent modulo two, and either common parity works.

The norm in these coordinates is the maximum of the weighted sums of $|x_i|$ with weights permuted from v, by independent sign choices. Thus any nonzero integer vector costs at least B and every coordinate unit costs exactly B. The other coset in (5) costs at least

```math
\tfrac12\sum v_i=(dB-s)/2
                         =\lfloor(dB-1)/2\rfloor\ge B ,
```

with equality at the all-positive half vector. This proves the desired widths on the lattice. When the last displayed quantity is larger than B, the generated subgroup at B has **index exactly two** despite full rank.

We will realize (4) with each oriented row repeated the same number of times. Repetition changes the ambient dimension, but the repeated-coordinate embedding preserves the sup norm and is integral if and only if the unrepeated vector is integral. It neither changes the rank nor changes either threshold. The repetitions will be different Frobenius labels, not multiplicities of one root.

### 4. A sign table with precisely the required nullspace

We give the sign construction explicitly, since restricting the slopes to zero and one and excluding unwanted relations are simultaneous requirements.

Use the space M of rational odd functions on $\Omega$, with the Euclidean inner product using one member of each opposite pair. Write W for the image of (4) as odd functions, and P for orthogonal projection onto $W^\perp$. Let $\delta$ take the values 1 at v, $-1$ at $-v$, and zero elsewhere. Its G-translates span M. By the sign and permutation symmetries the Gram matrix of the columns of (4) is $k I$, with

```math
k=n(v\cdot v)/d,\qquad
                P\delta(\omega)=\delta(\omega)-(\omega\cdot v)/k .
```

In particular k is a positive integer, the sum of the squares in one column. Choose any odd sign function h with $h(v)=-1$. Put

```math
a=2k,\qquad b=2n,\qquad T=a+b+3.
```

The vector $aP\delta$ has even integral entries and sup norm at most a because orthogonal projection is a contraction for Euclidean length.

Take a prime $l>\max(d,nT+1)$ and the auxiliary group $A=C_2\times C_l$, in additive notation. We construct a sign function $f(\omega,i,t)$ on $\Omega\times A$, odd in $\omega$. Write $f_{i,t}\in M$ for each time slice, with $0\le t<l$. Prescribe

```math
\begin{aligned}
 \sum_t f_{0,t}&=aP\delta+h+b\delta,& f_{0,0}&=h+2\delta,\\
 \sum_t f_{1,t}&=aP\delta-h-b\delta,& f_{1,0}&=h.
 \end{aligned}                                                         \tag{6}
```

For $T\le t<l$, take $f_{i,t}=-(-1)^t h$; this even-length tail sums to zero. The two initial slices are signs. The entries still required after their subtraction are even of absolute value at most $a+b+2=T-1$. Hence slices $1,\ldots,T-1$ can be filled with signs independently on each representative, extending by oddness.

**Claim.** The orthogonal complement of all $G\times A$-translates of f in the space of odd functions on $\Omega\times A$ is exactly W repeated constantly on A.

To prove it, Fourier diagonalize A over the complex numbers. For the character specified by $\epsilon=\pm1,\ z^l=1$ the image of f, up to normalization, is

```math
F_{\epsilon,z}=\sum_t(f_{0,t}+\epsilon f_{1,t})z^t .
```

The A-translations allow projection to each character separately. At $(1,1)$ this is $2aP\delta$, whose translates span $W^\perp$, since P is G-equivariant. At $(-1,1)$ it is $2(h+b\delta)$; the translates span M. Indeed use n translations taking $\delta$ to a fixed orthonormal coordinate basis. The matrix formed by the corresponding translates of h has operator norm at most its Frobenius norm n, strictly below b.

For $z\ne1$, multiply by $1+z$. The result is the value of the rational vector polynomial

```math
(1+Z)\sum_{t<T}(f_{0,t}+\epsilon f_{1,t})Z^t
                         +(1+\epsilon)(Z^T-1)h .                       \tag{7}
```

The tail formula uses $z^l=1$ and T and l odd. The constant coefficient in (7) is $2\delta$ for **both** signs. Taking the same n translates, their determinant is a nonzero rational polynomial of degree at most $nT<l-1$. Thus it cannot vanish at a nontrivial l-th root of unity. This proves the claim after complexification and hence over the rationals. In particular no other Fourier mode contributes extra relations.

### 5. The required CM field in every characteristic

We construct a Galois CM field F with group $G\times A$, with p completely split, and with $c$ as complex conjugation and also as an element of inertia at some finite prime. The latter condition is needed for polarization.

**A totally real permutation field.** Construct a monic degree d polynomial over the integers whose splitting field E is totally real with Galois group $S_d$, and in which p splits completely. At three distinct large primes different from p prescribe squarefree factorizations of types

```math
(d),\quad(d-1,1),\quad(2,1,\ldots,1).
```

The indicated patterns exist over large finite fields. At p prescribe the coefficients of $\prod_{i=0}^{d-1}(X-i)$ modulo $p^{2v_p((d-1)!)+2}$. Even if $p<d$ the simple rational roots persist over $\mathbf Q_p$: the derivative at i has valuation $v_p(i!(d-1-i)!)\le v_p((d-1)!)$, and the lifted roots lie in pairwise disjoint balls by the strong form of Hensel's lemma. For instance the usual Newton iteration doubles the excess of the value valuation over twice the derivative valuation, with the derivative valuation unchanged.

Combine the congruences by the Chinese remainder theorem. To ensure real roots start with $\prod_{i=0}^{d-1}(X-Ni)$ for N a sufficiently large multiple of the joint modulus, and correct its lower coefficients by bounded representatives. After substituting $X=NY$ and dividing by $N^d$, the limit has d distinct real roots, so the same holds for large N. By [Dedekind's theorem](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=146) the Galois group is transitive, contains a cycle on all but one point and contains a transposition. It is doubly transitive, so the conjugate transpositions generate $S_d$.

**Independent sign changes.** Let $E_1$ be the degree d subfield corresponding to one point. Choose distinct odd rational primes $\eta,r\ne p$ splitting completely in E, using [Chebotarev](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=148). Choose a totally positive integer $\theta$ of $E_1$ satisfying these local conditions:

* At the primes over r it has valuation one at exactly one prime and zero at the others.
* At every prime over $\eta$ it is a unit congruent to one.
* At all primes over p it is congruent to $-\eta$ modulo p for odd p, or modulo 8 for $p=2$.

Use the ideal Chinese remainder theorem, adding a large positive rational integer multiple of the modulus to ensure total positivity. For the d conjugates $\theta_i$ over the rationals put

```math
E'=E(\sqrt{-\eta\theta_i}:1\le i\le d).
```

At primes over r the patterns of odd valuations isolate each of the d radicals in turn. Their square classes are independent, so the group over E is the full group of sign changes. The $S_d$ action lifts by permuting the chosen radicals: the independence makes their square relations a presentation over E. Thus the group over the rationals is G. Every radical is imaginary at every real embedding, so complex conjugation is the simultaneous flip c. The prime p splits completely, including for $p=2$, since the radicands are local squares. At $\eta$ all the radicands define the very same ramified quadratic extension of $\mathbf Q_\eta$: their unit factors are squares. Inertia acts by c.

**The auxiliary real factor.** Choose a fresh rational prime $\lambda$ unramified in $E'$, splitting completely in

```math
\mathbf Q(\zeta_{4l},p^{1/(2l)}).
```

In the $\lambda$-th cyclotomic field take the subfield R of degree $2l$. It is totally real because $4l\mid\lambda-1$. The prime p splits there, since it is a $2l$-th power modulo $\lambda$. Every nontrivial subfield is ramified at $\lambda$, so $R\cap E'=\mathbf Q$. Taking $F=E'R$ gives the desired field. Its conjugation is $(c,1)$ in multiplicative group notation. As R is unramified at $\eta$, this same element generates inertia there.

### 6. From the sign table to an ordinary principally polarized simple class

Write $\mathcal G=G\times A=\operatorname{Gal}(F/\mathbf Q)$, and H for the stabilizer of $(v,0)$ on $\Omega\times A$, so $\mathcal G/H$ is that set of oriented labels. We still write c for conjugation. Let $\mathfrak p$ be a prime of F over p. Some positive power is principal by finiteness of the ideal class group. Write

```math
(\gamma)=\mathfrak p^a,\qquad Q_0=p^a,\qquad
   \pi=\prod_{\substack{u\in\mathcal G\\ f(u^{-1}H)=1}}u\gamma .        \tag{8}
```

Here a denotes a new integer, not the coefficient used in §4. Since p splits completely the ideal norm of $\mathfrak p$ is p. The field norm of $\gamma$ is positive since F is CM. Oddness under c gives

```math
\pi\bar\pi=N_{F/\mathbf Q}\gamma=Q_0.
```

Thus $\pi$ is an integral Weil number. It is fixed by H, since left multiplication by H preserves the selection in (8).

The inverse in (8) fixes the direction of the action. At $w\mathfrak p$ the valuation of $g'\pi$, with $Q_0$ assigned value one, equals

```math
\frac{1+ f(w^{-1}g'H)}2.                         \tag{9}
```

Indeed among the translates of $\gamma$ exactly the factor $w\gamma$ has nonzero valuation there. Hence the slopes are all zero or one, and the centered valuation rows are exactly the translates used in §4, up to a common factor. An integral vector z on one representative of each opposite pair annihilates all these rows if and only if its odd extension is in W repeated on A. In particular $\sum z_i$ is even, since the rows before the common factor have entries $1,-1$.

There is **no residual phase**. In the product $\prod_{g'H}(g'\pi)^{z_{g'H}}$, over the chosen representatives, the exponent of each $w\gamma$ in the expression (8) is exactly $\sum z_i/2$ by (9) and the annihilation. The whole product is therefore $Q_0^{\sum z_i/2}$. Conversely any relation after any positive power must annihilate all the valuation rows. This proves equality with the saturated lattice, not just equality of rational spans.

**No collisions in any positive power.** A coincidence of two different oriented labels after powering forces a nonzero relation on at most two unoriented labels, using a coefficient 2 if the two orientations are opposite. But any nonzero element of W repeated on A has support on at least $|A|=2l>2$ unoriented labels. Hence the full orbit of every positive power has size $2n|A|$, and

```math
\mathbf Q(\pi^t)=F^H=:K\qquad(t\ge1).
```

In particular K is a CM field with real subfield $K^+=F^{\langle H,c\rangle}$. The minimal polynomial of $\pi$ is ordinary: at each prime above p there are exactly half unit roots by (9). Its middle coefficient is a unit at p since the product of all unit roots gives the unique unit term. Apply [Honda–Tate, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) to obtain an ordinary abelian variety over $\mathbf F_{Q_0}$ of dimension $g=n|A|=2nl$ with this characteristic polynomial. The polynomial remains irreducible after replacing the roots by any positive power; the variety is therefore geometrically simple.

**Principal polarization over the same field.** We use [Howe, *Kernels of polarizations of abelian varieties over finite fields*, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2). In the applicable branch, a simple finite-field isogeny class with CM Frobenius field K has a principally polarized representative if a finite prime of $K^+$ ramifies in $K/K^+$. This is a criterion on the field of the simple class, not an assertion about every lattice in it; it requires no prescribed endomorphism order. Here the inertia group at $\eta$ in F is $\langle c\rangle$, contained in $\langle H,c\rangle$ but meeting H trivially. By the tower formula for inertia, $K/K^+$ has ramification index two there. All the hypotheses hold. Take that representative. The isogeny does not change (9) or the lattice. This proves (2), including the simultaneous statement for all extension degrees.

**Optional prime-field specialization.** If the characteristic is allowed to vary, a fixed finite list of these constructions can be realized simultaneously over the prime field for a positive-density set of primes. Keep their fields fixed, and require the new prime to split completely in the compositum of the normal closures of their Hilbert class fields. By [class field theory](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=169), the primes above it in each F are principal; here one uses the Artin splitting criterion for the ordinary ideal class group. Chebotarev gives positive density. One can then take $a=1$ in (8) for each field. This is not a prime-field assertion in every prescribed characteristic.

### 7. Small parameters

The table shows the orbit vectors and one possible auxiliary prime l from §4. The dimensions here are convenient witnesses, not minimal dimensions.

```math
\begin{array}{cc|c|rrr|r|r}
 d&B&v&n&T&l&g=2nl&J_t\\ \hline
 3&1&(1,1,0)&6&23&149&1788&1\\
 3&2&(2,1,1)&12&75&907&21768&2\\
 4&1&(1,1,0,0)&12&39&479&11496&1\\
 4&2&(2,2,1,1)&48&339&16301&1564896&3\\
 5&1&(1,1,1,1,0)&40&147&5897&471760&2
\end{array}
```

In the first three rows the half vector already arrives at width B. In the fourth, four independent directions at width two still miss the half coset until width three. In the fifth, all five independent directions occur already on X, but the coset needs the square. The same integer calculation applies on every finite field extension; none of these width changes are extension degrees.
