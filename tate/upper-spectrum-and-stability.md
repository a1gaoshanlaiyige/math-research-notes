# An interval with gaps in the Tate source spectrum
## A unique quadratic bottleneck and its behaviour under all field extensions

> **导读**　固定特征与维数，算术 Tate 源幂在最大值以下并非每个整数都能取到。较高的一段只允许几个等差数列，由一对 Frobenius 轨道和一个二次特征控制。这里也判定哪些扩域保留这些值。本文为研究稿，未经同行评议。

For an abelian variety $X/\mathbf F_Q$ of dimension g and characteristic p, let $J(X)$ be the least positive j such that the rational $\ell$-adic arithmetic Tate classes on powers through j generate those on all self-powers. The operations allowed are linear combinations, cup products, homomorphism pullbacks and homomorphism pushforwards over the base field. Here $\ell\ne p$. We assume that the Frobenius splitting field K is abelian over the rationals. We neither assume isotypy nor require the field of definition to be prime.

The maximum of $J(X)$ is known in this setting from [The arithmetic source threshold in every dimension](complete-dimension-law.md), abbreviated [A]. We ask which numbers **below** that maximum can occur. Set

```math
w=\begin{cases}6&p\equiv1\bmod3,\\4&p\equiv5\bmod12,\\2&\text{otherwise},\end{cases}
 \qquad
 C_p=\begin{cases}12&p=3,\\8&p=2,\\6&p\ge5,\end{cases}
 \qquad
 c=\begin{cases}w/2&w\ge4,\\3/2&w=2,\end{cases}
 \qquad T=\max(C_p,\lceil cg\rceil).
```

Set $\mathcal E_p=\{4,6\}$ if $p\equiv1\bmod12$, and $\mathcal E_p=\{w\}$ otherwise. These are precisely the possible orders exceeding c of a root of unity in an imaginary quadratic field split at p. In the exceptional residue class both the Gaussian and the Eisenstein fields split at p.

**Theorem 1 (the entire upper interval).** For fixed p and **exact** dimension g, the possible thresholds strictly above T are precisely

```math
\{ea:\ e\in\mathcal E_p,\quad a\in\mathbf Z,\quad T<ea,\quad a\le g-3\}.         \tag{1}
```

Every value on the right occurs on a principally polarized example. In particular, when $w(g-4)>T$ the second largest value is $w(g-4)$, not $w(g-3)-1$.

**Theorem 2 (stability).** Every value above T is forced by just two Frobenius orbits and a unique quadratic character. Section 2 gives a necessary and sufficient arithmetic test, using an integral projection and a finite phase group. The larger orbit is not pure quadratic. The other orbit is either ordinary elliptic or has dimension at least three and is also not pure quadratic. If

```math
J(X)=ea>T,\quad e\in\mathcal E_p,\qquad h=g-a ,
```

as given by the test below, then the larger orbit has dimension at least $g-h+2$, the remaining orbits together have dimension at most $h-2$, and the sum of the slope defects on the larger orbit, counted with multiplicity on the positive side of the character, is at most $(h-1)/2$.

Write $J_t=J(X_{\mathbf F_{Q^t}})$. For **any** X under consideration and any $t\ge1$,

```math
J_t>T\quad\Longleftrightarrow\quad J(X)=ea>T\ \text{by the test and}\ \gcd(t,e)=1;
 \qquad\text{in that case } J_t=J(X).                                    \tag{2}
```

Moreover, for $J(X)=ea>T$ with this test value of e one has

```math
\frac{ea}{\gcd(e,t)}\ \le\ J_t\ \le\
                 \max\left(T,\frac{ea}{\gcd(e,t)}\right).
```

In a smaller interval at the top there is **no loss even below T**. For example, if $g\ge1024$ and $h\le g/(1+\max(4,w))$, then

```math
J_t=J(X)/\gcd(e,t)\quad\text{for all }t.           \tag{3}
```

Neither T nor the sufficient numerical cutoff in (3) is asserted optimal.

As an illustration, in dimension 100 and characteristic seven, $w=6$ and $T=300$. The full list above 300 is $306,312,\ldots,582$: the intervening integers are excluded. A field extension of degree five preserves any value in that list. Degree two takes every such value out of the list. In characteristic thirteen the same interval also contains the multiples of four from 304 through 388. A value in both progressions does not by itself specify the behaviour under a cubic extension: one must know which character supplied it.

## 1. Signed coordinates and rational generators

We recall [A], §§2–4, to specify what is measured by the test. Use one oriented label per pair of conjugate nonreal roots $\alpha_\lambda$, and each real root separately. Let $b_\lambda$ denote its Frobenius multiplicity. For a signed integral vector v put

```math
\theta(v)=\prod_\lambda(\alpha_\lambda/\sqrt Q)^{v_\lambda},
          \qquad \|v\|=\max_\lambda |v_\lambda|/b_\lambda .
```

Let $\mathcal V$ be the even-sum integral valuation kernel: the normalized product has valuation zero at every p-place and the coordinate sum is even. Its phase $\theta(v)$ is in $\mu(K)$ by evenness, the support of the finite valuations and Kronecker's theorem. The exact lattice $L=\ker(\theta|_{\mathcal V})$ has full rank in this kernel. Real coordinates may equivalently be taken modulo two, with the harmless double-coordinate generators included. By the [signed-count criterion](mixed-abelian-characteristic.md), $J(X)$ is the least positive integer bounding the widths of generators of L.

A rationally spanning exact family of width at most T and normalized row totals at most $2T$ suffices for generation through T. Take a basis from it and subtract nearest integral multiples from any exact lattice element. The exact remainder then has width at most T. We will also do this on subspaces and on affine translates after subtracting a specified rational representative.

For a nonsupersingular orbit i let $V_i$ be the abelian Galois group acting faithfully on that orbit, $2d_i=|V_i|$, $g_i=b_i d_i$ its dimension, and write the group additively. Complex conjugation is denoted by $\iota$. Write $F_i(v)$ for the centered slope of the translate by $-v$ of a chosen representative, namely twice its p-slope minus one. A character is active if its Fourier coefficient in $F_i$ is nonzero. Active characters are odd under $\iota$. They factor through the quotient on which the decomposition group acts trivially, since the slopes do. We regard them as characters of $G=\operatorname{Gal}(K/\mathbf Q)$. The valuation equations are the vanishing of the sum of the convolutions $v_i*F_i$, one scalar equation per active character; signed coordinates extend antisymmetrically to $V_i$. The supersingular coordinates give a separate rational summand.

For a quadratic active character $\chi$, orient positives by $\chi=1$ and put

```math
A_i^\chi=b_i\sum_{\chi(v)=1} F_i(v),\qquad
             P_i^\chi(x)=\sum_{\chi(v)=1} x_i(v).
```

Changing the root representative can change signs; we use absolute values where appropriate. Then $A_i^\chi$ is integral of parity $g_i$, and $|A_i^\chi|\le g_i$; equality means $F_i=\pm\chi$, called pure quadratic. These facts follow from the [local-degree condition](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) as in [A], (3). The equation for this character is

```math
\sum_{i:\ \chi\text{ active}}
                     \frac{A_i^\chi}{g_i}P_i^\chi(x)=0.                   \tag{4}
```

For two orbits i,j with shared active characters, take the quotient U cut out by all these characters together, $N=|U|=2m$, with projections $\rho_i,\rho_j$. Put

```math
D_i=g_i/m,\qquad A_i(u)=b_i\sum_{\rho_i(v)=u} F_i(v),\qquad
        z_i=b_i A_j\circ\rho_i,\quad z_j=-b_j A_i\circ\rho_j .             \tag{5}
```

The pair vector z is zero elsewhere. The entries of $A_i$ are integers of absolute value at most $D_i$, all congruent to $D_i\bmod2$, and similarly on j. The vector z is even and solves the valuation equations by commutativity of convolution. Its phase belongs to the field of U, in which p splits completely. Its m translates up to overall sign give, at each shared active character, a nonzero relation between the two participating terms.

Together with the internal kernels (the inactive odd characters on each orbit), these pair families span the valuation kernel rationally. More precisely, it is enough at each frequency that the retained edges connect all incident vertices: after scaling by the nonzero Fourier coefficients, edges give the differences spanning a sum-zero hyperplane. This can be checked over a splitting field, since each retained translate span is Galois-stable under translations and thus decomposes by frequencies. On the quotient by the internal kernels only the shared frequencies contribute.

## 2. The exact arithmetic test

Look for a quadratic character $\chi$ and orbit j with

```math
w|A_j^\chi|>T.                              \tag{6}
```

There is at most one such pair. Indeed it requires $|A_j^\chi|>g/2$, so j is unique. For two different odd quadratic characters on j one has

```math
|A_j^\chi|+|A_j^{\chi'}|\le g_j .
```

To see this, orient by any section modulo complex conjugation. After choosing overall signs the two characters agree on just half the section and cancel on the other half. Use $|F_j|\le1$.

The following three conditions are necessary and sufficient for $J(X)>T$.

1. The pair in (6) exists. Precisely **one** other orbit i has $\chi$ active, and the only active character shared by i and j is $\chi$.
2. Write $A_i=A_i^\chi,\ A_j=A_j^\chi,\ P_j=P_j^\chi$ for this test. The positive generator q of $P_j(\mathcal V)$ satisfies

```math
q=g_j|A_i| .                               \tag{7}
```

3. For the corresponding vector z of (5) with $m=1$, let e be the number of roots of unity in the field F of $\chi$. Require $e|A_j|>T$, and require that the phase $\theta(z)$ have order e, coprime to $|R|$, where

```math
R=\theta(\mathcal V\cap\ker P_j).
```

In this case $J(X)=e|A_j|$. In particular $e>c$, so $e\in\mathcal E_p$. Equivalently conditions 2 and 3 say that $e|A_j|>T$ and

```math
P_j(L)=e g_j|A_i|\mathbf Z.                     \tag{8}
```

The test uses integral linear algebra for (7), not just the dimension of a rational kernel. The group R can be read from phases of any integral basis of the even valuation kernel with $P_j=0$.

Here is the equivalence. Put $\Gamma=\theta(\mathcal V)$, $r=|R|$. The map $\Gamma/R\to\mu(K)$ given by raising to r is injective, since a subgroup of order r in the roots of unity is the full group of r-th roots. Its image lies in the imaginary quadratic field F of $\chi$: an element of $\ker\chi$ fixes $P_j$, hence acts trivially on $\mathcal V/(\mathcal V\cap\ker P_j)$, and therefore trivially on $\Gamma/R$. Thus

```math
[P_j(\mathcal V):P_j(L)]=|\Gamma/R|\le|\mu(F)|\le w.             \tag{9}
```

The equality on the left uses the homomorphism sending $P_j(v)$ to $\theta(v)\bmod R$. Also $q\mid g_j|A_i|$ by z. Equality in (8) forces $q=g_j|A_i|$ and $|\Gamma/R|=|\mu(F)|=e$. Then z gives a generator of the quotient in (9), and $\theta(z)$ itself belongs to $\mu(F)$. Consequently its order is e and it meets R trivially, which is condition 3. The converse follows by the same argument.

## 3. A uniform budget for all but the quadratic edges

For every nonsupersingular orbit i the internal kernel has an exact rational basis of individual width at most six and normalized row total at most $3g_i$. Indeed for $b_i=1$ and at least two active characters, the count in [Rigidity](rigidity-and-minimal-degree.md), §5, is $3r_i+4$, where $r_i\le d_i-2$ is the number of inactive odd characters. Each nonquadratic primitive block of order h costs at most three times $\varphi(h)$ by [A], §4; the quadratic blocks cost at most six, four, then two each, giving the stated bound. With a single active character use the path construction, of total at most twelve, and for $d_i=1,2,3$ use the respective bounds $0,6,6$ from [A], §4. For $b_i\ge2$ the bound $(4r_i+8)/b_i$ of [A], (10), suffices as $r_i\le d_i-1$. The supersingular summand separately has width at most $C_p$ and row total at most twelve by [A], §§1–2.

If $m=1$, multiply (5) by its phase order, at most w. This gives cost at most $w|A_j^\chi|$ on i, both individually and in row total, and likewise with i,j exchanged. We need the following sharper simultaneous estimate at all other edges.

**Pair lemma.** For $m\ge2$, the entire rational translate span in (5) has an exact spanning family with individual cost on i at most $c g_j$ and normalized row total at most $2c g_j$, and the same bounds with i,j exchanged.

For $w\ge4$ use [A], §5: the corrected translates have individual cost at most $wD_j$ and total cost at most $wg_j$, as required. Suppose $w=2$. The split field of U contains neither a primitive third nor a primitive fourth root. If the order of the phase is odd, correct all translates by $2I-\sigma$ where $\sigma$ squares their phases. The individual and total costs are at most $3D_j,\ 3g_j$.

If $m=2$ and the phase order is even, it is at most two. Indeed any larger order would force the field of U to be $\mathbf Q(\mu_5)$ by cyclotomic degrees. For a generator S of U the vector $(I-S)z/2$ is integral and even, and $(I+S)(I-S)z/2=z$ since $S^2=\iota$. The phase of z is therefore a square in $\mu_{10}$, hence odd. This is the argument of [Rigidity](rigidity-and-minimal-degree.md), §4. For order at most two, multiplication by the order suffices for every m.

It remains to treat $m\ge3$ and even phase order exceeding two. Pair up the m translates as far as possible. For each pair $z_h,z_k$ use

```math
v_\pm=(z_h\pm z_k)/2.
```

They are integral by the parity of $A_i,A_j$, and even. For the latter assertion use the same section of U modulo $\iota$ to orient both orbits. Translating on this section permutes the entries and flips signs on some number b of them. The sum of a half-difference of two translates on side i has parity $bD_iD_j$, where b counts the sign flips of the relative translation. This is because the fibre and multiplicity give the factor $D_i$ and all values being translated have parity $D_j$. Side j has identical parity. The half-sum follows by adding back an even translate. Their phases belong to the field of U.

Exactly one of the two phases has even order: their product is the phase of $z_h$, and the two-part of the roots of unity is just $\{\pm1\}$. On every odd-order member apply $2I-\sigma$, with $\sigma$ squaring odd-order phases. On every even-order member, including a possible unpaired translate, apply $3I-\tau$, with $\tau$ cubing phases. These automorphisms exist since the field of U is Galois and its cyclotomic subfields admit the prescribed automorphisms.

**Why the mixed corrections still span.** In the formal real space with one orthonormal basis vector per translate modulo sign, G acts by signed permutations. The map to the actual translate span is equivariant and surjective. The half-sums and half-differences, and the possible singleton, give an orthogonal basis in the formal space. Let P and Q be the orthogonal projections onto the odd and even groups of these vectors, respectively. The correcting operator there is

```math
2P+3Q-\sigma P-\tau Q .
```

It is invertible: the first two terms together have least singular value at least two, and $\|\sigma P+\tau Q\|\le\sqrt2$ by orthogonality of the inputs. Thus the images still span, whether or not the actual translates were independent. The data are rational, so real spanning is sufficient.

At each row of i the two uncorrected entries have sum of absolute values at most $D_j$ after normalization, by $(|a+b|+|a-b|)/2=\max(|a|,|b|)$. Their main terms therefore cost at most $3D_j$ together and their two shifted terms at most $2D_j$ together. The singleton costs at most $4D_j$. The row total is at most

```math
\big(5\lfloor m/2\rfloor+4(m\bmod2)\big)D_j\le3g_j .
```

The individual bound $4D_j\le3g_j/2$ also holds. This proves the pair lemma.

In particular the internal and pair budgets add to at most $2cg$ on each nonsupersingular row, even without discarding any redundant edges. **Only individual quadratic edges** can cost more than T.

## 4. A bottleneck must be unique

First work with L. The same upper-bound argument also applies to any intermediate lattice

```math
L\subseteq L'\subseteq\mathcal V,              \tag{10}
```

since all the rational spanning vectors just constructed still belong to it and all rounding remainders stay inside it.

If (6) fails, all the individual costs already fit. Suppose (6) holds. Only edges incident to j and sharing just $\chi$ can have individual cost above T. If there is a neighbour sharing $\chi$ and another active character with j, discard **all** the expensive edges. Indeed the $\chi$-vertices other than j still form a clique connected to j by that neighbour. No other frequency loses any edge. The argument following (5) proves spanning. If j is incident to no other vertex at $\chi$, there is no expensive edge to begin with.

We may thus suppose the set S of neighbours of j at $\chi$ is nonempty and each shares only $\chi$ with j. Discard all edges from j to S. The remaining exact family spans

```math
W_0=\mathcal V_{\mathbf Q}\cap\ker P_j .
```

Indeed the graph at $\chi$ is now isolated at j, with the other vertices still a clique. All other frequencies retain their original relations. Choose a basis from the remaining family. The lattice $L'\cap W_0$ is generated through T by rounding. In addition, on any orbit $i\in S$ the basis has row total at most $2c(g-g_j)$, since its entire edge to j is missing. On j it has row total at most $2c(g-\sum_{i\in S}g_i)$.

For each $i\in S$ let $Z_i$ be the vector (5) on that edge, times **the order of its phase**, with sign chosen to have positive j-projection. Denote this order by $e_i\le w$. Then

```math
P_j(Z_i)=e_i g_j |A_i|,\qquad
                \text{costs on i,j are } e_i|A_j|,\ e_i|A_i| .             \tag{11}
```

Here and below $A_i$ refers to $\chi$. The order of a phase need not divide w; the inequality alone is being used.

Let d be the positive generator of $P_j(L')$. If $d<P_j(Z_i)$, then $\lambda=d/P_j(Z_i)\le1/2$. Take an integral lift of d in $L'$, subtract the rational representative $\lambda Z_i$, and round the difference in the chosen basis of $W_0$. After adjustment the lift has cost on i at most

```math
w|A_j|/2+c(g-g_j)\le cg ,
```

and similarly on j at most $w|A_i|/2+c(g-g_i)\le cg$. Elsewhere it fits by the usual row estimate. The adjusted lift generates the quotient, so generation through T follows.

Assume next that $d=P_j(Z_i)$ for every $i\in S$, and that $S$ has at least two members $i,i'$. Use the rational representative $(Z_i+Z_{i'})/2$. The estimate on each of the two small orbits is unchanged, and on j the representative costs at most $w(g_i+g_{i'})/2$. The two missing edges in the basis budget absorb this amount. Thus again T suffices.

It follows that a value above T requires a single i and equality $d=e_i g_j|A_i|$. If $e_i|A_j|\le T$ this vector and the basis remainder family already suffice. Otherwise $e_i>c\ge w/2$, so $e_i$ must equal the full order $e=|\mu(F)|$. For $L'=L$ we have proved necessity of (8) and the test.

Conversely, under the test, any generating set has a member with nonzero j-projection. By (8) and (4), the absolute value of its i-projection is at least $e g_i |A_j|$, so its normalized width is at least $e|A_j|$ by averaging over i. The vector $Z_i$ attains this width and generates the projection. The zero-projection lattice is generated through T. This proves $J(X)=e|A_j|$.

Neither side of this transfer can be a pure orbit of dimension larger than one. For instance, if j is pure, orient so $A_j=g_j$. Put $b_i$ on all oriented i-labels and put $-A_i$ on just one oriented j-label. This is even since $A_i\equiv g_i\bmod2$, and solves the valuation equations because j sees only its sum, and the constant vector on i sees only $\chi$. Its projection contradicts (7) when $g_j>1$. Interchanging i,j gives $q\le g_j$ if i is pure, again contradicting (7) when $g_i>1$. An orbit of dimension at most two sharing this character is automatically pure since $A_i\ne0$ and has parity $g_i$.

Orient j so that $A_j=a>0$. Its slope defects on that side sum with multiplicity to $\delta=(g_j-a)/2$, a positive integer by nonpurity and parity. This proves the dimension and defect assertions, including $a\le g-3$.

## 5. Base extension, including collisions of labels

Before merging any labels, the exact lattice for the t-th powers of the roots is

```math
L_t^*=\{v\in\mathcal V:\theta(v)^t=1\}.
```

This is an intermediate lattice as in (10). Aggregate equal labels, switching signs for opposite orientations. A resulting real label uses the sum modulo two. This maps $L_t^*$ onto the true exact lattice after extension, with real coordinates taken modulo two. Indeed any signed count below lifts by assigning its full count to one preimage label; inversion of a normalized root simply negates its signed exponent, and parity is preserved. The aggregation cannot increase normalized width, since multiplicities add (and when a conjugate pair becomes real both multiplicities contribute). Any omitted double-real-coordinate generators have width at most one.

It follows from §4 that if $J_t>T$, then the same unique pair and the same maximal projection (8) are necessary for $L_t^*$; hence they are necessary for L as well, since $L\subseteq L_t^*$ and L already contains $Z_i$.

Assume the test of §2 holds. By (7), z projects to a generator of $P_j(\mathcal V)$, up to sign, and $\theta(z)$ has order e prime to $|R|$. Thus

```math
P_j(L_t^*)=\frac{e}{\gcd(e,t)}g_j|A_i|\mathbf Z.          \tag{12}
```

Indeed the phase of a lift of the m-th multiple of this primitive valuation projection is $\theta(z)^m$ times an element of R. After raising to t the two groups still have coprime orders. A multiple of z itself therefore gives the minimal positive projection. The upper bound in Theorem 2 follows by adjoining that multiple to the generators in $W_0$.

The lower bound also survives aggregation. If two original labels coalesce up to conjugation, their centered valuation columns agree up to sign and hence have the same active characters. No third orbit shares $\chi$. The two orbits i and j cannot coalesce with each other either, by (7): subtract the two corresponding oriented labels, taking their sum instead if needed. This even valuation relation has j-projection of absolute value one, less than $g_j|A_i|$. No nonsupersingular label becomes real. Finally any identifications **within** i or j preserve the orientation given by $\chi$, since the nonzero $\chi$-coefficient has the same sign for all positive translates. Thus both projections in (4) pass unchanged to the merged lattice. Averaging on i in (12) proves the lower bound. Since $e/2\le c$, all assertions in (2) follow.

## 6. The smaller interval with an exact extension law

Continue with the same pair and $a=|A_j|,\ h=g-a$. Set $u=g-g_j$, $L_0=\max(4,w)$, so that $h=u+2\delta$. We improve the bound for the kernel of the j-projection uniformly in t. All the generators below are already exact over the original field; the rounding remainder need only be exact in $L_t^*$.

Keep the internal and pair families away from j, and omit its edge to i. For any other orbit k sharing characters with j, the character $\chi$ is not active on k. In the pair formula (5) projecting to their common quotient U, subtract the dominant sign character from $F_j$ before computing $A_j(u')$, where $u'\in U$. Thus replace $F_j$ by $F_j-\chi$, using the sign giving $A_j^\chi=a>0$. If $\chi$ does not factor through U, the modification sums to zero on each fibre and has no effect. If it factors, the change in the k-vector is a multiple of the inactive character $\chi$, hence internal to k. It has even coordinate sum: $g_k$ is even, since the vanishing of the quadratic projection on k and the parity calculation for (5) imply $0\equiv g_k\bmod2$. Explicitly the change has absolute value $b_k D_j$ on each of its $d_k$ positive labels. The modified move therefore still lies in $\mathcal V$, still has phase in the field of U, and its translates contribute exactly the same relations modulo internal kernels. On the j-side the $\chi$-projection of every move remains zero because $\chi$ is inactive on k.

Now

```math
b_j\sum_{\chi(v)=1}|F_j(v)-1|=2\delta .
```

It follows by the triangle inequality, summing first on fibres, that the uncorrected row total and individual bound on k are both at most $2\delta$; the antipodal half-sums here can equivalently be computed as half the full absolute sums. On j both bounds are at most $g_k$. Apply (2) of [A] for $w=6$ and $3I-\sigma$ for $w\le4$, at cost at most $L_0$.

The nonsupersingular rows off j now have total at most $2cu+2L_0\delta\le L_0 h$. On j the **external** total is at most $L_0u$. Individual costs of all these vectors are at most $\max(C_p,L_0 h)$. The internal rational basis on j has individual cost at most six. For its contribution use independent unbiased rounding to adjacent integers, rather than always choosing a nearest integer. There are at most $d_j$ such coefficients; at each fixed row the random residual is a sum of independent centered terms with interval lengths at most six. Therefore with positive probability every j-row simultaneously has internal error at most

```math
H(g)=\sqrt{18g\log(4g)} .
```

Indeed the exponential bound at one row is $2\exp(-H(g)^2/(18d_j))$, and there are at most $d_j\le g$ rows. For this bound, the log moment-generating function of a centered variable of interval length b starts with value and derivative zero and has second derivative at most $b^2/4$, by the variance bound under exponential tilting. Sum these bounds and optimize the exponential Markov estimate. Round all other coefficients to nearest integers; a basis can first include the entire j-internal basis and then be completed from the other vectors.

Consequently $L_t^*\cap W_0$ is generated through

```math
\left\lceil\max\{C_p,L_0h,H(g)+L_0u/2\}\right\rceil.         \tag{13}
```

If $g\ge1024$, then $H(g)\le2g/5$, by direct substitution and monotonicity of $\log(4g)/g$. When $h\le g/(1+L_0)$, we have $L_0h\le a$ and $a\ge4g/5$. Thus the quantity (13) is at most the integer a. The minimal lift in (12) and the lower bound after aggregation prove (3).

## 7. Realizing every value in the interval

Take any e and a on the right of (1). Put $g_0=a+3$, which is at least five since $ea>C_p\ge6$. Use the two-factor examples of [Two factors change the scale](mixed-abelian-characteristic.md), §8, [Two inert conductors](two-inert-conductors.md) and [Two split conductors](two-split-conductors.md), in dimension $g_0$. They have $J=ea$, and after an extension of degree t have $J=ea/\gcd(e,t)$. For $p\equiv1\bmod12,\ e=4$, use the Gaussian choice in the even-dimensional construction and in the split-conductor proof in odd dimension. That proof uses only that p splits in $\mathbf Q(i)$, the norm-p prime is distinct from $1+i$, and the two rational square classes of 2 and p are independent there. The last phase is the odd power of $(1-i)/(1+i)$, of order four regardless of the splitting of p in the Eisenstein field. Thus it applies unchanged to this case.

Here is why one can also insist on **exactly** g dimensions. The displayed constructions use a splitting field $K_0=F E$ with E totally real cyclic of two-power degree, possibly trivial. Thus $K_0$ contains at most two imaginary quadratic subfields. A base extension of degree five preserves the constructed threshold because $5$ is prime to e. The new field contains $\mathbf F_{p^5}$. Over that subfield there are ordinary elliptic curves with traces

```math
1,2,4\quad(p\text{ odd}),\qquad 1,3,5\quad(p=2).
```

These satisfy the Weil bound and are prime to p, so the usual quadratic polynomial and the local-degree condition give the stated elliptic curves. Their three imaginary quadratic fields are distinct. For odd p, two numbers $4p^5-a_0^2$ for the indicated traces $a_0$ differ by at most fifteen, whereas two distinct multiples of squares in the same positive square class this large differ by more than fifteen. At two the numbers are $127,119,103$, with distinct square classes.

Choose one of these fields outside $K_0$. The corresponding elliptic curve stays ordinary with this field after base extension: the two slopes are distinct. Add $g-g_0$ copies over the new base field. Their signed coordinate must vanish, since the new quadratic character does not occur in the original splitting field. Thus the exact lattice is unchanged with this zero coordinate added. The product still admits a principal polarization and has abelian splitting field. This gives every value in (1). The converse follows from §4. ∎
