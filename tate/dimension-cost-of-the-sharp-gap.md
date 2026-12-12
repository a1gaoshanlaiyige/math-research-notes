# How many dimensions does the sharp Tate gap cost?
## An exponential law and an exact odd-parameter minimum

> **导读**　要在角秩缺陷 d 固定时把积分生成与独立门槛的差距拉到极限，阿贝尔簇本身至少得有多大？答案在指数上精确，且 d、B 同为奇数且 B 不小于五的一段范围能给出最小维数的整数值。上界同时实现普通、几何单、主极化和所有扩域取等。本文为研究稿，未经同行评议。

The [sharp gap theorem](sharp-gap-independent-to-integral.md) [G] maximizes the integral source threshold with the angle defect and last independent threshold fixed. Its auxiliary sign table need not be small. Here we estimate the **least actual dimension of an abelian variety** attaining that maximum. In one range the dimension is exact.

### 1. Result

Use [G, §1]. Thus X is ordinary and geometrically simple in given characteristic p, over a finite base field whose cardinality may vary. The integer t denotes an extension degree of that base field. In the lattice of signed relations among the normalized Frobenius roots raised to the t-th power, d is the rank, $L_{d,t}=B$ is the last independent sup-norm threshold, and $J_t$ is the integral generation threshold. The latter is a bound on the **self-product powers** supplying the Tate classes, allowing the operations in [G]. Write

```math
J_*=\left\lfloor\frac{dB-1}{2}\right\rfloor.
```

Let $g_{\min}$ be the minimum dimension for $L_{d,t}=B,\ J_t=J_*$, with p and t prescribed. Let $g_{\rm pp}$ be the minimum with the stronger conditions of a principal polarization, a saturated relation lattice, and

```math
L_{1,u}=\cdots=L_{d,u}=B,\qquad J_u=J_*
                          \qquad\text{for all }u\ge1 .
```

By [G] both minima exist for $d\ge3$.

**Theorem.** For $d\ge130,\ 1\le B\le 2^{d/8}$, uniformly in p and t,

```math
2^{d-15}\le g_{\min}\le g_{\rm pp}\le
  \begin{cases}
     d\,2^{d-1}, & d\text{ odd},\\
     4d\,2^{d-1}, & d\text{ even}.
  \end{cases}                                                        \tag{1}
```

If B and d are both odd and $B\ge5$ in this range, then

```math
g_{\min}=g_{\rm pp}=d\,2^{d-1}.               \tag{2}
```

For $B=1$, the upper bounds in (1) can be divided by two for d odd and by four for d even. In particular for every fixed B the two logarithms to base two equal $d+O(\log d)$. The lower bound in (1) already holds for $d\ge10$ and all B. We make no claim that 130 is necessary.

The lower bound comes from a large family of half-integral corners. For the upper bound, a cyclic group, rather than all permutations, transports the row carrying the full higher-order Walsh spectrum. The other rows deliver essentially arbitrary small first-order corrections. This separates the arithmetic task of an ordinary CM type from the much larger size of a generic auxiliary group.

### 2. Many forced halves

Write $\Gamma$ for the lattice after extension of degree t. Fix independent columns $w_1,\ldots,w_d\in\Gamma$ of norm at most B and put

```math
H=\sum_i\mathbf Z w_i,\qquad K=\langle z\in\Gamma:
                                     \|z\|_\infty<J_*\rangle .
```

For $d\ge10$, $H\subseteq K\ne\Gamma$. Take a surjective character $\chi:\Gamma/K\to\mathbf Z/l$ for some prime l. Choose a uniform class in $\Gamma/H$. Write $u_i$ for its centered coordinates in the basis of the columns, modulo one, and use absolute value at the ambiguous half. Put $\Delta=dB/2-J_*$, either $1/2$ or 1. Conditional on $\chi\ne0$, every centered representative has norm at least $J_*$, hence

```math
B\sum_i(1/2-|u_i|)\le\Delta .                 \tag{3}
```

The unconditional mean of $|u_i|$ is at most $1/4$: it is the average distance to zero on a finite cyclic subgroup of the circle. If l were odd, the conditional mean would therefore be at most $3/8$, contradicting (3). So $l=2$. Conditional on the nonzero value, each coordinate is uniform on a coset of a cyclic group of some order k. The mean distance on such a coset is at most $1/4$ for k even, and at most $1/4+1/(4k^2)$ for k odd. Indeed the average as a function of the shift is piecewise linear with break points at a grid point hitting zero or one half; summing at those two shifts gives the assertion. For $k=1$ the fixed coordinate must be zero or one half, since doubling lands in the kernel.

Thus, except for coordinates identically one half modulo one on this coset, the conditional mean is at most $5/18$. By (3) the number of exceptions is at most $9\Delta/(2B)$, in particular at most four. Call the other coordinates fixed halves.

Take the $2g$ signed rows v of the column matrix, both signs included with repetitions. Fix a representative above the nonzero value of $\chi$, choosing one exceptional coordinate off the half if there is any exception. Give the fixed halves arbitrary signs. For every assignment some signed row satisfies

```math
\sum_i(B/2-u_i v_i)\le\Delta.                \tag{4}
```

All summands are nonnegative. On a fixed half, a nonzero entry with the wrong sign costs at least $(B+1)/2$; a zero costs $B/2$. Hence apart from $B=1$, d even, **no exceptions**, there are no wrong nonzero signs. In fact any exception chosen off the half has already incurred strictly positive cost. At most two fixed-half entries can be zero, so a row covers at most four assignments. This gives $2g\ge2^{d-4}/4$ in the indicated range.

**The exceptional case.** All coordinates are fixed halves. The kernel in $\Gamma/H$ is trivial and $\Gamma/H$ consists of zero and the all-half class. In particular all unit-norm relations lie in H. If these are just $\pm w_i$, then the Galois action permutes the frame up to signs. By [G, §2] it is transitive on the signed rows, so they have equal numbers of zeros. There must be a zero: if not, all pair half-sums are integral, and in every triple at least one has trivial phase, as in [G, §2]. This would give a class in $\Gamma/H$ supported in just two coordinates of the frame, a contradiction. With a zero in every row, again there cannot be a wrong nonzero sign.

Otherwise choose an additional unit relation $\sum_i z_iw_i$, with $z\in\mathbf Z^d,\ S=\|z\|_2\ge\sqrt2$. For independent uniform signs $\epsilon_i$, at least $1/48$ of all sign vectors satisfy

```math
|\epsilon\cdot z|\ge(\sqrt3/2)S .
```

Indeed the second moment is $S^2$ and the fourth at most $3S^4$; apply Cauchy–Schwarz on the part above the indicated threshold. A row with zeros covers at most four assignments. A row v without zeros can cover a sign vector in this fraction only by disagreeing in precisely one place i, since $|v\cdot z|\le1$. This requires

```math
|z_i|\ge(\sqrt3/2-1/\sqrt2)S/2>S/16.
```

There are at most 256 such places, hence at most 256 assignments per row. Consequently $2g\ge2^d/(48\cdot256)$, proving the lower estimate in (1).

### 3. Rigidity for odd d and odd B at least five

Here $\Delta=1/2$, and the exception bound in §2 is strictly less than one. Thus $\Gamma/H$ has just the all-half class besides zero. For each sign pattern (4) gives a matching row with total deficit $\sum_i(B-|v_i|)\le1$. It follows that, for every integer vector z,

```math
\left\|\sum_i z_i w_i\right\|_\infty
                      \ge B\|z\|_1-\|z\|_\infty
```

by choosing the signs of z. All relations of width at most B lie in H since $B<J_*$, and this inequality makes the nonzero ones exactly $\pm w_i$. The Galois action therefore permutes the frame up to signs. The signed rows form one orbit. Their sums are even because the all-half class is integral, so the deficit is odd. They all have exactly one entry of magnitude $B-1$ and the others of magnitude B. All $2^d$ sign patterns occur, equally often by transitivity. Thus $2^d\mid 2g$.

We next show that **every position occurs as the diminished entry**. If a position i is missed, $w_i/B$ is an integral vector. Its normalized product phase is the value of the homomorphism

```math
\mathbf Z^g\longrightarrow\overline{\mathbf Q}^{\,\times},
             \quad z\longmapsto\prod_j(\alpha_j/\sqrt Q)^{t z_j}
```

on that vector, so belongs to $\mu_B$. There cannot be two missed positions. Their two divided columns would give a homomorphism $(\mathbf Z/B)^2\to\mu_B$ with nonzero kernel, giving nontrivial odd torsion in $\Gamma/H$. With just one missed position, its divided column similarly has phase of exact order B. The column is preserved up to sign by Galois, and its coordinate sum is even since g is even and all its entries have magnitude one. Its phase therefore has at most two conjugates: there is no sign ambiguity from the square root. This contradicts $\varphi(B)>2$.

By transitivity all d positions occur with the same multiplicity, so $d\mid 2g$. As d is odd, $2g\ge d2^d$. This proves the lower side of (2).

### 4. A Walsh sign with just the first layer removed

On r signs $x=(x_1,\ldots,x_r)$, work with odd functions $D(-x)=-D(x)$. Write $N=2^{r-1}$. For an odd set S of indices set

```math
D[S]=\sum_{x/\{\pm1\}}D(x)\prod_{i\in S}x_i ,
```

summing once per opposite pair; the summands do not depend on the representative.

**Lemma.** For $r\ge128$ there is an odd function D with values $1,-1$ such that

```math
D[\{i\}]=0\quad(1\le i\le r), \qquad
          |D[S]|\ge\sqrt N/3 \quad (|S|\ge3,\ |S|\text{ odd}).          \tag{5}
```

**Proof.** Represent the pairs by $x_1=1$, and write $x_i=(-1)^{t_i}$ for the remaining bits. The odd sets now give the full Walsh basis on $r-1$ bits. Start with a sign F which is the product, on disjoint pairs of bits, of the functions $(-1)^{t_i t_j}$. If the number of bits is odd, reserve the last three and use on these the sign which is negative only at the zero triple. Each two-bit factor has all coefficient magnitudes two; the three-bit factor has magnitudes six and two. Hence all coefficient magnitudes lie between $\sqrt{N/2}$ and $3\sqrt N$.

Put $H_i=F[\{i\}],\ \rho=4r/\sqrt N$. Flip F independently at each representative x with probability

```math
p_x=\rho+(1/2-\rho)F(x)\sum_i H_i x_i/N .
```

These probabilities are between zero and $8r/\sqrt N$. The new sign has first-layer means zero and all other Fourier means equal to the old coefficients multiplied by $1-2\rho$. For one coefficient the independent centered summands are bounded by 2 and total variance is at most $32r\sqrt N$. With $T=20rN^{1/4}$ the probability of deviation above T is at most

```math
2\exp\left(-\frac{T^2}{2(32r\sqrt N+2T/3)}\right).
```

This is the elementary Bernstein estimate: for a centered variable of absolute value at most 2, bound each absolute moment of order $k\ge2$ by $2^{k-2}$ times the variance, expand the exponential using $k!\ge2\cdot3^{k-2}$, and apply exponential Markov in both directions. The sum of the displayed bounds over N coefficients is less than $1/4$ for $r\ge128$. By Markov we may simultaneously keep the number of flips below $64r\sqrt N$.

The first-layer coefficients of any sign are mutually congruent modulo four: two singleton characters differ on $N/2$ representatives, an even number. The coefficients are even, so zero or one flip suffices to make them all multiples of four. Each is now bounded by $T+2$ in absolute value.

We can correct any one of them by four in either direction without changing the others. For $i\ne1$ pair two representatives differing just at i and having opposite F-values. For $i=1$, pair representatives differing at all the other indices and having equal F-values. In either case flipping both members of an untouched pair changes just the i-th singleton, by four with a sign determined by their original common value of $F(x)x_i$. Initially at least $N/8$ pairs qualify for each i: for a paired bit the sign derivative is balanced, for a bit in the exceptional triple the sign changes on a quarter of the representatives, and for the full complement at least one two-bit factor gives a balanced derivative. The two types of qualifying pairs have counts differing by $H_i/2$ up to sign, since the other pairs cancel. Thus each type supplies at least $N/32$ pairs. For each i these pairs are disjoint. Throughout the process the number of already touched representatives is at most

```math
64r\sqrt N+1+r(T+2)/2<N/32.
```

We may always choose an untouched pair of the required type. Finally every higher coefficient has magnitude at least

```math
(1-2\rho)\sqrt{N/2}-T-2-r(T+2)\ge\sqrt N/3 .
```

Both numerical inequalities hold at 128 and the relative error terms decrease thereafter. Extend the result by oddness. This proves (5).

### 5. The small orbit and its Fourier tests

Use cyclic indices $i,j,q\in\mathbf Z/d$. A base row has weights $v_q=B$ except at a set of diminished positions, where $v_q=B-1$. Use the following sets:

```math
\begin{array}{c|c}
 d,B\ \text{both odd}&\{0\}\\
 d\ \text{odd},\ B\ \text{even}&\{1,2\}\\
 d\equiv2\bmod4,\ B\ \text{odd}&\{0,2\}\\
 \text{otherwise}&\{0,1\}.
\end{array}
```

Let $Q'=\{q:v_q>0\}$, $r=|Q'|$, $N=2^{r-1}$. Let $\Omega$ consist of all signed cyclic translates of v. Its row j has entries $v_{i-j}x_i$, with signs indexed by $I_j=j+Q'$; there are $d2^r$ oriented labels. The group

```math
G=C_2^d\rtimes C_d
```

acts by independent sign changes and cyclic shifts. The central simultaneous flip is conjugation. The translates have distinct diminished sets since $d\ge130$.

The rational span W of the d coordinate functions has the same integer preimage and widths as in [G, §3]. Here are the parity details for the smaller orbit. By sign changes the input coordinates are half-integral. Let $y_i$ be the residues of twice those coordinates modulo two, and $S=\sum y_i$. In the first case $S=y_j$ for all j. For B even two successive residues must agree. For B odd and $4\mid d$, $y_j+y_{j+1}=S$; the residues alternate, whence $S=0$ since $d/2$ is even. For B odd and $d\equiv2\bmod4$, the same equation uses step two. Summing along one of the two odd cycles gives $S=0$; the two constant values must then agree since the two lengths are odd. Thus in all cases the integral preimage is $\mathbf Z^d+\mathbf Z(1/2,\ldots,1/2)$. A coordinate unit costs B. Every nonzero integral input has cost at least B because each coordinate reaches B somewhere and the signs are independent. The half coset has minimum $J_*$, the common row sum of magnitudes divided by two.

We construct an odd sign f whose translates have orthogonal complement W, using an additional constant factor of four for d even. For now write $f_j$ for a function on the signs in row j. Translation by the sign-change group allows projection to the individual odd Walsh sets S. Its S-space has one coordinate for each j with $S\subseteq I_j$; all coordinates have the same normalization N. At S, the translate by a cyclic shift a has vector

```math
\big(f_{j-a}[S-a]\big)_{j:S\subseteq I_j}.          \tag{6}
```

In particular for $|S|\ge3$ it suffices to take the square minor with a in the same index set as j. Its diagonal is contributed by row zero.

For the singleton spaces define the matrix

```math
C_{i,q}= f_{i-q}[\{i\}],\qquad q\in Q' .
```

At one fixed output singleton $i_0$, the shift a gives the row $i=i_0-a$ of C when we identify $j=i_0-q$. Hence we need the rows of C to span the hyperplane perpendicular to $(v_q)_{q\in Q'}$. This accounts for exactly W. When an auxiliary cyclic group is present, the same tests apply separately at each of its Fourier frequencies, with **full** singleton rank at every nontrivial frequency. These projections are legitimate since the group translations are among the permitted translates.

Fix a path through the r active indices q, and for each directed edge $(q,q')$ prescribe a distinct row i of C, nonzero and different from q and $q'$. This is possible by the marriage condition: a single edge has at least $d-3$ choices, two have at least $d-2$ in their union, and three or more have all $d-1$ because no vertex lies on three edges. Equivalently, a maximal partial assignment failing to be full would have an unmatched edge whose alternating reachable edges have fewer choices than edges, contrary to these counts. The desired rows will be a common nonzero multiple of

```math
v_{q'}e_q-v_q e_{q'}                     \tag{7}
```

on these indices. They span the required hyperplane, since a vector annihilating them has all its ratios to the positive weights equal. Both nonzero entries in each such row are supplied by physical rows $j\ne0$.

### 6. Odd d: no auxiliary labels

Take $f_0=D$ from (5) on its r active signs. Every row $j\ne0$ has coordinate zero active. Among these rows choose signs $\sigma_j$ such that

```math
\sum_{j\ne0}\sigma_j v_{-j}=0.
```

For B odd the weights in this sum are all B, an even number of them. For B even the two diminished weights form a pair and the remaining $d-3$ weights are equal. Balance each group separately.

Start row $j\ne0$ with $\sigma_j x_0$ and flip it on $K_0=4B$ opposite pairs, using representatives $x_0=1$. Then $C_{0,-j}=\sigma_j(N-2K_0)$, so the zeroth row of C is perpendicular to the weights; if $q=0$ is active, $C_{0,0}=0$ by (5). For all other i we want four times (7) on the assigned rows of C and zero elsewhere. The nonzero physical rows can implement this exactly. A required entry $C_{i,i-j}$ for $i\ne0$ is given by

```math
-2\sigma_j\sum_{\text{flipped }x} x_i .
```

Thus the required column sum among the $K_0$ representatives is even of absolute value at most $2B=K_0/2$. Independently for each sign coordinate $i\ne0$ of this physical row, choose a uniform arrangement with the required sum. Any two proposed representatives agree in a coordinate with probability at most $5/8$, by counting the equal pairs in a list with at most three quarters of either sign. Since

```math
\binom{K_0}{2}(5/8)^{r-1}<1 ,
```

all representatives may be chosen distinct. This inequality follows from $B\le2^{d/8},\ r\ge d-2,\ d\ge130$.

Every higher coefficient in a row $j\ne0$ is at most $2K_0$ in magnitude, because the starting sign is a singleton. In (6) the diagonal has magnitude at least $\sqrt N/3>2dK_0$ by (5), so the indicated square matrix is strictly diagonally dominant. Thus all higher spaces are full and the singleton spaces are exactly the required hyperplanes. The odd nullspace is precisely W.

### 7. Even d: four slices

Here use the labels $\Omega\times C_4$. For a fourth root of unity $\zeta$, the functions tested in (6) are now the sums of the four slices multiplied by $1,\zeta,\zeta^2,\zeta^3$, respectively.

In row zero take the four slices $(D,D,D,-D)$, where D is as in (5), then interchange the last two values at the all-positive sign tuple and also at its opposite. At frequency one (the trivial character) the sum is $2D$, so (5) still applies. For each nontrivial frequency the singleton coefficients of this physical row are all

```math
2D(\mathbf 1)(\zeta^3-\zeta^2).                    \tag{8}
```

With valuation at two normalized by $v_2(2)=1$ in the Gaussian field, (8) has valuation two at $-1$ and $3/2$ at either primitive fourth root.

In any other row j choose a small set $R_j$ of opposite pairs. On them use an odd sign identical on all four slices. On the complement use any one active singleton times the time sequence $(1,1,-1,-1)$. At the trivial character we want eight times (7) on the assigned rows of C and zero on all other entries. Each contribution of eight to one singleton is made as follows. Choose two opposite-pair labels represented by x and y differing by the sign flip of that coordinate only. Give them opposite values, so the signed test in that coordinate sums to two or minus two before multiplication by four, while every other singleton cancels. Extend by oddness. Repeating on disjoint labels suffices: there are at most $dB$ such pairs of labels needed in a row, since each entry $C_{i,i-j}$ is at most $8B$ in magnitude. Each target flip gives a perfect matching of N labels, with $2dB<N/2$. Greedy choice therefore works. In particular $|R_j|$ is even and at most $2dB$.

At the trivial character a higher coefficient off row zero is consequently at most $8dB$. The selected matrix in (6) again has strictly dominant diagonal since $2\sqrt N/3>8d^2B$. All the numerical comparisons here and in §6 follow already from $N\ge2^{d-3},\ B\le2^{d/8},\ d\ge130$.

At nontrivial characters the constant slices on $R_j$ contribute zero. The complement contributes a multiple of $1+\zeta-\zeta^2-\zeta^3$ by an **even** integer to every odd coefficient, since $N-|R_j|$ is even. Thus every off-diagonal entry is zero at $-1$ and has valuation at least $5/2$ at the primitive fourth roots. For singletons the diagonal (8) has strictly smaller valuation. For higher coefficients the diagonal equals (8) plus

```math
(1+\zeta+\zeta^2-\zeta^3)D[S-j].
```

For a primitive fourth root the coefficient in parentheses has valuation one, and $D[S-j]$ is even; the diagonal still has valuation $3/2$. At $-1$ the diagonal is nonzero by (5), since the second term has magnitude at least $2\sqrt N/3$ and (8) has magnitude four. In all cases the selected square matrix is invertible, by diagonal form or by dividing each row by its diagonal and reducing at the Gaussian prime over two. This proves fullness at all nontrivial characters. The complete nullspace is W repeated on the four slices, with the same sup norm and integral preimage.

### 8. Arithmetic realization and dimension

Here are the details ensuring these are actual dimensions, not only bounds for a finite permutation model. Obtain a totally real cyclic field of degree d with p split by choosing a fresh prime $\lambda$ splitting in $\mathbf Q(\zeta_{2d},p^{1/d})$, then taking the degree d subfield of $\mathbf Q(\zeta_\lambda)$. This is the same [Chebotarev](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=148) construction as in [G, §5]. In this field choose the totally positive integer $\theta$ of that section: valuation one at just one place over a new split prime and zero at its peers; congruent to one at all places over another odd split prime $\eta$; congruent to $-\eta$ at all p-adic places modulo p or modulo eight for $p=2$. Adjoining the d radicals $\sqrt{-\eta\theta_i}$ for its conjugates gives exactly $C_2^d\rtimes C_d$. The isolated odd valuations give independence. Conjugation is simultaneous sign change, p splits, and at $\eta$ conjugation generates inertia. For even d add one disjoint real cyclic quartic with p split using a fresh conductor as above, so the group and its label action are precisely those used in §7.

Apply [G, §6], with the new sign f and with the stabilizer of one oriented label. Explicitly in the Galois CM field F just constructed take a generator $\gamma$ of a principal positive power $\mathfrak p^a$ above p. For the pointed label o take the product of $u\gamma$ over group elements u with $f(u^{-1}o)=1$. This gives an integral $p^a$-Weil number with all centered valuation rows given by translates of f. Exactly as in [G, (8)–(9)], in a relation with signed vector z the exponent of each individual translate of $\gamma$ is $\sum z_i/2$; hence the entire integral nullspace has trivial phase after every positive power.

There are no collisions. Any nonzero input to W has a nonzero coefficient on some active row. Holding the other signs there fixed shows that at least half the N opposite pairs in that row have nonzero value. Thus no relation after powering can be supported on at most two labels. The field of every positive power is exactly the field fixed by the point stabilizer. The ordinary irreducible polynomial gives a geometrically simple isogeny class by [Honda–Tate, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5). Conjugation at $\eta$ fixes no oriented label, so the CM field of the simple class ramifies over its real subfield at a finite prime. [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) gives a principally polarized representative over that same finite base field; no prescribed endomorphism order is needed.

The dimension is the number of unoriented labels, $dN$ for odd d and $4dN$ for even d. When $B>1$ one has $N=2^{d-1}$. When $B=1$, r drops by one or two as stated in §1. The integer computation of §5 proves all the simultaneous threshold assertions. This finishes (1) and (2).
