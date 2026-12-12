# One Galois module, many integral source powers
## The complete gap interval over a common field, and equal-metric counterexamples

> **导读**　同一数域、同一维数、同一 Galois 模和同一个指数二子格，积分源幂仍能取遍允许的所有严格缺口。再看加强版：把从 Frobenius 坐标继承的欧氏内积也固定，仍有不同答案。第 5 节给出可用六阶行列式核对的 72 维例，最后用一次模三切割把它们分开。本文为研究稿，未经同行评议。

The [sharp gap theorem](sharp-gap-independent-to-integral.md) [G] bounds the cost of integral generation after the last independent relation appears. Does the abstract integral relation lattice, with its Galois action, determine where in that interval the answer lies? What if one also knows the first generating subgroup, its entire quotient, or the natural Euclidean metric?

The **embedding in Frobenius coordinates** matters. We give the full interval with one fixed module and one fixed first subgroup. We also give families with different thresholds even when the Euclidean metrics are isometric. These are two distinct statements. The whole interval need not come with the same metric.

### 1. Two simultaneous statements

As in [G, §1], X is an ordinary geometrically simple abelian variety over a finite field of size Q in a prescribed characteristic p. Select one Frobenius root $\alpha_i$ from each pair on first cohomology. After a **field extension of degree t**, put

```math
\begin{aligned}
 \Gamma_t&=\{z\in\mathbf Z^g:\prod_i(\alpha_i/\sqrt Q)^{tz_i}=1\},\\
 S_{h,t}&=\{z\in\Gamma_t:\|z\|_\infty\le h\},\qquad
 H_{h,t}=\langle S_{h,t}\rangle_{\mathbf Z}.
 \end{aligned}
```

Here g is the dimension of X. The rank d is the angle defect. The independent thresholds $L_{i,t}$ are the least h with $\operatorname{rank}H_{h,t}\ge i$, and $J_t$ is the least positive h with $H_{h,t}=\Gamma_t$. By the [signed-count criterion](quadratic-extension-amplification.md), §1, the latter is the integral source threshold for rational Tate classes under cup products, linear combinations, and homomorphism pullbacks and pushforwards. In particular h counts **self-product copies**.

Fix $d\ge3,\ B\ge1$ and suppose the integer interval

```math
B+1\le k\le \left\lfloor(dB-1)/2\right\rfloor           \tag{1}
```

is nonempty. The omission of k equal to B is intentional: we prescribe a nontrivial quotient.

**Theorem A.** There is a family $X_k$, one for each k in (1), all principally polarized, ordinary and geometrically simple of the **same dimension**, over the **same finite field** in the prescribed characteristic. Their Frobenius numbers $\pi_k$ generate the **same Galois CM field F** even after arbitrary positive powers. For every t,

```math
L_{1,t}=\cdots=L_{d,t}=B,\qquad J_t=k
                                  \quad\text{on } X_k .
```

Their saturated integral relation lattices are identified, equivariantly for absolute Galois, with one module

```math
\Lambda=\mathbf Z^d+\mathbf Z(1/2,\ldots,1/2).
```

In these identifications the sets $S_{B,t}$ are all exactly zero and the signed coordinate units in the parameter space. In particular

```math
H_{B,t}=\mathbf Z^d,\qquad
                         \Gamma_t/H_{B,t}=C_2                         \tag{2}
```

with the same inclusion and quotient action. When $B=1$, for every $h<k$ one even has

```math
S_{h,t}=\{x\in\mathbf Z^d:\|x\|_1\le h\}.             \tag{3}
```

Thus two members agree on these entire additive configurations up to the first of their respective thresholds, not including it. Distinct k give geometrically nonisogenous examples, since any geometric isogeny descends to some finite extension and preserves the thresholds there.

**Theorem B.** There are also simultaneous families as above in which the identifications of $\Lambda$ are isometries for the **induced coordinate inner products** and the ratio of the largest to the smallest $J_t$ is arbitrarily large as the parameters vary. Within each family, d, B, F, g and the base field are all fixed. In particular:
* In defect three one can take $B=9,\ g=72$, with $J_t=10,11$.
* At $B=2,\ d=7$ one can take $J_t=3,4$ with equal metric.
* For arbitrary $B\ge2$ and positive even m one can take $d=3+mB^2$ and

```math
J_t=B+\frac{(m-j)B+j B^2}{2},\quad j=0,\ldots,m.        \tag{4}
```

The ratio in (4) is $(2+mB)/(2+m)$. We do not assert a ratio unbounded in this construction if B itself is fixed.

The inner product here is inherited from $\sum z_i z_i'$ in the g unoriented Frobenius coordinates, not an arbitrary choice on the abstract module. Reversing representatives is orthogonal. All root multiplicities are one, so including those multiplicity weights makes no change. Using both oriented members and odd extensions doubles all these inner products. We are not identifying the embedded lattices by signed permutations of their ambient coordinates; that would preserve the sup norm and force identical thresholds. Nor are we identifying the cohomological multiplicities of corresponding grades.

### 2. A single regular action

Write $P=S_d$ for the symmetric group on the d positions and $G=C_2^d\rtimes P$ for the signed group. Its central simultaneous sign flip is denoted c. For any nonnegative integer vector v satisfying

```math
\max v_i=B,\quad \gcd_i(v_i)=1,\quad
  \sum v_i=2k>2B,\quad
        0<\#\{i:v_i\text{ odd}\}<d,                                  \tag{5}
```

add a common auxiliary finite group A, specified later, acting on its regular set. Use the **regular** oriented labels $G\times A$, even when some image rows coincide. On them define

```math
\Phi_v(x)(u,a)=(uv)\cdot x,\qquad x\in\mathbf Q^d .          \tag{6}
```

This is odd under c. Select one label per opposite pair, giving $g=|G||A|/2$ coordinates. The real row action is the usual signed action; in particular left translation of functions identifies the Galois action in parameter space with the same signed permutation representation for all v. The auxiliary factor acts trivially there.

The integral preimage of (6) is exactly $\Lambda$. Flipping signs and using the gcd gives $2x_i\in\mathbf Z$. Let $y_i=2x_i\bmod2$. The sum of the y on every subset of size equal to the number of odd entries is zero modulo two. Comparison after exchanging one index makes the y constant. Conversely a constant parity is sufficient.

By independent signs the norm in this lattice is

```math
\|\Phi_v(x)\|_\infty
                      =\max_{\sigma\in P}\sum_i(\sigma v)_i |x_i|.       \tag{7}
```

Every nonzero integer input costs at least B. Only signed units cost at most B among nonzero integral inputs: one can place a largest weight on any chosen index and a second positive weight on any other. A multiple of one unit has the stated cost directly. The least cost outside $\mathbf Z^d$ is k by summing the weights at the all-half vector. Since these units and this half vector generate $\Lambda$, (2) and the threshold assertion follow.

Finally the Gram matrix of (6), computed on the d coordinate units, is

```math
\left(\frac gd\sum_i v_i^2\right) I_d.        \tag{8}
```

Here the scalar multiplies the identity: independent signs kill off-diagonal entries and transitivity makes the diagonal entries equal. This gives a direct test for the isometry in Theorem B.

### 3. Varying the first moment and keeping the second

For each k in (1), take the first two coordinates of v equal to $B,B-1$. Distribute $2(k-B)+1$ units among the remaining $d-2$ positions, at most B in each; (1) guarantees capacity. This gives (5), in particular entries of both parities. When $B=1$ the row has exactly $2k$ ones, so (7) is the sum of the largest $2k$ absolute values of x. For integral x and $h<k$, support of size at least $2k$ is impossible at width h. Thus (7) is the full one-norm for an admitted integer x. The half coset has not yet appeared, proving (3).

For (4) use the initial three entries $B,B-1,1$, then m blocks of length $B^2$. In j of the blocks put all ones and in the others put a single B and zeros. Since m is even the sum is even. The gcd and both parities are automatic. The squared sum

```math
\sum_i v_i^2=B^2+(B-1)^2+1+mB^2
```

does not vary at all. By (8) these are genuine equivariant isometries of the integral relation lattices. For B even the same rule also works for odd m. Taking $B=2,\ m=1$ gives the seven-dimensional **parameter spaces** with weights

```math
(2,2,1,1,0,0,0),\qquad (2,1,1,1,1,1,1).
```

Both have squared sum ten, but the sums are six and eight. The actual abelian varieties need not have dimension seven.

The smallest possible defect for a nontrivial gap is three by [G, §1]. Already there we can take

```math
v=(9,9,2),\qquad v'=(9,7,6).                  \tag{9}
```

Both have squared sum 166. For $x\in\mathbf Z^3$ the first nonzero width is nine, and outside $\mathbf Z^3$ the three absolute values are at least one half. Thus the additional coset first occurs at ten and eleven respectively. In §5 we give a small realization of just this pair. We do not claim its dimension is minimal.

### 4. Realizing an entire list with one Weil field

This step applies to any finite list of vectors as in (5), with the same d. It explains why the field, the dimension and the Galois actions really agree. In particular the equal-metric subfamilies can be included in a list containing one witness for every k in (1). No claim of equality of metrics across the entire list is made.

**Sign table.** Apply [G, §4] to the odd functions on the **regular** set G rather than the orbit without repetitions. Here are the checks for this use. With $n=|G|/2$, the Gram matrix of the columns on G alone is $c_v I_d$, where $c_v=n\sum v_i^2/d$ is a positive integer. If $P_v$ projects onto the orthogonal complement of those columns and $\delta$ is the odd spike at the identity, then

```math
P_v\delta(u)=\delta(u)-(uv)\cdot v/c_v .
```

The vector $2c_v P_v\delta$ is even integral of sup norm at most $2c_v$. Since this projection is equivariant and the translates of $\delta$ are a signed basis, the translates of this vector span the required complement on G.

Choose an odd $T\ge\max_v(2c_v+2n+3)$, a prime $l>\max(d,nT+1)$, and $A=C_2\times C_l$, the same for the list. In the two time rows of [G, (6)] use an odd sign h negative at the identity. Prescribe sums $2c_vP_v\delta\pm(h+2n\delta)$, with initial terms $h+2\delta,h$, respectively, and the common alternating tail from T on. The parity and magnitude bound just proved allow filling the intermediate slots, independently at each pair. The trivial auxiliary character gives the desired complement. The other sign at trivial l-frequency is cyclic because the translates of h have matrix norm at most n against the term $2nI$. At every nontrivial l-frequency, [G, (7)] gives after multiplication by $1+Z$ a polynomial translate matrix of degree at most T with constant coefficient $2I$. The determinant cannot vanish at the root of unity since $nT<l-1$. Thus, for every v in the list there is an odd sign $f_v$ on $G\times A$ with translate annihilator precisely (6).

**Common field.** By [G, §5] take a Galois CM field F with group $G\times A$ in which p splits completely and conjugation c generates inertia at another finite prime. In detail, the first factor is obtained from a totally real symmetric splitting field, split at p, by independent negative radicals, all the same ramified square class at an auxiliary odd split prime. The real cyclic factor is obtained at a fresh conductor. These choices depend on the group and p, not on v. They also work with $A=C_3$ in §5 below: there one takes a fresh prime conductor $\lambda$ split in $\mathbf Q(\zeta_6,p^{1/3})$ and uses the cubic cyclotomic subfield. It is real and split at p, and disjointness follows from total ramification at the fresh prime.

Use one prime $\mathfrak p$ over p and one generator $(\gamma)=\mathfrak p^a$, setting $Q=p^a$ for every member. On writing $\mathcal G=G\times A$, take

```math
\pi_v=\prod_{u\in\mathcal G:\ f_v(u^{-1})=1}u\gamma .
```

The calculation in [G, §6] gives $\pi_v\bar\pi_v=Q$, with ordinary slopes on the regular labels. At $w\mathfrak p$ the centered valuation of $u\pi_v$, normalized to signs, is $f_v(w^{-1}u)$. An integral signed vector z annihilating those rows gives exponent $\sum z_i/2$ on **each** factor $w\gamma$ in its multiplicative relation. In particular there is no root-of-unity error. The relation lattices after all positive powers are exactly (6) on $\Lambda$, and saturated.

The auxiliary group has at least three elements in both constructions. Each nonzero relation has support on at least that many unrelated pairs of oriented labels by repetition, so no two distinct roots can have the same positive power, nor can opposite orientations collide. There is no nonidentity stabilizer. Hence $\mathbf Q(\pi_v^t)=F$ for every t, not merely isomorphic subfields, and the Frobenius polynomial stays irreducible after taking powers. [Honda–Tate, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) gives an ordinary geometrically simple class of dimension $g=|\mathcal G|/2$. The finite inertia c ramifies F over its real subfield. [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) supplies a principally polarized representative of each simple class over the same finite base field. This uses a field criterion, not a claim about every order or every lattice in a class.

### 5. A six-by-six certificate in defect three

Here is a direct sign construction for (9) with $A=C_3$. It gives actual dimension $8\cdot6\cdot3/2=72$. The Gram matrix in both cases is $3984 I_3$.

Write a permutation j as $q\mapsto bq+h$ modulo three. Order the six permutations by $b=1,-1$, and within each by $h=0,1,2$. Write the regular oriented label as $(x,j,t)$, with $x=(x_0,x_1,x_2)$ the signs applied **after** j and t modulo three the auxiliary index, not a base extension in this table. In row j the columns of (6) therefore have values $x_i v_{j^{-1}i}$. Specify the odd sign on representatives

```math
(+++),\quad(++-),\quad(+-+),\quad(+--).
```

The A and B columns below refer to the first and second vectors of (9), respectively. Each entry in the following array lists the three auxiliary signs for one such representative, in increasing t. Negative representatives use opposite values.

```math
\begin{array}{c|cccc|cccc}
  j&A_1&A_2&A_3&A_4&B_1&B_2&B_3&B_4\\ \hline
 1,0&+++&---&-+-&---&+-+&---&+++&+++\\
 1,1&+--&+++&+++&+++&-++&++-&---&++-\\
 1,2&+++&+-+&-+-&---&+++&--+&+--&+--\\
 -1,0&-++&+++&---&---&+++&++-&---&-++\\
 -1,1&+++&---&+++&-+-&---&---&+++&---\\
 -1,2&-++&+++&+++&+++&-+-&++-&---&-++
\end{array}                                                         \tag{10}
```

Projecting to a character of the independent sign changes separates the four odd Fourier sets on three letters. They are the three singletons, all conjugate, and the full triple. At an auxiliary cube root of unity z, the translate matrices for the singleton zero and the triple respectively are

```math
\begin{aligned}
 M_{a,j}(z)&=\frac12\sum_{x:\,x_0=1} x_{a^{-1}0}
                          \sum_{t=0}^2 f(x,a^{-1}j,t)z^t,\\
 N_{a,j}(z)&=\frac12\sum_{x:\,x_0=1} x_0x_1x_2
                          \sum_{t=0}^2 f(x,a^{-1}j,t)z^t .
 \end{aligned}                                                       \tag{11}
```

Indeed a left translation by a permutes the sign coordinates and replaces j in the evaluated function by $a^{-1}j$. Renaming the signs in the sum gives (11), since both odd factors change sign on replacing a representative by its opposite. The harmless factor one half keeps the entries small.

For checking the arithmetic, let $M^\circ$ delete row and column three, numbering from one. At $z=1$, multiplication of $M(1)$ by

```math
(v_0,v_2,v_1,v_0,v_1,v_2)^{\mathsf T}
```

gives zero. The four small determinants are as follows, with the last two reduced modulo $z^2+z+1$:

```math
\begin{array}{c|rr|rr}
  v&\det M^\circ(1)&\det N(1)&\det M(z)&\det N(z)\\ \hline
 (9,9,2)&-288&-64&29+19z&5+3z\\
 (9,7,6)&168&27440&123-96z&-85-96z
 \end{array}                                                        \tag{12}
```

A shorter nonsingularity test for the last two columns is reduction modulo 97 at $z=35$, where $35^2+35+1=0$ in the residue field. The two pairs of residues are $(15,13)$ and $(61,47)$. The tables verify that the only annihilator is the chosen singleton line at each singleton at trivial auxiliary frequency, precisely (6). Hence §4 applies.

### 6. What a remnant of the cut can and cannot say

For every member and every modulus N, the saturated lattice is a direct summand of $\mathbf Z^g$. Therefore the quotient of the image of $\Gamma_t$ modulo N by the image of $H_{B,t}$ is

```math
\Gamma_t/(H_{B,t}+N\Gamma_t)
                     \simeq C_2/NC_2 .
```

Even all these quotients with their transition maps agree. In the [actual diagonal tests](one-isogeny-and-the-actual-gaussian-cut.md), §§4–6, the limiting full-rank index loss at level B is two for every member. This is a statement about the limiting ratio and abstract quotient, not about all finite-power ranks. For example, the class of the half vector becomes visible in the unsimplified coset count exactly at k. The [zero-grade reconstruction](zero-grade-reconstruction.md) also uses information not present in (2) or (8). What the degree of a source power measures here is when a nontrivial coset first meets the **coordinate cube**, not its order or the Euclidean shape of the lattice.

**One cut which separates the equal-metric pair.** Take the full signed relation codes modulo three for (9), and use the same two unoriented labels on one side: the identity and the permutation exchanging coordinates zero and one, both at auxiliary index zero and with all signs positive. In the parameter basis $e_0,e_1,(1,1,1)/2$, the two rows modulo three for the first code are both $(0,0,1)$; for the second they are $(0,1,2)$ and $(1,0,2)$. Their complement still has all row types, by the three auxiliary slices. Thus the complement projection is injective and the [ordinary coordinate cut](gaussian-cuts-and-tate-source-powers.md), §2, has rank three versus nine. Equality of the abstract data does not imply equality of the coordinate cuts.
