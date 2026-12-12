# Avoiding prescribed primes in a Tate-source jump
## Disjoint pairs, cyclic edges and descent through a non-normal field

> **导读**　给定任意扩域次数 t>1，能否要求阿贝尔簇的维数与整个 t 互素，而不只是与其中一个素因子互素？可以。在一组正密度的这种维数上，即使全部 Frobenius 根永不合并，生成所有幂上的算术 Tate 类所需的源幂仍可从一增长到维数的平方根量级。本文为研究稿，未经同行评议。

Can the difficulty of generating Tate classes on self-powers increase by a square-root factor over a **composite** extension, while the dimension is coprime to its degree? Prime extensions were treated in [A sharp coprime jump](sharp-coprime-jump-for-every-prime.md), abbreviated **SP**. Merely applying that result to a prime divisor need not work: one must keep **all** the forbidden primes out of the dimension, not only the one which acts on the classes.

Use $J_t(X)$ for the least positive j such that the arithmetic Tate classes on $X,\ldots,X^j$ generate those on all powers after base extension of degree t. We use rational $\ell$-adic cohomology away from the characteristic, linear combinations, cup products and pullback and pushforward by homomorphisms over the indicated field. Intermediate powers are unrestricted; arbitrary correspondences are not inputs.

**Theorem.** Let $\Sigma$ be a nonempty finite set of primes with least member r. There is a fixed integer c prime to every member of $\Sigma$ such that for all sufficiently large m prime to r, in dimension $g=cm$ one has ordinary principally polarized geometrically simple examples over a positive-density set of prime fields with

```math
J_t(X)=1\ \ (r\nmid t),\qquad
   J_t(X)=J_r(X)\asymp_\Sigma\sqrt g\ \ (r\mid t).                       \tag{1}
```

Distinct Frobenius roots stay distinct under every positive power. A common positive-density set of primes works for any finite list of the allowed m.

Taking m prime to all of $\Sigma$ gives a positive-density set of dimensions avoiding every prescribed prime. In particular (1) answers the question affirmatively for every extension degree greater than one. The upper order is sharp by [Quadratic extension amplification](quadratic-extension-amplification.md), §2.

**Proof strategy.** The three constructions use different finite sets of labels for Frobenius roots, equations and character values. Section 1 specifies what is needed from these sets. At two, a character which exchanges a pair of edges carries a parity obstruction, and a non-normal field makes a class-group obstruction disappear. At primes at least five we exploit a difference of edge counts on a cyclically labelled subset. At three it is essential to mark a vertex and turn the lattice around. Sections 4–7 give the common passage to actual prime fields.

## 1. Finite data

Use $G=S_n$, three transitive G-sets $\Lambda=G/H,\Delta=G/D,\Omega=G/B$, and a homomorphism $\chi:B\to\mathbf F_r$ onto the additive group. In each set write the subgroup for the reference point. We require $H\subseteq D$ and a subgroup $T\subseteq H\cap B$ for the arithmetic descent in §§5–6. All columns and matrices below are rational until a lattice is specified. The subscript $(r)$ denotes localization at r. Use a lattice M with G-action, $U=M\otimes\mathbf Q$, and G-equivariant maps

```math
X:\mathbf Z^\Lambda\to M,\qquad R:\mathbf Q^\Lambda\to\mathbf Q^\Delta,
 \qquad f:U\hookrightarrow\mathbf Q^\Delta .
```

The map R is integral at r and preserves coordinate sums. The sum of the coordinates of $f(u)$ is zero. Define

```math
\begin{aligned}
 M_1&=X(\mathbf Z^\Lambda),& M_0&=X(\ker R\cap\mathbf Z^\Lambda),\\
 N&=\{u:f(u)\in R(\mathbf Z^\Lambda)\},&
 N_0&=\{u:\exists z\in\mathbf Z^\Lambda,\ Rz=f(u),\ Xz=0\}.
 \end{aligned}
```

These are full lattices with

```math
(M_1)_{(r)}=(M_0)_{(r)}=M_{(r)}
             \subset (N_0)_{(r)}=N_{(r)},\qquad
                  [N_{(r)}:M_{(r)}]=r .                              \tag{2}
```

Take representatives $k_j$ for $j\in\Omega$ and $s(g,j)=\chi(k_{gj}^{-1}g k_j)$. We use a nonnegative H-fixed integral vector S on $\Omega$ and put

```math
A e_{gH}=gS,\qquad
     \epsilon(gH)=\sum_{j\in\Omega} S_j s(g,j).
```

It will be checked that the latter is well defined. The required factorizations are

```math
A=A_\Delta R,\qquad A_\Delta f=0,\qquad
  \epsilon=\epsilon_\Delta R\pmod r,\qquad
  \delta(u):=\epsilon_\Delta f(u):N_{(r)}/M_{(r)}
                          \overset{\sim}{\longrightarrow}\mathbf F_r . \tag{3}
```

Here $A_\Delta$ is rational, $\epsilon_\Delta$ is a row over the residue field, and $f(N_{(r)})$ is integral at r. In particular $Az=0$ and $\epsilon z=\delta(u)$ whenever $Rz=f(u)$ with z integral. The subgroup T need not act trivially on the whole label set: it fixes the reference points, a crucial distinction at two.

## 2. At two: the order of the two edges

Write $P_\Sigma=\prod_{s\in\Sigma}s$. Take

```math
\beta=4\prod_{s\in\Sigma,\ s>2}s,\qquad \gamma=P_\Sigma^k,
    \quad d=\gamma+2,\qquad n=\beta+d
```

with k so large that $s^k>\beta+2$ for all $s\in\Sigma$, and $8\mid\gamma$. Thus $n\equiv6\bmod8$. The labels $\Lambda$ are ordered pairs $(C,L)$ of disjoint subsets of sizes $\beta,2$; the reference subsets are the first $\beta$ points and the next two. The labels $\Delta$ are just the C's. The number

```math
|\Lambda|=\binom n{\beta+2}\binom{\beta+2}2
```

is prime to all of $\Sigma$. The first factor is 1 modulo s by Lucas's theorem since $\gamma$ is a multiple of $s^k$; the second is odd and is 1 modulo every prescribed odd prime.

Use $M=\{u\in\mathbf Z^n:\sum u_i=0\}$ and

```math
(Rz)_C=\sum_L z_{C,L},\qquad f(u)_C=\sum_{i\in C}u_i,\qquad
              X e_{C,L}=\frac\gamma2\mathbf1_L-\mathbf1_{(C\cup L)^c}.
```

Differences within a C-fibre give $M_0=(1+\gamma/2)M$: swap one member of L and choose C disjoint from the points swapped. Thus $M_0$ has odd index. Differences of C's show that f is injective and that N consists of vectors in U whose coordinates agree modulo the integers with common class killed by both n and $\beta$. This gives index two at two. For $u\in N$, putting $z_{C,L}=f(u)_C/\binom d2$ is a lift integral at two with $Xz=0$, by symmetry within the complement. This proves (2).

Let $\Omega$ be the matchings of two disjoint unordered pairs. Use the reference matching $\{\{1,2\},\{3,4\}\}$. The character $\chi$ records exchange of the pairs, not their internal flips. Put $T=\langle(1\,3)(2\,4)\rangle$. Order the two pairs at each matching by placing the pair containing its least point first; choose $k_j$ respecting this order. Thus $s(g,j)$ records the change in order.

For a given C assign a matching weight $w_{22}$ if one pair lies in C and the other outside, $w_4$ if all four points lie in C, and zero otherwise. Write $c_1=d/2,\ c_0=-\beta/2$ and choose

```math
m_{22}=\binom{n-4}{\beta-2},\qquad m_4=\binom{n-4}{\beta-4},\qquad
        w_{22}=c_1 m_4,\qquad w_4=-(c_1+c_0)m_{22}.
```

Both weights are odd by Lucas's theorem: the complementary lower indices in the two binomials are $\gamma$ and $\gamma+2$, respectively. Add a common constant large enough to make all weights nonnegative. Use these columns for $A_\Delta$, and the reference column for S.

To check $A_\Delta f=0$, write $C^\circ=(n/2)\mathbf1_C-(\beta/2)\mathbf1$, equal to $c_1,c_0$ inside and outside C. We have $\langle C^\circ,u\rangle=(n/2)f(u)_C$. At a fixed matching the weighted sum of the $C^\circ$'s vanishes on each of its four points by

```math
(c_1+c_0)m_{22} w_{22}+c_1m_4 w_4=0.
```

The other coordinates agree and the total is zero. The constant weight adds nothing.

The residue only depends on C. Indeed for each transposition stabilizing the reference C, exchanged matchings contribute in equal pairs by the cocycle law, while a fixed matching cannot have its two edges exchanged by a single transposition. Such transpositions generate D. This also proves the uniform addition has zero contribution, using all transpositions. For $w_4$, on any four-point set two of the three matching orders change when the least point changes, and none otherwise. The only contribution is therefore

```math
\epsilon_\Delta(C)=\#\{\text{one pair in C, one outside, with the
               least of the four outside C}\}\pmod2,
```

since the reference C precedes its complement.

Lift this row to integers and form $V=\sum_C\epsilon_\Delta(C)C^\circ$. Modulo two it is invariant: the cocycle difference under g is a linear combination of the rows of $A_\Delta$, already shown to annihilate these columns. Its first coordinate modulo two is

```math
3\binom{n-1}4\binom{n-5}{\beta-3}=1\pmod2.       \tag{4}
```

Indeed C must contain 1, the quartet must avoid 1 and the least point of the quartet must lie outside C; choose two of the other three points for C. Both binomials are odd since $n\equiv6\bmod8$ and $n-5=\gamma+\beta-3$. Hence every coordinate of V is odd and $\sum V_i=0$. Pairing with an integral u gives an even integer, whereas for half-integral u with every coordinate in $\frac12+\mathbf Z$, it gives $\sum (u_i-\frac12)=-n/2$ modulo two. Since $n/2$ is odd, this proves (3).

## 3. Odd least prime at least five: a cyclic edge transfer

Choose n large with

```math
n\equiv 2r+1\bmod r^2,\qquad n\equiv r+1\bmod s
                    \quad(s\in\Sigma\setminus\{r\}).
```

Write $I=\mathbf F_r$ for the first r points, $a=n-r$ for the number outside, and h for translation by 1 on I, fixing the rest. Use

```math
H'=S_a,\qquad H=D=B=\langle h\rangle\times H',\qquad
   \Lambda=\Delta=\Omega=G/H,\qquad T=1,\qquad \chi(h)=1,\quad\chi(H')=0.
```

Here $|\Lambda|=n(n-1)\cdots(n-r+1)/r$ is prime to $\Sigma$, since only $n-1$ among these factors is divisible by r, exactly once, and each larger s is greater than $r+1$.

Let $\mathcal E$ be the unordered pairs. Use the kernel M of the incidence matrix $D_2:\mathbf Z^{\mathcal E}\to\mathbf Z^n$ sending a pair to the sum of its endpoints. Use the ordinary dot product. Then $M^*/M$ has order r at r, the radical of $M/rM$ is the constant line, and the translates of any c in M with nonconstant reduction span $M_{(r)}$. Here are details. We have

```math
D_2D_2^{\rm t}=(n-2)I_n+\mathbf1\mathbf1^{\rm t}.
```

The determinant has valuation one. The incidence map is surjective at r by differences of edges and invertibility of two. Orthogonal projection of the ambient unimodular lattice onto U gives $M^*_{(r)}$, with kernel the image of $D_2^{\rm t}$ over the localized integers. Hence the discriminant quotient identifies with the cokernel of $D_2D_2^{\rm t}$ there. The constant vector belongs to the radical since $n-1$ is divisible by r and $D_2^{\rm t}\mathbf1=2\mathbf1$. Finally the alternating four-edge squares span M: for each $i<j$ with $i\ge2,j\ge4$, pair i and j with two distinct smaller partners outside the pair, then alternate across these two choices. The pair $\{i,j\}$ is the unique largest term in the resulting square and there are $\binom n2-n$ such pivots. This gives a unit triangular minor of full rank. Applying two differences $1-\text{transposition}$ to c produces a square times its pairing with c. Some such pairing is a unit at r, and all squares are conjugate up to sign.

Take $C_+\in M^H$ supported on I with coefficients 1 on differences $\pm1$, $-1$ on $\pm2$ and zero otherwise. Take $C_-\in M^H$ with weights $u,v,w$ on the internal, crossing and external edges respectively, satisfying

```math
(r-1)u+av=0,\qquad rv+(a-1)w=0 .
```

We can choose integral coefficients with v a unit at r: $a-1\equiv r\bmod r^2$. Then $u\equiv v,\ w\equiv-v\bmod r$. Both vectors are nonconstant modulo r. Set

```math
f(x)_{gH}=\langle x,g C_+\rangle,\qquad X e_{gH}=g C_- .
```

The average J of the right actions of the multipliers $\mathbf F_r^\times$ of I on $\Lambda$ commutes with G. Together with the global coordinate average $J_0$, put $R=1-J+J_0$. It is an idempotent integral at r preserving totals. The maps satisfy $Rf=f,\ XR=0$: multiplying the differences on I averages $C_+$ to zero and fixes $C_-$; neither vector has a global invariant component. Thus $M_1$ and $M_0$ both equal M locally at r, using $1-R$ for the second assertion. The condition $f(x)$ integral at r is exactly $x\in M^*_{(r)}$, and $z=f(x)$ then supplies a local lift with $Xz=0$. This proves (2).

### An orbit sum without stabilizer multiplicity

Let $\omega$ range over permutations moving exactly one point of I to the exterior. Define

```math
D_\omega=\sum_{j\in H'\omega H/H} k_j C_+\in M^{H'} .
```

We use each coset once. The stabilizer $H\cap\omega H\omega^{-1}$ lies in $H'\cap\omega H'\omega^{-1}$: an element must preserve both r-sets, hence fix their exceptional points on each side, so neither cyclic component can occur. Consequently the orbit in this sum has size a. Its restriction to I is a times a copy of $C_+$ with all edges at one vertex erased.

Those restrictions span over $\mathbf Z_{(r)}$ the entire augmentation lattice of edges on I. Their totals are zero. Their degree vectors are nonconstant modulo r (the erased vertex has degree zero and its former neighbours have degrees of both signs). Transposition differences therefore generate the whole augmentation lattice of vertices under the degree map. The span also contains all alternating squares on I. Otherwise the pairing of the erased vector with every square would vanish modulo r; by the same triangular basis in r points and surjectivity of incidence at r, its entries would be $x_i+x_j$. The isolated vertex would force all other edges equal, contrary to the erased vector, including at $r=5$. Applying two transposition differences as above proves the square claim. Restriction to I is injective on $U^{H'}$: the finite degrees determine each common exterior crossing coefficient, and the exterior degree then determines the common external coefficient.

Put $d\in\mathbf Z^{\mathcal E}$ equal to $-a$ on $\{0,1\}$, 1 on each edge joining 0 or 1 to the exterior, zero elsewhere. Its degree vector is zero on I and constant 2 outside. Thus $(1-h)d\in M^{H'}$, and its restriction to I has total zero. By the preceding argument, after multiplying d by an integer prime to r we have

```math
(1-h)d=\sum_\omega t_\omega D_\omega,\qquad t_\omega\in\mathbf Z,
                  \qquad \sum_e d_e\not\equiv0\bmod r.                  \tag{5}
```

Use

```math
S^0=\sum_\omega t_\omega\mathbf1_{H\omega^{-1}H/H},\qquad
       A^0 e_{gH}=gS^0,\qquad \epsilon^0(g)=\sum_j S^0_j s(g,j).
```

The latter vanishes on H. On each orbit $H\omega^{-1}H/H$, its point stabilizer in H maps trivially to $\mathbf F_r$ after conjugating into H at that point, by the intersection calculation. Thus one may choose representatives on this orbit by translating $\omega^{-1}$ by H so that every stabilizer discrepancy has zero character. Changing representatives does not change the orbit sum for elements of H. The cocycle law gives descent to $G/H$.

The reference coordinate of $A^0 f(x)$ pairs x with $\sum_{j=0}^{r-1}h^j\sum_\omega t_\omega D_\omega=0$, since inversion exchanges the two double cosets and the H-orbit is the disjoint union of those r translates of the $H'$-orbit. Hence $A^0 f=0$. Now

```math
\begin{aligned}
 V&=\sum_{gH}\epsilon^0(g)\,g C_+\\
  &\equiv\sum_{x\in G/H} k_x\sum_{j=0}^{r-1} j h^j(1-h)d\\
  &\equiv\sum_{gH'\in G/H'}g d
     =2(n-2)(n-3)\cdots(n-r+1)\left(\sum_e d_e\right)\mathbf1
                         \pmod r.                                     \tag{6}
 \end{aligned}
```

For clarity, in the first equality modulo r, fix an orbit term and write its input labels as $i=u_i\omega^{-1}H,\ u_i\in H$. Expand

```math
s(k_y,i)=\chi(k_{k_y i}^{-1}k_y u_i\omega^{-1})
                        -\chi(k_i^{-1}u_i\omega^{-1}).
```

The second part vanishes upon summing $k_y C_+$ over y. Fix the output $x=k_y i$. Then $k_x^{-1}k_y u_i\omega^{-1}=v\in H$ and $k_y C_+=k_x v\omega C_+$. As y varies here, $v\omega H$ runs once over $H\omega H/H$; i is forced by x and y. The character of v is independent of representative by the intersection calculation. Splitting into $h^j H'$-orbits gives the first congruence. The second uses $\sum jh^j(1-h)=\sum h^j$ modulo r. The last scalar is the ratio $|G/H'|/\binom n2$, prime to r. This proves that V is nonzero in the radical; pairing a lift in M with the dual lattice gives a nonzero map on $M^*_{(r)}/M_{(r)}$.

To obtain (3), take $A=d_1 A^0 R+c_1\mathbf1\mathbf1^{\rm t}$, first clearing all denominators with $d_1>0$ prime to r, then choosing $c_1$ to make the entries nonnegative. Take $S=Ae_H$ and $A_\Delta=A$. The uniform addition has zero character since the full sum of the cocycle is a homomorphism $S_n\to\mathbf F_r$. For the other term,

```math
\epsilon(gH)=d_1\left(\epsilon^0 R e_{gH}
                               -\epsilon^0 R e_H\right)\pmod r
```

by applying the cocycle law to each translated column of $A^0$. Thus $\epsilon_\Delta$ can be taken as $d_1\epsilon^0$ minus a constant row, since R preserves sums. Its pairing with f is the unit multiple of (6) required in (3).

## 3A. At three: flag differences and the dual lattice

At three there are no two different unoriented distances on the cyclic triple. The remedy is to mark one vertex in each triple and use a second, exterior point to distinguish the two copies of the representation. We will take a dual lattice: the smaller lattice comes from summing three entries, while the detecting character sees an **alternating** coordinate.

Take $n\ge14$ with $n\equiv5\bmod9$ and $n\equiv4\bmod s$ for every prescribed $s>3$. Mark $I=\{0,1,2\}$, a point b' outside I and $\eta_0=n-4$ remaining points. Let h be the cycle $(0\,1\,2)$. Use

```math
H=D=\langle h\rangle\times S_{n-4},\qquad
     B=\langle h\rangle\times B',\qquad B'=S_{n-3},\qquad T=1 ,
```

with the symmetric groups acting on the indicated complements. Give B the character $\chi(h)=1,\ \chi(B')=0$. Then $\Lambda=\Delta$ consists of a cyclically ordered triple A and a point b' outside it (allowing both to vary), and $\Omega$ just the cyclically ordered triples. The size $n(n-1)(n-2)(n-3)/3$ of $\Lambda$ avoids $\Sigma$.

A flag $i;j,k$ consists of three distinct points with $j,k$ unordered. Let $M_F$ be the lattice of integral flag arrays v satisfying

```math
v(i;j,k)+v(j;k,i)+v(k;i,j)=0,\qquad
                           \sum_{k\ne i,j}v(i;j,k)=0 .                 \tag{6a}
```

For an oriented triple A and $b'\notin A$, define $t(A;b')$ on the triples $\{i,j,b'\}$ for $i\to j$ in A by the respective values $1,-1,0$ with marked point $i,j,b'$; take zero elsewhere. Our reference vector is

```math
C_+=\sum_{e\notin I\cup\{b'\}} t(I;e)-\eta_0\,t(I;b')\in M_F^H .
```

In (6a) the two cyclic neighbours cancel for a fixed external point, and the exterior weights sum to zero for an internal pair.

**Generation at three.** The translates of $C_+$ span $(M_F)_{(3)}$. Indeed changing the distinguished exterior point gives the differences
$t(A;b')-t(A;c')$ multiplied by the unit $-(n-3)$. These differences span $M_F$ integrally. We include the rank and pivot calculation.

First the rank of $M_F$ is $n(n-2)(n-4)/3$. After imposing the triple conditions in (6a), a rational dependence $(d_{ij})$ of the ordered-pair conditions means that $d_{ij}+d_{ik}$ is unchanged by all permutations of $i,j,k$. Thus $d_{ik}-d_{jk}$ is independent of the admissible k. These row differences are additive by using a column outside any given three row indices; hence $d_{ik}=a_i+b_k$ off the diagonal, with $2a_i-b_i$ constant. This gives n independent parameters, since the decomposition has one scalar redundancy. The rank is therefore $2\binom n3-n(n-1)+n$.

For the pivots temporarily number the points $1,\ldots,n$. Choose distinct $i,j,k$ with $j<k,\ i>j$. Take a and c to be the first and second points outside these three and require $a<j,\ c<k$. Use the difference $t((i,j,a);k)-t((i,j,a);c)$; its unique largest flag is $i;j,k$ with unit coefficient, ordering first by marked point and then lexicographically by the increasing remaining pair. There are

```math
2(n-4)+\sum_{k=5}^n\sum_{j=2}^{k-1}(n-j-1)
                            =n(n-2)(n-4)/3
```

choices: for $k=4$ we require $i>4$; otherwise $k\ge5,\ j\ge2$ suffice besides the stated order. The unit triangular minor proves generation.

**The two channels.** Let $U=\operatorname{Hom}(M_F,\mathbf Q)$ and define

```math
F_0(v)_{A,b'}=\sum_{\{i,j\}\subset A}v(b';i,j),\qquad
      X=F_0^{\rm t},\qquad M=X(\mathbf Z^\Lambda)\subset M_F^\vee,
       \qquad f(u)_{gH}=u(g C_+),
```

where $M_F^\vee$ is the integral dual and the transpose uses evaluation. Write J for reversal of the orientation of A and $J_0$ for the coordinate average. Then $R=(1-J)/2+J_0$ is a sum-preserving projection integral at three, $Rf=f,\ XR=0$; the global average contributes nothing to X by (6a). As in §3, $1-R$ supplies the local lifts of X into $\ker R$, and $f(u)$ lifts itself with $Xf(u)=0$. Thus locally $N_0=N=M_F^\vee$, using generation at three.

The index of M in this dual at three is at most three. Dually, suppose $F_0(v)$ is integral at three for a rational solution of (6a). For each fixed $b'$ all triangle sums of the edge values $v(b';i,j)$ are integral at three. Modulo the localized integers all these edge values coincide: subtract the sums for $\{i,j,k\}$ and $\{i,j,l\}$; the differences $v(b';i,k)-v(b';i,l)$ at any two allowed i's add to zero. A third i and invertibility of two show the differences vanish. The common class is killed by three. The triple condition in (6a) now shows that the classes for all $b'$ agree by comparing triples with two points in common. This also proves injectivity of $F_0$ over the rationals, by the very same argument with zero triangle sums.

**Character test.** Let $\omega$ exchange 2 and b'. Use $S^0=\mathbf1_{H\omega^{-1} B/B}$, $A^0 e_{gH}=g S^0$, $\epsilon^0(g)=\sum_j S^0_j s(g,j)$. Here $H\cap\omega^{-1}B\omega$ has trivial character after conjugation into B, since it fixes the exceptional point in the cyclic triple. Thus $\epsilon^0$ descends, exactly as in §3. Consider

```math
D_\omega=\sum_{gH\in B'\omega H/H}g C_+ .
```

Its values at the three flags within I are
$(a_0,a_1,a_2)=(-\eta_0(\eta_0+1),\eta_0(\eta_0+1),0)$, since the formerly exterior point in the oriented triple has $n-3=\eta_0+1$ possible positions. They are pairwise distinct modulo three. Put $k_0=n-3$. For this $B'$-invariant vector the remaining values are forced by (6a):

* On a triple $\{i,j,e\}$ with $i,j\in I,\ e\notin I$, the values at marks $i,j,e$ are $-a_i/k_0,-a_j/k_0,-a_l/k_0$, respectively, with l the remaining point of I.
* On $\{i,e,e'\}$ with only i in I, the values are $2a_i/(k_0(k_0-1))$ and twice the entry $-a_i/(k_0(k_0-1))$, one at each exterior mark.
* On a triple disjoint from I all entries vanish.

In particular $\sum_{j=0}^2 h^jD_\omega=0$, so $A^0 f=0$ upon taking the reference B-row. And $\sum_{j=0}^2 j h^jD_\omega$ modulo three has a **single nonzero value on all flags whose triple meets I**, zero otherwise. Indeed $k_0\equiv2$, all three multipliers above are 1 modulo three, and the weighted cyclic sum of the three distinct residues is constant nonzero.

The inverse-orbit calculation of (6) uses only the indicated input and output stabilizers. Here it gives

```math
V=\sum_{gH}\epsilon^0(g)\,g C_+
       \equiv\sum_{x\in G/B} k_x\sum_{j=0}^2 j h^j D_\omega
                      \pmod3 .                                       \tag{6b}
```

Specifically, at a fixed output x, $k_x^{-1}k_y u_i\omega^{-1}$ now belongs to B instead of H. Its orbit labels run once through $B\omega H/H$, which splits into the three $h^j B'$-orbits since $B\cap\omega H\omega^{-1}\subset B'$. The discarded constant part vanishes since the translates of $C_+$ sum to zero. Thus the right side has constant nonzero value on **all** flags: the number of cyclically ordered triples meeting a fixed triple is $2(\binom n3-\binom{n-3}3)\not\equiv0\bmod3$, by Lucas's theorem.

Lift $\epsilon^0$ to integers in defining V. Now $V/3\notin(M_F)_{(3)}$, while $F_0(V/3)$ is integral at three. This proves the exact index in (2) by duality. The map $u\mapsto u(V)\bmod3$ on the dual is nonzero and kills M since $F_0(V)\equiv0$. It equals $\epsilon^0 f$. Finally replace $A^0$ by $d_1 A^0 R+c_1\mathbf1\mathbf1^{\rm t}$ as at the end of §3; the identical cocycle calculation yields (3). This completes the construction at three.

## 4. Turning one residue into a square-root cost

We give the reduction in a form which accommodates the nonidentical label sets and rational projection; the Fourier calculations parallel SP §§3–4. Take $q=1,\ \alpha=1$ for $r=2$, and $q=(r-1)/2,\ \alpha$ a generator of $\mathbf F_r^\times$ otherwise. Use W for the forward shift on $0\le i<q$ with signed continuation $u_{i+q}=-u_i$, and Z for the forward shift on $j\in C_m$. Take

```math
E(W)\equiv q^{-1}\sum_{i=0}^{q-1}\alpha^iW^i\bmod r,\qquad
  Q(Z)=\sum_{j=2}^{m-3}\sigma_j Z^j,\qquad
  P=d_0(1-ZE(W)+rQ(Z)).
```

Here E has fixed integral coefficients in the indicated degrees, the signs $\sigma_j$ give $|Q(\rho)|\asymp\sqrt m$ on the unit circle by the [flat Littlewood theorem of Balister et al.](https://annals.math.princeton.edu/2020/192-3/p06), and $d_0$ is a fixed positive integer prime to r with $d_0 N\subset M_0[1/r]$. The least singular value of P is $\gg_\Sigma\sqrt m$.

Consider integral arrays $z$ on $\Lambda\times\{0,\ldots,q-1\}\times C_m$ such that

```math
f X z=P R z
   \quad\Longleftrightarrow\quad
          Rz=f(u),\qquad Xz=P u                                      \tag{7}
```

with unique u, acting row by row in the last description. The equivalence follows by inverting P. The rows of z have total zero. Since $M_1\cap M_0[1/r]=M_0$ by (2), the images $Pu$ lie in $M_0$ and can be subtracted using kernel lifts, showing $u\in N_0$ rowwise. Conversely for rows in $N_0$ integral lifts exist exactly when $Pu\in M_0$ rowwise. Away from r this is automatic by $d_0$; at r the condition is

```math
(1-ZE(W))\delta(u)=0
       \quad\Longleftrightarrow\quad
     \delta(u_{i,j})=\alpha^{-i}a_*\qquad(a_*\in\mathbf F_r).            \tag{8}
```

Indeed E is the projection onto the line $(\alpha^{-i})_i$ modulo r, including the one-slot case at two. The complementary component vanishes and the projected one is independent of j. Every residue occurs by (2)–(3), and

```math
\sum_{i,j}\alpha^i\epsilon z_{i,j}=qm a_* .                     \tag{9}
```

For nonzero residue the norm of every row of u has a fixed positive lower bound. Thus $\sum\|Xz_{i,j}\|^2\gg_\Sigma m^2$ by the least singular value, and the width $\max|z|$ is $\gg_\Sigma\sqrt m$. Residue one has a representative of width $O_\Sigma(\sqrt m)$: take fixed u's in (8) repeated in j, fixed lifts for $N_0$, and lift $Pu$ by a fixed linear integral section of X on $M_0$ into $\ker R$, using $Q(1)=O(\sqrt m)$. The zero-residue lattice is generated in fixed width $B_0$: take a basis of $N_0\cap\ker\delta$ in one row at a time, using the same sections and bounded coefficients of P, and add row bases of the common integral kernel of R and X.

### A sign table

Let l be a fixed positive integer supplied in §5. Choose a fixed positive L clearing the denominators of fX and R, and define $L_{d,i,e}$ to be the coefficients on z of the reference output $(D,0,0)$ of $L(f X-P R)$. Here $d\in\Lambda$, $0\le i<q,\ 0\le e<m$. They are bounded uniformly in m. Choose a positive multiple C of l with $C>l\max|L_{d,i,e}|$, and a prime b outside $\Sigma$ with

```math
b>\max\{2C,B_0,2,\max S_j\},\qquad b-1>2C|\Lambda|.
```

On adjoining $x,y\in C_b$, define a mask N of zeros and ones. A selection along one axis leaves the other unrestricted.

* At $e=m-1,i=0,d=gH$ select the first $S_{g^{-1}B}$ positive x-values. Other i at this e are empty. Call this the vertex row.
* At other e use nonempty masks only when $i=0$ or $e=1$. Then select the first $C+l L_{d,i,e}$ positive x-values, except at $e=m-2$ where y is used instead.
* At $d=H,i=0$ only, replace the last selected value by zero at $e=m-2$ and at $2\le e\le m-3$ with $\sigma_e=1$.

The size of each ordinary nonempty mask is a multiple of l, and it is constant as a set of tags on T-orbits of d. Indeed the original coefficients are invariant under D, and T fixes the exceptional label H. Form the sign table $\mathcal S=2N-1$ in the q directions and extend the **signs** by signed continuation. Let $\mathcal W$ denote integral arrays w orthogonal, on one set of q directions, to every translate

```math
\mathcal S(a^{-1}d,i-i',j-j',x-x',y-y') .
```

Here $a\in G$ and all shifts are allowed.

**Sign lemma.** Membership in $\mathcal W$ is equivalent to every square in w having all row and column sums equal to a common $z_{d,i,j}$, with z satisfying (7).

Use Fourier modes $\omega^q=-1,\rho^m=1$ and the b-th roots on the square axes. The doubly nonconstant square modes are invisible. At a nontrivial x mode $\beta$ and trivial y mode divide out $2b$. Each flat row $2\le e\le m-3$ supplies one of two fixed square matrices $M_\pm$ on $\Lambda$: take one a for each $aH$ and sum $\beta^x$ over the mask at $a^{-1}d$. Only $i=0$ appears. The polynomials $\det(M_+\pm M_-)$ have constant term one by the replacement at H and degree at most $2C|\Lambda|<b-1$, so are nonzero at the indicated roots. The full matrix is

```math
\frac12(M_++M_-)\sum_{e=2}^{m-3}\rho^e
           +\frac12(M_+-M_-)Q(\rho)+O_\Sigma(1).
```

The first term dominates at $\rho=1$, the second elsewhere, since the geometric sum then has modulus at most four. The fixed matrices have uniformly positive least singular value over the finite choices of $\beta$. For a nontrivial y mode and trivial x mode the only row $e=m-2$ gives the identical determinant argument with constant term one. Thus only the common margins remain.

On constant square modes the coefficients on z are twice the mask lengths minus b. Average the equations over G and use the Fourier modes above. At $\rho=1$ the multiplier on row totals is

```math
m\left(2C-b\sum_{i=0}^{q-1}\omega^i\right)+O_\Sigma(\sqrt m),
```

nonzero as the sum has modulus at least one. At $\rho\ne1$ it is

```math
-2lLd_0 rQ(\rho)/|\Delta|+O_\Sigma(1),
```

since each row sum of R is $|\Lambda|/|\Delta|$ by equivariance and preservation of totals. Hence all totals vanish. What remains, at each $a\in G$, is

```math
lL(f Xz-P Rz)_{aD} + Z^{m-1}(A z)_{aB}=0 .                    \tag{10}
```

Choose one a for each $aD$, giving a fixed restriction map $U_0:\mathbf Q^\Omega\to\mathbf Q^\Delta$ by sampling the coordinates $aB$. Now $P-Z^{m-1} U_0 A_\Delta/(lL)$ is invertible by the singular-value estimate. On f it acts just as P by (3). Thus even these sampled equations force (7); conversely (7) gives zero totals and $Az=0$, hence all equations. This proves the sign lemma.

The zero-residue lattice of $\mathcal W$ is generated in width one. Lift the bounded-width generators of (7) using disjoint cyclic permutation matrices with the required sign, since $B_0<b$; the remaining common-margin kernel is generated by alternating rectangles in each square. A nonzero-residue vector still has width $\gg_\Sigma\sqrt m$ by its margins, while lifting the residue-one vector along the diagonals gives width $O_\Sigma(\sqrt m)$. No two columns of the translated signs agree or are opposite: otherwise a nonzero array supported in at most two entries would have constant square margins.

## 5. A totally real symmetric field and two types of norm descent

There exists a totally real $S_n$-extension $E_0/\mathbf Q$ split at any specified finite list of primes, whose nontrivial inertia groups at finite places are generated by **single transpositions**. Here is an elementary construction. Choose
$f_0(X)=\prod_{j=1}^n(X-a_j)$ with distinct integer roots and simple critical points with distinct critical values. The latter conditions define a nonempty Zariski open on the root parameters: $X^n-X$ has the required critical behaviour, and integer tuples are Zariski dense. Include among the bad primes the specified ones, all primes $\le n$ and those where these critical conditions degenerate. Choose a fresh prime $w\equiv1\bmod n$, and an integer M' highly divisible by the bad primes and a primitive root modulo w. Use the splitting field of

```math
f_0(X)-M'/w^{kn}
```

for large k. It splits at the bad primes by Hensel's lemma and at infinity by continuity. At w put $X=w^{-k}Y$ and rescale, giving reduction $Y^n-M'$, irreducible and separable: Frobenius on a root multiplies it by the primitive n-th root $(M')^{(w-1)/n}$. This gives transitivity, with no inertia there. At every other prime the reduction has at most one multiple root, of multiplicity two. Inertia can only exchange those two roots. By the Minkowski discriminant bound the subgroup generated by all finite inertia is the whole Galois group. A transitive group generated by transpositions is symmetric, by connectivity of the graph of transpositions.

Take this field split at r. Let F be $\mathbf Q(i)$ at two, and $\mathbf Q(\zeta_r)$ otherwise. Write $\zeta$ for a primitive r-th root, so $\zeta=-1$ at two. Let $\eta$ generate the Galois group of F with $\eta\zeta=\zeta^\alpha$, using complex conjugation at two. Then $\eta^q$ is the bar. By ramification at r the fields F and $E_0$ are disjoint. Write

```math
K_0=E_0 F,\qquad L_B=E_0^B F,\qquad
     W_0=E_0^T F,\qquad L_\chi=E_0^{\ker\chi} F .
```

The extension $L_\chi/L_B$ is unramified at all finite places: any transposition in B maps trivially under $\chi$, including in the matching construction, and $E_0$ is split at r.

We need a fractional ideal $\mathfrak C$ of $W_0$ and $v_0\in L_\chi^\times$ such that

```math
\begin{gathered}
   v_0\bar v_0=1,\quad u v_0=\zeta^{a_0\chi(u)}v_0\quad
       (u\in B,\ a_0\in\mathbf F_r^\times),\\
   (v_0)=\frac{N_{W_0/L_B}\mathfrak C}{\overline{N_{W_0/L_B}\mathfrak C}},
    \qquad N_{W_0/F}\mathfrak C\text{ principal}.                       \tag{11}
 \end{gathered}
```

Ideals in identities are extended as necessary. We use the Hilbert class field and Chebotarev in the conventions of [Milne, Class Field Theory](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=168).

**Odd case.** Choose a nonzero eigenvector y in the cyclic extension $L_\chi/L_B$ with character $\zeta^\chi$ by a normal basis. Then $v_1=\bar y/y$ has character exponent $-2$. Its ideal descends to $L_B$ by invariance and unramifiedness, as an ideal $\mathfrak D'$ with $\bar{\mathfrak D}'=1/\mathfrak D'$. Its norm to F is principal: $\prod_{j\in\Omega} k_j v_1$ is fixed by G since $\sum_j s(g,j)=0$. That product generates the extended norm and belongs to F.

The Artin symbol of $\mathfrak D'$ in $L_\chi/L_B$ is trivial since conjugation commutes with B and the extension has odd order. The intersection of $K_0=W_0$ with the Hilbert class field of $L_B$ has Galois group a quotient of $B^{\rm ab}=C_r\times C_2$, and its r-part comes from $L_\chi$. Hence $(\mathfrak D')^2$ acts trivially in the intersection. Choose a prime of $L_B$ in this class split completely in $W_0$, by applying Chebotarev to the compositum. Take $\mathfrak C$ above it and write its norm as $(c_0)(\mathfrak D')^2$. Then $v_0=v_1^4 c_0/\bar c_0$ works with $a_0=-8$.

**At two.** Put $L=E_0^B$, choose a nonzero y in the real quadratic extension $E_0^{\ker\chi}/L$ with the nontrivial character, and put $a=y^2$. This element is totally positive and has even valuation at all finite places, since the real quadratic extension is unramified there by the same transposition test. It is a square at every place over two. Thus a is a local norm everywhere from $L(i)$: at odd places use splitting or the norm criterion for an unramified quadratic extension. By the [Hasse norm theorem, Milne, Theorem 3.1](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=243), choose $w\in L_B$ with $w\bar w=a$. Then $v_1=y/w$ has the right character and norm one. Its ideal descends to $L_B$ as $\mathfrak D/\bar{\mathfrak D}$, by taking one prime in each two-element conjugation orbit; invariant primes have coefficient zero.

One cannot now square away an Artin symbol. Instead the maximal abelian subextension of $K_0/L_B$ unramified at all finite places is exactly $L_\chi$. All transpositions of G occur as inertia generators in $K_0/F$: there is nontrivial inertia in $E_0$, its prime is away from two, F is unramified there, and we can conjugate. Those transpositions lying in B generate $\ker\chi$, namely the two internal flips and all permutations of the exterior. Since T exchanges the pairs, the field $W_0=K_0^T$ need not be normal over $L_B$ but has trivial intersection with the Hilbert class field of $L_B$. More explicitly, in the compositum with $K_0$ choose a Frobenius element acting on the Hilbert class field by $[\mathfrak D]$ and on $K_0$ by the unique element of T with matching restriction to $L_\chi$. It has a fixed coset on $B/T$. Thus Chebotarev gives a prime of $L_B$ in the required class having a degree-one prime $\mathfrak C$ above it in $W_0$. Write its norm as $(c_0)\mathfrak D$; then $v_0=v_1 c_0/\bar c_0$ works, the norm condition to F being automatic over the Gaussian integers.

In both cases let l be the ideal class order of $\mathfrak C$, choose $(\xi)=\mathfrak C^l$ in $W_0$, and now fix b as in §4.

## 6. Realizing the whole sign table

Use independent totally real cyclic fields $R_m,R_x,R_y$ of degrees $m,b,b$, with generators $\lambda,\sigma,\tau$, cut out at distinct fresh prime conductors congruent to one modulo twice the respective degrees. Their disjointness from each other and $K_0$ follows by total ramification at the fresh conductors. Write $R_*=R_mR_xR_y,\ K=K_0R_*,\ W_*=W_0R_*$.

Choose a degree-one prime $\mathfrak P_0$ of $W_*$ in the extended ideal class of $\mathfrak C$, away from the support of the fixed ideals and above a rational prime p unramified in the fields used. This condition holds over a positive-density set of rational primes: take the normal closure over $\mathbf Q$ of the Hilbert class field of $W_*$, including K if necessary, and lift the prescribed class automorphism fixing $W_*$. Its conjugacy class gives the assertion upon choosing a prime realizing that lift. Let $\mathfrak P$ be the corresponding prime of K. The decomposition group lies in T; p need not split in K at two. The extension of $\mathfrak P_0$ to K consists of the distinct primes in the T-orbit of $\mathfrak P$, each once. Its contraction to F is principal by (11) and the degree-one assumption. Choose

```math
(\pi)=\mathfrak P_0\cap F,\quad
 (\gamma_0)=\mathfrak P_0/\mathfrak C,\qquad
 \Gamma=\gamma_0/\bar\gamma_0,\qquad \Xi=\xi/\bar\xi,\qquad
 \pi_0=\prod_{i=0}^{q-1}\eta^{-i}\bar\pi ,
```

where $\pi\in F,\gamma_0\in W_*$. Thus $\pi_0\bar\pi_0=p$, and $\eta^i\pi_0$ has valuation zero at $\mathfrak P$ for $0\le i<q$.

Use

```math
Y=v_0^b N_{W_*/L_B R_m R_x}\Gamma,\qquad
 V_0=\lambda^{-(m-1)}
               \prod_{j\in\Omega}\prod_{t=1}^{S_j}\sigma^{-t}k_jY .
```

The divisor of Y is the prime contracted to $L_B R_m R_x$ divided by its conjugate, extended to K: its ideal correction cancels by (11), as the norm on the extended ideal supplies b copies of $N_{W_0/L_B}\mathfrak C$. We have

```math
g k_jY=\zeta^{a_0 b s(g,j)}k_{gj}Y.                 \tag{12}
```

In particular $V_0$ is H-invariant.

For fixed ordinary indices $i,e$, use one label $d=a_dH$ in each T-orbit with nonempty mask. Write I for the selected tags on the active axis and $(\nu,\nu')=(\sigma,\tau)$ if x is active, interchanged if y is active. In (13) let u range over representatives for
$H/(H\cap a_d^{-1}Ta_d)$. Take

```math
U_{d,i,e}=
 \left(\prod_{t\in I}\prod_u\prod_{j=0}^{b-1}
       u a_d^{-1}\eta^{-i}\lambda^{-e}\nu^{-t}(\nu')^j\Gamma\right)
       \left(\prod_u u a_d^{-1}\eta^{-i}\Xi
                                      \right)^{b|I|/l}.               \tag{13}
```

This is H-invariant and independent of the choices because $\Gamma,\Xi$ are fixed by T. Its correction exponent is integral, cancelling all extra divisors of the ideal class. The coset convention is necessary even for labels where the action of T has a fixed point.

Let

```math
\Pi=\pi_0 V_0\prod U_{d,i,e},
          \qquad \Pi_{gH,i,e,x,y}=g\eta^i\lambda^e\sigma^x\tau^y\Pi .
```

The divisor is supported over p and $\Pi\bar\Pi=p$. At $\mathfrak P$ the valuation of each displayed label, $0\le i<q$, is precisely the corresponding mask entry. To see this, in the vertex row $gk_j$ must belong to B, giving $j=g^{-1}B$, with cyclic row $m-1$, orientation zero and x in the prescribed range. In (13) the group condition is $g u a_d^{-1}\in T$, equivalent to $gH\in T d$, with exactly one matching coset of u then. The other indices require equality of orientation and cyclic row and membership of the active coordinate in I, with a unique term on the unused axis. No denominator contributes since a difference of two indicated orientations cannot equal q modulo $2q$. This calculation uses orbit membership, not trivial decomposition. The conjugate labels give complementary valuations. Thus $\Pi$ is an ordinary integral Weil p-number.

For simultaneous prime choices, choose $R_m$ by taking subfields of a common cyclic field for the least common multiple $m_*$, choose the prime in the largest $W_*$, then contract to each field. The norms have degree one and class $[\mathfrak C]^{m_*/m}$ after extension. Replace $\mathfrak C,\xi,v_0$ by these powers, keeping l unchanged; $m_*/m$ is prime to r, so the character remains nonzero.

## 7. Geometry and the exact phase

The valuation equations are exactly those defining $\mathcal W$, since every prime over p is a translate of $\mathfrak P$. The last assertion of the sign lemma shows that all $2q|\Lambda|mb^2$ roots stay distinct under every positive power. Thus $\mathbf Q(\Pi^t)=K^H$ for every $t>0$. By [ordinary Honda–Tate theory, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) we get a geometrically simple ordinary class of dimension $q|\Lambda|mb^2$, multiplicity one. Its CM field is ramified over the maximal real subfield at a finite prime over r: conjugation lies in inertia since F is totally ramified there and the other factors are unramified. By [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) the class contains a principally polarized representative. The factor $q|\Lambda|b^2$ avoids $\Sigma$ by construction.

The remaining point is the actual character on $\mathcal W$, not just vanishing of valuations. For margins z and residue $a_*$ it is

```math
\prod_{gH,i,e,x,y}\Pi_{gH,i,e,x,y}^{\,w_{gH,i,e,x,y}}
                            =\zeta^{a_0 b^2 q m a_*}.                   \tag{14}
```

Indeed each row total vanishes, removing $\pi_0$. The vertex products give precisely $\zeta^{a_0 b^2\sum_{i,e}\alpha^i\epsilon z_{i,e}}$ via (12), since the total on each square is b times its common margin. This is (14) by (9). The exponents of the remaining translates of $k_jY$ vanish: at each fixed shift of x, summing over y gives the common margin for every selected tag, leaving $Az=0$.

For (13) group formal exponents of translates of $\Gamma$ by $cT\in G/T$, with shifts $i',e',x',y'$ (using $0\le i'<q$). At the label $gH,i,e,x,y$, the contributing ordinary mask must be the one at $c^{-1}gH,i-i',e-e'$ with shifted tags $x-x',y-y'$. Indeed $g u a_d^{-1}\in cT$ gives exactly one u coset for that orbit, as in the valuation test. Wrapping the orientation gives the minus sign by $\eta^q\Gamma=\Gamma^{-1}$. Thus this formal exponent vanishes by orthogonality to the translated signs: the constant contributions vanish on row totals and the vertex contributions vanish separately by $Az=0$. Summing these zero exponents over $e',x',y'$ and dividing by l gives the corresponding exponent for $c\eta^{i'}\Xi$, because each active tag gives b copies on the unused axis. This proves exact cancellation.

Finally, by the [signed-count criterion](quadratic-extension-amplification.md), §1, with no collisions $J_t$ is the least positive width generating the lattice of even-total signed counts whose normalized Frobenius product to the t-th power is one. Valuations force the count into $\mathcal W$; its total is then zero. Since $a_0 b^2 q m$ is a unit at r, equation (14) selects the zero-residue lattice exactly when $r\nmid t$, and otherwise the full lattice. The width estimates of §4 yield (1).
