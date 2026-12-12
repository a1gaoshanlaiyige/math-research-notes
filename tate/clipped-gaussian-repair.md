# Repairing a clipped Gaussian in a transitive Fourier lattice
## A uniform square root of the iterated logarithm at fixed rank

上界的关键是先允许在实向量空间中修补截断误差，再沿各条直线做整数修补。这样能分别控制分裂群秩固定和秩不受限的情形。

[1 · 循环约化](cyclic-primary-reduction.md)　**2 · 高斯修补**　[3 · 秩的过渡](rank-transition.md)　[4 · 开关回路](switch-circuits.md)

### 1. Statements

Let X be an abelian variety over a finite field of prescribed characteristic p, isotypic over that field, with abelian Frobenius splitting group. Write $J(X)$ for the least positive integer j for which all arithmetic Tate classes on the powers through j generate those on every power by linear combinations, cup products and homomorphism pullbacks and pushforwards over the original field. Here we take rational $\ell$-adic cohomology with $\ell\ne p$. Intermediate powers and depth are unrestricted. Let $J_{\le r}(D;p)$ and $J_{\rm ab}(D;p)$ be the maxima for dimension at most D with generator rank of the splitting group at most r and unrestricted, respectively.

Set $L=\log D,\ W=\log L$. For fixed $r\ge2$, uniformly in p as D tends to infinity,

```math
\boxed{\quad
       \left(\frac{D^{1/r}}{L}\right)^{(r-1)/2}
          \ \ll_r\ J_{\le r}(D;p)\
          \ll_r\ \left(\frac{D^{1/r}}{L}\right)^{(r-1)/2}\sqrt W .
       \quad}                                                              \tag{1}
```

In particular the exponent of the logarithm is determined, and the only gap is a factor $O_r(\sqrt{\log\log D})$. No restriction on the primes in the splitting group is made. The lower estimate comes from the independent construction in [Rank transition, §§3–7](rank-transition.md) and holds already for ordinary geometrically simple principally polarized examples of rank exactly r, and the obstruction survives finite extensions and geometric homomorphisms. Rank one is different: the uniform upper bound is 12 and is attained by an elliptic curve in characteristic three.

For the unrestricted problem, let $\tau=\tau(L)$ be the large positive solution of

```math
\tau^2=L(\log(2\tau)-1),\qquad
             \Psi(L)=\tfrac12\big(\tau+(L/\tau)\log(2\tau)\big).
```

An additional consequence is the explicit upper factor

```math
J_{\rm ab}(D;p)\ll \tau\,\sqrt D\,e^{-\Psi(L)} .          \tag{2}
```

We do not assert optimality of either remaining factor.

The main geometric input is [Letwin–Reis–Rothvoss, *Strongly log-concave measures and lattices*, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4). The proof does not require a signing theorem. Instead of applying that covering estimate to the spatial supremum itself, we **allow a continuous repair**, but measure its size on every transversal of translated lines. The Gaussian distance to a clipping body is globally small. Translation symmetry spreads its second moment across each transversal. A second, integral repair then has small enough variance to use ordinary independent rounding.

### 2. The geometric repair lemma

Let $P\ge2$ be a prime power $l^u$. Let U be the lattice of functions on $C_P$ with integer values and sum zero on each coset of its order-l subgroup. Give $U_{\mathbf R}$ the Euclidean norm of the P coordinates. Let Y be a finite abelian group of order m, and fix $1\le k\le m$ distinct homomorphisms $s_j:Y\longrightarrow C_P$. On
$E=U_{\mathbf R}^k$ with its orthogonal sum metric use the synthesis

```math
(A x)(z,y)=\sum_j \Delta_j x_j(z+s_j(y)),\qquad
                                 0<\Delta_j\le\sqrt2 .
```

Here $z\in C_P,\ y\in Y$. Denote by $T_{z,y}$ the transversal operator taking just the k evaluated coordinates, without weights. Thus

```math
\|T_{z,y}\|_{\rm op}\le1,\qquad
              \sum_z\|T_{z,y}x\|_2^2=\|x\|_2^2 .
```

Suppose $\Gamma\subset E$ is a full lattice whose dual has every sublattice of covolume at least one. Assume in addition that the linewise integral adjustments are available:

```math
\bigoplus_j \Delta_j^{-1}U\ \subseteq\ \Gamma.               \tag{3}
```

Put $H=\log(2Pm)$. Choose any $1\le S\le m$ satisfying $\sum_j\Delta_j^2\le2S$. We claim

```math
\sup_{x\in E}\inf_{\lambda\in\Gamma}\|A(x-\lambda)\|_\infty
       \ll \sqrt{ S\big(\log(2+m/S)+\log(2+H)\big)}+H^2.                     \tag{4}
```

Only the availability in (3), not an orthogonal decomposition of $\Gamma$, is required.

Write $B=\log(2+m/S)+\log(2+H)$. Let G be a standard Gaussian on E. With a sufficiently large absolute C, define

```math
R=C\sqrt{S B},\qquad K=\{x:\|Ax\|_\infty\le R\},
                              \qquad c(x)=x-\Pi_K x ,
```

where $\Pi_K$ is Euclidean nearest-point projection. The set K is closed convex and symmetric; the map c is 1-Lipschitz by the projection variational inequalities. Indeed $\langle x-x',\Pi_K x-\Pi_K x'\rangle\ge\|\Pi_K x-\Pi_K x'\|^2$, which gives this assertion by expansion.

Each spatial test on G has variance at most $2S$. Intersecting the centered strips one at a time, their joint Gaussian probability is at least the product of the individual probabilities. To see this, the marginal of a Gaussian restricted to an earlier symmetric convex intersection in any unit direction is proportional to the corresponding one-dimensional Gaussian times an even log-concave multiplier, by Prékopa's marginal theorem. This multiplier decreases in absolute value of the coordinate, so restricting can only increase the probability of a centered interval. Thus for C sufficiently large,

```math
-\log\mathbf P\{G\in K\}
       \ll Pm\, e^{-C^2 B/4}
       \ll PS/(2+H)^8 .                                                     \tag{5}
```

We use the standard Gaussian concentration bound
$\mathbf P\{\pm(F(G)-\mathbf E F(G))\ge t\}\le e^{-c_0t^2}$
for any real 1-Lipschitz F. For a quick proof, take an independent copy $G'$ and rotate from $G'$ to G through angle $\pi/2$. The position and velocity at every fixed angle are independent standard Gaussians. Jensen first on $G'$, then on the integral of the directional derivative along the rotation, bounds the centered moment generating function by $\exp(\pi^2 s^2/8)$ at parameter s. Smooth approximation gives the assertion for all Lipschitz functions. In particular their variances are bounded by an absolute constant.

Apply this lower-tail bound to $\|c(G)\|=d(G,K)$, which vanishes on K. By (5),

```math
\mathbf E\|c(G)\|^2\ll 1+PS/(2+H)^8.
```

The simultaneous cyclic shift of every line is orthogonal, preserves K and hence commutes with c. For a fixed y, all P expectations of $\|T_{z,y}c(G)\|_2^2$ are consequently equal. The transversal identity now gives

```math
\mathbf E\|T_{z,y}c(G)\|_2^2
                                  \ll P^{-1}+S/(2+H)^8 .
```

The norm of each such projection of c is itself 1-Lipschitz. A union bound on their upper tails and integration prove

```math
\mathbf E \max_{z,y}\|T_{z,y}c(G)\|_2
                           \ll \sqrt H+\sqrt S/(2+H)^4=:\delta .            \tag{6}
```

Use the following norm on E:

```math
\Vert x\Vert_{\rm rep}
   =\inf_{b\in E}
     \max\left\{\frac{\|A(x-b)\|_\infty}{R},\
                     \frac{\max_{z,y}\|T_{z,y}b\|_2}{\delta}\right\}.
```

Its unit ball is the sum of two symmetric convex bodies. The first is bounded because distinct lines have disjoint Fourier supports on primitive z-frequencies (multiplication by a unit keeps the distinct homomorphisms distinct), and the second is bounded by the transversal identity. Taking $b=c(G)$ shows $\mathbf E\Vert G\Vert_{\rm rep}\ll1$ by (6). The cited theorem of Letwin–Reis–Rothvoss gives an absolute bound on the covering radius of $\Gamma$ in this norm. Therefore, given x we can find $\lambda\in\Gamma$ and a real correction b such that

```math
\|A(x-\lambda-b)\|_\infty\ll R,\qquad
                       \max_{z,y}\|T_{z,y}b\|_2\ll\delta .                   \tag{7}
```

### 3. Integral repair

For each line j round the P spatial entries of $\Delta_j b_j$ to adjacent integers, preserving their means and the zero sums on each order-l coset. This is always possible: the vector of fractional parts on a coset is in the unit cube with integral coordinate sum. It is a convex combination of zero-one vectors with that sum, since any nonvertex with two fractional entries can be split by varying these two oppositely to the endpoints. Choose the roundings **independently between lines**, with no independence required inside a line. Write $u_j\in U$ for the resulting integer functions.

At a fixed spatial row the centered errors have magnitude at most one. The sum of variances is bounded by

```math
V\le\sum_j|\Delta_j b_j(z+s_j(y))|
             \le\sqrt{2S}\|T_{z,y}b\|_2
                       \ll \sqrt{SH}+S/(2+H)^4 .
```

Indeed an unbiased adjacent rounding of a real number a has variance at most $|a|$. Bernstein's inequality and a union bound over $Pm$ rows give a choice for which the spatial error of this second step is

```math
O\big(\sqrt{VH}+H\big)
             \ll S^{1/4}H^{3/4}+\sqrt S+H
             \ll \sqrt S+H^2.
```

The last inequality uses the arithmetic-geometric mean. Now $(u_j/\Delta_j)_j\in\Gamma$ by (3). Adding this to $\lambda$ in (7) proves (4).

### 4. Normalized Fourier lattices

Here are the exact inputs translating (4) to arithmetic. By [Cyclic reduction, §§2–3](cyclic-primary-reduction.md), real roots give $J=1$; for nonreal roots with common multiplicity b orient each pair $(\alpha_i,Q/\alpha_i)$, where Q is the size of the base field. Then J is the least positive j for which

```math
\big\{z\in\mathbf Z^{\dim(X)/b}:
       \ \sum z_i\equiv0\bmod2,\quad\prod(\alpha_i/\sqrt Q)^{z_i}=1\big\}
```

is generated by its elements of sup norm at most jb. This uses [Tate's theorem on homomorphisms](https://pazuki.perso.math.cnrs.fr/index_fichiers/Tate66.pdf#page=1) and the signed exterior-power criterion. The absolute phase lemma there bounds the generating width by twelve times the width of the saturation. The saturation is a lattice of integral functions with selected rational Fourier blocks in the regular representation of the abelian splitting group. Its width is bounded by the maximum of widths on the Sylow groups, allowing arbitrary unions of rational Fourier blocks: at the prime l the complementary projectors are integral and their individual cyclic primitive blocks have width-one integral bases. In particular no sum over the distinct primes is necessary.

Consider a Sylow group $H_0=\prod_{h=1}^d C_{P_h}$, where $P_h=l^{a_h}$, $a_1\ge\cdots\ge a_d>0$ and $\prod P_h\le2D$. Group the nontrivial selected rational frequency orbits by their order $P=l^u$ and by the **first** coordinate i attaining it. Reducing at this pivot to $C_P$ and normalizing the frequency there to one, the other coordinates label distinct characters $\zeta^{s_j}$ of

```math
Y=\prod_{h\ne i} C_{l^{v_h}},
       \quad v_h=\min(a_h,u-\mathbf1_{\{h<i\}}),\qquad m=|Y|,
```

where $\zeta$ has order P. Trivial factors are permitted. The functions in the resulting family are sums of primitive functions translated along the indicated lines. Pullback to the original group only repeats spatial tests.

Write $e=\varphi(P)$, $\pi=1-\zeta$, and $O=\mathbf Z[\zeta]$. Identify U with O using the basis $\delta_t-\delta_{t+P/l}\mapsto\zeta^{-t}$ for $0\le t<e$, so that translation by one acts by multiplication by $\zeta$. Since U is saturated, integrality of the whole family is the condition

```math
x\in\mathcal L:=\{x\in\mathbf Q(\zeta)^k:
                    (\zeta^{s_j(y)})_{y,j}\,x\in O^Y\}.
```

The prime over l is unique. Order the k columns by successive minimum-valuation pivots in Smith elimination there. If $b_j\ge0$ is the j-th exponent of $\pi$, the lattice with only the first j coordinates allowed projects onto the fractional ideal

```math
I_j=\pi^{-b_j}O
```

in coordinate j. Indeed the pivoting row and column operations can be taken integral over the local ring and, in the resulting column order, the column changes are unit upper triangular. They preserve each prefix and its final coordinate on that prefix. Away from l, orthogonality gives a left inverse with denominator m a unit. Localization of these prefix kernels and images proves the global description.

Use the metric of the P real function entries. The covolume root of $I_j$ in this metric is

```math
\Delta_j=l^{1/(2(l-1))}l^{-b_j/e}\le\sqrt2 .              \tag{8}
```

Indeed U is a sum of $P/l$ zero-sum lattices of length l and multiplication by $\pi$ has absolute determinant l. Each $I_j/\Delta_j$ is stable: it has determinant one and all its sublattices have determinant at least one. To see this, among nonzero sublattices of minimum covolume root take one of largest rank. Minima exist by discreteness of the relevant exterior powers. The maximizer is unique by

```math
\det(S+T)\det(S\cap T)\le\det(S)\det(T)
```

with the rank-zero determinant equal to one. The inequality follows by projecting bases of the two quotients orthogonally to the intersection and taking volumes. The maximizer is therefore invariant under cyclic shifts. Rational irreducibility of the primitive cyclotomic block forces full rank, proving stability.

Consequently $\Gamma=\operatorname{diag}(\Delta_j^{-1})\mathcal L$ in E is stable. Indeed consecutive prefix projections have stable images of determinant one. For any sublattice, at each step its determinant is bounded below by that of its intersection with the previous prefix times that of its projection onto the final coordinate, since further orthogonal projection can only shrink volume. For the whole lattice equality holds since each preceding prefix already spans its entire real subspace. This proves the assertion by induction. Its dual is then stable as well: for a primitive sublattice of the dual take an extending basis, and the complementary annihilator in the primal lattice has the same determinant by the complementary-minor identity and unimodular covolume. Nonprimitive sublattices only increase determinants. Finally $\mathcal L\supset O^k$ proves (3).

For a prime power $Q'=l^v$ put

```math
w_v(t)=\frac{\sum_{s=1}^t l^{v_l(s)}}{\varphi(Q')},
      \qquad Z_{Q'}=\sum_{t=0}^{Q'-1} l^{-2w_v(t)},\qquad Z_1=1.
```

Then

```math
\sum_j\Delta_j^2\le 2 S_{u,i},\qquad
                       S_{u,i}=\prod_{h\ne i}Z_{l^{v_h}}.                   \tag{9}
```

For the full Fourier matrix of Y the Smith valuations normalized by $v(l)=1$ are the sums of the individual $w_{v_h}(t_h)$. On each nontrivial cyclic factor change from monomials to monic Newton polynomials on the successive powers of a primitive root. In column t the diagonal has valuation $w_v(t)$ and divides all entries below, since any t consecutive positive integers contain at least $\lfloor t/l^a\rfloor$ multiples of $l^a$ for each a. Tensoring these diagonalizations gives the full list. Modulo every $\pi^a$ the selected column image is a submodule of the full image. Comparing dimensions of the subspaces killed by $\pi$ bounds the number of Smith exponents below a. This proves (9) via (8).

We may now sum (4) over families with $S=S_{u,i}$, adding one for the constant block. Their direct sum lattice, not necessarily saturated, already covers the selected real space with this radius; hence so does the full integral lattice. A lattice with such covering radius R is generated in width $2R+1$: subdivide the segment from zero to an arbitrary lattice point in steps of norm at most one, round each subdivision point within R and telescope, fixing the endpoints.

### 5. Two uniform estimates on the digit sum

We will use

```math
Z_{l^u}/Z_{l^{u-1}}\ge Z_l\ge5/4,\qquad
 \frac{Z_{Q'}}{Q'}=\frac{1}{2T}
             \big(1+O(\log T/T)\big),\qquad T=\log Q'\longrightarrow\infty . \tag{10}
```

The first inequality follows from monotonicity of $\log Z_{l^u}/\log(l^u)$. Indeed, the digit values $w_u(l^j)=(j+l/(l-1))l^{j-u}$, $0\le j<u$, are additive on base-l digits. The average over j of $\log\sum_{a<l}\exp(-2aw_u(l^j)\log l)$ equals $u^{-1}\log Z_{l^u}$. For the uniform distribution of these digit values, the integrated increasing quantile is piecewise linear and equals $(k/u)l^{k-u}/(l-1)$ at $k/u$. On increasing u by one the ratio at those nonzero nodes is $[u-k+(k+1)l]/[(u+1)l]\le1$, and convexity gives the ordering between nodes. The means agree, so averages of convex functions (in particular this log-sum-exp) increase. Also $Z_l\ge1+l^{-2/(l-1)}\ge5/4$.

For the asymptotic let $y=t/Q'$. Direct summation gives

```math
w_v(t)\log l=y\big(T+\log l/(l-1)\big)
               -\frac{\log l}{Q'}\sum_{j=1}^{v-1} l^j\{t/l^j\}.
```

For $t>0$ the difference from yT is $O(y(1+\log(1/y)))$, uniformly: terms with $l^j>t$ contribute at most $y\log(1/y)$; the rest are bounded by $2l^k\log l/Q'$ with k the largest remaining index. Here $z=t/l^k\ge1$ satisfies $\log l\le\log z+\log(1/y)$. Thus deleting $y<T^{-2}$ costs $O(T^{-2})$ in the normalized sum. On the remainder comparison with geometric sums of exponents $-2y(T\pm C\log T)$ proves (10). In particular $Z_{Q'}\ll Q'/\log Q'$ and $\log Z_{Q'}/\log Q'\ge c>0$ with absolute constants.

### 6. Summation at fixed rank and without a rank bound

Write $L_0=\log(2D)$. Polynomial overheads in $1+L_0$ are harmless: there are at most $(L_0/\log2)^2$ families, and $H\le\log(4D)$. At fixed rank r put $N=r-1$ and, if necessary, pad the nonpivot list by trivial factors up to length N. Call a family balanced if all N nonpivot orders are at least $\exp(L_0/(2r))$. In a balanced family (9) and (10) give $S_{u,i}\ll_r m/L_0^N$. Since $S[\log(2+m/S)+\log(2+H)]$ increases in S, its contribution from the square root in (4) is

```math
O_r(\sqrt m\, L_0^{-N/2}\sqrt{\log(2+L_0)}).
```

The total of $\sqrt m$ is at most

```math
r\sum_{u\ge1}\min\big((l^u)^{N/2},\sqrt{2D/l^u}\big)
                                    \ll_r D^{N/(2r)}
```

by splitting at $(2D)^{1/r}$. In an unbalanced family $m\ll_r(2D)^{N/r-c_r}$ for some $c_r>0$: if $\log P>L_0(1/r+1/(4r^2))$ use $m\le 2D/P$; otherwise use $m\le P^{N-1}e^{L_0/(2r)}$. These latter terms are negligible. This proves (1).

For (2), cyclic Sylow groups have generating width one by the cyclic primitive decomposition argument in [Cyclic reduction, §3](cyclic-primary-reduction.md). Alternatively the overhead polynomial here suffices for them. For $d\ge2$, fix u. For every eligible pivot i,

```math
m_{u,i}=m_{u,1}l^{1-i},\qquad
        S_{u,i}=S_{u,1}(Z_{l^{u-1}}/Z_{l^u})^{i-1}.
```

Thus at fixed u the sum of the square-root terms of (4) is bounded by an absolute constant times the first term with $H=\log(4D)$, by (10), monotonicity in both m and S, and summing $(5/4)^{-j/2}\sqrt{1+j}$. As u increases to $a_2$, $S_{u,1}$ increases at least geometrically by (10); above $a_2$ it remains constant. Bounding m by M below, the same summation gives

```math
\ll (1+a_1-a_2)\sqrt{\mathcal Z
               [\log(2+M/\mathcal Z)+\log(2+L_0)]}+(1+L_0)^4 ,
       \quad \mathcal Z=\prod_{h\ge2}Z_{P_h},\qquad M=\prod_{h\ge2}P_h .       \tag{11}
```

Put $T=\log P_2,\ \delta=\log(P_1/P_2),\ f=1-\log Z_{P_2}/T$. By the quantile argument
$\mathcal Z\le M^{1-f}$, while $M\le\exp(L_0-T-\delta)$. Since $1-f\ge c>0$, the exponential decay in $\delta$ absorbs the outer factor $1+a_1-a_2$. Consequently (11), aside from the additive polynomial, is at most

```math
C\exp((L_0-T)(1-f)/2)\sqrt{1+L_0 f+\log(2+L_0)} .                 \tag{12}
```

For $\tau/4\le T\le4\tau$, (10) gives

```math
T+(L-T)f =
       T+(L/T)\log(2T)-\log(2T)+O(1)
                            \ \ge\ 2\Psi(L)-\log(8\tau)-O(1).
```

The minimum of the first two terms on this range is at $\tau$, by differentiation. Here the square root in (12) is $O(\sqrt\tau)$. For $T\ge4\tau$ the T term alone gives an exponential saving, using $L_0$ in place of L. At $T\le\tau/4$ we have $f\ge(4-o(1))\log(2\tau)/\tau$, uniformly: for large T use the decreasing lower bound $\log(2T)/T-C\log T/T^2$, and for bounded T use positivity on the finite remaining prime powers. Again this is an exponential saving since $\Psi(L)\sim\tau$. This proves (2).

The square-root loss in (1) and the multiplier in (2) remain upper-bound phenomena; no matching necessity of either is inferred from the clipping argument.
