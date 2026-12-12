# Deterministic adelic prices on a fixed metric star

**中文导读。** 把非退化三角形换成一颗三臂星，臂长由三边唯一给定。每条腿都有原始范数，也允许临时改用一个新范数；改变的代价由恒等映射的逆奇异值决定。这个最小化问题同时解释两种软直和及无穷位多的半个参数。真正不自动的是：两份张量在同一点合腿，允许任意混合换基后，最小值会不会再下降？复数域用临界点，有限位要用带旗的剩余张量，全球估计另用算术斜率。只取离散格点在二阶矩阵上已经错；单点权延拓到正方形也必然失败。

**Status and scope.** A research draft, not a priority claim. Results below are for a **fixed** collection of sites with positive arm lengths, not a simultaneous Euclidean-plane theorem. They use external results as specified below, notably the recent Chen–Yuan preprint for the global inequality. This does not identify the spectra selected by [A], or construct a category of motives or absolute shtukas.

## 1. The object and the price

Take a totally imaginary number field $K$ and a fixed set $I$ of $k\ge2$ sites. Give site $i$ arm length $a_i>0$ and put $A=\sum_i a_i$. The distance between distinct sites is $a_i+a_j$. For three noncollinear points this realizes all the distances by setting $a_i=(d_{ij}+d_{ih}-d_{jh})/2$. For $S\subset I$ with $|S|\ge2$, put $A_S=\sum_{i\in S}a_i$; on a triangle this is the half-perimeter convention of [A], also for a two-point subset. For a singleton set put $A_S=0$.

Use finite-dimensional based spaces $V_i$ and a marked vector $T\in\bigotimes_i V_i$. A morphism is a tuple of linear maps carrying the marked tensor to the new one. The product $\boxtimes$ groups tensor factors at each site; the sum $\boxplus$ uses separate blocks at **every** site, with no mixed term. Distributivity is by the canonical regrouping. These operations give a commutative semiring after identifying objects that restrict to each other; the zero vector represents zero. A scalar is a tensor on lines. The local versions require each map to have operator norm at most one for the standard metrics $S_i$: Euclidean at infinity, coordinate maximum at nonarchimedean places. Locally we quotient by mutual *contractive* restriction. Products and sums preserve these orders. These sums are operations, not assertions about categorical coproducts. Extension to the local fields respects the operations, but a general global morphism need not be contractive everywhere. For isomorphism-compatible realizations one can first use only simultaneous isometries and then pass to these separate ordered quotients.

Write $F_v$ for the corresponding norm on the tensor product, $n_v=[K_v:\mathbb Q_{v_0}]/[K:\mathbb Q]$, and $h$ for Shannon entropy in nats. The geometric value is the weighted log upper support functional

```math
 H_a(T)=\min_{\mathcal B}\ \max_{\pi\ \mathrm{on}\ \operatorname{supp}_{\mathcal B}T}
          \sum_i a_i h(\pi_i).
 \tag{1}
```

The bases are over the algebraic closure; $\pi_i$ are the marginals. The set of possible supports is unchanged by algebraically closed extension (finite polynomial equations and inequations). The local price for $\lambda>0$ is

```math
 \Phi_v(T)=\inf_{g_i}\left[
 \lambda\log F_v\big((\bigotimes_i g_i)T\big)+
 \sum_i a_i\log\sum_j s_j(g_i^{-1})^{\lambda/a_i}
 \right].
 \tag{2}
```

Here $g_i$ are invertible. At infinity $s_j$ are singular values. At finite places compute the infimum over $\overline{K_v}$ with the extended absolute value; $s_j$ are absolute values of the diagonal factors in an isometric Smith decomposition. Equivalently the variable is an auxiliary norm $N_i(x)=S_i(g_ix)$ and the $s_j$ measure the identity from $N_i$ to $S_i$. The infimum permits the completion in real scaling parameters. All log prices are $-\infty$ on zero.

**Fixed-star theorem.** Both prices are additive on grouped products. The first is monotone for restrictions, the second for local contractive restrictions; $\Phi_v(cT)=\Phi_v(T)+\lambda\log|c|_v$. In a sum over $S$ with trivial legs elsewhere, log prices combine by

```math
 \operatorname{soft}_{b}(x_j)=b\log\sum_j e^{x_j/b},\qquad
 b= A_S,\ A_S+\lambda/2,\ A_S
 \tag{3}
```

respectively for $H_a$, complex and finite prices, with $\operatorname{soft}_0=\max$. In particular the exponentials with the corresponding full-site normalizations are order-preserving semiring homomorphisms. The exponential of $\Phi_v$ is continuous, and at infinity $\Phi_v$ is plurisubharmonic. For a nonzero tensor over $K$,

```math
 \Phi_v(T)\le H_a(T)+\lambda\log F_v(T),\qquad
 \sum_v n_v(\Phi_v(T)-H_a(T))\ge0 .
 \tag{4}
```

For a linear operation $L:\bigotimes_i V_i\to\bigotimes_i W_i$, write $\widehat L$ for its tensor with the two legs $V_i^*,W_i$ grouped at site $i$. With any additional legs,

```math
 \Phi_v((L\otimes 1)T)
 \le \Phi_v(T)+H_a(\widehat L)+\lambda\log\|L\|_{v,\mathrm{op}}.
 \tag{5}
```

Here $H_a(\widehat L)$ is the exact uniform increase of $H_a$. In particular moving a leg of dimension $q$ from $i$ to $j$ costs at most $(a_i+a_j)\log q$ in either functional. No compatibility between choices of arm lengths on *different* stars is asserted.

**Elementary conventions.** A tensor is concise if each flattening has full image on its output leg. One can replace the legs by these images. For (2), a contraction $C$ pushes the auxiliary norm down to its quotient norm on the image. The identity from there to the standard norm has singular values bounded termwise by the old ones: use a norm-one section for the quotient and compose with $C$ (or take the norms of the best errors of approximation by ranks $<j$). Give a complementary orthogonal space arbitrarily large auxiliary norm. This proves contractive monotonicity, hence also invariance under the concise replacement by projections and inclusions. Ultrametric splittings here follow from pivoting on entries of largest modulus; every subspace of a standard max space can be carried to a coordinate subspace by isometries.

In each leg the objective is unchanged by scalar rescaling of its auxiliary metric. Normalize its smallest expansion to one. The summands in the penalty then are nonnegative. For concise $T$ a bound on the objective bounds every largest expansion, by contracting the other legs against fixed bounded covectors spanning the given leg through $T$ (their new dual norms cannot increase). This also shows finiteness on nonzero tensors. At infinity the minimum is attained. The finite-place analogue is made precise in §4.

## 2. Complex critical metrics and the geometric limit

Write $r_i=\lambda/a_i$. At a minimizing tuple let $Y=(\bigotimes_i g_i)T$ and let $\rho_i(Y)$ be the flattening matrix times its adjoint, divided by $\|Y\|^2$. Differentiating on the left along $e^{tX_i}$ with $X_i$ Hermitian gives the equations

```math
 \rho_i(Y)=\frac{(g_i g_i^*)^{-r_i/2}}{\operatorname{tr}(g_i g_i^*)^{-r_i/2}} .
 \tag{6}
```

These equations are also sufficient. The log norm along these paths is convex by diagonalizing the $X_i$ and using log-sum-exp. The sum of the largest $j$ log singular values of $g_i^{-1}e^{-tX_i}$ is the log operator norm of its $j$th exterior power. It is convex: test against a unit vector in the adjoint operator, where the exponential is on the left, then take the supremum. Total log determinant is affine. Majorization and the symmetric convex log-sum-exp give convexity of the entire penalty. The paths reach every competing tuple up to left unitaries, by polar decomposition. For a product of critical tuples both sides of (6) tensor exactly. This proves the reverse inequality in product additivity even for arbitrary mixing after grouping; the forward inequality uses product competitors.

For a sum with at least two sites, normalize the trace in each denominator to one separately on every summand. For prices $x_b$ let $q_b\propto\exp(x_b/(A+\lambda/2))$ with sum one. Use block metrics multiplied on block $b$ by $q_b^{-a_i/\lambda}$. The right sides of (6) now have block masses $q_b$. The squared norms on the left are proportional to $\exp(2x_b/\lambda)q_b^{-2A/\lambda}$, hence have the same masses; cross terms vanish by the separate blocks on another leg. The value is (3). This locates the extra $\lambda/2$ in the use of *squared* mass, not in a correction added to the arm lengths. Zero summands may be discarded. For a sum on a subset omit all trivial outside legs. The singleton case is just the norm of a vector.

The following upper bound works at every place. In a basis realizing (1), the support entropy equals

```math
 \inf_{u}\left\{\max_{\alpha\in\operatorname{supp}T}\sum_i u_{i,\alpha_i}
 +\sum_i a_i\log\sum_j e^{-u_{ij}/a_i}\right\}.
 \tag{7}
```

This is Gibbs duality and convex minimax with the compact support simplex. Sort each basis by increasing $u_{ij}$, then orthogonalize, keeping all prefix subspaces, with standard unit lengths. The new support maximum cannot increase. Give the new vectors auxiliary lengths $e^{u_{ij}/\lambda}$, approximating by value-group lengths if necessary. The norm term is at most $\lambda\log F_v(T)$ plus the old maximum, proving the first inequality of (4).

To see $H_a=\lim_{\lambda\downarrow0}\Phi_\infty$, take a sequence of near-minimizing singular bases converging to a product of unitary bases. Use a maximizing distribution on the support in the limit bases. Its entries see coefficients bounded away from zero on its finite support throughout the tail. The maximum of the log rescaled coefficients dominates their average against this distribution. Gibbs applied to the inverse singular values cancels these averaged scales and leaves at least $H_a(T)+O(\lambda)$. This proves the limit; it passes additivity and the geometric direct sum law to (1). A general fixed restriction is contractive after rescaling by constants, whose log costs vanish in the limit. These geometric properties themselves are known; see [S] and [B].

For comparison with complex entanglement measures, at fixed unitary bases and $\|T\|=1$, minimization over scales in (2) gives exactly

```math
 \max_\pi\left\{\sum_i a_i h(\pi_i)-(\lambda/2)D(\pi\,\|\,|T_\alpha|^2)\right\}.
 \tag{8}
```

Indeed apply Gibbs to the squared norm, then the same minimax as in (7). Thus after dividing by $A$ and varying unitary bases this is the basis-optimized expression of [BV], with entropy weight $a_i/A$ and Rényi parameter $\lambda/(2A+\lambda)$ (convert logarithm bases). Product additivity removes the need for regularization of this expression here. We make no priority claim for the complex formula.

## 3. A flagged product lemma over the residue field

Here we need a variant of the permutation method of Sayed Barez [B, §§2–5]. His block condition permits changes **inside** blocks. The condition here also tests triangular shears **between** blocks, and on products the blocks are reordered and equal weights may merge. We supply the argument since simply citing block balance would leave a gap.

Work over an algebraically closed field, of any characteristic. On each leg fix a reference flag with strictly positive per-coordinate probabilities $p_{ij}$, summing to one on that leg. Prefix spaces have the **smallest** probabilities first; include a flag step at each strict jump. The tensor is *flag-balanced* if in every adapted basis its support carries a distribution with exactly these marginals.

A test filtration $R$ assigns real weights $r_j$ in some basis, with descending spaces of weights $\ge t$. Two flags have a common splitting basis by taking successive complements in their pairwise intersections. Let $\nu_R(T)$ be the least sum of the test weights on its support, intrinsic by tensor filtration. Write $\operatorname{tr}_p R=\sum_j p_j r_j$ in a common splitting with the reference flag; the pairing of the jumps is intrinsic. By separation of the convex hull of the marginal vectors of the individual cells, balance is equivalent to

```math
 \nu_R(T)\le \sum_i\operatorname{tr}_{p_i}R_i
 \quad\text{for all test filtrations.}
 \tag{9}
```

In particular a balanced tensor is concise: simultaneously split a proper flattening image with the reference flag to see the contradiction.

**Flagged product lemma.** If $T,U$ are flag-balanced, then $T\boxtimes U$ is flag-balanced for the product flags: in product bases order by $p_{ij}q_{ih}$ increasing, merging ties. These spaces are intrinsic, since changes of reference splittings are triangular. Also, on at least two legs a direct sum of balanced tensors is balanced for probabilities $\beta_b p_{ij}^{(b)}$ on the blocks, with common positive block masses $\beta_b$ summing to one, in the same increasing-order convention.

*The canonical small cover.* For a concise tensor minimize

```math
 J(R)=\sum_i\operatorname{tr}_{p_i}\exp(R_i)
 \quad\text{subject to}\quad \nu_R(T)\ge0.
```

The test filtrations at the minimum are unique. Here are details of the flag issue. In any fixed basis splitting a test, the contribution to $J$ of a leg is the **maximum** of weighted sums of exponentials for a fixed finite set of permutations of its probabilities. Indeed, the sum of exponentials of the induced weights on a reference prefix is the minimum over its nonzero Plücker coordinates of the corresponding sum of exponentials. Select coordinates greedily in increasing order of the test weights until their restrictions form a dual basis on that prefix. This captures its intersection dimensions with all descending steps. The selected sets are nested for nested prefixes, since independence of the next coordinate modulo earlier ones on a smaller space implies independence on the larger. Subtract these prefix sums times the positive probability jumps from the largest probability times the total sum. This proves the maximum formula, with the permutations coming from nested nonzero minors. It is strictly convex because every probability is positive. Split any two competing test filtrations simultaneously, **not** necessarily with the reference, and interpolate in those coordinates. Feasibility is preserved and strict convexity proves uniqueness. Existence follows by ordinary compact minimization for each of the finitely many support and minor patterns: $J\le k$ bounds all weights above, and concision and feasibility bound them below.

Failure of (9) permits a common shift to $\nu_R=0$ with negative total weighted trace, and then a small positive rescaling gives $J<k$. Better, shift each leg separately so its weighted trace is strictly negative and the shifts sum to the required total. Exponentiating small multiples now gives each contribution $\le c<1$. On the $N$th power tensor, product test bases give $J\le k c^N$. The minimizing filtration is invariant under every symmetry preserving the tensor and reference flags; its steps $U_i$ of weights $\ge0$ cover the tensor, meaning it lies in the sum of the spaces with one leg restricted to $U_i$. The $p_i^{\otimes N}$-mass of each $U_i$ is at most $k c^N$. Mass means the sum of the reference weights on the associated graded of the subspace, with dimensions counted. In particular, projection of the subspace onto *any* coordinate subspace of constant reference weight $w$ in an adapted basis has rank at most $\mathrm{mass}/w$: the projection kills the reference levels strictly below $w$.

For a direct sum use just one copy. Independent rescalings on its blocks in one leg can be counteracted in a second leg. Thus the unique minimizer splits on each leg by summand. The minimum support weight is then the minimum over summands, whereas the weighted trace is their $\beta$-average. Equation (9) on the summands implies nonnegative total trace for this feasible minimizer, hence $J\ge k$. This proves the sum assertion.

*Contractions with prescribed shape.* For rational $p$ choose an integer $D$ clearing all denominators. In addition to $T^{\otimes D}$ include on each leg, for $1\le j<n_i$, precisely $D(p_{i,j+1}-p_{ij})$ copies of the volume vector of the $j$-dimensional reference prefix, in its exterior power. Denote the resulting vector by $Z$, with the same $\prod_i SL(V_i)$ acting throughout. For trace-zero tests its least total weight is

```math
 D\nu_R(T)+D\sum_{i,j}(p_{i,j+1}-p_{ij})\sum_{h\le j}r_{ih}
 =D\left(\nu_R(T)-\sum_i\operatorname{tr}_{p_i}R_i\right)\le0 .
```

This is Hilbert–Mumford semistability of $Z$.

We spell out the input from [B, proof of Lemma 2.1, pp. 4–5] to make the type of representation explicit. For a semistable vector in any finite rational module $W$ of a product of special linear groups there is a positive degree $d$ and for all $m$ an invariant multilinear form on $W^{\otimes dm}$ with **bounded auxiliary vector slots**, nonzero on that power of the vector with some auxiliary inputs. Indeed an invariant polynomial $f$ of degree $d$ nonzero there gives an invariant functional on $(W^{\otimes d})^{\mathfrak S_d}$, without polarization denominators. The lifting step in [B] uses a fixed auxiliary representation $B$ to extend $f\otimes 1_B$ to $W^{\otimes d}\otimes B\to B$. In characteristic zero use complete reducibility. In positive characteristic take the external product of sufficiently high Steinberg modules. If $Q$ is the quotient by the symmetric fixed subspace, $Q^*\otimes B$ has a good filtration by the large dominant twist argument (filter by Borel weights and apply Kempf vanishing), so $\operatorname{Ext}^1_G(B,Q^*\otimes B)=0$ since $B$ is Weyl. This gives the extension by adjunction. Iterating uses the same $B$ and a single end matrix coefficient. The end modules $B,B^*$ are quotients of bounded tensor powers of the defining spaces as in [B]. These steps do not use a separate group at each occurrence of a leg.

Apply this to $Z$, plug in its fixed flag vectors and leave the auxiliary inputs free. The resulting form on $N=Ddm$ copies of $T$ and bounded auxiliary vector slots is invariant under the upper unitriangular groups preserving the complete reference splittings. It has diagonal multidegrees

```math
 \lambda_{ij}=Np_{ij}+O(1)
```

including the auxiliary slots. In fact the total number of vector occurrences of each coordinate before plugging the flags is constant within a leg by the special-linear diagonal torus. The flag slots use $N(p_{i,n_i}-p_{ij})$ occurrences of letter $j$. The bounded offset is common within a leg.

Here is an elementary straightening argument valid also in small characteristic. Order letters from *largest probability to smallest*, so the multidegrees form a partition. A multilinear form of this weight invariant under the indicated unipotents is spanned by products of determinants on the first $h$ letters in this reversed order, in disjoint groups of slots of heights the column lengths of the partition. To see this, the lexicographically first nonzero word must be ballot. Fix the slots of all but two consecutive letters and write $b$ for the number of the second. By adding the second basis vector to the first with a scalar parameter, the sum of coefficients over second-letter sets containing any specified set of size $<b$ vanishes. If a prefix has $j$ second letters and $j-1$ first letters, require the second letters outside that prefix and exclude its first letters by inclusion-exclusion. All these sums vanish since $(b-j)+(j-1)<b$. The original word is the largest present in this sum, all others earlier, a contradiction. A ballot word labels a standard tableau by recording the row of each slot. The product of the column determinants has precisely this word first, with coefficient one. Eliminate it and continue. For multiple legs apply this argument in each factor (invariants for separate groups factor).

Consequently there is a product of such forms nonzero on the tensor power with appropriate auxiliary inputs. Determinant columns meeting an auxiliary slot affect only a bounded number of original positions. Call these positions exceptional.

*The permutation lower bound.* Suppose that a product $T\boxtimes U$ fails (9). Take arbitrarily large $N$ common to the two arithmetic progressions of contraction degrees. Apply the small-cover construction above to this product. Its minimizing cover is invariant under $\mathfrak S_N\times\mathfrak S_N$ permuting the copies of $T$ and $U$ independently. The two nonvanishing contractions show that on some covering leg the product of the two corresponding forms does not vanish on $U_i$.

In that leg fix a pair of exceptional words retaining a nonzero contribution. Project to these words and to the exact remaining letter counts prescribed by the unaffected columns. This is a coordinate projection of constant weight

```math
 \exp\big(-N(h(p_i)+h(q_i))+O(1)\big).
```

The projected space is invariant under separate permutations of the remaining positions. Apply the unnormalized signed column permutations to a vector with nonzero determinant evaluation. A surviving word has distinct letters in each column. Its counts force the first letter in every column, the second in every column of height at least two, and so on by induction. Thus the result is a nonzero scalar times the product of the two canonical alternating column tensors. No factorial is divided out. Permuting the slots gives at least the product of the two standard-tableau counts in dimension: their lexicographically first words are distinct. By the hook-length formula for boundedly many rows with counts $Np_{ij}+O(1)$ the first count is $\exp(Nh(p_i)-O(\log N))$, and likewise for $q_i$ (bound the hooks rowwise by the row factorial with a bounded extra shift). The projection rank bound therefore forces mass at least $\exp(-O(\log N))$, contradicting $kc^N$.

Finally, for a fixed reference flag the permissible marginals form a rational polytope: intersect the finitely many support marginal polytopes over adapted bases, imposing constancy on tied blocks and the prescribed order. Approximate by positive rational points preserving the strict jumps. In taking products the resulting orders may refine new ties. Pass to a subsequence with one fixed refinement and use (9) for any given test, splitting it with that refinement. The limiting trace is the trace for the coarser tied flag, and $\nu_R$ does not depend on the splitting. This proves the lemma.

## 4. The nonarchimedean minimum

**Real scales and attainment.** One may work in a common algebraically closed valued extension with real log value group in which the infima for a given finite list are attained and unchanged. Here is one precise device. In sequences in $\overline{K_v}$ bounded in absolute value take the quotient by those with absolute value tending to zero along a fixed nonprincipal ultrafilter. The ultralimit absolute value makes this a field: invert on an ultrafilter-large set where the modulus is bounded below. Monic polynomials have roots by choosing bounded roots termwise, and every positive real modulus occurs by density. Every invertible matrix over this field lifts to a sequence uniformly bounded with uniformly bounded inverse on a large set. Exterior minors compute all its singular values by ultralimits. Hence no competitor in this field improves the original infimum. Conversely normalized minimizing sequences on concise tensors have the bounds in §1 and realize a minimum. The residue field is algebraically closed. We now use this extension, and denote reduction by a bar.

For each optimal metric $N_i$ choose an $N_i$-orthonormal basis in which $S_i$ is diagonal with lengths $e^{s_{ij}}$ in increasing order. On the residue space of the unit ball of $N_i$ the prefix flag at a strict jump is intrinsic: use reductions of $N_i$-integral vectors with $S_i$-length at most the given threshold. Define

```math
 p_{ij}=\frac{e^{\lambda s_{ij}/a_i}}{\sum_l e^{\lambda s_{il}/a_i}}.
 \tag{10}
```

Normalize $T$ by a scalar to have joint $N$-norm one and reduce, obtaining a nonzero residue tensor $T_0$ up to a unit. The following criterion holds at **any** tuple of metrics:

> The tuple minimizes (2) if and only if $T_0$ is flag-balanced for (10).

Indeed take any $N_i$-orthonormal basis and deform its lengths to $e^{-t r_{ij}}$ for $t\ge0$. Any competitor is joined to the tuple by such a path by simultaneous splitting. The log norm is a maximum of affine functions, with right derivative $-\nu_R(T_0)$ at zero, where $R$ is the test filtration on the reductions. For the identity from the varying norm to $S_i$, the largest $h$ log singular values have **sum** given by the maximum over $h$-minors of a constant plus $t$ times the column sum of the $r$'s. The penalty is therefore convex by the same majorization argument as in §2.

At a strict jump separating the top $h$ from the rest, in the original $S_i$-diagonal target basis only the top $h$ rows can give maximizing minors at zero, and the column choices are precisely the bases of the residue quotient by the smaller prefix. Their largest sum of test weights is the sum of the induced test weights on that quotient. This follows by greedy selection in decreasing test order, or by counting the images of each descending step. The full determinant has the total test derivative. Expressing the derivative of the log-sum-exp as a combination of these top sums, with coefficients the jumps of (10) and its smallest entry, gives exactly $\lambda\operatorname{tr}_{p_i}R_i$. All residue tests lift by lifting an invertible residue matrix. The criterion follows from (9) and convexity.

In product metrics the two residue tensors multiply, relative log lengths add, and the probabilities multiply. Section 3 applies even to coincident sums of relative lengths. This proves full product additivity. For direct sums of at least two legs normalize each denominator in (10) to one, put $q_b\propto\exp(x_b/A)$, and multiply the block metrics by $q_b^{-a_i/\lambda}$. All transformed blocks have equal norm; their nonzero reductions are balanced up to harmless scalar factors. The direct sum part of §3 now gives optimality. There is no squared-mass term. This proves (3), with the same convention for subsets and singletons as before.

## 5. The global bound

Take a finite set $\Sigma$ containing the infinite places and the places with $F_v(T)>1$. Choose arbitrary competitors in (2) at those places and use the standard norms elsewhere. One may use a common finite number field extension: for each finite place the finitely many algebraic local entries can be approximated by elements algebraic over $K$ in the chosen local closure. For example approximate the minimal polynomial of each by one over $K$ and use the simple-root lifting property. Take a normal closure over $K$ and transport each tuple to all places above its chosen place. Local norms and costs there agree and their weights sum to the original one. In the rest of the proof use the extended field, retaining the notation.

The metrics $N_i$ define Hermitian adelic bundles $E_i$. Let $\gamma_{ij}$ be their decreasing Harder–Narasimhan slopes with multiplicities, and $s_{ivj}$ the **decreasing** log singular values of $N_{iv}\to S_{iv}$. Then

```math
 (\gamma_{ij})_j\ \prec\
 \left(\sum_{v\in\Sigma}n_v s_{ivj}\right)_j .
 \tag{11}
```

At a filtration break, take the determinant of the corresponding subspace. Its degree for the standard norms is nonpositive by the product formula on any nonzero Plücker coordinate. Changing the norms adds at most the corresponding partial sum on the right, by exterior operator norms. Total degrees agree, and concavity on the right interpolates the breaks. This is majorization.

In bases adapted to the decreasing slope flags, put $b=\min_{\alpha\in\operatorname{supp}T}\sum_i\gamma_{i,\alpha_i}$. Then

```math
 \sum_{v\in\Sigma} n_v\log\|T\|_{N_v}\ \ge -b .
 \tag{12}
```

To see this, project $T$ to a nonzero component of total weight $b$ in the associated graded tensor product. At each place this projection from the filtration step is contractive: split each slope flag orthogonally there. Its target is a tensor product of semistable bundles of total slope $b$. We use **Chen–Yuan [CY], Theorem 1.2**, for Hermitian adelic bundles over a number field: the maximal slope of this tensor product is $b$. The projected line therefore has degree at most $b$. This gives the bound with all places, and omitted terms are nonpositive. For three legs with the third of dimension at most four one can instead use [BC, Theorem B]. The projected line tensored with the dual of the third graded factor maps nontrivially and contractively to the first two tensored together. Its source is semistable, and the image has rank at most four, so its slope lies between the source slope and the sum of the first two slopes.

Take a maximizing distribution $\pi$ on the support in these global adapted bases, with marginals $\pi_i$. Its weighted marginal entropy is at least $H_a(T)$. Rearrangement and (11) give

```math
 b\le\sum_{ij}\pi_{ij}\gamma_{ij}
   \le \sum_{ivj} n_v\pi_{ij}^{\downarrow}s_{ivj}.
```

For each local penalty Gibbs gives the lower bound $a_i h(\pi_i)+\lambda\sum_j\pi_{ij}^{\downarrow}s_{ivj}$. The scale terms cancel against (12); summing proves

```math
 \sum_{v\in\Sigma} n_v\Phi_v(T)\ \ge\
 \left(\sum_{v\in\Sigma}n_v\right)H_a(T)
```

on taking the independent infima. Enlarging $\Sigma$ proves the second inequality of (4), since the remaining summands are nonpositive by the first. Equivalently the sum of local gaps $H_a+\lambda\log F_v-\Phi_v$, weighted by $n_v$, is bounded by $\lambda$ times the logarithmic height. There is no averaging over a choice of spectral point in this model. Global semistability, not a formal property of a semiring, is the extra input to this argument.

## 6. Type blocks, operator cost and regularity

A sum of $m$ tensors in the same format can be made by taking their direct sum and summing the blocks at each site. This costs at most the largest price plus $C_v\log m$, with $C_v=A+(k+1)\lambda/2$ at infinity and $C_v=A$ at finite places. At infinity use the block maps with coefficient $\beta_j^{1/2}$ on every site, $\sum\beta_j=1$, absorbing the scalar $\beta_j^{-k/2}$ into each summand. Choosing $\beta_j\propto e^{\Phi_v(T_j)/C_v}$ gives

```math
 e^{\Phi_v(\sum T_j)/C_v}\le\sum_j e^{\Phi_v(T_j)/C_v}.
```

At finite places this follows directly from (3). Together with (4)'s pointwise upper bound and the format bound on (1) this proves continuity of the exponential. At infinity take a tensor-valued polynomial $f$ of degree $d$. Interpolate $f(0)^{\boxtimes n}$ by averaging $f(z)^{\boxtimes n}$ over the $(nd+1)$st roots of unity. Additivity and the log overhead just proved give $\Phi_\infty(f(0))\le\max_{|z|=1}\Phi_\infty(f(z))$ after division by $n$. On affine complex lines apply this also after multiplication by scalar polynomials approximating the exponential of a holomorphic polynomial. Harmonic polynomial comparison on disks gives subharmonicity (continuous boundary majorants can be uniformly approximated by trigonometric polynomials); the identically zero line is harmless.

For any competitors in (2), use their right singular or Smith bases on the original spaces. In $T^{\boxtimes n}$ group the words at each site by the counts $m_{ij}$ of its letters. This gives polynomially many joint blocks $B$. Put $\pi_{ij}=m_{ij}/n$ and write $s_{ij}$ for log inverse singular values paired to these basis vectors. Each block has leg ranks at most the corresponding multinomial coefficients. Orthogonal projection in the transformed bases gives

```math
 \begin{aligned}
 H_a(B)&\le n\sum_i a_i h(\pi_i),\\
 \log F_v(B)&\le n\log F_v(gT)+\sum_{ij}m_{ij}s_{ij}.
 \end{aligned}
```

Thus $H_a(B)+\lambda\log F_v(B)$ is at most $n$ times the objective (2), by Gibbs. The construction works unchanged with spectators grouped at each site.

Geometrically any application of $L$ costs at most $H_a(\widehat L)$ by taking its tensor and evaluating the input legs locally. Equality holds on a product of local coevaluations, whose geometric price is zero. Apply $L^{\otimes n}$ to each block. The geometric cost is at most $nH_a(\widehat L)$ and the norm cost at most $n\lambda\log\|L\|_{v,\mathrm{op}}$. By (4)'s pointwise bound on the new blocks and the logarithmic reassembly cost, division by $n$ and optimization give (5). If bases used finite local extensions, compute all prices over the same algebraic closure; (1) is unchanged by algebraically closed extension. Moving a leg is the case of a permutation whose grouped operator tensor is a wire times local factors.

In fact (2) is the **largest** product-additive price under the stated pointwise upper bound and a uniform logarithmic reassembly bound: apply the same argument without $L$ to any such price on tensors over the same algebraically closed local field. This maximality is relative to the chosen $H_a$, not a uniqueness theorem for [A].

## 7. Small tests and two obstructions

For a matrix on sites at distance $d$, let $\sigma_j$ be its nonzero local singular values or absolute Smith factors. Two-sided orthogonal reduction and (3) give

```math
 H_a=d\log\operatorname{rank}T,\qquad
 \Phi_v=c_v\log\sum_j\sigma_j^{\lambda/c_v},
 \qquad c_v=d+\mathbf 1_{v\mid\infty}\lambda/2.
```

This test alone follows already from [A]. The same formula for $\sum_j t_j e_j^{\otimes 3}$ uses $d=A$ and $\sigma_j=|t_j|_v$.

**A nonsplit-support check.** On a unit equilateral triangle put
$T=e_{100}+e_{010}+e_{001}$ in binary word notation. On every leg assign the probabilities $(2/3,1/3)$ to $(0,1)$, and give the identity from the auxiliary to the standard norm relative lengths $(p_j^{1/(2\lambda)})_j$. All three transformed cells have equal modulus. At infinity the normalized one-leg marginals are the indicated diagonal matrices. At finite places the small-probability prefix is the line of bit $1$. In every adapted basis the three single-one cells remain nonzero: replacing bit $0$ by a linear combination with bit $1$ only adds higher-weight cells, where here weight counts ones. Their uniform distribution certifies flag balance. Consequently

```math
 H_a(T)=\tfrac32 h(1/3,2/3),\qquad
 \Phi_v(T)=H_a(T)+\mathbf 1_{v\mid\infty}\tfrac{\lambda}{2}\log 3 .
```

**Why the discrete lattice alone is wrong.** Take $K_v=\mathbb Q_p$, two arms $1/2$, $\lambda=1$, and $T=\operatorname{diag}(1,p)$. If both $g_i$ in (2) must lie in $GL_2(\mathbb Q_p)$, the price is

```math
 \tfrac12\log\big(2(1+p^{-2})\big)>\log(1+p^{-1}).
```

Indeed normalize the transformed matrix max norm to one. The product of the largest inverse Smith factors is at least one by the original max norm. If strictly larger it is at least $p$, already too expensive. In case of equality the product of all four inverse Smith factors is at least $p^{-1}$ by determinant comparison. The two within-leg log gaps in base $p$ are nonnegative integers with sum at most one. One whole step on one leg is optimal under this constraint. Half a step on each leg gives the strictly cheaper correct answer in (2). The distinction is between the vertices and real scales of the metric geometry; this does not assert that algebraic extension is necessary for every other change of basis.

**Why triangles do not glue by simply assigning one weight per point.** In any single star the three sums of opposite distances for four distinct sites coincide: each is $\sum_{i=1}^4 a_i$. In the unit square they are $2,2,2\sqrt2$. Even an average of star distances has the same constraint. Thus this particular positive-arm construction cannot by itself give a Euclidean-plane pricing or the law of spectral points in [A]. It does not preclude a more general object with non-singleton couplings.

## Sources and boundaries

- [A] OpenAI, [Adelic comparison for tensors and Hodge filtrations, Appendix A, setup and theorem](https://github.com/openai/math/blob/main/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex#L311-L405). Its placed-tensor definitions, local spectrum, direct sum scales and comparison requirements are background, not new definitions claimed here.
- [S] K. Sakabe, M. L. Doğan and M. Walter, [Strassen's support functionals coincide with the quantum functionals](https://arxiv.org/abs/2601.21553), Theorem I.1.
- [BV] D. Bugár and P. Vrana, [Explicit error bounds for entanglement transformations between sparse multipartite states](https://arxiv.org/abs/2309.11429), equations (3)–(4), Theorem 3.13; see also P. Vrana, [A family of multipartite entanglement measures](https://arxiv.org/abs/2008.11108), Theorem 1.1.
- [B] S. Barez, [Tensor semistability and asymptotic slice rank over arbitrary fields](https://hexagonmath.org/pdf/2612.01299v1#page=4), §§2–5. The lifting and symmetric-group method of that preprint are essential antecedents to §3; the probability flag and the nonrectangular shape argument are given here.
- [CY] H. Chen and Y. Yuan, [On the tensor product of semistable Hermitian adelic vector bundles over an adelic curve](https://arxiv.org/pdf/2611.28474#page=6), Theorem 1.2. This is a preprint input to §5; we have not independently certified that paper.
- [BC] J.-B. Bost and H. Chen, [Concerning the semistability of tensor products in Arakelov geometry](https://www.sciencedirect.com/science/article/pii/S002178241200116X), Theorem B.

The fixed-star question is whether (2) gives an explicit simultaneous choice, not just an existential spectrum. The arguments do not choose the full planar law, identify its expectation on triples, or construct arithmetic monodromy actions.
