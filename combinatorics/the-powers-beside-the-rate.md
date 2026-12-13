# The powers beside the rate
## Planarity, small separating triangles and a chain of optimal faces

*Research manuscript · 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 在三角圈的对数重用问题里，发生概率和期望个数已有相同的幂指数，剩下相差若干个对数。本文定出所有这些对数的次数，连双对数也在内。同一个幂指数下，下一层取决于一个多面体的哪些面最优、这些面能否套成真包含链。两个拓扑细节不可略过：切开分叉边后其实只会出现平面片；而在同一批面上即使可能挖出不同的洞，也不能直接把带标记的二阶矩当成无标事件的概率。

## 1. Statements and notation

Use the model and definitions of [A noncomputable rate function][A]. For clarity, on the complete graph on $[n]$ take each unordered triple as a triangular face independently with probability $p=c/\sqrt n$, or take a uniform set of $\lfloor p\binom n3\rfloor$ faces. Here
$$
       0<c<c_*=\sqrt{27/256}\quad\text{is fixed},\qquad
       \xi=\log(c_*/c),\qquad x_n=\xi j/\log n .
$$
A filling of a triangular circuit $T$ is a simplicial triangular disc with that three-edge boundary and its vertices named in $[n]$, every face mapping nondegenerately to a present triple. For its face multiplicities $a_e$, let
$$
         s=\#\{e:a_e\ge2\},\qquad r=\sum_e(a_e-1)_+ .
$$
The set $D_j$ consists of unordered $T$ with a filling having $s\le j$ but none having $r\le j$. We assume $j\to\infty$, $0\le x_n\le L$ for any fixed $L>0$.

Recall briefly the finite data from [A, §§2–3][A]. An irredundant filling admits no strict improvement in the coordinatewise order with zeros included. For the set $X$ of its $K$ distinct required faces, called a record at $T$, add the cap $T$ and normalize by separating the components of vertex links. Call the resulting closed complex $Y$ and write $w=v(Y)-v(X)$, where $v$ counts incident vertices. Define
$$
       \mu(X)=v(X)-K/2=-b-w,\qquad b= -\mu(Y)-1/2 .
$$
Use only records with a face used at least three times. Cut along the graph $\Gamma$ of edges of degree at least three, and separate the visits at its vertices. This gives surfaces with boundary, namely the components of face adjacency across ordinary edges. The marked one, numbered $0$, contains the cap. Retain the scheme $\sigma$ made of the graph, the surfaces with their boundary identifications, and the marked index. Put $h=\#$ unmarked pieces. Let $k_i$ denote the number of boundary components of piece $i$. Write $f_i$ for its face count, **including** the cap for $i=0$. Thus $K+1=\sum_{i=0}^h f_i$.

In the space obtained by removing one interior point per piece, write the meridian of the marked puncture as a product of conjugates of meridians and inverse meridians at the others. Take the coordinatewise minimal vectors of occurrence counts $m$ among such expressions, zeros permitted, and form the finite matrix $C_\sigma$ with rows $((m_i-1)_+)_{1\le i\le h}$. By [A, (2)–(5)][A], the minimum $r$ using only $X$, even allowing omissions, is $\min(C_\sigma f)$, the least row value on $f=(f_i)_{i=1}^h$. Put
$$
 \begin{split}
 \theta_\sigma&=\max_{\alpha\ge0,\ {\bf 1}^{\!t}\alpha=1}
                           \min(C_\sigma\alpha),\\
 F_\sigma&=\{\alpha\ge0:\ {\bf 1}^{\!t}\alpha=1,\
                            C_\sigma\alpha\ge\theta_\sigma{\bf1}\}.
 \end{split}                                                        \tag{1}
$$
Use the finite list of realized schemes
$$
             \mathcal D_L=\{\sigma:b\le1/2+L/3,\ \theta_\sigma\ge3\}.
$$
It includes type II at $b=1/2,\theta_\sigma=3$. The lower envelope $R(x)$ on $[0,L]$ is the minimum of $b+x/\theta_\sigma$ over $\mathcal D_L$. Finiteness here is mathematical, not a uniform algorithm in $L$.

For a nonempty face $E$ of $F_\sigma$, including the polytope itself, let $S(E)$ be the coordinates not identically zero on $E$. Set
$$
 \begin{split}
    p_i&=k_i-7/2,\qquad
    q(E)=\dim E+\sum_{i\in S(E)}p_i,\qquad
    \gamma_\sigma=\max_E q(E),\\
    \ell_\sigma&=\max\{l:\ E_0\subsetneq E_1\subsetneq\cdots
                \subsetneq E_l,\ q(E_a)=\gamma_\sigma\ (0\le a\le l)\}.
 \end{split}                                                        \tag{2}
$$
All $E_a$ in (2) are nonempty faces. Use
$$
 W_n=\sum_{\sigma\in\mathcal D_L}
     n^{-b}\exp(-\xi j/\theta_\sigma)\,
                        j^{\gamma_\sigma}(1+\log j)^{\ell_\sigma}.     \tag{3}
$$

**Theorem 1.** In both probability models,
$$
             \Pr(D_j\ne\varnothing)\ \asymp\ \mathbb E |D_j|
                                       \ \asymp\ W_n .              \tag{4}
$$
The comparison constants depend only on $c,L$. In particular on the scale $j\asymp\log n$ these are half-integral powers of $\log n$ and nonnegative integral powers of $\log\log n$. For a compact subinterval of the open first phase, or reaching back to $x_n=0$ with $j\to\infty$, only the type II line contributes to leading order, with powers $-5/2,0$: the optimum is supported on the last disc alone. At a change of optimizer keep the sum (3), not just the line that wins the power of $n$.

Here and below the first phase means the interval before another *different* line first meets $1/2+x/3$. The statement is up to constant factors; it does not identify the limiting multipliers at later phases.

**Theorem 2.** Condition on $D_j\ne\varnothing$. With probability tending to one, every irredundant $s\le j$ witness at every exceptional circuit has scheme in $\mathcal D_L$ with $w=0$. Uniformly over these witnesses,
$$
  K-j/\theta_\sigma=O_{\mathbb P}(1),\quad
  f_0=O_{\mathbb P}(1),\quad
  \operatorname{dist}\big(f,(j/\theta_\sigma)F_\sigma\big)
                                      =O_{\mathbb P}(1).            \tag{5}
$$
For the first bound the limsup of the conditional tail at $u\ge0$ is at most $C e^{-\xi u/2}$.

## 2. A topological strengthening

**Lemma 3.** After the normalized closed image of any nonbare irredundant triangular filling is cut along its branch edges, every resulting piece is planar.

**Proof.** We use the normalization, lifting and cancellation facts of [T, §2][T] and [F, §2][F]. Glue back the source cap. The source sphere maps to $Y$ and adjacent triangles of the source cannot fold together on an ordinary edge. At a cap edge this also follows because a nonbare irredundant filling never uses the cap triple. Away from target vertices and branch edges the map is therefore a local homeomorphism, hence a finite covering over compact subsurfaces in this locus.

The orientable positive-genus cases are already excluded in [B, Lemma 2][B]. Directly, a torus with a disc removed could be embedded in the interior avoiding all vertices. A connected finite cover of this subsurface would embed in the source sphere. This is impossible: in degree $a$ its Euler characteristic is $-a$ and it has at most $a$ boundary circles. The same argument excludes a handle in any piece.

The marked piece is orientable: push forward the oriented sphere chain. The cap coefficient is one, and at ordinary edges the induced orientations on the two incident faces must cancel. Therefore the coefficients propagate with absolute value one and give an orientation on the whole piece.

Suppose an unmarked piece is nonorientable. Inside it choose a compact embedded Möbius band $B_0$ missing all vertices, hence also missing the seams and the cap. This can be done by a thin neighbourhood of a one-sided circle in the interior avoiding finitely many points. Each component of the preimage is a connected orientable finite cover of $B_0$, hence an annulus. Its two boundary maps, parametrized in parallel using that annulus, are homotopic in $B_0$ and therefore in $\partial B_0$: inclusion induces multiplication by two on infinite cyclic fundamental groups. Replace the map on each annulus relative to its boundary by a homotopy taking values in $\partial B_0$.

This last map need not be a diagram. Instead take a puncture in the interior of $B_0$ as the test point of the piece, and take the other punctures in the interiors of triangles as before, with the marked one in the cap. The changed sphere has no preimages of the first point and exactly the old preimages of all the others. Cutting paths to these preimages gives a meridian expression with count zero on the nonorientable piece, all remaining counts unchanged. The polygon argument of [A, §2][A] turns this into a filling with no use of that piece and no increase in any individual face count elsewhere. Projecting to the original names contradicts irredundancy. $\square$

In particular no projective-plane map estimate is needed for the powers in (2). A piece can still have several holes. This is why its number of rims, not just its number of faces, enters.

## 3. Entropy at bounded topology

All constants in this section may depend on the scheme. At first use distinct names before taking unlabelled counts with inverse-automorphism weights. A marked face, a specified rim parametrization or a numbering of the pieces is part of the structure when imposed. There are only boundedly many ways to order and direct the rims, name the graph slots and order the pieces once the normalized marked complex is given.

**Lemma 4.** For a fixed scheme, the unlabelled mass with specified sizes of the pieces is bounded above by
$$
               C c_*^{-K}\,(1+f_0)\prod_{i=0}^h (1+f_i)^{p_i}.      \tag{6}
$$
Conversely fix the marked piece as in any one realization. There is a choice of parity and minimum size for each unmarked piece such that for all sizes on those progressions one can construct records with mass at least
$$
                       c_1 c_*^{-K}\prod_{i=1}^h (1+f_i)^{p_i},    \tag{7}
$$
with $c_1>0$. Furthermore in (7) we can require this property:

> There are at most $C_1$ triangular circuits of the graph of $X$ which do not have a disc using each required triangle at most once and using **only unmarked pieces**.

Here the graph of $X$ uses just its own face edges, not all edges on its named vertex set.

**Proof.** The unrooted inverse-automorphism mass of simplicial spheres with $2m$ faces is comparable to $c_*^{-2m}(1+m)^{-7/2}$, by rooting at an ordered face and using [Luria–Peled, Theorem 2.1][LP]. The mass counts all flags: each flag has trivial stabilizer by propagation. For the upper bound subdivide every boundary edge of a piece by a private midpoint, successively splitting its incident triangle, and cone each resulting rim to its own new vertex, as in [T, (9)–(10)][T]. Copies of a branch edge are the only possible parallel edges before subdivision. The result is a simplicial sphere, by Lemma 3, with face count shifted by a bounded amount. Mark the $k_i$ cone vertices, their starts and directions in their links and the midpoint parities; link lengths at the cones are fixed. Thus one pays at most $C(1+f_i)^{k_i}$ on the unrooted mass. Mark the original cap in piece zero at further cost $f_0$. These data recover the pieces and the bounded gluing information recovers the model. Ordered boundary flags kill the stabilizers of individual pieces. This proves (6).

For the lower construction take a sphere with $2m$ faces and mark $k_i$ **distinct ordered face slots** for the holes of piece $i>0$. Each slot is a face, and can also be equipped with an ordered flag. Remove their interiors. In each slot insert a fixed collar from its triangular boundary to the prescribed rim of length $l$. The rim positions here are abstract, with identification onto $\Gamma$ only at the end. One explicit collar starts from the desired rim $v_0,\ldots,v_{l-1}$. Give each step its own fresh vertex $z_j$ and fill $v_jv_{j+1}z_j$. At $v_j$ put a fresh $t_j$ and use $v_jz_{j-1}t_j$ and $v_jt_jz_j$. This gives a private ring of length $2l$ also for a two-step rim; length one is impossible since graph edges have distinct endpoints. Join this ring to the triangular slot by a fixed triangulated annulus, for example by dividing the ring into three nonempty paths, coning them to the three respective slot vertices and adding bridge triangles at the joints.

The slots may meet. The new holes lie in their interiors and are disjoint. All vertices of the starting sphere are private to this piece. The collars have private rings; the only pairs of graph vertices used together there are the prescribed rim edges. After gluing the prescribed visits there is no new loop, doubled edge or repeated triangle, and the vertex links at the graph remain connected since each original sector of a link is still a path with the same ends. Choose the orientations at the slots to recover the given oriented boundary parametrizations, with only boundedly many choices. This makes a simplicial representative of exactly the scheme. The marked piece is unchanged. By [A, §2][A] the same positive minimal vector is attained and the record remains irredundant; this uses only the meridian expression and not the previous triangulations of the pieces.

Each collar costs a fixed extra area, so all sufficiently large sizes in a parity class occur. Reconstruction on the image with ordered graph and rim data has bounded ambiguity: from one prescribed side of a collar, continue across neighbouring edges according to its fixed triangle template. Inside the cut piece each such continuation is unique. The known template, which is connected across edges, thus recovers the slot, and the slot can be filled back by its original triangle. Marking the slots costs and gives a factor comparable to $m^{k_i}$; equivalently one works on flag-rooted spheres with the ordered slots and divides by the number of root flags, or uses orbit-stabilizer directly. These observations give (7) before the extra property.

To impose that property it suffices to control the number of simple triangular circuits on a sphere separating marked faces, with at least one marked face inside each side. Count with the marked slots above, using the interiors of faces to test sides. A circuit of the graph involving $\Gamma$ or the fixed marked piece or a private ring has only boundedly many possibilities, since each such vertex has bounded degree in this construction. Every other triangle lies in a starting sphere. If one side contains no marked face, that side is an ordinary disc in the unmarked piece, including when it is a single triangle.

We check that the **mean** number of separating circuits is bounded under the sphere mass with $k=k_i$ slots. For $k=1$ this is immediate. Root such a separating circuit with a direction, a start and a choice of side. Cut it to two triangular discs. With $a$ slots on the first side, $1\le a<k$, the mass after removing the sphere exponential is at most a constant times
$$
           \sum_{u+v=m-1}
                  (1+u)^{a-5/2}(1+v)^{k-a-5/2}.
$$
This follows by the ordered disc count, with slot choices on each side. Splitting at $u=v$, each half is $O((1+m)^{k-7/2})$: the small side has exponent either $-3/2$ or at least $-1/2$, and the large side has at most $k-1$ slots. This is at most a constant times the normalized mass with the $k$ slots. The estimate counts actual marked triangles, not just the event of existence. Keeping a fixed positive fraction of the choices on each sphere by Markov's inequality gives the stated property. $\square$

## 4. The lattice sum along an optimal face

This part is elementary and does not concern triangulations. Keep a fixed scheme in $\mathcal D_L$, write $F=F_\sigma$, $C=C_\sigma$, $\theta=\theta_\sigma$, $\gamma=\gamma_\sigma$, $\ell=\ell_\sigma$, and let
$$
                P(f)=\prod_{i=1}^h(1+f_i)^{p_i},\qquad
                J=j/\theta .
$$
All comparisons below are for large $j$.

**Lemma 5.** On the nonnegative integer lattice the following upper estimate holds, with arbitrary $u\ge0$:
$$
 \sum_{\substack{Cf>j{\bf1}\\ \sum f_i-J\ge u}}
             e^{-\xi\sum f_i} P(f)
 \ \le\ C_2 e^{-\xi J-\xi u/2} j^\gamma(1+\log j)^\ell .             \tag{8}
$$
A reverse estimate to within constants holds for $u=0$ even with $\sum f_i-J\le C_3$ and each coordinate restricted to the parity and minimum size of (7), for a suitable constant $C_3$.

**Proof.** Write $d_F=\dim F$, and integrate with respect to $d_F$-dimensional volume on the affine hull of $JF$, counting a singleton with mass one. We first prove
$$
                \int_{JF} P(y)\,dy\ \asymp\
                          j^\gamma(1+\log j)^\ell .                  \tag{9}
$$
Subdivide barycentrically into full-dimensional simplices. For one simplex the vertices are the barycentres of a complete flag of faces of $F$, scaled by $J$. Write the barycentric coordinates in decreasing order, rescaled to sum to $J$, as $z_0\ge z_1\ge\cdots\ge z_{d_F}\ge0$, considering every permutation of the vertices. The measure in the last $d_F$ coordinates changes by a fixed determinant factor and $z_0\asymp J$. Assign each coordinate $i$ that appears in the support of $F$ to the **first** vertex in this order with positive $i$-coordinate. The value of $1+y_i$ is comparable to $1+z_r$ for its assigned index $r$; a coordinate outside the support contributes one. Write $w_r$ for the sum of the corresponding $p_i$.

For the dyadic evaluation, take $M=\lfloor\log_2 J\rfloor$ and sort the scales $M\ge l_1\ge\cdots\ge l_{d_F}\ge0$ of $1+z_r$, $r\ge1$. The contribution for an upper bound is comparable after summing to
$$
         2^{Mw_0}\sum_{M\ge l_1\ge\cdots\ge l_{d_F}\ge0}
                           2^{\sum_{r=1}^{d_F}l_r(1+w_r)} .
$$
Indeed one can allow a bounded shift of $M$ for the upper bound. For the lower bound use full dyadic intervals up to $M-C_4$ so $z_0\ge J/2$ and $z_0\ge z_1$; within a common scale ordering costs at most a factorial. The shifts do not affect the comparison. With $l_0=M,l_{d_F+1}=0$ the successive gaps $l_r-l_{r+1}$ sum to $M$ and have exponents
$$
                         q_r=r+\sum_{a=0}^r w_a.
$$
If the largest exponent is attained $t$ times, the sum has order $2^{M\max q_r}(1+M)^{t-1}$. Set all nonmaximizing gaps to zero for the lower bound; sum them geometrically for the upper bound.

For a prefix of length $r+1$, its union of supports is the support of the largest face $E$ of that prefix in the original flag. Thus $q_r\le q(E)$ since $\dim E\ge r$, with equality only if $\dim E=r$. Whenever $q_r=\gamma$, this is an optimizing face of dimension $r$. Such faces in a given permutation form a chain, so there are at most $\ell+1$ of them. Conversely refine a longest optimizing chain to a full flag and read it in increasing dimension. Its prefix exponents are exactly the face scores of that flag. This proves (9), including $d_F=0$.

To obtain the lower estimate round each $y\in JF$ upwards in every coordinate to the required progression, adding a further two and observing the fixed minimum. Each row of $C$ has at least one positive entry since $\theta>0$. Therefore $Cf>j{\bf1}$ strictly. All displacements are bounded, so $\sum f_i-J=O(1)$, and $P(f)\asymp P(y)$. Each rounded vector has a preimage of bounded $d_F$-volume. This proves the lower bound.

For the upper bound put $s=\sum f_i-J$, nonnegative by (1). There is a constant $C_5$ such that
$$
                      \operatorname{dist}(f,JF)\le C_5 s .          \tag{10}
$$
Indeed divide by $J$ and consider the polytope $z\ge0,\ Cz\ge\theta{\bf1},\ \sum z_i\le1+\epsilon$, where $\epsilon=s/J$. At zero it is $F$. At small positive $\epsilon$ each vertex solves one of finitely many full-rank active subsystems and is affine in $\epsilon$. Discard systems infeasible arbitrarily close to zero; the remaining limit points are in $F$. Convexity gives the distance bound, and for $\epsilon$ bounded below it follows at once from the sum constraint.

For $a\le s<a+1$, cover $JF$ by unit balls from a maximal one-separated net. The sum of $P$ at its centres is $O(\int_{JF}P)$: the disjoint half-balls intersect $JF$ in volume bounded below by a constant depending only on $F$ for $J\ge1$, by taking small homothetic copies of $F$ about those points. Each centre accounts for at most $O((1+a)^h)$ candidate lattice vectors within distance $O(1+a)$ by (10), and the ratio of their weights to that of the centre is at most $O((1+a)^{\sum|p_i|})$. Sum the resulting polynomial against $e^{-\xi a}$ over $a\ge\lfloor u\rfloor$. This proves (8). $\square$

## 5. An overlap at full power

An estimate with unspecified powers of $\log n$ for the second moment would lose the precision in (4). We need to control not only collisions at the same circuit but **all** possible locations of a cap.

**Lemma 6.** Consider the family constructed in (7) for one scheme and with its fixed marked piece, restricting to $K=O(\log n)$ and $r_{\min}>j$. Count **distinct pairs** of records and their triangular circuits. Condition on the presence of a specified member $X$ of this family (its mark understood). The expected number of members $X'$ sharing a required face with $X$ is $O(1)$, uniformly in $X$.

**Proof.** Put $I=X\cap X'$ as face lists, and write $-b$ for their common level, that is, $\mu(X)=\mu(X')=-b$. The intersection is nonempty. For clarity we use the general attachment fact of [F, §2][F], not the three-form classification. It applies to any normalized capped irredundant image, irrespective of its level. For a nonempty proper face subset $U$ of that closed image, $\mu(Y)-\mu(U)\le-1/2$. At equality the complementary faces form an ordinary triangular disc with new interior meeting the old list precisely along its simple rim. The proof there uses the cyclic interface and the relative cycle count at remaining loss $1/2$, not a bound on the initial level. Applied with $U=I$, it gives
$$
                            \mu(I)\ge-b .                           \tag{11}
$$
When the inequality is strict, the union adds at most $-1/2$ in level (extra shared vertices can only lower the increment). Its conditional charge summed over that case is $O(n^{-1/2}(\log n)^C)$ by the free-circuit version of [T, (13)][T] with this additional loss, as in [A, (7)][A]. The old binary dimension is bounded since a binary cycle extends by zero on the cap and propagates through each ordinary piece.

At equality apply the attachment fact to each list with cap restored. In each, the complementary disc includes the cap and is entirely in the marked piece: its nonrim edges are ordinary and its face adjacency through these edges is connected. This includes the case when the complement consists of the cap alone. Consequently there are at most $2^{f_0}$ choices for $I$ inside the given $X$, and it includes every triangle in the unmarked pieces of $X$.

The rim of the complementary disc for $X'$ lies in the graph of $I$. It cannot have a filling using each face at most once from the unmarked pieces of $X$. Otherwise cap that filling by the complementary disc with the new cap omitted: more explicitly, glue along the rim to obtain a sphere, then delete the new cap. The two face lists are disjoint. This gives a filling with no repeat at the circuit of $X'$, by the multiplicity convention of [A, §2][A], contradicting $r_{\min}>j$. So there are only boundedly many possible rims by (7).

For each rim, the complementary disc in $X'$ has bounded size since it too lies in the fixed marked piece. With $a$ interior vertices it costs at most $C n^a$ choices including the new mark, and has $2a$ new required faces, the other one being the omitted cap. Its conditional charge is $O(1)$. This also counts a different mark on the very same list. Summing proves the lemma. $\square$

## 6. Probability and location

Use (6)–(7) and the two cuts of [A, §4][A] for $s\le j$ records. Thus for arbitrarily large $B$ we may discard $K>C_0\log n$ or $d+w>D_0$, with $d=b+5/2$, at total expected record count $O(n^{-B})$. These estimates and the arguments below use upper bounds by charging $p$ per new face; the lower estimate for presence on $O(\log n)$ prescribed faces is $(1+o(1))p^K$ also in uniform order.

Any witness under consideration at an exceptional circuit has a third use, and $r_{\min}>j$ on its own list. In particular $K>j/\theta_\sigma$. From [A, (6)][A] every retained scheme outside the intercept range of $\mathcal D_L$, and every $w>0$ case in that range, is negligible relative to (3): the first line is available for comparison and the list under the cuts is finite. For clarity, for $w>0$ compare to the same normalized line if $\theta_\sigma\ge3$, and to the first line otherwise. The extra $n^{-1}$ absorbs all polylogarithms. For $w=0$ and $\theta_\sigma<3$ the suppression beyond $e^{-\xi j/3}$ is exponential in $j$, not necessarily a power of $n$. Sum the polynomial in $K$ in [A, (6)][A] starting at $K>j/\theta_\sigma$ against $e^{-\xi K}$ to make the prefactor polynomial in $j$, which suffices. No witness is possible at $\theta_\sigma=0$.

Now take a remaining scheme. For fixed sizes, multiplying (6) by the naming and probability factors bounds the expected number of records at their marks by
$$
        C n^{-b} e^{-\xi K}(1+f_0)\prod_{i=0}^h(1+f_i)^{p_i}.        \tag{12}
$$
The inverse automorphism convention accounts for injective naming; an upper bound may use $n^{v(X)}$ in place of the falling factorial. Sum over the marked size using its exponential tilt, and over $C_\sigma f>j{\bf1}$ by (8). This gives the required upper bound on the expectation. The tail with $K-J\ge u$ is bounded by $C e^{-\xi u/2}$ times the same term of (3): apply (8) at $(u-f_0+1)_+$, then use the remaining summable exponential in $f_0$. Equation (10) and $K-J\ge f_0-1$ control the other two quantities in (5).

For the lower bound use the family of (7), with the restricted lattice sum at the end of Lemma 5. Every member has $r_{\min}>j$ and $K=j/\theta_\sigma+O(1)\le j$ eventually. Thus $s\le j$ is automatic. If $Z$ counts present distinct marked records in this family, (7) and Lemma 5 give
$$
                    \mathbb E Z\ \gg\
      n^{-b}e^{-\xi j/\theta_\sigma}j^{\gamma_\sigma}
                                     (1+\log j)^{\ell_\sigma}.      \tag{13}
$$
Here $(n)_{v(X)}\sim n^{v(X)}$; different orderings of the same bounded graph and pieces cost only a constant factor. At each size vector count its members just once: from a record and circuit the restored cap and the ordinary pieces are determined, so even across size choices only bounded ordering ambiguity occurs.

Pairs with disjoint required lists contribute at most $(\mathbb E Z)^2$ to the second moment. Lemma 6 bounds the remaining part by $O(\mathbb E Z)$. As $\mathbb E Z=o(1)$ by (12), Cauchy–Schwarz gives probability at least a constant times (13) of some such member. An outside $r\le j$ filling must, even after descent to an irredundant record, use a new face on the same circuit. The fixed-circuit estimate of [A, (7)][A] makes the expected number of members with a retained such competitor $O(n^{-1/2}(\log n)^C\mathbb E Z)$. The probability of a discarded competitor is negligible globally by taking $B$ large enough. This proves the lower bound for this term; taking the maximum suffices since the sum is finite. The expectation tail bound above divided by this probability proves Theorem 2 as well. $\square$

## References

* [A] [A noncomputable rate function][A], §§2–4.
* [B] [Filling discs with a sparse set of branch edges][B], Lemma 2.
* [F] [When a third use is forced][F], §2, in particular the attachment fact.
* [T] [A third Brownian family and all the mean coefficients][T], §§2–3.
* [LP] Z. Luria and Y. Peled, [On simple connectivity of random 2-complexes][LP], Theorem 2.1.

[A]: a-noncomputable-rate-function.md
[B]: branch-edges.md
[F]: when-a-third-use-is-forced.md
[T]: a-third-brownian-family-and-all-mean-coefficients.md
[LP]: https://arxiv.org/pdf/1806.03351#page=3
