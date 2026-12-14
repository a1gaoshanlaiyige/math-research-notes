# Analytic conjugacy near the whole trapped set of an open billiard
## The marked-length implication and a finite-block correction to the converse

*Research draft. Proposed proof, not externally reviewed or formally verified. No priority claim.*

> **导读**　有三座凸障碍物，一条光线每次碰到哪一座，记一个字母。双向永远不飞走的轨道，在碰撞截面上只占一个康托集。若两套障碍物的每个循环词都有相同的路程，能不能在整个康托集的一个**开邻域**上，用同一个解析变换对齐两边的碰撞？
>
> 下面给出肯定的候选证明。难处在“同一个”。从每个周期点出发都可以配局部坐标，可是周期越长，向外传递的坐标可能越小。我们用两种方式做共轭：一种半径统一，却不知道两片是否接得上；另一种在一条稠密的同宿网络上接得上，却没有半径保证。把它们沿同一条轨道比较，首个不同的泰勒项必须向前向后都消失，这就把两种优点合到了一起。
>
> 反过来不能只说解析共轭。把整张场地放大一倍就是反例。我们还刻画了标记解析共轭到底容许怎样的路程差。本文不把相空间换坐标说成在平面上找到了刚体运动。

### 1. Statements

Remove $`b\ge3`$ pairwise disjoint compact convex bodies with regular real analytic boundaries of strictly positive curvature in the Euclidean plane. No line meets three of them. Write $`F`$ for the collision map, $`\Lambda`$ for its trapped set on the collision section (trajectories making collisions forever in both directions), and $`L(w)`$ for the flight length of the periodic trajectory with cyclic word w. Words have no consecutive equal letters, including across the end. A repetition counts its full length. Mark the bodies and use the same alphabet on a second table, denoted by tildes.

Use counterclockwise arclength s and the tangential component r of the outgoing unit velocity; the incoming velocity has the same tangential component. Write

```math
       \alpha=r\,ds,\qquad \omega=ds\wedge dr,\qquad
       \tau=\text{distance to the next collision}.
```

The sign convention is $`d\tau=F^*\alpha-\alpha`$. A marked conjugacy takes a point of $`\Lambda`$ to the point with **the same bi-infinite word**, with time zero specified. Equalities of germs near $`\Lambda`$ hold on an open neighborhood, shrunk for compositions as necessary. No invariant open neighborhood is required.

**Theorem 1.** If $`L(w)=\widetilde L(w)`$ for all cyclic words, the marked correspondence extends to a real analytic symplectic diffeomorphism H between neighborhoods of the two trapped sets. There is a real analytic scalar u such that

```math
 HF=\widetilde F H,\qquad H^*\widetilde\alpha-\alpha=du,\qquad
             \widetilde\tau\circ H-\tau=u\circ F-u.                 \tag{1}
```

These are identities of germs. H is unique as a germ; u is unique up to a common constant. Conversely (1) for a marked diffeomorphism implies equality of the marked lengths.

Here is a version for the collision maps alone. For a function B on admissible blocks of some fixed finite length let $`\sum_w B`$ mean the sum over all positions in w, reading cyclically, also when the block length exceeds the period.

**Theorem 2.** The following conditions are equivalent:

1. The marked correspondence has an analytic diffeomorphism extension conjugating the collision maps as germs.
2. It has a nonsingular $`C^\infty`$ Whitney extension on the trapped set. Here it suffices that for every finite k there is a $`C^k`$ extension near the set with nonsingular first derivative there; we do **not** require the extension to conjugate off the set.
3. For some real $`c>0`$ and some B as above,

```math
                  \widetilde L(w)=c L(w)+\sum_w B
                      \qquad\text{for every cyclic word }w.        \tag{2}
```

The analytic extension in 1 is unique as a germ and $`H^*\widetilde\omega=c\omega`$. The factor c is unique and the block sums in (2) are unique. This criterion does not assert geometric realizability of arbitrary B.

[Osterman, *On length spectrum rigidity of dispersing billiard systems*](https://doi.org/10.3934/jmd.2023025), [author version](https://arxiv.org/pdf/2208.12244), §6, Conjecture 2 asks for an equivalence of marked lengths and neighborhood analytic conjugacy for three scatterers. Theorem 1 gives the implication from lengths. For the reverse implication one must specify what the conjugacy preserves. Literally, dilation by $`c\ne1`$ gives a marked analytic collision conjugacy $`(s,r)\mapsto(cs,r)`$, but scales all lengths. We give the normalized equivalence (1) and the criterion (2), not an assertion that area normalization alone kills the block term. Nor do we claim isometry of the tables. Osterman's Theorem A treats a single homoclinic channel using a family with two excursions. [Florio and Leguil, *Smooth conjugacy classes of 3D Axiom A flows*](https://arxiv.org/pdf/2010.04120), Theorem C, give a symplectic Whitney regularity result for hyperbolic billiards, with a roof coboundary. We give a direct proof from marked lengths, and a separate argument for the Whitney upgrade. See also [Bálint, De Simoi, Kaloshin and Leguil](https://arxiv.org/abs/1809.08947) for the symbolic setup and recovery of dynamical information from lengths. The proof below does not use any of these inverse theorems.

### 2. The coding and the linear frames

We include details to fix the uniformity and orientation. Put $`\Sigma=\{\xi\in\{1,\dots,b\}^{\mathbb Z}:\xi_j\ne\xi_{j+1}\}`$, with left shift T. Use a symbolic metric with distances comparable to $`2^{-N}`$ for agreement on $`[-N,N]`$ up to the first disagreement. This is a mixing shift.

For a cyclic word minimize the sum of lengths with vertices in the indicated **closed bodies**. Each vertex lies on its boundary: its incoming and outgoing directions cannot coincide, since the point cannot lie between the two neighbors by convexity, disjointness and non-eclipse. The first order condition is specular reflection with the outgoing velocity pointing out. Compactness, finitely many triples and the same argument give a uniform strictly positive lower bound on the cosine with the outward normal. Open legs are unobstructed. Periodic approximation and compactness now give a trajectory for every two-sided word.

For uniqueness, take two trajectories on a common word interval $`[i,j]`$ and let $`d_k`$ be the distances of corresponding vertices. The gradient of the segment length sum at an interior vertex is minus twice the normal cosine times the outward normal there. Uniform positive curvature and compactness give
$`(P-Q)\cdot n(P)\ge c_0 |P-Q|^2`$
for any points of the same boundary and outward unit normal n, with $`c_0>0`$. Monotonicity of the gradient of the convex length sum therefore gives, for a uniform C,

```math
 \sum_{i<k<j}d_k^2
       \le C\big[d_i(d_i+d_{i+1})+d_j(d_j+d_{j-1})\big]
       \le \tfrac12\sum_{i<k<j}d_k^2+C'(d_i^2+d_j^2).                \tag{3}
```

The endpoint gradients are Lipschitz functions of their two vertices by separation of the bodies. Thus deleting the endpoints contracts the sum of squares by a uniform factor less than one. Starting with a bound linear in word length proves uniqueness and exponential closeness in the middle, also of the velocities. Every trapped trajectory is included; a tangency on such a trajectory is impossible by the same triple condition. The coding $`\pi:\Sigma\to\Lambda`$ is a Hölder homeomorphism onto its image. Each branch of F and its inverse extends real analytically near the appropriate compact portion, with a uniform complex margin, by transversality.

The distance between two successive boundary points has first derivatives $`-r,r'`$. At such a pair its Hessian has entries $`a,d`$ on the diagonal and c off it, where, for length l, cosines $`u,v>0`$ and curvatures $`\kappa,\kappa'`$,

```math
    a=\kappa u+u^2/l,\quad d=\kappa'v+v^2/l,\quad c=uv/l .
```

In this paragraph c is a local notation only. In particular $`ad>c^2`$, and

```math
             -DF=\begin{pmatrix}a/c&1/c\\(ad-c^2)/c&d/c\end{pmatrix}
```

has determinant one with all entries uniformly positive and bounded. Thus $`\omega`$ is preserved. The projective action on the positive quadrant contracts log slope uniformly: for entries $`A,B,C,D`$ the derivative in log slope at $`z>0`$ is $`z/((A+Bz)(C+Dz))`$, bounded away from one. The same holds on the quadrant $`(+,-)`$ for the negative inverse, using absolute slope. Intersecting successive images produces unstable and stable lines respectively, with angles separated. The projective derivative of a determinant-one product in angular coordinates is the inverse squared norm of the image of the unit vector. Hence there is uniform exponential expansion on the first line and contraction on the second. The lines depend Hölder continuously on the code: iterate the contracting slope maps on sections, taking the Hölder exponent so small that the uniform contraction times the shift Lipschitz constant to that exponent is less than one. The iterates then have bounded Hölder seminorms.

Use a symplectic frame with stable vector first, unstable second, both with positive position component. Scale the first by an adapted norm so that

```math
        L_\xi=\operatorname{diag}(a_\xi,a_\xi^{-1}),
         \qquad 0<c_1\le |a_\xi|\le c_2<1,\qquad a_\xi<0             \tag{4}
```

is the one-step linear map in consecutive frames. For instance, on the stable line take the sum of the norms of the first N forward images starting at time zero, weighted by $`\delta^{-i}`$ for $`\delta<1`$ larger than the uniform exponential contraction rate. With N large the stable operator norm is at most $`\delta`$; take a unit vector for this norm and adjust the unstable vector for determinant one. The frames are Hölder. In affine coordinates with these frames the analytic maps centered along the orbit therefore have uniformly Hölder Taylor coefficients, bounded exponentially in degree (by Cauchy estimates on a common smaller box).

### 3. A uniform analytic normal form along orbits

We need charts on a **fixed** radius over the two-sided shift. They are centered at individual points; there is no compatibility assertion on overlaps yet.

**Lemma 3.** There are real analytic symplectic charts $`C_\xi`$, taking zero to $`\pi\xi`$ with derivative the chosen frame, in which

```math
    F C_\xi=C_{T\xi}N_\xi,\qquad
    N_\xi(X,Y)=(X l_\xi(I),Y/l_\xi(I)),\quad I=XY,\quad
    l_\xi(0)=a_\xi.                                                 \tag{5}
```

The charts, inverses in centered coordinates, and scalar functions are bounded and Hölder in $`\xi`$ on uniform smaller complex boxes. All map identities here and below are identities of germs.

**Proof.** Use a common small dilation of both coordinates, undone at the end. It does not change area preservation of the maps. Write the centered maps $`L_\xi+R_\xi`$ with R of order two, as small as desired at radius two in the coefficient norm below.

For a series f use the sum over $`X^iY^j`$ of the Hölder norm of its coefficient times $`1+|i-j|`$, at radius one. The Hölder norm is sup plus seminorm with an exponent $`\epsilon>0`$ to be chosen. This is a Banach algebra. Write $`[f]_m`$ for terms of weight $`m=i-j`$; $`\mathcal D=X\partial_X-Y\partial_Y`$ acts by m. Seek a change $`\chi_\xi=(X,Y)+h_\xi`$ of order-one identity, with $`[h_1]_1=0`$; subscripts 1,2 on h denote components. Put $`P=R\circ\chi`$ fiberwise. For $`e_1=1,e_2=-1`$ use

```math
 \begin{split}
 l_\xi &=a_\xi+[P_{1,\xi}]_1/X,\\
 l_\xi^m [h_{j,T\xi}]_m-a_\xi^{e_j}[h_{j,\xi}]_m
    &=[P_{j,\xi}]_m\qquad(m\ne e_j),\\
 [h_2]_{-1}&=-[h_2\,\mathcal D h_1]_0/X .
 \end{split}                                                         \tag{6}
```

The last equation imposes $`[\chi_2\,\mathcal D\chi_1]_0=I`$. Its right side is bounded bilinear into the indicated weight: the weight factor pays for $`\mathcal D`$, the projected product is divisible by X and the output weight is fixed.

In the middle line use the bounded inverse in each weight, not a composition on a disk expanded by the inverse stable multiplier. Here are the details. At $`l=a`$, after division by $`-a^{e_j}`$ for $`m>e_j`$ the operator is identity minus a weighted forward shift with multiplier $`a^{m-e_j}`$. For $`m<e_j`$ shift the equation back once and divide by the corresponding $`l^m`$, obtaining identity minus a weighted backward shift with shifted multiplier $`a^{e_j-m}`$. The extra multipliers on the data are uniformly bounded, also when $`m=0`$. Inverting by summing the iterates is uniform: a product of n shifted powers with common positive exponent k has sup at most $`c_2^{kn}`$, and Hölder seminorm at most
$`Ckn c_2^{kn-1}2^{\epsilon(n+1)}`$
by telescoping, with at most another factor $`2^{\epsilon n}`$ for the shifted input. Take $`\epsilon`$ small. The same inverses depend analytically on l near a with uniform bounds. Indeed in the forward equations the normalized multipliers are $`l^m/a^{e_j}`$ with $`m\ge0`$; in the backward equations they use $`l^{-m}`$ with $`m\le0`$. Their radial coefficient sum norms and their first variations are uniformly bounded on a fixed small complex ball about a, by the same positive power estimate (the sup in the radial coefficient sum is strictly below one, and one telescopes the Hölder difference). Equivalently expand powers around a by the binomial theorem with $`\|l-a\|`$ smaller than $`1-c_2`$. Now perturb the inverses by a norm convergent Neumann series. Summing over weights with the indicated factor costs no further radius.

Thus (6), with the middle line solved for h, is an analytic fixed point equation in $`h,l-a`$. Composition has spare radius; for instance the unweighted absolute sum controls powers and one logarithmic derivative costs only a factor linear in the degree. More explicitly, in the radius-one norm the unweighted sums for $`X+h_1,Y+h_2`$ are less than $`3/2`$ and their weighted sums bounded; apply the product rule for the weight. The derivative of the right side at $`R=h=l-a=0`$ is zero. The analytic implicit function theorem gives the charts in these coordinates. The equations preserve the order conditions. Although evaluation of an arbitrary change on the expanding component of N need not be bounded on the unit box, (6) gives the required identity coefficient by coefficient, hence on a smaller uniform box.

Only a residual $`Y d_\xi(I)`$ in the second component of
$`(L+R)\chi-\chi_T N`$
is possible. For a centered pair Z the quantity $`[Z_2\mathcal D Z_1]_0`$ is unchanged by postcomposition with a symplectic germ: the primitive $`Y\,dX`$ changes by an exact form, whose contraction with $`\mathcal D`$ has zero weight-zero part. It is unchanged also by precomposition with N, which commutes with $`\mathcal D`$ and preserves weight-zero terms. The residual would change it by $`I l_\xi d_\xi`$ by the first component normalization. Thus the residual is zero.

Finally $`J_\xi=\det D\chi_\xi`$ satisfies $`J_\xi=J_{T\xi}\circ N_\xi`$. Its nonzero weights vanish by iterating forward for positive weights, backward for negative weights, on a smaller radial disk where $`|l_\xi|<1`$ uniformly. The zero weight is one, since for any Z

```math
       [\det DZ]_0=\frac{d}{dI}[Z_2\mathcal D Z_1]_0
```

by multiplying monomials. Hence the changes are symplectic. Undo the dilation and affine charts. Bounded inverses with the required dependence follow on uniform smaller boxes by the inverse function theorem or fixed point iteration close to the identity. This proves Lemma 3.

Write $`\varphi_\xi(I)=-\log(-l_\xi(I))`$, with real value at zero. For any period-p code starting at $`\xi`$, its return at that point is in normal form with scalar factor

```math
            (-1)^p e^{-\phi(I)},\qquad
            \phi=\sum_{j=0}^{p-1}\varphi_{T^j\xi}.                  \tag{7}
```

**Lemma 4.** If the scalar functions (7) agree on all periodic words, there is a family of analytic symplectic germs $`H_\xi`$ at $`\pi\xi`$, sending that point to $`\widetilde\pi\xi`$, with

```math
                     H_{T\xi}F=\widetilde F H_\xi.                  \tag{8}
```

They have the uniform radii and Hölder property of Lemma 3. At one chosen periodic point the germ may be specified to be any analytic symplectic conjugacy of the two return germs sending centers to centers.

**Proof.** A symplectic conjugacy between two such ordered return normal forms must be
$`D_b(X,Y)=(X b(I),Y/b(I))`$
with $`b(0)\ne0`$, and the return factors must agree. This is true even formally. First the linear terms are diagonal by the distinct contracting and expanding eigenvalues. At the first nonresonant term in either component the two linear factors are different powers of the contracting eigenvalue and hence unequal; previous terms have only the resonant weights. The two remaining factors multiplying X and Y have product one, since area preservation gives $`(I b_1 b_2)'=1`$. This proves the assertion.

In centered charts use $`D_{b_\xi}`$ with common sign and $`b_\xi=\pm e^{v_\xi}`$. The equation is

```math
                    v_{T\xi}-v_\xi=\varphi_\xi-\widetilde\varphi_\xi.
                                                                         \tag{9}
```

This is an additive Livšic equation with values in the Banach space of functions holomorphic on a fixed small I-disk, continuous on its closure and real on the real axis. The right side is Hölder and has zero periodic sums. Here is the usual short proof. On one dense aperiodic orbit define v by sums. If $`\xi,T^n\xi`$ there agree through radius m, repeating the block of length n gives a legal periodic code and at each $`0\le j<n`$ the shifted sequences agree through radius at least $`m+\min(j,n-1-j)`$. This follows by repeating the matching end strips, also for $`m>n`$. The sum over that segment therefore has norm $`O(2^{-\epsilon m})`$. This gives uniform continuity and a Hölder extension by density. Its additive constant and the common sign can be chosen to give any specified $`D_b`$ at the selected code, shrinking the disk if needed. Returning to the physical charts proves the lemma.

### 4. The flight action at an excursion

We now assume equality of marked lengths. By an excursion at a periodic orbit we mean a coded orbit other than the periodic one, eventually repeating the periodic word at each end, allowing different phases. Such orbits exist by the shift description. Choose a base phase of period p. Cut the excursion at two visits far out on its tails, both close to this phase and in its chart C, so the rest of each tail stays in the corresponding periodic chart sequence. The cuts in the two tables use identical indices. In the base chart the first point is on the unstable axis, the last on the stable axis, both nonzero: this follows by iterating (5) along the tails. The map E of the finite segment is a symplectic diffeomorphism between neighborhoods of those two points. The image of the unstable axis meets the stable axis transversely, by the stable and unstable splitting at the last point. Indeed the tangent to either tail axis is the corresponding invariant line by exponential contraction along that tail, which characterizes the line.

For an excursion labeled a, the graph in these coordinates is therefore

```math
 \begin{split}
   (I/Y,Y)&\longmapsto (X',J/X'),\\
   r_a&=\log |Y|,\quad s_a=\log |X'|,\qquad
   dS_a=r_a\,dI+s_a\,dJ,\qquad S_a(0,0)=0 .                           \tag{10}
 \end{split}
```

Here r and s with excursion subscripts are logs, not the physical coordinates. I and J are independent coordinates on the graph: on the input axis $`dI=Y\,dX`$, and $`dJ`$ on its tangent is nonzero by transversality. The one-form in (10) is closed since
$`J\,ds_a-(dI-I\,dr_a)`$
is the output minus input primitive on the graph, hence closed. Retain signs, writing

```math
               u_a=Y(0,0),\qquad v_a=X'(0,0).
```

Set $`C^*\alpha=Y\,dX+dB_0`$. In a segment from the base chart to itself use flight length minus terminal $`B_0`$ plus initial $`B_0`$; this changes nothing on a closed concatenation. By the primitive calculation and (7), the two segment types have corrected actions

```math
 \begin{array}{ll}
    E_a:    & C_a+I r_a+J s_a-I-S_a(I,J),\\
    k\text{ local returns}: &
       k L_*+k\left(-I\phi(I)+\displaystyle\int_0^I\phi(w)\,dw\right),
 \end{array}                                                         \tag{11}
```

where $`L_*`$ is the marked length of the base period and $`C_a`$ a real constant. For the second line the differential over one return is $`-I\,d\phi`$, and its value at zero is the periodic length.

Fix any cyclic list of excursions $`a_i,\ 1\le i\le d`$, repetitions allowed. Wait $`k_i`$ returns **before** excursion $`a_i`$, taking all $`k_i`$ even to avoid orientation signs. Let $`I_i`$ be the product XY in this wait. Then the closed itinerary satisfies

```math
       I_i=v_{a_{i-1}}u_{a_i}\,t_i
        \exp\big\{\partial_i P(I)-k_i(\phi(I_i)-\phi(0))\big\},
 \quad t_i=e^{-k_i\phi(0)},                                         \tag{12}
```

where

```math
 P(I)=\sum_i
   \big[S_{a_i}(I_i,I_{i+1})-I_i\log |u_{a_i}|-I_{i+1}\log|v_{a_i}|\big].
```

In fact the stable coordinate at entry and the unstable coordinate at exit multiply with the stable return factor to give $`I_i`$. This argument uses fixed signs, not just the absolute-value equation. Substituting into (11) gives the total length

```math
 \sum_i(k_i L_*+C_{a_i})+
  \operatorname{stat}\left\{
     \sum_i\left[I_i\left(\log\frac{I_i}{v_{a_{i-1}}u_{a_i}t_i}-1\right)
                    + k_i\Omega(I_i)\right]-P(I)\right\},
 \quad \Omega(I)=\int_0^I(\phi(w)-\phi(0))\,dw .                      \tag{13}
```

The log has positive argument. Here stat means evaluation at the stationary solution of (12).

For clarity, this solution and the length formula are valid for every fixed list and all sufficiently large waits. Divide $`I_i`$ by $`v_{a_{i-1}}u_{a_i}t_i`$ and take $`t_i,k_i t_i`$ as independent small variables. The new equations are analytic at zero with solution all ones and identity derivative of left minus right in the unknowns. The reconstructed orbit uses the specified excursion branches and stays in the local periodic charts during each wait: the stable coordinate decreases in modulus, and the unstable coordinate does the same going backwards. Cuts may be taken well inside the boxes. It has exactly the prescribed word and is the actual orbit by uniqueness. In particular

```math
           I_i=v_{a_{i-1}}u_{a_i}t_i
                 (1+O(\max_j k_j t_j)).                             \tag{14}
```

These estimates hold also on compact interpolations of the analytic data P and $`\Omega`$ vanishing through order one, with leading constants fixed. Interpolation here only uses the equations, not existence of interpolated billiards.

### 5. All periodic scalars and a single common return gauge

First use one excursion at any periodic orbit. The residual after $`k L_*`$ converges to $`C_a`$ and then its first nonconstant term is
$`-v_a u_a e^{-k\phi(0)}(1+o(1))`$
by (13)–(14). Thus $`C_a,\phi(0),v_a u_a`$ agree in the two systems. In comparing $`\Omega,P`$ for this test, if the first difference is at degree h in either function, interpolate linearly between the two pairs. Differentiating the stationary value differentiates only the data, not the stationary variables. By (14), division of the difference by $`(v_a u_a t)^h`$ gives

```math
                   k\,\Delta\Omega_h-\Delta P_h+O(k^2 t),
```

where subscripts denote Taylor coefficients. This cannot vanish for all large even k. Thus the scalar (7) agrees at every periodic orbit.

Now fix the base period $`12`$ with phase 1. Use all the eventual $`12`$ excursions, one choice of cuts per shift orbit. In particular all $`C_a`$ agree. By the two-excursion formula, with one wait twice the other, the leading term after subtracting constants and periodic lengths recovers the signed product $`v_a u_b`$ for every ordered pair. Hence for a **single** real $`d_0\ne0`$ we have

```math
           \widetilde u_a=d_0 u_a,\qquad
           \widetilde v_a=v_a/d_0 \quad\text{for all a}.
```

Precompose the second base chart with
$`(X,Y)\mapsto(X/d_0,d_0 Y)`$.
This commutes with the return and makes the two lists of cut coordinates identical.

For each fixed triple of excursions the function P in (12) must agree identically. Otherwise give the three variables positive rationally independent weights $`\theta_i`$, and choose even $`k_i=\theta_i n+O(1)`$. There is a unique monomial of least weight in the difference. Its coefficient is recovered up to sign by dividing the difference of (13) by this monomial at the leading terms of (14). Indeed the same stationary interpolation now leaves only $`-\Delta P`$, the leading monomial changes by a factor $`1+o(1)`$, and all the rest is smaller. For the latter truncate at total degree D with D times the least weight greater than the leading weight; the analytic remainder is negligible uniformly. This is a contradiction.

In a three-cycle each mixed monomial from an oriented edge is private to that edge. Thus the two generating functions on every excursion differ only by pure terms. The coefficient of each pure power gives, for **arbitrary** neighboring excursions a,b, that the second pure term at a plus the first at b is zero. Consequently

```math
                \widetilde S_a(I,J)-S_a(I,J)=A(I)-A(J)              \tag{15}
```

with one analytic germ A vanishing through degree one. No uniform excursion radius is needed: one fixed excursion supplies A. Precompose the second chart again with
$`(X,Y)\mapsto(Xe^{-A'(XY)},Ye^{A'(XY)})`$.
This subtracts $`A'(I)`$ from the first log and adds $`A'(J)`$ to the second. Thus a **single** symplectic base conjugacy K of the returns conjugates the finite segment maps at all the cuts, as germs, with matching centers. The chart for K need only include one pair of sufficiently remote cuts per excursion; when necessary move cuts farther out using the common return map. More precisely, in passing from (15) to coordinates at a nonzero axis point the domain in I may depend on a, but the explicit coordinate change is defined at every axis point of a sufficiently small box. Since it changes axis position only by the fixed linear scaling, its composition with the physical charts is defined at the chosen points and along their further tails.

Transport K by one step to the other base phase. It is then consistent along every base step and on a neighborhood of the two-cycle as a germ. Transport along each excursion from the remote past up to any specified point agrees with transport from the remote future by the cut identity. This gives analytic symplectic germs $`K_\xi`$ mapping the coded points correctly and satisfying (8) on the dense invariant set

```math
         \mathcal D_*=\{\xi:\ \xi\text{ is eventually alternating }
                                 1,2\text{ at both ends}\}.
```

Any additional periods in the transport cancel by the original return conjugacy. Along either tail the transported germs are just the base maps at the appropriate phases once the points are close enough. There is so far **no** fixed radius for all $`K_\xi`$.

### 6. Why the germs glue

Apply Lemma 4 with K specified at the base. Compare the resulting $`H_\xi`$ to $`K_\xi`$ on $`\mathcal D_*`$. In the charts of Lemma 3 of the first system define

```math
       Z_\xi=C_\xi^{-1}H_\xi^{-1}K_\xi C_\xi,\qquad
                 Z_{T\xi}N_\xi=N_\xi Z_\xi .                         \tag{16}
```

These are centered invertible germs. Along each individual orbit in $`\mathcal D_*`$, every fixed Taylor coefficient of $`Z_{T^j\xi}-{\rm id}`$ tends to zero as $`j\to+\infty`$ and as $`j\to-\infty`$. Indeed at each end K is the base map, and H and the centered charts vary continuously on uniform boxes, agreeing with the prescribed choice at both periodic phases.

At the first differing degree, including degree one, the coefficients of weight m in component i of $`Z-{\rm id}`$ evolve under one step by multiplication by $`a_\xi^{e_i-m}`$, with $`e_1=1,e_2=-1`$. This follows by comparing the leading homogeneous terms in (16), and the degree of a first difference is unchanged by invertible linear maps. By (4) no nonzero coefficient can go to zero in **both** time directions, including when the exponent is zero. Thus the germs agree.

There remains an overlap issue: equality of the germs at each specified center is not yet equality on overlaps of charts with different centers. We spell this out.

All $`H_\xi`$ are defined on balls of a common radius r, using ordinary arclength lifts in a fixed small range. Identity (8) holds on a uniform smaller ball by analyticity and the uniform domains for charts, branches, and compositions. If $`\xi,\eta\in\mathcal D_*`$ are sufficiently close in the symbolic metric, their bracket $`\zeta`$, with the past of $`\xi`$ and future of $`\eta`$ and their common present, belongs to $`\mathcal D_*`$. At every nonpositive iterate the points coded by $`\xi,\zeta`$ remain uniformly within that smaller ball of one another, by (3) or uniform continuity; at every nonnegative iterate the same holds for $`\eta,\zeta`$. The smallness cutoffs do not depend on the codes. Far enough in negative time the germs for the first pair, taken at the center for $`\zeta`$, coincide, since both agree with the same base map on its tail. Here one uses the identity theorem: equality at a center with the open base map extends across the intersection of the two small balls. Propagate forward using (8) at the successive centers of $`\zeta`$. This gives equality of $`H_\xi`$ and $`H_\zeta`$ as germs at $`\pi\zeta`$. Propagating from the other end gives equality with $`H_\eta`$ there. The inverse propagation is legitimate since every branch in use is a local diffeomorphism. Shrink r if necessary so that the balls lie in ordinary coordinate charts; their intersections are connected. The identity theorem now gives equality on the overlap for the close pair.

For arbitrary close codes the assertion on slightly smaller balls follows by density of $`\mathcal D_*`$ and continuous dependence. By uniform continuity of the inverse coding, take a final common radius small enough that *any* intersecting pair has close codes. The germs now glue to one analytic map H near $`\Lambda`$. It maps the set bijectively, is locally invertible, and is injective after shrinking: otherwise two coincident-image sequences approaching the compact set have limit points there, necessarily the same by bijectivity, contradicting local injectivity. This gives a diffeomorphism between open neighborhoods and proves the conjugacy as a germ there. It is symplectic by construction.

### 7. Action constants and the reverse direction

Any differentiable function vanishing on $`\Lambda`$ has zero differential there. At every point there are other trapped points arbitrarily near on its local stable and unstable axes. Indeed vary a remote past or future while keeping the corresponding half-word fixed; by uniform continuity all the appropriate forward or backward iterates are close. In (5) this forces the expanding coordinate in the indicated time direction to vanish. Thus there are two independent limiting secant directions. Iteration shows that all available jets of a smooth extension are determined by its values on the set. In particular analytic extension is unique as a germ.

For any marked analytic diffeomorphism conjugating the maps, its area multiplier is invariant on the trapped set, hence constant there by transitivity. The constant is nonzero, and by analytic uniqueness

```math
                    H^*\widetilde\omega=c\omega
```

near the set. Locally write $`H^*\widetilde\alpha-c\alpha=du_0`$; these primitives can be taken on disjoint open pieces covering the set, since it is compact and zero dimensional. For instance partition the set by sufficiently long central cylinders contained in primitive charts, then use disjoint open neighborhoods inside those charts. The differential of

```math
             \widetilde\tau\circ H-c\tau-(u_0\circ F-u_0)             \tag{17}
```

vanishes near the set. Hence on the set (17) is a finite-block function. Summing on cycles gives (2), for the moment without the sign restriction.

To see that c is positive, use a base $`12`$ and the time-symmetric word with a single visit to 3, namely
$`(21)^\infty 3(12)^\infty`$.
Choose cuts equidistant in steps from 3 at phase 1. Reversal fixes the orbit with time zero at 3, so the cuts are related by $`(s,r)\mapsto(s,-r)`$. At sufficiently remote cuts $`u_a v_a>0`$ in either table: the two position displacements are identical, nonzero, and the axis frames both have positive position component. In the one-excursion family the sum of any finite-block potential is affine in the number k of inserted returns for large k, by direct counting of the blocks meeting the exceptional segment and the periodic portion. Subtract the affine part from both lengths. By (13)–(14) both remainders are strictly negative for large even k, and one is c times the other by (2). This proves the sign; the same nonvanishing proves uniqueness of c.

Conversely, given (2), first dilate the second table by $`1/c`$, dividing lengths by c. One may subtract $`B/c`$ from its flight function on the corresponding cylinders, extending this correction locally constantly on disjoint open pieces as above. Although this corrected action need not be a positive flight time, its derivative is unchanged and its periodic sums agree with the first system. The proof of §§3–6 uses precisely these two properties. To be explicit, the periodic charts are shrunk into the constant pieces, so the two constants in (11) use the corrected action. Along each fixed excursion only finitely many additional steps occur outside those charts and their neighborhoods can likewise be shrunk. The arbitrary long waits and the analytic equations are unchanged. This gives the marked analytic conjugacy, and undoing the dilation proves $`3\Rightarrow1`$ in Theorem 2.

In the setting of Theorem 1, H from §6 has $`c=1`$ and (17) has zero sums on cycles. Such a block function is itself a difference of block functions. Use the directed graph of blocks of length one less (first lengthen blocks to length at least two), with edges the full blocks, and take the sum on a path from a fixed vertex. It is independent of the path by strong connectivity and zero sums. Evaluation on the tail vertex gives a potential whose difference along the shift equals (17). Extend it locally constantly and add it to $`u_0`$. The equality holds as germs, since the residual is locally constant and zero on the set. A difference of two solutions is invariant on the set and hence constant there and as a germ. This proves Theorem 1; summation gives its converse.

### 8. Upgrading Whitney conjugacies

For completeness we prove $`2\Rightarrow1`$ in Theorem 2 without assuming any length identities. The converse implication is immediate. This proof illustrates a use of a single transverse homoclinic excursion even when the action is not given.

Write H provisionally for the compatible jets from condition 2. Compatibility and the formal conjugacy equation at every point follow from the secant argument in §7. The Jacobian has a single nonzero constant c on the trapped set by invariance and transitivity, so all its positive-order jets vanish there. Work in the charts of §3. At any periodic point the formal conjugacy of the return maps has only the two resonant weights as in Lemma 4. Thus it takes I to $`cI`$, and the return factors obey

```math
                 \widetilde\phi(cI)=\phi(I).
```

Here c is positive: on the symmetric excursion used in §7, far enough along the tails the two axis coordinates have the same sign in each table. The derivative at the base phase is diagonal in the two frames and the two diagonal entries must therefore have the same sign, by taking secants along those tails. Dilate the second table by $`1/c`$, so we may redo the charts with area multiplier one. The return factors now agree at every periodic point.

In these normalized charts write the formal base conjugacy at phase 1 of $`12`$ as

```math
            (X,Y)\mapsto (X b(I),Y/b(I)).
                                                                         \tag{18}
```

We need to know that b converges; this does not follow just from the return equation. The series with $`b(0)\ne0`$ defines formal jets at every point of either axis of a small box: I is zero there and the two prefactors are linear. These jets commute with the common return along the axes. We claim that **the given Whitney jets on either tail of each excursion equal these formal jets**, in the base charts.

Here are details of the claim. Fix a point sufficiently far on the unstable tail and take j backward returns. Its coordinates are $`(0,Y_j)`$ with $`|Y_j|\asymp e^{-j\phi(0)}`$; use forward returns and $`(X_j,0)`$ on the stable tail. The corresponding points of the second system also stay on the appropriate axes. For each finite order m and each D the difference between the m-jets of H and of (18) on these points is

```math
                              O_{m,D}(e^{-Dj}).                     \tag{19}
```

Indeed truncate the Taylor expansion at the base to any desired order, using a sufficiently smooth extension. Derivatives through order m of the formal substitution on an axis only involve finitely many coefficients of b and its reciprocal (indices at most m); thus a sufficiently long truncation gives those derivatives there exactly. The Taylor remainder has an arbitrarily high power of the distance. This also proves (19) in order zero.

Transport the order-zero comparison back j steps towards the chosen point; errors grow at most exponentially by bounded derivatives of the return or its inverse on the small box. The candidate axis images under (18) stay in that box by taking the initial tail point remote enough. This proves point equality. Now induct on jet order. After equality at lower orders, the difference at the next order transports by the linear derivatives on output and inverse derivatives on inputs, whose norms are bounded by a fixed constant per step for this order. Using (19) proves equality at that order as well. This applies on the entire sufficiently remote tail, proving the claim.

Choose one excursion and the two remote cuts of (10). The formal conjugacy equation through its finite segment, now with (18) at the two cuts, reads

```math
    \partial_I\widetilde S_a-\partial_I S_a=-\log|b(I)|,\qquad
    \partial_J\widetilde S_a-\partial_J S_a=\log|b(J)|.              \tag{20}
```

Indeed the input Y is divided by $`b(I)`$, the output $`X'`$ multiplied by $`b(J)`$, and both products I,J are unchanged. Logs of formal units here use the sign of the constant term. Since the left sides are analytic in independent variables, (20) implies convergence of b. The same argument on all excursions gives the actual germ identity at every pair of sufficiently remote cuts, with matching signs by the point comparison.

We can now use Lemma 4 with this analytic K at the base, and the transport and gluing of §§5–6 verbatim. After undoing the dilation this proves Theorem 2.

The two distinct steps are essential to the argument. The scalar data at periodic points give a uniformly analytic **family** indexed by the Cantor set. The excursion identities force compatibility of that family on an open cover. Neither arbitrary continuation from one homoclinic chart nor an analytic extension theorem for general smooth Whitney data has been assumed.
