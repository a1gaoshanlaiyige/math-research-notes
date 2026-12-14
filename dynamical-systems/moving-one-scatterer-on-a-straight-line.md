# Moving one scatterer on a straight line
## Three short marked lengths from one real parameter

*Research draft. Proposed proof; no claim of external review, formal verification or priority.*

> **导读**　三座未知的平面凸障碍物。任选一座，只沿一条直线稍稍移动，能不能测出三座的形状和相对位置？下文证明，每组障碍物都有一个开集的可选方向。按粗略的方位适当选方向后，只要跟踪三条光路，分别只需二、四、六段直线。每个位置只读长度，不读任何角度，也不读垂直于移动方向的导数。
>
> 实验在小范围内做，证明却把移动距离延拓到无穷远。先用两条原路折返的光路量出两个和，里面含有同一个未知函数。第三条混合光路给出这个函数在两个角度以及它们的中点处的关系。利用两个角度缩到零的速度不同，可以把未知函数整个分离出来。还有一个粗方位信息更少的版本，用八条读数，允许某条光路恰好沿移动方向而不转角。

### 1. Which translations and which words?

Let $`D_1,D_2,D_3`$ be labelled disjoint compact convex bodies with interior in the Euclidean plane, with real analytic regular boundaries of positive curvature. No line meets all three bodies. In the open billiard outside them, translate only $`D_3`$, by $`te`$ for a given unit vector e. Set

```math
 w_i=3(12)^{i-1}1,\qquad
             \ell_{ij}(t)=\text{perimeter with cyclic word }w_i w_j.
                                                               \tag{1}
```

Repetitions count, so $`\ell_{ii}`$ gives twice the perimeter with word $`w_i`$.

This is the notation and choice of marks in [Osterman, *On length spectrum rigidity of dispersing billiard systems*, author version, pp. 2–3, 23–24](https://arxiv.org/pdf/2208.12244). Conjecture 3 in §6 asks about recovery from these marks under families of separate isometries of the scatterers. We give a straight-line case of that problem subject to directional conditions. In contrast to [A six-bounce response determines three analytic scatterers](a-six-bounce-response-determines-three-analytic-scatterers.md) and [Moving any one of three scatterers in a marked-length experiment](moving-any-one-of-three-scatterers-in-a-marked-length-experiment.md) we do not have two independent translation coordinates, transverse derivatives or a nonanalytic sampling path. We use more than one word. The proof is self-contained.

Use plane coordinates with $`e=(1,0)`$. Denote by $`Y_i`$ the closed interval of second coordinates of $`D_i`$. Impose

```math
 \begin{split}
 &Y_1\cap Y_2=\varnothing,\\
 &\det(P_2-P_1,P_3-P_1)\det(P_2-P_1,e)>0
                             \qquad(P_j\in D_j).                  \tag{2}
 \end{split}
```

The second condition says that e points out on the side of the third scatterer. With the first condition, each determinant has constant strict sign by connectedness and the no-line condition, so for the sign check **one** choice of the three points suffices. In particular for all $`t\ge0`$ the obstacles remain disjoint and satisfy the no-line condition. They do also for t in a neighborhood of zero.

In the version with three measurements we further impose

```math
                            Y_1\cap Y_3=\varnothing.              \tag{3}
```

Every triple in the first paragraph, in the given labelling, admits an open arc of directions e satisfying (2) and (3). Indeed $`D_1`$ is disjoint from the convex hull of the other two, since each point of that hull is on a segment from the second to the third. Take a strict separating line and choose the sign of its direction by (2). No change of the identity of the moving scatterer is necessary.

**Theorem 1 (values only).** With (2) and (3), the three real functions

```math
                           \ell_{11},\ \ell_{22},\ \ell_{12}     \tag{4}
```

determine all three bodies up to a common translation and possible common reflection parallel to e. With (2) alone the following eight functions suffice:

```math
            \ell_{11},\ell_{22},\ell_{33},\ell_{44},
                    \qquad\ell_{12},\ell_{23},\ell_{34},\ell_{41}.  \tag{5}
```

For each function one needs only values on a sequence of distinct t tending to zero; the sequences need not coincide. If a transverse orientation is specified by the order of the disjoint intervals $`Y_1,Y_2`$, only common translation remains.

Both freedoms in the unoriented statement are necessary, since the corresponding isometries commute with the translations. This is not a claim for the static problem, nor for all prescribed e, nor of minimality of the word lists.

Write

```math
 n(a)=(\cos a,\sin a),\qquad T(a)=n'(a),\qquad
 C_i(a)=h_i(a)n(a)+h_i'(a)T(a),\qquad \rho_i=h_i+h_i''>0.
```

Here $`h_i`$ is the support function of $`D_i`$, and $`C_i`$ its support point with normal $`n(a)`$. Translate the reference configuration to put $`C_3(\pi)=0`$. Write $`d_0`$ for the maximum of the three Hausdorff distances in this normalization, after choosing $`Y_1`$ below $`Y_2`$ by reflection. Equivalently take the maximum of the three real sup norms of support differences in this frame.

**Theorem 2.** For either word list under the respective hypotheses:

1. Along a differentiable variation of the supports in $`C^3`$, with real analytic first variations at the table, the kernel of the differential of the length data is exactly common translation. Again it suffices to measure the variations on the indicated sequences.
2. Fix a compact class of normalized tables satisfying the hypotheses: their supports form a compact set for the uniform norm on a fixed closed strip $`|\Im a|\le\sigma`$, $`\sigma>0`$, holomorphic inside. In any prescribed sufficiently small interval of movement $`[0,t_0]`$, for every $`N\ge1`$ one can choose at most N settings in advance, at each of which the indicated lengths are read, such that for two members

```math
                 d_0\le C\big(e^{-cN}+\epsilon^c\big),             \tag{6}
```

where $`\epsilon`$ bounds the discrepancies at all these readings. The constants are positive, independent of N and the tables.
3. The exponential scale in N cannot in general be improved, even adaptively, and the exponent on $`\epsilon`$ cannot in general be raised to one even for all settings in the interval. On some such class the worst compatible diameter with per-reading error $`e^{-H}`$ is

```math
                     \exp(-\Theta(\min(N,H)))
```

for large N,H, allowing deterministic adaptive choices of the N settings in that interval.

A compact class here does not require a common positive lower bound for any of the individual angular velocities used below.

### 2. Free arms

Put $`F_{ij}=\ell_{ij}/2`$. At a common point $`z\in D_3+te`$, start two arms of i and j legs, respectively. Each visits the first and second bodies alternately, starting with the first and ending at a free endpoint. Then $`F_{ij}`$ is the minimum of the sum of their lengths over z and all the arm vertices in the closed bodies. Indeed the ambient distance sum is convex, and no gradient at a vertex of a minimizing polygon vanishes: for an internal vertex a zero gradient requires lying on the segment between its neighbors, impossible by convexity and disjointness or by no line meeting all bodies. At a free endpoint the gradient is a unit vector. Thus the vertices are on the boundaries and the gradients are strictly negative multiples of the outward normals. These conditions are the billiard law and normal incidence at the free ends. The open legs miss the bodies. Doubling by reversal gives (1). Conversely the billiard law gives minimization for the full cyclic path by convexity, and again the gradients cannot vanish. In each minimization strict convexity of the bodies and the midpoint test give uniqueness. In particular the two arms in the diagonal case coincide.

Restriction of the ambient Hessian to boundary arclengths adds to a positive semidefinite matrix a strictly positive diagonal (curvature times magnitude of the normal gradient). All vertices and lengths are real analytic in t throughout the range in (2). We use this also for differentiating with respect to the bodies: the implicit function theorem applies and a first variation with analytic supports and analytic support derivatives is analytic in t. This does not require analytic dependence on the deformation parameter.

Write $`B_j=D_1`$ for j odd, $`B_j=D_2`$ for j even. For a near zero define

```math
 p_i(a)=\max_{P_\nu\in B_\nu}
       \left\{ n(a)\cdot P_1-\sum_{\nu=1}^{i-1}|P_{\nu+1}-P_\nu|\right\}.
                                                               \tag{7}
```

In particular $`p_1=h_1`$. The same proof as above works, changing the sign for the maximum. For the only new check at the first point when $`i>1`$, $`n(a)`$ cannot be the direction $`(P_1-P_2)/|P_1-P_2|`$ by the separated projections. The solution is unique, real analytic, and

```math
                 p_i'(a)=P_1\cdot T(a),\qquad r_i=p_i'(0).          \tag{8}
```

Thus $`r_i`$ is the height of the line entering from the right at infinity and returning after a normal incidence at the ith hit, with only the first two bodies present.

**The $`r_i`$ are pairwise distinct.** In fact for every such arm the outward normal at the first point has strictly positive scalar product with $`n(a)`$, by the gradient condition in (7). At $`a=0`$, the inward ray from the right on a given horizontal line therefore first encounters the specified point of $`D_1`$, and cannot hit $`D_2`$ on that incoming line. All subsequent reflections are determined. A normal bounce retraces the incoming path, eventually escaping back to infinity. If two different lengths were possible, this trajectory would have two different normal bounces; the two reversals give periodicity, impossible. Equivalently the trajectory already determined by the shorter arm has no further normal bounce, since an earlier one also would have made it periodic or sent it back to infinity before the end of that arm.

In (3) all the $`r_i`$ are nonzero with a common sign, since the point of the third body used for the normalization is at height zero. Without (3), at most one $`r_i`$ is zero.

### 3. Information at infinity

Put

```math
 \begin{split}
 h(a)&=h_3(\pi+a),\qquad h(0)=h'(0)=0,\quad h''(0)=\rho_3(\pi)>0,\\
 H_i(a)&=p_i(a)+h(a),\\
 R_v(a,b)&=v(a)+v(b)-2\cos((a-b)/2)v((a+b)/2).
 \end{split}
```

Use $`s=1/t`$ and $`K_{ij}(s)=s F_{ij}(1/s)`$. Close to zero these are analytic functions of s given by the stationary values

```math
 K_{ij}(s)=\operatorname{stat}_{a,b}
     \big\{\cos a+\cos b-s[H_i(a)+H_j(b)-R_h(a,b)]\big\}.           \tag{9}
```

Indeed take $`s>0`$ small. Project the first length of each arm on $`n(a),n(b)`$, respectively, directed from the first body towards z. By (7), the sum of lengths is at least

```math
             z\cdot(n(a)+n(b))-p_i(a)-p_j(b).
```

Minimize this expression in z and multiply by s to get the braces in (9). The true outgoing angles from the first body towards z on the minimizing arms are $`O(s)`$. They give equality: (7) follows by the same first-order conditions and z has outward normal $`-n((a+b)/2)`$. At $`s=0`$ the Hessian in angles is minus the identity. There is a unique analytic stationary branch near zero. For all sufficiently small **real** s of either sign it maximizes the braces on a fixed small box by strict concavity. No assertion of physical motion through infinity is used.

For each observed function the real analytic germ in t at zero determines the germ in (9) by (2) and §2. The same holds for the first variation. In the diagonal case the angles are equal, say $`a_i(s)`$. Thus

```math
 \begin{split}
 a_i(s)&=-r_i s+O(s^2),\\
 K_{ii}(s)&=2\cos a_i(s)-2sH_i(a_i(s)),\\
 H_i(a_i(s))&=-K_{ii}'(s)/2,\qquad
 \cos a_i(s)=(K_{ii}(s)-sK_{ii}'(s))/2 .
 \end{split}                                                       \tag{10}
```

In particular the absolute values $`|r_i|`$ are known. For $`r_i\ne0`$ a choice of sign determines $`a_i(s)`$, and by inversion the germ of $`H_i`$. If $`r_i=0`$, the diagonal branch has identically zero angle and does not make this determination.

In a mixed reading write $`a(s),b(s)`$ for the angles, in order. They have first derivatives $`-r_i,-r_j`$ at zero. Since

```math
 R_h(a,b)=\rho_3(\pi)(a-b)^2/4+O((|a|+|b|)^3),
```

the stationary angles change by $`O(s^2)`$ from the pair in (10), at a cost $`O(s^4)`$ in the stationary value. Consequently

```math
 K_{ij}-(K_{ii}+K_{jj})/2
              =\tfrac14 \rho_3(\pi)(r_i-r_j)^2 s^3+O(s^4).         \tag{11}
```

This is an extra datum even though both outgoing rays become parallel in the limit.

In (4), the signs agree and a reflection can arrange them both negative. In (5), the four measured edges of the cycle recover all signs up to a simultaneous flip. To check this, compare two solutions with their scales $`\rho_3(\pi)>0`$. If a vertex has value zero its edge gives the scale; otherwise any edge where the relative sign does not change gives it. With scale fixed, the graph on the nonzero vertices is connected and their edge distances fix the relative signs. In the remaining possibility, there is no zero and **every** relative sign changes. Then

```math
                 \left|\frac{r_i+r_j}{r_i-r_j}\right|
```

is the same positive finite number on all four edges. It is not one. Hence on each edge $`r_j/r_i`$ is either a fixed real k or its reciprocal, with $`|k|>1`$ after exchange. A vertex with largest absolute value has both neighbors equal, contrary to distinctness.

For either list we have recovered, in a common frame up to reflection, the $`H_i`$ for nonzero vertices. And there is a measured edge with

```math
                        0<|r_j|<|r_i| .                            \tag{12}
```

For (5) there are at least three consecutive nonzero vertices, not all with equal absolute values. It is harmless to reverse the order of a measured pair.

### 4. Separating the summands

Use the edge (12). Suppose two candidates agree on the measured data. Choose the signs as in §3. If $`v=h-\widetilde h`$ is not zero, let $`v_k a^k`$ be its first term, $`k\ge2`$. Interpolate linearly between the two h's in (9), keeping $`H_i,H_j`$ fixed. The stationary value differentiates in the interpolation parameter simply by $`sR_v`$ at the stationary pair, by stationarity. The slopes at zero stay fixed. Thus the first possible term of the difference in (9) is

```math
   (-1)^k v_k s^{k+1}
       \left(r_i^k+r_j^k-2((r_i+r_j)/2)^k\right).                  \tag{13}
```

It is nonzero. Expand about the midpoint; only even positive powers of the half-difference occur, and all surviving terms have the same sign since the midpoint is nonzero. This contradiction recovers h. By real analyticity we know $`h_3`$ on the full circle.

For a missing vertex $`r_i=0`$ in (5), take any of its neighbors j. The first angle in its mixed reading satisfies

```math
             a(s)=(\rho_3(\pi)r_j/2)s^2+O(s^3).                    \tag{14}
```

Indeed $`\sin a=-s H_i'(a)+s\partial_aR_h`$, $`H_i'(0)=0`$, and $`b=-r_j s+O(s^2)`$. To recover $`H_i`$, suppose a difference begins at degree k, now $`k\ge2`$ by (10) and $`r_i=0`$. Interpolation as above gives a difference at order $`2k+1`$ with nonzero coefficient: in the integrand $`-s(H_i-\widetilde H_i)(a(s))`$ the leading coefficient of a is fixed by (14). Hence this last germ is recovered as well.

We only need $`p_1=H_1-h,\ p_2=H_2-h`$ for the rest. Recover $`h_1=p_1`$ by analytic continuation. In (7) for $`i=2`$, identify $`P=P_1`$ on $`\partial D_1`$ by

```math
                         P\cdot T(a)=p_2'(a).
```

The line cuts transversely and we take the point whose outward normal N satisfies $`N\cdot n(a)>0`$, equivalently the front contact viewed from the right. We know

```math
 l=P\cdot n(a)-p_2(a),\qquad
 r=n(a)-2(n(a)\cdot N)N,\qquad C_2(d)=P-lr,\quad n(d)=r .          \tag{15}
```

Indeed the maximizing second vertex is the closest point to P on $`D_2`$, and the gradient in P equals $`n(a)-r`$, a strictly positive multiple of N. Thus $`l>0`$ and $`N\cdot r<0`$. The recovered points include an open arc of the second body. To see this, write $`P=C_1(y)`$, so

```math
               a=2y+\pi-d\pmod{2\pi},\qquad
               \frac{dd}{dy}=\frac{\rho_1(y) n(y)\cdot r}
                                      {\rho_2(d)+l}<0 .            \tag{16}
```

The second formula follows by differentiating $`P=C_2(d)+ln(d)`$ and taking the product with $`T(d)`$. Therefore d varies regularly with a. This gives $`h_2`$ on an arc, hence everywhere. This proves Theorem 1.

For the infinitesimal assertion first remove common translation by differentiating the normalization $`C_3(\pi)=0`$. At every vertex with $`r_i\ne0`$, (10) gives zero variation of $`a_i(s)`$ for small nonzero s and then of $`H_i`$ on the arc, hence as a germ. At (12), (13) with v now the first variation proves zero variation of h. At a zero vertex differentiate its mixed reading with the already known neighbor: the term left is just $`-s\dot H_i(a(s))`$ by stationarity. By (14) the variation vanishes on an arc and hence as a germ. This uses no persistence of the zero velocity under deformation. The first support variation is now zero, and transversality in (15) and (16) gives zero variation of the second support on an arc. Analyticity again finishes the proof.

### 5. From samples to small analytic errors

We give details of the stability, since formal division by (13) at all orders without convergence control would not suffice. Work on the compact class of Theorem 2. Constants can change, and all bounds after a finite continuation can cost a fixed positive power. Real $`C^j`$ bounds for each fixed j are uniform by Cauchy on smaller strips.

The following elementary conventions will help. For a uniformly bounded holomorphic function on a fixed neighborhood of a compact real interval, a bound $`\eta\le1`$ on a fixed nontrivial subinterval gives a bound $`C\eta^c`$ on some complex neighborhood of the entire interval. Indeed on a half disk with diameter in the subinterval, the harmonic measure of the diameter is bounded below on a smaller closed disk in the interior. Apply the subharmonic maximum principle to the log modulus. Then a finite chain of overlapping disks and three circles give the assertion; on a smaller neighborhood it applies to any fixed number of derivatives as well. The same proof works along a compact circle. Constants can be uniform for subintervals of a given minimum length.

For the measured pairs, the functions

```math
           z F_{ij}((1-z)/z), \qquad 0\le z\le1,                   \tag{17}
```

are holomorphic and uniformly bounded on a common complex neighborhood of the interval. At $`z=0`$ use $`(1-z)K_{ij}(z/(1-z))`$. Away from there use the implicit solutions of §2. These functions and their needed local auxiliary functions have uniform neighborhoods by compactness: the local equations use a bounded number of support evaluations and derivatives, differences of separated points with a locally regular length square root, and nonsingular finite matrices. The equations persist on common disks for nearby supports by the implicit function theorem, and a finite cover suffices. In particular the $`p_i,H_i`$ and the branches of (9) have common disks and uniform bounds near zero.

Choose settings giving N equally spaced z values on a sufficiently short interval near 1 in (17), contained in the prescribed measurement range; take one point if $`N=1`$. For $`2\le m\le N`$, m of the nodes have mutual successive spacing at least the interval length divided by $`2m`$, by taking a regular integer stride. On a small disk about the interval center the interpolation polynomial for a data difference has bound $`C^m\epsilon`$. Indeed the Lagrange denominators for nodes numbered $`j=0,\ldots,m-1`$ contain

```math
       \left(\frac{\text{interval length}}{2m}\right)^{m-1}
                                        j!(m-1-j)!,
```

as a lower bound on absolute values. Numerators are bounded by a fixed multiple of the interval length to the corresponding power at each factor. By the contour formula for interpolation, with a fixed sufficiently larger circle in the holomorphy region, the remainder there is $`O(2^{-m})`$: take the smaller disk and interval sufficiently short first. Choose m of order $`\min(N,c_0\log(1/\epsilon))`$, taking N for exact data, with $`c_0`$ small. Bounded small m or large errors are covered by changing constants. Propagating along (17) gives

```math
          \max_{ij}\ \sup_{|s|<s_0}
              |K_{ij}-\widetilde K_{ij}|\le
               C(e^{-cN}+\epsilon^c)=:\eta                         \tag{18}
```

for some common $`s_0>0`$.

We can work in a sufficiently small neighborhood of any one limiting table, using the frame with $`Y_1`$ below $`Y_2`$. Indeed exact equality of the analytic germs in (18) implies equality of tables in this frame by the proof of Theorem 1. By compactness, pairs with discrepancies tending to zero necessarily approach the diagonal, so a finite collection of such local estimates and the trivial bound away from it suffice. We choose the edge (12) at the limiting table and keep it fixed. For all vertices nonzero there, keep the sign, shrinking neighborhoods so the moduli have positive lower bounds. This does not require a uniform sign decision close to zero velocity.

For these vertices (10) gives

```math
                   |H_i-\widetilde H_i|\le C\eta                  \tag{19}
```

on a smaller disk. More explicitly $`2\sin(a_i/2)/s`$ is a signed square root of

```math
               \frac{2-K_{ii}+sK_{ii}'}{s^2},
```

whose singularity is removable, and whose value at zero is $`r_i^2`$. Cauchy bounds the difference of the two quotients by $`C\eta`$; division by the sum of the chosen square roots is uniformly regular. Pass to angles, then to inverses by their nonzero derivatives. In the latter step one can shrink the disks so each derivative stays within half the modulus of its central value from that value, giving a common image disk and inverse Lipschitz bounds by integration along segments. The last part of (10) now gives (19).

### 6. A contraction of the angular range

Put $`v=h-\widetilde h`$. First, for each **fixed** k,

```math
                       |[a^l]v|\le C_k\eta,\qquad 0\le l\le k .    \tag{20}
```

Indeed (13) is triangular also with errors in the lower terms. To verify this, for $`l\ge2`$ take the coefficient of $`s^{l+1}`$ in the stationary value. It is a smooth function of finitely many jets of $`H_i,H_j,h`$ through degree l, by the equations with invertible constant matrix; higher terms cannot contribute, by the stationary variation formula. It is affine in the lth coefficient of h with multiplier in (13), by varying just this coefficient with the H's fixed. This multiplier depends on the slopes but not the higher jets, and stays bounded away from zero locally for each fixed l. Cauchy in (18), (19) and induction prove (20), starting with the normalized zero coefficients at orders zero and one.

For $`E(r)=\max_{|a|\le r,\ a\ {\rm real}} |v(a)|`$, there are a fixed $`0<\kappa<1`$ and $`r_0>0`$ such that

```math
                   E(r)\le C\eta+3 E(\kappa r),\qquad
                                      0<r\le r_0.                  \tag{21}
```

In fact, use the first table's mixed stationary pair in (9). Since $`a'(0)=-r_i\ne0`$, any real a in this range is realized with a real small s. One has $`|b|,|(a+b)/2|\le\kappa|a|`$ by the strict inequalities in (12), also for the second table's own branch. The two choices of s realizing the same nonzero a have the same sign. At the first table's maximizing pair,

```math
 K_{ij}(s)-\widetilde K_{ij}(s)
   \le s\big[R_v(a,b)-(H_i-\widetilde H_i)(a)
                              -(H_j-\widetilde H_j)(b)\big].
```

Use the other table's maximizing pair, at its own s for that a, for the opposite inequality. In both cases the left side divided by s costs $`O(\eta)`$ since it vanishes at zero and (18) holds on a disk. This bounds $`v(a)`$ on both sides with the other two arguments costing at most $`3 E(\kappa r)`$. The maximum comparison at negative s is valid by §3. This proves (21).

Choose a fixed k with $`3\kappa^k<1`$. Apply (21) m times and use (20) and analyticity on the innermost interval:

```math
              E(r_0)\le C_k(3^m\eta+(3\kappa^k)^m).
```

Taking m the integer part of a small fixed multiple of $`\log(1/\eta)`$ yields $`E(r_0)\le C\eta^c`$. Thus h and its needed derivatives are recovered to a positive power accuracy along the circle by §5.

If the limiting table had a zero vertex i, use its neighbor j exactly as for (14). On a small compact interval of **positive** s separated from zero the first angle in this mixed reading has nonzero derivative at the limiting table, by (14). The images for both nearby tables contain a common fixed real interval. Compare (9) again on each table's maximizing branch for each a in this interval. All differences except $`(H_i-\widetilde H_i)(a)`$ have bound $`C\eta^c`$ by (18), (19) for j, and the estimate for h. The same two inequalities as before give this bound for the remaining difference there. By §5 it therefore holds with possibly a smaller power on a disk about zero. This step is uniform as the diagonal velocity crosses zero.

The recovery of $`h_1`$ and its derivatives follows by continuation from $`p_1`$. In (15) the implicit equation for y has derivative $`\rho_1(y)N\cdot n(a)>0`$, uniformly locally. All subsequent formulas are regular with d covering a common interval by (16). They first give a positive power bound for the errors in d and $`C_2(d)`$ as functions of a. Since all first derivatives of the supports are bounded, this gives a positive power bound for $`h_2-\widetilde h_2`$ on a fixed arc, hence on the circle. This proves (6).

### 7. Limits on stability

Take a triple with strict (2) and (3), for example small equal disks about $`(0,0),(0,2),(3,1)`$ before normalization. Work on a short fixed interval of settings near zero. Small changes of $`h_3`$, uniformly bounded and sufficiently small on a fixed wider strip, keep positive curvature, disjointness and both directional conditions by Cauchy and strictness. Take a compact closure on a narrower strip with the normalization kept. We exhibit the obstructions already for the larger list (5).

For a nonnegative support increment v of the third body, writing $`\theta_\nu`$ for the old outward normal angles there, a measured perimeter decreases by an amount between zero and $`2\sum_\nu v(\theta_\nu)`$. The first bound follows from inclusion in the polygon minimization. For the second use the ambient tangent plane of the length sum at its old minimizer: each gradient at the moving body's vertices is minus the outward normal times a number at most two, and the support inequality bounds the improvement. All other tangent terms are nonnegative. Thus zero increments at those angles preserve the readings exactly.

Run any deterministic adaptive N-setting experiment at the reference table with exact responses. Form a product

```math
                   v(\theta)=\epsilon_0
                   \prod_{\alpha\in\mathcal A}
                              \frac{1-\cos(\theta-\alpha)}{D} ,
```

where $`\mathcal A`$ contains all its normal angles on the third body, together with $`\pi`$. There are at most $`16N+1`$ factors. Choose D large for the wider strip and $`\epsilon_0>0`$ small. The perturbed support is admissible, still has $`C_3(\pi)=0`$, and produces the identical transcript. Its change in real sup norm is at least $`c e^{-CN}`$, by integrating the log of the product (the mean log of $`1-\cos\theta`$ is $`-\log2`$). For the noise obstruction independently take $`v=c_0 e^{-H}(1+\cos\theta)`$, again fixing the normalization. With $`c_0`$ small this changes every reading by at most $`e^{-H}`$ and gives a distance of order $`e^{-H}`$. Together these prove the last rate of Theorem 2.

Finally shorten the fixed setting interval if necessary so all visited normal angles at the reference table miss a neighborhood of some fixed angle $`\theta_0\ne\pi`$, using finiteness and continuity. For integers m take increments

```math
                v_m(\theta)=c_1 e^{-C_1m}(1+\cos\theta)
                       \left(\frac{1+\cos(\theta-\theta_0)}2\right)^m .
```

They are admissible with $`C_1`$ large and $`c_1`$ small. At $`\theta_0`$ they have size comparable to $`e^{-C_1m}`$, whereas at all visited angles they have an additional exponentially small factor. The tangent plane bound precludes a Lipschitz estimate even with the whole response interval. $`\square`$
