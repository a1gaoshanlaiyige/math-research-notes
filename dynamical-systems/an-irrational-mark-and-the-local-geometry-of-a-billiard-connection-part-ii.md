# An irrational mark and the local geometry of a billiard connection, Part II
## Splitting the colors and recovering the germ

*Candidate proof. Not externally refereed or formally verified.*

**Part II of II.** Continuation of [Part I, §§1–5](an-irrational-mark-and-the-local-geometry-of-a-billiard-connection.md). The statement of Theorem 1, the references [A]–[D] and the notation are in Part I. We are in the equal-slope case, with equality of stationary averages on a patch of independent displacements. The two word laws have the same irrational underlying rotation but may carry different choices of critical roots.

### 6. Splitting a color

We give the continuation details because continued choices at two apparently identical sites need not be identical, and the constrained max argument does not apply after continuation.

A color G has an independent base $`z_G`$, with $`\Lambda_G=h_\theta(z_G)`$ in the wait; keep the original $`e_i`$ when a color splits. Unless otherwise specified, work on a generic open patch of independent bases and $`\theta`$, with distinct nonzero bases, nonzero pivots

```math
             D_G=h_\theta'(z_G),\qquad 4A_1 z_G+2c/D_G\ne0
```

on both tables. On every edge joining different colors record the leading root. Viewed from a site of G toward a neighbor of H, this is a root

```math
             W_{GH}^\nu=z_H-z_G;
```

the same edge viewed from H has the opposite root. Choices for **different** edges of these colors may be different. Omit same-color neighbors in forming

```math
                      F_i=-c\sum_{j=i\pm1}^{\rm different} W_{G_iG_j}.
                                                                    \tag{15}
```

The sum is the leading $`m_i/\tau`$ in (6). We call its multiset of different-color neighbors, each with its choice of root, the tag. In a given color, values in (15) coincide generically exactly for matching tags. Indeed one separates the individual base differences by a loop around zero of each difference. For each difference there are at most two summands. A pair of unit $`\nu`$-th roots has nonzero sum and is determined by this sum (its midpoint determines the chord); its sum cannot be a single such root, since at unit sum the two roots would have ratios to the sum of angles $`\pm\pi/3`$, impossible for odd $`\nu`$. This also proves the claim with missing neighbors, whose number is known by subtraction. The same labels for the branches of the radicals are used across both tables.

We will use two stages.

* **Peeling.** As long as there is a run of length at least three, just one color G has repeated adjacent sites. Its runs have consecutive lengths at least two, with the same exterior color on both sides, and the root choices to that color are the same viewed outward. Split all endpoints from all interiors by (15), including as endpoints both sites of any run of length two. If a long run remains it consists of interiors; its exterior color now consists of the old endpoints.
* **Pairs.** Once all runs have length at most two, split a color G by any bipartition of its tags.

**Lemma 2.** Each of these operations is possible simultaneously on the two readings. The new readings agree with independent bases for the new colors and independent $`\theta`$. For every fixed order, their coefficients are still finite-window functions before averaging, allowing the initial decorations of §4. A split never loses the record of previous colors. On an old different-color edge the transport of the root is a bijection of choices determined by its old and new endpoint colors and the common paths.

**Ordinary charts.** At fixed generic bases the nonstar choices in peeling are the ones in §3: opposite leading choices on mirrored arms. The same is true in any still long run on exit, as checked below. The star uses scale $`\alpha=\tau^{1/(\nu-1)}`$; after division its polynomial has zero constant term and nonzero linear coefficient, so all roots are simple. This follows from (8) and (10), which used real signs only for the original selection, not for this assertion. For a pair in the second stage there are two possibilities. If its ends have different tags, its internal root has scale $`\tau^{1/\nu}`$, since

```math
              (B_{i+1}-B_i)/\tau\longrightarrow
                           (F_{i+1}-F_i)/D_G\ne0 .
```

If they have identical tags, treat it as a star as above, with the common exterior choice. One can first solve for the letters and all nonstar roots conditional on the star variables, as in §3, and then solve the divided star equations. These two alternatives apply even when several pairs are adjacent. In particular the common exterior base may have arbitrary neighbors beyond the pair; its displacement is still $`O(\tau)`$. All ordinary leading equations and their simple roots are algebraic in the bases and $`\theta`$, with finite local data.

**The loop.** Use the fold of [B, §5]. Move $`z_G`$ close to $`z_*<0`$ and $`\theta`$ to $`\theta_c=-1/(lg z_*^l)`$, keeping all other bases generic and away from the fold. Thus $`h'_{\theta_c}(z_*)=0,\ h''_{\theta_c}(z_*)=-l/z_*^2`$. Use the analytic coordinate $`\chi`$ with $`\chi(0)=z_*,\ \chi'(0)>0`$ and $`h_{\theta_c}(\chi(r))=\Lambda_*-r^2`$. One may initially move at small $`\theta`$ and detour in complex parameter space to avoid every excluded pivot and accidental equality in (15); only finitely many algebraic exclusions occur, and at the fold itself the other bases and pivots can be generic. In fact one can keep G and all the other bases fixed when moving $`\theta`$ after a preliminary displacement of G, and choose its fold distance as small as needed. Referring tags to their transported roots is unambiguous.

Follow a straight approach at $`\Lambda_G=\Lambda_*-r^2`$, from fixed small $`r_0`$ to $`\sqrt{\tau L}`$ with L large fixed. In the central region write

```math
        \Lambda_G=\Lambda_*-\tau z,\qquad B_i=\chi(\sqrt\tau\,b_i)
                                         \quad(G_i=G),
```

using $`b_i`$ locally for a fold coordinate. Other colors have $`B_j=z_H+\tau U_j`$. The G equations divided by $`\tau`$ start with

```math
                     b_i^2=z-F_i^*,                                \tag{16}
```

where the star on F denotes evaluation with $`z_G=z_*`$. Take the incoming square roots near $`+\sqrt L`$. Make a compact loop from L around the chosen values in (16) once, not around the others, avoiding all values. Additional finite points to avoid are described below. At the end the designated tags have changed signs. Return on the straight portion, allowing small detours where specified. On both straight portions set

```math
 s=\tau/r^2,\quad\delta=\tau/r=rs,\qquad
 B_i=\chi(r\epsilon_i+\delta U_i),\quad \epsilon_i=\pm1
                                                  \quad(G_i=G).
                                                                    \tag{17}
```

All signs are positive on entry. The divided letter equations have main terms

```math
        -2\epsilon_i U_i-sU_i^2=m_i/\tau+O(t/\tau)
```

and the higher wait terms on the right are identical functions of the action at sites of G. The leading $`U_i`$ at $`r=s=0`$ is $`-F_i^*/(2\epsilon_i)`$. At $`s=1/L`$, $`b_i=\sqrt L(\epsilon_i+U_i/L)`$, precisely matching (16) with the indicated signs, by boundedness. During the central loop use $`\delta=\sqrt\tau`$ for scale estimates. On it the G pivots divided by $`\sqrt\tau`$ are nonzero since $`b_i\ne0`$. On the straight portions these pivots divided by r are nonzero, uniformly for small $`r_0`$ and large L.

We verify the remaining equations in three parts.

**(i) Openings within G.** On an internal edge between different tags, (16) gives distinct $`b_i`$'s. Scale w on the loop by $`\tau^{1/(2\nu)}`$; its divided power tends to $`\chi'(0)(b_{i+1}-b_i)`$. On entry or an exit where the two signs agree use $`\delta^{1/\nu}`$, with limiting power $`\chi'(0)(U_{i+1}-U_i)\ne0`$ at $`r=s=0`$. On an exit where signs differ use $`r^{1/\nu}`$, with limiting power $`\chi'(0)(\epsilon_{i+1}-\epsilon_i)\ne0`$. These simple choices match by the actual ratios of scales at $`s=1/L`$, as in [B, (12)]. In peeling they remain opposite on reflected edges by identical equations at leading order with reversed difference.

In the long-run case one must propagate this opening. On entry and in the central region the first layer just described has size $`b'_1=\delta^{1/\nu}`$. On exit during peeling $`b'_1=r^{1/\nu}`$. On successively deeper nonstar levels set

```math
                         (b'_j)^\nu=\delta b'_{j-1}.                \tag{18}
```

At each such edge the two sites have only G neighbors and the same sign; in the central region they start at the same root of $`b^2=z`$. Measure letter displacement from this common base $`\chi(\sqrt\tau\,b)`$, or $`\chi(r\epsilon)`$, in units of $`\delta`$ times the larger incident edge scale. The log equation now gives the analogue of (7) with $`\tau`$ replaced by $`\delta`$ and $`D_X`$ by its normalized pivot: $`D/\sqrt\tau`$ on the loop, $`D/r`$ on straight portions. Explicitly the latter tends to $`-2\epsilon/\chi'(0)`$ at zero and the former to $`-2b/\chi'(0)`$. Only the next outer edge enters at first order, with opposite sign on mirrored arms. For the two middle edges of an odd run the displacement of the middle site is smaller in the preceding scale. All powers in (18) thus have nonzero leading right sides. For the estimates, $`b'_j\gg\delta^{1/(\nu-1)}`$ in the sense of ratio tending to infinity for every nonstar layer; successive ratios tend to zero. Also $`\delta(b'_j)^{1-\nu}=o(1)`$, and $`O(\tau w,\tau^\nu)`$ in (6) is negligible in the divided equations. All these estimates follow from (18) and $`r\ge\delta`$ on the straight portions. The divisions are by monomials in fractional powers of $`r,s`$ there; for the equal-sign differences the factor $`\delta`$ is present before division. These are triangular implicit charts, with star variables still small in the adjacent scale.

**(ii) Stars within G.** Scale v by $`\delta^{1/(\nu-1)}`$. After division by its $`\nu`$-th power the equation on the loop has leading terms

```math
               -V^\nu+\frac{2c}{-2b/\chi'(0)} V=0,                  \tag{19}
```

where b is the common central square root at the star. On a straight portion at the corner $`r=s=0`$ replace b by $`\epsilon`$. All roots are simple. To see this uniformly, the constrained inverse in (10) at G sites is now of order $`1/r`$, or $`1/\sqrt\tau`$ on the loop. Divide the letter Hessian rows at G by that pivot scale before expanding the inverse. The nonstar perturbation is still $`o(1)`$ in normalized row norm by (18), including the first layer. The linear graph correction $`O(\tau)`$ divided by $`\delta`$ tends to zero. The constant error at a zero star is $`O(\delta^2)`$: compare with the reflected even graph on its run with equal flanking actions as in (8). The flank mismatch is $`O(\tau)`$; the odd terms perturb a nonstar root at fixed letters by $`O(\tau)`$, since $`\tau |w|^{1-\nu}=o(1)`$. Each perturbation of the gradient has the additional factor $`\tau`$, and solving for letters costs at most the inverse pivot scale. This gives $`O(\delta\tau)`$ besides the direct $`O(\tau^\nu)`$. Here the reflective comparison uses the *whole* run, including any two peeled endpoints on their new common sheet. For a pair with identical tags both exterior roots viewed outward agree at leading order, and a difference of flank actions is still $`O(\tau)`$ since these flanks are not G. Corrections across other stars require going out of the run and back in; one may simply fix the flanks in this comparison. This proves (19), also in the case of a pair with no intervening layer. Equivalently the leading linear coefficient before division is $`2c\tau/D`$ with the actual common leading pivot D. This shows matching under the constant rescaling of $`\delta`$ at $`s=1/L`$.

**(iii) Pairs outside G.** In peeling there is no other repeated color. Otherwise the only new issue is an H pair having the same exterior tag on both ends with flanks of color G. Indeed for different tags the leading difference stays nonzero by genericity, and with neither flank in G use the ordinary charts. Write $`G_L,G_R`$ for the actual flank actions of the indicated exceptional pair, $`D_H=h'_{\theta_c}(z_H)`$, and $`K_H=4A_1 z_H+2c/D_H\ne0`$. Its equation, on fixing the flanks, has form

```math
 -v^\nu+\tau K_H v+\tau C_H(G_R-G_L)
 +O\big(\tau^2+\tau |v|^\nu+
          \tau (|G_R-z_*|+|G_L-z_*|)|G_R-G_L|\big)=0,              \tag{20}
```

with $`C_H\ne0`$. This follows by solving the two letter equations at fixed v: the common exterior contribution to $`m/\tau`$ is $`-c W_{HG}`$, with nonzero derivative in the flank. The other linear terms are exactly those in (8)–(10). We only use (20) near the fold, retaining the smooth divided difference of exterior contributions at nonzero r.

In the central region divide with $`v=\alpha V,\ \alpha=\tau^{1/(\nu-1)}`$. For $`\nu>3`$ the flank term vanishes at scale zero. For $`\nu=3`$ it adds
$`C_H\chi'(0)(b_R-b_L)`$ to the usual polynomial $`-V^\nu+K_H V`$. There are just finitely many new discriminant points to avoid. Indeed this is algebraic on the finite square-root cover, and on each sheet at infinity the indicated difference tends to zero or grows unboundedly, so the discriminant is not identically zero. On entry and on a same-sign exit $`G_R-G_L=O(\delta)`$, and $`\delta/\alpha`$ is small for large L. These charts therefore meet the central ones at L, using the selected continued roots. In particular when the signs are the same but the tags at the two G sites differ, one must keep the small difference of the two square roots at fixed L.

On an opposite-sign exit the flank difference has order r. When $`r/\alpha`$ is large, use $`v=(\tau r)^{1/\nu} V`$; the limiting power is nonzero, given by the flank difference divided by r times $`C_H`$. For $`\nu=3`$ this chart meets the central one directly at large L. For $`\nu>3`$ there is also a transition at $`r=\alpha u`$, where $`s=\tau^{1-2/(\nu-1)}u^{-2}\to0`$. In the scale $`v=\alpha V`$ the limiting polynomial is

```math
             -V^\nu+K_H V+C_H\chi'(0)(\epsilon_R-\epsilon_L)u .
```

Use a compact path from small to large fixed positive u avoiding the finitely many discriminants; the match at its ends follows respectively by small perturbation and scaling by $`u^{1/\nu}`$. These detours also work in (17)–(19), with nonzero complex r and consistent roots.

For explicit uniformity in this argument, insert the G letter coordinates directly into (20) before division. The small ratios on the straight portions are $`\delta/\alpha`$ for equal signs and also $`r/\alpha`$ or $`\alpha/r`$ on the respective sides of the last transition for opposite signs. In the large-r chart use $`\delta/r=s`$ and divide by $`\tau r`$; the two error ratios $`\tau/r,\tau`$ tend to zero. Use bounded values of these ratios in the divided equations and shrink the small ones as necessary. The H-pair limiting equation depends on preceding G coordinates, but the H actions are $`z_H+O(\tau)`$ irrespective of its scaled V. They enter the G equations at leading order only by $`z_H`$. Thus the limiting solutions are triangular, not a supposition of independent choices on neighboring pairs. In (ii) the comparison at fixed flanks is uniform in bounded scaled H variables. These estimates also give the analytic charts at the transitions: after insertion, powers are monomials in fractional scale variables times analytic factors at simple leading solutions, with the displayed ratios bounded. Alternatively take limits on the compactified ranges of ratios and use the uniform contraction of §2 at each triangular limit. The matchings follow by local uniqueness on overlapping neighborhoods, since the compared equations are the same and the simple limiting roots correspond under the indicated nonzero scale ratios. First choose $`r_0`$ small and L large, then the compact loop and any compact transition paths, and finally $`\tau`$ small. All choices involve only finitely many local leading data.

**Exit.** At fixed $`r_0`$ the outgoing charts are ordinary charts with two new distinct bases: every newly separated edge has a nonzero leading root. Unseparated pairs are again classified by their tags; a former equal-flank pair with flanks split apart is now open. Opposite choices in the peeling stage persist where required, by (16)–(18), including the new exterior pair of directions into the peeled endpoints. All branch labels for the continuation are functions of finite old decorated windows: the leading equations above require bounded windows and simple roots, and there are only finitely many matching patches. Different-color edges which were already regular follow the roots of nonzero differences; transport depends only on old and new endpoint colors, since near the fold the differences to other colors stay in small disks missing zero.

The readings continued together along these paths, holomorphic locally for fixed small positive $`\tau`$, are therefore equal in the ordinary exit charts subject to

```math
       z_1=\chi(r_0),\quad z_2=\chi(-r_0),\qquad
       g\theta z_1^l=\frac{\log(z_2/z_1)}{1-(z_2/z_1)^l}.            \tag{21}
```

As in [B, (13)], the two new bases vary independently by varying $`r_0,z_*`$; the other bases vary freely. Hold the new labels and root choices fixed and allow independent displacements $`h_\theta(z_G)`$ for every color, with the original $`e_i`$. The ordinary charts give homogeneous algebraic coefficients by §5. Divide by the power of $`|z_1|`$; the logarithm in (21) is transcendental over the field of all base ratios. As in (14) the coefficient identities extend with $`\theta`$ independent. This proves Lemma 2. $`\square`$

### 7. A protected interval

At every ordinary patch the frequency of each color agrees on the two sides. Indeed the constant term of the stationary reading differentiated in $`z_G`$ is

```math
                         -\Pr(G)\,z_G h_\theta'(z_G).
```

We may discard null events throughout, including all their integer shifts. In particular nonempty classes to be split always mean classes of positive measure. If a tag occurs only on one side, splitting it from the union of the others on both tables would contradict this frequency identity. The fold proof allows the split on the union even if on one table a new color is empty: on that table one just uses a dummy displacement throughout. If one sheet is used everywhere on a color the same simultaneous loop is allowed as well.

We explain what can be distinguished by finitely many applications of Lemma 2.

1. After peeling, runs have length at most two. For an old color one can split according to any binary test of its current tags. Even if other colors have since been refined, an old tag can still be computed from a new tag and the history of its central color. Forget descendants and erase a neighbor which formerly had the central color; transport all old regular roots back by the bijections in the lemma. Missing neighbors were of the same color. Thus at any stage finitely many binary tests suffice to refine simultaneously by **all** the tags at that stage. Use tests of the original tags on each current descendant in turn; later tests may use extra information but do not need to. In particular we can keep the same refinement rule on the two tables.
2. Ignoring the root choices in these refinements shows that colors distinguish the word on any prescribed finite radius up to reflection about the center. Indeed iterate the operation of keeping the old color and adding the unordered pair of old neighbor colors, counting missing neighbors as equal to the center. After j operations the label determines the two directed strings of length j as an unordered pair. Choose an ordering of the two neighbors. From the label of each one recover the next site by deleting the known preceding site from its multiset, continuing down in depth. This reconstructs the two strings; a tie of neighbor labels at that depth poses no ambiguity.
3. In (2) the intercept for the centered word, now denoted by u with site zero as origin, has reversed word at $`-u-\rho`$ modulo one, off the null endpoints. Equal oriented windows of increasing radius give intercepts at distance tending uniformly to zero on the circle. For example the prefix sums determine $`\lfloor u+j\rho\rfloor`$ at every j in range, giving intervals with endpoints on the finite orbit of zero, whose maximal spacing tends to zero by irrationality. Thus an unoriented window confines the intercept to two arbitrarily short arcs.

Fix a large desired radius D. Fix successively all finite refinements in steps 1–2. Choose a phase $`u_0`$ outside all cut and letter boundaries in both systems and their shifts; exclude also the countably many phases congruent to a shift of their own reflection. Equivalently one may choose generic phases afresh in a sufficiently short open interval after every finite refinement, staying away from the finitely many boundaries. The finitely many phases $`u_0+i\rho,\ |i|\le 3D+10`$, and their reflections, are all distinct. By the previous paragraph and short enough initial arcs we can arrange the following. For each occurrence of any color found in the chosen window of radius $`D+2`$, the positions at distance at most D from that occurrence have **pairwise distinct colors**, on either table. Indeed the phase at that occurrence lies near its designated phase or the reflection, so each nearby phase is confined to the corresponding pair of disjoint neighborhoods in direct or reverse order. The colors distinguish these neighborhoods on the window in question. The assertion persists under further splitting.

Take the color at zero and refine it by its current tags. Keep a positive-measure resulting color B. Each of its two neighbors has a different old color, distinct from B, and the leading root viewed from B toward each is fixed by the tag. Refine the old neighbor colors next so that each can recognize the presence of this particular B as neighbor. Keep B unsplit. For every eventual neighbor color H of B there is therefore **one** leading root from B toward H across both tables, by the transport assertion. Choose two final neighbors A and C forming a triple with B of positive frequency on the first table. A and C are nonadjacent, and whenever they occur two steps apart their middle color is B. In fact each recognizes B, and among the two possible directions from A only the one going toward C can meet B, by the disjoint phase neighborhoods (and likewise from C). These assertions are independent of the orientation of the occurrence. We have not assumed equal oriented triple frequencies on the two sides.

### 8. A local reading at large independent parameter

The point of having arbitrarily large D is that we need no continuation of the whole line to an infinite value of $`\theta`$. Fix a desired degree N in $`\tau`$ and take $`D>2N+10`$. Use the ordinary independent patch of §7. Write $`\lambda=1/\theta`$ and multiply the functional by $`\lambda`$, as in [B, (14)]:

```math
 \begin{split}
  \mathcal H&=\operatorname{av}\big\{
       P_G(B_i)+\lambda [E_G(B_i)-s_\tau(B_i,B_{i+1})]\big\},\\
  P_G(X)&=\Omega(tX)/t^{l+1}-g z_G^l X,\qquad
  E_G(X)=X(\log(X/z_G)-1)+e_i\Omega(tX)/t
                                        \qquad (G=G_i).
 \end{split}                                                        \tag{22}
```

On differentiation in a base $`z_G`$ its stationary value has derivative

```math
         -(lg z_G^{l-1}+\lambda/z_G)
                                \operatorname{av}\mathbf1_{\{G_i=G\}} B_i .
                                                                    \tag{23}
```

All auxiliary derivatives cancel as well. Here and below averages of differentiated expressions are taken in the fixed word laws, with the same cuts as before, not with a changed rule for assigning colors.

For $`G=A,B,C`$, the coefficients of (23) through order N are **regular at $`\lambda=0`$**. To see this, on every edge between distinct colors the projected graph is an ordinary convergent Taylor series in $`\tau`$, starting in degree one. The leading pivots of (22) are $`lg z_G^{l-1}+\lambda/z_G`$. With neighbor actions held at their actual bounded scaled solutions, each regular site thus uses its neighbors only starting in degree one. Iterate the equations on the protected interval, starting at the bases, or hold the two outermost actions fixed at their bases. Each step of influence inward costs $`O(\tau)`$ at any fixed generic $`\lambda`$ in the initial patch. The finite chain has an analytic solution near the bases for $`\tau=0`$ by ordinary implicit inversion. Consequently all coefficients through N at the center, including fractional orders, are unchanged by this replacement. The resulting coefficients have integral orders and are rational in $`\lambda`$ with the displayed nonvanishing pivots at zero. There are only finitely many decorated intervals of this length. Thus we can compare their Taylor coefficients in $`\lambda`$ at zero, also after base differentiation. No regularity of an infinite-chain solution at zero is being used.

At $`\lambda=0`$ the frozen actions $`X_G`$ are determined by

```math
              \psi(X_G)=g z_G^l,\qquad X_G\sim z_G,\qquad
                     \psi(X)=(\Phi(tX)-\ell)/t^l .
```

By (23) and the positive common frequency the two $`X_B`$'s agree to the prescribed order. Taking arbitrarily large orders proves $`\Phi=\widetilde\Phi`$: any first difference would give a difference in this equation at a fixed order, nonzero on every open patch. The protected colors may change with N. We can now use the common $`X_G`$'s as independent arguments; in the formulas below $`A,B,C,H`$ also denote the frozen actions of the corresponding colors.

For clarity, the coefficients in $`\lambda,\lambda^2`$ of the stationary cost on the regular segment are given, before differentiation and summing, by

```math
     E_G(X_G)-s_\tau(X_G,X_{G'}),\qquad
            -\frac{(E_G'(X_G)-m_i)^2}{2\psi'(X_G)},                 \tag{24}
```

where $`G'=G_{i+1}`$ and $`m_i`$ is the sum of the two projected gradients at i. This is elimination of the first displacement against the diagonal Hessian in (22). In applying the formulas only terms hit by the specified base derivatives are included. One rigorous interpretation is to differentiate the finite segment value in its **central site parameter only**, freezing the boundary. This gives (23) site by site. Average and shift the finitely many terms of (24) hit by that derivative; further color derivatives act on all corresponding arguments. All terms hit are strictly in the regular interior. Thus (24) gives the differentiated identities through N without an undifferentiated global expansion at $`\lambda=0`$.

At each order the projection on a B-to-H edge is a Laurent polynomial in $`W_H`$ with polynomial coefficients in B, where

```math
                         W_H^\nu=H-B .
```

Indeed solve (6) recursively, dividing by $`-\nu W_H^{\nu-1}`$; the reverse edge uses $`-W_H`$ at leading order. This notation is valid also after changing from base to frozen actions by the near-identity substitution. Write $`S_+(B,H)`$ for this projected $`s_\tau`$ and $`S_-(B,H)`$ for the projection in the transposed order, using that opposite root. Both are regarded as functions of B,H. Their Laurent series are universal for each table, not dependent on the neighboring color. Different $`W_H`$'s are independent variables. The identities first obtained on an open patch are identities of these Laurent coefficients, and can in particular be specialized to equal $`W_H=W`$. This is a coefficient operation, not a claim that any of the continued polygons exist on the resulting diagonal.

In the first term of (24) take the derivative in B and cancel the common wait. Set **all** the neighbor radicals equal. Every occurrence of B contributes one incoming and one outgoing derivative, and its frequency is known. Hence the two tables have equal

```math
                        \partial_B(S_++S_-)(B,H).                   \tag{25}
```

Here the derivative is taken at fixed neighboring action before specialization. It follows that the symmetric mixed derivative $`u=\partial_B\partial_H(S_++S_-)/2`$ is known too.

In the second term take the mixed derivative in A and C. Only a B between A and C contributes, by §7. Up to the common factor $`-1/\psi'(B)`$, the product for an oriented triple is one incoming and one outgoing mixed derivative, using A and C in the corresponding slots. Set $`W_A=W_C=W`$. The result is the frequency of triples in **both** orientations together times

```math
                u(B,H)^2-v(B,H)^2,\qquad
                v=\partial_B\partial_H(S_+-S_-)/2 .                \tag{26}
```

The leading term of this product is $`\tau^2 c^2/(\nu^2 W^{2\nu-2})`$, nonzero and common by (6). Therefore the same positive triple frequency is present on the second table, and the two squares of v agree through N. Since (25)–(26) concern universal series, taking arbitrarily large N gives full formal identities. The Laurent coefficient domain has no zero divisors. After at most one transposition both mixed derivatives agree.

We finish as in [B, §7]. For the projected difference F in the chosen orientation, $`F_{12}=0`$, while (25) gives $`F+F^{\rm tr}=0`$ by transposition and positive homogeneity of the coefficients. Only the primitive difference of a one-variable gauge remains possible. Indeed normalize to any finite order by removing $`\Gamma^{i-1}w^\nu`$ at weight $`i\nu,\ i\ge2`$, as in [C, §5]. These gauges preserve both identities. A first normalized difference would project, by stationarity, to a nonzero polynomial in $`B+H,W`$, odd in W. Its least W power p is positive and not $`\nu`$; differentiation in B at fixed H starts at the nonconstant power $`p-\nu`$ for generic B, contrary to $`F_{12}=0`$. The resulting formal gauge converges by the ray argument of [C, §9]: use the difference of first endpoint logs at $`I=-s^\nu,\ J=-d_0s^\nu,\ d_0>0,\ d_0\ne1`$, analytic in s by simple projection. The graph equality is analytic, and transport along the finite excursion and all periodic phases gives the claimed conjugacy, with reversal if transposed. $`\square`$

In this argument the long neighborhoods are needed only to justify local differentiation to a prescribed order. No rate of equidistribution, minimum return time as a function of frequency, or lower bound on the length of a coding interval was required.
