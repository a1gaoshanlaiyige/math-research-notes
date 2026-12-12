# Transverse effacement on finite surfaces and Gersten exactness in dimension three

**Abstract.** We treat two Gersten complexes with finite coefficients of invertible order: Quillen K-theory and étale cohomology with finite locally constant abelian coefficients. Over an excellent regular local ring of dimension at least two, the last two support inclusions induce zero maps in both theories. In dimension three, Feld’s generic injectivity theorems then give exactness of both augmented complexes. For K-theory it is enough that reduced closed curves have finite normalization.

The main point is where a class vanishes. A class supported on curves must be killed on a support of dimension at most two, not just in the ambient local scheme. We adapt Feld’s transverse construction by placing the normalization and auxiliary axes on a finite scheme whose image still has dimension two after compactification. Part I constructs this scheme and proves the K-theoretic statement. Part II uses the same scheme but replaces coherent pushforward and field transfers by étale homology with supports.

Numbering restarts in each part. References [F1] and [F2] are given in Part I, §1.

## Part I. Quillen K-theory

### 1. Statement and prior results

Let $R$ be a noetherian regular local ring of dimension $d\ge2$, maximal ideal $\mathfrak m$, residue field $k$. Assume

> every reduced pure one-dimensional closed subscheme of $X=\operatorname{Spec} R$ has finite normalization. (CN)

This holds in particular for Nagata rings, hence for excellent rings. Write $\mathscr C_r(X)$ for the exact category of finite modules with support of dimension at most $r$; thus this is $\mathcal M^{d-r}(R)$ in upper codimension notation. Let $n\ge2$ be a unit in $R$. We take connective Quillen K-theory of these exact categories. In Part I, coefficients mean smashing with the Moore spectrum $\mathbb S/n$, **not** quotienting abelian groups by $n$. The argument uses no multiplication on a Moore spectrum, including when $n=2$.

**Theorem A.** Both arrows induce zero homomorphisms, for every integer $q$:

```math
K_q(\mathscr C_0(X);\mathbb Z/n)\longrightarrow
 K_q(\mathscr C_1(X);\mathbb Z/n)\longrightarrow
 K_q(\mathscr C_2(X);\mathbb Z/n).  \tag{1}
```

In particular the Quillen Gersten complex with these coefficients is exact at the curve and closed-point terms in all dimensions $d\ge2$. If $d=3$ it is exact everywhere, using [F2] for its head.

We use:

* [F1] N. Feld, [Gersten exactness with invertible coefficients for excellent regular local surfaces](https://hexagonmath.org/pdf/2611.00625v1), especially Lemmas 2.1–2.2, Proposition 3.1, Lemmas 4.2 and 4.7–4.9, and the strategy of Lemma 5.2. Proposition 3.1 applies to **any noetherian semilocal** $B$: a nonzerodivisor $a$ with $B/aB$ regular induces zero $G_q(B/aB;\mathbb Z/n)\to G_q(B;\mathbb Z/n)$ if $n\in B^\times$. The transverse lift of Lemma 4.9 likewise requires regularity of dimension two only at one chosen maximal ideal, not throughout $B$. We use these results as stated.
* [F2] N. Feld, [Gersten injectivity with invertible finite coefficients](https://arxiv.org/abs/2611.36727), Theorem 1.1: generic restriction is injective on $K_q(R;\mathbb Z/n)$ for all noetherian regular local $R$ with $n$ invertible. In Part I this is used **only** for the dimension-three corollary. We do not infer higher-codimension effacement from generic injectivity alone.

The proof below specifies exactly which part of [F1] is used before passing to the ambient ring. In dimensions above two a curve is typically not Cartier on $X$, its complement need not be affine, and a boundary constructed after pushforward to $X$ would not suffice for (1).

### 2. Building finite surface carriers

Let $D\subset X$ be a reduced pure curve with finite normalization $\operatorname{Spec}A$. Write $\mathfrak a_i$ for all the maximal ideals of $A$, $1\le i\le s$, $L_i=A/\mathfrak a_i$. The factors of $A$ are one-dimensional normal semilocal domains and $A_{\mathfrak a_i}$ are DVRs. We first suppose $|k|>s$. Choose a regular system of parameters

```math
x,y,z_3,\ldots,z_d
```

with $xA=\mathfrak m A$. Indeed the map of $\mathfrak m/\mathfrak m^2$ into $\mathfrak m A_{\mathfrak a_i}/\mathfrak a_i\mathfrak m A_{\mathfrak a_i}$ is nonzero for each $i$. The latter is a line over $L_i$, since $\mathfrak m A_{\mathfrak a_i}$ is a nonzero proper ideal. Avoid the $s$ proper $k$-linear kernels. This gives the desired equality locally at each maximal ideal and therefore globally.

Use the coordinate **axis** and the coordinate **plane**

```math
T=R/(x,z_3,\ldots,z_d),\qquad P=R/(z_3,\ldots,z_d).
```

Thus $T=P/xP$ is a DVR with parameter $y$, and $P$ is regular local of dimension two. Denote $\operatorname{Spec}T$ by $J$. No component of $D$ is $J$, since $x$ is a nonzerodivisor of $A$. Choose finite free DVRs $H_i/T$ with uniformizer $y$ and residue field $L_i$. As in [F1, Lemma 4.2], lift successive monic minimal polynomials in a tower of simple finite extensions. At each step the closed fibre is a field and $y$ remains a nonzerodivisor generating the unique maximal ideal; separability is not needed. Put $H=\prod_i H_i$.

**Surface carrier lemma.** There exist a finite reduced $R$-algebra $B$, each of whose irreducible components and images in $X$ has dimension two, and nonzerodivisors $h,v$ with compatible identifications

```math
B/hB=A,\quad B/vB=H,\quad B/(h,v)=\prod_i L_i.  \tag{2}
```

At $\mathfrak z_i=\ker(B\to L_i)$, $B_{\mathfrak z_i}$ is regular local with parameters $h,v$; at every other maximal ideal both are units.

*Proof.* Glue the two families using $S=A\times_{\prod_i L_i}H$, a finite $R$-algebra. Its maximal ideals $\mathfrak n_i$ have localizations $A_{\mathfrak a_i}\times_{L_i} H_i$, as follows by localizing the defining exact sequence. Their cotangent spaces have dimension two: the maximal ideal is the direct sum of the two maximal ideals and its square is the sum of their squares.

Present $S=R[Z_1,\ldots,Z_r]/I$, with $\mathfrak q_i$ over $\mathfrak n_i$ in the polynomial ring. Its local ring at $\mathfrak q_i$ is regular of dimension $d+r$ by flatness and the closed fibre polynomial ring at a closed point. For every $i$ the image of $I$ in $\mathfrak q_i/\mathfrak q_i^2$ therefore has dimension **$d+r-2$**. Choose that many elements of $I$ giving bases simultaneously, by combining separate tuples with Chinese-remainder weights for the $\mathfrak q_i^2$. Cutting out just these equations gives an affine $W$ containing $\operatorname{Spec}S$ and with regular local rings of dimension two at its selected points $w_i$. No smoothness of $L_i/k$ is being assumed.

At $w_i$ the kernels of the quotient maps to the two DVRs are principal regular parameters $h_i,v_i$. Their sum is the maximal ideal by the fibre product description. Since $y\in xA$, lift $y/x\in A$ to $c\in\Gamma(W,\mathcal O_W)$. Write $y-cx=h_i u_i$ locally. In $H_i$ the left hand side is $y$ and the image of $h_i$ also generates its maximal ideal, so $u_i$ is a unit. Consequently

```math
\mathcal O_{W,w_i}/(x,y)= A_{\mathfrak a_i}/x A_{\mathfrak a_i}.
```

In particular the closed fibre has dimension zero there. This argument uses that $(x,y)\subset\mathfrak m$, **not** that the ideal on the left generates $\mathfrak m$ in the original ring. The map is quasi-finite at $w_i$, hence on an open containing the image of $\operatorname{Spec}S$. The open can be shrunk to a principal open containing that image, by comaximality of the ideal of $S$ and the ideal of the excluded closed set.

Zariski's main theorem compactifies the resulting open into $\operatorname{Spec}B_0$ finite over $R$. The image of $S$ is still a closed subscheme (finite immersion). **Discard every irreducible component not containing some $w_i$**, and take the reduced structure on the union retained, obtaining $B$. This preserves the local rings at the $w_i$, as each is a regular local domain. It also preserves the closed embedding of $S$, because $S$ is reduced and every point of $S$ generalizes such a point. For each retained component write $B/\mathfrak b$ for its domain and $\mathfrak p=\mathfrak b\cap R$. The finite inclusion $R/\mathfrak p\subset B/\mathfrak b$ has finite fraction and closed-residue extensions. Since $R$ is regular it is universally catenary, as is its quotient. The [dimension formula](https://stacks.math.columbia.edu/tag/02II) at the selected point gives

```math
\dim R/\mathfrak p = \dim (B/\mathfrak b)_{\mathfrak z_i}
 =\dim B_{\mathfrak z_i}=2.
```

Finiteness gives the same dimension for $B/\mathfrak b$. This step controls the support *after compactification*, not just the dimension of an open.

The ideals of $A,H$ in $B$ are generated by a regular parameter at each selected point, and are the unit ideal at every other maximal ideal. They are invertible, hence free of rank one over the semilocal ring $B$. Their global generators give (2). $\square$

In particular restriction of scalars from finite $B$-modules is an **exact functor to $\mathscr C_2(X)$**. The same holds with $P$ replacing $B$.

### 3. Correcting one normalized residue on the carrier

Write $G_q$ and $K_q$ for groups with the prescribed coefficients below. For a field, or a regular ring of finite dimension, we identify $K$ with $G$ by Cartan. Let $C=D\cup J$ be the reduced union. For $q\ge1$ and $b\in K_{q-1}(L_i)$, there is a class $\delta_i\in G_q(C)$ whose pushforward to $K_q(\mathscr C_2(X))$ is zero, and whose generic restrictions $(\alpha,\beta)$ to $D,J$ have residues

```math
\partial_{A_{\mathfrak a_j}}\alpha=
 \begin{cases}b&j=i,\\0&j\ne i,\end{cases}
 \qquad
 \partial_T\beta=-\operatorname{Tr}_{L_i/k} b.  \tag{3}
```

Here the first residue uses the generic component containing $\mathfrak a_j$.

We give the argument to keep track of the target of the boundary. By [F1, Lemma 4.9] on $B$ at $\mathfrak z_i$ there is a nonzerodivisor $e$, a unit at other maximal ideals, congruent to $h-v$ modulo $\mathfrak z_i^2 B_{\mathfrak z_i}$, for which $E=B/eB$ is a DVR, and $b$ lifts to $b'\in K_{q-1}(E)$. For $q>1$ this is where rigidity for *invertible* coefficients enters. For $q=1$ one may simply choose the prescribed rank modulo $n$. By [F1, Proposition 3.1] and localization lift $b'$ to a class
$\gamma\in G_q(B[1/e])$ with boundary $b'$. The images of $h,v$ are uniformizers of $E$. Lift their ratio to a unit $u\in B^\times$ (semilocality). Put $a=h/(uv)$. On $B[1/(ehv)]$ the product $[a]\gamma$, using the **integral** $K_1$ class, has zero boundary along $e$ over $B[1/(hv)]$, since $a$ restricts to $1$ there on $E$. It thus extends to $\epsilon\in G_{q+1}(B[1/(hv)])$. Form

```math
\Delta_i=\partial^B_{V(hv)}\epsilon\in G_q(V(hv)).
```

Here $V(hv)$ is the union of the two transverse divisors $A,H$: $(h)\cap(v)=(hv)$ by (2) and the nonzerodivisor property of the image of $v$ in $A$. In particular it is reduced and finite over $C$. Let $\delta_i$ be the direct finite pushforward to $C$. Its image in $K_q(\mathscr C_2(X))$ factors through the pushforward of $\Delta_i$ to $G_q(B)$, which is zero by localization. **No passage through $G_q(R)$ is needed.**

At any generic point of $A$ or $H$, the local ring in $B$ is a DVR and $e$ is invertible (transversality at $\mathfrak z_i$, and a unit at every other selected closed point). At such points $\Delta_i$ is $+\gamma$ restricted to the corresponding field for $A$ and $-\gamma$ for $H$, by the valuation of $a$ and [F1, (2.6)]. Here restriction of $\gamma$ means derived restriction from that DVR. At $\mathfrak z_i$ the pairs $(h,e),(v,e)$ are regular systems of parameters. Tor-independent restriction of localization along $h$ and $v$ gives the residue $b$ for each unsigned restriction, by [F1, Lemma 2.2]. At other $\mathfrak z_j$ the class $\gamma$ is already defined and the unsigned restrictions have zero residue. Finally finite pushforward is the identity on the component fields of $D$, and on $J$ is the sum of transfers from $\operatorname{Frac}H_j$ to $\operatorname{Frac}T$. Compatibility of the coherent boundary with finite pushforward gives (3); on the closed points it is just restriction of scalars $L_j/k$.

### 4. Proof of the theorem

For $\theta\in G_q(D)$, the collection $b_i$ of residues of its generic tuple on the separate normalized branches satisfies

```math
\sum_i\operatorname{Tr}_{L_i/k} b_i=0.
```

Indeed compare the coherent localization sequences of $A,D$ at their closed points by the finite normalization, which is the identity on the common generic open. The asserted sum is the boundary of a tuple extending to $D$.

Subtract the corrections (3) for the $b_i$ from the pushforward of $\theta$ to $G_q(C)$. If $q=0$, use no corrections; the residues already vanish. The resulting generic tuple comes from $G_q(A)$ and $G_q(T)$ by localization on these regular curves; subtract their pushforwards too. What is left comes from $G_q(k)$, by localization on $C$. Each of the last three contributions dies in $K_q(\mathscr C_2(X))$: $A$ is cut by $h$ on $B$, $T$ is cut by $x$ on $P$, and $k$ factors through $T$. Apply [F1, Proposition 3.1] before restricting scalars. For $q<0$ the source vanishes.

For finite $k$ choose a positive integer $f\equiv1\pmod{n\prod_i [L_i:k]}$ with $|k|^f>s$. Lifting a monic irreducible polynomial for the degree-$f$ residue extension gives a finite étale local $R'/R$ of rank $f$. Normalization of the base-changed curve is $A\otimes_R R'$ by étaleness and generic comparison. The number of branches remains $s$, since all $L_i$ are linearly disjoint from the new residue field over $k$. Use the result just proved over $R'$. The finite flat pullback and finite pushforward preserve the indicated dimension bounds, and their composite on $\mathscr C_2$ is $f$ copies of the identity. Multiplication by $f$ on the Moore-coefficient groups is invertible: these groups are extensions of groups killed by $n$, so killed by $n^2$. No scalar-$n$ nullhomotopy is presupposed.

Finally $K_q(\mathscr C_1(X))$ is the filtered colimit of $G_q(D)$ for reduced closed curves $D$, by dévissage, since any finite set of objects has support in such a union (adjoin a coordinate axis if necessary). The first map of (1) vanishes by pushing $k$ first into an axis DVR and again applying [F1, Proposition 3.1]. This proves (1).

For $d=3$ the sole missing inclusion on groups is $\mathscr C_2\to\mathscr C_3$, whose image is the generic restriction kernel by localization and hence zero by [F2]. With all consecutive inclusions zero the localization long exact sequences splice to the full exact augmented Gersten complex. This uses the actual layers $\bigoplus_{\dim R/\mathfrak p=r}K(\kappa(\mathfrak p);\mathbb Z/n)$, by dévissage. Here is the tail argument explicitly in arbitrary dimension. Write $G_q^r=K_q(\mathscr C_r(X);\mathbf Z/n)$ and let $L_q^r$ be the corresponding layer group for the quotient by $\mathscr C_{r-1}$, with $\mathscr C_{-1}=0$. The differential $L_q^1\to L_{q-1}^0=G_{q-1}^0$ is surjective because $G_{q-1}^0\to G_{q-1}^1$ vanishes. Its kernel is the image of $G_q^1$; this whole group is hit by $L_{q+1}^2\to G_q^1$ because $G_q^1\to G_q^2$ vanishes. The composite to $L_q^1$ is the preceding differential.

**Limits.** For $d\ge4$ these arguments alone say nothing about the intervening higher-dimensional supports. For non-Nagata rings one must still justify (CN) or replace normalization. No variant at noninvertible coefficients follows by the same rigidity argument.

## Part II. Étale coefficients with arbitrary monodromy

### 1. Statement

Let $X=\operatorname{Spec}R$ be excellent regular local of dimension $d\ge2$, and $M$ any finite locally constant abelian étale sheaf annihilated by an integer $n\in R^\times$. Permit all Tate twists, not just the diagonal. Put

```math
H^a_{(r)}(X,M)=\operatorname*{colim}_{\dim Z\le r} H^a_Z(X,M)
```

over closed supports.

**Theorem B.** In every degree the two maps

```math
H^a_{(0)}(X,M)\longrightarrow H^a_{(1)}(X,M)
              \longrightarrow H^a_{(2)}(X,M)  \tag{1}
```

are zero. Consequently the augmented étale coniveau complexes

```math
0\to H^q(X,M)\to H^q(F,M)\to
       \bigoplus_{x\in X^{(1)}} H^{q-1}(\kappa(x),M(-1))
       \to\cdots\to H^{q-d}(k,M(-d))\to0  \tag{2}
```

are exact at the last two terms, and **everywhere in dimension three**, by [F2, Theorem 10.5](https://arxiv.org/pdf/2611.36727#page=82) for the head. Negative cohomological degrees of a sheaf mean zero. Cohomology is étale throughout, $F=\operatorname{Frac}R,\ k=R/\mathfrak m$.

We work at finite level, without passing to continuous $\ell$-adic cohomology. The argument needs neither a change of coefficients to roots of unity nor a formula for corestriction in an inseparable residue extension. Instead we keep homology on finite carriers until the last step.

### 2. The support formalism

Write $\Lambda=\mathbf Z/n$. For a separated finite-type $X$-scheme $f:V\to X$ put

```math
B^a(V;M)=H^a(V,f^!M).
```

Thus the superscript is cohomological, even for the relative Borel–Moore group. Use the standard étale six operations; see [Khan, Absolute Poincaré duality, Theorem A and Remark 1](https://arxiv.org/pdf/2111.02875#page=2). We record the precise rules:

* For closed $Z\subset V$ there is localization $B^a(Z)\to B^a(V)\to B^a(V-Z)\xrightarrow{\partial} B^{a+1}(Z)$, by composition of extraordinary inverse images. For closed $Z\subset X$ this is $B^a(Z)=H^a_Z(X,M)$. Nilpotents do not affect the groups. Proper pushforward is the counit; it is transitive, commutes with restriction to opens and with localization, using the inverse-image closed sets.
* At a regular open of a finite carrier pure of dimension $u$ over this local base (i.e. its component images in $X$ have closures of dimension $u$), we have

```math
f^!M\simeq f^*M(u-d)[2(u-d)].  \tag{3}
```

Indeed embed in a smooth polynomial ambient space. The regular closed immersion there has codimension $d-u$ plus the ambient relative dimension, by the dimension formula at the generic points (or at the finite closed fibres), and (3) follows by smooth and absolute purity. We do not use the Krull dimension of an open after removing closed points to reset this shift. For coefficients not locally free over $\Lambda$, the usual purity transformation with coefficients is an isomorphism too: check étale locally on finite constant modules, split into cyclic prime powers and use purity with those coefficient rings. Equivalently the $f^!$ comparison after restriction of coefficients is given by adjunction from coefficient extension commuting with $f_!$; purity for a regular divisor is normalized by the compatible Kummer class. One can check compatibility locally by factoring the immersion into a flag of regular divisors, then using smooth purity for the projection. The formula is transitive on regular flags, and the orientation of a regular divisor with equation $a$ takes the boundary of the Kummer class $[a]$ to $1$.
* We cup on the left with a unit's Kummer class in $H^1(-,\Lambda(1))$; this raises $a$ by one and replaces the coefficient by $M(1)$. In localization a unit extending over the ambient acts on the boundary through its restriction, with the usual degree sign. This follows by applying localization to the action of the cohomology of the ambient; in particular a unit restricting to $1$ kills that boundary. When a class extends over a regular divisor, the residue of its product with a uniformizer **in the first slot** is its restriction. For a Tor-independent square of regular parameters $e,h$ on a regular surface, restriction of the localization sequence for $e$ along $h$ identifies the supported map, under (3), with ordinary restriction to their intersection, by transverse base change for the purity class. These conventions may also be checked in ordinary cohomology after (3) on the regular surface neighborhood.

We next prove the analogue of Cartier vanishing in Part I for these coefficients. Suppose $V=\operatorname{Spec}B$ is finite over $X$, of pure dimension $u$, with each component image of dimension $u$, and $D$ a regular effective Cartier divisor. Assume $V$ is regular on a neighborhood of $D$. Then

```math
B^a(D;M)\to B^a(V;M)
                  \quad\text{is the zero map}.  \tag{4}
```

Here and below the shift for $D$ uses dimension $u-1$; in the applications its components meet closed points on the regular locus of the carrier.

To see this, identify the class on $D$ by (3) with an ordinary class of degree $a-2(d-u+1)$ and twist $M(u-d-1)$. By [Gabber–Huber rigidity for affine henselian pairs](https://stacks.math.columbia.edu/tag/09Z8) and étale continuity it lifts to an affine étale neighborhood $C$ of $D$ in $V$ inducing an isomorphism over $D$. Shrink $C$ to a principal neighborhood where regularity holds, retaining $D$; this is possible since the requisite locus is open and $D$ is closed. On $C$ the lift is a class of $B^{a-2}(C;M(-1))$. Compactify $C$ by Zariski's main theorem to $V'$ finite over $V$. The copy of $D$ remains a closed subscheme because finite over $V$; it remains an effective Cartier divisor, by the two open sets $C,V'-D$. Since $V'$ is semilocal its ideal has a nonzerodivisor generator $t$. Multiply $t$ by a unit to make it $1$ on the reduced closed complement $Z=V'-C$, using disjointness from $D$ and surjectivity on units for semilocal quotients.

Cup the lift on $C-D$ with $[t]$. Its boundary at $Z$ in $V'-D$ vanishes by the unit action just recorded, so it extends to $B^{a-1}(V'-D;M)$. Its boundary at $D$ in $V'$ is the original class by restriction to $C$ and the divisor orientation. Its push to $V'$ is therefore zero; now push properly to $V$. This proves (4). We have made no purity assertion on the possibly singular compactification.

### 3. The transverse relation

Take a reduced closed curve $D$ and all the data $A,\mathfrak a_j,L_j,P,T,J,H_j,B,h,v,\mathfrak z_j$ of Part I, §2. In particular $A$ is the normalization, $J=\operatorname{Spec}T$ is the extra coordinate axis, $P$ its coordinate plane, and $V=\operatorname{Spec}B$ is a finite surface with $V(h)=\operatorname{Spec}A$, $V(v)=\coprod\operatorname{Spec}H_j$ meeting transversely at $\mathfrak z_j$. For now assume the residue field is large as there. The surface is regular on an open neighborhood of these divisors, by excellence and regularity at their closed points.

Fix $a$ and put $m=a-2(d-1)$, $M'=M(1-d)$. A generic class on $D$ belongs by (3) to $\bigoplus_{\eta\in D^{(0)}} H^m(\kappa(\eta),M')$; its residues on the normalized branches lie in
$H^{m-1}(L_j,M'(-1))$. Given $b$ in this last group for the $i$-th branch, we construct $\delta\in B^a(D\cup J;M)$ vanishing after pushforward to $H^a_{(2)}$ and with normalized residues $b$ at $i$ and zero elsewhere on $D$.

If $m<1$ there is nothing to prescribe. Otherwise lift $b$ to ordinary cohomology on an étale $B$-neighborhood of the marked point with unchanged fibre, by henselian rigidity. Apply [F1, Lemma 4.8](https://hexagonmath.org/pdf/2611.00625v1#page=17) with tangent $h-v$. It gives a nonzerodivisor $e$ cutting out a DVR $E=B/eB$, closed point $\mathfrak z_i$, through this neighborhood. Its tangent is $h-v$, and $e$ is a unit at all other maximal ideals. The lift gives a class

```math
b'\in H^{m-1}(E,M'(-1))= B^{a-1}(\operatorname{Spec}E;M(-1)).
```

Apply (4) to $E\subset V$ with coefficient $M(-1)$. By localization there is

```math
\gamma\in B^{a-2}(V[1/e];M(-1)),\qquad \partial_e\gamma=b'.
```

On the regular surface neighborhood this is ordinary cohomology in degree $m$ with coefficient $M'$. The images of $h,v$ in $E$ are uniformizers; lift their ratio to $u\in B^\times$. Form

```math
[h/(uv)]\cup\gamma \qquad\text{on }V[1/(ehv)].
```

The unit restricts to $1$ on $E[1/(hv)]$, so the product extends by localization to $\epsilon\in B^{a-1}(V[1/(hv)];M)$. Its boundary along $V(hv)$ lies in $B^a(V(hv);M)$. Push the boundary by the finite map $V(hv)\to D\cup J$, defining $\delta$. This class vanishes in $H^a_{(2)}$: pushing the boundary to $V$ is zero, and $V\to X$ factors through a closed subset of dimension two.

The restriction of $\delta$ to the generic points of $D$ is the ordinary restriction of $\gamma$ along $h$ there. Indeed $e,v$ are units at these generics, the valuation of $h/(uv)$ there is one, and the normalization pushforward is an isomorphism over this generic open. At $\mathfrak z_i$ transverse restriction of the boundary $\partial_e\gamma=b'$ along $h$ gives $b$, since $e,h$ form a regular system of parameters. At every other $\mathfrak z_j$ the class extends and thus has zero residue. This proves the required assertion. We have not had to write the transfer along the other axis as an explicit field norm.

### 4. Conclusion

For a class $\theta\in B^a(D;M)$, subtract one transverse correction per normalized residue of its generic tuple. The resulting tuple on $D$ comes from $B^a(\operatorname{Spec}A;M)$ by localization. Subtract that pushforward to $D\cup J$; it too is zero in $H^a_{(2)}$ by (4) applied to $A\subset V$. The remaining class restricts to zero off $J$, so comes directly from $B^a(J;M)$ by localization. It vanishes in $H^a_{(2)}$ by (4) applied to the axis in its plane. This also explains why no separate inseparable transfer calculation is needed. Apply (4) to the closed point in an axis to handle $H^a_{(0)}\to H^a_{(1)}$. Every closed support of dimension at most one lies in a reduced curve, so this suffices.

For finite $k$ carry out the argument after the degree-$f$ finite étale local extension in Part I, §4, with $f$ prime to $n$. Pullback followed by trace is multiplication by $f$, also for supports by projection formula (or étale local splitting), and preserves the dimension bounds. This proves (1). Localization at all the support levels gives (2) at the asserted terms, with (3) at regular strata or by passage to the local rings on $X$. In dimension three the remaining inclusion has zero image by [F2, Theorem 10.5] and localization. This proves the result. The argument does not use a smooth presentation of the regular local ring over a DVR.
