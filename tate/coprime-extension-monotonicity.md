# Exactly when extension cannot increase the Tate source power
## Removing the small constant in the abelian dichotomy

> **导读**　上一稿在互素情形留下了一个常数 4。这里排尽可能出现重叠的低阶相位，得到真正的不增性。于是分裂域阿贝尔时，按特征与扩域次数分类，只有普遍不增和无界放大两种情形。本文为研究稿，未经同行评议。

For $X/\mathbf F_Q$, $Q=p^f$, let $J_t$ be the least positive integer j such that the rational $\ell$-adic arithmetic Tate classes on the first j self-powers over $\mathbf F_{Q^t}$ generate those on all self-powers. We use linear combinations, cup products, and homomorphism pullbacks and pushforwards over this same field, with no restriction on intermediate powers and $\ell\ne p$.

**Theorem.** Suppose the Frobenius splitting field is abelian over the rationals. If $\gcd(t,2(p-1))=1$, then

```math
J_t\le J_1 .                              \tag{1}
```

In general let h be the largest divisor of t supported at the prime divisors of $2(p-1)$. Then $J_t\le J_h$.

There are no restrictions on dimension, simple factors, multiplicities, slopes or the field exponent f. The converse in the universal sense follows from [the extension-degree dichotomy](extension-degree-dichotomy.md), abbreviated [D]: for every fixed p and t with $\gcd(t,2(p-1))>1$ there are abelian-splitting-field examples with $J_1=1$ and $J_t$ unbounded. In fact it grows as the square root of dimension. Thus in the abelian setting there is **no intermediate regime** of bounded but sometimes strictly positive amplification. This conclusion concerns the worst case over varieties, not the behaviour of every individual variety.

The proof tightens the bound $\max(4,J_1)$ of [D], §1. A sum of two short differences realizes the missing phase. We need to ensure that it does not double a coordinate whose width budget is only one. The few obstructions come from the third roots of unity; non-supersingular and supersingular labels behave differently.

## 1. Phases and the width budget

Write $J=J_1$. By the [signed-count criterion](quadratic-extension-amplification.md), §1, take one coordinate for each nonreal conjugate pair and one for each real label. Orient each nonreal pair arbitrarily; denote the corresponding roots by $\alpha_i$, their multiplicities by $b_i$. Set

```math
\theta(z)=\prod_i(\alpha_i/\sqrt Q)^{z_i},\qquad
 L^{(t)}=\{z\in\mathbf Z^n:\sum_i z_i\ \text{even},\ \theta(z)^t=1\},
               \qquad L=L^{(1)} .
```

The width is $\max_i|z_i|/b_i$. The initial lattice L is generated within width J. Mapping the coordinates to those of the t-th powers, with sign at nonreal orientations and with multiplicities added at collisions, sends $L^{(t)}$ onto the new lattice without increasing width. We call this mapping aggregation. Thus it suffices to realize generators of

```math
\Phi=\theta(L^{(t)})\subseteq\mu_t
```

by vectors of width at most J **after aggregation**. Old vectors from L may freely be added before measuring this width.

Write $[x]$ for the signed unit coordinate of an actual root x. For a nonreal conjugate we have $[\bar x]=-[x]$. A difference $[x']-[x]$ has even total count and phase $x'/x$. If $(x')^t=x^t$, the difference has width at most one after aggregation: it vanishes there except possibly for twice a real coordinate, whose multiplicity is at least two.

Fix a prime power $l^a$ exactly dividing $|\Phi|$, where l is odd and $l\nmid p-1$. Here l has no connection with the cohomology prime. We will produce a vector whose phase has order $l^a$.

Choose a decomposition-group element b above p acting nontrivially on $\mu_l$. This is possible since $\mu_l\not\subset\mathbf Q_p$. We may work throughout in a larger finite abelian Galois field containing $\sqrt Q$, i, and the roots of unity needed below. All the original splitting and cyclotomic subfields are normal, so restrictions of their decomposition groups are onto. When $l=3$ choose b of two-power order. If $p=l=3$, choose it in inertia to invert all the relevant 3-power roots of unity and to fix all roots of unity of order prime to three; this uses total ramification of the 3-power cyclotomic field locally at three. Taking an odd power to remove any odd part of its order preserves these properties. For $l=5$ choose b acting by $-1$ modulo five, possible in every nontrivial subgroup of $\mathbf F_5^\times$.

For each root x define

```math
\rho_x=bx/x,\qquad D_x=[bx]-[x].
```

Every $\rho_x$ is a root of unity: abelianness implies that b fixes every prime above p, so all finite valuations vanish, and all archimedean moduli are one. If z has even total count,

```math
b\theta(z)/\theta(z)=\prod_i\rho_{\alpha_i}^{z_i}.           \tag{2}
```

Choosing z with phase of order $l^a$ shows that some $d_x=\operatorname{ord}\rho_x$ is divisible by $l^a$. We study **all** such orbits; one successful orbit suffices.

## 2. Non-supersingular labels

Take x with $l^a\mid d_x=d=l^e m,\ l\nmid m$, and assume $x/\sqrt Q$ is not a root of unity. Equivalently some slope differs from $1/2$, by the same unit argument. The abelian field $\mathbf Q(x)$ contains $\rho_x$ and hence $\mu_d$. In $G_x=\operatorname{Gal}(\mathbf Q(x)/\mathbf Q)$ denote complex conjugation by c and use b also for its restriction. We have $c\notin\langle b\rangle$, since powers of b preserve every slope and c takes slopes to their complements.

Write $\chi_d:G_x\to(\mathbf Z/d)^\times$ for the surjective cyclotomic action. For a suitable $\sigma\in G_x$ we want

```math
D_x+D_{\sigma x},\qquad
       \text{phase }\rho_x^{1+\chi_d(\sigma)}\text{ of order }l^a .         \tag{3}
```

The displayed vector has entries of absolute value at most one before aggregation unless

```math
\sigma=1,\ cb,\ cb^{-1}.                       \tag{4}
```

Indeed the orbit of x identifies with the group itself; a repeated pair contributes twice with the same sign only in these three cases. At $\sigma=b,b^{-1}$ the coincident endpoint cancels. Even in the exceptional cases the entries have modulus at most two, so we need only worry about $J=1$ and multiplicity one on this orbit.

Require $\chi_d(\sigma)=-1\bmod m$. At $l^e$, if $e>a$, take $-1+l^{e-a}$; its residue modulo l avoids all three bad images in (4), since b acts nontrivially there. If $e=a$ and $l\ge7$, take a nonzero residue modulo l avoiding

```math
-1,\quad1,\quad-\chi_l(b),\quad-\chi_l(b)^{-1},
```

and lift arbitrarily. For $l=5$ the choice of b makes the same avoidance possible. For $l=3,\ e=a\ge2$, b acts by $-1\bmod3^e$ since it has two-power order; take $4\bmod3^e$. These choices all give (3) and avoid (4).

It remains that $l=3,\ e=a=1$. If $m=1$, use $D_x$ itself. Otherwise the desired cyclotomic action is one modulo three and minus one modulo m.

* If $m=2$, then $d=6$, b acts by inversion on $\rho_x$, and $b^2=1$ in $G_x$. The desired lifts form $\ker\chi_6$; they avoid (4) unless that kernel is $\{1,cb\}$. Thus the only unresolved orbit has

```math
d=6,\qquad G_x=\langle b,c\rangle\simeq C_2^2 .        \tag{5}
```

* If $m>2$, the desired image is not one, so to have no good lift it must equal the image of $cb$ or $cb^{-1}$. This forces $\chi_m(b)=1$. On the third-root part b acts by inversion. Expanding $b^k x/x$ as the product of the first k conjugates of $\rho_x$, one sees it equals one exactly when k is even and $m\mid k$. Since b has two-power order, m is a power of two and b has order m. The kernel of $\chi_d$ contains $\langle b^2\rangle$ of order $m/2$. At most two lifts are bad, forcing $m=4$ and kernel of order two. This would give $G_x=C_4\times C_2$, with c generating the second factor, because $d=12$ and $\varphi(12)=4$. The real subfield would be cyclic quartic and contain $\sqrt3$ from $\mu_{12}$. This is impossible: inertia at three would have to map nontrivially to the quadratic quotient, hence have order four. But a tame abelian inertia group over $\mathbf Q_3$ has order dividing two, since Frobenius conjugates a tame inertia generator to its third power.

Orbit (5) cannot be an unresolved orbit at $p=3$. Its decomposition group in $G_x$ contains b and not c, hence equals $\langle b\rangle$. The quadratic field fixed by b splits at three. Since $bx/x$ has order six,

```math
x=\sqrt{-3}\,\zeta_3^j\,v
```

for some j and some v fixed by b, by comparing the quotient of the right side under b. Every 3-adic valuation of x, normalized by $v_3(3)=1$, is a half-integer but not an integer. With root multiplicity one and local degree two, the [Honda–Tate local condition](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) forces every slope to belong to $\{0,1/2,1\}$. Only $1/2$ is possible, a contradiction.

## 3. Supersingular labels

Now $x=\sqrt Q\,\eta$, with $\eta$ a root of unity of order $l^e m,\ l\nmid m$. Since b acts nontrivially modulo l and on $\sqrt Q$ by a sign, $v_l(d_x)=e$. Suppose again $e\ge a$.

In most cases a conjugate $x'$ has $x'/x$ of exact order $l^a$, so the difference already works by collision in §1. For $e>a$ act by $1+l^{e-a}$ on $\mu_{l^e}$, fixing $\mu_m$. This automorphism has odd order on the cyclotomic compositum, so it can also fix the quadratic radical $\sqrt Q$. For $e=a,\ l\ge5$, use a square unit nontrivial modulo l on the l-part and the identity on $\mu_m$; being a square again allows it to fix $\sqrt Q$.

Let $e=a,\ l=3$. Invert the 3-part, fixing $\mu_m$ and $\sqrt Q$. This works when f is even or $p\ne3$: in the latter case inertia at three fixes the quadratic radical. For $p=3,\ f$ odd, it also works when $4\nmid m$, since the cyclotomic field of conductor dividing $3^a m$ is then unramified at two and cannot contain $\sqrt3$. If $8\mid m$, combine inversion at three with the exponent $1+m/2\bmod m$. This fixes i and changes the sign of $\sqrt3$, but also changes the sign of the primitive m-part of $\eta$; the signs cancel in the quotient.

Thus assume

```math
p=l=3,\quad f\text{ odd},\quad e=a,\quad m=4s,\quad (s,6)=1 .
```

We may write

```math
x=\epsilon\,3^{(f-1)/2}\sqrt{-3}\,\tau\xi ,
```

where $\epsilon=\pm1$, $\tau$ has order $3^a$, and $\xi$ has order s. The inertia choice of b gives $\rho_x=-\tau^{-2}$. In particular $(bx)^t=-x^t$. Let $s'=s/\gcd(s,t)$.

If $s'>1$, choose $\sigma$ fixing $\mu_{3^a}$ and raising $\xi$ to a power v with $v\not\equiv\pm1\bmod s'$, possible since $\varphi(s')\ge4$. The two differences in (3) have product phase $\rho_x^2$ of order $3^a$. After aggregation the four labels are

```math
\pm A\xi^t,\quad \pm A\xi^{vt}
```

for a common purely imaginary A. They lie in four distinct conjugate pairs: $s'$ is odd, $\xi^t\ne1$, and $v\not\equiv\pm1\bmod s'$. Thus the width is at most one.

If $s'=1$, the vector $2D_x$ has phase of order $3^a$ and aggregates to a single entry of modulus four at the pair $\{\pm x^t\}$. Let M be the new multiplicity there. We have

```math
M\ge b_x\,3^{a-1}\varphi(s),                       \tag{6}
```

where $b_x$ is the old multiplicity. Indeed the independent choices of an exponent one modulo three on $\tau$ and an arbitrary unit exponent on $\xi$ give that many distinct old roots before counting $b_x$, with $\sqrt{-3}$ fixed and the same t-th power.

When $JM\ge4$ this vector works. When $JM=3$, some original width-J generator of L has nonzero aggregated entry at this pair, since a positive multiple of the coordinate of x lies in L. Subtract such a generator with matching sign. The entry of modulus four decreases to at most three and all other coordinates remain within budget. The phase does not change.

The only remaining possibility is $JM\le2$. By (6) this forces $a=1,\ s=1$, so the normalized order is twelve. The possible roots form two conjugate pairs, the orbits of

```math
\pm3^{(f-1)/2}\sqrt{-3}\,\zeta_3 .              \tag{7}
```

If both pairs occur, take actual labels from opposite pairs differing just by changing $\zeta_3$ to its inverse while keeping the prefactor, including its sign, fixed. Their quotient has order three and the difference works by collision. Thus only a single pair in (7) can remain unresolved.

## 4. The old generation hypothesis excludes the last exceptions

If no construction so far works for the chosen prime power, then $l^a=3$. By (2) at least one orbit has $3\mid d_x$, and every such orbit must be unresolved.

At $p\ne3$, the only unresolved orbits are (5), with $J=1$ and old multiplicity one. If there are two, take one difference $D_x$ from each with signs chosen to give the same primitive sixth root. Their phase product has order three and width at most one before aggregation. If there is only one, orient the two pairs there by $x,bx$. Their quotients under b are inverses. Since all other quotients have order prime to three, (2) applied to any old relation forces

```math
z_x-z_{bx}\equiv0\bmod3 .
```

Every original width-one generator must therefore have $z_x=z_{bx}$. But $6D_x\in L$ does not have this equality. This is impossible.

At $p=3$, only one pair (7) can be unresolved. Again (2) shows its original entry must be divisible by three on every vector of L. Yet $Jb_x\le JM\le2$, so every width-J generator has entry zero there. This contradicts the inclusion in L of a nonzero multiple of that coordinate.

Thus each prime-power part of $\Phi$ is generated within the required post-aggregation budget. This proves (1). Finally the splitting field after extension of degree h is a subfield of the original abelian field and is still abelian. Apply (1) over that new base with degree $t/h$ to get $J_t\le J_h$.
