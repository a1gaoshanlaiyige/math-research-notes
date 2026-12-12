# All odd and even source thresholds above the dimension
## A Gaussian projection in characteristic eleven modulo sixty

> **导读**　特征模 60 余 11 时，维数以上的取值需要分奇偶讨论：偶数由二次特征给出，奇数来自四阶循环作用的高斯整数投影。两条数列在各自区间内都不缺项，遇到扩域时保留条件不同。本文为研究稿，未经同行评议。

For an abelian variety $X/\mathbf F_Q$ of dimension g and characteristic p, use the arithmetic source power J of [An interval with gaps](upper-spectrum-and-stability.md), abbreviated [S]. Thus we count initial self-powers generating the rational $\ell$-adic Tate classes on all powers by linear combinations, cup products and homomorphism pullbacks and pushforwards over the base field. We assume $\ell\ne p$ and abelian Frobenius splitting field, with no restriction on the number of simple factors.

This paper concerns $p\equiv11\bmod60$. These are exactly the characteristics in which neither $\mathbf Q(i)$ nor $\mathbf Q(\sqrt{-3})$ splits at p but $\mathbf Q(\zeta_5)$ does. The Gaussian integers below describe the **action of a four-cycle**; they are not being used as a subfield of the fifth cyclotomic field.

**Theorem.** Let $T=\max(6,g)$ and let $D_0$ be the largest odd integer at most $(g-2)/2$. In exact dimension g the possible values $J>T$ are exactly

```math
\begin{array}{ll}
 \text{all even integers} & T<J\le2(g-3),\\
 \text{all odd integers}  & T<J\le3D_0-2 .
 \end{array}                                                               \tag{1}
```

Both lines allow principally polarized products. Every value in this range is forced by a unique pair of orbits carrying either a quadratic or a quartic projection. The tests in §§1–4 distinguish the cases. Under a field extension of degree t:
* a quadratic value above T stays unchanged if t is odd and drops to at most T otherwise;
* a quartic value above T stays unchanged if $\gcd(t,10)=1$ and drops to at most T otherwise;
* a threshold at most T never rises above T.

For example, at $p=11,\ g=100$, one obtains the even values from 102 to 194 and the odd values from 101 to 145. Every odd value above the dimension must come from the quartic case. Combined with [The exceptional residue class modulo sixty](optimal-characteristic-slopes.md), abbreviated [C], this completes the interval above $\max(g,C_p)$ whenever $w(p)=2$.

## 1. The only large edges

We use [S], §1, and [C], §§1–3. With a signed coordinate on each conjugate root pair, let $\mathcal V$ be the even integral valuation kernel and $L=\{v\in\mathcal V:\theta(v)=1\}$, where

```math
\theta(v)=\prod_\lambda
                          (\alpha_\lambda/\sqrt Q)^{v_\lambda}.
```

The width is the maximum absolute signed coordinate divided by its root multiplicity. By the [signed-count criterion](mixed-abelian-characteristic.md), the source power is the least positive integer bounding the widths of generators of L. For field extensions work first with intermediate lattices $L\subseteq L'\subseteq\mathcal V$ as in [S], (10).

The internal and pair families of [C] rationally span, with normalized row budget $2g$, apart from isolated clusters with budget twelve and a possible excess two on a pure two-dimensional quadratic orbit. Recall why this excess is harmless: remove isolated pure quadratic clusters first. A remaining pure quadratic orbit has a nonpure neighbour, saving at least four against the row budget, or a removed incident edge saving at least two.

Every individual vector has width at most T except possibly on the following edges:
* a quadratic edge of [S], with cost at most $2|A_j^\chi|$ on the opposite orbit;
* an edge whose full shared quotient is the cyclic group $U$ of the field $\mathbf Q(\zeta_5)$, with phase of order five.

We use the latter edge family of [C], §1, **before** the optional saturated-pair replacement there. Its row cost on i is at most $2g_j$, irrespective of saturation. Let S denote a lift of $\zeta_5\mapsto\zeta_5^2$. On the quotient write the elements in order $0,1,2,3$, with 2 acting by complex conjugation. For any orbit k on which a faithful character of U is active, put $D_k=g_k/2$. This is an integer since its orbit has size divisible by four. Write

```math
\begin{split}
 A_k&=A_{k,0}+i A_{k,1},\qquad
 A_{k,r}=b_k\sum_{\rho_k(v)=r} F_k(v),\\
 P_k(x)&=\sum_{\rho_k(v)=0} x_k(v)+i\sum_{\rho_k(v)=1} x_k(v),\\
 \Psi(A)&=\|(2-i)A\|_\infty,\qquad
          \|a+ib\|_\infty=\max(|a|,|b|).
 \end{split}                                                               \tag{2}
```

Here $\rho_k$ is projection to U, $b_k$ is root multiplicity, and $F_k(v)$ denotes twice the slope of the translate by $-v$, minus one. Each $A_{k,r}$ is integral with absolute value at most $D_k$ and congruent to it modulo two. The signed sums $P_k$ are $\mathbf Z[i]$-valued; S multiplies them by i. Changing representative acts by a quarter-turn. The Fourier equation of the two faithful characters, written as one Gaussian equation, is

```math
\sum_k A_k P_k(x)/D_k=0.                      \tag{3}
```

Indeed evaluation of antisymmetric convolution at the character sending the generator to i uses twice the oriented sum in (2) on each input; the normalizing cardinality of the orbit is $4D_k/b_k$. A global common factor is immaterial. The omitted orbits have zero coefficient.

The corrected moves on an edge as in the second bullet are $Z=(2I-S)z,\ SZ$, where z is [S], (5). Their individual cost on i is $\Psi(A_j)$. A possible large edge therefore requires either $2|A_j^\chi|>T$ or $\Psi(A_j)>T$. **Only one of these large projections can occur.** The quadratic uniqueness is [S], §2. The quartic field is fixed, and $\Psi(A_j)\le3D_j$ forces $g_j>2g/3$. These size conditions require any simultaneous quadratic and quartic candidate to be on the same orbit. On such an orbit an odd quadratic character $\chi$ does not factor through U, which has only a real quadratic subfield. The signs of $\chi$ balance on each U-fibre. Thus

```math
|A_j^\chi|+|A_{j,0}|+|A_{j,1}|\le g_j.
```

In fact on either positive fibre the sum of the absolute ordinary and $\chi$-weighted sums is at most the fibre mass, by balancing. Since $\Psi(A_j)\le D_j+|A_{j,0}|+|A_{j,1}|$, a large quartic projection forces $|A_j^\chi|<g/2$.

If there is no large projection, rounding suffices. With a large quadratic projection, every other edge fits individually, and the proof of [S], §§2, 4–5, with the refined row bookkeeping of [C], §3, applies directly with $T=\max(g,6)$. This gives just the even branch $2|A_j^\chi|\le2(g-3)$ and its extension rule.

## 2. Concentrating a quartic projection

Suppose now $\Psi(A_j)>T$. If another orbit shares the faithful quartic pair with j together with any additional active frequency, keep that edge and discard all j-edges sharing just the quartic pair. At the two quartic frequencies the other vertices form a clique still attached to j, and no other frequency loses an edge. Thus we can round through T. The same conclusion holds if no neighbour shares the quartic pair.

Otherwise write B for the nonempty set of neighbours sharing the quartic pair. The full shared quotient of each of their edges to j is precisely U. Delete all these edges. The remaining family spans

```math
W_0=\mathcal V_{\mathbf Q}\cap\ker P_j ,
```

since at the quartic frequencies it isolates j and leaves all other vertices connected. As in [S], §4, its basis obtained by extraction has normalized row totals at most $2(g-g_j)$ on every $k\in B$, and at most $2(g-\sum_{k\in B}g_k)$ on j. No exceptional two-dimensional **quadratic** orbit can occur at these endpoints. Elsewhere the usual rounding bounds apply. In particular $L'\cap W_0$ is generated through T.

For each such edge write $z_k$ for (5) of [S], with ordered endpoints k,j. Its phase order divides five. Indeed the half-difference $v_k=(I-S)z_k/2$ is even integral by [S], §3; also $z_k=(I+S)v_k$, and $\theta(v_k)\in\mu_{10}$. Hence $\theta(z_k)$ is a square in that group. Set

```math
Z_k=(2I-S)z_k,\qquad P_j(Z_k)=-(2-i)D_j A_k .                       \tag{4}
```

Both $Z_k,SZ_k$ belong to L even in the trivial-phase case.

For the rest of the argument take $L'$ stable under Galois, as is true for L and the lattices used for extensions. The image $P_j(L')$ is a nonzero ideal of $\mathbf Z[i]$, hence principal. Suppose for some k that (4) does not generate this ideal. Divide (4) by a Gaussian nonunit $\lambda$ to obtain a generator. In the rational lift $\lambda^{-1}Z_k$ we interpret $a+bi$ as $aI+bS$ on the pair span. The cost on k is at most $2D_j=g_j$. Indeed, for $|\lambda|^2=2$ this follows, up to a unit, from

```math
\frac{2-i}{1+i}=\frac{1-3i}{2}
```

and the sum of absolute real and imaginary parts. Otherwise $|\lambda|\ge2$, and the Euclidean bound is $\sqrt{10}D_j/2$. The cost on j is at most $g_k$ by the same calculation.

Subtract this rational lift from an actual integral lift in $L'$ and round the difference on $W_0$. The missing-edge budgets bound the adjusted lift by T, and so is its S-translate. The two lifts generate the projection over the integers.

Now suppose that every (4) generates the full image and B has at least two members. Rotate the two corresponding vectors by Gaussian units to have identical projections and use their average as rational lift. Their contributions on the small endpoints are at most $3D_j/2$ each, and on j at most $3(D_k+D_{k'})/2$. These fit the missing-edge budgets after rounding. Thus again T suffices.

## 3. The Gaussian test and the upper endpoint

There remains precisely one neighbour k with only the quartic pair shared. Write $z=z_k,\ v=(I-S)z/2,\ Z=Z_k$. In this case the exact criterion for a threshold above T is

```math
P_j(L)=P_j(Z)\,\mathbf Z[i].                       \tag{5}
```

Necessity follows from §2. If (5) holds, any vector with nonzero projection has $P_j(x)=\lambda P_j(Z)$ for a nonzero Gaussian integer $\lambda$. By the two-term equation (3),

```math
P_k(x)=\lambda(2-i)D_k A_j.
```

Consequently its width is at least $\|\lambda(2-i)A_j\|_\infty$, by averaging separately on the real and imaginary fibres of k. For Gaussian units this is $\Psi(A_j)$, and for nonunits it is at least as large by comparison of the Euclidean norm with the maximum norm. The pair $Z,SZ$ attains $\Psi(A_j)$: on the other side $3D_k<g$ since $g_j>2g/3$. Together with the kernel generators this proves

```math
J=\Psi(A_j).                              \tag{6}
```

For a phase-based version of (5), put $R=\theta(\mathcal V\cap\ker P_j)$ and $\Gamma=\theta(\mathcal V)$. The same argument as [S], (9), raises to $|R|$ to embed $\Gamma/R$ in $\mu_{10}$: the kernel defining U fixes $P_j$, so acts trivially on the quotient. Hence

```math
[P_j(\mathcal V):P_j(L)]\le10 .
```

But $P_j(Z)=(3+i)P_j(v)$, and the Gaussian norm of $3+i$ is ten. It follows that (5) is equivalent to

```math
P_j(\mathcal V)=P_j(v)\mathbf Z[i],\qquad
              \operatorname{ord}\theta(v)=10,\qquad \gcd(|R|,10)=1.          \tag{7}
```

In fact (5) forces equality of the two index bounds, and $P_j(v),P_j(Sv)$ generate $P_j(\mathcal V)$. Their phases are related by the seventh power on $\mu_{10}$, so already the phase of v must generate an order-ten quotient. Conversely (7) gives index ten, proving (5).

Both entries of $A_j$ have parity $D_j$. Thus an odd value in (6) requires $D_j$ odd. It cannot exceed $3D_j-2$ unless both entries are saturated. This latter case is impossible under (7). Indeed saturation means the valuation columns on j come in two signed repetition classes, and the Fourier function on j is inflated from the common quotient. Here is a direct projection check. Choose any oriented label from each of the two fibres of j. The j part of z has the same signed sum on each fibre as a vector supported on these two labels with coefficients given by $P_j(z)=-D_j A_k$. Instead use coefficients $-A_k$ on j and divide the k part of z by $D_j$, integrally since $A_j$ has entries $\pm D_j$. This new vector is in the valuation kernel, as the j contribution sees only the two sums. It is even: the two new j entries have equal parity, and the k entries have two fibres of mass $D_k$ with unit signs. The resulting projection is $-A_k$, whereas $P_j(v)=-D_j A_k/(1+i)$. Their ratio has modulus $\sqrt2/D_j<1$ since the large projection forces $D_j\ge3$. This contradicts (7).

It follows for odd values that $J\le3D_0-2$. For even values on this branch, $3D_j-2\le2(g-3)$ since $g\ge2D_j+2$. This proves the upper bounds in (1).

## 4. Base extension

Before merging equal labels use

```math
L_t^*=\{x\in\mathcal V:\theta(x)^t=1\}.
```

It contains L, is Galois-stable, and maps onto the true lattice after aggregation, without increasing normalized width; see [S], §5. If the old test failed, the arguments of §§1–2 cannot produce a new high value from this enlargement: (5) for $L_t^*$ forces (5) for L, since Z already belongs to L.

When (7) holds, the index of $P_j(L_t^*)$ in $P_j(\mathcal V)$ is $10/\gcd(10,t)$. In fact the phase group on the projection, after taking the quotient by R, has order ten, generated by $\theta(v)$ of order prime to $|R|$. Raising to t gives the stated index. Thus when $\gcd(10,t)>1$ the division argument in §2 applies, yielding $J_t\le T$.

For $\gcd(10,t)=1$ the large projection persists, and it remains to check that (6) is still a lower bound after aggregation. Coalescence up to conjugation requires equal valuation columns up to sign, hence equal active character sets. No third orbit shares the quartic pair. If a k-label and a j-label merged up to sign, their difference or sum would give an even valuation relation with j-projection a Gaussian unit, impossible since $|P_j(v)|=D_j|A_k|/\sqrt2>1$ in (7). Within one of the two orbits equality of valuation columns up to sign requires the same quartic phase up to that sign, by the nonvanishing of the faithful coefficient. Hence $P_k,P_j$ descend unchanged through the aggregation, and so does the lower bound by averaging. This proves the claimed extension rule.

## 5. Hitting every odd value

The even values follow from the quadratic constructions and exact-dimension padding of [S], §7. For an odd integer $J_0$ in (1), let D be the least positive odd integer strictly above $J_0/3$. Then

```math
D\le D_0,\qquad 2D+2\le g,\qquad r=(3D-J_0)/2\in\{1,2,3\}.
```

In particular $3D-2\ge J_0>g\ge2D+2$, so $D\ge5$. The following three small choices avoid all coprimality losses:

```math
\begin{array}{c|ccc}
 r&1&2&3\\ \hline
 (u,v)&(0,1)&(0,2)&(1,1).
 \end{array}
```

Here v is simply an integer parameter. Use the field and notation of [C], §4: $K=\mathbf Q(\zeta)$, $\zeta$ primitive of order five, $S\zeta=\zeta^2$, $\gamma$ generating a prime of norm p, $\Pi=\gamma S\gamma,\ Q=p^D$. Take

```math
\alpha=\zeta\Pi^D,\qquad
      \beta=-\zeta\Pi^D
             (\bar\gamma/\gamma)^u
             (\overline{S\gamma}/S\gamma)^v .
```

These are integral Weil numbers of slopes

```math
(1,1,0,0),\qquad(1-u/D,1-v/D,u/D,v/D).
```

Both patterns have trivial stabilizer and are not translates, also after any positive power. Since p splits completely and $D$ is odd, the [local-degree formula](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) gives multiplicities one and D respectively. Both factors are geometrically simple and have principally polarized representatives over the field by [Howe's criterion](https://arxiv.org/pdf/2001.05111#page=2), exactly as in [C], §4.

Use the labels $\alpha,S\alpha;\beta,S\beta$. A rational basis of the valuation kernel is

```math
b=(D-u-v,u-v;-D,0),\qquad Sb .
```

Indeed $\Pi\bar\gamma/\gamma=S\Pi$ and $\Pi\overline{S\gamma}/S\gamma=\overline{S\Pi}$; the first orbit has independent valuation columns. Both relations are even. They span the integral kernel as well: in $xb+ySb$ the last two coordinates require $Dx,Dy$ integral, while the determinant of the first two is

```math
(D-u-v)^2+(u-v)^2\equiv2(u^2+v^2)\pmod D,
```

which is a unit modulo D for every entry of our table. Direct substitution gives

```math
\theta(b)=-\zeta^{u-3v},\qquad
                  \theta(Sb)=\theta(b)^7 .
```

These phases have order ten. Thus the exact relation lattice in the variable $x+iy$ is again $(3+i)\mathbf Z[i]$.

For its two unit-related generators the maximum of the first two absolute coordinates equals

```math
\max\{|3D-4u-2v|,\ |D+2u-4v|\}=3D-2r=J_0 .
```

The normalized last two coordinates contribute at most three. Any nonzero nonunit multiple cannot have smaller first-pair maximum, by the Euclidean argument in §3. Hence this product has threshold exactly $J_0$. For the remaining $g-(2D+2)$ dimensions use copies of an ordinary elliptic curve of trace one over $\mathbf F_p$, extended to $\mathbf F_Q$. Its quadratic character is independent since the only quadratic subfield of the original cyclic quartic field is real. Its total signed count must vanish. This proves (1), including the principal polarization assertion. ∎
