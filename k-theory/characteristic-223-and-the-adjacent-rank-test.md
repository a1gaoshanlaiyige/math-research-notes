# Characteristic 223 and the adjacent rank test

> **导读。** 特征 $223$ 时，单张有限平坦推前的最小厚度是 $50$ 还是 $51$？本文把 $50$ 所需的特殊纤维收紧到一类很窄的局部代数。它必须有一个末次为 $23$ 的不可分解块，另有孤立的平方零方向；而且第 $24$ 次幂关系必须在一阶变形中打到孤立方向。秩至少 $152$；若重复停步不含可逆作用，秩至少 $977$。这给出了许多类上的排除结论，并未构造满足条件的推前。研究稿，未经同行评议。

## 1. A thin strip, including the first case

Consider the first Frobenius test on smooth commutative formal groups over a finite field of prime characteristic $p$. Keep all pullbacks on radical-valued points of finite commutative algebras, and add one finite flat transfer. Both radicals have $D$-th power zero. Invisibility means that no new condition is imposed on tangent maps. For formal Jacobians the transfer is ordinary finite flat pushforward on relative $K_0$. Put

```math
 p\ge211,\qquad W=\lceil\sqrt{12p}\rceil,\qquad
 D=W-2,\qquad \Delta=W^2-12p<36.
```

The unrestricted threshold is $D$ or $D+1$. We ask what a non-invisible transfer at $D$ would require.

**Theorem.** If such a transfer exists, then
```math
       p=(a+1)H-2,\qquad H+3(a+1)=W,\qquad H\text{ odd}.        \tag{1}
```
After splitting the residue fields and choosing any decomposition of the radical of each geometric local special fibre into indecomposable ideals, we can find a local component and a single summand $V$ on it with the following properties. Write $B_0$ for that special algebra with radical $\mathfrak b$, $S=\operatorname{ann}_{B_0}\mathfrak b$, and
```math
    d=\max\{j:V^j\ne0\},\quad S_V=S\cap V,\qquad
    O=S/(S\cap\mathfrak b^2).
```
Then $d=H-2$, $\mathfrak b^{d+1}=0$ and $O\ne0$. For a generic $x\in V$, a type II deformation as in §3 has
```math
          \epsilon^{-1}\hat x^{d+1}\ne0\quad\text{in }O,          \tag{2}
```
where $\hat x$ is the corresponding lift. In particular, in a minimal polynomial presentation of $k\oplus V$ with relation ideal $J$ and variable ideal $\mathfrak m$, the class of $f^{d+1}$ in $J/\mathfrak m J$ is nonzero for a lift $f$ of $x$.

For $2\le j\le H-2$ put
```math
       h_j=\dim_k\operatorname{im}\big(S_V\cap x^{j-1}V
                       \longrightarrow V^j/V^{j+1}\big),
       \qquad w_j=\min(h_j,h_{H-j}).
```
Set $b=1$ if some linear combination of the repeated evaluations of §4 acts invertibly on $x^{d-1}V$, and $b=a-1$ otherwise. Then
```math
 w_2=w_{H-2}\ge1,\qquad
             w_{j-1}+w_j\ge b\quad(3\le j\le H-2).                \tag{3}
```
In the first case the exact-pair conclusion of [R, §4] below holds. In either case the rank, i.e. the rank of the corresponding finite free algebra, is at least
```math
              2+H\left\lceil\frac{(H-3)b}{4}\right\rceil .         \tag{4}
```
The inequalities apply to one component, not to the union of spectra of different components.

**At $p=223$.** Here $W=52,\ D=50,\ \Delta=28$. Equation (1) gives $a=8,\ H=25$. Thus $d=23$ and the minimal relation in (2) has degree 24. The numbers in (4) are $152$ and $977$. For example, at thickness 50 every transfer whose geometric local special fibres have socle in the radical square (apart from fields) is invisible, regardless of rank. So is every transfer of rank less than $152$. This last test is a necessary rank bound at thickness 50, not an assertion of sufficiency at rank 152.

## 2. Removing the large-prime hypothesis for the special fibre

We use the following earlier calculations. We specify the size conditions since some of the cited statements use larger primes.

* [D: Two consecutive candidate thicknesses](two-consecutive-candidate-thicknesses.md), §§1–4.
* [G: Jordan gaps and the first nonzero Witt trace](jordan-gaps-and-the-first-nonzero-witt-trace.md), §§3 and 8.
* [S: Enlarging the switch](enlarging-the-switch-a-socle-test-at-the-midpoint.md), §§2–4.
* [A: One radical summand](one-radical-summand-and-the-short-transfer-obstruction.md), §§3–4.
* [C: A necessary resonance](a-necessary-resonance-for-the-shortest-level-transfer.md), §§2 and 4.
* [R: Long stationary runs](long-stationary-runs-or-an-exact-pair-of-zero-divisors.md), §§2–6.
* [P: Opposite parity](opposite-parity-at-the-four-step-transfer-cut.md), §§2–5.
* [F: Two flags kill the four-step flow](two-flags-kill-the-four-step-flow.md), §§2–6.
* [I: The isolated return](the-isolated-return-at-a-four-step-cut.md), §§2–5.

First the **whole** geometric local special fibre carrying the witness cannot be monogenic. This uses the pair straightening of [D, §4], with the last cubic correction of [G, §8]. We give the details of the numerical extension. Write $h$ for its length. In a companion relation $X^h=\sum_{i=1}^h q_i X^{h-i}$, $q_i\in\mathfrak n=\operatorname{rad} A$, the Witt trace has step weight $p$, assigning $i$ to $q_i$. For a monomial of ordinary degree $l$, $2\le l\le D-h$, put
```math
   H_0=W-l,\qquad g=\min(h,H_0-h-1),\qquad G=\max(h,H_0-h).
```
Modulo terms of higher ordinary degree, [D, (5)] leaves indices at most $g$, any two above $G/2$ differing by at least two. Thus $lH_0\ge2p$ is necessary. With $\rho=g-G/2>0$, the total weight is at most
```math
 lG/2+\sum_{j\ge0}(\rho-2j)_+
    \le lH_0/3-\rho(l/3-1-H_0/16).                             \tag{5}
```
If $lH_0<3p$, we have $l/H_0>0.26$: use
$lH_0/(l+H_0)^2\ge 2p/(12p+35)$.
For $H_0\ge42$ this gives $l\ge3+3H_0/16$; for $H_0\le41$ use $l\ge\lceil422/H_0\rceil$. This suffices for (5), and $\rho\le0$ gives $g\le H_0/3$ directly.

Otherwise
```math
 0\le lH_0-3p\le8,\qquad |l-H_0|\le5,\qquad l\ge23 .
```
For $\rho\ge1$ the saving in (5) exceeds $8/3$; for $\rho=1/2$ use the exact sum $1/2$ in the first expression, saving at least $(l/3-1)/2>8/3$. For $\rho\le0$ we need $g=H_0/3$, since $l>8$. Then $h=g$: the other possible value $h=H_0-g-1$ would give $G<2g$. Now $lg\le p+2$. At least three factors of index $g$ occur, since $l\ge23$. The coefficient at $X^1$ in $X^{3g+1}$ starts with $q_g^3$, with coefficient 1. Indeed it has weight $3g$ and three successive reductions give precisely that term. Multiplying by the $l-3$ outside factors gives zero since $3g+1+l-3=D$. This again removes the monomial modulo higher degree. Descending induction proves the claim.

## 3. Checking the four-step argument at these parameters

By [D, §§2–3] and the additivity proof of [A, §3], take a split local component and a witness for the first Witt trace supported, after reduction, on a single indecomposable summand $V$. The chosen lift $\hat x$ has generic reduction $x\in V$ with $x^d\ne0$: here $d<D<p$. We do **not** use [A, §2] for a block with a monogenic active summand; that separate estimate was used for a different conclusion. The full special algebra is nonmonogenic by §2 above, so the rectangular switch and its enlargement in [S, §2] apply. Write $d_*=\max\{i:\mathfrak b^i\ne0\}$. The walk bound $p\le(d+1)(D-d-1)$ gives $d\ge3$. The switched matrix $Y$ has maximum special length $d$,
```math
    \mathfrak n^{D-d_*}=0,\qquad
          \mathfrak n^u Y^v=0\quad(u+v\ge D-1).
```
Use the moving order argument of [S, §4], [R, §6]. All formal lengths are kept, and the stopping order $l$ has
```math
 H=D-l+1\ge d_*+2,\qquad
 p=aH+c,\quad 0<c<H,\qquad l=3a+1+[2c>H].
```
In particular $H\ge6$ (the walk bound actually gives $d\ge4$). The case $2c<H$ would imply $12p\le(W-1/2)^2$, impossible since $W\ge51$ and $\Delta<36$. Hence
```math
 n=a+1,\quad H+3n=W,\quad
 r=nH-p,\quad 12r=\Delta-(W-6n)^2 .
```
Thus $r=1,2$, $H\ge23,\ a\ge7,\ H\ge6r+2,\ a>2r-2,\ l=3a+2<p-1$. The adjacent factorization for $r=1$ in [G, §8] gives zero flow. We must have (1); its height is odd since $p+2$ is odd. As in [S, §4] the uppermost crossing forces $d\ge H-2r$.

Here are the remaining range checks for [P], [F], [I]; the checks concern their proofs, not a formal application of large-prime statements. The two orders of infinitesimal directions are those of [C, §2]: with $Z$ a block of $Y^{H-1}$, use its entries against $\mathfrak n^{l-3}$; with a stationary cubic $U_i$ as in §4 below, use its entries against $\mathfrak n^{l-4}$. Evaluation by linear functionals gives augmented dual-number deformations in which the $(H+1)$-st, respectively $H$-th, radical powers vanish. Those arguments only count $D=H+l-1$ powers. The cap and crossing computations require $H\ge12,\ l\ge9,\ a>2$. If $d<H-2$, the exact-pair case in [R, §§3–4] is ruled out by [P, §§2–5]: the indices $3\le q\le H-3$ include both endpoints, and $H$ is odd. For the nilpotent case the two central pairs in [F, §§2–5] use only lengths between $(H-3)/2$ and $(H+3)/2$, strictly between 2 and $H-4$; the vanishing in [F, (9)] then has exponent 1. The ensuing zero crossing is impossible. This proves $d=H-2$. In particular $d=d_*$.

At equality, the isolated return formula [I, (7)] and the first part of [F, §4] give (2). Explicitly, a repeated evaluation kills the common kernel of the maps
```math
  x^{d-1}v\longmapsto
      \epsilon^{-1}\hat x^d\tilde v \bmod S\cap\mathfrak b^2
```
on $x^{d-1}V$. If they all kill $x^d$, no repeated evaluation can be a unit, and every repeated evaluation kills $x^d$. Now [F, (9)] holds with exponent 2, and [F, §§5–6] require just $a\ge2\cdot2+1,\ a<p$. The argument does not use the separate large-prime scalar estimate for algebras without isolated directions. The relation-space assertion follows as in [I, §5]: in the augmented deformation, $J$ lands in $\epsilon\mathfrak b$ and $\mathfrak m J$ in $\epsilon\mathfrak b^2$. We shall also use that some repeated evaluation acts nontrivially on $x^d$; otherwise the same exponent-2 argument applies.

## 4. Two adjacent lengths instead of four

In the last-vector gauge of [S], write $q_{ij}$ for a jump from a length-$j$ top to a length-$i$ bottom. Put
```math
    Z_{ij}=(Y^{H-1})_{\mathrm{top}\ i,\mathrm{bottom}\ j},\qquad
    U_i=-\sum_{s<H-i}q_{is}Z_{si}.
```
The repeated tuples are linear combinations of the simultaneous evaluations
```math
  \big(\lambda(mU_i)\big)_{2\le i\le H-2},\qquad
  m=m_0\beta,\quad m_0\in\mathfrak n^{l-6},\quad
  \beta\text{ an entry of a stationary }U_j\ (j\ge2),             \tag{6}
```
with $k$-linear $\lambda:A\to k$. In this notation the type II directions of (2) are the span of the restrictions to $\mathfrak n$ of $\lambda(n\beta\,\cdot)$, $n\in\mathfrak n^{l-4}$.

By [R, (7)–(10)] a tuple acts on the degree-$i$ spaces in the definition of $h_i$ by one element of the local endomorphism algebra of $V$. It factors through those spaces on the input side. The action on the degree-$d$ space $x^{d-1}V$ detects units since that space is nonzero. A unit requires a unit among the individual pairs in the expansion [R, (10)], so [R, §4] applies. In either case the nonzero action on $x^d$ proved in §3 implies $w_2\ge1$, by the factorization through the opposite degree in [R, (9)].

We need the following run rule. In a surviving product of stationary slots, with at least two such slots in total, a nonempty consecutive run of length $k_0$ at $i$ requires
```math
  w_i\ge1\quad\text{and, if all repeated tuples are nonunits,}\quad
  w_i\ge k_0.                                                     \tag{7}
```
Indeed contract the full expression against a functional detecting a nonzero value. Keep the stationary factors as separate matrix slots. In each slot, fixing every other entry gives a slice of (6), since another stationary slot remains and the orders of the other factors besides these two add to at least $l-6$. Hence we have a tensor of tuples from that space. In a nonzero simple-tensor contraction the run is a nonzero product of $k_0$ evaluated operators. A single factor requires both spaces by [R, (9)]. In the nonunit case, a product of $k_0-1$ radical operators acts nontrivially on the degree-$i$ space because the last operator factors through it. Thus $h_i\ge k_0$. If any individual pair in [R, (8)] is invertible, symmetry gives $h_{H-i}=h_i$ even though all repeated tuples are nonunits. Otherwise expand the run into alternating jumps as in [R, §5]. Deleting the first and last jumps now gives $k_0-1$ radical actions in the opposite degree with nonzero product there, since the last jump kills the projection kernel. This proves (7).

For each crossing at $q,q+1$, $3\le q\le H-3$, we claim that one can use **only** the following two patterns of stationary slots:
* $a$ consecutive slots at $q-1$ or $q$;
* two runs, at $q-1$ and $q$, totaling $a-1$ slots, separated by one pure step. Either run may be empty.

Indeed use [P, §5] and the last crossing count of [F, §6], **before** applying any special vanishing for offsets. With the two outside counts $(u,v),(u',v')$, $v,v'\ge1$, put
```math
             P=u+v',\qquad Q'=v+u',\qquad 1\le P,Q'\le2 .
```
The first outside path as read in that calculation starts at $i$, moves by $v-u$ and the two outside paths together end at $i-P+Q'$. No crossing is possible except from $i=q-1,q$. If $P=Q'=1$, the unique factorization dies by the adjacent kernel. If $P=1,Q'=2$, at $i=q$ both factorizations cross and cancel; at $i=q-1$ the remaining path of triples goes by a single step between the two indicated vertices. If $P=2,Q'=1$ only $i=q$ crosses, again with a single step left. When $P=Q'=2$ there is no step left, and all triples are stationary at $i$. These counts work up to the indicated endpoints: the adjacent product used for cancellation at $i=q$ has $P<i,\ Q'<H-i$; no cancellation with $P=2$ is needed at $i=2$.

For precision about (7), one may impose the vanishing of each **full** offending cyclic contraction in the moving argument, not of individual matrix entries. In the two patterns just listed there are two outside letters and $a$ cubic factors, at most one of the latter nonstationary. The actual lift uses $U_i$ and the pure-step expressions of [C, §4]. These have order at least three and include a full $Y^{H-1}$ block in every term. Thus the lift has order at least $l$, step weight $p$, and vanishes also on every later shorter slice. Cap replacement is simultaneous on disjoint triples in the adjacent-kernel tensor. If every pattern failed (7), all the lifted contractions would vanish and the crossing would be zero, as in [F, §6]. This is impossible. Therefore $w_{q-1}+w_q\ge b$; reflection includes the last pair and proves (3).

There are $H-3$ indices, an even number. Pair consecutive indices starting at 2. Their total weight is at least $(H-3)b/2$ and is even by reflection. The socle chains are independent as in [R, §6]: choose independent images in each radical grade and take preimages under $x^{j-1}$. In a relation among chain vectors apply the largest remaining number of shifts and use independence of the endpoint vectors, then repeat. Hence
```math
        \dim V\ \ge\ \sum_j j h_j\ \ge\ \sum_j j w_j
                    =\frac H2\sum_j w_j .
```
Finally there is a unit vector and at least one isolated direction outside $V$ by (2). This proves (4). $\square$
