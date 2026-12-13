# Three isolated directions force a single longest chain

> **导读。** 在特征 223 的厚度 50 候选上，若特殊纤维恰有三个孤立方向，则活跃部分的最长链恰有一条，切向代数的嵌入维数至多二。证明先从同一条流抽出足够高的标量幂，再比较两种相反的过滤移动：低次关系不够多时，降层乘子的反向算子在极大理想方向上反而走得很快。这些仍是必要条件，未判定该厚度是否可达。研究稿，未经同行评议。

## 1. The remaining small branch

Use the first Frobenius test of [D: Two adjacent cuts](two-adjacent-cuts-and-the-last-joint-packet.md), §1, on radical-valued points of smooth commutative formal groups over a finite field. All pullbacks and one genuine finite flat transfer are tested, with zero $D$-th powers of the radicals. Non-invisibility means a new condition on tangent maps. For formal Jacobians this is the relative $K_0$ pushforward test.

Take $p=223,\ D=50$, and a split local component carrying a nonzero crossing, over the algebraic closure $k$. By [D] the parameters are
```math
             H=25,\quad q=12,\quad d=23,\quad a=8,\quad l=26.
```
Use the notation of [D, §1]. In the local geometric special fibre $B_0$ with radical $\mathfrak b=V\oplus V'$, active indecomposable ideal $V$, and $S=\operatorname{ann}_{B_0}\mathfrak b$, assume
```math
                    e=\dim O=3,\qquad O=S/(S\cap\mathfrak b^2).
```
Smaller $e$ are excluded by [I: The filtration ideal](the-filtration-ideal-excludes-two-isolated-directions.md), §1. By [D] there is an invertible type I pair, and
```math
  h=\dim C\le3,\quad C=x^{d-1}V,\quad x^d\ne0,\quad
  Q=\operatorname{End}_{B_0}V,\quad Qx=V,\quad xV=V^2,\quad
  \ker(x|_V)=S\cap V.
```
The image of $Q$ on $\mathcal T=V/V^2$ makes this space its regular module, $1=[x]$; the algebra is commutative local. Write
```math
 \mathfrak m=\operatorname{rad}\mathcal T,\quad k_V=\dim\mathcal T,
 \quad s=\dim\mathfrak m/\mathfrak m^2,\quad
 J=(c_\delta:\delta\text{ of type II}),\quad
 u=\dim\mathfrak m/\mathfrak m J ,
```
where $c_\delta$ is the lowering multiplier of [E: An embedding-dimension cost](an-embedding-dimension-cost-for-isolated-directions.md), §2.

**Theorem.** In this branch $h=1,\ 1\le s\le2,\ s\le u\le3$. In particular multiplication by $x$ on $V$ has just one length-23 chain.

We use [E, §§2–6] and [I, §§2–3] only for their local arguments. The bound $e\le a/4$ from those papers fails here. We supply both inputs for which that bound was used: an invertible pair as above, and in §2 a sufficiently high nonvanishing scalar power.

## 2. Extracting more scalar factors

Use the joint coefficient rings $R_*$ of [E, §2] with a reserved stationary entry $\beta$ and a symmetric test of order $3j$ as in [D, (3)]. We write $f$ for the cubic representing the scalar of a stationary slot. It can be taken to be a fixed linear combination of stationary entries as in [One isolated direction](one-isolated-direction-and-a-second-trace-congruence.md), §2.

**Lemma.** Some such coefficient ring has $f^5\ne0$, and if $h=1$ we can require $f^6\ne0$.

In the proof use [J: Joint stationary slots](joint-stationary-slots-and-the-isolated-dimension.md), §§2–4, and the notation for the paired jumps in [D, (4)–(5)]. Write $\mathcal H=\ker(Q\to\operatorname{End}C)$. On the central grades its actions annihilate all first offsets on both sides by the invertible-pair calculation in [J, §2]. For the paired tensor $K=AA'$ or $BB'$, the commutator formula of [J, (8)] gives
```math
                    \mathcal H[P,K]\mathcal H=0\quad(P\in Q)
                                                                    \tag{1}
```
on the corresponding grade. Thus any product of stationary actions containing two factors in $\mathcal H$, followed by $K$, has trace zero. Indeed the actions of $Q$ commute there, and by cyclicity one can put a factor in $\mathcal H$ on either side of $K$. The resulting operator commutes with $Q$ and has image inside $\mathcal H$ times the grade, so it strictly advances the filtration by powers of that nilpotent ideal.

Split each of the stationary tuples in a trace into a scalar part $f$ times the identity and a radical part. This means applying fixed linear operations to the tuple of entries, under the common evaluation with all other factors. As in [J, §3], one may impose simultaneous conditions on separate slots and on the paired tensor of jumps, each time using another stationary entry in the outside factors. The two types of contractions at the central edge are listed in [Two flags](two-flags-kill-the-four-step-flow.md), §6.

* With eight stationary slots, a term with $2h$ or more radical slots has zero trace: each of two groups of $h$ radical actions kills $C$ by strict triangularity. Use (1).
* With seven stationary slots and an extra nonstationary cubic, the stationary slots form two runs. If at least $2h-1$ slots are radical, one run contains at least $h$ of them. The first offset can be put on that side of the jump pair by [D, (5)], giving zero.

Therefore every remaining contraction contains at least $9-2h$ scalar factors. If $h=1,2$, this is at least seven or five respectively. Testing six or five of those scalar factors, respectively, leaves a spare stationary slot in both types of contraction. The remaining cubics and the two jumps have exactly the orders for [D, (3)]. If all the asserted scalar powers vanished, every contraction would be zero, contradicting the crossing. As in [J, §3] it is only the resulting full vanishing traces that are needed as formal corrections, not individual projected pieces.

For $h=3=e$ there are at least three scalar factors left. In every four-slot ring [J, (9)–(11)] gives
```math
                      f^3(L|_C-f1_C)=0,                          \tag{2}
```
since the determinant on $C$ is $f^3$. Consequently **each** remaining radical slot acts through $\mathcal H$ after the three scalar slots are contracted. Indeed to test that condition on a specified slot, fix all other slots except that one and the three scalar slots. There is still a spare stationary slot. Equation (2) is exactly the required projection to zero on $C$. These subspace restrictions on the remaining radical slots hold simultaneously by intersection of the tensor-factor subspaces. The three scalar slots have been contracted only once, not repeated for each application of (2).

Now two radical slots kill a stationary trace by (1), and a single one kills a nonstationary trace by placing the first offset on its side. This leaves at least seven scalar factors. Again there is a spare slot for testing five of them, proving the lemma. $\square$

## 3. The saturated cases

Put $\mathcal T_i$ equal to the image of $\ker(x^i|_V)$ in $\mathcal T$, $G_i=\mathcal T_i/\mathcal T_{i-1}$, and $h_i=\dim G_i$. By [E, (2),(4)],
```math
 \mathcal T_1=0,\quad\mathcal T_d=\mathcal T,\quad
 h_2=h_d=h,\quad h_i=h_{25-i},\qquad
 J\mathcal T_i\subseteq\mathcal T_{i-1}.                           \tag{3}
```
In particular $k_V=2\dim(\mathcal T/\mathcal T_{12})\ge2h$.

Since $f^5\ne0$, the proof of [I, (2)] gives $s\le u,\ u+h\le4$. Indeed the triangular factorization on $\mathfrak m/\mathfrak mJ$ uses four intermediate coordinates, and every column of the longest-chain map $W:C\to O$ extends by one coordinate into its row kernel. A violation forces $f^5=0$ by the indicated minors. Likewise [E, §5] gives
```math
         s+h=4\quad\Longrightarrow\quad
                       25(k_V-8)+24\equiv0\pmod{223}.              \tag{4}
```
The same congruence holds at $s+h=3$ if $J\subseteq\mathfrak m^2$, by deleting the last coordinate there: the trace of the isolated correction is still taken in dimension three. Since $k_V$ is even, the integer $b$ with $25(k_V-8)+24=223b$ must be even. It is positive and $b\equiv-12\bmod25$, hence $b\ge38$ and
```math
                               k_V\ge346 .                         \tag{5}
```

Suppose $h\ge2$. If $s=1$ then $\mathcal T=k[y]/y^{k_V}$, and $J\subseteq\mathcal T_{d-1}=(y^h)$. Thus $u\ge h$, so $h=u=2$ and $J=(y^2)$. Now (3) gives $h_i\le2$ for every $i$. This contradicts (5) in the deleted-coordinate case. Otherwise $s=u=h=2$. Since $\mathfrak m^2=\mathfrak m J$, we have $\mathfrak m^{12}=\mathfrak m J^{11}\subseteq\mathcal T_{12}$ by (3), so $k_V\le2\binom{13}{2}=156$, again impossible by (4)–(5).

It remains to treat $h=1,\ s=u=3$. Thus
```math
            \mathcal T_{22}=\mathfrak m,\quad
            \mathfrak m^r=\mathfrak m J^{r-1}\subseteq
                       \mathcal T_{23-r}\quad(1\le r\le22).
                                                                    \tag{6}
```

## 4. A cost for a run of single descents

We spell out the second filtration argument. Use [The bottom corner](the-bottom-corner-and-a-nonprincipal-tangent-algebra.md), §§2–3, in the form recalled in [E, (12)]. For each type II direction $\delta$ there is a linear map $N_\delta:\mathcal T\to\mathcal T$ raising the filtration by at most one. Its induced raising maps and the lowering maps of $c_\delta$ satisfy
```math
 \begin{split}
  L_{24-i}^{-1}\overline N_i&=\overline c_{25-i} L_i
                              \qquad(2\le i<23),\\
   N(t)z=N(z)t,\qquad
       N(tz)&\equiv N(t)z\pmod{\mathcal T_2}
                                   \qquad(t,z\in\mathfrak m).
 \end{split}                                                        \tag{7}
```
Here $L_i:G_i\to G_{25-i}$ are fixed isomorphisms independent of the type II directions, and the subscript on a barred map is its source grade. The positive remaining power of $x$ in the raising calculation eliminates external components; the second line uses $h=1$, not principality.

Suppose the associated graded algebra for $\mathfrak m$ has no polynomial relation in degrees through $b$, where $b=3$ or $4$. Then for each $\delta$, after subtracting multiplication by one element of $\mathcal T$ from $N_\delta$, we have
```math
     N_\delta(\mathfrak m^r)\subseteq
                  \mathfrak m^{r+b-1}+\mathcal T_2\quad(r\ge1).    \tag{8}
```
This subtraction changes neither the raising maps nor the second line of (7). To prove the assertion choose three tangent generators $y_i$. Suppose the values on them have already been made to lie in $\mathfrak m^t$, beginning at $t=0$. For $t<b$ their degree-$t$ forms $g_i$ obey $g_i Y_j=g_j Y_i$ in the polynomial ring, since $t+1\le b$. At $t=0$ they vanish, and otherwise they are $Y_i$ times a common form. Subtract multiplication by a lift of this form. Continuing gives $N_\delta(y_i)\in\mathfrak m^b$, and (7) on monomials proves (8).

For a composition of $r$ raising maps starting in $G_i$, suppose $\mathcal T_i\subseteq\mathfrak m^v$ with $v\ge1$. Its image is represented modulo $\mathcal T_{i+r-1}$ by elements of $\mathfrak m^{v+r(b-1)}$, by (8): an error in $\mathcal T_2$ at any step can rise by at most one at each remaining step. Thus the composition vanishes if
```math
                       23-v-r(b-1)<i+r .                          \tag{9}
```
By (7) this means all compositions of $r$ single descents by the $c_\delta$ from $G_{25-i}$ vanish. Consequently
```math
              J^r\mathcal T_{25-i}\subseteq\mathcal T_{24-i-r}.    \tag{10}
```
Indeed the $c_\delta$ generate $J$, and all the $\mathcal T_j$ are ideals.

## 5. The three-generator count

Write $B=\mathcal T/\mathcal T_{12}$; (5) forces $\dim B\ge173$. By (6) the eleventh radical power vanishes in $B$. If the associated graded of $B$ has any nontrivial relation of degree at most three on the three generators, then
```math
                 \dim B\le\binom{13}{3}-\binom{10}{3}=166 .
```
Indeed a relation of degree three removes all its multiples up to degree ten, and an earlier relation removes at least as many. Thus the associated graded of $\mathcal T$, which maps onto that of $B$, also has no relation through degree three.

Apply (9) with $b=3,\ v=1,\ i=3,\ r=9$: the left side is $4<12$. By (10), $J^9\mathfrak m\subseteq\mathcal T_{12}$. Hence the tenth radical power vanishes in $B$. A relation in degree at most four now gives
```math
                   \dim B\le\binom{12}{3}-\binom{8}{3}=164 .
```
Thus both associated graded algebras are free of relations through degree four. In particular $\mathcal T_{12}\subseteq\mathfrak m^5$, by considering the initial form of any element of this ideal.

Apply (9) twice with $b=4,\ v=5,\ r=4$. At $i=3$ the bound is $6<7$, and at $i=8$ it is $6<12$. Therefore
```math
     J^4\mathfrak m\subseteq\mathcal T_{17},\qquad
     J^4\mathcal T_{17}\subseteq\mathcal T_{12}.
```
This gives $\mathfrak m^9\subseteq\mathcal T_{12}$ and $\dim B\le\binom{11}{3}=165$, the final contradiction. $\square$
