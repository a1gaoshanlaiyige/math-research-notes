# Two adjacent cuts and the last joint packet

> **导读。** 对一次有限平坦推前，把同一条流在两条相邻边上的表达相加。用整矩阵卷积换位，不必把任意选取的提升误认成实际的非停步。由此在还不知道正合零因子对存在时，也能保住最后半数停步的联合非零性。特征 223、厚度 50 若恰有三个孤立方向，则必须有正合零因子对，最长链至多三条。这仍是必要条件，不是厚度 50 的存在性判定。研究稿，未经同行评议。

## 1. Statement and notation

Use [J: Joint stationary slots](joint-stationary-slots-and-the-isolated-dimension.md), §§1–4. The test is on tangent maps of smooth commutative formal groups over a finite field of characteristic $p$, with all pullbacks and one finite flat transfer on radical-valued points, the radicals having zero $D$-th powers. For formal Jacobians the transfer is pushforward on relative $K_0$. We are concerned with the first Frobenius layer. Take
```math
  p\ge211,\quad W_0=\lceil\sqrt{12p}\rceil,\qquad
  W_0^2-12p<36,\quad D=W_0-2.
```
Suppose the transfer is not invisible, i.e. imposes a new condition. As in [J, §1], using [Characteristic 223](characteristic-223-and-the-adjacent-rank-test.md), §§1–4, work on a stopping component of the moving argument over the algebraic closure $k$, at
```math
 \begin{gathered}
 H=2q+1\ge23,\quad p=(a+1)H-2,\quad a\ge8\text{ even},\\
 W_0=H+3(a+1),\quad l=3a+2,\quad D=H+l-1,\quad d=H-2.
 \end{gathered}                                                     \tag{1}
```
The base radical is $\mathfrak n$; the local geometric special fibre $B_0$ has radical $\mathfrak b=V\oplus V'$ with active indecomposable ideal $V$. Write
```math
 Q=\operatorname{End}_{B_0}V,\quad x\in V,\quad x^d\ne0,\quad
 C=x^{d-1}V,\quad h=\dim C,\quad S=\operatorname{ann}_{B_0}\mathfrak b,
 \quad e=\dim S/(S\cap\mathfrak b^2).
```

**Theorem.** The packet lemma [J, (6)] holds at $j=a/2$ without the exact-pair assumption. In particular, at $e+t(e)\le a/2$, with $t$ as in [J, (2)], we have $h\le e$ and a nonzero one-slot scalar. Thus the exact-pair branch of [Long stationary runs](long-stationary-runs-or-an-exact-pair-of-zero-divisors.md), §4, applies: some type I pair is invertible, $Qx=V,\ xV=V^2,\ \ker(x|_V)=S\cap V$. In particular this holds at $p=223,\ D=50,\ e=3$, where $H=25,\ a=8,\ t(3)=1$.

We recall the precise nonvanishing assertion. For the enlarged switch $Y$ in last-vector coordinates let $q_{ib,u}$ denote the jump from the top of a length-$b$ chain to position $u$ of a length-$i$ chain, allowing multiplicities throughout. Position zero is the bottom. Set $q_{ib}=q_{ib,0}$ and use
```math
 Z_{ig}=(Y^{H-1})_{\mathrm{top}\ i,\mathrm{bottom}\ g},\qquad
 U_{ig}=-\sum_{b<H-g}q_{ib}Z_{bg},\qquad
 V_{ig}=-\sum_{b<H-i}Z_{ib}q_{bg}.                                \tag{2}
```
These last two matrices have order at least three. Reserve one entry $\beta$ of a stationary $U_i=U_{ii},\ i\ge2$. A packet of $j$ stationary tuples is evaluated jointly with
```math
               \lambda(\beta n\,\cdot),\qquad
         n\in\mathfrak n^{l-3j-3},\qquad \lambda\text{ linear over }k.
                                                                         \tag{3}
```
As in [J, §2], one slot acts on the central length grades and on $C$ by a common element $L\in Q$, using a fixed section for the socle quotient in the last case. The assertion is that for some choices in (3), composing the jointly evaluated tensor gives $\langle L^j\rangle_j|_C\ne0$.

## 2. An identity with the actual off-diagonal blocks

Our inputs for the local calculation are:

* [C: A necessary resonance](a-necessary-resonance-for-the-shortest-level-transfer.md), §§2,4;
* [F: Two flags](two-flags-kill-the-four-step-flow.md), §§2–6;
* [O: One isolated direction](one-isolated-direction-and-a-second-trace-congruence.md), §2.

Write
```math
  (m,n)=(q-1,q),\qquad (m',n')=(q,q+1).
```
A prime exchanges these pairs. Use the abbreviations
```math
 \begin{array}{llll}
 A=q_{mm'}, & B=q_{nn',1}, & E=q_{mn'}, & F=q_{nm'},\\
 M=U_m, & N=U_n, & X=U_{mn}, & R=V_{nm}.
 \end{array}                                                        \tag{4}
```
Here $F$ is a block, distinct from the reference [F]. The second count of $q_{ib,u}$ is $H-i-b+u$. Thus $E,F$ are first offsets (second count one). Throughout this section also use the exchanged formulas.

The following statements are identities **with outside multipliers**. A degree-$b$ expression is tested against any $\beta\mathfrak n^{l-b-3}$, reserving an entry as above. Products of $a$ cubic entries and two jumps are examples when the parts outside the identity include a stationary entry. We have
```math
 \begin{gathered}
 AE'+EB'=0,\qquad FA'+BF'=0,\qquad EF'=FE'=0\qquad (b=2),       \tag{5}\\
 ME=EN',\qquad NF=FM',\qquad MA-AM'=ER'-XF\qquad (b=4).          \tag{6}
 \end{gathered}
```
For (5), use the calculation of [F, (11)] from $Y^H$. The two extra equations are obtained from a bottom of length $i=m,n$ to position 1 of that same length. There is no linear term. For intermediate length $b_0$ and successive jump positions $u',u$, the final position is $H-i-b_0+u+u'=1$; the second counts are $1-u',1-u$. Both must be positive by the type II bound in [C, §2], so both positions are zero and $b_0=H-i-1$. All terms of order at least three vanish since $\beta\mathfrak n^{l-2}=0$. As in [F, §5], the power itself vanishes against the indicated multiplier.

For (6) let $Q_0=(q_{ig})$ and let $Z^{<}$ equal $Z$ on $i+g<H$, zero elsewhere. The exact matrix identity
```math
                 UQ_0=-Q_0 Z^{<}Q_0=Q_0 V                       \tag{7}
```
uses both cuts in (2), including all lengths. Against the outside multiplier at $b=4$, an additional jump supplies enough order to use [C, (4)]. Thus on the left of (7) in position $i,g$ only intermediate lengths $s\ge i$ survive, on the right only $s\ge g$. This includes the exclusion of length 1: the first equality of [C, (4)] uses only output length $i\ge2$ and the second only input length $g\ge2$ in this exclusion. Indeed on the left the tested $Y^H$ has image in the special shift kernel, hence zero length-$i$ bottom; on the right it kills length-$g$ tops. The forbidden-jump removal is unchanged, using $\mathfrak n^{l-1}Z=0$. The diagonal $V_{gg}$ can be replaced by $U_g$, by the complementary-block formula there (the two linear complementary entries agree modulo $\mathfrak n^2$, and against the other full $Z$ this difference vanishes by $\mathfrak n^{l-1}Z=0$).

The other restriction, by type II with the cubic contributing three factors, is $s<H-g$ on the left and $s<H-i$ on the right. Hence $i+g=H-1$ gives the first two equalities in (6), and $i=m,g=m'$ gives the third. Importantly, (7) uses the **actual** $X,R'$. We have made no identification of these with the off-diagonal blocks of a chosen lift in [F, (13)].

## 3. The stationary traces

Suppose the assertion fails at $j=a/2$. By the exact branch of the packet lemma in [J, §2], no type I pair is invertible. Thus all one-slot scalars vanish, since a nonzero scalar suffices to give such a pair by [O, §2] and the one-slot description [F, (8)].

Write $\mathcal A$ for the simultaneous image of $Q$ on the central grades. This is commutative. Let $\mathcal L\subseteq\mathcal A$ be the ideal generated by the one-slot tuples, hence nilpotent since $Q$ is local. Write
```math
 \mathcal H=\ker(Q\to\operatorname{End}C),\qquad
 \mathcal P=\operatorname{image}(\mathcal H\to\mathcal A)
                  \cap\mathcal L^j,\qquad
 \mathcal J=\mathcal P\mathcal L .
```
Under the failure assumption, a composition of $j$ stationary slots tested as in (3) acts on the central grades through $\mathcal P$. Indeed, lift the simultaneous one-slot tuples on all these grades and on $C$ linearly to $Q$ and compose there to get the first condition. For the other condition, each slot lies in the one-slot subspace with the remaining entries fixed, so the tensor lies in the tensor power of that subspace. By [O, (5)] and equivariance, $\mathcal J$ annihilates the first offsets $E,F$ and their exchanges on either side.

We always apply these observations with a spare stationary slot outside the group being tested. As in [J, §3], conditions on disjoint sets of slots hold simultaneously as tensor factors by extending bases. In particular in a stationary trace with $a=2j$ slots and two jumps we can first impose one-slot conditions, then compose two disjoint $j$-slot packets, keeping the two jumps as a pair satisfying (5) and its exchange, evaluated in type II. The spare slot for either packet can come from the other one before this decomposition. The costs $3a+2=l$ leave exactly the required outside multipliers. This does not impose an equation on a simple summand of the jump pair.

On the paired tensor let $K=AA'$ or $BB'$, summing implicitly. For every $P\in\mathcal A$,
```math
                           \mathcal J [P,K]\mathcal J=0 .         \tag{8}
```
This is the argument of [J, (8)]: expand using an arbitrary common lift in $Q$ as in [F, (13)]. For $AA'$ the two internal first offsets meet $FA'$ or $AE'$; for $BB'$ they meet $EB'$ or $BF'$. Applying (5) puts the first offsets on the outside, where they vanish against $\mathcal J$.

We have only two factors in $\mathcal P$, not two factors in $\mathcal J$. Nevertheless for $P_1,P_2\in\mathcal P$ the trace of $P_1P_2 K$ is zero. On the corresponding grade $G$ it takes $G$ into $\mathcal P^2G$ and
```math
        \mathcal P^2\mathcal L^v G\longrightarrow
                        \mathcal P^2\mathcal L^{v+1}G\quad(v\ge0). \tag{9}
```
Commute the $v$ factors of $\mathcal L$ on the right through $K$ to the left by (8); each side retains $\mathcal P^2\subseteq\mathcal J$. Write one of the two remaining right-hand $\mathcal P$ factors as a sum of products of $j$ elements of $\mathcal L$ and commute one more factor across. The right side still retains $\mathcal P\mathcal L^{j-1}\subseteq\mathcal J$. This proves (9), a strict advance in a finite filtration. Consequently the full stationary traces
```math
             \operatorname{tr}(M^aAA'),\quad
             \operatorname{tr}(N^aBB')                            \tag{10}
```
and their exchanges vanish.

## 4. Cancellation of the nonstationary traces

Use the actual blocks (4) and put, for $0\le t\le a-1$,
```math
 \begin{split}
 T_t&=\operatorname{tr}(R M^t A E' N^{a-1-t}),\\
 S_t&=\operatorname{tr}(X N^t F A' M^{a-1-t}).
 \end{split}                                                       \tag{11}
```
The two endpoints of each sequence vanish. Indeed there are $a-1$ stationary factors on one side of the paired jumps. Move the first offset to that side by (5) if needed. A group of $j+1$ factors acts through $\mathcal J$: compose $j$ first and keep another, leaving at least one further stationary factor. Use the same disjoint-slot argument as before.

We cannot assume every intermediate trace vanishes. Instead let $b=a-2-t$ for $0\le t\le a-2$. Then
```math
 \begin{split}
 T_{t+1}-T_t
    &=\operatorname{tr}(R M^t E R' E' N^b),\\
 S_{t+1}-S_t
    &=-\operatorname{tr}(X N^t F X' F' M^b).
 \end{split}                                                       \tag{12}
```
Indeed (6) gives $M A E'-A E' N=E R' E'-X F E'$ and
$N F A'-F A' M=F E' R-F X' F'$; use $FE'=0$. Each substitution has its outside multiplier: even in (12) we have $a-2$ stationary entries and altogether $a$ cubics and two jumps. Thus the identities use products in the original coefficient ring, not products of already evaluated tuples.

Each right side in (12) is unchanged by interchanging the two pairs and replacing $t$ by $b$. For example, slide $M^t$ through $E$ and $N^b$ through $E'$ using (6), then rotate the trace. The second line uses $NF=FM'$ and its exchange. Hence
```math
                         T_t+T'_{a-1-t}=S_t+S'_{a-1-t}=0         \tag{13}
```
by differencing and the endpoints. The two genuine off-diagonal entries in each right side of (12) are essential for this symmetry.

## 5. The two cuts

We apply [F, §6] at the two edges $(q,q+1)$ and $(q+1,q+2)$. The same nonzero flow occurs on both, by the edge calculation recalled in [Opposite parity](opposite-parity-at-the-four-step-transfer-cut.md), §5. Only that constancy, not the extra vanishing used there, is invoked. As in [F, §6], impose as additional leading relations the **whole** traces (10) and the **whole** sums (13), including their exchanges. Each full term has weight $p$: in (11) the two jumps have combined weights $H-2,H-1$, respectively, and the extra cubic has weight $H,H-1$, respectively. Each trace has order at least $l$ and every summand of the lift contains a full $Y^{H-1}$, hence disappears in each subsequent shorter slice. No isolated component of (6), (8) or (12) is imposed as a relation on walks.

Here are the contributions explicitly. Take the first pair $(m,n)$ and use the two outside letters of counts $(u,v),(u',v')$ in matrix order. With $P_*=u+v',\ Q_*=v+u'$, the crossed edge is tested from $i$ to $i-u+v$; only $i=m,n$ contribute. Both totals lie in $\{1,2\}$. The wrap kernel and the cap replacement in [C, §4] give the following list, exactly as in [F, §6]:

* At $1,1$ the unique factorization gives zero.
* At $2,2$ the stationary traces (10) apply: at $m$ only $AA'$ crosses, at $n$ all but $BB'$ cross.
* At $1,2$ the two factorizations cancel at $n$, leaving $AE'$ at $m$. One pure down triple returns from $n$ to $m$, with the other $a-1$ triples stationary. This gives the sum of the leading traces $T_t$, up to the common cap sign.
* At $2,1$ only $FA'$ at $n$ contributes, with a pure up triple from $m$ to $n$, giving the sum of the leading $S_t$ up to sign.

At the next edge this list is exchanged. The signs in each family agree on the two edges and for all placements: the pure up and pure down replacements are the negative sums in (2), and the crossing weight is $+1$. These grouped substitutions are on the adjacent-kernel tensor, not on single interior factorizations. By (13) the sum of the two flows vanishes, contradicting twice their common nonzero value in odd characteristic. This proves the packet assertion.

## 6. Consequence for isolated directions

Use the coefficient ring of [J, §4] with the new $j=a/2$. Its upper triangular cubic matrix on $C$ satisfies $L^j\ne0$. By [J, (12)] this gives $h\le e$ if $e+t(e)\le j$. Writing $L=f1+N_0$ with strictly upper triangular $N_0$, we obtain $f^{j-h+1}\ne0$, so some one-slot scalar is nonzero. This finishes the theorem. At $e=3,\ p=223$ we obtain $f^{5-h}\ne0$ on a single such ring. This last assertion does not say that $f^4\ne0$ when $h>1$. $\square$
