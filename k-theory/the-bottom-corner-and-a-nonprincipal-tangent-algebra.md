# The bottom corner and a nonprincipal tangent algebra

> **导读。** 四步切口的精确分支还留下一个边界情形：最长链比移动幂零界短二。这里不能把一阶修正当作特殊纤维中的乘法。我们改用一个只在极大理想上满足平衡律的算子。若切空间上诱导的局部代数是单生成的，修正就在所有内部层恢复为同一次乘法。最短链处另有一对箭头；它们的积只能看见一个分次的最后一格。连同迹同余，这排除了单生成的情形。研究稿，未经同行评议。

## 1. The boundary at four steps

Use the first Frobenius test on commutative smooth formal groups over a finite field of characteristic $p$, with all pullbacks and one finite flat transfer on radical-valued points. On both sides the $D$-th powers of the radicals are zero. The transfer is invisible if it gives no further condition on tangent maps. For formal Jacobians this is the test with the usual transfer on relative $K_0$. Put
```math
 p\ge4096,\quad W=\lceil\sqrt{12p}\rceil,\qquad
 D=W-2,\qquad \Delta=W^2-12p\le W-4 .
```
We use the stopping argument in:

* [R: *Long stationary runs or an exact pair of zero divisors*](long-stationary-runs-or-an-exact-pair-of-zero-divisors.md), §§1–6;
* [T: *A trace congruence for short transfers*](a-trace-congruence-for-short-transfers.md), §§2–5;
* [P: *Opposite parity at the four-step transfer cut*](opposite-parity-at-the-four-step-transfer-cut.md), §§2–5;
* [C: *A necessary resonance for the shortest level transfer*](a-necessary-resonance-for-the-shortest-level-transfer.md), §§2 and 4.

Suppose the local geometric special algebras have no isolated directions, i.e. the socle in the radical lies in its square. If the transfer is not invisible, [R] and [T] give a stopping order $l=3a+2$ and height $H$ with
```math
       W=H+3(a+1),\qquad p=(a+1)H-r,\qquad
       12r=\Delta-(W-6(a+1))^2 .
```
Work over an algebraic closure $k$ of the residue field. There is an active indecomposable radical ideal $V$ in a local geometric special algebra $B_0$, and a generic $x\in V$. Set
```math
   d=\max\{i:V^i\ne0\},\qquad Q=\operatorname{End}_{B_0}(V),
               \qquad b=\dim_k(V/V^2).
```

**Theorem.** At $r=2$ one can impose the following additional restriction. Either the large-multiplicity conclusion [R, (3)–(4)] holds, or the exact-pair conclusion [R, (5)–(6)] holds with
```math
               d=H-2,\qquad H(b-2)+6\equiv0\pmod p,
```
and the image of $Q$ on $V/V^2$ is a commutative local algebra whose maximal ideal needs at least two generators.

More precisely, the latter nonprincipality is necessary whenever a stationary evaluation with multiplier [T, (4)] has nonzero scalar. This distinguishes the assertion from a bound on the number $b$ itself. A singly generated local algebra can have arbitrarily large dimension. We do not claim existence in either of the indicated cases.

In the proof $r=2$, so $H$ and $d=H-2$ are odd, from $(a+1)H=p+2$. We have $H>90,\ a>2$. Include the earlier relations of [R], [T] and [P]. If every indicated scalar vanishes, the proof of [T, §2] gives the large multiplicities. Otherwise use [R, §4], [T, (2)] and [P, (1)]. We now give the additional relations for this last case.

## 2. The two filtrations

Write $\mathfrak b=\operatorname{rad}B_0=V\oplus V'$ as a sum of ideals, $VV'=0$, and put $S=\operatorname{ann}_{B_0}\mathfrak b,\ S_V=S\cap V$. We have
```math
 Qx=V,\qquad xV=V^2,\qquad \ker(x|_V)=S_V\subset V^2 .
```
Put $\mathcal T=V/V^2$ and identify it with the regular representation of the image of $Q$ there by sending 1 to the class of $x$. This makes it a local commutative algebra; write $\mathfrak m$ for its maximal ideal. Write $\mathcal T_j$ for the image of $\ker(x^j|_V)$ in $\mathcal T$. These are ideals. Let $G_j=\mathcal T_j/\mathcal T_{j-1}$ and $h_j=\dim G_j$, the number of length-$j$ chains on $V$. In particular
```math
 h_j=h_{H-j},\quad h_d=h_2=1,\quad
 \mathcal T_1=0,\quad \mathcal T_{d-1}=\mathfrak m,\quad
                     \mathfrak m\mathcal T_2=0 .                  \tag{1}
```
Here $h_d=1$ uses the nonzero scalar and absence of isolated directions.

By [R, §§3–4] there is a $Q$-linear isomorphism
```math
 \psi:\mathcal T\longrightarrow S_V,\qquad
              \psi(\mathcal T_j)=S_V\cap V^{H-j}.
```
The filtration equality uses precisely the proof of [P, (3)], which works also at $d=H-2$: a type I direction killing $I^{H+1}$ gives $\psi$ by extracting the first-order coefficient of $\hat x^{H-1}\tilde w$; on $x^jw=0$ take that coefficient first on $\hat x^j\tilde w$, then multiply by $x^{H-1-j}$. Define isomorphisms
```math
 \eta_j:G_j\longrightarrow (S_V\cap V^j)/(S_V\cap V^{j+1}),
       \quad [w]\longmapsto [x^{j-1}w],\qquad
 L_j=\psi^{-1}\eta_j:G_j\longrightarrow G_{H-j}.                 \tag{2}
```
In the first map use representatives killed by $x^j$; in the second use the induced graded map. Both are $\mathcal T$-linear. The product $L_{H-j}L_j$ on all the $G_j$ comes from one member of $\mathcal T$: it suffices to prove this for its inverse, which is the twofold complementary jump in the type I direction defining $\psi$, by [R, (9)]. This common multiplier is a unit since it acts invertibly on $G_d$.

We record a multiplication convention. Under the isomorphism $R\to V^2,\ r\mapsto r x^2$ for the image $R$ of $Q$ on $V^2$, write $\tau$ for multiplication by $x$. There is a surjection $\rho:V\to R,\ Px\mapsto P|_{V^2}$, with kernel $S_V$; indeed $xPx=P(x^2)$. The class $\rho(w)$ modulo $\tau R$ is the tangent class of $w$. For $w,w'\in V$ we have
```math
                  ww'=(\rho(w)\rho(w'))x^2 .
```
Thus $ww'=xw''$ with $w''$ representing the product of their tangent classes. This last property follows by choosing $\rho(w'')=\rho(w)\rho(w')$, and does not presume that $V\to\mathcal T$ has a multiplicative section.

## 3. An operator balanced only on the maximal ideal

Take a type II direction $\delta$ of [C, §2] from a stationary slot of length at least 2. For the local map $A\to B$ of the transfer, write $\mathfrak n,I$ for the two radicals. The direction gives an augmented deformation over $k[\epsilon]/\epsilon^2$, with the image of $I^H$ zero. Tildes below mean radical-valued lifts inside the augmentation ideal, with scalar part zero in the augmentation. A lift of a special vector in $\mathfrak b^i,\ i\ge2$, can be taken in the image of $I^i$. We use the notation $\epsilon^{-1}$ for extracting the coefficient of an element reducing to zero.

For $s\in S_V$ define $P_s^\delta(w)=\operatorname{pr}_V\epsilon^{-1}(\tilde s\tilde w)$, $w\in V$. This is in $Q$; its action on $\mathcal T$ is unchanged by varying the lift of $s$ in the augmentation ideal. The action on $S_V$ is the same multiplier under $\psi$. For $s=\psi(u)$ it is multiplication by
```math
                      c_\delta u\qquad(u\in\mathcal T)           \tag{3}
```
where $c_\delta$ is the multiplier for $\psi(1)$. Indeed evaluate $P_{\psi(u)}^\delta$ on $\psi(1)$, and interchange the two socle entries. If $u\in\mathcal T_j$, lift $s$ in degree $H-j$; then $x^{j-1}P_s^\delta(x)=0$ by the bound on $I^H$. Consequently
```math
                         c_\delta\mathcal T_j\subseteq
                                  \mathcal T_{j-1}.              \tag{4}
```

There is a second operator $N=N_\delta$, not initially a module map:
```math
             \psi(Nu)=\operatorname{pr}_V
                    \epsilon^{-1}(\hat x^d\tilde w),
                  \qquad u=w\bmod V^2,\quad w\in V .             \tag{5}
```
This is well-defined since $x^d$ is in the socle and $I^{d+2}=0$ in the deformation. The same bound implies that the output before projection is in $S$. For $2\le j<d$ we have
```math
 \begin{split}
        N\mathcal T_j&\subseteq\mathcal T_{j+1},\\
        L_{H-1-j}^{-1}\,\overline N_j
                 &=\overline c_{H-j}\,L_j:
                   G_j\longrightarrow G_{H-1-j}.                 \tag{6}
 \end{split}
```
Bars denote the degree $+1$ and $-1$ induced maps, respectively. To see this, represent $u$ by $w$ with $x^jw=0$. Write $s=x^{j-1}w=\psi(v)$, $v\in\mathcal T_{H-j}$, and $z=\operatorname{pr}_V\epsilon^{-1}(\hat x^j\tilde w)$. Then
```math
                \psi(Nu)=x^{d-j}z,\qquad
                z\bmod V^2=c_\delta v .
```
The first identity uses $d-j\ge1$ to remove external components, and the second uses (3) with the indicated lift of $s$. The first expression is in $V^{H-1-j}$; since it is socle-valued, $z$ is killed by $x^{H-1-j}$. Passing to degree $H-1-j$ proves (6).

For any $u,v\in\mathfrak m$ we claim the two balance identities
```math
           N(u)v=N(v)u,\qquad
                 N(uv)-N(u)v\in\mathcal T_2 .                    \tag{7}
```
Choose representatives $w,w'$ killed by $x^{d-1}$, and set $z=\operatorname{pr}_V\epsilon^{-1}(\hat x^{d-1}\tilde w)$. Thus $xz=\psi(Nu)$. The active coefficient of $\hat x^{d-1}\tilde w\tilde w'$ is $zw'$, which equals $\psi(Nu)v$ since $w'=P x$ for some $P\in Q$. Interchanging $w,w'$ proves the first identity. By §2 write $ww'=xw''$ with $w''$ representing $uv$. Replacing $\tilde w\tilde w'$ by $\hat x\tilde w''$ changes it by $\epsilon$ times a radical vector. The resulting change of the coefficient lies in $V^d=\psi(\mathcal T_2)$, proving the second identity.

## 4. Why a shift out of the maximal ideal is impossible

We first show, without assuming principality, that
```math
                       N(\mathfrak m)\subseteq\mathfrak m.       \tag{8}
```
If some $N(y)$ for $y\in\mathfrak m$ is a unit, (7) shows $\mathfrak m=(y)$. Thus $\mathcal T=k[y]/(y^b)$, since $k$ is the residue field and $\dim\mathcal T=b$. All the $\mathcal T_j$ are powers $(y^{e_j})$, with $e_j=\sum_{i>j}h_i$. We have $\mathcal T_2=(y^{b-1})$. For $1\le s\le b-1$ the second identity of (7) gives
```math
                N(y^s)\equiv N(y)y^{s-1}\pmod{\mathcal T_2}.
```
It follows that the degree $+1$ map $\overline N_j$ has rank exactly one for every $2\le j<d$: $N$ takes the lowest power in the proper nonzero ideal $\mathcal T_j$ one place outside it, and its image modulo that ideal has dimension one. Thus (6) makes $\overline c_i$ of rank one for every $3\le i\le d$.

Write $c_\delta=y^s$ times a unit. The rank of $\overline c_i:G_i\to G_{i-1}$ is $\max(0,e_{i-2}-e_i-s)$, by (4) and the power filtration. Therefore $h_i+h_{i-1}=s+1$ for all $3\le i\le d$. Since $d$ is odd and both end multiplicities are one, every $h_i=1$ for $2\le i\le d$. But $b=d-1=H-3$ contradicts [T, (2)]:
```math
                 H(b-2)+6=(H-2)(H-3)\not\equiv0\pmod p .
```
Indeed $3<H<p$. This proves (8).

Now assume, toward a contradiction, that $\mathfrak m$ is principal, writing again $\mathcal T=k[y]/(y^b)$. It is nonzero by (1). By (8) choose $z_\delta$ with $N(y)=yz_\delta$. By (7),
```math
       N(u)\equiv z_\delta u\pmod{\mathcal T_2}\quad(u\in\mathfrak m).
```
In particular $N$ preserves each $\mathcal T_j$. By (6) the degree $-1$ action of $c_\delta$ vanishes, so
```math
   c_\delta\mathcal T_j\subseteq\mathcal T_{j-2}\quad(3\le j\le d),
   \qquad \operatorname{ord}_y c_\delta\ge h_3+h_4.              \tag{9}
```
For the last inequality use $j=d-1$, (1), and $\operatorname{ord}_y0=+\infty$.

## 5. The interior arrows and the exceptional corner

Recall the enlarged switch and top jumps of [P, §2]:
```math
 m_{\hat x}=\mathcal R T,\quad Y=T\mathcal R,\quad J=Y_0,\qquad
 \ker J=\mathcal R_0^{-1}S,\qquad \mathcal R_0J=x\mathcal R_0 .
```
The subscript denotes reduction. A jump $q_{ij,u}$ goes from a length-$j$ top to position $u$ of length $i$, bottom numbered 0. Its counts are $(u,H-i-j+u)$. For $j\ge3$ the multiplicity space $M_j$ is $G_j$; at $j=2$ it has also the summand from $V'$, and its active part is $G_2$. These statements use [R, §3] and the fact that every active chain has length at least two. In the type II direction $\delta$ we have:
```math
 \begin{array}{ll}
 q^\delta_{ij,0}=0
          & (i+j=H-1,\ i,j\ge2),\\
 q^\delta_{ij,1}=L_i^{-1}z_\delta
          & (i+j=H,\ i,j\ge3),\\
 q^\delta_{ij,0}=\overline c^{\,[-2]}_{H-j} L_j
          & (i+j=H-2,\ i,j\ge2).
 \end{array}                                                      \tag{10}
```
In the last line the bar indicates the induced map lowering the filtration by two, from $G_{H-j}$ to $G_{H-j-2}$. Use the active projection at the input and active inclusion at the output.

For the first and third lines take a top of length $j$ with image $s$ under $\mathcal R_0$. By [R, §3] and [C, §2], the bottom coordinates of length at least two are those of $P_s^\delta(x)$, with the possible external projection taken before passing to the bottoms. Here $s\in S_V\cap V^j$; its class in degree $j$ is $\eta_j$ of the active input. The external component of the unprojected operator on $x$ lies in $S$, by $B_0$-linearity and $V'x=0$, so contributes no such bottom. On the active tangent space the answer is $c_\delta\psi^{-1}(s)$. By (9) this is at level at most $H-j-2$ and in that grade depends only on the degree-$j$ class of $s$. This gives the stated formulas, with zero also on an external input at $j=2$.

For the second line start with a length-$j$ bottom and write $w$ for its image under $\mathcal R_0$. Denote by $b'$ the entire evaluated jump on its top. Applying $\mathcal R$ after $Y^j$, then shifting $d-j=i-2$ times, gives
```math
 \mathcal R_0J^{i-2}b'=\epsilon^{-1}(\hat x^d\tilde w)
                      \equiv \psi(N[\operatorname{pr}_V w])
                                \pmod{V^d},\qquad J^{i-1}b'=0 .   \tag{11}
```
Indeed, an external vector contributes only in $V^d$ by extracting the radical first-order coefficient of its product with $\hat x$ and multiplying by $x^{d-1}$. The lift of $w$ supplied by $\mathcal R$ can differ from an augmentation-ideal lift by a first-order scalar as well, again immaterial modulo $V^d$. The result lies in $S$, giving the kernel statement. Only tops now remain. The length-$(i-1)$ term is zero by the first line of (10); longer terms than $i$ have images in $V^{i+1}$. Taking the degree-$i$ class in (11) therefore reads $\eta_i q^\delta_{ij,1}$. Since $3\le i,j\le d-1$, we can use the description of $N$ on $\mathfrak m$ modulo $\mathcal T_2$, which gives precisely the second line of (10).

The corner contribution we need is the following actual matrix product. If $h_4>1$, then for every two type II directions
```math
                  q^{\delta'}_{2,d-2,0}q^\delta_{d-2,2,0}=0 .     \tag{12}
```
Indeed the right-hand map has image in $y^{h_4-1}G_{d-2}$: its active input first goes to $G_d$, then is multiplied by $c_\delta$, whose order is at least $h_3+h_4$. The first power representing $G_{d-2}$ is $e_{d-2}=1+h_3$. The left-hand map is $\mathcal T$-linear with image in $G_2$, killed by $y$. This proves (12). This is not an application of an adjacent product identity at a vertex where that product is zero.

## 6. Flow at the interior and the first edge

Put
```math
 Z_{ji}=(Y^{H-1})_{\mathrm{top}\ j,\mathrm{bottom}\ i},\qquad
          U_i=-\sum_{j<H-i}q_{ij,0}Z_{ji}.
```
Use [P, §§4–5], with the following modifications. The first two lines of (10) give the vanishing of every outer $(0,1)$ jump with both lengths at least two, and the common-multiplier property of the pair of $(1,1)$ jumps at lengths $i,H-i$ for $3\le i\le d-1$. For the latter, $L_i^{-1}z_\delta L_{H-i}^{-1}z_{\delta'}$ acts by a common member of $\mathcal T$ by (2). Thus the actual traces
```math
              \operatorname{tr}(U_i^a q_{i,H-i,1}q_{H-i,i,1}),
                         \quad 3\le i\le d-1,
```
are proportional over $A$ to $(h_i)_{3\le i\le d-1}$. When $h_4>1$ we also have
```math
                 \operatorname{tr}(U_2^a q_{2,d-2,0}q_{d-2,2,0})=0 .
                                                                    \tag{13}
```
To recall the justification, apply a linear functional on $A$, keeping all indices of all factors free until the final matrix contractions. In a stationary slot the other $a-1$ cubic factors and two arrows supply $3a-1=l-3$ powers of $\mathfrak n$, so that [R, (10)] supplies the common multiplier on the interior spaces. In an arrow slot one stationary entry and $l-4$ other powers give exactly a type II direction. By extending bases in each slot the full tensor is a sum of products of such slices in their respective spans. Use all interior lengths simultaneously for proportionality and take traces, the radical part being nilpotent. For (13) only the two arrow slots are needed, by (12). As in [P, §4], all these trace relations, and the vanishing with an outer $(0,1)$ arrow and a designated stationary slot, lift with a full $Y^{H-1}$ block. Consequently they are valid leading relations in the moving argument. In (13) the step weight is $aH+2+(d-2)=p$. No relation on an individual matrix coordinate is imposed on the formal words.

At a surviving order the flow on edge $q,q+1$ is constant and nonzero. For $4\le q\le H-3=d-1$ the calculation of [P, §5] therefore gives one scalar $\kappa\in k$ with
```math
                   0\ne\mathcal F=\kappa(h_q+h_{q-1}).            \tag{14}
```
In this range the stationary vertices in the last case of [P, (11)] are $q,q-1$, both interior. All cases with a remaining $(0,1)$ arrow use lengths at least two and have a stationary slot, since $a>2$.

It follows by subtraction that the $h_j$ for $3\le j\le d-1$ are equal in $k$ within each parity. The symmetry $j\leftrightarrow H-j$ exchanges the two parities in this interval. Their common residue is nonzero by (14). It cannot equal one, since that would give $b\equiv d-1$ and contradict [T, (2)] as in §4. In particular the actual integer $h_4$ is greater than one.

Finally take $q=3$. In the notation of [P, §5] the cases $P=Q'=1$, $P=1,\ Q'=2$, and $P=2,\ Q'=1$ are unchanged: in the second case at $i=2$ the sole crossing has its second outer arrow of counts $(0,1)$ between lengths $H-4$ and 3. For $P=Q'=2$ the contribution with $i=3$ is $\kappa h_3$. At $i=2$ we must **not** assume the outer product is nonzero. The only crossing has both arrows of counts $(0,2)$, with intermediate length $H-4=d-2$ and all triples stationary at 2. It vanishes by (13). Thus $\mathcal F=\kappa h_3$, contrary to (14) at $q=4$ since $h_4\ne0$ in $k$. This proves the theorem.

The argument singles out the algebra acting on the tangent space, not the tangent space as a square-zero quotient of the special radical. In particular it does not assert that every nonprincipal tangent action realizes a stopping order.
