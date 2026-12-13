# A determinant budget for the isolated trace

> **导读。** 迹校正不是免费的。校正系数每增加一，最长链和切向商共用的维数预算就要少一。证明在有零因子的系数环上做，不作分母消去。特征 223 的厚度 50 若有四个孤立方向和一条最长链，校正必为零，切向维数模 446 恰为 98。这里只给必要条件，既未排除此分支，也未证明有实现。研究稿，未经同行评议。

## 1. Statement

We study the first Frobenius test on radical-valued points of smooth commutative formal groups over a finite field, with all pullbacks and a single finite flat transfer. Both radicals have zero 50th powers, and the characteristic is 223. A transfer is non-invisible if it imposes a new condition on tangent maps. On formal Jacobians this is the relative $K_0$ pushforward test.

**Theorem.** On a split local component carrying a nonzero crossing, in the notation of [D: Two adjacent cuts](two-adjacent-cuts-and-the-last-joint-packet.md), §1, suppose the geometric special fibre has exactly four independent socle directions modulo the square of its radical. If there is just one longest chain on the active ideal, then
```math
       k_V\equiv98\pmod {446},\qquad
       2\le s\le u\le4,\qquad u\ge3,\qquad
                      \operatorname{rank}\ge1230 .                 \tag{1}
```
If $u=3$, necessarily $k_V=98$. The rank bound is for the component. No existence statement is made.

Here are the parameters. Over the algebraic closure $k$ the special fibre has radical $\mathfrak b=V\oplus V'$ with active indecomposable ideal $V$, socle $S$, and distinguished $x\in V$. Write
```math
 H=25,\quad d=23,\quad l=26,\quad a=8,\quad
 O=S/(S\cap\mathfrak b^2),\quad e=\dim O,\quad
 C=x^{d-1}V,\quad h=\dim C .
```
Thus $h$ counts the longest chains of multiplication by $x$ on $V$. In the theorem $e=4,\ h=1$. By [D] the fourth joint packet on $C$ is nonzero. At $h=1$ this gives a nonzero scalar, so some type I pair is invertible by [Long stationary runs](long-stationary-runs-or-an-exact-pair-of-zero-divisors.md), §4.

In §§2–3 we work more generally, assuming such an invertible pair but allowing other $e,h$ at this numerical stop. Our inputs are the identities in:

* [J: Joint stationary slots](joint-stationary-slots-and-the-isolated-dimension.md), §§2–4;
* [E: An embedding-dimension cost](an-embedding-dimension-cost-for-isolated-directions.md), §§2–5;
* [I: The filtration ideal](the-filtration-ideal-excludes-two-isolated-directions.md), §§2–3;
* [L: Three isolated directions](three-isolated-directions-force-a-single-longest-chain.md), §§2–5;
* [P: Polarizing the trace](polarizing-the-trace-excludes-three-isolated-directions.md), §§2–6.

We use their local calculations, not their conclusions under smaller bounds on $e$. In particular we will specify the scalar powers required.

The endomorphism algebra of $V$ as a special-fibre module acts on $\mathcal T=V/V^2$ through a commutative local algebra with this regular module and $1=[x]$. Write
```math
 k_V=\dim\mathcal T,\quad \mathfrak m=\operatorname{rad}\mathcal T,\quad
 s=\dim\mathfrak m/\mathfrak m^2,\qquad
 J=(c_\delta:\delta\text{ of type II}),\quad
 U=\mathfrak m/\mathfrak m J,\quad u=\dim U .
```
The multipliers $c_\delta$ lower the filtration by the images $\mathcal T_i$ of $\ker(x^i|_V)$; $\mathcal T_1=0$, $\mathcal T_{23}=\mathcal T$ and the dimensions of grades $i$ and $25-i$ agree, by [E, (2),(4)]. In particular $k_V=2\dim(\mathcal T/\mathcal T_{12})$.

## 2. Trace correction with more than one longest chain

Use the commutative graded coefficient ring $R_*$ of [E, §2] with its cubic $f$. All vector spaces in identities are extended to this ring. The isolated product $B_o$ is multiplication by $o$ on $O$ for the degree-one product from [P, §2]. Put $\ell(o)=\operatorname{tr}B_o$. Let $\eta$ be the quadratic isolated component of the lift $\hat x^H$. Then
```math
 \ell(\eta)=b f,\qquad
              (6-2H)b=H(k_V-2-2e)+6(e+1)\quad\text{in }k         \tag{2}
```
by [J, (9)–(10)]. We claim that
```math
                       \ell B_\eta=f\ell.                        \tag{3}
```

Here are the details of the extension from $h=1$ in [P]. Write $\sigma$ for the first coefficient of $\hat x^{H-1}$, $W:C\to O$ for the degree-one map of [J, (9)] and $w=W(x^d)=\operatorname{pr}_O\sigma$. The active tangent multiplier $A(\sigma)$ is zero by [E, (8)]. The active actions $P(o)$ on $C$ are strictly triangular, with
```math
  B_o W=W P(o),\qquad P(Wt)=0,\qquad
      L_C=f1_C-P(\eta)=R'W .                                     \tag{4}
```
Here $R'$ is the degree-two map of [J, (9)]. In particular $\ell(Wt)=0$ for each $t\in C$: indeed $B_{Wt}=W M_t$ with $M_t(o)=P(o)t$ and $M_t W=0$.

For $v\in V$, let $E([v])=\operatorname{pr}_O D_\sigma v$, with $D$ the type II operation of [P, §2]. This equals the quadratic isolated coordinate of $\hat x^{H-1}\tilde v$ as in [P, (5)]. The polarized trace in [P, §3] still gives
```math
                     \ell E(\mathfrak m)=0 .                      \tag{5}
```
Indeed the scalar in [P, (6)] is zero on $\mathfrak m$ by [E, (5)–(6)] for all $h$. The coefficient-of-the-parameter calculation [P, (8)] keeps the multiplier fixed, uses the same length multiplicities under a commuting unit and reads only the trace on $O$ after the scalar disappears. None of these uses $B_w=0$.

Apply [P, (4)] to $o,\sigma,x$. In the notation there $\phi(\sigma,x)=-f$, and projection to $O$ gives
```math
  (B_\eta-f1_O)o=E(\alpha(o))+w\,\phi(o,x)
                         +B_w\operatorname{pr}_O D_o x .           \tag{6}
```
The extra last term is retained: the external part of $D_o x$ lies in the external socle and need not have zero isolated projection. The active part of $D_\sigma x$ is in $V^2$ since $A(\sigma)=0$. Applying $\ell$ gives (3) by (5), $\alpha(o)\in\mathfrak m$ and $\operatorname{im}B_w\subseteq\operatorname{im}W$.

The product on $O$ is associative by [P, §2]; that proof needs only two independent socle vectors, present here. Thus $\operatorname{tr} B_\eta^i=b f^i$ for every positive $i$. If $e+1<223$ and $f^{e+1}\ne0$, Newton's identities through $e+1$ give
```math
          b\in\{0,\ldots,e\},\qquad
                   \det(1+zB_\eta)=(1+zf)^b                       \tag{7}
```
with $b$ now represented by this integer. In particular no lifting of eigenvalues through a nilpotent ideal is needed.

## 3. A projected cofactor identity

**Budget lemma.** If $e+1<223$ and $f^{e+2}\ne0$, then
```math
                           u+h+b\le e+1 .                         \tag{8}
```

Put $F=O\oplus k$, $r=e+1$. Use the degree-one matrix
```math
                  A_0=[\,\alpha\ \ c\,]:F\to U
```
of [I, §2]. It satisfies $f^u\in I_u(A_0)$ and $u+h\le r$ by that proof: the triangular action on $U$ has diagonal $f$, and the columns of $W$ lift to columns of $W':C\to F$ killed by $A_0$. The required nonzero power in the minors argument is exactly $f^{r+1}$. Also $f^h\in I_h(W)$ by (4). Here $I_j$ denotes the ideal of $j$-rowed minors.

The operation of $D_o$ on $S$ induces $T_o$ on $F$ as in [P, §5]: the quotient is by $\psi\mathfrak m+(S\cap (V')^2)$, with $\psi:\mathcal T\to S\cap V$ from [E, (2)]. Its last column is zero and the projection $\pi:F\to O$ intertwines $T_o$ and $B_o$. The multiplicativity in [P, §2] yields
```math
                 A_0 T_o=M_{\alpha(o)} A_0 ,
```
where $M_{\alpha(o)}$ on $U$ is strictly triangular. These statements require no dimension-three assumption. Set $T_*=1+zT_\eta,\ B_*=1+zB_\eta$, for a formal parameter $z$. We have
```math
     \det T_*=\det B_*,\qquad \pi T_*=B_*\pi,\qquad
                  \bigwedge\nolimits^u(A_0 T_*)=\bigwedge\nolimits^u A_0 .
                                                                    \tag{9}
```

Let $d_*=r-u$ and let $w_*\in\bigwedge^{d_*}F$ be the contraction of a volume vector by the $u$ rows of $A_0$, with fixed bases. From (9) and naturality of contraction,
```math
                   (\bigwedge^{d_*} T_*)w_*=(\det T_*)w_* .
```
Every column of $W'$ wedges to zero with $w_*$: contract the zero wedge of that column with the volume vector by the rows of $A_0$. Write $\omega'$ for the wedge of all $h$ columns of $W'$, and $\omega=(\bigwedge^h\pi)\omega'$.

For any coordinate $\Delta$ of $w_*$ we can therefore write
```math
          \Delta\,\omega'=\sum_I b_I\,\iota_{\lambda_I}w_* ,
            \qquad \lambda_I\in\bigwedge^{d_*-h} F^*.             \tag{10}
```
Indeed contract $w_*$ by $d_*$ coordinate covectors giving $\Delta$, then wedge on the left successively by the columns. Move each wedge through the contractions by the exterior anticommutator. The term with the wedge reaching $w_*$ is zero, and all other terms remove one contraction and introduce a scalar pairing. This also shows why no division by $\Delta$ is involved.

For each term on the right, (9) gives
```math
 \begin{split}
 (\det B_*)\,(\bigwedge^h B_*^{-1})(\bigwedge^h\pi)
                        \iota_{\lambda_I} w_*
   =(\bigwedge^h\pi)\iota_{(\bigwedge^{d_*-h} T_*^*)\lambda_I} w_* .
 \end{split}                                                       \tag{11}
```
The inverse is taken over formal power series. The right side has degree at most $d_*-h$ in $z$. Apply (11) to the sum in (10). By (4), $(\bigwedge^h B_*^{-1})\omega=\omega$, since $1+zP(\eta)$ is unitriangular. Hence
```math
                    \deg_z\big((1+zf)^b\Delta\,\omega\big)
                                  \le d_*-h .
```
This argument does **not** assert that $T_*$ preserves the lifted column space of $W'$; only the projected equality is used. If $b>d_*-h$, the coefficient in degree $j=d_*-h+1$ gives $f^j I_u(A_0)I_h(W)=0$, since the binomial coefficient is a unit. It follows that $f^{j+u+h}=f^{e+2}=0$, a contradiction. This proves (8).

## 4. Four isolated directions and one longest chain

Here $h=1$, so there is a coefficient ring with $f^6\ne0$ by [L, §2]. More precisely, two radical stationary actions kill a stationary trace there by the kernel calculation, and one kills a trace with the extra nonstationary cubic. Thus at least seven scalar slots remain, six testable with one reserved. This uses the invertible pair and $h=1$, not $e=3$.

Put $e'=4-b$. We have $1\le s\le u\le e'$. Equation (2) gives
```math
              25(k_V-2-2e')+6(e'+1)=223\,c_0
```
with $c_0$ positive even, using positivity and evenness of $k_V$. Since $c_0\equiv-3(e'+1)\pmod {25}$, the possibilities are
```math
 \begin{array}{c|cccc}
   e'&1&2&3&4\\ \hline
   k_V\bmod446&396&148&346&98
 \end{array}                                                       \tag{12}
```
with least positive representatives.

Let $B=\mathcal T/\mathcal T_{12}$, of length $k_V/2$. If $s=1$, the algebra is $k[y]/y^{k_V}$, and $u\le4$ forces $J\supseteq(y^4)$. Since $J^{11}\subseteq\mathcal T_{12}$, the length is at most 44, impossible. For $u=s=2$ it is at most 66 by [I, §3]. For $u=3$, it is at most 166 when $s=3$ by the proof in [L, §§4–5], and at most 132 when $s=2$ by [P, §6]. To be precise in the three-generator case: length at least 167 first forces no relation through degree three since a cubic removes at least 120 of the 286 monomials. The first run in [L, §5] leaves at most 220. A quartic now reduces this to 164. The two further runs give at most 165, so the unconditional bound used here is 166.

Thus $e'=1,2,3$ are all impossible. In the case $u=3$, (12) now gives $k_V=98$. The rank is at least $1+e+Hk_V/2$ by [J, §6].

Finally suppose $s=u=2$ and $k_V\ge98$. Then $B$ has length at least 49 and its eleventh radical power vanishes. There is no relation of degree at most five in its associated graded algebra: even a quintic would remove at least $\binom72=21$ of the 66 monomials. This holds also before quotienting by $\mathcal T_{12}$, and $\mathcal T_{12}\subseteq\mathfrak m^6$.

Apply the single-descent criterion [L, (8)–(10)] with two generators, which suffices there since $g_iY_j=g_jY_i$ still gives a common factor. The same induction works through degree five. Explicitly, with $i=3,7$, we have $\mathcal T_i\subseteq\mathfrak m^6$, and for three steps
```math
                         23-6-3(5-1)=5<i+3 .
```
Therefore $J^3\mathfrak m\subseteq\mathcal T_{18}$ and $J^3\mathcal T_{18}\subseteq\mathcal T_{14}$. Two further steps and $\mathfrak m^2=\mathfrak m J$ give $\mathfrak m^9=\mathfrak m J^8\subseteq\mathcal T_{12}$. The length of $B$ is at most 45, a contradiction. This proves (1). $\square$
