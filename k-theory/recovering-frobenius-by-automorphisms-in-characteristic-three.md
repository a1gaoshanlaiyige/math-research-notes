# Recovering the Frobenius truncation from automorphisms in characteristic three

> **导读**　在三元域上，同阶完全忠实性从顶次数 5 开始就彻底失败。可是若允许先在长盘上记录可逆换元，再取一个较短的商，仍然能精确恢复各阶 $3^r$ 的同态。最短长度不同于把大素数公式原样代入 3。
>
> 本文给出两个锐阈值。关键是两个检验发生在相同次数时，回到常斜率的原方程，将冲突的系数分到两个不同本征空间。本文为未经同行评议的研究稿。

## 1. Results and notation

Let $k=\mathbf F_3$, $I=Tk[T]/T^{N+1}$, $\Gamma_N=\operatorname{Aut}_k(k[T]/T^{N+1})$. Take smooth commutative formal Lie groups of finite dimension over $k$. An order-$s$ bud is taken through total degree $s$. Use the following earlier results:
* [*Sharp buds*, §2](sharp-buds-for-supersingular-abelian-varieties.md), denoted [B], gives the classification of bud maps using $V$, with $V\gamma(T)=\gamma(T^3)$ on typical curves. Write $\mathcal M$ for their module. We have $FV=VF=3$; $H$ denotes the operator induced by $F$ on $\mathcal M/V\mathcal M$.
* [*Sharp disk lengths*, §§2–3 and 6–7](all-frobenius-layers-from-prime-field-automorphisms.md), denoted [A], supplies the formal defect calculation and two lattice constructions. We will indicate where the calculations work at 3 and where corrections are needed.
* [*Which disks recover formal group maps?*](which-disks-recover-formal-group-maps.md), denoted [D], motivates the elimination. Its digit theorem assumes $p\ge5$ and is **not** invoked here.

Put $A=3^{r-2},\ M=9A=3^r,\ P=3A,\ e=\lfloor A/3\rfloor$, for $r\ge2$.

**Theorem.** The least top degree $N\ge M$ such that every additive $\Gamma_N$-equivariant map $G[I]\to G'[I]$ induces a map on the disk of top degree $M$ coming from an order-$M$ bud map is
```math
 \begin{array}{ll}
 N_1=M+2A+2e&\text{without restriction},\\
 N_0=M+2A&\text{if 2 is not an eigenvalue of the source }H .
 \end{array}
 \tag{1}
```
These are uniform over the indicated sources and all targets. Both bounds are sharp even for comparing isomorphism classes. The length of the disk is one more than the displayed number.

The filtration used to take the quotient is intrinsic: for $j\ge2$ the images of $U_i-1$, $U_iT=T+T^i$, $i\ge j$, generate $G[I^j]$, by applying them to curves lifting a tangent basis and reading successive leading terms. Consequently the assertion persists at larger $N$. The bud map obtained is unique by its values on the coordinate curves. Conversely it extends uniquely to the cutoff by [B, (2)], since $M\le N_0\le N_1<3M$.

Here “induces” cannot be dropped. In characteristic three, evaluation on the disk itself is fully faithful for all such groups exactly at $1\le N\le4$. In characteristic two it is fully faithful precisely at $1\le N\le2$. We give the short proofs in §7.

## 2. The range of possible low errors

Fix $N=N_0$ or $N_1$ with the indicated hypothesis, and an equivariant additive map $\phi$. We claim it already agrees with a bud map through degree $6A$.

We recall the argument to make the use of the small characteristic transparent. A typical tangent basis $\gamma_i$ gives coordinates $(X_i)\mapsto\sum_i\gamma_i(X_i)$. Write
```math
 \gamma_i(X)+\gamma_i(Y)-\gamma_i(X+Y)=\sum_j\gamma_j(C_{ji}(X,Y)).
```
The carries have order at least three and contain both variables. Use curves $\delta_i$ lifting $\phi\gamma_i(T)$; by tame scaling only odd exponents occur in the typical coordinates. Form the formal defects
```math
 D_i(X,Y)=\delta_i(X)+\delta_i(Y)-\delta_i(X+Y)
                                    -\sum_j\delta_j(C_{ji}(X,Y)).
```
Their vanishing through any order is equivalent to a bud map at that order by collecting equal basis indices; each subsequent carry raises the order of the higher input. To test by parameters $f,g,f+g$ there is a formal expression vanishing modulo $T^{N+1}$ with the same first homogeneous part as the defects. Namely use
```math
 D_i(f,g)-\sum_j E_j(T,C_{ji}(f,g)),\qquad
 E_i(Z,U)=-D_i(Z,U)+\sum_j E_j(Z,C_{ji}(Z,U)).
```
The recursion converges by order since all monomials are divisible by $U$; $\phi\gamma_i(u)=\delta_i(u)+E_i(T,u)$ for $u\in I^2$, by descending induction. This is [A, (6)–(8)].

If the first failure is a power $n=3^s$, its leading form in some coordinate is a nonzero multiple of $h(X,Y)^{n/3}$, with
```math
 h(X,Y)=-X^2Y-XY^2 .
```
Indeed lift the preceding bud map on typical curves to typical series. Its error on $F$ lies in $V^{s-1}$ since it commutes with $V$ and $VF=3$ modulo $V^s$; the same holds on the higher iterates. The first Witt carry gives the displayed term, higher carries are too late, and changing a digit of degree $n$ has zero additive difference. This is detected by $f=g=T$ since $h(1,1)=1$.

Otherwise the preceding bud map extends uniquely by one degree by [B]. The first error is a nonzero multiple of $X^n+Y^n-(X+Y)^n$, with $n$ odd. Use the notation
```math
 [t]_3=3^{v_3(t)},\qquad a=[n]_3,\quad b=[n-a]_3,\quad
 D=n+a+b,\quad L=n+2a.
 \tag{2}
```
Here $n$ is an **index**, meaning odd and not a power of three. For $f=T,\ g=(1+z)T$, the leading polynomial in $z$ has order $a+b$: in the binomial expansion the first contributing exponent is the sum of the two lowest digit powers, whose coefficient is multiplied by $1-2^{-1}\ne0$. By [A, (9)] this detects a failure by degree
```math
            n+a+b+v_3((a+b)!)\le n+3(a+b)/2.
 \tag{3}
```
That interpolation bound uses just the base-three divided difference at $z_i=T\sum_j i_jT^j$ for the digits $i_j$ of $0\le i\le a+b$: the denominator valuation is $a+b+v_3(i!(a+b-i)!)$, and the normalized divided difference is a unit.

For $n\le6A$ we have $a,b\le A$: otherwise $b=P$ and $n-a$ is an even positive multiple of $P$, impossible. Thus (3) is at most $9A$. This proves the claim.

## 3. The first two carry terms

The order-$6A$ map extends uniquely to order $M-1$ by [B]. For **each** typical source curve $\gamma$ choose a typical lift $\tau_\gamma$ of its image under that extended map. Define
```math
 \rho_\gamma(f)=\phi(\gamma(f))-\tau_\gamma(f).
```
This takes values in order $>6A$, where the group law is ordinary in the target typical coordinates since $3(6A+1)>N$. Adjust the digit of $\tau_\gamma$ at $M$ to arrange
```math
                \rho_\gamma(T)=\delta_\gamma(T)
                    =\sum_{6A<n\le N} x_n(\gamma)T^n
 \tag{4}
```
with indices only. The $x_n$ are linear maps $\mathcal M/3\mathcal M\to W$, where $W$ is the target tangent space. Indeed the additivity discrepancy of the chosen typical lifts is in $V^r$ and can contribute only at $M$, which has been removed. On parameters $f$ we know $\rho_\gamma(f)=\delta_\gamma(f)$.

The difference $F^j\tau_\gamma-\tau_{F^j\gamma}$ lies in $V^{r-1}$ by the same $VF$ argument as in §2. In the Witt sum formula [B, (4)] its only possible contribution is the first one, of the form $U(\gamma) h(f,g)^P$. All higher ones have order at least $9P$. In particular for parameters $f,g,f+g$ we have
```math
 \delta_\gamma(f)+\delta_\gamma(g)-\delta_\gamma(f+g)
             +U(\gamma)h(f,g)^P=\sum_{j\ge1}\rho_{F^j\gamma}(S_j(f,g)),
 \tag{5}
```
where $S_j$ are the homogeneous Witt carries of degree $3^j$. On $u\in I^2$ the corresponding recursion is
```math
 \rho_\gamma(u)=\delta_\gamma(T+u)-\delta_\gamma(T)
                    +\sum_{j\ge1}\rho_{F^j\gamma}(S_j(T,u)).
 \tag{6}
```
Indeed $h(T,u)$ has order at least 4, and $4P>N$. Iterating (6) terminates because each new argument has strictly larger order.

Take $f=T,\ g=(1+Tw)T$, with $w=c+dT+v_2 T^2+\cdots$. Set
```math
 P_n(w)=T^n\big(1+(1+Tw)^n-(2+Tw)^n\big),\qquad
                 h(1,1+Tw)=1-T^2 w^2.
```
Subtracting (5) at $w=0$ from its value at $w$ gives
```math
 \sum_n \big(x_n P_n(w)+ t_n x_n F\, T^{L+2a}w^{2a}+R_n(w)\big)=0,
                      \qquad t_n=n/a\bmod3 ,
 \tag{7}
```
where $R_n$ has order at least $L+4a$ and is zero if $x_n F=0$. The unsubtracted equation at $w=0$ is
```math
 U T^M = \sum_n \left(
 t_n x_n F\,T^L+
 \big(\tbinom{t_n}2 x_n F-t_n x_n F^2\big)T^{L+2a}+R_n^0
 \right)
 \tag{8}
```
with the same remainder bounds. These equations are taken modulo $T^{N+1}$, on all $\gamma$. Composition on the right by $F$ is denoted by juxtaposition.

For clarity, in (6) the first binomial contribution on $u=T^3(1-T^2w^2)$ is $t_n T^L(1-T^2w^2)^a$. The second has order $L+2a$. The first iterated carry $h(T,u)$ starts with $-T^5(1-T^2w^2)$, accounting for the minus on $x_n F^2$. Subtracting at zero raises the order of both latter contributions by at least $2a$. Everything else has order at least $L+4a$, since the next iterated argument has order at least 7 and $S_2$ has order at least 9. Finally $h(f,g)^P=T^M$ in range. This proves (7)–(8).


## 4. Odd and even leading rows

Use the following changes of columns in (7); terms above the cutoff may be dropped. For $a<b$ put $m=(n-a)/b\bmod3$. For positive $\ell$ the coefficient of $(Tw)^\ell$ inside $P_n/T^n$ is $\binom n\ell(1-2^{n-\ell})$. Hence only **even** $\ell$ occur. Expanding by ternary digits gives leading degree $D$ with coefficient $c^2/2$ if $a=b$, and $mc^2/2$ otherwise. We distinguish three cases.

* **Repeated**, $b=a$. Keep $P_n$, with leading degree $D=L$. Leave its carry term in (7) for later.
* **Adjacent**, $b=3a$. Keep $P_n$, with leading degree $D=L+2a$, and take a second column
```math
          Q'_n=P_n+mT^{L+2a}w^{2a}
                    \quad\text{with coefficient } y_n=m^{-1}x_nF .
 \tag{9}
```
  Its leading degree is $C=L+3a$, with coefficient function $mcd$. Indeed the term at degree $D$ cancels; the next coefficient is $mcd/2+2mcd=mcd$ in $k$.
* **Separated**, $b>3a$. Keep the carry column $T^{L+2a}w^{2a}$, with leading degree $K=L+2a$ and coefficient $x_n F$. Set
```math
 \begin{gathered}
 v=b/3,\quad d_0=n-a+b=D-2a,\quad
 n_1=d_0-v+a,\quad n_2=d_0+v-a,\\
                 P'_n=m^{-1}P_n+P_{n_1}-P_{n_2}.
 \end{gathered}
 \tag{10}
```
  Replace $P_n$ by $P'_n$. The indices satisfy $n<n_1<n_2$, with lowest digit powers $a,v$ and $a,a$ respectively. In particular these replacements of pure columns are triangular.

To compute the leading row in (10), divide by $T^D$. Through degree $v+a$ the result is
```math
 \tfrac12 (w^b-w^v)w^a+
 \tfrac12 T^{v-a}(w^{2v}-w^{2a})
                 +\epsilon T^{v+a}w^{4a},\qquad \epsilon\in k .
 \tag{11}
```
Indeed the digit at $v$ in $n_1$ is $-1$ in $k$, and $n_2/a\equiv-1\bmod3$. The only extra possible contribution in the second index at exponent $2v+a$ is odd, so vanishes. In the last index the next even exponent after $2a$ is at least $4a$. In the first index $2b-(a+b)>v+a$. This proves (11). The coefficient at $T^v$ cancels since $-cd/2-cd=0$; at $T^{v+a}$ the coefficient is $-d^2-cv_2+\epsilon c^4$. Thus the leading degree is
```math
                       I_n=d_0+v+3a ,
 \tag{12}
```
and its leading coefficient function is nonzero at $c=0,d=1$.

Call the pure columns just described and the adjacent and separated carry columns the **normalized columns**. An active column means one with a nonzero coefficient map on $\mathcal M/3\mathcal M$. We need two observations about the unlisted terms of (7) and (8).

1. If $x_n\ne0$ at a repeated index, then either its own pure column is active at $L$ or a separated column (10) with $n_2=n$ is active at $L+2a$. These are the only ways its raw $P_n$ coefficient can occur. In the second case (12) is precisely $n+4a$. Thus its unlisted carry at $L+2a$ cannot precede the first active normalized column.
2. Every nonzero remainder starts strictly later than the first active normalized column: use observation 1 for repeated indices, and (9) or the separated carry column for the others.

Suppose the smallest active leading degree $z$ is at most $N$. It cannot be odd. Indeed the ordinary odd degrees $D$ for repeated and adjacent indices and $K$ for separated indices are pairwise distinct: their lowest nonzero digit is respectively 1, 2 and 2, at $a=[z]_3$, and in the last two cases $n=z-4a$ distinguishes them. The odd degrees (12) are also pairwise distinct: recover $a=[z]_3/3$, $v=[z-3a]_3$, then $d_0$ and $n$. Here $d_0$ is divisible by $3v$, and $v\ge3a$. An unlisted carry tying at $z$ requires an active (12) there by observation 1. All terms other than (12) in this odd row are multiples of $c^2$. Hence setting $c=0,d=1$ first eliminates (12) and any such tie, and then $c=1$ excludes the sole remaining possibility.

## 5. Even collisions and the endpoint

The candidate first row is now $z=C$, necessarily from (9). For every adjacent column here,
```math
                            y_n F=m y_n .
 \tag{13}
```
Indeed its pure column starts at $C-a$ and therefore has zero coefficient. Consequently $x_n=y_n$ up to terms from (10) with $n_1=n$. These terms are killed by right composition with $F$. To see this, any separated index $i$ with $K_i<C$ has $x_iF=0$ because its carry column is absent. The coefficient of its normalized pure column is likewise killed by $F$, by ascending induction on $i$: the only other contributors to the raw pure coefficient have it as their first correction $n_1$, with the same lowest $a$ and smaller $K$. The same reasoning applies to the corrections landing at $n$. This proves $x_nF=y_nF$, hence (13).

Here $n=C-5a$ and $m=C/(3a)-2\bmod3$. At most one of these columns has $m=-1$: all with $3a<[C]_3$ have $m=1$. A single active column is impossible by its $mcd$ test in (7). If there are several, choose the largest $a$ among active columns with $m=1$. Then $L=C-3a$ has lowest digit 2 at $3a$, so $L\ne M$.

Read (8) at this $L$. Among the leading terms only $x_nF$ can contribute:

* A repeated leading degree has lowest digit 1.
* A separated leading term with parameter $a'$ requires $3a'\mid L$, so $a'\le a$ and its carry column would begin at $L+2a'<C$.
* An adjacent leading term likewise has $a'\le a$; for $a'<a$ its column (9) would start earlier than $C$.

Among second terms only an adjacent one can contribute, since a repeated or separated carry there requires an active column at or before $L$. Such an adjacent term has $a'\mid L$ and $L+a'\ge C$, whence $a'=3a$; its row (9) is at the same $C$. If active, this term is $-x_{n'}F^2$ with $m'=-1$ by maximality. Consequently (8) equates a nonzero $+1$ eigenvector for right composition by $F$ with zero or a $-1$ eigenvector, by (13). This is impossible. We have proved that **every normalized column of leading degree at most $N$ is inactive.**

For $6A<n<M$ the following bounds apply. Repeated indices have $a\le A$ and $D\le M+2A$. For $a<b$ one has $b\le P$ and $d_0=n-a+b\le M$, since $M$ is divisible by $b$. For adjacent indices $D=d_0+2a\le M+2A$ and $C=d_0+3a\le M+A$ unless $a=A$, which gives just
```math
                             n_*=M-2A .
 \tag{14}
```
For separated indices $v\le A$, $3a\le A$, so (12) is at most $M+2A$ and $K<I_n$. By triangularity all low $x_n$ vanish, except possibly $x_*=x_{n_*}=y_{n_*}$ with $x_*F=-x_*$. Such a map kills $V\mathcal M$ by $FV=3$, hence factors through the tangent space. When $H$ has no eigenvalue 2 we are done with the elimination.

Without this hypothesis, take $N=N_1$ and read (8) at $L'=M+2A=11A$, with lowest digit 2 at $A$. A first term cannot come from a repeated index. The other cases have $3a'\mid L'$. A separated carry would therefore already have been tested by $L'+2e$. An adjacent column must have $L'+3a'>N_1$. The only possibility is $r\ge3$ and $a'=e$, with
```math
                  n'=L'-2e=31e,\qquad m'=1.
```
Its pure row is at $N_1$; no correction $n_1$ from (10) lands at it since such a correction has $m'=-1$. Hence $x_{n'}=y_{n'}$ and $x_{n'}F=x_{n'}$. A second term in (8) at $L'$ must come from an adjacent index, with $a'\mid L'$ and $L'+a'>N_1$, forcing $a'=A$ and index $n_*$. Thus $x_* F^2$ is zero or equals $x_{n'}F$. The opposite eigenvalues force $x_*=0$.

Finally $U=0$ by (8) at $M$, since every term there comes from a lower index. On a typical tangent basis the lifts $\tau_\gamma$ define a coordinate map through $M$ agreeing with the preceding bud map; its only possible defects at degree $M$ are $U(\gamma)h^P$ by (5)'s Witt calculation (on the carries one needs only the preceding bud). Hence this is an order-$M$ bud. Its evaluation agrees with $\phi$ on parameters and thus everywhere by the filtration in §1.

## 6. Sharpness

We use the two integral lattices from [A], but the maps must be checked at the new cutoffs. We write a row of typical tangent generators as $\gamma$. The same-index Witt relations present the disk group, with carries expanded in these generators. Indeed they hold in the disk; conversely they impose additivity in each argument modulo the next layer, giving an upper bound by the tangent dimension on each graded piece, and evaluation attains it. One may expand integral combinations of typical curves successively in $V$ before evaluating at the argument. Corrections taking values in orders $>N/3$ are killed by 3, and we use ordinary tangent coordinates there. Below $\Delta b(f,g)=b(f)+b(g)-b(f+g)$.

### No tangent restriction

Work through $N=N_1-1$. Take height-one Cartier modules $\mathbf Z_3$ with
```math
 F=2,\quad F'=2+c_0 3^{r-1},\quad c_0 2^{r-1}\equiv2\bmod3,\quad V=3/F,\quad V'=3/F'.
```
The order-$M$ buds differ, since the two $V$ scalars on $\mathbf Z/3^{r+1}$ differ at valuation $r$. For the tentative replacement $\gamma(f)\mapsto\gamma'(f)$, the primed Witt carry minus the replaced old carry is $2\gamma'(h^P)$, where $h=h(f,g)$, by $3=VF$. Higher carries are too late to be affected.

For $f=uT+vT^2+wT^3+\cdots$ define, through degree 11,
```math
 d_2(f)=(1-u^2)v,\qquad
 \Phi(f)=T^6 f+2u^2 vT^{10}-
                  (uv^2+2(1-u^2)w)T^{11}.
```
This equals $f^7$ on parameters. For $u=0$ equivariance under $z=sT+tT^2+\cdots$ follows by comparing the last coefficient, where the error is $(1-4)vst=0$. Direct expansion gives
```math
 \Delta\Phi=2(T^6 h-h^3),\qquad \Delta d_2=-[T^4]h.
 \tag{15}
```
In fact the fourth and fifth coefficients of $h$ are $\Delta(u^2v)$ and $\Delta(u^2w+uv^2)$, and $[T^3]h$ equals its own cube. The power $\Phi(f)^A$ is defined in the required precision since $N<12A$.

If $r=2$, put $B(f)=\Phi(f)^A$. If $r\ge3$, let $J(f)$ be the linear map which equals $f^{31e}$ on parameters, namely
```math
 J(f)=uT^{31e}+vT^{32e}+wT^{33e}+([T^4]f+v)T^{34e}.
```
This follows from $31=27+3+1$ and $N=35e-1$. Its equivariance holds on parameters, hence everywhere by linearity. Set
```math
 B(f)=\Phi(f)^A+2J(f)-4d_2(f)T^{34e}.
 \tag{16}
```
The last term is equivariant, as $34e$ is even and its next possible substitution term has degree $35e$. We claim the assignment $\gamma(f)\mapsto\gamma'(f)+\gamma'(B(f))$ is an isomorphism. The identity to verify for the Witt relations is
```math
                       \Delta B=-2h^P+2B(h).
 \tag{17}
```
Here for $r\ge3$ one has
```math
 \Phi(h)^A=T^{M-P}h^A-2[T^3]h\,T^{33e},\quad
 J(h)=[T^3]h\,T^{33e}+[T^4]h\,T^{34e}.
```
Thus $2J$ cancels the exceptional term and leaves $2[T^4]h\,T^{34e}$, paid for by the last term of (16) using (15). For $r=2$ the exceptional term is out of range. This proves (17); $B$ vanishes on all higher carries. The assignment is triangular with identity on each successive layer, as required.

### A nilpotent tangent operator

Work through $N=N_0-1$. Use [A, (20)] with $p=3$ and scalar parameter $\lambda=1,-1$ respectively. To recall the construction, take the basis $x,Fx,F^2x,y,Fy,V^i x,V^i y$ for $1\le i\le r$, with the indicated shifts, reverse shifts given by $FV=VF=3$, and ends
```math
 \begin{aligned}
 F^3x&=-V^r x+V^{r-1}Fy,&F^2y&=-V^r y+\lambda V^{r-1}Fx,\\
 V^{r+1}x&=-3F^2x+3V^{r-1}y,&V^{r+1}y&=-3Fy+3\lambda V^{r-1}x .
 \end{aligned}
```
The equations $FV=VF=3$ hold also at the ends; both operators are nilpotent modulo 3. The construction and distinction in [A, §7] apply also at $r=2$: on the tangent space $Q$ the order-$M$ bud recovers $H$ and $D_0=V^{1-r}F^3$, since it recovers $F$ modulo $V^r$ by dividing 3 by $V$. One has $D_0 x=Hy$, $D_0 y=\lambda H^2x$, and $D_0 H=0$. Thus the intrinsic composition
```math
 Q/\ker H^2 \xrightarrow{D_0}(\ker H\cap HQ)/H^2 Q
                \xrightarrow{Hz\mapsto D_0z} H^2Q
```
is $\lambda H^2$, distinguishing the buds.

In these tangent bases write $F\gamma=\gamma H+(V^{r-1}\gamma)R$ modulo $V^r$, and likewise with primes. Then $R-R'=HS$ modulo 3 for a matrix $S$, since only the last column changes by a multiple of $Fx$. Use the assignment
```math
 \begin{aligned}
 \gamma(f)\longmapsto\ &\gamma'(f)+\gamma'(f^P)S
       -\gamma'(T^{M-P} f^A-vT^{M+A})S\\
       &+\gamma'(d_2(f)T^{M+A}) SH .
 \end{aligned}
 \tag{18}
```
Use a fixed integer lift of each multiplier; the $f^P$ term is **not** assumed killed by 3. The argument $T^{M-P}f^A-vT^{M+A}$ equals $f^{7A}$ on parameters in this range. For $u=0$ the first change in the factor $T^{M-P}$ after a substitution is at $M$, so its error after multiplication starts at $M+2A$. The weight of $T^{M+A}$ is even and its next term is also out of range. This verifies equivariance.

In the Witt relations the primed replacement of old carries differs from the actual primed carries by $\gamma'(h^P)HS$, exactly the additive difference of the term $\gamma'(f^P)S$. Applied to $h$ and followed by $H$, the corrections on the right have total high-coordinate value
```math
                  (h^P-T^{M-P}h^A)SH
                         =-[T^4]h\, T^{M+A} SH .
```
This is precisely the additive difference of the last term of (18), by (15); the preceding minus term has zero additive difference. Corrections vanish on higher carries. Thus (18) is a triangular equivariant isomorphism. Both examples descend to all shorter disks.

## 7. Full faithfulness at the same top degree

For $k=\mathbf F_3$ and $N\le4$, the only allowed exponents on a typical tangent basis are powers of three. The power obstruction test of §2 at $f=g=T$ therefore settles all these cases. For $N\ge5$ let $n$ be the largest odd integer at most $N$. If $n$ is not a power of three, the rule $f\mapsto f^n$ on parameters extends to the additive linear map
```math
                 f=uT+vT^2+\cdots \longmapsto uT^n+n v T^{n+1}.
```
Indeed $u^{n-1}=1$ there. If instead $n=M=3^r$ with $r\ge2$, take exponent $M-2A$; through $M+1$ its restriction to parameters is linear in the coefficients since the first contribution involving two nonlinear input terms has degree at least $M+2A$. Explicitly expand $(f^A)(f^{3A})^2$: terms with at most one nonlinear input have scalar factors $u^3=u$ or $u^2=1$. Either linear extension commutes with all automorphisms by agreement on parameters, which span $I$. Its value on $T$ contains a nonpower, impossible for a map of additive buds.

For $k=\mathbf F_2$, if $N\ge3$ take $n=N$ when this is not a power of two and $n=N-1$ otherwise. The same two-term linear map works since the only parameter slope is 1. For $N=1$ there is only the tangent space. For $N=2$ take typical tangent curves $\gamma_i$. The automorphism $T\mapsto T+T^2$ minus the identity sends $\gamma_i(T)$ to $\gamma_i(T^2)$, since the carry has order at least three on $(T,T^2)$. Thus a commuting map acts on the second layer by its tangent matrix. Multiplication by 2 then forces commutation with $H$ on the tangent spaces. The coordinate curves lifting the images of $\gamma_i(T)$ define an order-two bud map: the sole carry in degree two is $XY$ times the corresponding column of $H$, exactly the condition just obtained. Its evaluation agrees on the generating curves. This finishes the proof.
