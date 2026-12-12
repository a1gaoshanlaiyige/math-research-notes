# Commutation and the last plateau of a group tensor

**中文导读。** 一个非交换群，价格在参数很小时一定能和同阶交换群分开。这个差别会不会一直保留？答案有两种，而且在非常简单的半直积里就能给出完整判据。把各循环因子的最优权重标在生成元上，一次换序产生的首项只要不降权，进入末平台后就再也看不出这个扭转；反之所有尺度都离交换群的末平台有正距离。阶为 $p^3$ 的模群与 $C_{p^2}\times C_p$ 在奇素数 $p$ 处的分界恰在 $17$，包含二进制的完整判据见表 (4)。

*Internal research note. Equilateral fixed-star prices only. No priority claim.*

## 1. Statement

As in [Plancherel entropy and Sylow subgroups](plancherel-and-sylow.md), put
$$
\begin{aligned}
 T_G&=\sum_{xyz=1}e_x\otimes e_y\otimes e_z,\\
 \Phi_v(G;\lambda)&=\inf_{g_i}
 \left\{\lambda\log F_v\big((g_1\otimes g_2\otimes g_3)T_G\big)
   +\tfrac12\sum_{i=1}^3\log\sum_j s_j(g_i^{-1})^{2\lambda}\right\},\\
 E_\lambda(G)&=\sum_v(\Phi_v(G;\lambda)-\tfrac32\log|G|).
\end{aligned} \tag{1}
$$
Here $\lambda>0$, the $g_i$ are invertible over the algebraic closure of the completion of $\mathbb Q$, $F_v$ is the coordinate maximum norm at finite places and the Hilbert norm at infinity, and $s_j$ are absolute Smith factors or singular values. Use $|p|_p=p^{-1}$ and natural logarithms.

Fix a prime $p$, allowing $p=2$. Let
$$
 G=\Big(\prod_i C_{m_i}\Big)\rtimes\Big(\prod_j C_{n_j}\Big),
 \qquad m_i=p^{a_i},\quad n_j=p^{b_j},\quad
 y_jx_i y_j^{-1}=x_i^{h_{ij}} .
$$
The $x_i,y_j$ generate the respective factors. Use only nontrivial factors and suppose there is at least one. The action is diagonal, with $1\le h_{ij}<m_i$ and $h_{ij}^{n_j}\equiv1\bmod m_i$. Call $(i,j)$ active if $h_{ij}\ne1$, and put $k_{ij}=v_p(h_{ij}-1)$ then; $1\le k_{ij}<a_i$, since the action modulo $p$ has $p$-power order. Let $G_0$ be the corresponding direct product, with trivial action.

For $s\ge2$ set
$$
 F_s(w)=\tfrac12\big((s-1)w+3\log Z_s(w)\big),
 \quad Z_s(w)=\sum_{e=0}^{s-1}e^{-we},\qquad
 \omega_s=\arg\min_{w\in\mathbb R} F_s(w).
$$
The second derivative is $3/2$ times a positive variance. The law $P_s(e)=e^{-\omega_s e}/Z_s(\omega_s)$ has mean $(s-1)/3$, which determines $\omega_s>0$, and $F_s(\omega_s)=3h(P_s)/2$, where $h$ denotes entropy.

**Theorem 1.** With $s$ running over the multiset of all factor orders, write
$$
 L=\sum_s F_s(\omega_s),\qquad
 \Lambda=\max_s\frac{(s-s/p)\omega_s}{2\log p}.
$$
Then $\Phi_p(G;\lambda)\ge L$. Equality holds **if and only if**
$$
 \lambda\ge\Lambda,\qquad
 (p^{k_{ij}}-1)\omega_{m_i}\ge\omega_{n_j}
                 \quad\text{for every active }(i,j).                \tag{2}
$$
If any commutation test in (2) fails, there is an $\epsilon_G>0$ such that $\Phi_p(G;\lambda)\ge L+\epsilon_G$ at every $\lambda>0$.

In particular for $\lambda\ge\Lambda$ the commutation tests are necessary and sufficient for equality of the global prices with those of $G_0$. Indeed
$$
 E_\lambda(G)-E_\lambda(G_0)
 =\Phi_p(G;\lambda)-\Phi_p(G_0;\lambda)
 =\Phi_p(G;\lambda)-L \qquad(\lambda\ge\Lambda).                     \tag{3}
$$
The first equality holds for every $\lambda>0$ by the infinite and good-prime formulas of [Plancherel, §§1–2](plancherel-and-sylow.md). For a nontrivial action the same reference, Theorem 1, gives $E'_{0^+}(G)> E'_{0^+}(G_0)$ on taking $E_0=0$. Thus eventual equality does not imply equality of the curves.

**Theorem 2.** For one active pair put $(a,b,k)=(a_i,b_j,k_{ij})$. Its test in (2) passes precisely as follows:
$$
\begin{array}{c|l}
 b>a-k &\text{always}\\
 b<a-k &\text{never}\\
 b=a-k & b<k,\quad\text{or } b=k\text{ and } p^k\ge16.
\end{array}                                                         \tag{4}
$$
For instance $m=p^2,n=p,h=1+p$ at odd $p$ passes precisely for $p\ge17$. Thus in that range this nonabelian group merges with the abelian comparison for $\lambda\ge1$, whereas the other nonabelian group of order $p^3$ has strictly lower price there by [Two groups of order $p^3$](two-groups-of-order-p-cubed.md). The bound $\Lambda<1$ for odd $p$ follows also from §6. At $p=2$ the action of $C_2$ on $C_{2^a}$ by $h=1+2^{a-1}$ passes for $a\ge3$, whereas inversion fails for every $a\ge2$.

## 2. Saturation over the residue field

Here is a useful general fact about finite places, independent of the group structure. Write $v=v_p$, let $T$ be a concise integral three-tensor over $\mathbb Z_p$ with concise reduction $\bar T$ (all flattenings have full row rank), and take the price (1). Define $\Psi(\bar T)$ by minimizing
$$
 \max_{(i,j,k)\in S}(u_i+v_j+w_k)
 +\tfrac12\left(\log\sum_i e^{-2u_i}
                +\log\sum_j e^{-2v_j}
                +\log\sum_k e^{-2w_k}\right)                       \tag{5}
$$
over real weights and supports $S$ of $\bar T$ in three arbitrary bases over $\overline{\mathbb F}_p$. Here $v_j$ are just weights, not valuations. This minimum exists: normalize each list to have minimum zero. Every index occurs, so bounded objective bounds all weights, and the number of possible supports is finite.

**Lemma 3.** One has $\Phi_p(T;\lambda)\ge\Psi(\bar T)$, with equality for every sufficiently large $\lambda$.

**Proof.** By Smith decomposition each change is an integral basis change with integral inverse, followed by diagonal row expansions and a final isometry. Take the weights in (5) to be $\lambda$ times the logarithms of the respective expansion factors. The unit entries give the lower bound. Conversely lift a minimizing triple of bases to an unramified extension. After multiplying the log norm by $\lambda$, a nonunit entry costs at most the sum of the three weights minus $\lambda\log p$. For sufficiently large $\lambda$ none can beat the displayed maximum. The desired expansion sizes are available by approximation since $p^\mathbb Q$ is dense. $\square$

For (1) the concise-reduction hypothesis follows from the disjoint nonempty supports of the rows of every flattening. We also use the following precise convention on minimizers: we may enlarge the algebraically closed valued field to attain minima, without changing infima, by [Fixed star, §4](fixed-star.md). By [Plancherel, Lemma 4](plancherel-and-sylow.md) minimizing norms are unique up to separate rescalings on the three legs. Cyclic rotation preserves $T_G$ and the penalties, so for a minimizing tuple the same change can be used on all three legs. In fact the three norms coincide after normalizing their smallest expansion, and matrices giving the same norm differ by an isometry on the left. The argument below does not require a choice of minimizer varying continuously with $\lambda$.

## 3. The extremal flag and its commutator

View $T_G$ as the trilinear form $\tau(ABC)$ where $\tau$ extracts the coefficient of the identity in the group algebra. Thus rows list the input elements. We keep the identity coefficient on all three legs to preserve cyclic symmetry. Put $X_i=x_i-1$, $Y_j=y_j-1$. Use ordered monomials
$$
          M_\nu=X^e Y^f,\qquad \nu=(e,f),\quad
          0\le e_i<m_i,\quad 0\le f_j<n_j.
$$
They form an integral basis by triangularity. Write $\nu_*$ for the componentwise maximum; $\tau(M_{\nu_*})=\pm1$.

Choose positive weights $\alpha_i,\beta_j$ linearly independent over $\mathbb Q$ with
$$
 g_{ij}=(p^{k_{ij}}-1)\alpha_i-\beta_j>0
                        \qquad\text{on active pairs},
$$
as is possible by making the $\beta_j$ small. Write $D(\nu)=\alpha\cdot e+\beta\cdot f$. In the residue algebra the powers $X_i^{m_i},Y_j^{n_j}$ vanish. In commuting two adjacent letters use
$$
 Y_jX_i=X_iY_j+(1+X_i)\big((1+X_i)^{h_{ij}-1}-1\big)(1+Y_j).
                                                                    \tag{6}
$$
Every correction raises $D$ by at least $g_{ij}$, with the first correction a nonzero multiple of $X_i^{p^{k_{ij}}}$, by the Frobenius identity. Rewriting terminates even before the power relations are applied: a crossing either deletes a $Y$ or moves it past a nonempty string of $X$'s. With the number of $Y$'s fixed, the list of counts of $X$'s to their right, read from the rightmost $Y$ to the leftmost, decreases lexicographically. Commuting like families among themselves can wait until the end.

In particular, triples of monomials of total $D$ above $D(\nu_*)$ give zero modulo the maximal ideal. Triples summing componentwise to $\nu_*$ give units. In a common minimizing change use Smith decomposition, listing expansions in decreasing order. In the residual input basis, eliminate earlier pivot positions from each successive row and take as its pivot the remaining monomial of **smallest** $D$. Normalize that coefficient to one. Lift these operations integrally: an earlier row is added to a later one, hence after expansion these are still isometries. Denote the integral rows by $U_\nu$, indexed by pivot. Modulo the maximal ideal each is $M_\nu$ plus terms strictly higher in $D$. The componentwise top triples therefore still give units.

Write
$$
 w(\nu)=\sum_i\omega_{m_i} e_i+\sum_j\omega_{n_j} f_j,\qquad
             w_*=w(\nu_*).
$$
The surviving triples admit the common marginal $\pi(\nu)=e^{-w(\nu)}/\prod_s Z_s(\omega_s)$: independently use [Pebody, Theorem 4](https://arxiv.org/pdf/1608.05740#page=3) in each coordinate on three copies of the decreasing law $P_s$, whose means sum to $s-1$. If the expansions are $|d_\nu|$ and $u_\nu=\lambda\log|d_\nu|$, each penalty is at least
$$
             \tfrac12 h(\pi)-\sum_\nu\pi(\nu) u_\nu
$$
by the entropy inequality. The unit triples cost at least the three expected expansions together. This proves $\Phi_p\ge L$. If equality holds, equality in the entropy inequality gives, after one common rescaling,
$$
 \log|d_\nu|=\frac{w(\nu)}{2\lambda},\qquad
 |\tau(ABC')|\le C:=\exp(w_* /(2\lambda))
 \quad(A,B,C'\in\mathscr R),
                                                                    \tag{7}
$$
where $\mathscr R$ is the valuation-ring span of the $d_\nu U_\nu$. In particular a triple of unscaled rows of total $w$ greater than $w_*$ must vanish on reduction.

Suppose the test fails on $(i,j)$. Repeat this argument with $D$ chosen so that $g_{ij}$ is uniquely smallest among active gaps. Namely take $\alpha_i$ close to one, $\beta_j$ just below $(p^{k_{ij}}-1)\alpha_i$, the other $\beta$'s small and the other $\alpha$'s large, with an independent perturbation. In the residue algebra a commutator of any two monomials gains at least $g_{ij}$ over the sum of their weights: the uncorrected terms cancel. Thus
$$
      [U_{Y_j},U_{X_i}]
           = c X_i^{p^{k_{ij}}}+\text{strictly higher terms in }D,
           \qquad c\ne0
$$
in the residue algebra, with row indices here written as monomials. Pair this with $U_{M_{\nu_*}/X_i^{p^{k_{ij}}}}$ by multiplication and $\tau$. The result is nonzero on reduction. But both triples have total $w$ equal to
$$
                w_*+\omega_{n_j}-(p^{k_{ij}}-1)\omega_{m_i}>w_* .
$$
This contradicts (7). Hence equality at even one parameter requires all the tests. If any fail, Lemma 3 now gives the uniform gap $\Psi(\bar T_G)-L>0$.

## 4. Why the scale cannot be smaller

The equality case has another consequence: $\mathscr R$ in (7) is a unital algebra. Indeed it contains the standard lattice since all expansions have modulus at least one. In particular it contains $1$, so $\tau(AB)$ on $\mathscr R$ has norm at most $C$. Its determinant in the displayed basis has absolute value
$$
                 \prod_\nu |d_\nu|^2=C^{|G|},
$$
since the initial pairing is a permutation, and $2\sum_\nu w(\nu)=|G|w_*$. Thus after division by a scalar of absolute value $C$ it is a perfect integral pairing, by the adjugate formula. Now (7) implies $\mathscr R\mathscr R\subseteq\mathscr R$.

We use a small integral test algebra. For $s=p^a$ put $t_s=1/(s-s/p)$, and choose $\pi_s$ of valuation $t_s$. In a diagonal semidirect product all of whose factors have order at most $s$, the lattice on the ordered monomials in the letters $X_i/\pi_s,Y_j/\pi_s$ is an algebra $\mathscr S$. For a factor of order $q\le s$ the power relation on its unscaled letter $X$ is
$$
 X^q=-\sum_{l=1}^{q-1}\binom ql X^l,\qquad
 v_p\binom ql=v_p(q)-v_p(l)\ge(q-l)t_s.                             \tag{8}
$$
The valuation identity follows by extracting $q/l$ and using $(1+z)^{q-1}\equiv\sum_{l<q}(-z)^l\bmod p$. If $l\ge q/p$ the right side is at most one; otherwise it is strictly below two and the valuation is at least two. In (6) any loss of ordinary degree is at most one, and a linear correction has coefficient divisible by $p$. Since $t_s\le1$, this proves the claim. For $q=s$ equality in (8) holds exactly at $l=s/p$. Thus the reduction of $A=X/\pi_s$ for that factor satisfies $A^s=c A^{s/p}$ with $c\ne0$, and is not nilpotent: its powers below $s$ are part of a basis, and the relation reduces every higher power to a nonzero multiple of one of these.

For a normal generator $X_i$ set $s=m_i$. Use the ordering of §3 with all $\alpha$'s close to one and all $\beta$'s small. On reduction $U_{X_i}$ has no constant term and no term linear in any $Y_j$. Project to the quotient retaining just this normal factor and replacing each $n_j$ by $\min(n_j,s)$. This is a quotient of the stated type: the $p$-part of the order of $(\mathbb Z/s)^\times$ divides $s$. Write $U$ for the image of $U_{X_i}$. We claim $|d_{X_i}|\le|\pi_s|^{-1}$.

Indeed if the constant coefficient of $U$ has valuation below $t_s$, a larger expansion gives augmentation of modulus greater than one. This is impossible: powers of any one element of $\mathscr R$ are bounded, also after any fixed linear projection. Otherwise $U/\pi_s$ belongs to the test lattice $\mathscr S$. Its reduction is $A+c'$ for a scalar $c'$: the other normal variables were killed, coefficients of the linear $Y$'s vanish on reduction, and terms of degree at least two acquire an extra $\pi_s$. This reduction is not nilpotent, by augmentation if $c'\ne0$ and by (8) otherwise. Hence every positive power of $U/\pi_s$ has coordinate maximum one in the test basis. Again boundedness of the projected powers of $d_{X_i}U_{X_i}$ proves the claim.

For $Y_j$ simply project onto its cyclic quotient and use the same argument with $s=n_j$: the residual pivot again has no constant term. Using (7) on each generator now gives $\omega_s/(2\lambda\log p)\le t_s$ for all factors. This proves necessity of the scale in (2).

## 5. Attaining the bound

Assume (2). Expand each ordered row $M_\nu$ by absolute value $\exp(w(\nu)/(2\lambda))$ on all three legs, using limits if necessary. During rewriting credit a term of coefficient $c$ with the weight of its letters plus $2\lambda v_p(c)\log p$. Every power reduction preserves or increases this credited weight by (8) and the scale assumption.

The same holds in (6). In fact the terms involving $X_i^l$ with $l\ge p^{k_{ij}}$ have enough weight by the commutation test. Any term of lower positive $X$-degree has a coefficient divisible by $p$, and loses at most $\omega_{n_j}$ before credit, covered by $2\lambda\log p$. There is no constant in $X_i$. Hence in any triple the valuation of each output coefficient compensates for any excess of incoming weight above $w_*$. Since $\tau$ is integral, the tensor norm is at most $\exp(w_* /(2\lambda))$, attained on the top row and two copies of $1$. The inverse Smith sum on each leg is $\prod_s Z_s(\omega_s)$. This gives exactly $L$ and completes Theorem 1.

## 6. An integer decision for the weight tests

Write $f_s=s\omega_s$, and introduce
$$
 H(x)=\tfrac12+\frac1{e^x-1}-\frac1x,\qquad H(0)=0,\qquad H(\xi)=1/6.
$$
This $H$ is strictly increasing and concave on the positive axis. Indeed $H'(x)=x^{-2}-(4\sinh^2(x/2))^{-1}>0$, $H'(0)=1/12$, and $H''<0$ is equivalent for $t=x/2$ to $t^3\cosh t<\sinh^3t$; the latter follows by the log derivative calculation in [Two groups, Lemma 3](two-groups-of-order-p-cubed.md). We will use
$$
 2.14<\xi<2.15,\qquad H'(2.15)>1/15,\qquad H'(2)<0.069 .
$$
These rational comparisons follow by bounding $e^x$ at $2,2.14,2.15$ between its Taylor sum through degree 18 and that sum plus $(x^{19}/19!)/(1-x/20)$.

The geometric sum for the mean gives
$$
 H(f_s)-H(f_s/s)/s=(1-1/s)/6 .
$$
The left side as a function of $f_s$ is strictly increasing, by the positive variance of the truncated geometric law. Its value at $\xi$ exceeds the right side, so $f_s<\xi$. For $\delta_s=\xi-f_s$ we have
$$
 H(\xi)-H(f_s)=\frac{1/6-H(f_s/s)}s,\qquad
       \frac{2-\xi/s}{s}<\delta_s<\frac{5}{2s}.                      \tag{9}
$$
Indeed use $0<H(x)<x/12$ for $x>0$ and $1/15<H'(x)\le1/12$ up to $\xi$. In particular $f_s>1.30$ for $s\ge3$, also true at $s=2$ since $f_2=2\log2$.

Put $m=p^a,n=p^b,c=p^k$. The question is whether
$$
                      \frac{n(c-1)}m f_m\ \ge\ f_n.                  \tag{10}
$$
If $cn<m$ the left side is at most $\xi/2$. If $cn>m$ and $p\ge3$, the multiplier is at least two. For $p=2,c\ge4$ it is at least $3/2$, which also suffices since $m\ge8$ and (9) applies. For $p=c=2$ we have $n\ge m$ in this case; either $n=m$ and (10) is equality, or $n\ge2m$ and the factor two suffices again.

It remains to decide $m=cn$. Then (10) reads
$$
                n\delta_n\ge(n/c)\xi+n(1-1/c)\delta_{nc}.            \tag{11}
$$
If $n>c$ then $n\ge2c$ and the right side exceeds $5/2$. If $n<c$ the right side is at most $(2.15n+2.5)/c$. For $n\ge4$ use $c\ge2n$: this upper bound is less than $2-2.15/n$. The same strict comparison works for $n=3,c\ge9$ and $n=2,c\ge8$. The remaining $(2,4)$ is checked below.

Finally if $n=c\ge32$, then $f_n>2$ and the first part of (9) with $H'(2)<0.069$ gives
$$
 n\delta_n>\frac{1/6-2.15/(12n)}{0.069}
              > 2.15+2.5/n .
$$
This suffices for (11). For the finite part, $r_s=e^{-\omega_s}$ is the unique zero in $(0,1)$ of $\sum_{l<s}(3l-s+1)r^l$, negative to its left and positive to its right by strict increase of the mean. The code brackets it by consecutive multiples of $2^{-32}$, evaluating the sign after multiplying by $(1-r)^2$. In the border case compare $r_{nc}^{c-1}$ to $r_n$; all comparisons here are strict.

```python
D = 1 << 32
def root(s):
    L,R = 0,D
    while R-L>1:
        a = (L+R)//2
        M = D**s-a**s
        if 3*a*M - 3*s*a**s*(D-a) - (s-1)*(D-a)*M > 0:
            R = a
        else:
            L = a
    return L
def ok(n,c):
    x,y = root(n*c),root(n)
    if (x+1)**(c-1) < y*D**(c-2):
        return True
    assert x**(c-1) > (y+1)*D**(c-2)
    return False
assert ok(2,4)
for n in range(2,32):
    assert ok(n,n) == (n>=16)
```

This proves (4). The distinction at $16$ concerns factor sizes in the exact balanced case $a=2k,\ b=k$; it is not an exclusion of all smaller residue characteristics.
