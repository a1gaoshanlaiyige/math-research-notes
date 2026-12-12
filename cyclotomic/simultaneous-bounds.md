# Simultaneous bounds for the conjugates of a cyclotomic integer of prescribed length

*Research manuscript · 12 December 2026. Proposed proofs, not externally refereed. No priority claim is made.*

**中文导读。** 给定一个圆分整数，写成单位根之和时最少要用 $n$ 项。它最大的共轭绝对值能有多小？本文对每个充分大的 $n$ 同时控制所有共轭，而不是只控制平方平均值。方法分两步：先用互补的两个单位根和节省均方，再用一组随机共轭消掉尖峰，同时保留证明长度所需的低阶系数。反向估计来自附录的欧氏空间不等式。上下界给出相同的任意固定阶逆对数展开，更精细的素数刻度上仍有缺口。

## 1. The result and its two ingredients

For a cyclotomic integer $x$, let $\ell(x)$ be the minimum number of roots of unity with sum $x$, $Q(x)$ the mean of the squares of the absolute values of its conjugates, and $H(x)$ the largest absolute value of a conjugate. Write

$$
 M(n)=\inf_{\ell(x)=n}Q(x),\qquad B(n)=\inf_{\ell(x)=n}H(x)^2.
$$

Let $p_1=5,p_2=7,\ldots$ be the primes starting with 5, $m_p=(p-1)/2$, $n_j=\prod_{i\le j}m_{p_i}$, $n_0=1$. Choose $k$ by $n_k\le n<n_{k+1}$, and put $P=p_k$. Use natural logarithms.

**Theorem.** Put $b=-\log(1-e^{-2})=0.145413\ldots$. For every sufficiently large integer $n$ there exist infinitely many cyclotomic integers, inequivalent even under Galois conjugation and root-of-unity scaling, such that

$$
               \ell(x)=n,\qquad
               H(x)^2\ll n\,2^{-k}(\log P)^{2-b}.                    \tag{1}
$$

In particular

$$
       k\log2-(2-b)\log\log P-O(1)
       \ \le\ \log(n/B(n))\ \le\ \log(n/M(n)).
$$

Appendix A proves $\log(n/M(n))\le k\log2-\log\log P+O(1)$, so $B(n)\ll M(n)(\log P)^{1-b}$. That upper bound is not needed to prove (1).

For either $F=B$ or $F=M$, with $a_0=\log 2$, $X=\log n$, and $Y=\log X$, we obtain

$$
 \log(n/F(n))=\frac{a_0 X}{Y}
        \left(1+\frac{1+a_0}{Y}+O(Y^{-2})\right).
$$

In fact the bounds determine the expansion to every fixed order in $1/Y$ (Appendix A.3). The coefficient on the finer $\log\log P$ scale remains undetermined.

For historical comparison, [J. H. Loxton, *On the maximum modulus of cyclotomic integers*, Acta Arith. 22 (1972), 69–85](https://matwbn.icm.edu.pl/ksiazki/aa/aa22/aa2216.pdf#page=1), Theorems 1 and 2, gives $H(x)^2\gg_c n\exp(-cX/Y)$ for every $c>\log 2$, with failure at the endpoint on a subsequence. The proof in §6 there also bounds the mean $Q$; §7 treats a product of quadratic periods, including the coefficient $1+\log 2$ in its asymptotic. We seek bounds in both directions on a finer scale, uniformly in the prescribed integer $n$.

The same exponent $2-b$ for the **mean** follows from taking a difference of complementary products once in each block of harmonic mass close to 1. That mean-square calculation alone gives no comparable bound at every embedding. Our construction keeps the low Walsh coefficients that certify the length and replaces the rest. The heart of the proof is that, after mixing many random conjugates in a dyadic field, one can match all those low coefficients by a **bounded** function at *every* dyadic embedding. We then round higher Walsh coefficients to the exact integral congruences. Bounding the low-degree extension and doing the rounding are different steps.

## 2. Prime blocks and their length certificate

Fix the first $j$ primes in the list and let $I$ denote this set. For each $p$ write

$$
 A_p=\sum_{a\text{ nonzero square mod }p}\zeta_p^a,\quad
 B_p=-\sum_{a\text{ nonsquare mod }p}\zeta_p^a=A_p+1,\quad
 g_p=2A_p+1=\chi_p\sqrt p .
$$

Here one can choose the primitive $\zeta_p$ so that $\chi_p=1$ for $p\equiv1\bmod4$ and $\chi_p=\mathrm i$ for $p\equiv3\bmod4$, by the quadratic Gauss sum identity. The conjugates of the $g_p$'s change their signs independently. Put $W_S=\prod_{p\in S}m_p$, $D_S=\prod_{p\in S}(p+1)/4$.

Run through the primes in order, closing a block $S$ when $\delta_S=\sum_{p\in S}1/m_p$ first reaches 2. Take $T$ completed blocks, plus the possibly empty unfinished block $S_0$. Write $X_S=\prod_{p\in S}A_p,\ Y_S=\prod_{p\in S}B_p$ and

$$
               y=X_{S_0}\prod_{S\text{ completed}}(X_S-Y_S).
$$

Then, with $\tau_S=\prod_{p\in S}(p-1)/(p+1)$,

$$
 \ell(y)=2^T n_j,\qquad
 Q(y)=2^T D_I\prod_{S\text{ completed}}(1-\tau_S),\qquad
 R_j:=\frac{\ell(y)}{Q(y)}
   =\prod_{p\in I}\frac{2(p-1)}{p+1}
      \prod_{S\text{ completed}}(1-\tau_S)^{-1}.                      \tag{2}
$$

For the mean use the normalized trace inner products: distinct prime powers $\zeta_p^a,\zeta_p^{a'}$ with $a\not\equiv a'$ have inner product $-1/(p-1)$. Thus $Q(A_p)=Q(B_p)=(p+1)/4$ and their cross inner product is $(p-1)/4$. The trace factors over the coprime fields.

For the length we need a slightly stronger statement. There is a rational linear functional $L$ on the field of $I$, bounded in modulus by 1 on its roots of unity, for which

$$
           L(y)=2^T n_j,\qquad
           L\left(\prod_{p\in I\setminus S}g_p\right)=0
                     \quad (|S|>T).                                  \tag{3}
$$

On each completed block choose $0\le d_p\le1/m_p$ with sum 2, and let $h(a)=1-\sum d_p a_p$ on its binary cube. On the unfinished block use $h=1$. On the tensor basis of nonzero powers in a block take the value $(-1)^{|a|}h(a)$, where $a_p=1$ means the exponent is a nonsquare, and $|a|$ counts ones. For slots $U$ having exponent zero, substitute $1=-\sum_{r=1}^{p-1}\zeta_p^r$ in each. The modulus of the resulting value is $W_U|\Delta_U h|$, with the product of the differences in those variables. This is at most 1, and vanishes for two or more zero slots, or even one on the unfinished block. The functional takes the values $W_S,-W_S$ on $X_S,Y_S$ for a completed block. Tensoring these functionals proves (3); the degrees multiply and all roots are signed products of powers. A representation with $2^T n_j$ terms is immediate.

For use here and below these are **absolute** length certificates. A shortest expression for an element of a cyclotomic field uses only roots in that field. Indeed, in the field obtained by adjoining all term orders, descend one unnecessary prime-power step at a time. In a step of relative degree $p$ the nonzero exponent classes in the relative power basis would have zero sums, and must be empty. At the first power of an unnecessary odd prime the $p-1$ nonzero classes have equal stripped sums by the sole relation on the $p$ powers. Erase them if the common sum is zero; otherwise replace all of them by minus one shortest class. The first power of 2 has no effect over odd conductor. This proves the assertion and hence (2). Also, (3) holds after changing any signs of the $g_p$'s in $y$ and multiplying by a sign, with the correspondingly transported functional.

The point of stopping at 2 is an exact threshold. Even for a block $S$ below threshold, the same certificate with $\sum d_p=\min(2,\delta_S)$ gives

$$
                \ell(X_S-Y_S)=W_S\min(2,\delta_S).
$$

The matching upper bounds come from using the two products separately or changing one factor at a time in a telescoping sum, since $B_p-A_p=1$. For example, the first block ends at $71$: the sum of $2/(p-1)$ from 5 through 67 is less than 2, but through 71 it is $2.0269\ldots$. At threshold the difference still costs the sum of the two lengths, while its mean square is reduced by the positive correlation in (2).

The closure overshoots in $\delta_S$ sum to $O(1)$, since each is at most $1/m_p$ at a closing prime and the closing primes grow at least geometrically (compare already with the harmonic sum over all intervening integers). Moreover
$\log\tau_S=-\delta_S+O(\sum_{p\in S}p^{-2})$, and $\tau_S\le e^{-1}$ since $\log(1+1/m_p)\ge 1/(2m_p)$. Consequently Mertens' theorem gives, as $j\to\infty$,

$$
   \lambda:=\sum_{p\in I}1/p=T+O(1)=\log\log p_j+O(1),\qquad
   \log R_j=j\log2-(2-b)\log\log p_j+O(1).                            \tag{4}
$$

In particular the smallest prime in the last $\lceil T/2\rceil$ completed blocks exceeds $\exp(\exp(cT))$ for an absolute $c>0$ and large $T$.

## 3. The Walsh model

Write $\epsilon_S=\prod_{p\in S}\epsilon_p$ for the Walsh characters on the uniform sign cube $\epsilon\in\{-1,1\}^I$; use the same product notation for $\chi_S$, and put $P_S=\prod_{p\in S}p$, $Z=2^{-j}\sqrt{P_I}$. For a real array $v_S$ put

$$
 c(v)=2^{-j}\sum_{S\subseteq I}v_S\prod_{p\notin S}g_p,\qquad
 \sigma_\epsilon c(v)=Z\chi_I\epsilon_I
      \sum_{S\subseteq I}v_S\overline{\chi_S}\epsilon_S/\sqrt{P_S}.
                                                                         \tag{5}
$$

For real, not necessarily rational, arrays the second expression is understood formally by the indicated sign substitution. As $g_p=2A_p+1$, integrality in the ring $\mathbb Z[A_p:p\in I]$ holds exactly when

$$
       v_S\in\mathbb Z,\qquad \sum_{U\subseteq S}v_U\equiv0\bmod 2^{|S|}
                                \quad(S\subseteq I).                   \tag{6}
$$

Indeed the coefficient of $\prod_{p\notin S}A_p$ is $2^{-|S|}\sum_{U\subseteq S}v_U$; these products form an integral basis for this ring as a free module, by the integral quadratic equations and independence of the signs. In particular (6) holds for every signed conjugate of $y$.

Set $W=\sqrt{Q(y)}/Z$, so $W\ge1$ by (2). Define $x$ by $\sigma_\epsilon y=\sqrt{Q(y)}\,\chi_I\epsilon_I x(\epsilon)$, with $\|x\|_2=1$. Explicitly

$$
 x(\epsilon)=W^{-1}
     \prod_{p\in S_0}(1-\overline{\chi_p}\epsilon_p/\sqrt p)
     \prod_{S\text{ completed}}
       \left[\prod_{p\in S}(1-\overline{\chi_p}\epsilon_p/\sqrt p)
            -\prod_{p\in S}(1+\overline{\chi_p}\epsilon_p/\sqrt p)\right].
$$

Two facts will be useful.

* $\mathbb E|x|^{16}\le e^{C T}$ for all large $T$. Indeed each individual factor $1\pm\overline{\chi_p}\epsilon_p/\sqrt p$ has sixteenth moment at most $1+C'/p$ by cancellation of the linear term. Expand the $T$ differences and use the triangle inequality in $L^{16}$ and (4).
* The Walsh mass $\nu(S)=|\widehat x(S)|^2$ is a probability law: include each $p$ independently with probability $1/(p+1)$, then condition on odd cardinality within each completed block. This follows by expansion; the unnormalized squared weights on the allowed subsets are proportional to $1/P_S$. The conditioning events concern disjoint blocks and have probabilities $(1-\tau_S)/2$ bounded below. Thus $\nu(p\in S)\le C/p$; every sample has at least one index in every completed block.

We record the cube extension estimate used twice below. Let $\Pi_r$ be the $L^2$ projection onto Walsh degrees at most $r$. Given $U=\Pi_r U$, there is $V$ with

$$
                  \Pi_r V=U,\qquad \|V\|_\infty\le 3^r\|U\|_2.        \tag{7}
$$

For a real degree-$\le r$ polynomial $A$ one has $\|A\|_4\le 3^{r/2}\|A\|_2$: write $A=B+\epsilon_p C$, average the fourth power in the last sign, then use
$\|A\|_4^4\le(\|B\|_4^2+3\|C\|_4^2)^2$ and induction, noting $\deg C\le r-1$. Hölder gives $\|A\|_2\le 3^r\|A\|_1$. Extend the functional $A\mapsto\mathbb E UA$ from this subspace with the $L^1$ norm by Hahn–Banach and represent the extension by $V$. Apply separately to real and imaginary parts for complex data.

## 4. Flattening the low coefficients

Fix the integer $a=1024$, $J=aT$. For a sufficiently large absolute constant $D$, let $K=2^{\lceil DT\rceil}$ and let $\mathcal Z$ be the $K$ roots of $z^K=-1$. Take independent uniform sign vectors $\eta_i$ on the cube, and independent uniform scalar signs $s_i$, $0\le i<K$. Put

$$
       x_i(\epsilon)=s_i x(\eta_i\epsilon),\qquad
       P_z=K^{-1/2}\sum_{i=0}^{K-1} z^i x_i .
$$

By (5), $x_i$ represents a signed conjugate $y_i=s_i(\eta_i)_I\sigma_{\eta_i}y$ with the same normalization as $x$.

**Claim.** One can fix all the signs so that for every $z\in\mathcal Z$ there exists a function $F_z$ with

$$
                    \Pi_J F_z=\Pi_J P_z,\qquad \|F_z\|_\infty\ll1.   \tag{8}
$$

**Proof.** Fix $z$, take the real part, and put $X_i=\operatorname{Re}(z^i x_i)$, $P_*=K^{-1/2}\sum X_i$, $v=K^{-1}\sum\mathbb E_{\eta,s} X_i^2\le1$. For each fixed $\epsilon$ these variables are independent symmetric with sixteenth moments at most $e^{CT}$. Their second moments do not depend on $\epsilon$. For every fixed real $\beta$,

$$
  \left\|\prod_i(1+\mathrm i\beta X_i/\sqrt K)
           - e^{\beta^2v/2}\exp(\mathrm i\beta P_*)\right\|_{L^4(\eta,s)}
           \ \ll_\beta\ e^{C'T}/\sqrt K .                             \tag{9}
$$

Here and below the constants may depend on $a$, which is fixed before $D$. To verify (9), put $U=K^{-1}\sum X_i^2$. By expanding the eighth moment, a term with any singleton index vanishes, so $\mathbb E|U-v|^8\ll e^{C'T}K^{-4}$, increasing $C'$ as needed. On $U\le2$, Taylor's formula for $\log(1+\mathrm it)$, with cubic remainder bounded by $|t|^3/3$ for real $t$, and the bounded real parts of the two exponents give a pointwise error at most

$$
                  C_\beta (|U-v|+K^{-3/2}\sum_i|X_i|^3).
$$

This has the required fourth norm. The event $U>2$ has probability $O(e^{C'T}K^{-4})$, and the product has bounded eighth norm because
$\prod_i\mathbb E(1+\beta^2 X_i^2/K)^4\ll_\beta 1$
for $D$ sufficiently large. Hölder bounds the contribution of that event as well.

Choose real constants $c_1,\ldots,c_a$ solving

$$
 \sum_{\beta=1}^a c_\beta\beta=1,\qquad
 \sum_{\beta=1}^a c_\beta\beta^{2r+1}=0\quad(1\le r<a).
$$

This is a Vandermonde system in $\beta^2$. In

$$
 U_*=\sum_{\beta=1}^a c_\beta\,\operatorname{Im}
                         \prod_i(1+\mathrm i\beta X_i/\sqrt K)
$$

the linear term is $P_*$; all other terms have at least $2a+1$ distinct indices. On the other hand (9) approximates $U_*$ by the uniformly bounded function

$$
              V_*=\sum_{\beta=1}^a c_\beta e^{\beta^2v/2}\sin(\beta P_*).
$$

Uniformly in $z$, by (9) and Jensen on the cube,

$$
                   \mathbb E_{\eta,s}\|U_*-V_*\|_2^4
                       \ll e^{C'T}/K^2 .                             \tag{10}
$$

We now prove that the higher terms of $U_*$ have negligible projection through degree $J$. Products over different index sets are orthogonal in expectation by the independent signs $s_i$. For a fixed set of $m$ distinct indices, expand each $X_i$ in Walsh characters in $\epsilon$. At $S$ its coefficient is
$s_i(\eta_i)_S\operatorname{Re}(z^i\widehat x(S))$, whose squared modulus is at most $\nu(S)$. Independence and orthogonality in the $\eta_i$'s remove all cross terms between different tuples of subsets. Therefore

$$
  \mathbb E_{\eta,s}\left\|\Pi_J\prod_{i\in B}X_i\right\|_2^2
                  \le \Pr\{|S_1\triangle\cdots\triangle S_m|\le J\},  \tag{11}
$$

for independent $S_l$ with law $\nu$. When $2a+1\le m\le T$, absence of a common prime in any two samples within the last $\lceil T/2\rceil$ blocks would give more than $aT$ surviving indices. By (4) and §3, the probability in (11) is thus at most

$$
                   C T^2\sum_{p>\exp(\exp(cT))}p^{-2},
$$

smaller than $e^{-AT}$ for every fixed $A$ and sufficiently large $T$. For $m>T$ simply use 1. Summing the squared coefficients costs at most $C_a a^{2m}\binom Km/K^m\le C_a a^{2m}/m!$ in degree $m$. The factorial tail beyond $T$ also beats every $e^{-AT}$. We have proved

$$
                 \mathbb E_{\eta,s}\|\Pi_J(U_*-P_*)\|_2^2
                          =O_A(e^{-AT})\quad\text{for each fixed }A.    \tag{12}
$$

Take a union bound over $K$ choices of $z$ and over the two parts, real and imaginary (the proof above applies with imaginary part in place of real). For a single part, the failure probability at threshold $3^{-J}$ in (10) is $O(3^{4J}e^{C'T}/K^2)$; in (12) it is $O_A(3^{2J}e^{-AT})$. Choose $D$ large and then $A$ large. The total failure probability is less than 1 for large $T$. For these signs the low projection of $V_*-P_*$ has norm at most $2\cdot3^{-J}$ in each part. Use (7) to correct it at bounded sup cost. This proves (8). $\square$

## 5. Returning to algebraic integers

The functions in (8) need not be algebraic. To put them on the right lattice let

$$
             (\mathcal R\epsilon)_p=\chi_p^2\epsilon_p .
$$

We have $P_{\bar z}(\mathcal R\epsilon)=\overline{P_z(\epsilon)}$. Averaging $F_z(\epsilon)$ with $\overline{F_{\bar z}(\mathcal R\epsilon)}$ preserves (8), so require this same symmetry throughout. In the expansion

$$
 F_z(\epsilon)=\frac1{W\sqrt K}
           \sum_{i=0}^{K-1} z^i\sum_{S\subseteq I}
                  v_{i,S}\overline{\chi_S}\epsilon_S/\sqrt{P_S},      \tag{13}
$$

the coefficients $v_{i,S}$ are real: explicitly they equal

$$
         \frac{W\sqrt{P_S}\chi_S}{\sqrt K}
                    \sum_{z\in\mathcal Z}z^{-i}\widehat F_z(S).
$$

Use the symmetry, $\chi_S^2\in\{1,-1\}$, and orthogonality of the $K$ powers on $\mathcal Z$. Through degree $J$ these are exactly the arrays corresponding to $y_i$ in (5), by (8). Thus (6) already holds there.

At each degree $r=J+1,\ldots,j$ and each $S$ of size $r$, the proper subsets fix a permissible residue class modulo $2^r$ in each slot $i$. Round the current $v_{i,S}$ to one of the two neighboring permissible integers, with probabilities making the error $e_{i,S}$ centered; use independent choices in $i$. There exists a choice for which

$$
        \max_{z\in\mathcal Z}
               \left|K^{-1/2}\sum_i z^i e_{i,S}\right|
                              \ll 2^r\sqrt{\log(2K)} .               \tag{14}
$$

Indeed the errors are bounded by $2^r$; the elementary exponential bound for a sum of independent centered bounded variables gives a tail $4e^{-c u^2}$ at $u2^r$ for each $z$, separating real and imaginary parts. Take a union bound over the $K$ roots. The choice can be made for each $S$ separately; there is no union bound over subsets of the prime set.

By (14) the desired degree-$r$ change in (13) has $L^2$ norm at most

$$
             C 2^r\sqrt{\log(2K)}\,\lambda^{r/2}/\sqrt{r!}
$$

at each $z$: use $W\ge1$ and $\sum_{|S|=r}1/P_S\le\lambda^r/r!$. Apply (7) at degree $r$ to realize exactly this change without disturbing lower degrees, and symmetrize as before. The prescribed change already has the symmetry, so it is preserved. Higher degrees remain free. The total new sup cost is

$$
      \ll\sqrt{\log(2K)}\,\sum_{r>J}6^r\lambda^{r/2}/\sqrt{r!}=o(1),
$$

since $\lambda\le2T$ for large $T$, $J=1024T$, $r!\ge(r/e)^r$, and $\log K=O(T)$.

We are left with genuine integral arrays as in (6), so put $c_i=c(v_i)$. Let $\xi$ be a primitive $2K$-th root of unity and define

$$
                             Z_j=\sum_{i<K}c_i\xi^i.
$$

The powers $1,\xi,\ldots,\xi^{K-1}$ form a basis over the odd field, and every root of unity in the compositum is one of these powers times a root of unity of the odd field. By (5), (13), the sup bound and (3) transported separately in each slot, we have

$$
 \begin{split}
             H(Z_j)^2 &\ll K Q(y),\\
             N_j:=\ell(Z_j)&=\sum_{i<K}\ell(c_i)\ge K\,2^T n_j.
 \end{split}                                                         \tag{15}
$$

Indeed (3) kills every term altered by the lift. The equality for the length uses the prime-removal argument of §2 followed by grouping in the relative basis. Thus the normalization by $\sqrt K$ in the analytic construction has not cost a power of $K$ in the ratio. No independence between the different corrected coefficients is required.

## 6. Length control and the passage to every integer

For any cyclotomic integer $c$ in the field of the odd primes of $I$,

$$
                       \ell(c)\le Q(c)\prod_{p\in I}2(p-1)/p.         \tag{16}
$$

Write $c=\sum_{a=0}^{p-1}x_a\zeta_p^a$ over the other primes with integral $x_a$, using the cyclotomic integral power basis. Subtract $x_b$ from all coefficients. The average over $b$ of $\sum_a Q(x_a-x_b)$ is $2(p-1)Q(c)/p$ by the trace inner products. Choose the best $b$, induct on the number of primes and finish with $\ell(c)\le |c|\le c^2$ for integers. Since $\sum_i Q(c_i)=Q(Z_j)$ by dyadic orthogonality, (15), (16) and (2) give

$$
        K\,2^T n_j\le N_j
                  \ll K\,2^T n_j\prod_{p\in I}(1+1/p)
                  \ll K\,2^T n_j\log p_j,\qquad
        H(Z_j)^2\ll N_j/R_j .                                        \tag{17}
$$

Here $K=K_j$ and $T=T_j$ are nondecreasing with $j$, so $N_{j+1}/N_j\to\infty$. Use $Z_0=1$, $N_0=R_0=1$, and for the finitely many initial $j$ for which the construction was not invoked simply take $Z_j=y$, enlarging absolute constants as needed. The ratios $R_{j+1}/R_j$ are bounded above by an absolute constant by (2).

Given $n$ choose the largest $l$ with $N_l\le n$. For large $n$, $k-1\le l\le k$: indeed $K_{k-1}2^{T_{k-1}}\log p_{k-1}\ll(\log P)^{C}=o(m_P)$ by (4). If $N_l=n$, start instead at $l-1$, renaming it $l$. Thus $k-2\le l\le k$. Greedy division gives

$$
       n=\sum_{j=0}^l f_jN_j,\qquad f_jN_j<N_{j+1}\ (j<l),\qquad
       \sum_{j=0}^l f_j\ge 2 .
$$

Work over a single cyclotomic field containing all $Z_j$ used here, with fixed dyadic part $2^b$, $b\ge1$. For $f>0$ let $U_f(z)$ have all coefficients signs from degree 0 through $f-1$ and supremum $O(\sqrt f)$ on the unit circle. The elementary Rudin–Shapiro construction starts at $A=B=1$, updates $(A,B)\mapsto(A+z^{2^h}B,A-z^{2^h}B)$ at step $h$ starting at 0, and doubles the sum of squared moduli. Concatenate the resulting first polynomials according to the binary expansion of $f$.

Concatenate the nonempty polynomials $Z_j U_{f_j}(z)$ starting at exponent zero. Move the final monomial one step to the right if necessary to make the largest exponent $d$ odd. For this polynomial, uniformly over conjugates, the supremum on the unit circle is

$$
          \ll\sum_{j\le l}\sqrt{f_j}\,H(Z_j)
          \ll\sum_{j\le l}\sqrt{f_jN_j/R_j}
          \ll\sqrt{n/R_k}.                                           \tag{18}
$$

For the last estimate, bound lower terms by $\sqrt{N_{j+1}/R_j}$; these eventually grow at least geometrically. The top term and the at most two missing ratios of the $R$'s cost only an absolute factor.

Evaluate at a primitive $2^h$-th root $\zeta$ with $2d<2^{h-b}$, obtaining $x$. The first $2^{h-b}$ powers are a basis over the fixed field, and all roots of unity in the compositum lie in individual basis classes up to base-field roots. Grouping a shortest expression as in (15) gives $\ell(x)=n$. In $x\bar x$ the coefficient at exponent $d$ is nonzero from the extreme terms only, and the Laurent powers from $-d$ to $d$ are independent. Since $d$ is odd, $\zeta\mapsto-\zeta$ does not fix $x\bar x$. Earlier values for smaller $h$ belong to its fixed field, which is Galois stable. This gives the stated inequivalence. Equations (4) and (18) prove (1).

## Appendix A. Matching all inverse-logarithmic orders

### A.1. A Euclidean pivot inequality

In this appendix the local symbols $A_p,b_p$ are independent of §2. For an integer $p$ sufficiently large (not necessarily prime), let

$$
       b_p=\frac{2(p-1)}p,\qquad
       A_p=\frac{p^2}{4(p-1)},\qquad
       \delta_p=\frac{\log b_p}{\log A_p}.
$$

Here $b_p A_p=p/2$. Given any $p$ vectors in a real Hilbert space, write

$$
    d_{ij}=\|v_i-v_j\|^2,\qquad E=\frac1{p-1}\sum_{i<j}d_{ij}.
$$

For every $\delta\ge0$,

$$
       \min_j\sum_i d_{ij}^{1+\delta}
          \le\max\{1,b_p A_p^{-\delta}\}E^{1+\delta}.                  \tag{A.1}
$$

When $p$ is even, both branches are sharp: take two equal clusters at two distinct points, or a singleton against $p-1$ coincident points.

**Proof.** We may assume $E>0$. Write $s=\delta_p$, $r=1+s$; thus $s\sim\log2/\log p$. We construct a probability distribution on pivots $j$ satisfying simultaneously

$$
      \mathbf E_j\sum_i d_{ij}\le b_p E,\qquad
      \mathbf E_j\sum_i d_{ij}^{r}\le E^{r}.                            \tag{A.2}
$$

Hölder interpolation in the joint sum and expectation then gives (A.1) for $0\le\delta\le s$, since $b_p^{1-\delta/s}=b_p A_p^{-\delta}$. For $\delta>s$, pick a pivot with the second bound in (A.2), and use monotonicity of the finite-dimensional power norms.

First translate the mean to zero and scale to $\sum_i\|v_i\|^2=p$, so $E=p^2/(p-1)$. Choose a point $v_j$ of smallest squared norm $b\le1$. Write $d_i=d_{ij}$, $l_i=\|v_i\|^2-b$. Then

$$
        \sum d_i=p(1+b)\le b_p E,\qquad
        \sum (d_i+l_i)=2p.
$$

For every $d_i\le p-p^{3/4}$ we have

$$
                         d_i^{1+s}\le 4^s(d_i+l_i).                    \tag{A.3}
$$

For $d_i\le4$ this is immediate. Otherwise $l_i\ge d_i-2\sqrt{d_i}$, by the triangle inequality and $b\le1$. It suffices that $(d_i/4)^s+2/\sqrt{d_i}\le2$. The left side is convex as a function of $\log d_i$. It equals 2 at 4; at the other endpoint use $(p/4)^s\le2$, so the first term is at most $2-2s p^{-1/4}$ by concavity of $x^s$, and the second is $O(p^{-1/2})$. Thus, if all the $d_i$ are in this range, summing (A.3) gives (A.2), since $2p\,4^s=E^{1+s}$.

Otherwise there is an outlier $v_*$ of squared norm at least $p-O(p^{3/4})$. Rescale now to $E=1$. Let $I$ consist of the other $n=p-1$ points, let $a$ be their mean, and put

$$
          D=\sum_{\substack{i<j\\ i,j\in I}}d_{ij},\qquad
          x_j=v_j-a,\quad e_j=\|v_*-v_j\|^2\quad(j\in I).
$$

Then $D=n\sum_{j\in I}\|x_j\|^2=O(p^{3/4})$ by the bound on the outlier before rescaling, and $\sum_{I}e_j=n-D$. Put $b'=v_*-a$. Its squared norm is $1-D/n-D/n^2$, so

$$
                   \sum_{I}(e_j-1)^2\ll D^2/n+D/n.                     \tag{A.4}
$$

This follows by expanding $e_j=\|b'\|^2-2\langle b',x_j\rangle+\|x_j\|^2$. In particular $e_j=1+o(1)$ uniformly (use $\|x_j\|^2\le D/n$ directly). Taylor's inequality on $[1/2,2]$ consequently gives

$$
                 \sum_{I} e_j^{r}\le n-rD+o(sD).
$$

Here $D^2/n+D/n=o(sD)$ for $D>0$, and $D=0$ is immediate throughout.

Discard the $h\le 2D$ indices with $\|x_j\|^2>1/p$, leaving $I'$. The discarded sum of $e_j^r$ is at least

$$
 h-O\left(hD/n+\sqrt{hD/n}+D/n\right)=h-o(sD),
$$

by the same expansion and Cauchy–Schwarz on those indices. For the remaining pivot choices, the total contribution toward *other* points in $I$ satisfies

$$
              \sum_{j\in I'}\sum_{i\in I}d_{ij}^r\le(1+O(1/p))D .
$$

Indeed pairs with both ends retained have $d_{ij}\le4/p$ and
$2(4/p)^s=(p/(p-1))^{1+s}=1+O(1/p)$; pairs retained at just one end are counted once and have $d_{ij}\le2D/n<1$. Adding the outlier contribution gives a total at most
$n-h-sD+o(sD)\le n-h$. The uniform distribution on $I'$ therefore gives the second inequality of (A.2). It also gives the first since the total of the first powers over these pivots is at most $n-D+2D=n+D$, and $(n+D)/(n-h)=1+o(1)<b_p$. This closes the proof of (A.1).

### A.2. Tensoring the inequality

For $0\le\delta\le1$, every cyclotomic integer satisfies

$$
        \ell(x)\le C Q(x)^{1+\delta}
                   \prod_{\substack{p\mid N\\p\ge p_0}}\max(1,b_p A_p^{-\delta}),           \tag{A.5}
$$

where $p_0$ is an absolute cutoff above which (A.1) holds, enlarged so $\delta_p$ is decreasing and $<1$. Here $N$ is any ambient cyclotomic modulus. To prove this, first note that a fixed finite family of fields satisfies the bound without the product: expand in an integral basis of roots of unity, use equivalence of norms and $Q(x)\ge1$ off zero. Reduce all prime powers to squarefree moduli using

$$
                  Q(\sum_{i=0}^{p-1}\zeta_{p^\nu}^i x_i)
                             =\sum_{i=0}^{p-1}Q(x_i)\quad(\nu\ge2),
$$

where the $x_i$ lie in the field for the modulus divided by $p$. This is the relative trace and the integral power basis. Lifting the representations costs at most the sum of their lengths and $\sum Q(x_i)^{1+\delta}\le(\sum Q(x_i))^{1+\delta}$.

For a new squarefree prime write $x=\sum_{i=1}^p\zeta_p^i x_i$ with integral coefficients in the preceding field. These coefficients are defined up to a common translation and

$$
                 Q(x)=\frac1{p-1}\sum_{i<j}Q(x_i-x_j)
$$

by averaging. For every $j$, the same element is represented using $x_i-x_j$ instead of $x_i$. Thus (A.1) gives exactly the multiplicative cost in (A.5), by induction from the bounded squarefree part. This proof uses only the identities behind the classical prime decomposition; no control of a particular chosen shortest expression at intermediate stages is required.

Apply (A.5) with $\delta=\delta_P$, where $P=P(n)$ as in §1. Since the product stops at $P$,

$$
 (1+\delta)\log(n/Q(x))
       \le\log C+\sum_{p_0\le p\le P}\log b_p
                  +\delta\left(\log n-\sum_{p_0\le p\le P}\log A_p\right).
$$

The identity $b_p A_p=p/2$ and the definition of $P$ imply
$\log n-\sum_{p_0\le p\le P}\log(p/2)=O(\log P)$: changing $(p-1)/2$ to $p/2$ costs $O(\log\log P)$ and the unused last factor costs $O(\log P)$ by Bertrand's postulate. As $\delta=O(1/\log P)$, this proves

$$
              \log(n/M(n))\le \sum_{5\le p\le P}\log b_p+O(1)
                     =k\log2-\log\log P+O(1).
$$

In combination with (1), this puts both $\log(n/M(n))$ and $\log(n/B(n))$ within $O(\log\log P)$ of $k\log 2$.

### A.3. The asymptotic expansion

Recall $X=\log n,\ Y=\log X$, and write $a_0=\log 2$. By the definition of $P$,

$$
             X=\vartheta(P)-a_0\pi(P)+O(\log P).
$$

Let $y$ be the large solution of $y-a_0\,\mathrm{Li}(y)=X$, using any fixed conventional additive constant for the logarithmic integral. The last display and the classical prime number theorem with its exponential remainder give, for either $F=B$ or $F=M$, $P\sim X$ and

$$
 \log(n/F(n))
                = a_0\,\mathrm{Li}(y)+O(X e^{-c\sqrt{\log X}})           \tag{A.6}
$$

for some $c>0$, because the derivative of $y-a_0\,\mathrm{Li}(y)$ tends to 1. This simultaneously gives every fixed inverse-logarithmic order. For the first two, $y=X+a_0X/Y+O(X/Y^2)$ and
$\mathrm{Li}(y)=y/\log y+y/\log^2 y+O(y/\log^3y)$, yielding the expansion in §1.
