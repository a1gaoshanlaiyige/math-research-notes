# The fifth divisor
## Near-matchings, signed cancellations, and additive energy in a residue ring

> **导读**　五个约数等和时，素因子可在三个位置出现，还能带不同幂次。本篇去掉两两互素的限制，证明在全体整数上，一对四和二对三的原始碰撞计数都保持原来的尖锐阶。证明先用十五种两两配对排除接近抵消，再把最后的边界情形化为合数模上的分式加法能量。本文为研究稿，未经同行评议。

### 1. A sharp count without coprimality

An integer is **primitive** here if two distinct subsets of its positive divisors have the same sum but no proper divisor has this property. This is the first primitive sequence on [p. 620 of Benkoski and Erdős](https://www.renyi.hu/~p_erdos/1974-24.pdf#page=4). Count relations after cancellation of all common terms, with the individual divisors distinct. Use natural logs, with base two denoted explicitly, and put

```math
\alpha=\frac{1+\log\log 2}{\log 2},\qquad
 F_5(X)=X^{4/5}(\log X)^{\alpha+\log_2 5-5}(\log\log X)^{-3/2}.
```

**Theorem.** The number of primitive integers up to X admitting a relation on five divisors is $\asymp F_5(X)$. The same order holds separately for one term against four and for two against three. For the lower bounds one may restrict to $(X/2,X]$, to twice an odd squarefree integer, and to examples where the displayed relation is the unique shortest relation up to order and overall sign.

The [three- and four-term paper][S] proves these lower bounds for any fixed number of terms by constructing pairwise coprime divisors. The problem here is the upper bound for **all** integers and choices of five divisors: a prime may occur in one, two or three places and with different powers. For example, for ten pair factors of about the same size, solving for two of them up to a divisor bound would give only $X^{4/5+o(1)}$. We need to save a power in this configuration. The final gain will come from an additive energy estimate, not from primality or a sieve on the pair factors.

Write the relation and its signed terms as

```math
\sum_{i=1}^5 d_i=0,\qquad d_i=\epsilon_i |d_i|,
                           \quad \epsilon_i\in\{-1,1\}.
```

No nonempty proper subsum vanishes: this would force a zero sum of one or two terms. We may fix the signs. Work in $X/2<n\le X$. By primitivity the lcm of the absolute values is n and their gcd is one. Each prime of n must be missing from at least two of the five places by reduction modulo that prime.

For each prime p, label each exponent level $j\ge1$ up to its exponent in n by the set of positions where $p^j\mid d_i$. Assign one factor p to that set. Write $A_i$ for singleton products, $C_e$ for pair products on edges e of the complete graph on five vertices and $Y_e$ for the products on triples **complementary** to e. Thus

```math
n=\prod_i A_i\prod_e C_eY_e,\qquad
 |d_i|=A_i\prod_{e\ni i}C_e\prod_{e\not\ni i}Y_e .                 \tag{1}
```

Products indexed by incomparable sets are coprime. This is the coprimality we will use; nested sets may have primes in common.

**Power-saving lemma.** Fix sufficiently small $\varepsilon>0$. Outside

```math
C:=\prod_e C_eY_e\le X^\varepsilon,\qquad
                       A_i\ge X^{1/5-10\varepsilon}\quad(1\le i\le5), \tag{2}
```

the number of tuples in (1) is $O_\varepsilon(X^{4/5-\eta})$ for some $\eta=\eta(\varepsilon)>0$.

Here is how the theorem follows from the lemma. Inside (2) fix all the pair and triple factors, writing $h_i=|d_i|/A_i$. Now apply the single-factor sieve of [S, §4][S] with $s=5$ and this C. To make explicit why it applies, take $\varepsilon=10^{-6}/25$, dyadic $A_i\asymp M_i$, $T=\max M_i h_i$. The longest initial product $b\le X^\varepsilon$ of the primes of $\prod_i A_i$, with repetitions, is a clean divisor of n, meaning that all its subset sums of divisors are distinct. Its prime powers can be assigned in at most $5^{\omega(b)}$ ways, where $\omega$ counts distinct primes. The resulting linear equation on the remaining factors has coefficients of gcd one, since each prime is absent from at least two positions. The coefficients are at most $X^{2\varepsilon}$, the remaining box lengths exceed $X^{1/10}$, and every prime not dividing bC is coprime to all coefficients. These are precisely the conditions for [S, (7)][S]. Summing the estimate over b and the possible sizes of its next prime as there gives

```math
\ll \frac{\prod M_i}{T}
          \left(\frac C{\varphi(C)}\right)^5
          \frac{(\log X)^{\alpha+\log_2 5-5}}{(\log\log X)^{3/2}} .
```

Use $\prod M_i\asymp X/C$ and $\prod h_i\ge C^2$. Group the ratios $T/(M_i h_i)$ by dyadic indices $v_i\ge0$; these determine the boxes up to bounded multiplicity and $T\gg (XC)^{1/5}2^{\sum v_i/5}$. The geometric sums converge, as does the sum of $C^{-6/5}(C/\varphi(C))^5$ over the twenty nonsingleton factors. This proves the required shell estimate. Descending geometric shells suffice for the theorem.

The rest of the paper proves the power-saving lemma. We do not claim a corresponding result without coprimality for all fixed lengths.

### 2. Conventions and lattice counts

Argue by contradiction. If the lemma fails there are $X\to\infty$ and choices of dyadic boxes for all 25 variables giving $X^{4/5-o(1)}$ or more solutions outside (2), since there are only powers of $\log X$ many boxes. Also fix dyadic intervals for the ten nonzero absolute sums $|d_i+d_j|$. Pass to a subsequence on which all logarithms to base X of the box sizes converge. Use the notation

```math
a_i,\ c_e,\ t_e,\ x_i,\ \sigma_{ij}
   \quad\text{for the exponents of}\quad
 A_i,\ C_e,\ Y_e,\ |d_i|,\ |d_i+d_j|,\qquad w_e=c_e+t_e .
```

Thus, for example, $C_e=X^{c_e+o(1)}$ uniformly in the chosen boxes. All exponents are nonnegative and $\sum a_i+\sum w_e=1$. Put $r=1/5$. Saving z means an upper bound $X^{1-z+o(1)}$ for this sequence of boxes. Hence no saving can exceed r. Divisor counts on nonzero integers of size $X^{O(1)}$ and all bounded numbers of multiplicative decompositions cost $X^{o(1)}$ by the elementary divisor bound.

We recall a useful elementary lattice estimate. For a lattice of rank m in its real span with m independent points in a ball of radius B about zero, the number of points in the ball is

```math
O_m(B^m/\det\Lambda),                         \tag{3}
```

where the determinant denotes covolume. Indeed, project away a shortest nonzero vector of length $\lambda\le B$. This primitive vector extends to a basis, the projection has determinant $\det\Lambda/\lambda$, and each fibre costs $O(B/\lambda)$. Induct. Also such a lattice has m independent vectors whose length product is $O_m(\det\Lambda)$: use the same induction, lifting each vector with parallel component at most $\lambda/2$, noting that nonzero projected vectors have length at least $\sqrt3\lambda/2$.

In particular the relatively prime triples on an integral plane $v\cdot z=0$, where the coefficient vector v has gcd one, in a box $|z_i|\le M_i$ number at most

```math
O\left(1+\frac{M_1M_2M_3}{\max_i |v_i|M_i}\right).
                                                                     \tag{4}
```

Indeed the plane lattice has area $\|v\|$ by completing it with an integer vector of dot product one; rescaling to the unit box gives area $\|(v_i M_i)_i\|/\prod M_i$ by the cross product. Apply (3) or use that a line through zero has at most two primitive points. The analogous bound for relatively prime pairs in a plane lattice of index D is $O(1+M_1M_2/D)$.

### 3. The fifteen matchings

A near-matching consists of disjoint edges e, f and the remaining vertex i. We claim the saving

```math
\min\{w_e+w_f+a_i,\ \max(\sigma_e,\sigma_f,x_i)\}.           \tag{5}
```

For example take $e=12,\ f=34,\ i=5$, and leave their five variables free. On grouping by edges the equation becomes

```math
C_eY_f U+C_fY_e V + A_iY_eY_f W=0,
```

where $U,V,W$ are fixed nonzero integers. By incomparability $Y_e\mid U$ and $Y_f\mid V$, giving only a divisor cost. After division by $Y_eY_f$ we have a primitive plane equation on $(C_e,C_f,A_i)$.

Here is the gcd check for the coefficients. Every prime of W occurs at a level on a set containing i and just one endpoint of at least one of e or f. If this is e, the valuations on vertices 1 and 2 differ. Their common p-power is exactly the p-part of $C_eY_f$: other levels containing both 1 and 2, but not i, would be incomparable with this level. Therefore U is a unit at p, and so is $U/Y_e$. The case f is identical. This proves primitivity. The three unknowns are themselves pairwise coprime. Thus (4) gives (5), since the maximum term size in the reduced equation has exponent $\max(\sigma_e,\sigma_f,x_i)-t_e-t_f$.

We also have for any disjoint e and $f=ij$ the saving

```math
t_e+\min\{a_i+a_j+c_f,\ 
             \max(x_i,x_j)-\sum_{e'\cap f=\varnothing}t_{e'}\}.      \tag{6}
```

Indeed $Y_e$ divides the signed sum of the two terms on e, not involving the other three free variables $A_i,A_j,C_f$. Next $C_f$ divides the nonzero signed sum of the terms off f. The equation on the two singles has coefficient gcd $\prod_{e'\cap f=\varnothing}Y_{e'}$ after division by $C_f$. To see this, common levels on i and j are exactly those just listed together with $C_f$, and dividing out singleton excess does not remove a common level. Thus if $x_i$ is larger the step in $A_j$ has exponent $x_i-a_i-c_f-\sum_{e'\cap f=\varnothing}t_{e'}$. Counting the possibilities proves (6).

Call a vertex large when $x_i>r$. At least one must be large: otherwise $\sum x_i=1+\sum_e(c_e+2t_e)\le1$ gives no positive nonsingleton exponents and all $a_i=r$, incompatible with being outside (2). There must be at least two by the signed equation. If there are exactly two, i and j, the remaining three terms have total log exponent at most $3r$. Every factor except $A_i,A_j,C_{ij}$ occurs in at least one of those three, so $a_i+a_j+c_{ij}\ge2r$. In (6) the second entry of the minimum is at least $(a_i+a_j)/2+c_{ij}\ge r$. If any $t_e>0$ disjoint from $ij$, (6) is impossible; if none, the second entry is itself strictly larger than r. This rules out two large vertices.

A near-matching is good if $\max(\sigma_e,\sigma_f,x_i)>r$. Every matching is good with three or five large vertices, as at least one large vertex cannot be paired with another large one or else is the singleton. With four large vertices we can partition all ten edges into five good near-matchings. Indeed label the vertices by $\mathbb Z/5$, with 0 the nonlarge vertex. The two pairs about 0, namely $\{\pm1\},\{\pm2\}$, can be chosen with at least one like-signed pair. Use their five translates. The other four matchings are good by their large singletons. In any such partition the quantities

```math
R_{ef}=w_e+w_f+a_i
```

sum to one since each vertex occurs once as a singleton. By (5) all five equal r.

**No exponent-level cancellation is possible.** For every edge $f=ij$ one has

```math
\sigma_f=\max(x_i,x_j).                     \tag{7}
```

To prove this, take its matching in a good partition. The five variables left free in the proof of (5) do not affect the ratio $|d_i/d_j|$. If $\sigma_f<\max(x_i,x_j)=x$, then $x_i=x_j=x$. The common part of the two terms has exponent at most $\sigma_f$, because it divides their nonzero signed sum. Hence there is a variable of positive exponent on exactly one of the two terms. It is not among the five. In counting the fixed variables first, hold this one to last. The ratio must be $1+O(X^{\sigma_f-x+o(1)})$, so one saves a further positive power, since for a variable of exponent b this confines it to an interval of length $O(X^{b+\sigma_f-x+o(1)})$ in its box. This contradicts the already exact saving r in (5).

Consequently every matching is good. Since each occurs in a partition of the kind just used (after relabelling), we have

```math
w_e+w_f+a_i=r\quad\text{on all fifteen matchings},\qquad
       w_{ij}=u_i+u_j,\quad a_i=r-P+u_i,\quad P=\sum_i u_i.         \tag{8}
```

For the second assertion compare matchings with one fixed pair: $w_{ij}-a_i-a_j$ is constant on edges sharing a vertex, hence on all edges. Add half this constant to each $a_i$ to get $u_i$, and substitute back. The $u_i$ need not all be positive.

### 4. A star or a triangle

We will use an edge e with $w_e>0$ whose complementary triangle contains **either** an edge f with $c_f>0$ **or** two edges with positive w. Here we show it must exist.

If $u_z=-a<0$, all four other entries are at least a by (8). If one is larger than a, leave that entry outside e and take any edge between two of the remaining three positive entries. The complementary triangle has at least two positive w. Otherwise all four equal a, and the only positive edges are the six on these four vertices, each of weight $2a$. If one of them has $c_f>0$, take e to be its opposite edge in the four-set. In the remaining case all six have $t_f=2a$. By (1) and (8), $x_z=r-4a+12a=r+8a$ while every other $x_i=r-2a+6a=r+4a$. A unique largest exponent is impossible.

If the $u_i$ are nonnegative with at least two positive entries, take an edge incident to one and leaving another outside. They cannot all vanish by (2) and (8).

The remaining possibility is a star: one positive entry u at a centre z, and the others zero. Then $a_z=r$. No incident $C_{zi}$ can have positive exponent: one may solve for it up to a divisor cost by the sum on the other three vertices and then solve for $A_z$, saving $c_{zi}+r$. Therefore $t_{zi}=u$ at each leaf, with all other edge exponents zero. A leaf has $a_i=r-u$ and $x_i=r+2u$. For $u\le r/2$ take f between two leaves and e a disjoint star edge. Formula (6) gives $u+\min(2r-2u,r)>r$.

If $u>r/2$, leave any two star triple factors $Y_{zi},Y_{zj}$ free, say y and z' respectively. The equation is $Ayz'+By+Cz'+D=0$, where A is the signed contribution from the other two leaves with these factors removed, and is nonzero. As

```math
(Ay+C)(Az'+B)=BC-AD,
```

one saves $2u$ by the divisor bound. Indeed a vanishing factor would give a proper zero subsum on the terms containing one of the two free factors. This too is impossible.

### 5. Energy of fractions in a residue ring

We give the estimate needed for the surviving edge. For an integer $D=X^{d+o(1)}$ and a multiset $\mathcal F$ modulo D write $E(\mathcal F)$ for the number of ordered solutions of
$z_1+z_2=z_3+z_4$ in that multiset.

**Lemma.** Let $\mathcal F$ consist of all residues $h/q$ with

```math
1\le h\le H=X^{b+o(1)},\qquad 1\le q\le Q=X^{c+o(1)},\qquad
                         (h,q)=(q,D)=1.
```

Put $R=b+c$, with $b,c\ge0$. If $d>R$, then

```math
E(\mathcal F)\le X^{3R+o(1)}.
```

If also $c>0$, the upper bound improves to $X^{3R-\xi}$ for some $\xi>0$ for all sufficiently large X. No primality assumption on D is needed.

**Proof.** The residues of the reduced fractions are distinct, by $HQ<D$, giving the first assertion. Suppose first $b,c>0$. For an upper bound enlarge the multiset to **all** pairs with $(q,D)=1$, forgetting $(h,q)=1$, and write $N=HQ$. Its mass is at most N. If $f(w)$ is the new multiplicity function then

```math
\sum_{w\bmod D} f(w)^2\le N X^{o(1)} .
```

Indeed the congruence $h_1 q_2\equiv h_2 q_1\bmod D$ is an equality, with at most a divisor cost on each side for each integer through N.

For $t\not\equiv0\bmod D$ write $v_q$ for a least absolute residue of $t/q$ modulo D, necessarily nonzero. The unnormalized Fourier transform satisfies

```math
\begin{split}
  |\widehat f(t)|&\le
   \sum_{\substack{q\le Q\$q,D)=1}}\min(H,D/|v_q|)\\ &\le (H+Q)X^{o(1)}.                                           \tag{9} \end{split}
```

 For the first line sum the geometric progression on the numerator. For the second, the number of q with \(|v_q|\le V$ is at most
$X^{o(1)}(1+QV/D)$: each $qv_q=t+jD$ is one of $O(1+QV/D)$ nonzero integers of size $X^{O(1)}$, and one uses the divisor bound. Split $|v_q|$ into dyadic intervals to obtain (9). Hence by orthogonality and Parseval,

```math
E(\mathcal F)\le D^{-1}\sum_{t\bmod D}|\widehat f(t)|^4
                  \le N^4/D + N(H+Q)^2 X^{o(1)}.
```

Both terms save a power since $d>R$ and both b and c are positive.

Finally let $b=0,\ c>0$, so $H=X^{o(1)}$ and $d>c$. Write $n(z)$ for the number of representations of z as a sum of two fractions. For each z choose integers

```math
1\le t\le\sqrt{DQ},\qquad a\equiv tz\bmod D,\qquad
                         |a|\ll\sqrt{D/Q}
```

by the pigeonhole principle. For a sum $h_1/q_1+h_2/q_2=z$ we get

```math
a q_1q_2-t(h_1q_2+h_2q_1)=kD,\qquad
                           |k|\ll H Q\sqrt{Q/D}.
```

If $a\ne0$, fix the numerators and k, and factor

```math
(a q_1-t h_1)(a q_2-t h_2)
                         =t^2 h_1h_2+a kD .
```

The product cannot vanish: for example $a q_1=t h_1$ would force $D\mid t h_2$, whereas $0<t h_2<D$. Thus
$n(z)\le X^{o(1)}(1+Q\sqrt{Q/D})$.
Sum $n(z)^2$ using $\sum n(z)\le H^2Q^2$.

For the residues with $a=0$, the positive integer $h_1q_2+h_2q_1\le2HQ$ must be a multiple of $D/(D,t)\ge\sqrt{D/Q}$. There are only $X^{o(1)}$ divisors of D to consider for this modulus. Fixing the numerators and $q_1$ shows that the total number of pairs for these residues is at most $X^{o(1)} Q^2\sqrt{Q/D}$. Use $n(z)\le HQ$ here. Both parts give a power saving over $X^{3c}$, as required. $\square$

We record the consequence for three sets as above with the **same** R and D, possibly different numerator and denominator exponents, and fixed unit multipliers on the three sets. If one denominator exponent is positive, the number of triples summing to zero modulo D is at most $X^{2R-\xi'}$ for some $\xi'>0$. Indeed put that set first. The squared norm of the convolution of the first two indicators is at most $(E_1E_2)^{1/2}$, by Cauchy–Schwarz on their difference counts. Pair with the third indicator and apply Cauchy–Schwarz again; multiplication by a unit preserves energy.

### 6. The complementary triangle

Fix the edge given by §4, relabelling it $e=45$, and write $S=\{1,2,3\}$. For $i\in S$ let $f_i=S\setminus\{i\}$ and put

```math
Q_i=C_{f_i},\qquad L_i=Y_{f_i},\qquad H_i=A_i L_i .
```

Set $R=r-w_e$. By (8) each $H_i Q_i$ has exponent R, which is positive by our choice of edge. For $i,j,k$ distinct in S,

```math
d_i=Y_e B_i H_i Q_j Q_k,\qquad
 B_i=\epsilon_i C_{i4}C_{i5}Y_{j4}Y_{j5}Y_{k4}Y_{k5}.
```

Also

```math
\begin{split}
 d_4+d_5&=C_e L_1L_2L_3 D_0,\\
 D_0&=\epsilon_4 A_4\prod_{i\in S}(C_{i4}Y_{i5})
               +\epsilon_5 A_5\prod_{i\in S}(C_{i5}Y_{i4}).
 \end{split}
```

Fix all variables except those in $H_i,Q_i$ and $C_e,Y_e$. Then $D_0\ne0$ is fixed. Since $Y_e\mid D_0$ we fix it at divisor cost. Write $D=|D_0/Y_e|$. Every $B_i$ is a unit modulo D since its factors each occur on one of the two coprime summands in $D_0$. After division by $Y_e$ the equation reads

```math
\sum_{i=1}^3 B_i H_i Q_j Q_k
                 =\pm D C_e L_1 L_2 L_3,\qquad \{i,j,k\}=S.          \tag{10}
```

Each $Q_i$ is coprime to $B_i H_i Q_j Q_k$ by incomparability, so it too must be a unit modulo D.

**Size of the modulus.** Put $T=\sum_f t_f,\ T_i=\sum_{f\ni i}t_f$, summing over edges. From (1) and (8),

```math
x_i=r+4u_i+T-2T_i .
```

Thus D has exponent d satisfying, by (7),

```math
\begin{split}
    d-R&=\max(x_4,x_5)-r-\sum_{i\in S} t_{f_i}\\
       &\ge 2w_e+T-T_4-T_5-(T-T_4-T_5+t_e)
          =2w_e-t_e\ge w_e>0 .                                     \tag{11}
 \end{split}
```

We must show that the remaining variables cost less than $X^{2R}$ by a power. Their original box volume is $X^{w_e+3R+o(1)}$, so this will save strictly more than $w_e+R=r$. It suffices to count the pairs $(H_i,Q_i)$, since splitting the $H_i$ costs only divisor counts and (10) then fixes $C_e$.

If any $Q_i$ has positive exponent, (10) implies

```math
\sum_i B_i H_i/Q_i=0\bmod D.
```

The consequence of §5 applies by (11) and proves the required saving.

Suppose all three $Q_i$ have exponent zero, and fix them at cost $X^{o(1)}$. Now at least two of the $L_i$ have positive exponent. Write $K_i=B_i Q_j Q_k$, all units modulo D. The triples H lie in a lattice of index D by (10). In rank three we have $O(X^{3R+o(1)}/D)$ choices by (3). A span of dimension at most one gives $X^{R+o(1)}$ choices. In dimension two fix a sufficiently small $\epsilon>0$. As in §5 we have $O(X^{2R-\epsilon+o(1)})$ choices unless the lattice in this plane has determinant $<X^\epsilon$. In that case its points satisfy another exact equation

```math
m_1H_1+m_2H_2+m_3H_3=0
```

for a nonzero integer vector of size $O(X^\epsilon)$, by taking a cross product as there. There are $O(X^{3\epsilon})$ possible normals. This vector cannot be proportional to K by (10), whose right side is nonzero. Since none of the $K_i$ vanish, at most one of the three cross minors vanishes. Choose i with $t_{f_i}>0$ and $K_j m_k-K_km_j\ne0$. Then

```math
L_i\mid K_jm_k-K_km_j,
```

because both equations vanish modulo $L_i$, which divides $H_i$ and is coprime to $H_j,H_k$. This fixes $L_i$ at divisor cost. The number of choices for $H_i$ is now at most $X^{R-t_{f_i}+o(1)}$. One of the two remaining entries can be solved for from the extra equation after the other is fixed; otherwise it would force $H_i=0$. Choose $3\epsilon$ smaller than every positive $t_{f_i}$. The required strict saving follows in this last case also.

This contradicts the sequence in §2, proving the power-saving lemma and the theorem. $\square$

[S]: the-cost-of-three-and-four-divisors.md
