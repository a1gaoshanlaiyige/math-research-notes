# Plancherel entropy and Sylow subgroups in adelic tensor prices

**中文导读。** 令三条腿记录有限群的三个元素，只把乘积为一的格子标出来。把其中一条腿和另外两条分开，矩阵秩永远是群阶。改度量价格却能看见表示次数：全球余量在零点的右斜率等于群阶对数的四分之三减去 Plancherel 熵的四分之一。用同一个小参数，就能在给定阶时判别交换性。若群可解且每个 Sylow 子群交换，给一个群阶上限就够了：一个精确的全球价格同时读出实际群阶、各 Sylow 子群的同构型以及哪些正规。反过来，价格并不决定一般群：存在任意多两两不同构的例子，整个三臂、逐位、全参数的价格族完全相同。

*Internal research draft. We use the explicit fixed-star model of [S] below, not a uniqueness statement for spectra on the Euclidean plane. We make no assertion of priority.*

## 1. What the prices detect

For a finite group $G$ of order $n\ge2$, put
$$
                 T_G=\sum_{xyz=1} e_x\otimes e_y\otimes e_z .
$$
Every nontrivial flattening has rank $n$ in any characteristic. We do not assume a Gaussian formula for this tensor when $G$ is nonabelian.

Use the three-arm price of [S] with $a_i>0$, $A=\sum_i a_i$, $\lambda>0$:
$$
 \Phi_v(G)=\inf_{g_1,g_2,g_3}
 \left\{\lambda\log F_v((g_1\otimes g_2\otimes g_3)T_G)
      +\sum_{i=1}^3 a_i\log\sum_j s_j(g_i^{-1})^{\lambda/a_i}\right\}.
 \tag{1}
$$
Here the $g_i$ are invertible over $\mathbb C$ or $\overline{\mathbb Q}_p$, $F_v$ is the Euclidean or coordinate maximum norm, and $s_j$ are singular values or absolute Smith factors with $|p|_p=1/p$. All logarithms are natural. Put
$$
 D_p(G)=\exp(\Phi_p(G)/A),\qquad R_p(G)=D_p(G)/n,\qquad
 E_\lambda(G)=\sum_{v}(\Phi_v(G)-A\log n).
$$
The three normalized Gram matrices over $\mathbb C$ are $I/n$ and $F_\infty(T_G)=n$. Thus [S, §2] gives $\Phi_\infty=A\log n+\lambda\log n$ and the common geometric price $A\log n$. We will see directly that $R_p=1$ for $p\nmid n$. For the trivial group take $D_p=R_p=1$ and $E_\lambda=0$.

**Theorem 1 (slope and one test).** Write $d_\rho$ for the degrees of the absolutely irreducible characteristic-zero representations, $\pi_\rho=d_\rho^2/n$, and $h(\pi)=-\sum\pi_\rho\log\pi_\rho$. Then
$$
 \begin{aligned}
 B(G)&=\tfrac12\log n+\tfrac12\sum_\rho\pi_\rho\log d_\rho
       =\tfrac34\log n-\tfrac14 h(\pi),\\
 0&\le E_\lambda(G)-\lambda B(G)
   \le\frac{\lambda^2}{8}\left(\sum_i a_i^{-1}\right)(\log n)^2 .
 \end{aligned}                                                     \tag{2}
$$
In particular $E'_{0^+}=B(G)$ on setting $E_0=0$. For the unit equilateral triangle ($a_i=1/2$), any $0<\lambda\le1/(4n)$ gives the decision
$$
 G\text{ abelian}\quad\Longleftrightarrow\quad
 \frac{E_\lambda(G)}{\lambda}<\tfrac12\log n+\tfrac14\log 2.           \tag{3}
$$
For given $n$ and $\lambda=1/(4n)$, a single price therefore detects commutativity and, in the affirmative case, recovers the isomorphism type by [A, Theorem 1].

**Theorem 2 (at every scale).** Suppose $G$ is solvable and has an abelian Sylow $p$-subgroup $P$. Put $N=O_{p'}(G)$, the largest normal subgroup of order prime to $p$. For the action of $P$ on $\operatorname{Irr}(N)$ put $P_\rho=\operatorname{Stab}_P(\rho)$. Then
$$
          R_p(G)=\sum_{\rho\in\operatorname{Irr}(N)}
                    \frac{d_\rho^2}{|N|}R_p(P_\rho).                  \tag{4}
$$
On the unit equilateral triangle, at **each** $\lambda>0$,
$$
             R_p(G)\ge R_p(P),\qquad
             R_p(G)=R_p(P)\quad\Longleftrightarrow\quad P\lhd G .
 \tag{5}
$$
Thus if $G$ is solvable and all its Sylow subgroups are abelian, [A, Theorem 2] evaluates the whole equilateral price curve using (4). For $G_0$ the direct product of those Sylow subgroups,
$$
                     E_\lambda(G)\ge E_\lambda(G_0)
$$
at each positive parameter, with equality precisely for abelian $G$.

**Theorem 3 (collisions).** There are arbitrarily large finite families of pairwise nonisomorphic groups of the same order, with all Sylow subgroups abelian, for which (1) agrees at **every** place, **every** positive arm triple and **every** positive parameter.

Theorem 7 below gives a positive one-number result in the same solvable class: all Sylow isomorphism types and all their normality indicators can be recovered, even with only an upper bound for the group order.

We prove the slope directly. The exact finite-place statements use the local direct-sum and product rules from [S, §§3–4]. No global slope result on Hermitian lattices is needed.

## 2. Fourier coordinates and the first variation

Work in an algebraic closure of $\mathbb Q_p$; all the Fourier matrices below are defined over a finite extension. We give the details behind the normalization. Use the elementary split group-algebra decomposition
$$
 K[G]\longrightarrow \bigoplus_\rho M_{d_\rho}(K),\qquad
                      x\longmapsto (\rho(x))_\rho.
$$
Indeed averaging a projection gives complete reducibility in characteristic zero. On the regular representation each irreducible occurs $d_\rho$ times, by evaluating equivariant maps out of it at the identity basis element and using Schur's lemma. This gives faithfulness and equality of dimensions. The same argument over $\overline{\mathbb Q}$ gives the same factors after algebraically closed extension. For the coefficient of the identity, denoted by $\tau$, taking the regular trace gives
$$
          \tau(x)=\sum_\rho (d_\rho/n)\operatorname{tr}(\rho(x)).
 \tag{6}
$$
We also recall why $d_\rho\mid n$. A class sum acts as a scalar algebraic integer since it acts integrally in the regular representation. This scalar is $|C|\chi_\rho(c)/d_\rho$ on the class $C$ of $c$. Multiply by $\chi_\rho(c^{-1})$ and sum over classes. The result is $n/d_\rho$ by averaging conjugation on the matrix algebra, whose invariant space is one-dimensional. Character values are sums of roots of unity, so this rational number is integral.

Choose integral matrices for every $\rho(g)$ by taking the span over the valuation ring of all translates of a lattice. View $T_G$ as the form $\tau(xyz)$ on three input lists. Let $U$ have as columns the inverse images of the matrix units in (6) in the group basis. In a column of type $\rho$ the entries are $d_\rho/n$ times integral matrix coefficients by pairing with $g^{-1}$. In all three lists multiply the columns of type $\rho$ by $(n/d_\rho)^{1/3}$. Denote this new matrix by $V$ and set $g_*=V^{\mathsf T}$. The transformed tensor is the direct sum of the forms $\operatorname{tr}(XYZ)$ with **unit** coefficients. In particular its maximum norm is one and its reduction is the same direct sum.

Write $u_\rho=v_p(n/d_\rho)\log p$, $b=v_p(n)\log p$. Pairing the columns of $U$ by $\tau(xy)$ gives $(d_\rho/n)$ times transpose-permutation matrices on the blocks; the starting pairing is a permutation. Taking determinants and then scaling the columns gives
$$
 \log|\det g_*|_p=\tfrac16\sum_\rho d_\rho^2 u_\rho,
 \qquad -2b/3\le\log s_j(g_*^{-1})\le b/3 .                         \tag{7}
$$
For the range, the entries of $V$ have modulus at most $e^{2b/3}$, and its inverse is the direct Fourier transformation with block rows scaled by $(d_\rho/n)^{1/3}$.

The following determinant estimate holds for **every** further change of bases $h_i$:
$$
       \log F_p((\bigotimes_i h_i g_*)T_G)
                     \ge\frac1n\sum_i\log|\det h_i|_p .             \tag{8}
$$
In fact the reduced tensor admits uniform marginals on its support in every basis. Here is a short proof using only the canonical minimizer at the start of [S, §3]. If this assertion fails, there are test weights of least total support weight at least zero with sum of the three uniform mean exponentials less than three. Minimize the latter subject to the former. The minimizer is unique: on any common splitting of two test filtrations feasibility is convex and the sum of exponentials is strictly convex. Existence follows by finitely many support patterns; bounded objective bounds weights above and concision then bounds them below. Failure of uniform support gives such a strict test by separation, shifting the least weight to zero and multiplying the weights by a small positive number.

The minimizing filtrations are thus invariant under the tensor symmetries. Independent block scalings in any leg, canceled in a second leg, split the filtrations by blocks. On each trace block the changes of variables $(X,Y,Z)\mapsto(PXQ^{-1},QYR^{-1},RZP^{-1})$ act irreducibly on each leg: diagonal scalings separate matrix units and permutations move any one to any other. The same is true in the dual. Thus each filtration has constant weight per block. Feasibility makes the total of these three weights nonnegative on each block, giving a sum of mean exponentials at least three by averaging. This is a contradiction. To get (8), make Smith decompositions of the $h_i$ and average the total log expansions with the uniform-marginal distribution on the surviving unit entries after the source isometries. The largest expansion there is at least the average.

The penalty in (1) for $h_i g_*$ is at least $a_i\log n-(\lambda/n)\log|\det h_i g_*|_p$ by Jensen. Thus (7)–(8) give
$$
 \Phi_p(G)-A\log n\ge-\frac{\lambda}{2n}\sum_\rho d_\rho^2 u_\rho.
$$
Using $g_*$ itself in (1) gives the reverse estimate up to at most $\lambda^2 b^2\sum_i a_i^{-1}/8$. Indeed the second derivative of a log exponential moment is a tilted variance, bounded by one quarter of the squared range. This proves the good-prime assertion and, summing the local inequalities and the exact infinite term, (2).

For a nonabelian group the one-dimensional characters account for at most $n/2$ since their number is the order of the abelianization. Hence $B(G)\ge\tfrac12\log n+\tfrac14\log 2$. For an abelian group, in (3) the excess over $\tfrac12\log n$ is at most $3(\log n)^2/(16n)\le3/(4e^2)<(\log 2)/4$. This proves Theorem 1.

## 3. Uniqueness and the coset test

At a finite place, call the three auxiliary norms $x\mapsto\|g_i x\|_{\max}$ trial norms. We may use one common algebraically closed valued extension with real log value group in which the minima exist, without changing the infima, by [S, §4]. Only finitely many minima are used at a time.

**Lemma 4.** For a concise tensor, the minimizing trial norms at a finite place are unique up to separately rescaling the legs.

To see this, take two norm tuples and on each leg split the two norms simultaneously by a basis. Interpolate the log lengths affinely. The log tensor norm is convex, being a maximum of affine functions. For the identity back to the starting norm, in this basis the matrix whose Smith lengths are to be taken is a fixed matrix with columns scaled by the reciprocals of the interpolated lengths. Thus the sum of the largest $j$ log Smith lengths is a maximum of finitely many affine functions, by minors. The full sum is affine. Majorization gives convexity of the penalty: the intermediate ordered length vector in logs is majorized by the interpolated ordered vectors, and log-sum-exp is symmetric and convex.

In addition, on a subinterval away from finitely many crossing points the individual log lengths are affine with slopes precisely the negatives of the interpolating slopes, in some order. Indeed at an interior point one can choose maximizing minors at successive sizes with nested column sets. Pivot on an entry of largest modulus, clearing its row and column integrally. The remaining block has entries of modulus at most that of the pivot; its successive largest minors, bordered by that pivot, give successive largest minors of the original matrix. This proves the assertion recursively, since each bordering is unchanged by the clearing operations. At a differentiability point the slopes of these maximizing affine functions are the slopes of the maxima. Differencing the nested sums proves the slope statement. Log-sum-exp is strictly convex in any direction other than simultaneous shift. Thus if the two tuples minimize, all interpolating slopes on each leg are constant, as asserted.

In particular a tensor symmetry by isometries of the starting norms preserves the minimizing norms on their respective legs, after normalizing the smallest expansion to one. In the case of $T_G$, the norm on each leg is invariant under all left and right translations by
$$
              (x,y,z)\longmapsto (a x b^{-1},b y c^{-1},c z a^{-1}),
$$
and under all group automorphisms.

**Lemma 5.** For $L\lhd G$ one has $R_p(G)\le R_p(L)$. If the quotient is solvable of order prime to $p$, equality holds.

Put the translated minimizing norms of $L$ on the cosets of $L$ and take orthogonal sums (maximum norms). The choice of coset representative does not matter. Each nonempty triple of cosets gives the tensor of $L$ up to the listed isometries separately in each leg. Indeed write the three inputs $a x,b y,c z$ with $x,y,z\in L$; if $abc\in L$ their product is
$$
       (abc)\,((bc)^{-1}x(bc))\,(c^{-1}yc)\,z.
$$
Thus the tensor norm is exactly the one for $L$, while the three penalties together increase by $A\log [G:L]$. This proves the inequality.

For equality first suppose that the quotient is abelian of order prime to $p$. Every character of the quotient, acting diagonally in the group basis by its values on the cosets, preserves the optimal norm on each leg: the same action on the three legs preserves $T_G$. Fourier averaging projects onto each individual coset with operator norm at most one since the quotient order is a unit. Therefore each minimizing norm is an orthogonal sum by cosets. Translation invariance gives identical norms on the copies. Looking just at the identity triple of cosets and counting the penalties gives the reverse inequality. A series of subgroups with successive abelian quotients gives the solvable case.

**Lemma 6.** For an abelian $p$-group $P$ and any proper subgroup $B<P$ one has $R_p(P)<R_p(B)$ on the unit equilateral triangle at all $\lambda>0$.

Indeed equality would give minimizing norms splitting over the cosets of $B$ by the construction in Lemma 5. In the explicit minimizing norms of [A, §§5–7] the opposite holds: for **any** two distinct group elements $x,y$ on the first leg,
$$
                \|e_x-e_y\|_{\rm trial}<\|e_x\|_{\rm trial}
                                       =\|e_y\|_{\rm trial}.           \tag{9}
$$
For $P=C_q$, $q=p^a$, the matrix defining that norm has rows the coefficients of
$$
           \gamma_j^{-1}\prod_{u<j}(X-\zeta_q^u),\qquad
                           0\le j<q.
$$
The $p$-valuations of the $\gamma_j$ are strictly increasing. In the last row the unscaled polynomial is $(X^q-1)/(X-\zeta_q^{q-1})$, all of whose coefficients are congruent to one in the residue field. Hence every column has its unique largest entry in the last row, and their differences have smaller norm. The permutation needed for the output convention does not affect this conclusion. Tensoring these minimizing matrices for the cyclic factors gives exactly the same property by [S]. Lemma 4 now contradicts coset splitting.

## 4. Removing a normal subgroup of order prime to the place

Here is a second local rule. Let $J=N\rtimes P$ with $p\nmid |N|$ and $P$ a $p$-group, not necessarily abelian. Then
$$
 D_p(J)=\sum_{[\rho]\in\operatorname{Irr}(N)/P}
              (d_\rho [P:P_\rho])^2 D_p(P_\rho).                     \tag{10}
$$
In particular (10) is an identity at every $\lambda$, not just at the derivative.

We give an integral proof. Use a sufficiently large finite splitting extension of $\mathbb Q_p$, enlarged as necessary, with valuation ring $\mathcal O$. The group algebra $\mathcal O[N]$ is the sum of the full matrix algebras $M_{d_\rho}(\mathcal O)$ by the Fourier and inverse Fourier matrices of §2: both are integral since $|N|$ is a unit. Denote the central block identities by $e_\rho$. Conjugation by $P$ permutes the blocks. For the sum of blocks in one orbit, put $e=e_\rho$, take left coset representatives $t_i$ of $P_\rho$ in $P$, and use matrix entries
$$
                             t_i u t_j^{-1},\qquad
                         u\in e\mathcal O[J]e .
$$
These multiply as matrix entries since $e t_j^{-1}t_k e$ vanishes for $j\ne k$. They span the orbit block by inserting $t_i e t_i^{-1}$ on both sides, so the orbit block is a full matrix algebra of size $[P:P_\rho]$ over the corner.

That corner consists of the summands $M_{d_\rho}(\mathcal O)\,e h$ for $h\in P_\rho$. The action on the matrix algebra is conjugation by some invertible integral matrix $U_h$ with integral inverse. Indeed the images of the usual matrix units still form matrix units; choose a generator of the first diagonal image line and transfer it to the others. The matrices can be made to satisfy the group law. To check this, first normalize their determinants to one by roots of units. Then
$$
 U_h U_k=c(h,k)U_{hk},\qquad c(h,k)^{d_\rho}=1 .
$$
Writing $s=|P_\rho|$ and $b(h)=\prod_{l\in P_\rho}c(h,l)$, the cocycle identity gives $c(h,k)^s=b(h)b(k)/b(hk)$. Since $d_\rho\mid |N|$, pick an integer $t$ with $st\equiv1\bmod d_\rho$. Replace $U_h$ by $b(h)^{-t}U_h$. Consequently the elements $U_h^{-1} e h$ commute with the block and multiply by the ordinary group law. The corner is $M_{d_\rho}(\mathcal O[P_\rho])$.

The identity coefficient on the orbit block is $(d_\rho/|N|)$ times the matrix trace followed by taking the identity coefficient on $P_\rho$. Indeed off-diagonal entries and corner components with $h\ne1$ have zero identity coefficient; on a diagonal entry use conjugation invariance and (6) for $N$. The scalar is a unit. The whole decomposition is by integral bases in both directions, hence preserves the local starting norms on passing to input lists.

For the unscaled matrix trace tensor of size $l$, the finite price is $A\log(l^2)$. One way to see it is (8) for a single block with the starting metric, followed by Jensen, with equality at the identity. A trace tensor over the group algebra of $P_\rho$ is its grouped product with $T_{P_\rho}$. Now the product and full direct-sum rules of [S] give (10). Dividing by $|J|$ and expanding each orbit shows that $R_p(J)$ is the right side of (4).

## 5. The solvable case and the boundary of reconstruction

Assume the hypotheses of Theorem 2. In $\bar G=G/N$ there is no nontrivial normal subgroup of order prime to $p$. We show that its Sylow $p$-subgroup is normal. Suppose $\bar G\ne1$ and put $V=O_p(\bar G)$. It is nontrivial since a minimal normal subgroup of a finite solvable group is elementary abelian. The abelian Sylow subgroup $\bar P$ centralizes $V$. If its centralizer $C_{\bar G}(V)$ were larger than $V$, take a minimal nontrivial normal subgroup $W/V$ of $\bar G/V$ contained in that quotient of the centralizer. It cannot be a $p$-group, and is thus elementary abelian at a different prime. But $V$ is central in $W$. Transfer $W\to V$ restricts to the automorphism $v\mapsto v^{[W:V]}$ of $V$: multiply $r_{wx}^{-1}w r_x$ over the left cosets $x$ with representatives $r_x$ to get the homomorphism. Its kernel has order prime to $p$ and $W$ is the direct product of $V$ and the kernel. The kernel is characteristic as the set of elements of order prime to $p$. This contradicts the defining property of $\bar G$. Thus $\bar P=V$.

It follows that $J=NP=N\rtimes P$ is normal in $G$, with solvable quotient of order prime to $p$. Lemma 5 and (10) give (4). For the equilateral price Lemma 6 forces equality in (5) exactly when $P$ fixes every irreducible of $N$. This is equivalent to $P$ preserving every conjugacy class of $N$: irreducible characters form a basis for class functions, as follows also from the split group-algebra decomposition. In that case each class has a point fixed by $P$ since its size is prime to $p$. Hence $C_N(P)$ meets all conjugacy classes. A proper subgroup cannot do this: the transitive action on its cosets would have at least one fixed point for each element, more than one for the identity, whereas the average is one. Therefore $P$ centralizes $N$. It is then the unique Sylow $p$-subgroup of $J$ and normal in $G$. Conversely normal $P$ commutes with the normal subgroup $N$ of coprime order. This proves (5). Applying the result at every prime, and using $R_p(G_0)=R_p(P)$ by Lemma 5, gives the global assertion in Theorem 2.

For Theorem 3 let $q$ be any odd prime and choose a prime $p$ with $q\mid p-1$, for instance a divisor of $2^q-1$. Let $\omega$ have order $q$ in $\mathbb F_p^\times$. For each nonzero residue $t$ modulo $q$ take
$$
       G_t=(\mathbb F_p^2,+)\rtimes C_q,\qquad
          \text{generator acting by }\operatorname{diag}(\omega,\omega^t).
$$
The normal Sylow $p$-subgroup is characteristic. Comparing eigenvalues after changing a generator of the quotient proves that $G_t$ and $G_{t'}$ are isomorphic exactly for $t'=t$ or $t^{-1}$. Hence there are $(q+1)/2$ isomorphism types. But Lemma 5 and (10) give respectively
$$
       D_p(G_t)=qD_p(C_p^2),\qquad
       D_q(G_t)=D_q(C_q)+q(p^2-1),
$$
since the nontrivial characters of the normal subgroup have free orbits. All other local values and the infinite one are determined by the order. Nothing here restricts the arm lengths except positivity. This proves Theorem 3.

## 6. One number recovers the Sylow data

**Theorem 7.** Let $G$ be solvable with all Sylow subgroups abelian. Given an integer $N\ge |G|$, one exact value $E_{1/(4N)}(G)$ on the unit equilateral triangle determines $|G|$, the isomorphism type of each Sylow subgroup, and whether each is normal. At primes where the Sylow subgroup is at most two-generated, the same number determines the entire distribution of isomorphism types of the stabilizers under the weights of (4), hence the whole equilateral local curve. This is an injectivity assertion for the specified data, not an efficient algorithm.

Write $n=|G|$, $d_p=v_p(n)$, and $P$ for a Sylow $p$-subgroup. Write $w_p(B)$ for the total weight in (4) of those $\rho$ with $P_\rho\simeq B$ (there $N$ denoted $O_{p'}(G)$). These are nonnegative rationals summing to one; $w_p(P)>0$ by the trivial character. The weight is one exactly for normal $P$ by §5. For an abelian $p$-group $B$ of order $p^h$ let $\mathcal B_B$ contain the numbers
$$
              b_i=p^{i-a}(i+p/(p-1)),\qquad 0\le i<a,
$$
once for each cyclic factor of order $p^a$, with repetitions. In particular $(p-1)\sum b_i=h$, summing over the multiset. By [A, §4] at the given parameter,
$$
             R_p(B)= p^{-h+h/(6N)}
                \prod_{b\in\mathcal B_B}
                    \sum_{j=0}^{p-1}p^{-jb/(2N)}.
$$
Together with (4) and the infinite term, this gives
$$
 \exp(2E_{1/(4N)}(G)/3)=
     \prod_{p\le N}\left[p^{d_p/(6N)}
               \sum_B w_p(B)R_p(B)\right].                           \tag{11}
$$
View $p^{-h}$ as part of the rational coefficient, not of the fractional exponent. In each bracket the coefficients now sum to one and the exponents range from at least $-d_p/(6N)$ to at most $d_p/(3N)$. These intervals lie in $[-1/12,1/6]$ since $d_p\le N/2$. The distinct monomials in the expansion are linearly independent over $\mathbb Q$, as in [A, §4]: over the cyclotomic field of a common denominator they have distinct Kummer characters. Indeed a ratio lying in the cyclotomic field would be totally real with a rational power, hence have rational square; this cannot happen for distinct exponent vectors in these intervals. Thus (11) determines the full rational expansion. Summing its coefficients over the exponents at all primes other than $p$ gives the single bracket at $p$.

The top exponent of that bracket is $d_p/(3N)$, attained by the constant digit choice for $P$ and no other type. Its coefficient is $w_p(P)/p^{d_p}$. This reads the order and the normality indicators. Measure each exponent downward from the top and multiply the distance by $2N$, calling the result the lag. Its form is
$$
                \frac{d_p-h}{3}+\sum_{b\in\mathcal B_B}j_b b ,
                     \qquad 0\le j_b<p .                              \tag{12}
$$
At lags strictly less than $1/3$ we see only the unknown type of $P$. After division by the top coefficient we have its digit product, truncated at that lag. Its smallest positive term for a factor $C_{p^a}$ occurs at
$$
                          \eta_a=\frac1{p^{a-1}(p-1)}
$$
and has coefficient one. Hence the smallest visible positive lag reads the largest remaining $a$ and the coefficient counts its multiplicity. Divide out those digit products and continue: division is valid for truncated series since all constant terms are one, and one may clear the exponents by a common denominator. This recovers every factor with $\eta_a<1/3$.

The only possible missing factors are $C_3$ at three and $C_2,C_4$ at two. At two, lag $1/2$ still has no contribution from proper stabilizers: the only possible extra order would require a sum of dyadic digits equal to $1/6$. Subtract the coefficient at $1/2$ accounted for by the recovered factors of $P$, again working after division by the top coefficient. The remainder is the multiplicity of $C_4$. The order now determines any remaining factors at either prime.

Finally suppose that $P$ is at most two-generated, so every subgroup is also at most two-generated. Remove known contributions in decreasing order of $h$, starting with $h=d_p$. At the next order $p^h$ take the lag $(d_p-h)/3$ as the new origin. Its coefficient gives the remaining total weight of that order divided by $p^h$. For $h>0$ the possible types are $C_{p^a}\times C_{p^{h-a}}$ with $a\ge h-a$, allowing the trivial factor. In decreasing order of $a$, the lag $\eta_a$ measured from this origin detects just this type among the remaining ones, with known multiplicity one or two, whenever $\eta_a<1/3$. The additional case $p=2$, $a=2$ is read at $1/2$ by the same dyadic argument. Subtract each full contribution as it is read. At most one type remains, determined by the total at the origin. Order one is automatic. Formula (4) and [A, Theorem 2] now give the last assertion.

## Local dependencies

* [S] [Deterministic adelic prices on a fixed metric star](fixed-star.md), §§1–4.
* [A] [One adelic number distinguishes finite abelian addition tables](one-adelic-number.md), Theorems 1–2 and §§5–7.
