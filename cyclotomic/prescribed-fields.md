# Prescribed conductors, primitive powers and small houses

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. This is a companion to [Simultaneous bounds for the conjugates of a cyclotomic integer of prescribed length](simultaneous-bounds.md), abbreviated S. No priority claim is made.*

**中文导读。** 除了让所有共轭都小，还可以要求它们来自指定的圆分域。我们构造的数取任意正整数次幂后仍生成整个域，乘上复共轭后则生成最大实子域。反过来，若预先指定的是最短表示长度 $n$，也能把导子限制为大小可控的奇平方自由数。这里的导子界是构造上界，不是精确最小值。

## 1. Two additional constraints

Use the length $\ell(x)$, mean square $Q(x)$ and house $H(x)$ of S. Write $K_N=\mathbb Q(\zeta_N)$, $K_N^+$ for its maximal real subfield, and

$$
 \lambda(N)=\sum_{p\mid N}1/p,\qquad
 b=-\log(1-e^{-2}),\qquad \alpha=2-b .
$$

Use usual cyclotomic conductors, so $N\not\equiv2\bmod4$. Call a nonzero element of $K_N$ **fully generating** here if

$$
       \mathbb Q(x\bar x)=K_N^+,\qquad
       \mathbb Q(x^r)=K_N\quad\text{for every integer }r\ge1.          \tag{1}
$$

**Theorem 1.** Uniformly over all such conductors $N$, with $\omega(N)$ the number of distinct prime divisors,

$$
  2^{\omega(N)} e^{-\alpha\lambda(N)}
    \ll
     \sup_{\substack{x\in\mathcal O_{K_N}\\x\ \mathrm{fully\ generating}}}
             \frac{\ell(x)}{H(x)^2}
    \le \sup_{0\ne x\in\mathcal O_{K_N}}\frac{\ell(x)}{Q(x)}
    \ll 2^{\omega(N)}e^{-\lambda(N)} .                                \tag{2}
$$

In particular along conductors with bounded $\lambda(N)$ the two extremal ratios both have order $2^{\omega(N)}$. Prime powers in $N$ need not be bounded.

**Theorem 2.** Let $p_1=5,p_2=7,\ldots$ run through the primes starting at 5. Let $n_j=\prod_{i\le j}(p_i-1)/2$, choose $k$ by $n_k\le n<n_{k+1}$, and write $P=p_k$. For every sufficiently large integer $n$ there is an odd squarefree $N$ and a fully generating cyclotomic integer $x$ of conductor $N$ such that

$$
     \ell(x)=n,\qquad H(x)^2\ll n\,2^{-k}(\log P)^{\alpha},
     \qquad N\ll n\,2^{k}(\log P)^{1-\log2}.                           \tag{3}
$$

With the same $n$ and house bound one gets infinitely many different odd squarefree conductors if the upper bound on $N$ is omitted.

Only one prime, raised to its prescribed exponent in Theorem 1, is used for mixing the conjugates and distinguishing them. The reason this works is that the discrete interpolation in S may be strengthened to a bound on the **entire unit circle**. A second, separate device uses the autocorrelation of a short polynomial to force (1).

## 2. A continuous polynomial on an arbitrary set of primes

Let $I$ be any finite set of primes at least 5, in increasing order. Use the construction of S §2 on this ordered set, not necessarily an initial segment of the primes. Thus $m_p=(p-1)/2$, $W_I=\prod_{p\in I}m_p$, and $T$ is the number of blocks closed on reaching $\sum1/m_p\ge2$. Define

$$
 E=2^T W_I,\qquad Q_0=Q(y),\qquad R=E/Q_0,\qquad
 \lambda_I=\sum_{p\in I}1/p,
$$

where $y$ is the product of differences and the final unfinished product in S. In particular $Q_0\ge1$. Equations S(2)–(4) give, uniformly,

$$
              T=\lambda_I+O(1),\qquad
              \log R=|I|\log2-\alpha\lambda_I+O(1).                   \tag{4}
$$

Indeed deleting primes cannot make any closing prime earlier. The reciprocal sum of the closing primes remains bounded, and the total second-order Taylor errors are bounded by a constant times $\sum_{n\ge2}n^{-2}$. In particular, for large $T$ the primes in the last $\lceil T/2\rceil$ completed blocks still exceed $\exp(\exp(cT))$ for an absolute $c>0$.

We claim there is a polynomial $X_I(z)=\sum c_i z^i$, with cyclotomic integer coefficients in the field of $I$, having the following properties for $K=2^{\lceil DT\rceil}$, with $D$ a sufficiently large fixed absolute constant:

$$
 \begin{split}
   &\deg X_I\le4K,\qquad
      \sup_{\sigma,\ |z|=1}|(\sigma X_I)(z)|^2\ll K Q_0,\\
   & K E\le L_I:=\sum_i\ell(c_i)
              \ll K E\prod_{p\in I}(1+1/p).
 \end{split}                                                         \tag{5}
$$

The empty set can use $X_\varnothing=1$.

### 2.1. The low coefficients

For sufficiently large $T$, apply the sign choice and low-degree argument of S §§3–4 unchanged except that the grid now consists of all $8K$-th roots of unity. The initial mixture still uses just $K$ slots at frequencies $0,\ldots,K-1$. The only cost is replacing a union bound over $K$ points by one over $8K$; (9)–(12) of S are uniform on the unit circle. Thus for every grid point $z$ there is a function $F_z$ with uniformly bounded sup norm and exactly the prescribed Walsh projection through degree $J=1024T$. We maintain the real symmetry of S §5.

To interpolate without paying a logarithm at this stage, use the kernel $V=2F_{2K}-F_K$ with

$$
      F_m(z)=m^{-1}|1+z+\cdots+z^{m-1}|^2\qquad (|z|=1).
$$

Its multiplier is 1 for $|i|\le K$ and zero for $|i|\ge2K$. Define the interpolant by averaging $V(z/\xi)F_\xi$ over all grid points $\xi$. This has frequencies $|i|\le2K$; it reproduces the prescribed low projection because no frequencies alias. It has norm at most three times the grid supremum, since the two nonnegative kernels each have grid average 1 at every $z$. Its multipliers are real, so the required symmetry is preserved. Consequently (13) of S now holds on the full circle with the sum over $-2K\le i\le2K$ and the original normalization $W\sqrt K$ of S. At degrees through $J$ the extra slots have all coefficients zero.

### 2.2. The higher degrees

Proceed through the remaining Walsh degrees $r>J$ as in S §5. For each subset to be rounded, independently round in the $4K+1$ slots. The same centered bounded-sum estimate now controls the grid of $8K$ points, with at most a constant factor in S(14). Make the Walsh extensions (7) of S on that grid and symmetrize. To realize just this step on the circle, project the extension back to $|i|\le2K$ by discrete Fourier interpolation with the Dirichlet kernel

$$
                     \mathcal D(z)=\sum_{i=-2K}^{2K}z^i.
$$

The new low-degree correction is reproduced exactly, since its frequencies already belong to this band. The projection costs $O(\log(2K))$ in sup norm: on the unit circle $|\mathcal D(e^{it})|\le\min(4K+1,1/|\sin(t/2)|)$, and averaging over the grid translates gives the harmonic bound. **Only the fresh correction** is subjected to this projection at each step; earlier terms are left alone. Thus the entire added sup cost is bounded by

$$
        C(\log(2K))^{3/2}
                     \sum_{r>J}6^r\lambda_I^{r/2}/\sqrt{r!}=o(1).
$$

All real coefficient arrays now satisfy the integral congruences S(6). Shift frequencies by $2K$, giving an ordinary polynomial. Its circle bound in (5) follows from (5) and (13) of S. Each of the original $K$ slots has the certificate S(3), transported by its own signs, giving $\ell(c_i)\ge E$ there. This proves the lower length bound. By Parseval and the circle bound, $\sum_i Q(c_i)\ll K Q_0$. Applying S(16) coefficient by coefficient gives the upper bound in (5), using

$$
  R^{-1}\prod_{p\in I}\frac{2(p-1)}p
       =\prod_{p\in I}(1+1/p)
            \prod_{S\ {\rm completed}}(1-\tau_S).
$$

When $T$ is bounded by the fixed threshold above, so is $\lambda_I$. There is a direct alternative valid even for arbitrarily many primes of tiny total reciprocal sum. Start with the constant Walsh function 1 in S(5), before multiplying by $Z\chi_I\epsilon_I$. Keep the coefficient indexed by the empty set equal to 1. At each higher degree round to the nearest permissible class in S(6) and lift using S(7), preserving the symmetry that flips the signs for imaginary primes and conjugates the output. The total sup cost is at most
$\sum_{r\ge1}6^r\lambda_I^{r/2}/\sqrt{r!}=O(1)$.
The resulting integer $c$ has $H(c)^2\ll Z^2\le Q_0$ since $Q_0/Z^2\ge1$ by S(2). The constant-color certificate, with no differences on any block, gives $\ell(c)\ge W_I$. Use $K2^T$ copies if needed for the lower bound in (5): more simply multiply $c$ by the ordinary positive integer $K2^T$ and use the same linear certificate. This multiplication costs only an absolute factor as $T$ is bounded. The constant polynomial so obtained satisfies the upper bound as well, by S(16) and the displayed product. This completes (5).

## 3. Marking a polynomial so that all powers generate

Write $N=q^a M$ where $q$ is an odd prime, $q\nmid M$, $a\ge1$. Let $\xi$ be a primitive $q^a$-th root. Suppose $X$ has coefficients in $\mathcal O_{K_M}$, degree less than $w$, and $w\ge2,\ q>256w$. Take a sign polynomial $U_w$ with exactly the exponents $0,\ldots,w-1$ and circle supremum $O(\sqrt w)$, as in S §6. Set

$$
                Y(z)=\zeta_M+z^w X(z)+z^{3w} U_w(z),
                \qquad x=Y(\xi).                                     \tag{6}
$$

Use $\zeta_1=1$. Then

$$
    \ell(x)=1+w+\sum_i\ell([z^i]X),\qquad
    H(x)\le1+C\sqrt w+\sup_{\sigma,|z|=1}|(\sigma X)(z)|,              \tag{7}
$$

and $x$ is fully generating.

Indeed the only relations on the $q^a$ powers over $K_M$ are the sums on each full residue class modulo $q^{a-1}$. These disjoint relations have the dimension of the kernel by the degree formula. In particular any relation with fewer than $q$ nonzero terms is trivial. Every root in the compositum is a power of $\xi$ times a root in the base. By prime removal in S §2, a shortest expression may be grouped accordingly; all other coefficient arrays differ from the given one by common translations in those classes. In each class strictly more than half of the given coefficients are zero. A translation by $u$ adds $\ell(u)$ on every zero and saves at most $\ell(u)$ on each other slot. This proves the length equality. The house bound is immediate.

Let $d=4w-1$. The support $D$ of the Laurent coefficients of $Y(z)\overline{Y(1/\bar z)}$ is contained in $[-d,d]$. It contains the full interval $3w,\ldots,4w-1$: the coefficients there are $\pm\bar\zeta_M$, from the last block against the constant only. If an automorphism with multiplier $a'$ modulo $q^a$ fixes $x\bar x$, then $a'D=D\bmod q^a$, with equality also of the corresponding transformed coefficients. This follows from the sparse independence above since the union of supports has fewer than $q$ elements.

The images of that interval form an arithmetic progression in $[-d,d]$ with ordinary integer step $A$ representing $a'$. Indeed all successive differences are in $[-2d,2d]$, in which no two different integers are congruent modulo $q^a$. Thus $|A|(w-1)\le2d$, so $|A|\le14$. Now $|A|d<q^a/2$, and $d\in D$ forces $|A|\le1$. After composing with complex conjugation if necessary, the automorphism fixes $\xi$. The coefficient at $d$ forces it to fix $\zeta_M$ as well. Thus $\mathbb Q(x\bar x)=K_N^+$.

An automorphism fixing $x^r$ must fix $x\bar x$, since every conjugate of the latter is positive. Only complex conjugation could still intervene. But $x/\bar x$ is not a root of unity. Otherwise, by the same sparse independence, the support of $Y$ is a translate of its reflection modulo $q^a$. It contains 0 and $d$, so the translating residue must be $d$ itself: the image of 0 lies in $[0,d]$, and subtracting $d$ from that image must still give a residue in $[0,d]$. This would reflect the full last $w$ positions onto the first $w$, where only the constant occurs. This is impossible. We have proved (1).

## 4. Proof for every conductor

For large largest prime divisor $q$ of $N$, put $M=N/q^{v_q(N)}$ and take $I$ to consist of all primes at least 5 in $M$. Use (5) with $w=4K+1$. The reciprocal prime estimate gives $K\ll(\log q)^C$, so $q>256w$ when $q$ is sufficiently large. Since $Q_0\ge1$, (7) yields

$$
                  \ell(x)\ge K E,\qquad H(x)^2\ll KQ_0 .
$$

Only the primes $2,3,q$ could be missing from $I$; now (4) gives the lower bound of (2). If all prime divisors are bounded by a fixed constant, the lower bound up to an absolute factor follows by taking $x=1+3\zeta_N$ for $N>2$. Here $x\bar x=10+3(\zeta_N+\bar\zeta_N)$. The quotient $x/\bar x$ cannot be a root of unity: it would be congruent to 1 modulo $3\mathcal O_{K_N}$ because $\bar x\equiv1\bmod3$, and any nonzero difference of a root from 1 has all conjugates of modulus at most 2, so cannot be divisible by 3. Equality $x=\bar x$ is excluded by $N>2$. For $N=1$ take 1.

For the upper bound, first descend all prime powers as in S, Appendix A.2: each step is an orthogonal sum for $Q$, and costs at most the sum of the lengths. On squarefree odd conductors use S(16), whose proof applies also to 3. The first power of 2 is immaterial. Thus

$$
          \ell(x)/Q(x)\le\prod_{p\mid N,\ p\text{ odd}}2(p-1)/p
                          \ll 2^{\omega(N)} e^{-\lambda(N)}.
$$

This proves Theorem 1.

## 5. Proof at every prescribed length

For the initial segment of $j$ primes write $X_j,K_j,L_j,E_j,R_j,T_j$ for the data in (4)–(5). Thus $E_j=2^{T_j}n_j$. At $j=0$ all numerical data are 1 except $T_0=0$. Put $l=k-3$ and

$$
                       w=\left\lceil 20 n/E_l\right\rceil,
                       \qquad n'=n-1-w.
$$

Here $w=o(n)$, and $w\gg P^3/(\log P)^{\log2}$ by (4) and Bertrand's postulate for the three omitted factors. Greedily divide $n'$ by $L_l,\ldots,L_0$, obtaining multiplicities $f_j$ with $\sum f_jL_j=n'$ and $f_j L_j<L_{j+1}$ for $j<l$.

Concatenate the polynomials

$$
                       X_j(z)\,U_{f_j}(z^{4K_j+1})
$$

for nonzero $f_j$, reserving $(4K_j+1)f_j$ positions for each. Here $U_f$ is a sign polynomial as in §3. The top block uses at most $5n/E_l$ positions. For $j<l$, (5) gives

$$
          (4K_j+1)f_j\le 5 L_{j+1}/E_j
                           \ll K_{j+1}p_{j+1}\log(2p_{j+1}).
$$

Since $K_{j+1}\ll(\log P)^C$, these earlier blocks together cost $O(P^2(\log P)^{C+1})=o(w)$ positions. Thus the resulting polynomial $X$ has degree less than $w$ and total coefficient length $n'$. Exactly as in S(17)–(18),

$$
       \sup_{\sigma, |z|=1}|(\sigma X)(z)|
        \ll\sum_{j\le l}\sqrt{f_j L_j/R_j}
        \ll\sqrt{n/R_k},
$$

because $L_{j+1}/L_j\to\infty$ by (5), while $R_{j+1}/R_j$ is bounded above. Also $w\ll n/R_k$, since $R_k\ll 2^k$ and $E_l\ge 2^k$ eventually.

Choose a prime $256w<q<512w$, put $M=\prod_{i\le l} p_i$, $N=qM$, and apply (6)–(7). By construction $\ell(x)=n$ and (1) holds. Formula (4) gives the house bound in (3). Finally

$$
      N\ll n M/E_l
        =n\,2^l\,2^{-T_l}\prod_{i\le l}(1-1/p_i)^{-1}
        \ll n\,2^k(\log P)^{1-\log2}.
$$

This $N$ is odd and squarefree, hence is the actual conductor of $K_N=\mathbb Q(x)$. Taking arbitrarily large labeling primes $q$ proves the final assertion. In fact the resulting numbers are inequivalent under roots and conjugation: their squared moduli generate different maximal real fields, as is already clear from their degrees $(q-1)\varphi(M)/2$.
