# A sharp Euclidean pivot inequality and the length of cyclotomic integers

*Research manuscript. The theorem is compared with the specific results cited below, without a claim to have settled publication priority.*

## 1. Main result

Write \(\ell(x)\) for the least number of roots of unity whose sum is the cyclotomic integer \(x\). For any number field containing it put
\[
       Q(x)=\frac1{[K:\mathbf Q]}\sum_{\sigma:K\hookrightarrow\mathbf C}
                  |\sigma x|^2,\qquad
       H(x)=\max_{\sigma:K\hookrightarrow\mathbf C}|\sigma x| .
\]
Both are independent of the number field chosen. Let
\[
       M(n)=\inf_{\ell(x)=n}Q(x),\qquad B(n)=\inf_{\ell(x)=n}H(x)^2 .
\]
All logarithms are natural. For large \(n\), let \(P=P(n)\) be the largest prime for which
\[
                     \prod_{5\le p\le P}\frac{p-1}{2}\le n ,
\]
all products and sums in \(p\) below being over primes.

**Theorem.** For every sufficiently large integer \(n\),
\[
 \boxed{\begin{aligned}
    \log(n/M(n))&=\pi(P)\log 2+O(\log\log P),\\
    \log(n/B(n))&=\pi(P)\log 2+O(\sqrt P/\log P).
 \end{aligned}}                                                        \tag{1}
\]
In the first line a more precise bracket is
\[
 \sum_{5\le p\le P}\log\frac{2(p-1)}{p+1}-O(1)
       \ \le\ \log(n/M(n))\
       \le\sum_{5\le p\le P}\log\frac{2(p-1)}p+O(1).                    \tag{2}
\]
In particular the two multiplicative bounds on \(M(n)\) differ by at most an absolute constant times \(\log P\). For each large \(n\) the constructions giving the indicated orders for \(Q\) and \(H^2\) can be taken to be the *same* infinitely many inequivalent numbers (inequivalent under Galois automorphisms and multiplication by a root of unity).

If \(X=\log n,\ Y=\log X,\ a=\log 2\), both logarithms in (1) are
\[
             \frac{aX}{Y}\left(1+\frac{1+a}{Y}
                                      +O\left(\frac1{Y^2}\right)\right). \tag{3}
\]
In fact (1) determines the expansion to every fixed algebraic order in \(1/Y\); see §5.

For comparison, [J. H. Loxton, *On the maximum modulus of cyclotomic integers*, Acta Arith. 22 (1972), 69–85](https://matwbn.icm.edu.pl/ksiazki/aa/aa22/aa2216.pdf), Theorems 1 and 2, gives \(H(x)^2\gg_b n\exp(-bX/Y)\) for each \(b>\log2\), with failure at the endpoint on a subsequence. The proof in §6 also bounds the mean \(Q\); §7 supplies the quadratic-period products behind our lower construction, and the coefficient \(1+\log2\) in their asymptotic. The point here is the other direction at that precision, the finer product comparison, and uniformity in the integer \(n\). We use no quantitative representation theorem in the proof of (1).

## 2. A Euclidean inequality

For an integer \(p\) sufficiently large (not necessarily prime), let
\[
       b_p=\frac{2(p-1)}p,\qquad
       A_p=\frac{p^2}{4(p-1)},\qquad
       \delta_p=\frac{\log b_p}{\log A_p}.
\]
Here \(b_p A_p=p/2\). Given any \(p\) vectors in a real Hilbert space, write
\[
    d_{ij}=\|v_i-v_j\|^2,\qquad E=\frac1{p-1}\sum_{i<j}d_{ij}.
\]
For every \(\delta\ge0\),
\[
       \min_j\sum_i d_{ij}^{1+\delta}
          \le\max\{1,b_p A_p^{-\delta}\}E^{1+\delta}.                  \tag{4}
\]
When \(p\) is even, both branches are sharp: take two equal clusters at two distinct points, or a singleton against \(p-1\) coincident points.

**Proof.** We may assume \(E>0\). Write \(s=\delta_p\), \(r=1+s\); thus \(s\sim\log2/\log p\). We construct a probability distribution on pivots \(j\) satisfying simultaneously
\[
      \mathbf E_j\sum_i d_{ij}\le b_p E,\qquad
      \mathbf E_j\sum_i d_{ij}^{r}\le E^{r}.                            \tag{5}
\]
Hölder interpolation in the joint sum and expectation then gives (4) for \(0\le\delta\le s\), since \(b_p^{1-\delta/s}=b_p A_p^{-\delta}\). For \(\delta>s\), pick a pivot with the second bound in (5), and use monotonicity of the finite-dimensional power norms.

First translate the mean to zero and scale to \(\sum_i\|v_i\|^2=p\), so \(E=p^2/(p-1)\). Choose a point \(v_j\) of smallest squared norm \(b\le1\). Write \(d_i=d_{ij}\), \(l_i=\|v_i\|^2-b\). Then
\[
        \sum d_i=p(1+b)\le b_p E,\qquad
        \sum (d_i+l_i)=2p.
\]
For every \(d_i\le p-p^{3/4}\) we have
\[
                         d_i^{1+s}\le 4^s(d_i+l_i).                    \tag{6}
\]
For \(d_i\le4\) this is immediate. Otherwise \(l_i\ge d_i-2\sqrt{d_i}\), by the triangle inequality and \(b\le1\). It suffices that \((d_i/4)^s+2/\sqrt{d_i}\le2\). The left side is convex as a function of \(\log d_i\). It equals 2 at 4; at the other endpoint use \((p/4)^s\le2\), so the first term is at most \(2-2s p^{-1/4}\) by concavity of \(x^s\), and the second is \(O(p^{-1/2})\). Thus, if all the \(d_i\) are in this range, summing (6) gives (5), since \(2p\,4^s=E^{1+s}\).

Otherwise there is an outlier \(v_*\) of squared norm at least \(p-O(p^{3/4})\). Rescale now to \(E=1\). Let \(I\) consist of the other \(n=p-1\) points, let \(a\) be their mean, and put
\[
          D=\sum_{\substack{i<j\\ i,j\in I}}d_{ij},\qquad
          x_j=v_j-a,\quad e_j=\|v_*-v_j\|^2\quad(j\in I).
\]
Then \(D=n\sum_{j\in I}\|x_j\|^2=O(p^{3/4})\) by the bound on the outlier before rescaling, and \(\sum_{I}e_j=n-D\). Put \(b'=v_*-a\). Its squared norm is \(1-D/n-D/n^2\), so
\[
                   \sum_{I}(e_j-1)^2\ll D^2/n+D/n.                     \tag{7}
\]
This follows by expanding \(e_j=\|b'\|^2-2\langle b',x_j\rangle+\|x_j\|^2\). In particular \(e_j=1+o(1)\) uniformly (use \(\|x_j\|^2\le D/n\) directly). Taylor's inequality on \([1/2,2]\) consequently gives
\[
                 \sum_{I} e_j^{r}\le n-rD+o(sD).
\]
Here \(D^2/n+D/n=o(sD)\) for \(D>0\), and \(D=0\) is immediate throughout.

Discard the \(h\le 2D\) indices with \(\|x_j\|^2>1/p\), leaving \(I'\). The discarded sum of \(e_j^r\) is at least
\[
 h-O\left(hD/n+\sqrt{hD/n}+D/n\right)=h-o(sD),
\]
by the same expansion and Cauchy–Schwarz on those indices. For the remaining pivot choices, the total contribution toward *other* points in \(I\) satisfies
\[
              \sum_{j\in I'}\sum_{i\in I}d_{ij}^r\le(1+O(1/p))D .
\]
Indeed pairs with both ends retained have \(d_{ij}\le4/p\) and
\(2(4/p)^s=(p/(p-1))^{1+s}=1+O(1/p)\); pairs retained at just one end are counted once and have \(d_{ij}\le2D/n<1\). Adding the outlier contribution gives a total at most
\(n-h-sD+o(sD)\le n-h\). The uniform distribution on \(I'\) therefore gives the second inequality of (5). It also gives the first since the total of the first powers over these pivots is at most \(n-D+2D=n+D\), and \((n+D)/(n-h)=1+o(1)<b_p\). This closes the proof of (4).

## 3. Tensoring the inequality

A shortest expression for an element of \(\mathbf Q(\zeta_N)\) may be taken in that field, and in fact every shortest expression uses roots from the field. To see this, adjoin the orders of the terms to get an ambient modulus. In dropping an unnecessary power \(p^\nu,\nu\ge2\), the \(p\) residues of its exponents are independent over the smaller field, so all terms of nonzero residue would form zero groups. In dropping an unnecessary odd prime with exponent 1, the sums in the \(p-1\) nonzero colors after stripping the \(p\)-parts must be equal. Either they vanish, or replacing these colors by minus the shortest of them (with \(p\)-parts stripped) saves terms. The prime 2 to the first power does not change the field. This proves the assertion by descent.

For \(0\le\delta\le1\), every cyclotomic integer satisfies
\[
        \ell(x)\le C Q(x)^{1+\delta}
                   \prod_{\substack{p\mid N\\p\ge p_0}}\max(1,b_p A_p^{-\delta}),           \tag{8}
\]
where \(p_0\) is an absolute cutoff above which (4) holds, enlarged so \(\delta_p\) is decreasing and \(<1\). Here \(N\) is any ambient cyclotomic modulus. To prove this, first note that a fixed finite family of fields satisfies the bound without the product: expand in an integral basis of roots of unity, use equivalence of norms and \(Q(x)\ge1\) off zero. Reduce all prime powers to squarefree moduli using
\[
                  Q(\sum_{i=0}^{p-1}\zeta_{p^\nu}^i x_i)
                             =\sum_{i=0}^{p-1}Q(x_i)\quad(\nu\ge2),
\]
where the \(x_i\) lie in the field for the modulus divided by \(p\). This is the relative trace and the integral power basis. Lifting the representations costs at most the sum of their lengths and \(\sum Q(x_i)^{1+\delta}\le(\sum Q(x_i))^{1+\delta}\).

For a new squarefree prime write \(x=\sum_{i=1}^p\zeta_p^i x_i\) with integral coefficients in the preceding field. These coefficients are defined up to a common translation and
\[
                 Q(x)=\frac1{p-1}\sum_{i<j}Q(x_i-x_j)
\]
by averaging. For every \(j\), the same element is represented using \(x_i-x_j\) instead of \(x_i\). Thus (4) gives exactly the multiplicative cost in (8), by induction from the bounded squarefree part. This proof uses only the identities behind the classical prime decomposition; no control of a particular chosen shortest expression at intermediate stages is required.

Apply (8) with \(\delta=\delta_P\), where \(P=P(n)\) as in §1. Since the product stops at \(P\),
\[
 (1+\delta)\log(n/Q(x))
       \le\log C+\sum_{p_0\le p\le P}\log b_p
                  +\delta\left(\log n-\sum_{p_0\le p\le P}\log A_p\right).
\]
The identity \(b_p A_p=p/2\) and the definition of \(P\) imply
\(\log n-\sum_{p_0\le p\le P}\log(p/2)=O(\log P)\): changing \((p-1)/2\) to \(p/2\) costs \(O(\log\log P)\) and the unused last factor costs \(O(\log P)\) by Bertrand's postulate. As \(\delta=O(1/\log P)\), this proves the right side of (2).

## 4. Exact lengths for every integer

For odd \(p\ge5\) put
\[
   \alpha_p=\sum_{j\ \mathrm{nonzero\ square}\bmod p}\zeta_p^j,\quad
   m_p=(p-1)/2,\quad
   x_j=\prod_{i=1}^{j}\alpha_{p_i},\quad n_j=\prod_{i=1}^{j}m_{p_i},
\]
where \(p_i=5,7,11,\ldots\), and \(x_0=n_0=1\).
The elementary quadratic Gauss sum gives
\[
 Q(\alpha_p)=\frac{p+1}{4},\qquad H(\alpha_p)\le\frac{\sqrt p+1}{2}.
\]
For example, if \(g=\sum_a(\frac ap)\zeta_p^a\), multiplying the exponent by a unit changes \(g\) by its quadratic sign, and additive orthogonality gives \(|g|^2=p\). Thus the conjugates are \((-1\pm g)/2\) with equal multiplicities. The energies multiply over distinct primes.

We have \(\ell(x_j)=n_j\) exactly. In a representation of \(\alpha_p y\) with \(y\) in the preceding field, group by \(p\)-colors, using the field descent established in §3. The stripped sums are \(y+c\) on the \(m_p\) selected colors and \(c\) on the others for one common \(c\). The length is at least \(m_p(\ell(y+c)+\ell(c))\ge m_p\ell(y)\). The obvious expression realizes the lower bound. In particular
\[
              R_j=n_j/Q(x_j)=\prod_{i\le j}
                                       \frac{2(p_i-1)}{p_i+1}.         \tag{9}
\]

Let \(n_k\le n<n_{k+1}\). Write \(n=\sum_{j=0}^k f_j n_j\) by successive division, \(0\le f_j<m_{p_{j+1}}\). If there is only one summand, replace it by \(m_{p_k}\) copies of \(n_{k-1}\). Thus there are at least two summands, with \(f_j\le m_{p_{j+1}}\) after this adjustment. Take the corresponding \(f_j\) copies of \(x_j\), each multiplied by a different power of a primitive \(2^a\)-th root \(\xi\), with exponents between 0 and \(2^{a-1}-1\). Their sum \(x\) has
\[
               \ell(x)=n,\qquad Q(x)=\sum_j f_j n_j/R_j .
\]
Indeed those powers are an integral basis over the odd field and orthogonal for \(Q\); in any shortest representation every root is a signed basis power times a root of the odd field. Since \(R_k/R_j\le2^{k-j}\) and \(f_j n_j\le n_{j+1}\), the displayed sum is \(O(n/R_k)\). Explicitly, \(j=k\) contributes at most \(n/R_k\); for \(j<k\), after division by \(n/R_k\) the cost is at most \(2(2/3)^{k-j-1}\), as all radices after the first are at least 3. This proves the left side of (2).

For the house, (9) and the Gauss bound give
\[
      H(x_j)^2\le Q(x_j)\exp\left(O(\sum_{5\le p\le P}p^{-1/2})\right).
\]
There are \(O(P^2)\) summands by Bertrand's postulate, so Cauchy–Schwarz applied to their absolute values and partial summation using the prime number theorem bound \(H(x)^2\) by
\[
                    \frac{n}{R_k}\exp(O(\sqrt P/\log P)).
\]
Together with \(H^2\ge Q\) and Mertens' sum for the primes, this proves both assertions of (1).

To see inequivalence, choose the exponents once and for all with first exponent zero and last exponent an odd integer \(d>0\), increasing the last exponent by one if necessary. Let \(a\) increase with \(2d<2^{a-1}\). In \(x\bar x\) the coefficient of \(\xi^d\) is nonzero from the two extreme terms and cannot cancel another power modulo \(2^{a-1}\). The involution \(\xi\mapsto-\xi\) fixing the odd field does not fix \(x\bar x\). Consequently distinct values of \(a\) give inequivalent numbers, since multiplying \(x\) by a root leaves \(x\bar x\) unchanged and Galois conjugacy preserves the smaller cyclotomic subfields.

## 5. The asymptotic expansion

By the definition of \(P\),
\[
             X=\vartheta(P)-a\pi(P)+O(\log P).
\]
Let \(y\) be the large solution of \(y-a\,\mathrm{Li}(y)=X\), using any fixed conventional additive constant for the logarithmic integral. The last display and the classical prime number theorem with its exponential remainder give \(P\sim X\) and
\[
 \log(n/M(n)),\quad\log(n/B(n))
                = a\,\mathrm{Li}(y)+O(X e^{-c\sqrt{\log X}})           \tag{10}
\]
for some \(c>0\), because the derivative of \(y-a\,\mathrm{Li}(y)\) tends to 1. This simultaneously gives every fixed inverse-logarithmic order. For the first two, \(y=X+aX/Y+O(X/Y^2)\) and
\(\mathrm{Li}(y)=y/\log y+y/\log^2 y+O(y/\log^3y)\), yielding (3).
