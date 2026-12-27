# 球面弦长能量：临界点本身也失稳

**Status:** paper proof, internally independently checked; not externally peer-reviewed. This is a local result, not a global classification or a priority claim.

在正交子空间中放置一个含 \(M\) 个顶点的正单形和 \(k\) 对对跖点，研究弦长正幂和
\[
S_\alpha=\sum_{i<j}\|x_i-x_j\|^\alpha,\qquad 0<\alpha<2.
\]
此前的[二阶判据](spherical-energy-one-simplex-antipodal-thresholds.md)给出了首次失稳阈值，但在阈值处 Hessian 多出零方向，二阶信息不足。下面证明：凡存在该阈值，临界点本身**不是局部最大值**。\(k\ge2\) 的证据为四阶；\(k=1\) 为三阶。

## Notation and the explicit curves

Put \(m=M-1,\ t=\alpha/2,\ u=1-t,\ r=2^{-u},\ s=(m/(m+1))^u\). Minimize
\[
E=\sum_{i<j} f(g_{ij}),\quad
g_{ij}=x_i\cdot x_j,\quad f(g)=[1-(1-g)^t]/t .
\]
Indeed \(S_\alpha=2^t(\binom{M+2k}{2}-tE)\). The \(M\)-point simplex consists of \(z\) and \(m\) base points
\(bz+\sqrt{1-b^2}\,v_j\), where the \(v_j\) form a regular simplex of \(m\) points in \(z^\perp\), and initially \(b=-1/m\). The other points have the form \(a_i z\pm\sqrt{1-a_i^2}\,e_i\) for orthogonal unit axes \(e_i\) perpendicular to the original simplex span. Initially \(a_i=0\).

For reproduction the complete inner-product list, omitting constant pairs, is:

| Pair | Inner product | Multiplicity |
|---|---|---|
| \(z\) and base | \(b\) | \(m\) |
| Two base points | \((m b^2-1)/(m-1)\) | \(\binom m2\) |
| Within pair \(i\) | \(2a_i^2-1\) | 1 |
| Between pairs \(i,j\) | \(a_i a_j\) | 4 |
| Pair \(i\) with \(z\) | \(a_i\) | 2 |
| Pair \(i\) with base | \(a_i b\) | \(2m\) |

All the Taylor expansions below are ordinary analytic expansions at \(h=0\) since the starting pairs are distinct. In particular \(f'(g)=(1-g)^{-u}\), \(f''(g)=u(1-g)^{-u-1}\), and \(f'''(g)=u(1+u)(1-g)^{-u-2}\).

## Two or more pairs: quartic descent at the first threshold

For \(k\ge2,\ m\ge3\), the first threshold satisfies \(r=1-u(m+1)/(2m)\). Take
\[
b=-1/m+\eta h^2,\quad a_1=h+\nu h^2,\quad a_2=-h+\nu h^2,\quad
\eta=8/3,\qquad \nu=-m\eta/4 ;
\]
all other \(a_i=0\). Changing the sign of \(h\) exchanges the two active pairs, so the energy is even. Writing \(A=s(1+u/(m-1))\), the contributions are:
 
| Pair family | Coefficient of \(h^2\) | Coefficient of \(h^4\) |
|---|---:|---:|
| Within simplex | \(0\) | \(m^2A\eta^2/2\) |
| Within active antipodal pairs | \(4r\) | \(4r\nu^2+2ur\) |
| Between the two active pairs | \(-4\) | \(4\nu^2+2u\) |
| Active pairs with simplex | \(2u(1+1/m)\) | \(4m\eta\nu+2u(1+1/m)\nu^2-4u\eta+2u(1+u)(1-m^{-2})\nu+u(1+u)(2+u)(1+m^{-3})/6\) |

The \(h^2\) sum vanishes. The combined \(\nu^2\) coefficient is 8, so substituting the stated \(\nu\) gives the fourth coefficient \(Q\):
\[
Q/u=2(1+r)+\frac{(1+u)(2+u)(1+m^{-3})}{6}
+\frac{m^2(A-1)\eta^2}{2u}
-\left[4+\frac m2(1+u)(1-m^{-2})\right]\eta .
\]
Convexity in \(u\) gives \(s\le1-u/(m+1)\) and hence \((A-1)/u\le2/(m^2-1)\). Therefore \(Q/u\le4+28/27+8-128/9=-32/27\). Thus \(E(h)-E(0)=Qh^4+O(h^6)<0\) for all sufficiently small nonzero \(h\). Extra inactive pairs leave all varying contributions unchanged.

## One pair: cubic descent at the Schur threshold

For \(k=1,\ m\ge5\), the Schur threshold satisfies \(r+\tfrac u2(1+1/m)=1/A\). Take \(b=-1/m+\eta h,\ a_1=h,\ \eta=-2/(mA)\). The linear coefficient cancels. The quadratic coefficient is
\[
\tfrac12m^2 A\eta^2+2m\eta+2r+u(1+1/m)=0 .
\]
This also directly verifies the null-direction claim since the Hessian is semidefinite at its first loss of positivity. With \(K=f''(-1/m)\) and \(K'=f'''(-1/m)\), the cubic coefficient is
\[
C=\frac{u(1+u)(1-m^{-2})}{3}-2u\eta+
\eta^3\left[-\frac{Km^2}{m-1}
+\frac{K'm}{6}\left(1-\frac4{(m-1)^2}\right)\right].
\]
The two terms before the bracket are strictly positive. The bracket is negative because \(K>0\), \(K'/K=(1+u)m/(m+1)<2\), and \(m^2/(m-1)>m/3\). Since \(\eta<0\), also the final term is positive. Taking small negative \(h\) strictly decreases \(E\). The constants and signs use \(E\) as a **minimization** problem; for the original \(S_\alpha\) these are strict increases.

No instability is asserted for configurations whose Hessian is positive modulo rotation throughout \(0<\alpha<2\); the endpoints \(0,2\) are not included.
