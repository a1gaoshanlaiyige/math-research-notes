# A dimension obstruction to amplification of Tate source powers
## Solvable splitting groups and the prime-to-dimension phases

> **导读**　上一稿把扩域效应做到了维数平方根量级，但构造里的维数和扩域次数总有公因子。这里解释原因：普通几何单且分裂群可解时，互素次数的扩域至多让原先只需一次幂的情形升到两次幂，而且只剩一个三次相位例外待定。奇维数时二次扩域连数值也不改变。本文为研究稿，未经同行评议。

Let $X/\mathbf F_Q$ be an ordinary geometrically simple abelian variety of dimension g. Let $J_t$ denote the least positive integer j such that the rational $\ell$-adic arithmetic Tate classes on the first j self-powers generate those on all powers after extending the base to $\mathbf F_{Q^t}$. Use linear combinations, cups, and pullbacks and pushforwards by homomorphisms over that same field, with no restriction on intermediate powers and $\ell\ne\operatorname{char}\mathbf F_Q$.

The [interval construction](full-interval-on-one-endomorphism-field.md) has metabelian splitting group and can raise $J_1=1$ to every integer up to square-root order in g. Its dimensions share a factor with every degree producing a jump. The following obstruction explains why this restriction matters.

**Theorem.** Suppose the Frobenius splitting field has solvable Galois group. Let h be the largest divisor of t all of whose prime factors divide g. Then

```math
J_t\le\max\{J_h,2\}.
                                                                   \tag{1}
```

In fact $J_t\le J_h$ unless **all** the following conditions hold:

* $3\mid t,\ 3\nmid g,\ 2\mid g,\ 2\nmid h,\ J_h=1$;
* the Frobenius field $E=\mathbf Q(\pi)$ contains $F=\mathbf Q(\sqrt{-3})$, and

```math
N_{E/F}(\pi)/Q^{g/2}
                \quad\text{is a primitive sixth root of unity}.       \tag{2}
```

These are necessary conditions only. We do not assert that a strict increase in this exceptional case occurs. When g is odd, all extensions of degree prime to g give $J_t\le J_1$, and in particular $J_2=J_1$. For any g and any fixed extension degree, unbounded amplification among solvable splitting groups is impossible along dimensions prime to that degree. No congruence condition on the characteristic is required.

The argument identifies every primary phase away from g, not only its effect on $J_t$. For a prime r not dividing g the r-primary part is either trivial or of order r. In the latter case r is odd, $\mathbf Q(\mu_r)\subset E$, and the phase already occurs on the primitive cyclotomic part of the functions on the embeddings of that subfield. It can be isolated with coefficients of absolute value at most one, except for (2) where two always suffice.

## 1. The saturated valuation lattice

Write K for the Frobenius splitting field and $G=\operatorname{Gal}(K/\mathbf Q)$. In the ordinary simple case the Frobenius polynomial is irreducible, with $2g$ distinct nonreal roots. This holds over every finite extension by geometric simplicity and ordinarity; see the [ordinary Honda–Tate criterion](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5). Hence the roots stay distinct after every positive power. Work in

```math
V=\bigoplus_\alpha \mathbf Z[\alpha]\big/
           \langle [\alpha]+[\bar\alpha]\rangle ,
```

one signed coordinate per conjugate pair. The sum is over all roots of the Frobenius polynomial. The action of G is by signed permutations. Fix orientations $\alpha_i$, $1\le i\le g$. Define W by the valuation equations

```math
\sum_i z_i(2v(\alpha_i)/v(Q)-1)=0                      \tag{3}
```

at every finite place v above the characteristic. W is a saturated G-stable sublattice of V. By ordinarity the coefficients in (3) are signs, so $\sum z_i$ is automatically even. Thus

```math
\theta(z)=Q^{-\sum z_i/2}\prod_i\alpha_i^{z_i}
           \quad(z\in W)
```

is a well-defined G-equivariant homomorphism into $\mu(K)$. Indeed all finite valuations vanish and all archimedean absolute values are one. Conversely, any relation whose normalized product has finite order satisfies (3).

Put $\Phi=\theta(W)$ and $L_t=\ker(\theta^t:W\to\Phi)$. The [signed-count criterion](quadratic-extension-amplification.md), §1, identifies $J_t$ with the least positive integer bounding the maximum absolute coordinate of generators of $L_t$. The absence of collisions and the unit multiplicities mean that the coordinates and their width do not change with t. In particular

```math
L_t/L_h\simeq \Phi[t]/\Phi[h].                     \tag{4}
```

For (1) it is enough to find short representatives of generators of the r-primary factors on the right for $r\mid t,\ r\nmid g$.

## 2. A prime-to-r subgroup

We give the elementary group argument to pinpoint where solvability enters. For any prime r, a finite solvable G has a subgroup P of order prime to r and index a power of r. To see this, induct on the order of G. A minimal nontrivial normal subgroup N is elementary abelian: its derived subgroup is proper by solvability and hence trivial by minimality, and then the elements killed by one prime give the assertion. Apply induction to $G/N$ and take the preimage of the resulting subgroup. If N has order prime to r we are done. Otherwise write U for the subgroup downstairs. A section of its preimage, taking the identity to the identity, has an additive defect $f(x,y)\in N$ satisfying

```math
f(x,y)+f(xy,z)=x f(y,z)+f(x,yz).
```

Average over z, permissible since $|U|$ is invertible on N. With $a(x)$ the mean of $f(x,z)$ this gives
$f(x,y)=a(x)+x a(y)-a(xy)$.
Subtracting a from the section makes it a homomorphism, giving the required subgroup.

We shall take P transitive in a specified G-action of degree prime to r. For a point stabilizer B, choose a prime-to-r subgroup of B of r-power index by the same proof. We use the following containment argument. Any subgroup D of order prime to r is contained in a conjugate of P. Induct on $|G|$ using N as above. In $G/N$, after conjugation, the image of D lies in the image of P, which again has r-power index. If N has order prime to r, it lies in P by the construction, so this suffices. Otherwise D lies in $N\rtimes P$. Above its image in P, D is the graph of a cocycle $a(xy)=a(x)+x a(y)$. Averaging over y gives $a(x)=b-x b$, so conjugating by an element of N suffices. This proves containment. Taking D as the indicated subgroup of B and conjugating P accordingly gives

```math
[P:P\cap B]=[G:B],\qquad [B:P\cap B]\text{ an r-power}.
                                                                        \tag{5}
```

The equality follows by taking prime-to-r parts of the group orders.

For $r=2,\ 2\nmid g$, take P transitive on the g pairs. Reduction modulo two embeds $W/2W$ in the permutation space $V/2V$ by saturation. Its image is contained in the augmentation subspace because of (3). It has no P-fixed vector other than zero: a fixed vector is constant and g is odd. Nor can it have a nonzero P-invariant functional, by averaging over P. A nontrivial 2-primary part of $\Phi$ would give just such a functional by passage to its quotient of order two. Thus no such part occurs.

## 3. The primitive cyclotomic line

Let r be an odd prime not dividing g and suppose $\Phi$ has nontrivial r-primary part $\Phi_r$. Then K contains $\mu_r$. Denote the cyclotomic character modulo r by

```math
\chi:G\longrightarrow\mathbf F_r^\times .
```

It is surjective. Its unique lift with values in the $(r-1)$-st roots of unity in $\mathbf Z_r^\times$ is denoted by $\omega$. Apply (5) on all $2g$ roots, taking $B=G_\pi$. The composition from W to the quotient of order r of $\Phi_r$, written additively, is a surjection

```math
\psi:W/rW\longrightarrow \mathbf F_r(\chi).
```

Because P has order prime to r, the operator

```math
e=\frac1{|P|}\sum_{s\in P}\omega(s)^{-1}s
```

is defined on $V\otimes\mathbf Z_r$, preserves $W\otimes\mathbf Z_r$, and satisfies $\psi(ez)=\psi(z)$ using reduction modulo r. Hence the $\omega|_P$-eigenspace on V is nonzero. Identifying signed vectors with functions on all $2g$ labels that change sign under conjugation, transitivity shows that such an eigenfunction is determined by the value at $\pi$. A nonzero one cannot vanish there. Thus $\chi$ is trivial on $P\cap B$, and therefore on B by (5) because its image has order prime to r. This proves

```math
\mathbf Q(\mu_r)\subset E.                   \tag{6}
```

Put $d=r-1$, choose $\sigma\in G$ with $\chi(\sigma)$ of order d, and set

```math
q_0=\sum_{uB:\,\chi(u)=1}[u\pi],
         \qquad q_j=\sigma^j q_0,\qquad q_{j+d/2}=-q_j .
```

The last equality follows from the action of complex conjugation. The first $d/2$ vectors have disjoint supports and entries of absolute value one on those supports. They span the functions on the embeddings in (6), subject to the sign condition. Denote this rational subspace by Y. The line found above is spanned by

```math
w=\sum_{j=0}^{d/2-1}\omega(\sigma)^{-j}q_j .
```

Indeed it is even a G-eigenline; the action on Y factors through $\chi$. Since w is primitive over $\mathbf Z_r$, the nonvanishing under $\psi$ of some vector in the image of e proves both $w\in W\otimes\mathbf Z_r$ and $\psi(w)\ne0$.

The equations (3) are rational. Applying all conjugations of the primitive d-th root $\omega(\sigma)$ to the expression for w proves that the primitive component

```math
Y_{\rm prim}=\ker(\Phi_d(\sigma):Y\to Y)
                     \ \subset W\otimes\mathbf Q                      \tag{7}
```

where $\Phi_d$ here denotes a cyclotomic polynomial. Indeed the distinct primitive eigenlines form a basis of that kernel: the characteristic polynomial on Y is $X^{d/2}+1$. Let $U=V\cap Y_{\rm prim}$. Then $U\subset W$, and w belongs to $U\otimes\mathbf Z_r$ by saturation. Moreover $\theta(U)$ lies in $\mathbf Q(\mu_r)$ since the G-action on U factors through $\chi$.

We must justify that this subspace sees the **whole** r-primary order. Write $|\Phi_r|=r^a$. Since $\psi(w)\ne0$, some integral element of U maps nontrivially under $\psi$. Its phase has order divisible by $r^a$, not just by r. But the roots of unity in $\mathbf Q(\mu_r)$ form $\mu_{2r}$: adjoining any further root would give a cyclotomic field of strictly larger degree, by the totient formula. Thus $a=1$.

## 4. A short integral representative

We now isolate the r-component without introducing any unwanted factor of order two. Set

```math
v=\prod_{\substack{s\mid d\\s\ \mathrm{odd\ prime}}}
                  (1-\sigma^{d/s}) q_0 .                               \tag{8}
```

The empty product is allowed. Eigenvalues of $\sigma$ on Y have the full 2-part of d in their order. Every nonprimitive one has order dividing $d/s$ for some odd prime divisor s, so (8) belongs to U. Expansion gives entries in $\{0,\pm1\}$. In fact the exponents $\sum_{s\in A}d/s$ are distinct modulo $d/2$: reducing an equality modulo $s^{v_s(d)}$ detects whether s occurs, since the other summands are divisible by that prime power.

The r-component of $\theta(v)$ is nonzero. To see this use on Y the projector

```math
e_\omega=\frac1d\sum_{j=0}^{d-1}\omega(\sigma)^{-j}\sigma^j.
```

It sends $q_0$ to $2w/d$, and sends v to this vector times the product of $1-\omega(\sigma)^{d/s}$. Each factor is a unit in $\mathbf Z_r$. Since $\psi(e_\omega v)=\psi(v)$, the assertion follows.

If $d\ge4$, it remains only to deal with a possible minus sign in $\theta(v)$.

* If d has an odd prime divisor s, the operator $1+\sigma^{d/s}+\cdots+\sigma^{(s-1)d/s}$ annihilates (7). Since a sign is fixed by G and s is odd, the 2-component of $\theta(v)$ is therefore trivial.
* If d is a power of two, $v=q_0$. The vector $v-\sigma v$ has disjoint summands, so still has width one. Its phase is $\theta(v)^{1-\chi(\sigma)}$ on the r-component and is trivial on the 2-component. The former is nontrivial because $\chi(\sigma)\ne1$.

If $d=2$, then $r=3$ and v takes one oriented label from every pair. Its membership in W forces g even, and its phase is precisely the element on the left of (2). If this has order three then v is enough. If it has order six, the vector $2v$ isolates the order-three phase with width two. When h is even, v itself suffices for (4): its factor of order two is already killed by h, and the class of its phase modulo $\Phi[h]$ generates the desired subgroup.

Taking all required primes together in (4) proves (1) and the claimed exceptions. In particular if g is odd, the absence of any 2-primary phase gives equality $L_2=L_1$, not just the inequality of widths.

## 5. A direct test in the exceptional case

Assume the necessary conditions of the theorem. Orient the roots by taking the embeddings fixing $F=\mathbf Q(\sqrt{-3})$, so $v=(1,\ldots,1)$. Then

```math
\psi(z)=\frac{\psi(v)}{g}\sum_i z_i
                 \quad\text{in }\mathbf F_3\quad (z\in W).            \tag{9}
```

Indeed averaging by the P-projector in §3 gives a multiple of v. The scalar is the mean of the oriented coefficients: multiplying the permutation action by $\chi^{-1}$ cancels the uniform sign, and P is transitive on the pairs. Thus (9) follows, since $3\nmid g$.

Every element of $L_h$ has sum a multiple of six, using (3), (9) and $3\nmid h$. In particular $J_h$ cannot be one for $g<6$: all width-one elements would have sum zero, whereas $6v\in L_h$ does not. If the other necessary conditions hold and $J_h=1$, there is a strict increase exactly when there is **no** vector

```math
z\in\{-1,0,1\}^g
       \quad\text{satisfying (3),}\qquad
       \theta(z)^t=1,\qquad \sum_i z_i\not\equiv0\pmod3 .
```

Necessity is by (9), since $L_t$ contains $2v$. For sufficiency in the other direction, any such vector supplies the missing order-three quotient after the other primary quotients in (4) have been generated by §4. This is a finite criterion in a given dimension, not an assertion that the exceptional increase occurs.
