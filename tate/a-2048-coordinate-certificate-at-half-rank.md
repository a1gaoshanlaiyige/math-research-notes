# A 2048-coordinate certificate at half rank
## Two short sign tables for the jump from one source power to two

> **导读**　把十二位排成三行四列，行与列的对称差给出一个便于计算的频集。两个 512 位符号证书把同缺陷反例缩至 2048 维，阈值为 2 与 1。正文附可直接执行的整数校验，并验证实际的普通、几何单、主极化算术实现。本文为研究稿，未经同行评议。

The first example of [At half rank the generation threshold can change without bound](half-rank-unbounded-thresholds-on-one-cm-field.md) [H] used 64 identical copies of two integral lattices. Here no copies are needed. We replace the extra labels by a cyclic symmetry and two short finite certificates.

**Result.** In every characteristic there is a common finite field and a pair of ordinary geometrically simple principally polarized abelian varieties of dimension 2048 over it with the following properties. Their Frobenius fields agree in all positive powers. The two varieties remain nonisogenous in every extension. At each extension degree t their signed relation lattices are saturated orthogonal complements of the same rank 1024, and their integral self-product source thresholds are

```math
J_t=2,\qquad J'_t=1 .
```

All labelled cut ranks of the full relation codes at every modulus agree, as do all ordinary tensor spectral points of the code tensors in characteristic zero. We use the conventions of [H, §1]; in particular the source bound is not a bound on t. No minimum dimension is asserted.

### 1. The frequency sets

Work with binary words $x=(x_0,\ldots,x_{11})$ of even weight. Write $\Omega$ for their group and $c=\mathbf1$ for the full word. A character indexed by a mask I is $\chi_I(x)=(-1)^{I\cdot x}$; complementary masks agree on $\Omega$. The odd functions under translation by c have as basis the odd masks modulo complements. Use the 1024 representatives $x_0=0$ of $\Omega/\langle c\rangle$. Restricted to them, the odd masks correspond bijectively to the ten-bit dual, since each odd mask can be adjusted by the singleton 0 to an even mask without changing its restricted function.

Index the twelve bit positions by the pairs

```math
j\longleftrightarrow(j\bmod3,j\bmod4).
```

There are three row masks $R_i$, of size four, and four column masks $C_j$, of size three. Let A be the twelve singleton frequencies, and let

```math
D=\{R_i\triangle C_j:i=0,1,2,\ j=0,1,2,3\}.
```

The sets are disjoint because the new masks have size five. The singleton list restricts to the ten unit vectors, the zero vector and the all-one vector in the free bits $x_1,\ldots,x_{10}$, since $x_{11}$ is fixed by parity. The row masks modulo complements form the three nonzero elements of a two-dimensional space; the four columns form an affine two-plane, their only nonempty zero sum modulo complements being the sum of all four. The row direction space and the column direction space intersect trivially, since a word constant within each row and each column is constant. Thus D consists of an affine four-space with the column two-plane removed.

Take one further bit y and use the two sets

```math
U=(A\times\{0\})\cup(D^c\times\{1\}),\qquad
       U^c=(A^c\times\{0\})\cup(D\times\{1\}),
 \tag{1}
```

where a frequency in the second layer includes the character $(-1)^y$. These are exactly the inputs needed in [H, §§2–3] with $m=12$, since the affine calculation there only requires disjointness from A and the two nested affine dimensions. The corresponding integral lattices have thresholds 2 and 1. Both lists affinely span the full dual on the representatives: in one layer they contain 1012 of the 1024 possible frequencies, and the other layer is nonempty. Thus the characters of either list separate all oriented labels, including opposite ones, as in [H, §6].

### 2. Explicit signs

Use integer masks in binary with bit zero least significant. Let r rotate all twelve indices by one step. It preserves both A and D and acts transitively on each. For two masks u and v below put

```math
a(x)=(\chi_u(x)+\chi_v(x))/2.
```

This is a sign where $\chi_{u\triangle v}=1$ and zero elsewhere. On the complementary half of the representatives put a sign $b(x)$ as specified below, setting b equal to zero on the support of a. Extend both functions oddly under c. Two sign tables are obtained:

```math
\begin{array}{c|cc|l}
 \text{target span}&u&v&F(x,y)\\\hline
 U&1&2&a(x)+(-1)^y b(x)\\
 U^c&856&1411&b(x)+(-1)^y a(x).
 \end{array}
```

The second pair of masks belongs to D. On the 512 representatives supporting b, the extra condition $(u\triangle v)\cdot x=1$ eliminates the highest free bit with nonzero coefficient after substituting for $x_{11}$. List the other nine bits in increasing position order, least significant first; their integer value j runs from 0 to 511. Use the strings in §3 with bits read left to right, high bit first within each hexadecimal digit. Bit j, indexed from zero, prescribes b by $0\mapsto1,\ 1\mapsto-1$.

The needed assertion about b is exact: the union of the twelve rotations of its nonzero Fourier coefficients is $D^c$ in the first table and $A^c$ in the second. The integer check follows. Once that assertion holds, translations in $\Omega\times\mathbf F_2$ project each table onto its individual nonzero characters by averaging, and r supplies all the required rotations. No other characters occur. Thus the two translate spans under the group with this rotation are exactly the spaces in (1).

### 3. Reproducible check

All additions and character sums below are exact small integers. The function canonicalizes a mask modulo complement by choosing its smaller integer representative. The final check excludes the forbidden twelve labels and confirms all 1012 remaining labels. The two rows returned are

```math
(1,512,940,1012),\qquad(10,512,870,1012),
```

recording the eliminated bit, the support size of b, the number of nonzero odd frequencies before rotation and that number after rotation.

```js
(()=>{
const pp=x=>x.toString(2).split("1").length-1;
const chi=(u,x)=>1-2*(pp(u&x)%2);
const can=u=>Math.min(u,u^4095);
const rotate=u=>can(((u*2)&4095)|(u>>11));
const A=Array.from({length:12},(_,j)=>1<<j);
const D=[585,1170,2340].flatMap(r=>[273,546,1092,2184].map(c=>r^c));
function check(u,v,forbid,s){
  const val=[], t=u^v;
  const I=Array.from({length:10},(_,i)=>1+i);
  const p=Math.max(...I.filter(i=>((t>>i)^(t>>11))&1));
  for(let w=0; w<1024; w++){
    const x=2*w+2048*(pp(w)%2);
    if(chi(t,x)===1) continue;
    const j=I.filter(i=>i!==p).reduceRight((a,i)=>2*a+((x>>i)&1),0);
    const bit=(parseInt(s[j>>2],16)>>(3-(j&3)))&1;
    val.push([x,1-2*bit]);
  }
  const hit=new Set(), out=new Set();
  for(let a=0;a<2048;a++) if(pp(a)%2){
    if(val.reduce((q,[x,b])=>q+b*chi(a,x),0)===0) continue;
    hit.add(a);
    for(let i=0,k=a;i<12;i++,k=rotate(k)) out.add(k);
  }
  if(out.size!==1012 || forbid.some(i=>out.has(can(i)))) throw Error();
  return [p,val.length,hit.size,out.size];
}
const s0="f3c2202d96bd589ad96c455d96db8ef8ea88bb10a1cb068298ed1c1b0ca2acb05a6b20d472eb7b8baba52358fde881ec2123369b90b4752c17696fb89e9d874b";
const s1="fb22619d12dc4982d96c451dd45f8ef8eb98ff50a1eb069398ad1c590ca2aef45a6972d47aeb7b0ba925235855e025ec2163369a90b4752d17696fb89e1d874b";
return [check(1,2,D,s0),check(856,1411,A,s1)];
})()
```

### 4. One arithmetic realization for both tables

The group to realize is

```math
G=(\Omega\times\mathbf F_2)\rtimes C_{12},
```

where the last factor rotates the twelve positions and fixes y. The oriented label set is $G/H_0$ for $H_0=C_{12}$. The element $(c,0)$ is central.

Fix the characteristic p and a different odd prime $\eta$. Choose a totally real cyclic field B of degree twelve in which p and $\eta$ split completely. For instance choose a fresh prime l splitting completely in the splitting field of

```math
(X^{24}-1)(X^{12}-p)(X^{12}-\eta)
```

and take the degree-twelve subfield of $\mathbf Q(\zeta_l)$. The primes exist by [Chebotarev](https://www.jmilne.org/math/CourseNotes/ANT301.pdf#page=148); divisibility by 24 of $l-1$ gives reality and the two twelfth-power conditions give splitting. Write $\sigma$ for a generator of the cyclic group. Choose two further different odd rational primes $u_*,v_*$ splitting completely in B and avoiding the previous primes.

Choose a totally positive $w\in B$ as follows.

* At the twelve places above p, going around the $\sigma$-orbit, prescribe alternating local square classes $1,-\eta$. Then the class of $w/\sigma w$ is $-\eta$ everywhere over p.
* Require w to be a square unit above $\eta$, of valuation one at exactly one place over $u_*$, and a unit at the remaining places over $u_*,v_*$.

These finite local conditions, including the real signs, follow by weak approximation. The square classes are open even at $p=2$. Put

```math
\theta_i=-\eta\,\sigma^i(w/\sigma w),\quad 0\le i<12 .
```

Their product is the rational square $(-\eta)^{12}$. The parity patterns of valuations above $u_*$ are the adjacent pairs on the twelve-cycle; a relation of square classes is therefore constant around the cycle. The product gives the sole nontrivial relation. Also choose a positive rational number $\psi$ which is a local square at p and $\eta$, a unit at $u_*$, and has valuation one at $v_*$. Its square class over B is independent.

Adjoin all the $\sqrt{\theta_i}$ and $\sqrt\psi$, obtaining a field $F_0$. Over B the signs of the twelve radicals range over the even flips, with one extra independent sign for $\sqrt\psi$. Indeed the simultaneous product is rational, and any further sign constraint would give a further square-class relation by multiplying the corresponding radicals. The generator $\sigma$ lifts by cyclically permuting the chosen radicals and fixing $\sqrt\psi$: the square equations and the rational product relation constitute a presentation, as the degree is $2^{12}$. Thus the full group is G. Each $\theta_i$ is totally negative. The field is CM with conjugation $(c,0)$, p splits completely, and inertia at $\eta$ equals the subgroup generated by conjugation, since the twelve radicals give the same ramified quadratic extension there.

For either table F and a fixed prime $\mathfrak p$ of $F_0$ over p take $(\gamma)=\mathfrak p^a$, $Q=p^a$ and

```math
\pi_F=\prod_{\substack{u\in G\\F(u^{-1}H_0)=1}}u\gamma .
```

Here $a>0$ exists by class-group finiteness. This is the setup of [A single modulus and the duality obstruction](a-single-modulus-and-the-duality-obstruction.md), §8. To check it directly, $\pi_F$ is fixed by $H_0$ and $\pi_F\bar\pi_F=Q$ by the positive field norm. At $s\mathfrak p$, with Q of value one,

```math
2v_{s\mathfrak p}(h'\pi_F)-1=F(s^{-1}h'H_0).
```

The row span is the table's translate span. Every integral annihilator of the rows has even sum, and in the associated product of conjugates each $s\gamma$ occurs exactly half the sum times. This gives the normalized relation without residual phase. Conversely a relation in any positive power annihilates the rows. Thus the two relation lattices are exactly the orthogonal complements of the two stated Fourier spaces, in reverse order.

The separation in §1 excludes equalities of distinct conjugates after any positive power. Both elements and all their positive powers therefore generate $F_0^{H_0}$. The two classes cannot become isogenous: equality of conjugates of their powers at the same extension degree would give a common column of the two tables evaluated on all group elements. Here one can restrict s to the normal subgroup of translations; the two functions of s would be translates with equal Fourier support, impossible since the supports are disjoint.

The degree-$4096$ monic minimal polynomials are integral with roots paired to product Q and absolute value $\sqrt Q$; each middle coefficient is a p-unit by the unique product of the 2048 unit roots. [Ordinary Honda–Tate, Theorem 2.1](https://math.mit.edu/~poonen/papers/allorders.pdf#page=5) gives ordinary varieties, geometrically simple by irreducibility in every power. Inertia at $\eta$ belongs to $\langle H_0,(c,0)\rangle$ and meets $H_0$ trivially, so the common CM Frobenius field ramifies at a finite prime over its real subfield. [Howe, Theorem (1.1)](https://arxiv.org/pdf/2001.05111#page=2) gives principally polarized representatives over the same finite field. The composite-modulus annihilator and ordinary spectral comparisons now follow exactly as in [H, §6].
