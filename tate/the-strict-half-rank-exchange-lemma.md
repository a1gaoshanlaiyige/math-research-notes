# The strict half-rank exchange lemma
## Uniqueness from labelled cut ranks over composite moduli

> **导读**　给定秩 r<g/2，只需同一模数上所有一侧恰有 r 个标号的切矩阵秩，就能唯一确定任意坐标投影的像阶，合数同样成立。关键是局部生成模与冻结标号的交换。用足够可除的合数，可进一步确定传递饱和整格至逐坐标换号；此处是唯一性，不是高效算法。本文为研究稿，未经同行评议。

The cut rank of a group indicator tensor multiplies the two projection sizes and divides by the group order. It need not identify which side contributes which factor. For coordinate-transitive lattices, we prove that the ambiguity disappears for **projection sizes** below half rank, at each modulus separately. A single sufficiently divisible modulus then determines a saturated embedded lattice up to coordinate signs. This is a uniqueness theorem. It does not give a polynomial-query algorithm at the new endpoint.

### 1. Statement and the field case

Let E be a set of g coordinate labels. A lattice $L\subset\mathbf Z^E$ is saturated when it is the intersection of its rational span with $\mathbf Z^E$. Write $C_N(L)$ for its image in $(\mathbf Z/N)^E$ at an integer $N\ge2$. The rank of the flattening of its indicator tensor across $S\mid E\setminus S$ is

```math
R_N(S;L)=
 \frac{|\pi_S C_N(L)|\,|\pi_{E\setminus S} C_N(L)|}{|C_N(L)|},
 \tag{1}
```

since the nonempty rows with overlapping support coincide. Here $\pi_S$ is projection to S. We keep the same labels throughout. Call L transitive if it is stable under a group of signed coordinate permutations transitive on E. The two inputs below need not use the same group.

**Theorem.** Let $L,L'$ be saturated transitive lattices of the same known rank r with

```math
1\le r<g/2 .
```

Fix any N. If $R_N(S;L)=R_N(S;L')$ for every r-element S, then

```math
|\pi_Y C_N(L)|=|\pi_Y C_N(L')|\qquad(Y\subset E).
 \tag{2}
```

At the modulus N alone the assertion concerns image sizes, not a reconstruction of all Smith factors from a single length.

For N prime, the logarithm to base N of (1) is the usual matroid connectivity function, in the convention without an added constant. There are classical reconstruction results in this setting. In particular Lemos's theorem for a connected matroid with unequal rank and corank uses the connectivity function on **all** subsets, up to duality; see [Lemos, On matroids with the same connectivity function, Theorem 1.2(i)](https://www.sciencedirect.com/science/article/abs/pii/S0012365X2300273X). Our argument assumes a density condition supplied by transitivity, allows disconnected configurations, uses one cardinality of cuts, and works with lengths at prime powers, not just ranks over fields. It makes no priority claim about the field case.

**Integral consequence.** If H bounds the absolute maximal minors of integral basis matrices of both lattices, the single choice $N=(H+1)!$ recovers L up to independent coordinate signs in this class. For the ordinary geometrically simple Frobenius setup of [A single modulus and the duality obstruction](a-single-modulus-and-the-duality-obstruction.md) [D] with a saturated relation lattice of known rank d, take $H=g^g$ and $r=\min(d,g-d)$. Unless $d=g/2$, the r-element cuts determine the relation lattice up to signs and hence its integral source-power filtration. Rank zero on the smaller side is immediate. The promise about the side of the dual pair is essential, as in [D, Theorem B].

This strengthens the range of uniqueness, not the query bound in [Reconstructing transitive lattices from few labelled cuts](reconstructing-transitive-lattices-from-few-labelled-cuts.md). The latter remains useful when querying few subsets matters.

### 2. Local data and a minimum formula

Take $l^e\Vert N$ with l prime. By the Chinese remainder theorem the l-primary part of each image order in (1) is its order at modulus $l^e$. We can work with the finite local ring

```math
R=\mathbf Z/l^e,\qquad V=R^r .
```

Choose an integral basis matrix of L with g rows and r columns, and reduce it modulo $l^e$. Write $a_i$ for its rows as elements of V, $P_S=\sum_{i\in S}Ra_i$, and

```math
v(S)=\log_l|V/P_S|=er-\log_l|P_S|.
```

Use primes $a'_i,P'_S,v'$ for the second model. These lengths are always finite, including for sets of deficient rational rank. Saturation gives $P_E=P'_E=V$. Row and column images of a matrix over R have the same size by Smith reduction, so

```math
|\pi_S C_{l^e}(L)|=|P_S|.
 \tag{3}
```

The known cut determines $v(S)+v(E\setminus S)=er-v_l(R_N(S;L))$. Here $v_l$ with a subscript denotes ordinary prime valuation, not the length v.

Every submodule P of V needs at most r generators, since in a Smith basis it is a direct sum of at most r nonzero cyclic ideals. From any given generating list take rows forming a basis of $P/lP$. Their span U is P: iterate $P=U+lP$ and use $l^e=0$. Thus for $|Y|\ge r$,

```math
v(Y)=\min_{\substack{B\subset Y\\|B|=r}}v(B).
 \tag{4}
```

Equality for such B means actual equality $P_B=P_Y$ by inclusion and cardinality. Consequently (1) on r-element sets supplies the equations

```math
v(S)+\min_{B\cap S=\varnothing}v(B)=
 v'(S)+\min_{B\cap S=\varnothing}v'(B),
 \qquad |S|=|B|=r .
 \tag{5}
```

All minima below involving a disjoint neighbour use r-element sets.

### 3. Extremal pairs and two directions of exchange

We claim $v=v'$ on r-element sets. Suppose otherwise and let $M>0$ be the maximum of $|v-v'|$ there. Interchange the models if necessary so some S has $v(S)-v'(S)=M$.

For **any** positive extremizer S and **any** v-minimizing neighbour B of S, (5) gives

```math
v'(B)\ \ge\ \min_{J\cap S=\varnothing}v'(J)=v(B)+M.
```

The definition of M forces equality. Thus B is a negative extremizer and is minimizing in both models. Reversing the roles, for any negative extremizer B **every** $v'$-minimizing neighbour is a positive extremizer and minimizing in both models. The asymmetry of the two minimizing rules matters.

**Tie-break.** Among all disjoint pairs $(S,B)$ of a positive and a negative extremizer, take one minimizing $v'(S)+v(B)$; such pairs exist by the preceding paragraph. Call every pair attaining this minimum admissible. Replacing B by a v-minimizing neighbour of S keeps it negative and cannot strictly lower the sum. Thus B is itself a minimizing neighbour for v and, by the extremal rule, also for $v'$. Likewise S minimizes for $v'$ and v among disjoint neighbours of B. By (4),

```math
\begin{aligned}
 P_S&=P_{E\setminus B},&P'_S&=P'_{E\setminus B},\\
 P_B&=P_{E\setminus S},&P'_B&=P'_{E\setminus S}.
 \end{aligned}                                                       \tag{6}
```

There are $g-2r>0$ free labels outside the two sets.

Allow two types of step from any admissible pair:

* In S replace one label by a free label, keeping $v'(S)$ unchanged.
* In B replace one label by a free label, keeping $v(B)$ unchanged.

In the first step the new S is still a $v'$-minimizing neighbour of B. It is therefore positive. The tie-break sum has not changed, so the new pair is admissible. The other step is identical with the models reversed. Consequently (6) shows that all four submodules $P_S,P'_S,P_B,P'_B$ remain literally fixed through every sequence of steps, in their respective ambient modules. For example in an S-step both S-spans equal the corresponding spans on the fixed complement of B, before and after the step. A step is reversible. Equal lengths **alone** would not give equality of submodules without the common containing module in (6).

### 4. The frozen labels and the strict inequality

Start from a fixed admissible pair $(S_0,B_0)$. Let D be the union of the sets of free labels over **all** states reachable by the two allowed steps. Labels outside D never move: removing one would make it free. Thus $S\setminus D=S_0\setminus D$ and $B\setminus D=B_0\setminus D$ in every reachable state. We call these labels frozen.

Work first with the second model on S. Write $P=P'_{S_0}$, fixed by §3, and use the vector space

```math
\overline P=P/lP .
```

This is the reduction of the **generated submodule itself**. It need not inject into $V/lV$. In every state the S-rows generate $\overline P$, and every free label has row in P by (6). Define $W(S)$ as the span in $\overline P$ of rows indexed by $S\cap D$.

Every currently free label has image in $W(S)$. Otherwise its nonzero class modulo $W(S)$ can be expressed using the frozen S-rows, which span that quotient. Solve for any frozen row with nonzero coefficient. Replacing that row by the free one would still generate $\overline P$ and hence P by the elementary lifting argument of §2. This is an allowed S-step making a frozen label free, a contradiction.

This also proves independence of the path. During an S-step the new movable rows lie in the previous $W(S)$, and reversing the step gives equality; a B-step does not alter S at all. Thus every label in D, being free somewhere, has second-model row in P with image in $W(S_0)$. Apply the natural map $\overline P\to V/lV$. No injectivity is needed: the rank of the rows of D in the second model modulo l is at most $|S_0\cap D|$. Repeating for the first model on B gives

```math
\operatorname{rank}_l(A'_D)\le |S_0\cap D|,
             \qquad
             \operatorname{rank}_l(A_D)\le |B_0\cap D|,
 \tag{7}
```

where A and $A'$ denote the full row matrices. This argument permits redundant generators; neither r-set is assumed to be a basis over the local ring.

In either model the full row rank modulo l is r. A uniform translate of a basis consists of r independent rows, each label being included with probability $r/g$. Hence in **each** model the rank on D is at least $r|D|/g$. Since the initial free set is contained in D, (7) gives

```math
\frac{2r}{g}|D|\ \le\ |D|-(g-2r),
       \qquad\text{or}\qquad
                         (g-2r)(g-|D|)\le0 .
 \tag{8}
```

The strict half-rank hypothesis forces $D=E$. Every label has been free at some point and hence belongs, in each model, to both fixed submodules of that model by (6). All four submodules are consequently V. This contradicts the nonzero extremal difference M.

We have proved equality of v and $v'$ on r-sets. Transitivity was used only in the last paragraph. More generally the proof works if for each l in question and each proper subset $D\subset E$ the two ranks modulo l sum to **more** than $|D|-(g-2r)$. The strict inequality in (8) is not available at $g=2r$, where orthogonal duality already preserves all cut ranks at fixed rank.

### 5. Every projection order and the integer lattice

For any subset Y the following local formula holds:

```math
\log_l |P_Y|=
        \max_{|S|=r}\big(\log_l|P_S|-e\,|S\setminus Y|\big).
 \tag{9}
```

One inequality follows since an added row increases the group order by at most $l^e$. For equality take Smith coordinates on V in which $P_Y$ has h nonzero cyclic ideals in the first h positions and is zero in the remaining positions. Select h rows of Y generating it, as in §2. The projection of all rows outside Y onto the last $r-h$ coordinates generates their entire free module, since the rows inside Y have zero projection and the full list spans V. Select $r-h$ of the outside rows whose projections are a basis there. They span a free summand meeting the first h coordinates trivially. Their union with the h selected rows gives equality in (9), also for $h=0$ or $h=r$. Now (3) and multiplication over the prime powers give (2).

For the integral consequence use $N=(H+1)!$. The projection on an r-set S has size at most $N^{r-1}$ for a vanishing determinant. Otherwise each Smith factor divides that nonzero determinant, hence N, and the projection size is $N^r/|\det A_S|$, strictly larger than $N^{r-1}$. Thus the absolute maximal minors are determined. To recall the final step of [D, §4], each principal minor at T of the orthogonal projector onto the column space equals the sum of squared maximal minors containing T divided by the sum of all squared maximal minors. This follows by Cauchy–Binet with independent diagonal weights. The principal minors give the absolute entries and the signed product around each chordless cycle by expansion on its vertices, hence determine the projector up to coordinate signs by propagation on a spanning forest. Saturation recovers L by intersection with $\mathbf Z^g$. Formula (4) of [D] identifies the integral orthogonal dual with the actual annihilator after reduction at every modulus. It therefore justifies taking the smaller side for the Frobenius application.

The argument compares realizable inputs. It does not claim uniqueness among arbitrary numerical solutions of (5), construct the exchanged states from the cut data alone, or replace the divisible modulus by a single prime.
