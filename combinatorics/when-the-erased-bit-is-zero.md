# When the erased bit is zero
## A diagonal collision bound for complete square systems

*Research manuscript, 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

> **导读**　从三阶排列阵抹掉一格，想让每条约束都能单独取到同一个指定词。如果抹掉的是这个词的 1，完整方格模型的增长指数是 $`5/4`$；如果抹掉的是 0，指数降为 $`6/5`$。这里证明后者。关键是让每个格网记下所有对角点对。两张网重记同一对时，取第二张网的另一个角；从第一张网和这个角就能复原碰撞。给两种复原顺序取平均，可免去正则度假设。

### 1. Model and bounds

Take a three-by-three permutation matrix, erase one entry, and read the other eight in a fixed order. Write Q for the six words, P for Q without one target. A list of clauses, each an ordered eight-tuple of Boolean variables, has **relative private witnesses** if for each clause there is an assignment giving it the target and giving every other clause a word in P.

Here the erased entry in the target is a **zero**. This is equivalent by row and column permutations to $`P_2\mid Q_2`$ in [Brakensiek, Conlon, Guruswami, He, Nie, Sankar and Yu, §5.2](https://arxiv.org/pdf/2610.38664v1#page=20). For general lists [Brakensiek, Guruswami, Jansen, Lagerkvist and Wahlström, Theorem 22](https://arxiv.org/pdf/2605.19055#page=16) already give a lower bound of order $`n^{6/5}`$. We give an upper bound with the same exponent **in a restricted model**. We also give a direct construction in this model. No reduction of general lists to this class is asserted.

Use the square systems of [Two parabolas for the punctured identity, §2](two-parabolas-for-the-punctured-identity.md). There are four disjoint vertex sets $`X,A,Y,B`$, in cyclic order. A square $`(x,a,y,b)`$ takes one vertex in each set; its sides are $`xa,ay,yb,bx`$. The graph consists precisely of all the sides used, with no parallel edges. Give every vertex and every edge its own variable. The clause of the square is

```math
             \begin{pmatrix} x&a&xa\\ b&y&by\\ xb&ay&*\end{pmatrix}.
```

Two letters in a cell denote the **edge**, not a product. The target is the permutation with ones at 11, 23, 32; the erased cell is 33. Call the $`XA,YB`$ sides horizontal and the $`AY,BX`$ sides vertical. **Complete links** means that any horizontal and vertical side sharing a vertex occur together in exactly one selected square.

**Theorem 1.** Let $`C_0(n)`$ be the largest size of a complete-link system with relative private witnesses and at most n vertices and edges combined. Then

```math
  (1-o(1))(n/4)^{6/5}\ \le\ C_0(n)\
     \le\ (K+o(1))(n/4)^{6/5},                                 \tag{1}
```

where

```math
 K=1.108 .
```

For comparison, when the erased bit in the target is a one, the same model gives $`(1+o(1))(n/4)^{5/4}`$ by [Two parabolas, Theorem 4](two-parabolas-for-the-punctured-identity.md). The contrast is for **private witnesses**, not just for lists in which a witness need only satisfy earlier clauses.

We first explain the change of target. For a relative witness an edge bit is necessarily one minus the sum at its ends. Thus the selected vertices (bit one) form an independent set. Conversely the edge rule for an independent set gives Q on every square precisely when that set meets every square: the permitted corner sets are one vertex or two opposite vertices, each with a unique completion. In the erased-zero problem the private square must have **only x** selected. Every other square having its X corner selected must also have its Y corner selected.

### 2. Grids and the forced zeros

Write $`d_H,d_V`$ for horizontal and vertical degrees. Remove isolated vertices. For a fixed x, complete links identify its squares with the cells of the grid

```math
                    N_A(x)\times N_B(x).
```

The cell $`(a,b)`$ carries the name y of the remaining vertex. The names in this grid are distinct. Indeed a witness at one cell has x selected and that y unselected, so any second use would repeat the target. Write $`S_x`$ for the set of names in the grid. Every cell witness selects every other member of $`S_x`$.

Fix a cell with name $`u\in S_x`$. In the corresponding witness, its two arms (the A and B vertices of the square) have bit zero. **All other A and B neighbours of u have bit one.** For instance a different A neighbour completes with the original B arm at u. In that square the B and Y vertices are both off; leaving the A vertex off as well would give either the empty set or the target. The assertion for B follows in the same way.

Two consequences will be used.

1. If two distinct members u,v of $`S_x`$ have an A neighbour in common, it is the A arm of both cells. Indeed in the witness at u, v is selected, so the common neighbour is off. The statement for v follows by exchange, and the same rule holds on the B side.
2. Two distinct Y vertices have at most one A neighbour in common. Otherwise they occur together in some grid: choose a common A neighbour and any x adjacent to it. By completeness at that neighbour, both names are in $`S_x`$, contradicting the first assertion. Similarly there is at most one common B neighbour. Two distinct Y vertices cannot have both kinds of common neighbour: using a grid as just described, both would occupy the same cell.

For $`w\in Y\setminus S_x`$, let $`H_x(w)`$ consist of the members of $`S_x`$ with an A neighbour in common with w, and $`J_x(w)`$ those with a B neighbour in common. These sets are disjoint. If both are nonempty, then

```math
                        |H_x(w)|=|J_x(w)|=1 .                    \tag{2}
```

In fact take $`u\in H_x(w)`$. The common neighbour is not the A arm of u, or w would occur in the grid by completeness at that arm. In the witness at u this common neighbour is therefore on and w is off. Another name of $`H_x(w)`$ and a name of $`J_x(w)`$ would both be on; their respective common neighbours with w would both be off. Complete those two sides at w. The resulting square would be unhit or a second target. This proves (2) by symmetry.

### 3. Counting a repeated diagonal by its other corner

For distinct $`u,v\in Y`$, let $`m(u,v)`$ be the number of grids where u,v occupy different rows and different columns. Call this an ordered diagonal. In particular u,v on a diagonal have no common A or B neighbour by §2. Define

```math
          w_s=d_H(s)d_V(s),\qquad W(u,v)=\sqrt{w_u w_v}.
```

The vertical degrees agree across a horizontal side, since both count the squares on that side. Likewise horizontal degrees agree across vertical sides. In any grid x this gives

```math
               w_{y(a,b)}=d_H(a)d_V(b).                           \tag{3}
```

An ordered collision consists of $`u,v`$ in this order, and distinct grids $`x,x'`$ each displaying this diagonal. In the second grid take the mixed corner w in the row of u (same A arm) and the column of v (same B arm). We claim that

```math
                 (u,v,x,x')\longmapsto (x,w)                    \tag{4}
```

is injective, with $`w\notin S_x`$.

If w were in $`S_x`$, its A arm there would be the A arm of u in the second grid, by §2 applied to u,w in the first grid. Its B arm would likewise be the B arm of v in the second grid. These arms complete uniquely at w, forcing $`x=x'`$. Now (2) recovers u and v from $`(x,w)`$. Their respective common neighbours with w are unique, and their completion at w recovers $`x'`$.

Write $`e_{XA},e_{AY},e_{YB},e_{BX}`$ for the side counts, and put

```math
   L=\sum_{x\in X}\sqrt{w_x}\le\sqrt{e_{XA}e_{BX}},
   \qquad M=\sum_{u\in Y}\sqrt{w_u}\le\sqrt{e_{AY}e_{YB}} .
```

All sums over diagonals below count occurrences $`(x,u,v)`$ with the grid specified. The following two bounds distinguish the first occurrence from collisions:

```math
  \sum_{x,u,v}\frac{W(u,v)}{m(u,v)}\le M^2,\qquad
  \sum_{x,u,v}(m(u,v)-1)\sqrt{w_x W(u,v)}\le LM .                 \tag{5}
```

The first just forgets the grid. To see the second, sum $`\sqrt{w_x w_w}`$ over (4), at cost at most LM by injectivity. For fixed $`x,x'`$ exchange the order of u and v. This replaces w by the other mixed corner $`w'`$ of the second grid, so (3) gives $`w_w w_{w'}=w_u w_v`$. The arithmetic mean of the two charges is at least $`\sqrt{w_x W(u,v)}`$, proving (5). We did not equate the weights of opposite vertices of a square.

### 4. Degree accounting

Let t be the number of squares, $`e=\sum e_{ij}`$ the total number of sides in the four classes. We prove the finite inequality

```math
                               t\le e+1.108(e/4)^{6/5}.           \tag{6}
```

The constants are included to indicate the size of the gap in (1); we make no claim of optimality. Set

```math
 \alpha=\frac{13}{20},\qquad \beta=\frac{16(1-\alpha)}{25\alpha}
                                  =\frac{112}{325}.
```

On each diagonal abbreviate $`m=m(u,v)`$, $`W=W(u,v)`$, and introduce the quantities

```math
 \lambda=\frac1{w_x},\qquad
 h=\frac{\alpha}{\sqrt{w_x}}+\frac{1-\alpha}{\sqrt W},\qquad
 F=\frac Wm+\beta(m-1)\sqrt{w_xW}.
```

Their total costs obey

```math
 \sum\lambda\ge t-e,\qquad
 \sum\lambda h\le\alpha L+(1-\alpha)M,\qquad
 \sum F\le M^2+\beta LM.                                         \tag{7}
```

Indeed the mass $`\sum\lambda`$ at one grid x is $`(d_H(x)-1)(d_V(x)-1)`$, using $`\sum_x w_x=t`$. The marginal mass at a first or a second Y name u is at most $`w_u`$, since $`w_u`$ is the number of grids containing u and each such grid contributes at most one. Now use $`1/\sqrt W\le (1/\sqrt{w_u}+1/\sqrt{w_v})/2`$. The last inequality is (5).

The choice of costs gives the pointwise bound

```math
                 (F/\lambda)h^4\ge16\alpha^2(1-\alpha)^2 .        \tag{8}
```

On substituting $`r=(1-\alpha)\sqrt{w_x/W}/\alpha`$, the required assertion is

```math
 \frac1m+\frac{16}{25}(m-1)r\ \ge\
       \frac{16r^2}{(1+r)^4}.
```

We prove it with the larger right hand side $`2r/(1+r^2)`$, larger by $`(1+r)^4-8r(1+r^2)=(1-r)^4`$. For $`m=1`$ it is immediate. For $`m=2`$ multiply by $`1+r^2`$ and subtract $`2r`$. The resulting polynomial has value $`1/640`$ and derivative $`3/200`$ at $`r=5/8`$, and second derivative at least one for $`r\ge0`$, so is positive. For $`r\ge3/10`$ the left hand side increases with the integer $`m\ge2`$. For smaller r and $`m\ge3`$ it is at least $`2r`$: check $`m=3,4`$ directly; for $`m\ge5`$ the slope alone suffices.

Hölder applied to (8), and then (7), give

```math
 16\alpha^2(1-\alpha)^2\,(t-e)_+^5
      \le (M^2+\beta LM)(\alpha L+(1-\alpha)M)^4 .
```

Since $`L+M\le e/2`$, the factor multiplying $`(e/4)^6`$ in the upper bound for $`(t-e)_+^5`$ is at most the maximum over $`0\le z\le1`$ of

```math
 \Phi(z)=
 \frac{4(1-z)(1-z+\beta z)
       (\alpha z+(1-\alpha)(1-z))^4}{\alpha^2(1-\alpha)^2}.
```

For verification, $`(\log\Phi)''\le-1`$ on $`[0,1)`$, and at $`2/5`$ one has $`\Phi<1.66958`$ and $`|(\log\Phi)'|<0.002`$ by substitution. Hence $`\Phi\le1.66958\exp(0.002^2/2)<1.108^5`$. This proves (6).

When all degrees in both directions are the same d, there is a slightly better constant. Each class has the same size N when $`d>0`$. Then $`\sum_{u,v}m(u,v)=Nd^2(d-1)^2`$ and $`\sum_{u,v}m(u,v)(m(u,v)-1)\le N^2`$ by (4). As $`m\le1+\binom m2`$, we have

```math
                        N\ge\frac23 d^2(d-1)^2 .
```

With $`t=Nd^2`$ and $`e=4Nd`$ this replaces K in (1) by $`(3/2)^{1/5}`$ for regular systems.

### 5. An explicit comparison family

Take two bipartite graphs $`U\sim P_0`$ and $`V\sim Q_0`$ without four-cycles and without isolated vertices. Use

```math
    X=U\times V,\quad A=P_0\times V,\quad
    Y=P_0\times Q_0,\quad B=U\times Q_0 .
```

For each $`u\sim p`$ and $`v\sim q`$ take the square

```math
                    ((u,v),(p,v),(p,q),(u,q)).
```

Links are complete by inspection. For a target indexed by $`(u_0,v_0,p_0,q_0)`$ write $`S=N(u_0)`$ and $`T=N(v_0)`$. Choose the following vertices:

* In X choose only $`(u_0,v_0)`$.
* In Y choose $`(S\times T)\setminus\{(p_0,q_0)\}`$.
* In A choose $`(p,v)`$ whenever $`p\notin S`$, or $`p=p_0`$ and $`v\in N(q_0)\setminus\{v_0\}`$.
* In B choose $`(u,q)`$ whenever $`q\notin T`$, or $`q=q_0`$ and $`u\in N(p_0)\setminus\{u_0\}`$.

The A and B choices miss all neighbours of the selected X vertex. If a selected A vertex were adjacent to a selected Y vertex, we would have $`p=p_0`$ and a second common neighbour $`q\ne q_0`$ of v and $`v_0`$. This contradicts the absence of four-cycles. The B case is symmetric. Every square whose Y vertex lies outside $`S\times T`$ has a selected A or B vertex. Over $`(p_0,q_0)`$ the same holds unless both coordinates of the X vertex are the specified ones. Thus this is a private witness by §1.

In each factor take the points of $`\mathbb F_q^2`$ and the nonvertical affine lines, with incidence. Here q is any prime power. Two points are on at most one common line, each class has $`q^2`$ vertices and every degree is q. The product has $`4q^4`$ vertices, $`4q^5`$ edges and $`q^6`$ squares. Choosing the largest prime with $`4q^4+4q^5\le n`$ and using the prime number theorem proves the lower bound in (1).

### 6. A test for translates

In the special abelian translation systems of [Two parabolas, §3](two-parabolas-for-the-punctured-identity.md), take a finite abelian group G and nonempty $`H,V\subseteq G`$, and all squares

```math
                  (g,g+h,g+h+v,g+v),\qquad h\in H,\ v\in V.
```

Suppose $`|G|`$ is odd. In this subclass the lower constant in (1) is also an upper constant. More precisely, private witnesses exist if and only if

* each nonzero difference of H, and likewise of V, has a unique ordered representation within its set;
* writing $`D_H=H-H,\ D_V=V-V`$, the map
```math
                 D_H\times D_V\longrightarrow G,\qquad
                   (d,e)\longmapsto d+e                         \tag{9}
```
is injective.

**Necessity.** A nonzero H difference between Y vertices gives a common B neighbour, so the first condition and $`D_H\cap D_V=\{0\}`$ follow from §2. A Y pair differing by a nonzero V difference cannot be connected by a path of two nonzero H differences. Indeed the intermediate point and one endpoint would have a common B neighbour but would also be on a diagonal in some grid: complete at the other endpoint the two arms giving the H and V steps. This would contradict §2. The same holds with H,V interchanged.

Thus if (9) fails, there is a nonzero element

```math
             D=h_1+h_2-h_3-h_4=v_1+v_2-v_3-v_4
```

in neither $`D_H`$ nor $`D_V`$. In particular the positive and negative lists of H entries are disjoint, and similarly for V. Unless both signs on both sides have repeated entries, by interchanging H,V or negating the equation as needed we may assume $`h_1\ne h_2`$. The exceptional possibility would give $`2(h_1-h_3)=2(v_1-v_3)`$, impossible since G has odd order.

Consider the grid at $`x=0`$, whose Y names are the sums $`h+v`$. The point

```math
                     w=h_4+v_3+D
```

is a B-neighbour step from **both** $`h_1+v_3`$ and $`h_2+v_3`$, the steps being $`h_2-h_3`$ and $`h_1-h_3`$. It is also an A-neighbour step from $`h_4+v_1`$ by the step $`v_2-v_4`$. It cannot be in the grid: the common B arm with $`h_1+v_3`$ would have to be $`v_3`$, whereas $`w-v_3\in H`$ would give $`D\in D_H`$. This contradicts (2).

**Sufficiency.** This direction needs no odd-order assumption. For a target at $`x=0`$ with Y name $`u=h_0+v_0`$, select only this X vertex and in Y select

```math
                          T=(H+V)\setminus\{u\}.
```

Select all A and B vertices adjacent to neither the selected X vertex nor T. Suppose a square has both A and B off. Every such off vertex is adjacent to a point of $`H+V`$ (this includes neighbours of the selected X vertex). Its Y name w therefore has the forms

```math
           w=h+v+d=h'+v'+e,\qquad d\in D_H,\ e\in D_V.
```

Apply (9) to $`d-e=(h'-h)+(v'-v)`$ to get $`w=h'+v\in H+V`$. If $`w=u`$, the only off A arm at u is $`h_0`$: an arm touching T gives a nonzero V difference from u to a sum, hence by (9) that sum has the same H entry and by unique differences the common A arm is $`h_0`$. The only A arm at u adjacent to $`x=0`$ is also $`h_0`$ by uniqueness of the sum. Likewise the only off B arm is $`v_0`$. Thus the square with $`w=u`$ and both arms off is the target. Every other square is hit, and a different square at $`x=0`$ has its Y vertex selected. Translation gives all private witnesses.

For $`a=|H|,\ b=|V|`$, (9) gives

```math
            |G|\ge(1+a(a-1))(1+b(b-1)).
```

Here $`t=|G|ab`$ and $`n=|G|(4+2a+2b)`$. Bounded smaller degree gives $`t=O(n)`$; when both degrees grow, $`|G|\ge(1-o(1))(ab)^2`$ and $`n/4\ge |G|\sqrt{ab}`$. Consequently

```math
                             t\le (1+o(1))(n/4)^{6/5}.
```

Two independent parabolas $`(r,r^2)`$ in separate copies of $`\mathbb F_q^2`$, with q odd, meet the two conditions and attain this asymptotic bound. By contrast, sharing one quadratic coordinate as in the erased-one construction would violate (9) for large q. $`\square`$
