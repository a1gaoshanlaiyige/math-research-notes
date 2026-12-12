# Which marked torsion groups occur at vertices of unit-margin arrays?

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** 一个顶点的最小公分母，其实是一个指定群元素的阶。若它是 1，整个扭群必为零；若它是 2，扭群必须是初等 2 群；从 3 开始，除此之外没有任何限制。甚至可以指定某些格子在整个群上读出哪些特征标。另一个结果是同时塞进一张表的问题：要一张顶点表出现给定的 $r$ 个分数，而不是每个分数各造一张表。分块共享加法把最坏开销降到计数下界的量级。

## 1. Statement

Fix $d\ge3$ and $1\le k<d$. An array $x\ge0$ on $[N]^d$ has **unit margins** if each $k$-tuple in each class of $k$ positions has total one over the words extending it. Write $m=\binom dk$. For a vertex $x$ of this polytope let $A$ be its support matrix: columns are the words of positive weight, rows the projected tuples with their classes, entries zero or one for incidence. Thus on the positive coordinates $Ax=\mathbf1$. The **width** is the maximum row sum of $A$. Define
$$
                  G_x=\operatorname{Tor}\operatorname{coker}_{\mathbb Z} A,
                  \qquad g_x=[\mathbf1]\in G_x.
$$

**Theorem 1.** A finite abelian group $G$ with a specified element $g$ of order $b$ occurs up to isomorphism as $(G_x,g_x)$ if and only if it is in this list:

1. $b=1$ and $G=0$;
2. $b=2$ and $G$ is elementary abelian of exponent two;
3. $b\ge3$, with no further condition.

Every allowable pair occurs at width at most three at **every** order
$$
                    N\ge C_{d,k}\big(\log(2|G|)\big)^{1/k}.
$$
Only $O_{d,k}(\log |G|)$ coordinates need be fractional (strictly between zero and one). Both orders of growth for nontrivial groups are optimal.

When $k=d-1$, $G_x$ is also the torsion of $H_{d-2}$ of the simplicial complex whose facets are the support words, one vertex class for each coordinate: the boundary matrix is $A$ up to row signs, and passing to cycles removes a free quotient. The marked vector then gets the same row signs. This is not a claim that the free part vanishes. In the three-dimensional line-sum case compare [Y, §6] for support torsion and a cyclic group of each order.

There is more information than just the marked element. As explained below, a positive coordinate is naturally a character $G_x\to\mathbb Q/\mathbb Z$. Put
$$
      L=\log(2|G|),\qquad W(L,r)=L+r+\frac{rL}{\log(2+r+L)}.
$$

**Theorem 2.** For $b\ge3$ prescribe $r$ characters of $G$ whose values at $g$ are nonzero. They can all be read as coordinates of the same vertex in Theorem 1, under the **same** isomorphism. One can take $O_{d,k}(W(L,r))$ fractional coordinates at any order $N\ge C_{d,k}W(L,r)^{1/k}$. Repetitions may be read at distinct coordinates.

There is a sharp numerical consequence. Let $B\ge2$, $0\le r<B$, $L=\log(2B)$. Consider all $r$-element subsets of
$$
                            \{1/B,2/B,\ldots,(B-1)/B\}.
$$
For a given subset ask for a single vertex of least common denominator exactly $B$ whose entries include this subset.

**Theorem 3.** In the worst case over these subsets, the minimum number of fractional coordinates is $\Theta_{d,k}(W(L,r))$, and the minimum order is $\Theta_{d,k}(W(L,r)^{1/k})$. Both upper bounds hold simultaneously, even at width three and with cyclic torsion of order $B$. The lower bounds hold without width or group restrictions, and a single subset witnesses both.

The construction in [U] is the combinatorial input to the proof. We record its integral content before building the group equations.

## 2. The marked kernel and unit pivots

The columns on a positive support are linearly independent at a vertex, since otherwise a sufficiently small perturbation in either direction is possible. Conversely independence gives a unique point on this support, hence a vertex. Write $\mathbb T=\mathbb Q/\mathbb Z$, and for any integer matrix $A$ with independent columns use
$$
 K(A)=\ker(A:\mathbb T^{\mathrm{cols}}\to\mathbb T^{\mathrm{rows}}).
$$
There is a canonical isomorphism
$$
           K(A)\longrightarrow \operatorname{Tor}\operatorname{coker}_{\mathbb Z} A,
              \qquad u\longmapsto [A\widetilde u],                   \tag{1}
$$
where the tilde denotes any rational lift. Independence gives injectivity, and any integral vector representing torsion is in the rational column span. Thus $g_x$ corresponds to $x\bmod1$, and its order is the least common denominator of the vertex. Projection from $K(A)$ to an entry is the claimed character. A unit entry gives the zero character by a singleton row.

For $b=1$ all positive entries are units. For $b=2$ every nonunit entry is $1/2$. Those entries form a graph with an edge for each pair in a common margin row. The equations on $\mathbb T$ prescribe negation along each edge. A bipartite component would give a rational column dependence with alternating signs, so each component is nonbipartite and contributes one copy of $\mathbb Z/2$, with nonzero marked element on it. This proves necessity in Theorem 1.

**Integral routing lemma.** Suppose we have a system $D X=\mathbf1$ of sums of one, two or three variables equal to one, allowing repetitions. Every variable occurs, the matrix $D$ is square with independent columns, and the solution has all entries strictly between zero and one. For $s$ occurrences the array representation in [U, Theorem 1] gives a vertex of width at most three, order $N\ge C_{d,k}s^{1/k}$ arbitrary, with at most $O_{d,k}(s)$ fractional entries. Its kernel with marked vector is isomorphic to
$$
                            (K(D),X\bmod1),
$$
and every original coordinate character occurs. The support matrix even has a subset of rows of size equal to its number of columns with the same kernel over $\mathbb T$, and these rows span all rows over the integers.

Here are details of the last assertions, which do not follow merely from affine equivalence of positive polytopes. The construction of [U, §§2–5] first makes copies of occurrences and even paths of binary complement equations. Each such change is an integral substitution using only unit pivots: eliminate along the path from its original variable. On homogeneous equations over $\mathbb T$ a complement means negation. Next every variable at a site has a connected bipartite graph on its emitted positive-sign and negative-sign words, with one binary margin per edge. Connectivity on the actual words is proved by the translation cycles in [U, §5]. Edges are between opposite signs of this one variable. Retain a spanning tree for each graph. Its rows identify all variables with a single signed parameter by unit pivots. Each other binary row of the graph reduces to zero. Each equation of the site system occurs as an actual margin with all signs positive, and all its repetitions agree after substitution. Retain one row per equation. The remaining words, including those used for padding, are singleton units; keep one such row per word. Since all pre-padding values are strict, no emitted coordinate disappears from the support. All these reductions work both on the homogeneous equations and on the solution modulo one.

Since the original system is square, the retained rows just described are a square set. Indeed the construction appends as many pivots as new columns; each discarded row is an integral combination of the retained rows. These observations prove the lemma in the form needed below.

## 3. Turning modular sums into strict unit equations

We use a circuit of additions on $\mathbb T$. The circuit here is just a list of linear definitions with a designated target value at each wire. We explain how to write the equations with strictly positive real values, including when some intended residues are zero.

Let
$$
           G=\bigoplus_{i=1}^a\mathbb Z/n_i,\qquad
           g=(g_i),\qquad \alpha_i=g_i/n_i\bmod1 ,
$$
where $n_i\ge2$, and assume $b\ge3$. Start with independent inputs $Y_i$ and the equations
$$
                          n_iY_i=0\quad\text{in }\mathbb T.            \tag{2}
$$
Their solutions are precisely $Y_i=h_i/n_i$ for $h\in G$. Introduce one more independent input $z$ and impose
$$
                 z=\sum_i c_iY_i,\quad 0\le c_i<n_i,\qquad
                 \sum_i c_i\alpha_i=1/b\bmod1 .                       \tag{3}
$$
The coefficients exist since the subgroup generated by the $\alpha_i$ has order $b$ in $\mathbb T$. In particular the sum is nonempty after dropping zero coefficients. A target assignment is $Y_i=\alpha_i$ and $z=1/b$. Each requested character has the form $\sum_i c'_iY_i$ with $0\le c'_i<n_i$. Compute the left sides of (2), the sum in (3) and any requested character sums by doubling and addition. The output relations (2) and (3) are not definitions of more free inputs.

For each formal wire $Y$ other than the independent $z$, use an actual variable representing
$$
                        X_Y=Y+\epsilon_Y z,\qquad
          \epsilon_Y=\begin{cases}1&Y\text{ has target }0,\\
                                    0&\text{otherwise}.\end{cases}  \tag{4}
$$
These offsets depend only on the target. Keep $z$ itself. The change on the free inputs is invertible over the integers. All actual targets are nonzero multiples of $1/b$ modulo one, represented in $(0,1)$.

For each formal gate $Y_3=Y_1+Y_2$ we want
$$
           X_3=X_1+X_2+(\epsilon_3-\epsilon_1-\epsilon_2)z.
$$
Implement this by a bounded number of additions and subtractions, every operand and result having nonzero target:

* If $X_1+X_2$ has target zero, first shift $X_1$ by $z$ or $-z$, choosing the sign so the shifted operand is nonzero. This is possible since $b\ge3$. The sum with $X_2$ now has nonzero target.
* Form that sum, then correct by an integer multiple of $z$ of absolute value at most three, taking unit steps in the required direction. If a step would land on zero, jump by two steps instead. The remaining distance then allows two steps because the destination is nonzero; the jump lands at a nonzero target. The wire $2z$ for such a jump can itself be made by one addition.

In this way the final output of the gate is a new variable defined with unit coefficient, as are its intermediate outputs. For an actual gate $u+v=w\bmod1$ with all three target representatives in $(0,1)$, use the real equation
$$
 \begin{cases}
                 u+v+\bar w=1 & u_*+v_*<1,\\
                 \bar u+\bar v+w=1 &u_*+v_*>1,
 \end{cases}                                                          \tag{5}
$$
where a star denotes target value and a bar denotes a new complement, defined by $u+\bar u=1$ and similarly for other variables. Equality of the target sum to one is impossible. Rewrite a subtraction by transferring one term to the other side first. Modulo one (5) is precisely the required addition, and over the reals the chosen targets solve it. Complements are created only as needed.

Finally each output $n_iY_i$ of (2) has offset one and must therefore have encoded value $z$; the sum of (3) has offset zero and is also required to have value $z$. In each case impose $X_{\rm out}+\bar z=1$. There are $a+1$ such equations for $a+1$ free inputs; all other equations introduce as many variables as rows. This gives a square unit-sum system. Its homogeneous kernel on $\mathbb T$ is exactly $G$ by (2)–(5), with the intended target corresponding to $g$. Finiteness implies rational full rank, since any rational null direction would give infinitely many kernel elements. The real target is strict and unique. Requested characters have nonzero target, so their offsets are zero. If an extra copy is needed, equality to an existing variable uses one new variable and a complement equation.

With no character requests the circuit uses $O(L)$ gates by binary addition. The integral routing lemma proves sufficiency for $b\ge3$. For $b=2$ take independent equations $2X_i=1$, one per factor of the elementary abelian group. The all-nonzero marker in this basis can be carried to any nonzero element by a group automorphism. For $G=0$ take a zero-one array, for instance the output of [U] on the single equation $X=1$. The lower bounds in Theorem 1 follow from §5.

## 4. Sharing computations across many characters

Write the requested characters as sums selected by a zero-one matrix with $r$ rows and $l=O(L)$ columns, where the inputs are the wires $2^jY_i$ for $2^j<n_i$. We can include any needed powers in the initial doubling stage. Zero intermediate sums below are simply omitted when **formally empty**. A nonempty sum whose value at the marker happens to be zero is handled by (4), not omitted.

If $r\ge l$, partition the input columns into blocks of size at most $\max(1,\lfloor\log_2 r\rfloor)$. In a block of size $v$ form each nonempty subset sum once, in $O(2^v)$ additions by deleting one member. Each row then takes at most one partial sum from each block. This costs
$$
                       O\big(r+rl/\log(2+r)\big).
$$
If $1\le r<l$, instead partition the rows into blocks of size $\max(1,\lfloor\log_2 l\rfloor)$, with the last possibly shorter. In a block of size $v$, group inputs by the mask of the rows using them, and sum each group, in $O(l)$ additions. From the resulting $2^v$ bins compute all $v$ requested sums with $O(2^v)$ further additions. Indeed sum the bins whose first bit is one for the first output; merge pairs differing only at this bit and recurse on the $v-1$ remaining bits. The costs form a geometric series. Thus this case costs
$$
                       O\big(l+rl/\log(2+l)\big).
$$
Here $l$ is comparable to $L$ for nontrivial $G$. Remove unused gates, so every variable is present in at least one equation, making an explicit copy if needed at a readout. This proves Theorem 2.

## 5. A matching coding lower bound

At any vertex the fractional columns of $A$ form a matrix $A'$ on the rows meeting them; the remaining rows meet one unit entry each. Thus $K(A)=K(A')$ after dropping zero coordinates on the kernel side. Every column of $A'$ has $m$ ones, and the right side for the real fractional coordinates is still all ones. If there are $f$ such columns, the torsion order divides a nonzero maximal minor and
$$
               |G_x|\le m^{f/2},\qquad f\le mN^k.                     \tag{6}
$$
The first inequality is Hadamard, the second column independence. This proves the remaining bounds of Theorem 1.

Take $G=\mathbb Z/B$ with marker $1$. For $B\ge3$ a request for the entry $j/B$ is the character $h\mapsto jh/B$. Theorem 2 therefore proves the upper bounds of Theorem 3. For $B=2$ the single possible request is covered by Theorem 1.

For the lower bound let $F$ be the maximum, over the subsets in Theorem 3, of the smallest possible $f$, allowing arbitrary orders and torsion groups. We have $F\ge r$ and $F\gg_d L$ by (6), since an element of order $B$ exists. Up to row and column ordering we can describe $A'$ using at most $mF$ rows, choosing the $m$ row indices of each column. Even allowing all label orders this costs only $O_d(F\log(2+F))$ bits. Its real solution is unique. It can contain at most $2^F$ different subsets of its fractional values. Hence
$$
                 \log\binom{B-1}{r}\ll_d F\log(2+F).
$$
If $1\le r\le\sqrt B$ and $B$ is large the left side is $\gg rL$, by $\binom{n}{r}\ge(n/r)^r$. Thus either $F\ge rL$ or $\log(2+F)=O(\log(2+r+L))$, giving the asserted lower bound. For $r>\sqrt B$ the third term in $W$ is already $O(r)$; the case $r=0$ needs only (6). A subset attaining the maximum defining $F$ forces $mN^k\ge F$ at every realization. This finishes the proof.

## References

* [U] [Universality, exact vertex denominators and three choices in unit-margin arrays](unit-margin-universality.md), §§2–5 for the connected routing construction.
* [Y] X. Yu, [A sharp local threshold for integer feasibility in three-way transportation polytopes](https://optimization-online.org/wp-content/uploads/2026/10/local_threshold_preprint.pdf#page=21), §6, in particular the discussion on p. 22.
