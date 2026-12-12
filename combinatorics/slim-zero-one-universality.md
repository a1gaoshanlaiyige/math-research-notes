# Every rational polytope as a whole slim transportation polytope with zero-one line sums

*Research manuscript, 12 December 2026. Proposed proofs, not externally refereed.*

> **导读**　三维表只给出每条轴线的和，非零的和都等于一。只需三层，每条非空的线只有两个或三个格子可用，就能造出任意有理多面体的仿射副本。这里不用另禁任何单格：三个方向的线和都为一的格子，甚至能在同一个解里同时为正。构造把方程藏在两点之间的一条三色边上，再用双色路径把同一个未知数的各次出现连成一个圈。

## 1. What is being represented

For finite sets $`A,B,C`$ take nonnegative real arrays on $`A\times B\times C`$, prescribing the sum on **every** line (fix two coordinates and vary the third). Call the resulting polytope $`P(b)`$, where b denotes the three lists of sums. When the sums are zero or one, draw a tripartite graph with vertex classes $`A,B,C`$ and an edge for each sum one. A cell can be positive only if it is a triangle of this graph. The entire feasibility problem is to weight the triangles nonnegatively so the weights on every edge sum to one. No specified subset of the triangles may be discarded.

De Loera and Onn established [slim universality with general margins](https://doi.org/10.1137/040610623). [Yu, Theorem 1.2](https://optimization-online.org/wp-content/uploads/2026/10/local_threshold_preprint.pdf#page=3) gives a whole slim polytope with line sums in $`\{0,1,2\}`$, and also a representation as a **face** with all line sums one. [Yu, §7, p. 22](https://optimization-online.org/wp-content/uploads/2026/10/local_threshold_preprint.pdf#page=22) asks for zero-one sums, at most three triangles on each edge, and the **whole** polytope, first in unrestricted format and then with one dimension three. These are the two questions addressed here.

**Theorem 1.** Given any nonempty rational polytope by rational linear inequalities, one can in polynomial time produce a rational affine isomorphism, with rational affine inverse, to a whole $`P(b)`$ of format $`3\times c\times h`$ such that:

* every line sum is zero or one;
* every graph edge lies in **two or three** triangles;
* there is a single feasible point positive on **all** graph triangles.

In particular the triangles are exactly the union support. The graph between the last two classes may in addition have arbitrarily prescribed fixed girth lower bound.

The affine isomorphism in this generality need not preserve integer points. For input already in the literal form below it does, even on every integer dilation. Sections 4–5 give precise size, denominator, counting and integral matrix consequences.

## 2. Three colours and an equation

A *literal* is $`X_i`$ or $`1-X_i`$, with $`0\le X_i\le1`$. First take q equations

```math
 x+y+z=1,                                                     \tag{1}
```

where the three slots are literals. Repetitions are allowed, and each variable occurs. We assume $`q\ge1`$.

**Lemma 2.** The solution set of (1), including all q equations, has a whole transportation representation as in Theorem 1, with the positivity assertion whenever one solution has all its variables strictly between zero and one. One can take $`c=14q,\ h=18q`$. Every triangle coordinate then equals a literal, and every input variable can be recovered from one triangle coordinate or its complement.

**Encoding.** Set $`A=\{1,2,3\}`$ and regard its elements as colours. We construct a simple bipartite graph on $`B,C`$, assigning each vertex v a palette $`S_v\subseteq A`$ of size its degree. Line sums for BC pairs are one on edges and zero elsewhere. For pairs involving A they are one precisely for colours in the palette at the other endpoint. An edge uv therefore admits precisely the colours in $`S_u\cap S_v`$. It carries a probability vector on these colours. At each vertex every colour of its palette must have total weight one. These rules are equivalent to the full line-sum problem by nonnegativity.

There are three types of two-colour connection, cyclically ordered $`12,23,31`$. On such an edge the parameter t is the weight on the first colour, the second having weight $`1-t`$. All trivalent vertices have full palette. At a trivalent vertex with one edge of each type the colour equations identify the three parameters: for instance colour 1 has weights $`t_{12},1-t_{31}`$. Call this a *splitter*. At a bivalent vertex with two edges of the same type and that type as palette, the parameters add to one. Call this a *relay*.

A *link* of one type between two trivalent vertices is a path with one private relay if they are on the same side of the bipartition, and two private relays if they are on opposite sides. Its terminal parameters are respectively complementary and equal. Every edge of the path really has the advertised colour intersection. We may add any even number of relays without changing this rule. An unused place at a trivalent vertex for one terminal of such a path will be called a port.

For one row of (1), take a single edge with both endpoints trivalent, hence all three colours. If its vector is $`(x,y,z)`$, the remaining ports and their parameters must be

```math
\begin{array}{c|cc}
  &\text{type and parameter}&\text{type and parameter}\\ \hline
 \text{first endpoint}&12:\ 1-x&23:\ z\\
 \text{second endpoint}&23:\ 1-y&31:\ x .
\end{array}                                                   \tag{2}
```

Indeed at the first endpoint colours 1 and 3 determine these values and colour 2 is then automatic; at the second use colours 2 and 1. Conversely these data satisfy all the vertex equations. In particular all three slots are read, the first twice. We say which variable and sign each port is to transmit by substituting its intended literal into (2); the central edge itself will enforce the sum, not the wiring.

## 3. Connecting all copies of a variable

Take **two** disjoint copies of (2) for each equation, with the first endpoint on side B in the first copy and on side C in the second. At each port mark the variable it uses and give the port sign $`\epsilon=+1`$ when its intended parameter is $`X_i`$, and $`-1`$ when it is $`1-X_i`$. Write $`\chi=+1`$ on B and $`-1`$ on C, and put

```math
 \sigma=\epsilon\chi .
```

A link between ports of opposite $`\sigma`$ transmits exactly equality of the underlying variables: if the sides agree both the parameters and intended signs are complementary, and otherwise both agree. This is a bidirectional equivalence, with all intermediate parameters uniquely determined.

Give every port of (2) its **own** splitter, all splitters on side B. Attach the port to the splitter by a link of its type. Assign the splitter the opposite $`\sigma`$, with the same variable at all its ports; its three parameter signs are therefore identical, as required. For a fixed variable, the splitters come in pairs from the two copies, with one used port of the same type and with opposite $`\sigma`$'s. Join each pair by two links, one of each remaining type.

Temporarily contract the relay paths to abstract links and look only at the graph between splitters for this variable. We have a collection of two-edge cycles. Two disjoint cycles always have a common type of link since each uses at least two of the three types. Choose a link of that type in each and swap their negative ends. The two paths left by cutting the cycles are joined into a single cycle, still respecting the types and opposite signs. Repetition gives a connected cycle through all splitters for the variable. Do this separately for each variable. Only now expand all the links to their private paths. Even the two parallel abstract links of an untouched pair give distinct edges in the resulting **simple** graph.

Consequently, in a solution of the array equations every variable has one well-defined value. Reading the central triples now gives every required row of (1). Conversely a solution of (1) sets every central edge, splitter and relay uniquely. The two maps are affine, inverse to one another and use only copying and complementation on triangle coordinates. Strictly interior values for the variables give strict positivity on all triangles.

Each copy of (2) uses two trivalent endpoints. In total there are $`4q`$ such vertices and $`8q`$ splitters. The $`8q`$ links between splitters each use one relay on C. Of the $`8q`$ links to (2), half use one relay on C and half use one on each side. The two class sizes are thus $`14q,18q`$. There are $`2q`$ three-colour edges and $`36q`$ two-colour edges, giving $`78q`$ triangles. Every colour at a relay or splitter lies on two incident edges. At an endpoint of (2), each colour lies on the central edge and on one or two further edges. Thus **each** of the three directions has the required two-or-three bound, including on structural triangles before feasibility is checked. The central edges form a matching, so each cycle in the BC graph uses at least one whole link. Lengthening the links gives the girth assertion with a constant size factor for fixed girth. This proves Lemma 2.

## 4. Getting strict ternary systems

Here are details to ensure **structural** positivity, not merely the desired isomorphism after deleting some triangles. We use the elementary literal method of encoding linear constraints (compare [Yu, §4](https://optimization-online.org/wp-content/uploads/2026/10/local_threshold_preprint.pdf)), keeping all rows ternary.

Apply a rational change of scale and origin so that every coordinate of the given bounded nonempty polytope lies strictly between $`1/4`$ and $`3/4`$. Bounds of polynomial bit length suffice: clear denominators and bound vertex coordinates by Cramer's rule, or use rational linear programming. In these new variables move negative coefficients to literals by complementation, and clear denominators. Each nonconstant constraint now has the form

```math
 \sum_j a_j\ell_j\le b,\qquad a_j>0,\quad a_j,b\in\mathbb Z ,
```

and $`b>0`$ by nonemptiness and strict positivity of the literals. Remove constant tautologies. Choose $`2^m>\max(b,\sum_j a_j)`$ for this row and compute

```math
 Z=\sum_j 2^{-m}a_j\ell_j,\qquad c_0=1-2^{-m}b.
```

A halving $`u/2=v`$ is encoded by $`v+v+(1-u)=1`$. Addition $`u+v=w`$ is encoded by $`u+v+(1-w)=1`$. Use the binary expansions of the coefficients to compute Z by halving and addition; a single summand may just be used directly. Every such intermediate value on the original polytope is strictly between zero and one.

For any positive rational $`a/b'<1`$, an exact literal constant of that value takes $`O(\log(2b'))`$ rows. Double numerator and denominator if needed so $`b'\ge3`$. Fix $`u=1/b'`$ by the equation

```math
 u+u+(b'-2)u=1
```

where the last term is computed from u using addition, with no partial multiple beyond $`b'-2`$. Compute $`au`$ similarly. Binary doubling and accumulation suffice. The resulting constants and intermediate variables are strict and unique.

If the inequality is not identically tight, use $`Z+c_0+s=1`$ with a new slack variable s. For an identically tight inequality use $`Z+c_0/2+c_0/2=1`$ instead. Tightness throughout is decided by one linear program per row. On the original polytope some common point satisfies all the nontight inequalities strictly: average one strict witness per such row, or use any relative interior point. Thus the augmented system has a common strict solution. Conversely all feasible solutions give the original inequalities with unique auxiliary values. The bounds on the new original variables exclude no original point. All these substitutions are rational affine and of polynomial description size. No coordinate is unused in positive ambient dimension because the initial polytope was bounded. For a zero-dimensional ambient space one may simply use $`u+u+u=1`$. Lemma 2 now proves Theorem 1.

**Prescribed denominator.** In particular, for any $`m\ge2`$ and $`0<a<m`$, there is a whole slim polytope consisting of one point of exact denominator m, with a triangle of weight $`a/m`$, all triangles positive and $`c,h=O(\log m)`$. Use the preceding constant construction with denominator m, retaining $`1/m`$ itself when $`m\ge3`$. When $`m=2`$ put four splitters on B. Take the three perfect matchings of the complete graph on these four vertices and give each matching a different type. Put one relay on C in each of the six links. All adjacent splitter parameters on this abstract complete graph are complementary, forcing all four to equal $`1/2`$. This gives format $`3\times4\times6`$.

The logarithmic size is necessary up to constants, even for a vertex of a larger feasible set. The number of BC edges is at most $`3\min(c,h)`$ since each side has degree at most three. There are at most $`9\min(c,h)`$ triangles. At a vertex the line-incidence columns on the positive cells are linearly independent, since a dependence would allow perturbation in both directions. Each column has three ones; using independent rows, Cramer's rule and Hadamard's inequality give $`m\le3^{9\min(c,h)/2}`$.

## 5. The integral equations and their marked torsion

For (1) write the literal equations after expansion as $`DX=b_0`$, with one row per equation. On the transportation side let M be the edge-by-triangle incidence matrix of the graph, so the right hand side is the all-ones vector $`\mathbf1`$. We omit zero lines and the cells thereby forbidden. There is an integer elimination

```math
 (M,\mathbf1)\ \sim\ (D,b_0) \quad
 \text{up to unit pivots and zero equations}.                       \tag{3}
```

Here column operations are changes of integer variables; one may translate variables by integers, which changes the right hand side by an image vector. The statement is about the equations over the integers, not about preserving the positive orthant during elimination.

To check (3), eliminate one entry on every two-colour edge by its sum equation. At a relay the remaining two colour equations coincide up to sign; eliminate along the path. At a splitter two colour equations identify the three parameters and the third is redundant. Complement a parameter when its sign requires this. Along one spanning tree of each connected cycle with its terminal links, the equations now simply identify variables, and the other links give zero equations. At each central edge use its sum row to subtract the redundant colour equation at each endpoint (the sum of its three equations follows from the three incident edge sums): at the first endpoint the other two equations set its first and third entries, and at the second they set its second and first. The two prescriptions of the first entry agree. Substituting leaves exactly the literal equation. Subtract the row for one copy from that for the other. Every step uses unit pivots, row sums or sign changes, with all zero rows having zero right hand side.

In particular when feasible, the torsion subgroups of the two cokernels agree, carrying the class of $`\mathbf1`$ to that of $`b_0`$; these classes are torsion by rational feasibility. One may also read this group as torsion in the first integral homology of the triangle complex: orient the edges by the ordering of the three classes, and negate rows of one pair type to get the triangle boundary. Passing from its cokernel to first homology removes a free quotient, namely the image of the edge boundary. The marked vector is given the same row signs.

**Theorem 3.** Let G be any finite abelian group with a distinguished element g. It occurs as this torsion group with the indicated class in a whole slim polytope which is a **segment**, all triangles positive in its relative interior, with $`c,h=O(1+\log |G|)`$. The positive integer dilations containing integer points are exactly the multiples of the order of g.

Write $`G=\bigoplus_j\mathbb Z/m_j`$ with $`m_j\ge2`$, and $`g=(a_j)`$ with $`0\le a_j<m_j`$. Use a common variable Y, and seek one further variable per factor satisfying

```math
 m_j(X_j-Y)=a_j.                                             \tag{4}
```

We implement these equations on a short interval by intermediate fractional parts, without adding a denominator to the lattice computation.

For each j compute the fractional parts of multiples of $`X_j`$ by an addition chain ending at $`m_j`$, of length $`O(\log m_j)`$, using only positive multiples at most $`m_j`$. Compute the same chain on Y with separate intermediate variables, **sharing only the final output variable** of the two chains for this j. For each addition $`u+v=w+\delta`$, use one of the rows

```math
 u+v+(1-w)=1\quad(\delta=0),\qquad
 (1-u)+(1-v)+w=1\quad(\delta=1).
```

Fix the carries in advance on the interval

```math
 0<Y<1/(2m_*^2),\qquad X_j=a_j/m_j+Y,\qquad m_*=\max_j m_j.
```

Indeed no multiple used crosses an integer there: the starting fractional part is either zero or at most $`1-1/m_j`$, and the displacement is at most $`m_j/(2m_*^2)`$. Every variable is strict there. The last fractional parts agree. Eliminating intermediate variables in the two chains by their unit coefficients leaves exactly (4), as each chain subtracts the fixed integer part of its final multiple. This also proves the converse for solutions within the resulting box constraints. Hence the solution set is a nondegenerate closed segment. Replacing $`X_j`$ by $`X_j-Y`$ as coordinates in (4) yields a diagonal presentation with a zero column, so (3) gives the asserted pair. At $`Y=0`$, reached by continuity with the same carries, all entries have denominators dividing the order of g. Conversely an integer point of the dilation by n forces $`n[\mathbf1]=0`$. This proves the dilation assertion. For the trivial group take the single row $`X+X+Y=1`$, whose coefficient row is primitive and whose segment has an integer endpoint.

## 6. Counting with a full-support fractional solution supplied

For the literal systems in Lemma 2 the inverse also works with total n in place of one: complement then means subtraction from n. In particular the correspondence on integer points is bijective. It yields a parsimonious reduction from counting satisfying assignments of Boolean formulas, even when given a feasible array positive on all triangles and taking only $`1/3,2/3`$ there. The [decision problem without such a witness is already known to be hard](https://optimization-online.org/wp-content/uploads/2026/10/local_threshold_preprint.pdf#page=22).

To see the reduction directly, use only positive variables in ternary rows, so the constant $`1/3`$ assignment always works. On Boolean solutions $`Z+Z+T=1`$ uniquely fixes $`Z=0,\ T=1`$. Pair any bit a with its complement variable $`a'`$ by $`a+a'+Z=1`$, including any unused input bit if it is to count. NOT just exchanges the pair. For a gate with inputs a,b and output w, use fresh variables $`p_{10},p_{01},p_{00}`$ and impose

```math
 a'+w+p_{10}=1,\qquad b'+w+p_{01}=1,\qquad
 a+p_{01}+p_{00}=1 .
```

On bits this forces $`w=a\land b`$ and uniquely determines the three fresh variables: they are the indicators of the other three input pairs. Impose $`o+Z+Z=1`$ on the final output o. Thus every satisfying assignment extends exactly once, with no extra Boolean solutions. The uniform fractional witness gives the advertised triangle weights after Lemma 2. The construction uses line sums alone; even when the Boolean formula is unsatisfiable its transportation polytope has every structural triangle in the support.
