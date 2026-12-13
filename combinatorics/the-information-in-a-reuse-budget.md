# The information in a reuse budget
## A sharp description length and a Busy Beaver scale for triangular discs

*Research manuscript · 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 给一个至多有 $k$ 张三角面的复形，允许其中至多 $j$ 张被反复使用。把所有这类有限输入的填充问题列成一张真假表，整张表究竟有多长的不可压缩信息？答案是 $\Theta(k\log(j+2))$ 位，固定的大预算给线性，允许所有面重用给 $k\log k$。同一个尺度还控制最坏的最短填盘面积，控制方式却不是乘一个大常数，而是放到忙海狸函数的自变量里。上界把只用一次的面切成自由圆上的带，剩下的判定只涉及一个小字母表；下界把输入的短字典放进允许反复使用的面中。本文是有限确定性结论，不用随机复形的极限定理。

## 1. The tables

Use finite sets $X$ of distinct unordered triples with their incident vertices and edges. A filling at a three-edge circuit $T$ is a simplicial triangulation of the disc on this boundary, with vertex names such that each face maps nondegenerately onto a triple of $X$. Names can repeat. Put
$$
 A=\sum_e a_e,\quad M=\max_e a_e,\quad
 s=\#\{e:a_e\ge2\},\quad r=\sum_e(a_e-1)_+,
$$
where $a_e$ counts uses of $e\in X$. The $s$ test asks whether some filling has $s\le j$; the $r$ test asks the analogous question for $r\le j$. In the second test one can enumerate to area $k+j$ if $|X|\le k$. A discrepancy at $T$ means yes to the first test and no to the second. We allow a bare face as a filling.

Fix effective canonical orders of the following tables of bits, using one representative per isomorphism type, always with $|X|\le k$:

* $S_{k,j}$ gives the $s$ test for every pair $(X,T)$;
* $F_{k,j}$ says for every $X$ whether there is a discrepancy at **any** circuit;
* $E_{k,j}$ is the restriction of $F_{k,j}$ to connected $X$ whose edge graph has precisely one three-clique not itself a face.

Finite permutation search suffices to set the orders. For example use lexicographically least encodings with consecutive vertex names. These tables are finite, but their uniform computability is not assumed.

Fix an optimal plain binary program machine $U$, with an optional auxiliary input. Write $C(z\mid y)$ for the shortest length of a program printing $z$ with auxiliary input $y$. We use the output version of Busy Beaver:
$$
 \operatorname{BB}(m)=\max\{\operatorname{val}U(p): |p|\le m,\
                               U(p)\text{ halts}\},
$$
with empty auxiliary input, binary integer output and zero included in the maximum. Fixed interpreters cost a constant number of bits. Logarithms are base two.

**Theorem 1.** There are absolute constants $J,k_0,c,C_0>0$ such that for $k\ge k_0$ and integers $J\le j\le k$, each of the three tables $Z$ satisfies
$$
        c k\log(j+2)\ \le\ C(Z\mid k,j)\
                              \le\ C_0 k\log(j+2).                  \tag{1}
$$
The upper bound also holds for $0\le j<J$; no lower bound in that range is asserted. One can omit the conditioning in (1). The constants may depend on the fixed programming convention.

For a yes pair in the $s$ test minimize $A$ over fillings with $s\le j$, then maximize over all such pairs of size at most $k$. Call the result $D_j(k)$. There is a much narrower quantity $L_j(k)$: use only the yes inputs of $E_{k,j}$, at their unique missing triangle, minimize **$M$** over fillings with $s\le j$, and maximize these minima. Use zero for an empty maximum.

**Theorem 2.** Adjusting constants in the same range,
$$
 \operatorname{BB}(\lfloor c k\log(j+2)\rfloor)
       < L_j(k)\le D_j(k)
       \le\operatorname{BB}(\lceil C_0 k\log(j+2)\rceil).            \tag{2}
$$
In particular the lower bound is not explained by adding many disposable faces. Even with just one missing triangle and no cheap excess filling of it, some single face must be used more times than the left side of (2). The face in question need not be common to all fillings. For the unrestricted $s$ test take $j=k$.

## 2. A small alphabet for all instances at once

We prove the upper bound. A product of conjugates of boundary words of faces, allowing either orientation, gives a filling of a triangular circuit with the indicated **individual upper bounds** on uses, and conversely. We use the graph convention in [A noncomputable rate function, §2][A]. In particular one may first use a planar diagram: choose least area subject to the bounds, remove any lens between parallel edges, and use the simple triangular exterior to preclude an exterior cut excursion. The result is a triangulated disc. Graph-valued regions do not cost relators.

For the $s$ test choose $R\subseteq X$ with $|R|\le j$ and a set $B\subseteq X\setminus R$ of other faces to be used once each in a word expression. The faces of $R$ are free of multiplicity constraints. We will try all choices. Work in the connected component of the circuit; no other component is needed. Start with a spanning forest of the edges of $R$, extending it to a spanning tree of the whole graph. After contracting the tree, take the presentation given by attaching just $R$. Its group is
$$
                             H * F,
$$
where $H$ has at most $3j$ generators and at most $j$ relators of length at most three. Use in $H$ the non-tree edges of $R$, and in the free group $F$ all other non-tree edges. It is important to remember that the relators use **no** letters of $F$.

Read the circuit and the boundaries of the faces of $B$ as words of length at most three. We ask if a product of their conjugates, one factor from each word, is trivial in $H*F$, allowing the orientations on $B$ to be chosen. In particular these are unbased loops; no common choice of conjugator is imposed. This test for some $R,B$ is equivalent to the original one. Passing to the quotient forgets uses of $R$; conversely a product trivial there lifts to a product of conjugates of relators of $R$ in the free edge group. Isolate the circuit factor to invoke the graph convention, using the faces of $B$ at most once. For the other direction take $R$ to contain the repeated faces. The test can equivalently be phrased as mapping an oriented sphere with $1+|B|$ holes to a space with the indicated fundamental group, with the given boundary words. Cutting to the boundary circles by paths gives this equivalence, and a product identity permits the remaining polygon to be filled. The order of the conjugate factors is immaterial: adjacent factors can be interchanged by changing a conjugator.

**Lemma 3 (free letters).** The test just described reduces effectively to finite choices and questions of the following form: in $H$, can given words be separately conjugated so their product in a prescribed order is one? Each question uses at most $5(k+1)$ words of total length at most $3(k+1)$, in the generators of $H$ and their inverses.

**Proof.** Realize $H*F$ by a connected finite presentation complex for $H$ wedged with the free circles at a basepoint. The complex for $H$ can also be made simplicial by using generator loops and the relator collars in [A fixed reuse budget, §3][K]. Parametrize each boundary word as the concatenation of based letter loops, with pauses between letters, leaving a constant interval even for an empty word.

Take one interior regular point of each free circle, away from the wedge point. Under a map from the holed sphere the preimages can be made finite unions of disjoint properly embedded arcs and circles. For instance use relative piecewise linear approximation with fixed polygonal boundary paths, choosing the points off the images of all subdivision vertices. Near each point the target is an interval, so along an internal edge two transverse segments join. Each free-letter occurrence on the boundary supplies one endpoint. The two ends of an arc belong to occurrences of the same letter with opposite exponents in the oriented boundary words: the arc is cooriented by the circle, in an oriented surface.

Thicken the arcs to disjoint strips with short ends on the boundary. By the pauses we can take those ends to span the corresponding free letters, with the corners at the basepoint in the prescribed boundary map. More explicitly take thin strips first, and widen just their ends in a boundary collar within the free-letter intervals; along the extra sides the image can be kept in the free circle by using a collar constant in the inward direction before taking inverse images. Project the remaining surfaces to the complex for $H$ by collapsing the free circles. The two long sides of each strip become constant. Closed preimage circles require no cuts and cause no obstruction to this projection. The new boundaries read the surviving letters of $H$ in their induced orders.

Conversely take such a strip pairing and maps on the remaining surfaces realizing their boundary words, with the attaching sides constant. Map each strip across its free circle, constant in the longitudinal direction, thereby restoring the two inverse boundary letters. The maps now glue. No information about conjugating paths has to be guessed in the free alphabet.

There is a finite combinatorial search for the strips. Pair opposite occurrences, form the resulting boundary walks by joining the exposed ends of the intervening intervals along the two long sides of each strip, and partition the resulting boundary circles into connected genus-zero pieces. Equivalently enumerate those endpoint identifications in both ways, retaining the ones yielding the specified orientations. Fill in abstract oriented holed spheres with these boundaries. Check that gluing the strips gives a connected oriented surface of genus zero with the original boundary walks. These finite tests use only incidence, orientation and Euler characteristic. They suffice because the existence of a map with the prescribed parametrized boundaries on a genus-zero piece is exactly the product-of-conjugates question above. One may keep empty words on the boundary. Each arc cut increases the total number of boundary circles by at most one; there are at most $3(k+1)/2$ cuts. No letters of $H$ were copied. This proves the bounds. $\square$

We do **not** bound the number of choices of free matchings by a single exponential. Instead use the same table of questions for all those choices and all inputs. The presentations and questions in Lemma 3 have descriptions of at most
$$
                              C_1 k\log(j+2)                         \tag{3}
$$
bits: use bounded-length codes for the alphabet, inverses and separators, and list all relators and all boundary words. Choose the code convention effectively and pad the bound if necessary for $j=0$. A yes answer is computably enumerable by trying the conjugators and proofs of the resulting equality. Among the finite syntactic questions of length at most (3), encode **just the number of yes answers**. It costs at most (3) plus a constant in bits. Dovetail the searches with no duplicates until that number has been reached. All other answers are then no. This is a description argument, not a claimed procedure for finding that number.

This advice computes the whole of $S_{k,j}$. The exact finite $r$ test and the effective clique restriction give the other two tables. Supplying $k,j$ in self-delimiting form uses $O(\log(k+2))$ extra bits for $j\le k$. This proves the upper half of (1).

## 3. The linear input cost

We need a quantitative point about the presentation used for the lower bound. Mere undecidability of some group word problem would not suffice.

**Lemma 4.** There is a fixed finitely presented group on a finite alphabet and an effective map from binary programs $p$ to words $w_p$ of length at most $C_2(|p|+1)$, such that $w_p=1$ exactly when $U(p)$ halts.

**Proof.** We spell out the input length for the [Main Theorem of Boone, p. 1062][Bo]. Use a fixed deterministic tape machine for $U$, with a designated halt state, and let the tape alphabet contain the blank $\square$. The usual valid words are
$$
                            L u q_i a v R,
$$
with end markers $L,R$, tape words $u,v$, scanned symbol $a$, and one state letter. For example a move writing $b$ and going to the right has rules
$$
       q_i a z\longrightarrow b q_{i'} z,\qquad
       q_i a R\longrightarrow b q_{i'}\square R,
$$
for tape symbols $z$ in the first rule. A left move uses
$$
       z q_i a\longrightarrow q_{i'} z b,\qquad
       L q_i a\longrightarrow L q_{i'}\square b .
$$
Use the direct substitution for a stationary move. When the halt state $q_H$ is reached, erase the scanned symbol, then the right side, then the left side. With new state letters $q_R,q_L,q$ the rules are
$$
 q_H a\to q_R,\qquad q_R z\to q_R,\qquad q_R R\to q_L,\qquad
 z q_L\to q_L,\qquad L q_L\to q.
$$
Include among valid words $L u q_R v R$, $L u q_L$ and the single terminal $q$. The valid set is preserved by these rules **in both directions**, including the two tape-extension rules. Each valid word other than $q$ has a unique forward successor. The property of reaching $q$ is constant across each edge of this rewriting graph, so undirected Thue equality with $q$ is equivalent to reaching it.

Each side of each rule has the single-state form of Boone's system $\Sigma_1$, with tape and end letters as ordinary symbols. The initial string $\Sigma$ has length $|p|+O(1)$, taking a blank for an empty input. In Boone's fixed group presentation the test is the equality of the two conjugates
$$
            t_i\Sigma\, k'\,\Sigma^{-1}t_i^{-1},\qquad i=1,2,
$$
where $k'$ denotes his generator $k$. The difference word therefore has length at most $4|\Sigma|+6$. This uses the explicit Main Theorem for the single-state system, not a complexity assumption on an unspecified recursive transformation. $\square$

### Charging the dictionary to the repeat budget

Let $a\ge2$ be the size of a fixed symmetric alphabet for Lemma 4, increasing it harmlessly if needed. For $j$ sufficiently large take
$$
                       d=\lfloor\tfrac12\log_a j\rfloor .
$$
Adjoin a generator for every string of length $2$ through $d$, with a defining relator saying it equals its prefix generator times its last letter. At length one use the original letter. This does not change the original group, as seen by successive elimination. The presentation now has total relator length $O(\sqrt j)$, including the fixed presentation. Replace $w_p$ by a word $W$ of at most
$$
                       1+C_2(|p|+1)/d                              \tag{4}
$$
letters by reading it in blocks of length $d$ and possibly a shorter last block. Syntactic nonemptiness is automatic if the difference word in Lemma 4 is kept unshortened. We do not reduce the word. Defining relators of the dictionary may be used arbitrarily often, but their entire simplicial realization must fit inside the $j$ permitted faces. This is why the dictionary depends on $j$, not on $k$.

## 4. A unique missing triangle

Apply the construction of [K, §3][K] with this expanded presentation. We give the size and repeat accounting. For each generator use a three-edge loop on a common basepoint and two private vertices. For each nonempty relator use its edge walk $v_0,\ldots,v_{m-1}$ in these loops, counting visits rather than distinct vertices. Make a cyclic private ring $z_i$, with faces
$$
                  v_i v_{i+1}z_i,\qquad v_i z_{i-1}z_i
$$
(indices cyclic), and cone the ring to a private point. Here $m$ is three times the word length. Omit any vacuous relators. Unused generator edges need not be kept in the face set if not used in the construction.

For $W$ use such a collar **without** the cone. Join the private ring to a new triangular circuit $T$ by partitioning the ring into three nonempty paths, coning each to the corresponding vertex of $T$ and using a triangle with two successive vertices of $T$ at each joint. Subdivide barycentrically relative to $T$, keeping its edges and vertices unchanged. Let $X$ denote the resulting face set. The subdivided relator base uses
$$
                     54\sum_{\mathrm{relators}}|\text{word}|
                                   \le C_3\sqrt j                    \tag{5}
$$
faces; the annular part uses at most $54|W|+18$, since its unsubdivided size is $9|W|+3$ and each triangle gives at most six small triangles.

The face-generated graph is connected and its unique missing three-clique is $T$. For the latter assertion, a clique of new barycentres is a chain, and any one or two retained vertices in a clique span a retained face contained in every member of that chain. Hence any three-clique other than $T$ is filled. Deleting unused edges cannot create cliques. Adjoining the collars realizes the presentation and the word up to homotopy: the first collar is a mapping cylinder of the walk, and the coned end of a relator attaches the relation. Omitting unused generator edges amounts only to omitting free generators not entering the relations or test. Thus $T$ is nullhomotopic exactly when $U(p)$ halts.

Moreover, on halting, $T$ fills with repeats confined to the base in (5). Before identification of the inner visits the two collars of $W$ form an annulus. Every annular triangle has distinct image from every other one, even if the inner walk doubles back: the private ring indices distinguish the faces, and the two ends of a generator edge are distinct. Relative subdivision retains distinctness because each small triangle contains its parent face barycentre. The boundary relation obtained by puncturing once inside each small annular face expresses the outer word by the inner word and one conjugate for each of these faces. Map to the identified graph and fill the inner word by the base relators. The individual-bounds convention of §2 gives the claim.

Choose $J$ large enough that $d$ is bounded below by a positive constant times $\log(j+2)$ and (5) is at most $j/4$ for $j\ge J$. By (4), for sufficiently small fixed $b>0$ and all sufficiently large $k$ the construction fits $k$ faces for every $J\le j\le k$ and every program of length at most
$$
                     s_0=\lfloor b k\log(j+2)\rfloor .              \tag{6}
$$
Indeed (5) is at most $k/4$ and the remaining charge is $O(1)+O(bk)$ uniformly.

## 5. Reading a halting table and a size bound

From $E_{k,j}$ with $k,j$ given, determine halting for **all** binary programs of lengths up to (6). For each of their constructed inputs first run the finite $r$ test at $T$. If positive, the program halts. If negative, the bit of $E_{k,j}$ gives the answer by §4: no other circuit can be discrepant, and halting implies the $s$ test by (5). Either of the larger tables suffices too.

Using the resulting halting table, run all the programs marked positive to completion. Print the lexicographically first binary string of length $s_0+1$ absent among their outputs. It exists since there are fewer than $2^{s_0+1}$ programs of lengths at most $s_0$. Its plain description length exceeds $s_0$. Yet from any description of the input table conditional on $k,j$, a fixed interpreter and $O(\log(k+2))$ bits to supply $k,j$ produce this string. This proves the lower bound in (1).

For the upper bound of (2), use the description of $S_{k,j}$ from §2. For each positive pair find its first permitted area by searching in increasing order. This terminates for the finite list of positive pairs. Print the largest answer, or zero. Including $k,j$, the program has length at most $C_0 k\log(j+2)$ after increasing the constant. This gives the upper bound by definition of $\operatorname{BB}$.

Conversely **any** numerical upper bound $B$ for $L_j(k)$ computes $E_{k,j}$ given $k,j$: use the finite $r$ test and then search the $s$ test to area $kB$ at the only missing triangle. A discrepancy could not be missed since it would have a filling with at most $B$ uses per face. If a program of length at most $\lfloor c k\log(j+2)\rfloor$ printed any such upper bound, it would give a description of $E_{k,j}$ conditional on $k,j$ with just a constant overhead. Taking $c$ smaller than the lower-bound constant already proved makes this impossible. This proves the **strict** Busy Beaver inequality, not merely a claim that the maxima are noncomputable. Finally $M\le A$ gives the middle comparison with the unrestricted maximum of the minimum areas. $\square$

The distinction between the description bound and running time is consequential. The short positive-count advice in §2 can have an extremely slow decoder. Conversely a numerical bound on multiplicities, even one far from sharp, would itself supply the missing information.

## References

* W. W. Boone, [The word problem][Bo], *Proceedings of the National Academy of Sciences* **44** (1958), 1061–1065. We use the displayed single-state system and Main Theorem on p. 1062.
* [A] [A noncomputable rate function][A], §2.
* [K] [A fixed reuse budget and a sharp precision test][K], §3.

[Bo]: https://aemea.org/math/Word_Problem.pdf#page=2
[A]: a-noncomputable-rate-function.md
[K]: a-fixed-reuse-budget.md
