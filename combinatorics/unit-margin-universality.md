# Universality, exact vertex denominators and three choices in unit-margin arrays

*Research manuscript · 12 December 2026. Proposed proof, not externally refereed. No priority claim is made.*

**中文导读。** Yu 已在三维线和的情形给出二与三的临界、任意有理多面体的面表示及最优量级的分母构造。这里处理所有维数和所有强度。双随机矩阵的顶点只能是置换矩阵。多一个方向，情形就完全不同。固定维数 $d\ge3$ 和任意强度 $1\le k<d$，即使每个边缘都等于一、每处只留三个备选格，所得多面体的面仍能编码任意有理多面体。原阶为 $N$ 时，某个顶点的某个格能取到分母小于 $\exp(cN^k)$ 的**任意**有理数（在 $[0,1]$ 内），且整个顶点的最小公分母就等于这个分母。关键是消除辅助字母带来的自由度：在相等关系图上绕一圈，恰好把一个副本平移到另一个副本；选择若干圈，让这些平移生成全部副本。

## 1. Results

Fix $d\ge3$ and $1\le k<d$. Write $t=d-k$ and $m=\binom dk$. Let $\mathcal P_{d,k}(N)$ consist of nonnegative arrays on $[N]^d$ for which each choice of letters in any $k$ positions has total one over its extensions. Thus $k=d-1$ gives the polystochastic or line-sum polytope, while $k=1$ prescribes all one-coordinate margins. A **list** is a set of allowed words; the corresponding face is cut out by setting all entries off the list to zero. We also allow this set of solutions to be empty. The list has width $w$ if at most $w$ of its words extend any one $k$-tuple.

A **ternary system** is a collection of equations of the form
$$
                       x_i+x_j+x_\ell=1,\qquad x\ge0,                 \tag{1}
$$
where equations of one or two summands and repeated variables are allowed. Every variable occurs, and there are $s\ge1$ occurrences counting repetitions. Thus $x_i\le1$.

**Theorem 1 (a coordinate representation).** There is a constant $C=C_{d,k}$ such that every ternary system has a representation on a width-three list in $\mathcal P_{d,k}(N)$ for **every** $N\ge C s^{1/k}$. The map from its solution set to the face is an affine bijection. Every array entry is identically zero, one, $x_i$ or $1-x_i$; each $x_i$ itself occurs as an entry. The inverse is coordinate selection. For some $N=O_{d,k}(s^{1/k})$ such a list and the coordinate maps can be constructed deterministically in polynomial time.

In particular the representation preserves common denominators and gives a bijection on zero-one solutions. The order of magnitude in the alphabet bound cannot be improved for this type of representation: $\lfloor s/2\rfloor$ disjoint two-term equations have dimension $\lfloor s/2\rfloor$, whereas a width-three list has at most $3N^k$ entries.

**Theorem 2 (faces and denominators).**

* Every nonempty rational polytope is rationally affinely isomorphic to a width-three list face in this family. Here the preliminary affine encoding of an arbitrary polytope need not preserve integer points.
* There exist $c,C'>0$ such that, for all large $N$, every rational $a/b\in[0,1]$ in lowest terms with $b\le\exp(cN^k)$ occurs as an entry of a vertex of $\mathcal P_{d,k}(N)$ whose **least common denominator is exactly $b$**. The support has width at most three and only $O_{d,k}(1+\log b)$ entries strictly between zero and one. Every vertex, with no width restriction, has least common denominator at most $\exp(C'N^k)$.

**Theorem 3 (two versus three).** Given a list, consider ordinary index-one orthogonal arrays of strength $k$ supported on the list, equivalently the zero-one members of the face. If even **one** of the $m$ projection classes has width at most two, their existence and number can be determined in polynomial time. The same holds under this promise on the union of supports of all feasible arrays. Every nonempty such face is affinely a product of intervals, possibly a point, with half-integral vertices. For width three deciding existence is NP-complete and counting is #P-complete by a parsimonious reduction. Hardness holds even if a feasible fractional array is supplied having value $1/3$, $2/3$ or $1$ at every allowed word.

**Earlier results.** For $d=3,k=2$, Yu [Y, Theorems 1.1–1.4 and Corollary 1.5] already gives the two-versus-three dichotomy for unit line sums, affine universality, and vertices of each prescribed denominator $b$ at order $O(\sqrt{\log b})$ with $O(\log b)$ fractional entries. For $d=3,k=1$ see the three-dimensional matching LP encoding of Průša and Werner [PW, §5.2]. We give one method for **every pair** $(d,k)$ above, including intermediate strengths, using all projection classes simultaneously. In a different setting De Loera and Onn [D] represent rational polytopes by transportation polytopes of format $(r,c,3)$ with prescribed line sums. Here we impose **unit** margins, equal alphabet sizes and fixed dimension and strength; the choices are encoded by zero entries. These statements should not be confused with a lattice-preserving affine embedding of arbitrary polytopes into a unit cube. For small-order denominators of polystochastic vertices see, for example, [T, Tables 2 and 4]. Our proofs use elementary linear equations and a completion result for partial codes. We make no assertion about priority.

## 2. Placing a sparse system

We first make a bounded-incidence system and give each variable a **site**, a word on a preliminary alphabet. Each equation will have a specified projection on which all its participating sites agree. At this point sites need not be distinct.

Split the occurrences of any variable into separate copies. Between successive copies $v,v'$ in a list insert $v+y=1$, $y+v'=1$, with a fresh intermediate variable $y$. This forces equality. Now all equations have distinct terms and every variable belongs to at most three equations. More generally an incidence may be replaced by introducing a new terminal variable in the equation and joining the old variable to it by a path of even length. Each path edge is an equation with two terms summing to one. Thus only copies and complements are introduced. Below every new variable takes one of the values $x_i,1-x_i$, uniquely.

We describe the placement with alphabet size $M=O_d(s^{1/k})$. It has the following properties:

1. Each equation $E$ has a $k$-set $B_E$ of positions on which the sites of its variables agree.
2. At most $O_d(1)$ variable sites, counted with repetition, extend any $k$-tuple.
3. The new number of variables and incidences is $O_d(s)$ and the degree at each variable is still at most three.

For $k=1$ colour the equations by three positions, as follows. Give all current equations colour one. Replace each of their incidences by a path of length two to a terminal variable, as above. Use distinct first-edge colours at each old variable. Use a last-edge colour different from one and from the first on that path. Each variable now has at most one equation in each colour. In the axis for each colour assign a separate common letter to the members of each equation of that colour. Use private letters on any unassigned axes. This gives the properties with $M=O_d(s)$.

For $k\ge2$ use the first $k+1$ axes. Direction $i$ means projection onto all of these except $i$. Give the current equations direction one. At the terminal sites in any equation give all its variables the same formal symbols in positions $2,\ldots,k+1$, and separate formal symbols in position one. Start each original site with its own formal symbols. Use distinct formal symbols except for the indicated identifications.

For each incidence connect the original site to the terminal by replacing symbols one at a time. At each original variable start its different paths on different axes. Complete the ordering of the $k+1$ axes so that it ends on an axis other than one. If $k+1$ is odd, make the first replacement temporary, using a fresh symbol; after the second axis, return to the first to make the final replacement there, then proceed in order. The path is even. Each edge equation uses the direction of the replaced symbol. Put private formal symbols in all extra axes. Every formal symbol is used at only boundedly many sites, and is used in only one axis.

Here is a deterministic assignment of formal symbols to $[M]$ that bounds congestion. Choose $M=\lceil s^{1/k}\rceil$ initially. Assign symbols one at a time, tracking the number of sites realizing each tuple on any $a\le k$ axes whose entries there have already been assigned. Maintain bounds
$$
                             C_a M^{k-a}.                            \tag{2}
$$
The empty tuple bound holds with $C_0$ a constant depending only on $d$. Let $L$ bound the number of sites using a formal symbol. When assigning one symbol, there are at most $L2^d$ newly completed tuples to consider, counting the choices of axes and site before choosing the new letter. For an $a$-tuple the number of letters for which the old count already exceeds $C_a M^{k-a}-L$ is at most $2C_{a-1}M/C_a$, provided $C_a\ge2L$. Indeed the sum of those counts is bounded by (2) with the new position omitted. Choosing the successive constants large enough leaves an available letter for all constraints together. This proves the three properties.

Call the resulting variables $v$, their values $X_v$ and their sites $P_v$. Supplying a value for the initial variables in (1) determines all $X_v$ and conversely; the correspondence is integral affine.

## 3. Why it is useful to route groups

We will place a bounded number of tokens at every site, of two kinds $+v$ and $-v$ intended to carry $X_v$ and $1-X_v$. There can be several tokens of the same kind. For every projection $B$ of size $k$, at each tuple on $B$ the incident tokens will be partitioned into groups, each of which should have sum one. Some groups encode the equations, others link copies of variables by a binary equation. After padding there will be exactly $q^t$ groups at each tuple for a sufficiently large constant prime $q$.

We first describe the linear device used to turn these groups into the actual margin equations. Put $b=m-1$. Append to each preliminary letter an auxiliary vector $z_i\in\mathbf F_q^b$. Use linear maps
$$
                L_B z=\sum_{i\in B} A_{B,i}z_i\in\mathbf F_q^t
                   \quad (|B|=k),\qquad L=(L_B)_B.
$$
Let $V_B$ consist of the vectors supported outside $B$; let $D_B$ consist of colour vectors with block $B$ zero. Choose the maps so that
$$
                         L:V_B\xrightarrow{\ \sim\ } D_B             \tag{3}
$$
for all $B$. This is the linear device of [F, §4]. To see it directly, use independent indeterminates in all allowed positions of the matrix. In the square submatrix for (3), columns from $a$ positions have at least $t(m-\binom{d-a}k)\ge ab$ neighbouring rows, by concavity in $a$ between zero and $t$. Hall's theorem gives a nonzero determinant polynomial. Their product is nonzero and has bounded degree, so for all sufficiently large $q$ it has a nonvanishing evaluation. Since the spaces $D_B$ span the whole colour space, $L$ is onto.

Give the groups on each preliminary tuple bijectively all labels in $\mathbf F_q^t$. For a token $\theta$ let $c_\theta$ be its vector of group labels, one for every projection. It emits a list of words above its site, with auxiliary vectors exactly
$$
                       F_\theta=\{z:Lz=c_\theta\}.
$$
This is an affine copy of $U=\ker L$, of dimension $bk-t$ (possibly zero). Given the preliminary and auxiliary letters on $B$, the value of $L_B z$ selects a single group. For each of its tokens there is exactly one way to complete the word, by (3). Thus provided the token lists are disjoint, the corresponding margin has precisely one entry for each token of the selected group.

For a binary group of projection $B$ joining tokens $\theta,\theta'$ the correspondence of the two lists along these margins is translation by
$$
                  R_B(c_{\theta'}-c_\theta),\qquad
                     R_B=(L|_{V_B})^{-1}:D_B\longrightarrow V_B .      \tag{4}
$$
Indeed the vectors must agree on $B$ and have the given $L$-images. Along a closed path of binary groups the successive shifts add to a vector of $U$. We need enough such shifts to span $U$.

**Spanning observation.** For distinct projections $A,B,C$ and standard basis vectors $e$ of colour block $C$, the vectors
$$
                                (R_A-R_B)e                           \tag{5}
$$
span $U$. They lie in $U$. If a linear functional on the full auxiliary space kills all of them, its values on $R_A e$ for $A\ne C$ agree. This defines a linear functional on the whole colour space, given on every standard basis vector $e$ by that common value. Its pullback by $L$ agrees with the original functional on each $V_A$, hence everywhere since these spaces span. The original functional therefore annihilates $U$, proving the observation.

## 4. A connected graph of copies

Here we construct the tokens and groups. A **packet** is a set of tokens at a single site used to keep track of how many groups are needed. Initially there is one group per packet in every projection, but we reorganize these groups separately for each projection. All reorganizations keep the number of groups through each tuple unchanged. Binary groups will join opposite signs of one variable. Think of these groups as edges coloured by their projections, allowing parallel edges of different colours.

Choose one host variable in each equation $E$ from §2. Its site is called the host site of $E$. At this site put one equation packet with a positive token for each participant $v\in E$. All other packets below are pairs of opposite signs of one variable.

For each $v$ build the following structures.

**Occurrence pieces.** For each occurrence of $v$ in $E$ place two further pair packets at the host site of $E$. Together with its positive token in the equation packet this gives three positive and two negative tokens of $v$ there. In each projection match the two negatives to two different positives, leaving one positive out. In three of the projections use the three cyclic matchings: index the positives by $\mathbf Z/3$, the negatives by $0,1$, and pair negative $i$ to positive $i+a$ in matching $a=0,1,2$. In additional projections repeat any matching. The binary graph of this piece contains $K_{3,2}$ and remains connected upon removal of any one edge. In each projection group the omitted positives together according to $E$, one per participant. These are the equation groups. This accounts for exactly as many groups as packets, at the same site.

**Cycle pieces.** Fix a basis of $U$ selected from (5). At the home site $P_v$ place one piece of two pair packets for each selected vector with data $(A,B,C,e)$. Label each sign's tokens by $0,1$. Match the signs in parallel in projection $A$ and crosswise in $B$, using parallel pairs in all other projections. The edges of colours $A,B$ form a four-cycle. We will attach this piece using one edge of colour $C$, which does not belong to its four-cycle.

**Backbone and attachments.** At $P_v$ put $h$ pair packets, where $h$ is two more than the number of occurrence and cycle pieces of $v$. Match the signs by their indices modulo $h$ in one projection, and with a cyclic shift by one in a second projection. Repeat the first matching for the other projections. This graph is connected.

For each occurrence piece choose one of its binary edges of colour $B_E$, and for each cycle piece one of colour $C$ as specified. For each chosen edge take a different backbone edge of that same colour, not previously used. Exchange the negative endpoints of these two edges. The sites in an exchange agree on the required projection, by §2 for an occurrence piece and identically for a cycle piece. Thus the new edges are still binary groups through the same tuple. Every piece with its chosen edge removed remains connected. The two new edges therefore furnish a path replacing the removed backbone edge. It follows that the whole binary graph for $v$ is connected. All equation groups are unchanged.

The counts per site and projection are bounded in terms of $d$. In fact the number of variables at a projected tuple is bounded by §2, each hosts at most three equations and each piece has bounded size. The dimension of $U$ is fixed independently of $q$.

**Padding.** Take $q$ sufficiently large that all packets can be coloured with $q^t$ colours such that two agreeing on any $k$ positions receive distinct colours. Greedy colouring works by the bounded counts. The preliminary packet sites of each colour now form a partial index-one code. Complete each on a common alphabet of order $M'=O_d(M)$ by [S, Theorem, §§3–5]; use the same size parameters for all colours and relabel the old alphabets back to their common prescribed copies. The order in that construction is determined by the initial alphabet size and $d,t$, not by the particular partial code. It gives a deterministic polynomial-time procedure at fixed $d,k$. For $k=1$ one can just complete each partial matching independently. Every new word supplies a singleton packet and singleton groups in every projection, forced to have value one. This gives exactly $q^t$ groups at every tuple. The packet colours used for this completion are discarded and impose no constraint on the labels of §3.

**Choosing the group labels.** In a cycle piece consider the new edge of colour $C$ from its positive token to a backbone negative token. Call this the marked edge. There is just one marked edge per cycle piece. Its label occurs at just one vertex of its four-cycle and at no vertex of any other chosen four-cycle. Give the label the form $\tau e$ in block $C$, where $e$ is from (5). Reserve two distinct nonzero choices for $\tau$ per marked edge, using disjoint scalar pairs at the same preliminary tuple. Assign all other nonsingleton groups and all original equation groups there distinct labels avoiding the reserved choices. This is possible for sufficiently large $q$, as only boundedly many groups per tuple are not padding. The padding groups can be labelled with the remaining labels once the choices are made.

By (4), changing $\tau$ changes the shift around the four-cycle with coefficient $\pm(R_A-R_B)e$, the two incident cycle edges having colours $A,B$. No other chosen four-cycle changes. For each $v$, write these shifts in a basis of $U$ as columns. Their determinant is a polynomial of degree at most one in each corresponding $\tau$. Its coefficient of the product of all these variables is nonzero by our basis choice. A polynomial of this form cannot vanish on the entire product of the reserved two-point sets, by univariate interpolation one variable at a time. Choose labels making it nonzero. The choices for different $v$ do not interfere, and the search per variable has bounded size. When $U=0$ no cycle pieces or such choices are necessary.

## 5. The actual face

Use the list of all emitted words from §3. No word is emitted twice. Otherwise two tokens would share a group in **every** projection. A padding token has only singleton groups. Each other token participates in a binary group, so a coincident pair must consist of opposite signs of one variable. Such a pair cannot occur in any equation group, whose tokens are all positive. They would therefore have to be matched to each other in every projection, forming an isolated two-vertex component in their binary graph, contrary to §4.

The list has width at most three. Every solution of the system gives an array by placing $X_v$ or $1-X_v$ at all words of the corresponding tokens, and one at each padding word. Each selected group has total one, so all margins are correct.

Conversely, for any array on the list define the readout of an emitted word of $+v$ to be its entry and of $-v$ to be one minus its entry. Along binary edges, readouts agree under (4). The graph on abstract tokens of $v$ is connected. Transporting from a fixed token to the base of a chosen four-cycle, traversing that cycle, and returning by the reverse path acts on the fixed token's auxiliary fibre by the shift of the cycle, since translations commute. By §4 these shifts span $U$. They therefore generate it **additively**, as $q$ is prime. All readouts of $v$ agree across the entire fibre, and then across all its tokens. Denote this value by $X_v$.

Every equation group is selected on some fine tuple because the corresponding block of $L$ maps onto its colour space. Its sum now imposes exactly the required equation. All the values are in $[0,1]$, and padding words are forced to one. Thus the assignment is the claimed affine bijection, with a coordinate inverse since every positive token has a nonempty fibre. These arguments also show emptiness on one side precisely when the other is empty.

The alphabet order constructed is $N'=M' q^b=O_d(s^{1/k})$. All steps have deterministic polynomial complexity for fixed $d,k$: field choices have bounded size, the greedy placement uses polynomial lists, and completion was specified in §4. To obtain **every** order $N\ge C s^{1/k}$, reserve the constructed alphabet inside $[N]$ and fill all other $k$-faces by ordinary words. For $k=1$ add diagonal words on the new alphabet. For $k\ge2$ use [K, Theorem 1.7] on the complete $d$-partite $k$-graph minus all $k$-edges internal to the reserved alphabet. Balance holds because at a fixed lower tuple internal to the reserved alphabet each projection class loses exactly $(N')^{k-a}$ extensions, with $a$ the tuple size, and other tuples lose none. Each common-neighbour test loses at most $N'$ choices per request, and all edge densities are $1-(N'/N)^k$. For sufficiently large fixed $N/N'$ and large $N$ this gives the typicality and density required there. The filling words cover each remaining face once, so are forced to one and introduce no further freedom. This last use of an asymptotic theorem is not needed for the polynomial-time construction at order $N'$. Theorem 1 follows.

## 6. Applications to rational polytopes

We spell out the encoding to make explicit the difference between rational affine universality and the integral assertion for (1).

An arbitrary nonempty rational polytope, given by inequalities, can first be translated and rescaled into the unit cube with rational data. For a polynomial bit bound, clear denominators and use Cramer's rule on independent tight inequalities at vertices to get a containing box of polynomial bit length. Negative coefficients in a constraint on cube variables can be removed using complements, with corresponding changes to the right side. Each resulting inequality is of the form $\sum_i a_i x_i\le B$ for nonnegative integers $a_i,B$, after clearing denominators.

The value one can be prescribed by a singleton equation; complements take a binary equation. Sums $z=x+y$ in the unit interval are imposed by $x+y+\bar z=1$, where $\bar z+z=1$. Halving uses $y+y+\bar x=1$. Divide both sides of an inequality by a power of two at least $\max(1,B,\sum_i a_i)$. Use halving and binary doubling and addition to compute the scaled summands and right side in the unit interval. Sum the scaled terms, then impose $s\le b$ by $s+\bar b+u=1$ with a nonnegative slack $u$. Every auxiliary value is uniquely determined and all operations have polynomial size in the bit description. This gives an affine isomorphism to a ternary system and proves the first part of Theorem 2. A point with no variable can of course be encoded by $x=1$.

For the denominator assertion use a different scaling-free construction. Start with a variable $x$. Compute $b x$ by reading the binary digits of $b$, doubling the partial multiple and adding $x$ for a one digit, using separate addition equations. Impose $b x=1$. In the same way compute $a x$ (for $a=0$ take a complement of one). All intermediates at the unique solution lie in $[0,1]$ and are multiples of $1/b$. There are $O(1+\log b)$ occurrences. By Theorem 1 the representing face is a singleton, hence a vertex, with the desired entry $a/b$ and exact least denominator $b$ because $x=1/b$ is also an entry. Only the original packets and their emitted words can carry nonintegral weights. There are $O_d(1)$ of those words per occurrence, independently of any subsequent padding. The construction fits whenever $b\le\exp(cN^k)$ with small enough $c$ and $N$ large.

Conversely the columns of the margin matrix at the positive entries of a vertex are independent: any dependence would allow a small perturbation in both directions. There are at most $mN^k$ such columns, each with exactly $m$ ones. Use an invertible row minor of this submatrix and Cramer's rule. Its determinant is a common denominator up to sign, bounded by $m^{mN^k/2}$ by Hadamard's inequality. Likewise the rows meeting a unit coordinate have no fractional entries. Applying the same minor bound to the independent columns on the $f$ fractional entries alone gives $b\le m^{f/2}$, so the logarithmic count of fractional entries is also of optimal order. This completes Theorem 2.

## 7. Zero-one lists

If desired, first compute the union support by rational linear programming, maximizing each allowed entry separately. If $N^k$ exceeds the list size the problem is already infeasible, so this takes polynomial time even if $N$ is given in binary. Missing fibres make the problem infeasible. A singleton fibre forces its entry to one. Delete that word, its incident fibres in all $m$ classes, and all other words in those fibres, fixing the latter to zero. Propagate until a contradiction occurs or every remaining fibre has size at least two. For an explicit width promise on the list the linear programs are unnecessary.

After forcing $a$ unit words there are $N^k-a$ remaining fibres in **each** projection class. Each class partitions the remaining list. A single width-two class therefore forces every remaining fibre of every class to have size two. Make each such pair an edge of a graph on the remaining words. The entries along an edge are complementary. Each bipartite component has one parameter ranging over $[0,1]$ and contributes two choices on bits. Each nonbipartite component is frozen at $1/2$ and forbids a binary solution. This proves the width-two conclusions.

For width three we give a parsimonious encoding of satisfying input assignments of Boolean circuits. It suffices to use NOR gates. Introduce binary wire variables with their complements. At a gate with inputs $x,y$ and output $z$, use four variables $a_{ij}$ summing to one for $i,j\in\{0,1\}$, and impose
$$
                  x=a_{10}+a_{11},\qquad y=a_{01}+a_{11},
                         \qquad z=a_{00}.
$$
These are unit-sum equations using complements. The four-term sum splits into $a_{00}+a_{01}+h=1$, $h+h'=1$, $h'+a_{10}+a_{11}=1$. In binary values the gate has a unique extension for each input pair. Force the output of the circuit to one. Include complement equations even for unused input variables.

Now pad every short equation to exactly three terms with a common variable $f$, adding $f+f+g=1$ for fresh $f,g$. In binary values this forces $f=0,g=1$, so the correspondence is still bijective. Over the reals the all-$1/3$ assignment solves the resulting system. Apply the polynomial construction in Theorem 1. Every satisfying input gives a unique index-one array, and conversely. The all-$1/3$ solution supplies the asserted feasible weights, since the only new values on the list are copies, complements and ones. The standard Boolean circuit satisfiability and counting problems are complete for NP and #P, respectively; in the counting case a polynomial-time witness verifier can be unrolled as a circuit on its witness bits with no extra input choices. Membership here is immediate by guessing a bit per allowed word and checking every projection, or by sorting the selected projections and checking their cardinalities. This proves Theorem 3.

## References and dependencies

* [Y] X. Yu, [A sharp local threshold for integer feasibility in three-way transportation polytopes](https://optimization-online.org/wp-content/uploads/2026/10/local_threshold_preprint.pdf#page=3), Theorems 1.1–1.4 and Corollary 1.5.
* [PW] D. Průša and T. Werner, [Solving LP Relaxations of Some NP-Hard Problems Is as Hard as Solving Any Linear Program](https://cmp.felk.cvut.cz/ftp/articles/prusa/Prusa-Werner-SIAM2019.pdf#page=19), §5.2.
* [D] J. A. De Loera and S. Onn, [All Linear and Integer Programs Are Slim 3-Way Transportation Programs](https://doi.org/10.1137/040610623), SIAM Journal on Optimization 17 (2006).
* [T] A. A. Taranenko, [Enumeration and constructions of vertices of the polytope of polystochastic matrices](https://arxiv.org/pdf/2502.09149#page=6), Tables 2 and 4.
* [K] P. Keevash, [The existence of designs II](https://arxiv.org/pdf/1802.05900#page=4), Definition 1.6 and Theorem 1.7.
* [F] [Fractional MDS embeddings and exact lifts of rational distributions](fractional-mds-lifts.md), §4. The linear device is rederived in §3.
* [S] [Independently switchable embeddings in MDS codes](switchable-mds.md), Theorem and §§3–5, for the deterministic polynomial construction.
