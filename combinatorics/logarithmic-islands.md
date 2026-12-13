# Logarithmic islands and exponential tails
## Exploring all the witnesses, moving a hole, and planting a chain

*Research manuscript · 13 December 2026. Proposed proofs, not externally refereed. No priority claim.*

**中文导读。** 在完全图上随机贴三角面。一种填盘的代价只管有多少种面被重复使用；另一种还要管每种面究竟重复多少次。先前得到了它们产生不同答案时的条件分布。不过，依分布收敛不能直接拿来算高阶矩：极罕见的例外可能特别大。这里证明，一切需要把某一张面用到第三遍的不可约见证，在指定的稀疏族内，合起来也只用对数张面。这个界的失败概率能压到任意固定负幂。给定两种预算真的分歧，例外圈数在整个对数尺度上有双边指数尾；于是所有固定阶矩也有精确渐近。证明中用到两个不同的约束：逐次检查失败只会使下一块更难长出来；而能作同一份支撑的缺口的三角圈，即使可以很多，也会消耗超过最优面积的余量。

## 1. Statements

Keep the entire graph on $[n]$. In the independent model include the unordered triples independently as faces with probability $p=c/\sqrt n$; in the uniform model include a uniformly chosen set of $\lfloor p\binom n3\rfloor$ faces. Throughout
$$
               0<c<c_*=\sqrt{27/256}\quad\text{is fixed}.
$$
We can include all earlier times in these processes, using uniform birth times or permutation order. A filling of an unordered triangular circuit $T$ is a simplicial triangulated disc with this boundary and vertex names in $[n]$, mapping each face nondegenerately to a present triple. For its multiplicities $a_e$ write
$$
   X=\{e:a_e>0\},\qquad K=|X|,\quad A=\sum_e a_e,\quad
   s=\#\{e:a_e\ge2\},\quad r=A-K .
$$
Irredundant means minimal in the coordinatewise order including zeros. A record is a pair $(X,T)$ admitting an irredundant realization. Count a record just once even if several minimal vectors are possible. Branch edges are the edges in at least three **different** triangles after including the cap $T$ in the required list. We call a record heavy if it has an irredundant realization with $\max_e a_e\ge3$ and
$$
       s\le n^\delta\qquad\text{or}\qquad
       \text{at most }n^{1/200}\text{ branch edges} .                 \tag{1}
$$
Here $\delta>0$ is a sufficiently small absolute constant. Irredundancy and the tests on a given record are intrinsic: extra faces outside it cannot enter a coordinatewise improvement. We place no bound on $A$ in (1).

**Theorem 1 (the union, not just the largest record).** Given any $B>0$, with probability $1-O_B(n^{-B})$, the following hold simultaneously:

* The union of **all** the present heavy lists has at most $C_B\log n$ faces. There are at most $C_B\log n$ heavy records in total and at most $C_B$ at any given circuit.
* At each of those records the number of irredundant multiplicity vectors and every individual multiplicity are bounded by $C_B$; thus each of their source areas is at most $C_B\log n$, enlarging constants.

This includes all earlier times. More quantitatively let $N_*$ denote the number of present heavy records plus the face count of their union. For all $q\ge1$,
$$
       \Pr(N_*\ge q)\le C_B n^{-1/2} e^{-a_B q}+O_B(n^{-B})           \tag{2}
$$
for some $a_B>0$. For each fixed $D>0$ and $1\le q\le D\log n$ the lower bound is $c_D n^{-1/2}e^{-C_D q}$, even for the number of **different circuits**. The constants may depend on $c$. They are not asserted to be uniformly computable.

There is a conditional version for the actual discrepancy
$$
         D_j=\{T:\text{some filling has }s\le j,\
                              \text{none has }r\le j\},\qquad
         \mathcal E_j=\{D_j\ne\varnothing\}.
$$
Write $\xi=\log(c_*/c)$, and take integer $j\to\infty$ with $\xi j\le L\log n$, for any fixed $L>0$. Every $T\in D_j$ has a heavy record by descent, but the converse would miss outside help, among other things.

**Theorem 2 (conditional tails).** For every fixed $D>0$ there exist $0<a<C<\infty$ such that for all sufficiently large $n$ and $1\le q\le D\log n$,
$$
            a e^{-Cq}\le\Pr(|D_j|\ge q\mid\mathcal E_j)
                                      \le C e^{-aq}.                 \tag{3}
$$
The constants can depend on $L,D,c$. For each $B>0$ the upper bound, with suitable constants, holds at all $q\ge1$ on adding $O_B(n^{-B})$. For all fixed real $t>0$ the conditional moments agree up to $o(1)$ with the moments of the varying reference laws in [All the local multipliers, Theorem 2][M]. Explicitly, use the schemes, weights $W_\sigma$, period $P$, and nonnegative coefficients $a_{\sigma,z}(u,m)$ of [M, (2)–(6)][M], with $z=j\bmod P$. Set
$$
      E=1-(1+v)^{-3},\qquad c^2=v/(1+v)^4,\quad 0<v<1/3 .
$$
For independent $Z_i$ of Borel law $\Pr(Z_i=l)=e^{-El}(El)^{l-1}/l!$, $l\ge1$, put $F_t(m)=\mathbb E(\sum_{i=1}^m Z_i)^t$. Then
$$
 \mathbb E[|D_j|^t\mid\mathcal E_j]
 =\frac{\sum_{\sigma,u,m} W_\sigma e^{-\xi u} a_{\sigma,z}(u,m)F_t(m)/m}
        {\sum_{\sigma,u,m} W_\sigma e^{-\xi u} a_{\sigma,z}(u,m)/m}
       +o(1).                                                      \tag{4}
$$
The untruncated formula (4) will use an additional integrability check, since it includes nonminimizing schemes too.

Neither result is an assertion about all fillings without (1), or an unconditional test of simple connectivity.

## 2. Charges and the equality operation

Here are the inputs, with some details about the uniformity we need. For a list of faces use its incident vertices only, and put
$$
  \mu(X)=v(X)-|X|/2,\qquad \beta(X)=\dim H_2(X;\mathbb F_2).
$$
Restore the cap of a nonbare irredundant record, and normalize by splitting the components of vertex links. For the closed image $Y$ write
$$
           w=v(Y)-v(X),\quad d=2-\mu(Y),\quad b=d-5/2,
                           \qquad \mu(X)=-b-w .
$$
The cap is not a required face. The edges and faces correspond bijectively before and after splitting. At a heavy record $b\ge1/2$ by [F, Theorem 1][F]. Adjacency through edges is connected on $Y$, each edge has degree at least two, and the sum of the degrees of branch edges is at most $54d$ [T, (8)][T]. Pieces cut along branch edges, with their visits separated, are planar by [B, Lemma 3][B]. A bounded $d$ gives finitely many topological schemes retaining the rim maps and the piece of the cap. By the puncture test [A, §2][A], every minimal vector on the full support is one on the marked piece and constant per other piece, given by a minimal meridian count vector. There are only finitely many such vectors per scheme. This explains the multiplicity assertion in Theorem 1 once we have the cuts below.

Charge $p$ per distinct new face. For any prescribed $B'>0$ we can discard all heavy records with
$$
                    K>C_0\log n\quad\text{or}\quad d+w>D_0           \tag{5}
$$
at total charge $O(n^{-B'})$, for sufficiently large fixed $C_0,D_0$. To check the enlarged range (1), in [T, §2, Long records][T] the raw sum for the first alternative at fixed circuit, $s,K$ is at most
$$
        C n^{-1/2}(K+1)^{-5/2}\exp(-\xi K+CKn^{-3/4})
$$
for sufficiently small $\delta$. For the branch alternative the encoding [T, (10)][T] gives, before stratifying by $w$, at most
$$
  n^{5/2-d}C(K+1)u^P
             \big(C(1+K/P)\big)^{CP}\exp(-\xi K),
$$
at prescribed parameters, $u$ the number of branch edges, $1\le P\le54d$ their total degree. Thus $u^P\le n^{.27d}$; half the exponential absorbs the parenthesis to a constant to the power $P$. Summing costs at most fixed further powers of $n$ outside the remaining exponential. These estimates give the size cut, and [T, (9)][T] gives the level cut by geometric suppression. For retained records at fixed $K,d,w$ the total charge is at most
$$
                     C n^{-1/2}(1+K)^C e^{-\xi K}.                   \tag{6}
$$
All powers in these bounds can depend on the fixed cutoffs.

We use also a conditional version with any old face list $Q$ of size $O(\log n)$ and $\beta(Q)=O(1)$. For a retained heavy list put
$$
                    \Delta=\mu(Q\cup X)-\mu(Q).
$$
If $\Delta<0$, the sum of charges of such records is $O(n^{-1/2}(\log n)^C)$, and acquires a factor $\exp(-\xi q/2)$ if at least $q$ faces are new. Also, except at any prescribed inverse-power charge, **only boundedly many vertices of the new part are old**, and only boundedly many edges in $X$ meet both old and new faces. Here “meet” for edges means incidence as a side.

For disjoint face sets use (6); each hit on one of the old names in an injective naming of the actual vertices costs $O((\log n)^2/n)$ including choices of positions. Shared edges with old faces outside $X$ have both ends among the hits. For nonempty shared face set apply the free-circuit encoding [T, (11)–(13)][T], as in [A, (7)][A]. On $Y$ shared faces are red, all others including the cap are white. For $a$ mixed edges and $t$ name hits off the red vertices the bound before summing is
$$
             2^{\beta(Q)}(\log n)^{C(a+t+1)}
                            n^\Delta e^{-\xi |X\setminus Q|},
        \qquad \Delta\le C(D_0+1)-(a+t)/6 .                         \tag{7}
$$
Indeed the size bound in that encoding is now logarithmic, and the white-face exponential counts just the new requirements. The cap is white even if present. Use $\Delta\le-1/2$ and sum geometrically after a fixed cutoff in $a+t$; the part above a larger fixed cutoff has the asserted inverse-power charge. In the normalized link at a vertex incident with both colours there is a transition, so the old names used by the new faces occupy at most $2a+t$ positions apart from repetitions. Edges incident with old faces of $Q$ outside $X$ again use two old names. Importantly the cutoffs on contacts for arbitrary inverse-power error depend on $D_0,B'$ but **not** on the fixed bound on $\beta(Q)$; the latter appears only as a constant multiplier.

### The zero increment

A shell on a triangular circuit is a simple triangulated triangle with $i\ge1$ fresh interior vertices and one of its $2i+1$ faces omitted. The omitted face is the terminal triangle. Keep its edges, including any that already belonged to the initial rim. Its $2i$ required faces all use fresh names. We recall from [N, §5][N] that it decomposes into a path of **elementary** shells, with no intervening triangle separating the two ends. Here separation asks for a proper intermediate triangular subdisc containing the terminal face; shared rim edges or vertices do not prevent separation. One may also see nesting by the Jordan theorem since two different three-cycles can meet only at a vertex or along a single edge.

**Lemma 3.** Suppose a heavy record introduces at least one new face over $Q$. Either $\Delta<0$, or $\Delta=0$ and the new faces form a shell with fresh interior over a triangular circuit of $Q$. In the latter case there is a heavy record supported on $I=X\cap Q$ at that initial circuit, with the same repeated multiplicities. Adding any fresh shell over a heavy record in place of its cap gives another heavy record with that terminal circuit.

**Proof.** If $I$ is empty use $\mu(X)\le-1/2$. Otherwise lift $I$ to $\widehat I$ in $Y$. By [F, §2, attachment fact][F],
$$
           \mu(Y)-\mu(\widehat I)\le-1/2.
$$
Equality requires the complementary triangles to form an ordinary disc with fresh interior meeting $\widehat I$ exactly in a simple triangular rim. Passing to $\Delta$ adds $1/2$ for deleting the cap, minus any name loss on the complementary vertices, including hits on old names. At zero there are no such losses. The rim names are distinct by nondegeneracy of its edges. They are old, and the disc contains the cap, giving the asserted shell.

For the remaining claims we detail a useful erasing operation. In a triangular disc minus the interior of a single face, one may retract onto the outer rim fixing it, by first viewing the puncture as an interior point of the removed face. More precisely restrict the radial retraction of the punctured disc, in disc coordinates putting the point at its centre. The terminal circuit goes to the rim once, up to free homotopy and reversal. Consequently any filling at the terminal on this list gives a filling at the initial rim using at most the counts on $I$. Indeed the added faces go into the edge graph, and the graph convention of [A, §2][A] turns the resulting relator expression into a disc with those individual bounds. Conversely a filling at the initial rim can be combined with one copy of each shell face to give a filling at the terminal, by the same convention.

The shell faces of the irredundant record have count one by propagation from the cap across degree-two edges inside the disc. Thus erasure gives precisely the counts on $I$, which are irredundant there, since any strict saving would carry back. In particular the initial rim is not a face of $I$ since there is a third use. In the insertion direction every filling on the enlarged list at the terminal uses every inserted face at least once: modulo two its chain, restricted to the shell, has the same coefficients as the whole shell by propagation across internal edges after restoring the terminal. Equivalently any binary two-cycle on the enlarged list vanishes on the new faces: extend by zero to the missing triangle and propagate across the disc. Retraction now proves irredundancy and preservation of repeated counts. In the capped images the operation changes no branch count. This proves the lemma. $\square$

## 3. Exploring by tests of entire sets

We first work in the independent model. The following is a mathematical exposure, **not** an effective algorithm for recognizing records. Keep the union $Q$ of all sets certified present. Test a proposed addition by asking only whether its entire list of new faces is present. On failure, do not disclose the reason. Use deterministic tie rules throughout. At any history of positive probability, conditional on that history, the unforced faces have the original product law conditioned on a decreasing event: past successes simply forced $Q$, and all failure conditions are decreasing on what remains. Thus each further test of $l$ fresh faces succeeds with probability at most $p^l$. This is the elementary increasing/decreasing correlation inequality for a product measure, obtained by conditioning one coordinate at a time (the covariance on a two-point space has the required sign). This argument would not work by assigning unconditional probabilities after exposing parts of failed tests.

Start at $Q=\varnothing$.

1. Scan the retained heavy records with $\Delta<0$ until the first success, adding it as a **seed**. If none succeeds, stop.
2. Start a queue of **all triangular circuits** in the edge graph of $Q$. For each queued circuit, order its names and try all elementary shells on it with interior names fresh over the current $Q$. Upon each success add the requirements and enqueue its terminal circuit. Recheck freshness at the moment of testing, so a single parent may gain several children but their new names are disjoint. After the queue empties, return to step 1.

An accepted shell adds new vertices and faces, and an accepted seed adds new faces. The exploration is finite. Each visit to step 2 will be called a stage; different stages may test the same old roots. Any shell still fresh over the final list was fresh whenever its root was processed.

**Lemma 4.** On completion, all retained heavy records are supported on $Q$.

**Proof.** Suppose some such $X$ is not. It could not have negative increment. By Lemma 3 its new part is a shell with fresh interior, and the initial circuit has a heavy record on the final $Q$. It therefore suffices to know that this initial circuit was queued in the last stage. Indeed the first elementary step of the shell would have been tried successfully; its fresh interior could not then remain fresh.

Any circuit already in the graph at the start of the stage was queued. A newly created circuit is contained in the shell creating it, including its three rim edges: at creation it contains a new vertex and all edges between old vertices in that shell were already present. Except for the new terminal, it bounds a triangular subdisc consisting solely of that shell's required faces. This uses elementarity. Every binary two-cycle on the final $Q$ vanishes on all faces added in that stage, by the cycle restriction property in the proof of Lemma 3, applied backwards. Thus every filling there of this other circuit must contain all faces of the subdisc: take the binary difference with the subdisc. The subdisc fills without repeats, ruling out a heavy record. This proves the claim. The case with no seed is immediate. $\square$

### A controlled number of seeds

For each fixed $B'$ the exploration, except with probability $O(n^{-B'})$, uses a bounded number of seeds with bounded contacts, and $O(\log n)$ faces. We give quantitative details to retain the exponential in (2).

Choose the cuts (5) and the contact cutoff of §2 with error exponent larger than $B'+2$. Stop for the estimates if there would be $J$ seed successes, where $J>2B'+6$ is fixed, or a contact violation, or a size overrun as specified below. Before a stop the binary dimension stays bounded. An elementary shell does not increase it. At a seed, write $V=X\setminus Q$ for just its new part. Away from boundedly many edges its faces are paired as at ordinary edges of the capped record. Indeed one need exclude only branch edges, cap edges, shared edges of the new and old parts, and edges meeting faces already in $Q$. Each such edge has bounded degree within $V$. Adjacency of all cap-restored faces was connected. Hence $V$ has only boundedly many components after cutting at these edges: each component either is the whole record or has a side at a cut. Coefficients of a cycle on $Q\cup V$ propagate through each component, so the increment of binary dimension is bounded. This argument does not bound the number of shells by a constant.

We also record a sparsity fact. Each seed contributes a graph with $O(t)$ edges on every $t$-element set of vertices, uniformly in its size. Lift to the normalization and the planar pieces; only $O(1)$ extra positions arise from the bounded $w$ and the bounded boundary length. Use the planar simple edge bound, counting all boundary copies separately. In a shell stage each shell contributes at most $3t'$ new induced edges if $t'$ of its new vertices are in the set: include its three old rim vertices in a planar graph and subtract their three edges. The fresh sets are disjoint. Thus the graph of $Q$ at any stage has bounded degeneracy: remove successively a vertex of bounded current degree using the induced edge bound. In particular its number of triangles is at most a fixed constant times its number of vertices, by counting at the first vertex removed.

### Control of a stage

Let $e_i$ count the ordered elementary shell shapes with $i$ interior vertices, without names. By [N, §5][N],
$$
                   \sum_{i\ge1}e_i c^{2i}=E<37/64,                  \tag{8}
$$
and the series still converges at a slightly larger $c$. In processing one parent, let $N$ be the number of children and $I$ their total interior size. For $a,t\ge0$ small the conditional moment bound is
$$
  \mathbb E\big[\exp(a(N-1)+t I)\mid\text{past}\big]
       \le\exp\left(-a+\sum_{i\ge1} e_i c^{2i}(e^{a+ti}-1)\right).
                                                                    \tag{9}
$$
Use the single-test bound sequentially, allowing $n^i$ placements per shape (the ordered rim fixes a disc), with skipped tests counted as failures, and use $1+x\le e^x$. The right side is less than one for a small fixed $a>0$ and then a small $t>0$ by (8). If the initial queue size is $P$, the exponential of $a$ times the remaining queue length plus $t$ times all sizes added is a nonnegative supermartingale at parent completions. Thus the chance of adding total interior size at least $u$ is at most $\exp(aP-tu)$. One can stop at the first crossing or at extinction. Each added unit costs two faces.

Fix $1\le q\le\lceil\log n\rceil$. Stop the estimates if a seed introduces at least $q$ faces. Within the first $J$ scans this costs at most
$$
                 C n^{-1/2} e^{-\eta q}                             \tag{10}
$$
for some $\eta>0$: use (6) at the first scan and the tilted bound of §2 subsequently, the latter multiplied by the probability $O(n^{-1/2})$ of reaching a later scan. The extra half power absorbs its logarithms. The first scan has that same $O(n^{-1/2})$ chance of any success. Choose inductively fixed stage bounds $M_i q$ for the number of new faces in stage $i$, $1\le i<J$. Given all earlier bounds, $P\le C_i q$ by sparsity, so (9) gives stage overrun probability at most $e^{-q}$ conditionally, on taking $M_i$ sufficiently large. Multiply again by the chance of a first success. These deterministic bounds keep $Q$ of logarithmic size throughout the scans. To avoid any dependence of contact cutoffs on the $M_i$, note that a fixed multiple of $\log n$ in the encoding (7) changes constants but not the slope of its negative power in $a+t$.

Contact failure now costs $O(n^{-B'})$ in all scans together. The probability of reaching $J$ successes before any other stop is at most $(n^{-1/2}(\log n)^C)^J=O(n^{-B'})$, by iterating the conditional scan bound. The estimates for a scan sum single-test probabilities given the preceding history, which may include unsuccessful attempts at these very records. We conclude that except at cost (10) plus $O(n^{-B'})$ the construction has fewer than $J$ seeds, bounded contacts and size at most $Cq$.

For the stated power-error version at logarithmic size, one can instead use cut $A\log n$ on each seed increment with $A$ sufficiently large, and at each stage take $M_i\log n$ with $tM_i/2>aC_i+B'+2$ in (9). This gives total error $O(n^{-B'})$. The same argument for (10) works throughout $1\le q\le A\log n$ for any fixed $A$. Together these bounds give an exponential tail up to an arbitrary inverse-power remainder.

## 4. Erasing the unused branches

Counting just faces would leave exponentially many potential sublists. Here is the stronger fact used to count the records.

**Lemma 5.** In a completed construction with boundedly many seeds, bounded cut parameters and bounded contacts, for each given circuit there are only boundedly many different irredundant supports on $Q$.

**Proof.** Fix the three names of the circuit. Process the stages in reverse. Within a stage take the forest with roots the initial queued circuits, edges the accepted shells, and children attached at the terminals. Each new vertex was introduced in a unique shell. At the time of processing the stage, protect the following names from this stage:

* the specified circuit names;
* all names used in the **new part** of any later seed;
* names in initial rims of the retained paths in later stages.

In the second rule, among vertices already present before a later seed, only boundedly many occur in its new part, by the contact test. Retain just the shells introducing protected names, and all their ancestors. Thus if there are $l$ protected names in a stage, at most $l$ initial roots and $l$ endpoints of ancestor paths are needed. This gives bounded numbers by reverse induction, since each retained root adds only three names to the earlier tests. No bound is imposed on the individual path lengths.

All other shells can be erased in reverse order, retaining the new parts of the seeds. Indeed a discarded shell has no surviving face outside itself using any of its introduced vertices. Later-stage initial rims, later seeds and the prescribed circuit were accounted for, and within its stage freshness and ancestry give the assertion. The retraction of Lemma 3 therefore fixes the prescribed circuit and carries any filling on the list to one using no erased faces and no greater counts elsewhere. Irredundancy rules out use of an erased face. The pruning is determined by the circuit and the history, not by which support is to be counted.

Split the retained paths at forks. Each remaining chain is a single disc with one triangle omitted, by inserting successive discs in the marked triangles. Its only exceptional edges (degree different from two in the chain) are among its initial and terminal edges, and all degrees are bounded. Its number of face adjacency components is bounded, by restoring the single face. When this chain is added to the pruned list in stage order, ancestors first, it meets the old graph only on the starting rim. The same bounded-component and bounded-exception assertions for new seed parts were proved in §3, and they meet the earlier list only on boundedly many vertices. There are boundedly many chains and new seed parts. Consequently the entire pruned list has boundedly many exceptional edges of bounded degrees and boundedly many face components, including after cutting at those edges and the three specified circuit edges.

For every other edge of degree two, either both its incident faces or neither must belong to an irredundant support at the specified circuit: after restoration of the cap every used edge has at least two different incident faces. The bare record can be counted separately. Thus each support is a union of some of the boundedly many remaining components. This proves the lemma. $\square$

By sparsity only $O(|Q|)$ circuits can occur. Lemmas 4–5, (5), (10) and the logarithmic version following (10) now imply the upper bounds of Theorem 1 for independent sampling. For (2) just rescale $q$ by the fixed size and circuit constants, using (6) also for bounded $q$, and apply the logarithmic power-error version beyond the chosen range. These conclusions pass to uniform sampling: the numbers in question increase with the set of available faces, and the independent model at any slightly larger fixed $c<c_*$ contains the required uniform sample except with exponentially small probability, by coupling in random order and the binomial tail bound. The multiplicity assertion follows from the intrinsic cutoff argument of §2. We prove the lower bounds in §7.

## 5. Two bounds on moving the hole

We recall notation of [M, §§1–2][M]. A record at $T$ is positive at budget $j$ if some irredundant realization has $s\le j$, but no filling on that list has $r\le j$. It is normal if $w=0$. A primitive list $C$ has $\mu(I)>\mu(C)$ for every proper nonempty face subset. On a primitive list count as holes all marks giving normal positive records; their number is $m_j(C)$. At each such mark the associated scheme has a matrix $B_\sigma$ with columns for its unmarked pieces, obtained by subtracting one from each minimal count vector and taking positive parts. Write $f_i$ for their sizes and $f_0$ for the marked size including the cap. The exact formulas are
$$
          r_{\min}=\min(B_\sigma f),\qquad
          \theta=\max_{\alpha\ge0,\ \sum\alpha_i=1}
                                \min(B_\sigma\alpha),              \tag{11}
$$
where $\min$ takes the smallest entry. In particular $K>j/\theta$. We may include the marked column of zeros and use $f_0-1$ as its size without changing the formulas. Here $K=|C|$.

**Lemma 6 (length of a moving family).** At fixed $b=-\mu(C)$, for each fixed efficiency $\theta>0$ the number of holes with that efficiency is at most
$$
                       C_b(1+K-j/\theta).                          \tag{12}
$$
In particular taking the largest efficiency among the holes gives this bound for their total number, with a changed constant.

**Proof.** Fix a reference hole. In its capped image let $J$ consist of the branch graph, the sides of the cap, and **all** edges between vertices of this union. Both the edge count and the sum of degrees on $J$ are bounded in terms of $b$. Cut along these edges and separate visits at their endpoints; discard the reference cap which is now separate. The pieces are planar since these are further cuts of the planar pieces. All have boundary, with bounded total length. Every vertex on $J$ has only boundary visits after the cut by the connected original link. All other vertices have a single occurrence.

Candidates supported entirely on the vertices of $J$ are bounded in number. For every other hole its edges off $J$ give, in one cut piece, one of the following:
* an interior three-cycle;
* a path of length three between boundary visits to one vertex name (possibly the same visit);
* a path of length two between visits to distinct boundary names, with the remaining side on $J$.

This uses the inclusion of every edge on the indicated vertex set. The path interior in the last two cases misses the boundary. The two local sides of this path or cycle must lie in different ordinary pieces after restoring the candidate cap. Indeed each of its off-$J$ edges then has degree three. The coefficients on the two sides in a binary cycle obtained by capping a filling must sum to one, and they propagate unchanged through ordinary adjacency. Thus the cut within its original planar piece separates. The two new sides are connected separately along the path, since its internal vertices are off $J$.

We explain the ordering of these cuts. Group by the piece, the kind of path and the specified end visits, and distinguish a side. For an interior cycle fix the partition of the rims and designate one nonempty part. Neither part is empty since an empty side would give an ordinary disc filling. For a loop at a single visit, designate its side away from that boundary rim and fix the rims there; again that side contains a rim. For distinct visits the endpoints must be on one rim by separation in a planar surface. Choose the side along a fixed one of its two boundary intervals and specify the other rims on that side. These choices give only boundedly many classes.

Within a class the designated face sets are strictly nested for distinct holes. To check this, cap the unused boundary components by discs keeping a point in each. Interior triangles cannot cross: they are disjoint, meet at a vertex or share an edge, and the remainder of either after a contact is connected. The same argument applies to loops at one visit. With the fixed nonempty side data, disjoint designated interiors are impossible. For paths with distinct prescribed endpoints the interiors are disjoint or they share an initial or final segment: two different triangular circuits sharing another name at a path interior share its edge to an endpoint. In the cut surface an off-$J$ edge has only one copy, so it attaches at the same visit. The arcs from one endpoint to the other, using the same boundary interval, are therefore ordered by inclusion of the side along that interval. In all cases a proper intervening region contains a face. This proves the nesting statement also when end visits carry the same original name.

Refine each class by the resulting scheme with numbered pieces, the assignment of all unchanged cut pieces to it, and the two distinct piece indices receiving the two sides of the cut just made. There are still only boundedly many choices. Indeed all remaining cuts and possible joins are on $J$; adjacency and each uncut region are understood through face edges. For one refined class the size vector is thus affine in the number $l$ of faces on the designated side: one coordinate increases by $l$, another decreases by $l$. All other coordinates are constant.

Each minimal count vector, including ones with zeros, is realized at exactly those counts on every face of the corresponding pieces, with one on the marked piece. This follows by the upper-bound construction in [A, §2][A]: a strict saving on an unmarked face would improve the vector by puncturing there, and parity protects the marked piece. At the degree-three edge on the cut, the two varying counts have opposite parity. Hence a row in (11) constant as a function of $l$ must have **both** varying coefficients zero, since positive equal coefficients would mean equal counts.

Put $u=K-j/\theta>0$ and let $M$ bound all the matrix coefficients at this intercept. If two successful values of $l$ differ by $D$, then at their midpoint every nonconstant row is greater than $j+D/2$, by integer slope. If $D\ge 2(M+\theta)u$ and $D\ge u$, this is impossible. Indeed if there are no constant rows we already exceed $\theta K$. Otherwise the two varying coordinates have sum at least $D$, and the remaining coordinates have positive sum since the constant rows exceed $j$. Transfer mass $u$ from the two to the remaining coordinates proportionally to the latter. Each constant row is now greater than $\theta K$, because the original remaining mass was at most $K-u=j/\theta$. The other rows lose at most $Mu$, so they too exceed $\theta K$, contrary to (11). This also handles the marked zero column. The case $j=0$ just uses the bounded number of classes and $0\le l\le K$. The integer spacing of $l$ proves (12). $\square$

### An exponential bound even for suboptimal schemes

The efficiency of another mark could be larger than that of the representative being counted. The next argument treats all such marks at once. For a scheme use the exponents $\gamma_\sigma,\ell_\sigma$ of [M, (9)][M]. Set
$$
                  P_\sigma(j)=j^{\gamma_\sigma}(1+\log j)^{\ell_\sigma}.
$$

**Lemma 7.** Fix finitely many intercepts and $c<c_*$. There is an $\eta>0$ such that, for each scheme there with $\theta\ge3$,
$$
   \sum_{[C,T]}
      \frac{ c^K e^{\eta m_j(C)}}{|\operatorname{Aut}(C,T)|}
             \le C' e^{-\xi j/\theta} P_\sigma(j),                  \tag{13}
$$
summing its primitive normal positive records up to isomorphism. For $0<\theta<3$ one can use a fixed polynomial in $j$ in place of $P_\sigma(j)$. In particular for every scheme and residue in (4),
$$
          \sum_{u,m} e^{-\xi u+\eta m}a_{\sigma,z}(u,m)<\infty .     \tag{14}
$$

**Proof.** Use [M, (16)][M], which encodes each unmarked planar piece as a sphere with one uniform directed edge per rim. More explicitly, subdivide each boundary edge once and cone each doubled rim. With the bounded template fixed, the resulting simple sphere is taken with inverse-automorphism weight, random orientation, and independent uniform directed edges, one from each intended cone centre to its specified start vertex. Keep only successful inverse constructions. In upper bounds we always use the **unrestricted** law before success. The size changes by a bounded constant.

The graph of the list has at most $C t$ induced edges on any $t$ vertices by the sparsity argument of §3. Consequently the number of triangles incident with one vertex is at most a constant times its degree. All candidates touching the branch graph, or lying in the marked piece, contribute at most a constant times $1+f_0$ plus a constant times the sum of degrees at the unmarked rim visits. Those degrees are bounded by the corresponding sphere degrees plus bounded subdivision corrections. Each prescribed position on a marked cone link is found by making a fixed cyclic shift among the directed edges from the same tail. This permutes directed edges. Its head therefore has the degree law of a uniform edge end. By [Angel–Schramm, Lemma 4.1][AS] this degree has a uniform exponential tail on finite type III spheres. There are only boundedly many positions.

A remaining candidate is a triangle in an unmarked sphere separating two sites. Indeed it misses the rim vertices and survives unchanged. A side with no site would supply an ordinary filling: each changed triangle of the subdivision or capping connects to a cone without crossing the cycle, because that cycle has no rim vertices. Use as representative site the left face of the directed edge. For each pair these two faces are independent uniform faces conditional on the oriented sphere. We need the number of triangles separating their interiors.

Delete the first face, rooted by its directed edge. Given distinct faces, this gives a uniform triangulation of the ordered triangle with $i$ interior vertices and one marked face, of which there are $(2i+1)t_i$, where
$$
                         t_i=\frac{6(4i+1)!}{i!(3i+3)!}.
$$
The separating triangles are the interfaces between the elementary shells of this marked disc, allowing also its two ends. For $i\ge1$ the chance of a path of length $l$ is
$$
   \frac{[z^i](\sum_{a\ge1} e_a c_*^{2a} z^a)^l}
        {(2i+1)t_i c_*^{2i}}
                 \le C l^{5/2}(37/64)^{l-1}.                       \tag{15}
$$
One part has size at least $i/l$. Specify its position, bound its weight by $C(i/l)^{-3/2}$ since $e_a\le(2a+1)t_a$, and sum the other parts by (8) at criticality. The denominator is comparable to $i^{-3/2}$ by Stirling. This argument does not require the two faces to have disjoint vertices. Equal faces give no separators. Thus a finite sum of quantities with uniform exponential tails bounds all marks except the deterministic $O(1+f_0)$ contribution.

It follows that adding the exponential weight in (13) costs at most $C\exp(C\eta f_0)$ in the fixed-size upper bound of [B, (6)][B], for sufficiently small $\eta$. Indeed multiply the unrestricted spherical masses by the corresponding expected weight, using Hölder or a union bound, not a conditional expectation given successful gluing. For the marked piece use its original bound, including its factor $f_0$. Take $C\eta<\xi/2$. Sum the first-piece size with this remaining exponential decay. The other sizes satisfy $B_\sigma f>j{\bf1}$, so [B, Lemma 5][B] gives (13). For $\theta<3$ the coarse polynomial bound follows already by summing from $\sum f_i>j/\theta$ against the exponential. Finally take the termwise lower limit in (13) along the residue after dividing by $e^{-\xi j/\theta}P_\sigma(j)$; [M, (5)][M] gives (14). $\square$

### A scheme with arbitrarily many holes

The parameter $m$ in (14) cannot in general be put in a fixed finite set. Use disjoint triangular loops $x,z,y$, annuli $x$ to $z$ and $z$ to $y$, a disc attached by $x^3$ and one by $y^5$. Use ordinary triangulations with private collars as in [A, §3][A], so there are no extra identifications. For example an attached power disc uses a private inner polygon of the same length as the power word, a triangulated band to that word and a cone on the private polygon. Mark the singleton cap $z$. The capped image has connected links: the passages at an end loop all connect its two adjacent directions, as do the annuli. The edge degrees along the three loops are $4,3,6$, respectively. The closed Euler characteristic is three, so $b=7$.

Write $f_x,f_y$ for the end sizes and $f_L,f_R$ for the annular sizes. Signed counts of any filling (read on coherently oriented individual pieces) require
$$
                   3a+5b'=1,\qquad a=2+5t,\quad b'=-1-3t
$$
for the two end degrees after sign choices, and annular degrees of magnitudes $3|a|,5|b'|$. These are just the boundary equations along the three loops. The simultaneous least absolute counts $2,1,6,5$ are attained: read $z$ as $z^6z^{-5}$ and transport each turn through its own annulus to the corresponding end, then fill by the indicated power discs. The graph convention and lower bounds give exact counts. Thus
$$
                    r_{\min}=f_x+5f_L+4f_R,\qquad\theta=5.
$$
In particular the list is irredundant at those counts. It is primitive since the complementary disc at equality in [M, Lemma 3][M] would be confined to the singleton cap piece. The sole optimal coordinate is the left annulus, giving $\gamma_\sigma=-3/2,\ \ell_\sigma=0$ by [M, (9)][M].

Fix both ends. For the right annulus use $m$ successive triangular prism bands of six faces each. Take $f_L$ the first available sufficiently large even size strictly above $j/5$. The construction of [B, Lemma 4][B] on this one annulus gives mass at least $c_1 c_*^{-f_L} f_L^{-3/2}$, with $f_L-j/5=O(1)$; use the two prescribed face slots and fixed collars, fixing all the other pieces. For fixed $m$, $K\le j$ eventually. Recapping at any of the $m$ successive triangles starting at $z$ but stopping before $y$ merely shifts bands from right to left, so $r_{\min}$ does not decrease. All these holes are normal and positive. In particular on every residue there is positive mass in (14) at hole counts at least $m$ and overshoots at most $C(m+1)$, by [M, (5)][M] and (12) applied with this same efficiency (or the convergence without escape in [M]). This concerns a scheme, not necessarily a term on the lower envelope.

## 6. Exponential control given a discrepancy

Continue with $S_n=\sum_{\sigma\in\mathcal D_L}W_\sigma$ as in [M, (2)][M]. In both models
$$
      \Pr(\mathcal E_j)\asymp S_n,\qquad
      \mathbb E\#\{\text{positive records}\}\asymp S_n               \tag{16}
$$
by [M, (3), (18)][M]. In particular $n^{-1/2-L/3}j^{-5/2}\ll S_n\le n^{-1/2}(\log n)^{O(1)}$, by the first line with efficiency three and the finite list. Increase the fixed cuts (5) to have error smaller than $S_n/n$, and to include all intercepts through $1/2+L/3$. We use only the cuts and **not** a cut on efficiencies. Except with probability $O(S_n n^{-\epsilon})$ for some fixed $\epsilon>0$ all present positive records are retained and normal. Indeed the identification loss $n^{-w}$ for $w>0$ in [A, (6)][A] gives this after summing from $K>j/\theta$ on each normalized scheme. Its line $b+x_n/\theta$, $x_n=\xi j/\log n$, is at least the rate $R(x_n)$, even for $\theta<3$ by comparison to the first line. A fixed logarithmic power is harmless.

### No collision at this accuracy

Outside another event of probability $O(S_n n^{-\epsilon})$, at most one primitive list with a hole occurs under the cuts. Indeed order two different lists $C,C'$ by $\mu(C)\ge\mu(C')$. A nonempty intersection of required face sets is either proper in $C'$, giving $\mu(C\cup C')-\mu(C)\le-1/2$ by primitivity, or $C'\subsetneq C$, impossible by the order and primitivity of $C$. Apply (7) after forcing the first list; for disjoint sets use the product bound and (16). Here and below each retained list has bounded binary dimension by ordinary edge propagation after extending by zero on the cap. The conditional probability of additional requirements given any forced faces is at most $p$ to their number also in uniform sampling, by sampling without replacement.

For a single such $C$, the positive normal records consist of paths of elementary shells from its holes [M, Lemma 3][M], including the zero paths. Say paths are separated if after identifying identical prefixes from a common start all their introduced names are fresh across the forest. We claim **all** present paths under consideration are separated to the same power accuracy, with no constant cutoff on the number of holes or the path sizes.

Indeed take two paths truncated by (5), with supports $X,X'$ both containing $C$. Start with $X$ and add the second path after its common prefix, if any. On each shell, a proper nonempty selection of $l$ required faces uses at least $(l+1)/2$ vertices off its initial rim [N, (14)][N]. Applying this to already present faces, the increment of $\mu$ is nonpositive, strictly negative for a partial overlap or a name clash alone. A first failure of separation cannot be a wholly old shell. Here is the binary argument of [M, §7][M]. Its path through this shell selects from the separated forest built so far, relative to $C$, exactly twice as many faces as names outside $C$. The selection bound on each old shell and the disjoint sets of introduced names force selection of whole shells. Their binary boundary is the sum of the initial and terminal triangles. The latest selected shell has two fresh terminal edges, so its terminal is the proposed terminal. Subtract its old path modulo two. No selected shell can remain, since again the latest would have fresh edges in the boundary whereas the two starting triangles are on $C$. Thus the starts agree and the paths coincide, by restoring the terminal and the unique elementary decomposition. This was not a new child.

Consequently nonseparation implies $\mu(X\cup X')-\mu(X)\le-1/2$. Now use (7) for the **entire** second record given the first, and (16), to get the asserted exceptional probability. Pairwise separation suffices. Call the event with all these conclusions good.

### Counting without conditioning on success

On the good event with $\mathcal E_j$ the actual number of discrepancies is at most the number of paths just described. Outside help can only lower this bound. Fix a named primitive $C$ in the cuts with $m=m_j(C)>0$, and force only its presence. For any integer $l\ge1$, the expected $l$-th power of the number of present paths from it, restricted to the good event, is at most
$$
                            \mathbb E(Z_1+\dots+Z_m)^l.               \tag{17}
$$
To see this count ordered $l$-tuples with repetition, keeping the separation constraint and dropping all other restrictions. Their distinct edges after identifying prefixes are shells; each shape with $i$ interior vertices has at most $n^i$ placements and costs $p^{2i}$. Distinct edges have disjoint requirements. These products $c^{2i}$ per edge are exactly the reference weights for independently generating Poisson numbers of children of each shape of means $c^{2i}$. Indeed index the children used in the tuple by order of first visit and use a falling factorial for each group of equal shapes. No factor for unused children is required. This branching process has offspring mean (8) and total population law as in (4) [M, (7)][M]. The same upper bound for $l=0$ is trivial.

Let $g(\lambda)=\mathbb E e^{\lambda Z_1}$, finite in a neighbourhood of zero by Stirling, with $g(0)=1$. Sum (17) with the nonnegative Taylor coefficients at small $\lambda>0$ and then sum over roots:
$$
 \mathbb E[e^{\lambda |D_j|};\ \text{good},\mathcal E_j]
 \le\sum_C\Pr(C\text{ present})g(\lambda)^{m_j(C)}=O(S_n).           \tag{18}
$$
For the last estimate overcount each list by all its marks, charge $n^{-b}c^K$ divided by the marked automorphism order, and use (13) with $\log g(\lambda)<\eta$. Intercepts above the scheme list lose a fixed power of $n$; efficiencies below three lose $e^{-\Omega(j)}$ compared to the first line up to fixed powers of $j$. Thus the estimate holds even for slowly growing $j$.

Dividing by (16) gives an upper tail $C e^{-\lambda q}+O(n^{-\epsilon})$. For $q\le D\log n$ absorb the last term by lowering the exponent. For larger $q$ use Theorem 1 with a large enough power relative to (16), first increasing $D$ if necessary. This gives both asserted upper bounds. The actual conditional variables are uniformly integrable to every fixed power by taking the error exponent arbitrarily large and using $|D_j|\le n^3$. The reference laws also have a uniform exponential moment by (14), the same $g$ argument, and positivity of their normalizers on finitely many progressions relative to $S_n$. Now [M, Theorem 2][M] and truncation prove (4).

## 7. Planting a chain

Take integral $1\le q\le D\log n$. For Theorem 2 take the named distinct primitive lists of (18), choosing just one hole per list deterministically. Their expected count is $r_n\asymp S_n$ by [M, (19)][M]. For Theorem 1 use just one fixed marked type up to renaming, again one hole per list, with $r_n\asymp n^{-1/2}$. For instance attach a disc by a third power on a triangle (private collar as in §5) and fill that triangle by one face. Omit a face inside the attached disc. The missing face requires the remaining disc faces once and the closing face three times, by the integral boundary equations and the word itself. This is normal and positive at budget one; use its primitive start from [M, Lemma 3][M].

Order the chosen hole $u,v,x_0$ and plant $q-1$ successive shells with distinct new names $x_i$, requiring
$$
                  ux_{i-1}x_i,\quad vx_{i-1}x_i .
$$
They move the hole to $uvx_i$. On the combined list $W$ every one of the $q$ circuits has the same budget discrepancy: later shells retract, and the earlier ones preserve the two tests by Lemma 3. The binary dimension and maximum face degree of an edge stay bounded; in particular no new face uses $uv$.

Count these named placements by $Y$. Uniformly in the indicated range, by sampling distinct names and faces,
$$
           \lambda_n=\mathbb E Y\sim r_n c^{2(q-1)},\qquad
                      \mathbb E Y^2\le C^q\lambda_n .                \tag{19}
$$
For the second inequality order roots by $\mu(C)\ge\mu(C')$ and force the first placement. The conditional sum for possible second roots is bounded. Disjointness from $W$ costs at most $r_n$, and proper nonempty intersection in $C'$ gives the strict loss in (7). If $C'\subseteq W$, then $\mu(C')\le\mu(W)$, so [M, Lemma 3][M] on the last path forces equality and $C\subseteq C'$, hence $C'=C$. Given $W,C'$, each further step of the second chain costs at most a constant: at most boundedly many choices have a face already in $W\cup C'$ by the edge degree bound; the others cost at most $np^2$ together. No faces repeat within the second chain. This proves (19) and by Cauchy–Schwarz gives the lower bound in Theorem 1.

For Theorem 2 exclude placements having a retained outside filling of excess at most $j$ at any of the $q$ circuits. After descent this competitor needs a new face. By [A, (7)][A] with circuit fixed, the conditional charge given the placement is $O(qn^{-1/2}(\log n)^C)=o(1)$, including bare competitors. Thus the remaining count has mean asymptotic to $\lambda_n$ and still satisfies the second-moment bound. Its nonemptiness has probability at least $r_n e^{-C'q}$. Subtract the arbitrary inverse-power error for unretained competitors [A, §4][A], choosing their cuts separately after (19), so its constants are unaffected. Divide by (16) to conclude (3). $\square$

[A]: a-noncomputable-rate-function.md
[AS]: https://arxiv.org/pdf/math/0207153
[B]: the-powers-beside-the-rate.md
[F]: when-a-third-use-is-forced.md
[M]: all-the-local-multipliers.md
[N]: the-first-negative-level-law.md
[T]: a-third-brownian-family-and-all-mean-coefficients.md
