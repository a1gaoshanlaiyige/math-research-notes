# A fixed reuse budget and a sharp precision test
## An explicit approximant and its noncomputable starting points

*Research note · 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 只允许固定数量的面被重用，别的面各用一次，仍然能把停机问题放进一份随机复形的精确概率序列。难处只出在要求的精度足够高时。一个完全明确的有限算法，在充分大时能达到任意固定的逆幂精度，算法甚至不读这个幂次。但让它从哪一项开始一直达标？这个最小起点最终大于每一个可计算函数。以下只讨论有限尺寸的概率，不是关于极限速率的新断言。

## 1. What the precision oracle supplies

Fix
$$
        m=1,2,\ldots,\qquad n=4^m,\quad N=\binom n3,\quad
        p=2^{-m-2}=\frac1{4\sqrt n}.
$$
On $[n]$ take all edges. In model I include each of the $N$ unordered triples as a face independently with probability $p$; in model II include a uniformly random set of $\lfloor Np\rfloor$ faces. A filling of a triangular circuit is a simplicial triangulated disc on that boundary, with vertex names in $[n]$, mapping every face nondegenerately to a present triple. Names and images may repeat. For face counts $a_e$ let
$$
      A=\sum a_e,\qquad s=\#\{e:a_e\ge2\},\qquad
      r=\sum (a_e-1)_+ .
$$
At budget $j$ the event $\mathcal E$ is that **some** triangular circuit has a filling with $s\le j$ but has **no** filling with $r\le j$. We use the following extension of [A noncomputable rate function, Proposition 3][A].

**Theorem 1.** There exists an absolute integer $J$ such that the following holds for each model and each fixed integer $j\ge J$. More generally the budget may be any fixed computable sequence $j=j(m)=O(m)$ with $j(m)\ge J$ eventually. Write $P_m=\Pr(\mathcal E)$. Let $\varepsilon_m$ be any given computable sequence of nonnegative rationals. A name at this precision gives on input $m$ a rational $a_m$ satisfying $|a_m-P_m|\le\varepsilon_m$.

1. If $\varepsilon_m\ge n^{-B}$ eventually for some fixed integer $B>0$, there is a computable name.
2. Otherwise **every** such name computes the halting problem, and one can produce a name with a halting oracle. In particular the exact rational sequence has precisely the halting degree.

The alternative in 2 is that for every $B$ there are arbitrarily large $m$ with $\varepsilon_m<n^{-B}$. We require neither monotonicity nor a specified subsequence. In 1 existence is nonuniform; no inference about an algorithm recognizing which case holds is intended.

Here is one algorithm for **all** fixed powers asymptotically. Replace only the first test, $s\le j$, by the same test with $A\le n$ as well. Keep the second test as stated. Compute the resulting probability $\widehat P_m$ exactly by finite enumeration. Indeed $r\le j$ implies $A\le N+j$. Testing a bounded area is finite by enumerating labelled triangulated discs: their vertex counts are bounded, and one can check the surface, boundary, connectedness and Euler characteristic. No running-time restriction is imposed.

**Theorem 2.** For every $B=1,2,\ldots$ the integer
$$
 M(B)=\min\{t\ge1:\ P_m-\widehat P_m\le n^{-B}
                                 \text{ for every }m\ge t\}          \tag{1}
$$
exists. As a function of $B$ it has precisely the halting degree. For **every** total computable $f:\mathbb N\to\mathbb N$,
$$
                         M(B)>f(B)\quad\text{eventually}.             \tag{2}
$$

## 2. The upper bounds on computation

Each $P_m$ is rational, uniformly enumerable from below: list successful outcomes without duplication, by the finite second test and dovetailing the search for discs in the first. A halting oracle decides the first test on each outcome and so computes the exact sequence.

For the explicit approximant we have, for every fixed $D>0$,
$$
                     0\le P_m-\widehat P_m=O_D(n^{-D}).              \tag{3}
$$
Here are the inputs from [A, §§2,4][A]. Descend in all face counts, zeros included, until no further coordinatewise strict decrease is possible. This preserves each upper budget. The distinct faces of such an irredundant filling form its record at the given circuit. All irredundant $s\le j$ records in the entire sample have $O_D(\log n)$ faces and bounded normalized defect outside probability $O_D(n^{-D})$, by the two cuts following [A, (6)][A]. They apply since $j=O(\log n)$ and $c=1/4<c_*=\sqrt{27/256}$. The bare triangle needs no cut.

To be explicit about the resulting areas, only the circuits contributing a discrepancy matter. Each witness there must use a face at least three times, since otherwise $r=s$. At bounded defect, normalize the cap-restored image by splitting link components and use the finite list of schemes in [A, §2][A]. On each, the minimal count vectors of the meridian problem form a finite set by Dickson's lemma. The piece counts of every irredundant realization are among these vectors with one on the marked piece: puncturing gives a feasible vector bounded by the counts and reading the graph expression back realizes the individual bounds. A strict saving would contradict irredundancy. Thus **some finite constant** bounds all multiplicities on the retained list. The area there is $O_D(\log n)$ and eventually below $n$. This proves (3). We do not need to find the constant or compute those tables: the algorithm enumerates only to area $n$.

Taking $D>B$ proves existence in (1), and hard-coding finitely many rational exceptions proves part 1 of Theorem 1. There is no extra Turing jump in the upper bound for $M$. The predicate
$$
             \exists m\ge t:\ P_m-\widehat P_m>4^{-mB}
$$
is itself computably enumerable, by the lower enumeration and **strict** comparison with a computable rational. A single halting query decides the predicate at each trial $t$. Searching for the first negative answer computes (1).

## 3. Only a fixed base is repeatable

Take a fixed universal deterministic machine on binary descriptions, and the single finite Thue system for that machine from the construction in [A, §5][A]. Its tested word pair consists of the initial configuration and a fixed terminal configuration. Determinism and the terminal sink make undirected equality equivalent to halting. By [Boone, Result b][Bo] the finite presentation
$$
                \mathcal P=\langle g_1,\ldots,g_l\mid u_1,\ldots,u_d\rangle
$$
depends only on that system. Only the tested group words vary. Taking their difference gives a computable input word $w$ with $w=1$ exactly on halting. Use a syntactically nonempty word, by appending a cancelling pair if needed. We can and do take nonempty relators. We need no bound on the word length in terms of machine-description length.

Use the finite simplicial base $B_0$ of [A, (12)][A]: each generator is a three-edge loop on a common basepoint and two private vertices. A relator with successive visits $v_i$ has a private ring $z_i$, with triangles
$$
            v_i v_{i+1}z_i,\qquad v_i z_{i-1}z_i
$$
and the ring is coned to a private centre. Indices are cyclic. Thus $B_0$ has $9\sum |u_i|$ faces. For $w$ use the same collar **without** the cone and attach an annulus from its private ring to a fresh triangular circuit $T$: split the ring into three nonempty paths, cone each to one successive vertex of $T$, and at each joint use the triangle with the two corresponding vertices. Perform barycentric subdivision relative to the vertices and edges of $T$ on the whole complex. Denote the resulting face set by $X=X(w)$ and put
$$
                    J=\#\{\text{faces of }\operatorname{sd}B_0\}
                              =54\sum |u_i|.                         \tag{4}
$$
No numerical optimality for $J$ is claimed.

In the edge graph of $X$ every three-clique other than $T$ is a face. Indeed in the graph of the subdivided complex the nonretained vertices of any clique are barycentres of a chain, and any one or two retained vertices span a retained face contained in every member of this chain. Taking only edges belonging to faces does not create new cliques. Nullhomotopy of $T$ is equivalent to $w=1$, by the mapping cylinder of the word and the presentation. Extra graph edges without triangles do not enter a filling.

We check the stronger assertion
$$
         w=1\quad\Longleftrightarrow\quad
                      T\text{ fills on }X\text{ with }s\le J.         \tag{5}
$$
Before identifying the word visits the two collars together form an actual annulus. Each of its triangles maps to a different face outside the base: a ring vertex at a word step sees two distinct consecutive endpoints, and different steps use private vertices. Triangles with two consecutive ring vertices still have their distinct index pair, even for a ring of length three. The outer band uses its own new vertices. After relative subdivision the same distinctness holds for the small triangles: each has the barycentre of its original triangle and the subdivision inside each original triangle is injective. Identifications along the inner boundary merely map its edge path to the subdivided word.

In this subdivided annulus remove a point inside each small triangle. The boundary relation in the punctured annulus expresses the outer circuit as the inner one, with a choice of path and orientation, times conjugates of all the puncture loops, **each once**. For instance cut to the holes by a tree of paths and read off the polygon boundary. Retract each punctured triangle to its sides fixing them, then map to the identified graph. This gives the claimed identity with each small annular triangle used once. If $w=1$, the inner path is a product of conjugates of triangle words in $\operatorname{sd}B_0$ by the fundamental-group presentation on its edge graph. Compose the expressions and apply the individual multiplicity convention in [A, §2][A]. The simplicial filling uses each nonbase face at most once, proving (5). Conversely any filling implies nullhomotopy. In particular repeated use is confined to the **same finite pool** for all inputs.

## 4. Conditioning on the small certificate

Fix $w$, hence $T,X$, and embed its vertices on the first names for all sufficiently large $m$. Write $k=|X|$, $H=\{X\text{ present}\}$, and $\rho_m=\Pr(H)$. With falling factorials,
$$
       \rho_m=p^k\quad\text{or}\quad
                 \frac{(\lfloor Np\rfloor)_k}{(N)_k}
               \ \sim\ 4^{-k}n^{-k/2}.                             \tag{6}
$$
We prescribe **no absences**, in particular not even the absence of the face $T$. Put $a_m^*=\Pr(T\text{ has an }r\le j\text{ filling}\mid H)$. This rational is computable by finite search whenever $\rho_m>0$.

The following directional bounds suffice, for $j\ge J$:
$$
\begin{array}{ll}
 w=1: &
      \Pr(\mathcal E\mid H)\ge 1-a_m^*,\\
 w\ne1: &
      a_m^*=o(1),\qquad\Pr(\mathcal E\mid H)=o(1).
\end{array}                                                         \tag{7}
$$
The first line is (5). The errors in the second line are for a **fixed** word and need not have a known modulus.

For the second line use the two global cuts of §2 with arbitrary power $D>k/2+2$. After conditioning, their error is at most $O(n^{-D})/\rho_m=o(1)$. Irredundant $r\le j$ fillings are included since $s\le r$. None fills $T$ on $X$, by $w\ne1$. For the retained competitors at $T$ using any new face the fixed-circuit charge [A, (7)][A] is $n^{-1/2}(\log n)^{O(1)}$ including the bare option, since $X$ is fixed. This proves the assertion on $a_m^*$.

Now consider a discrepancy at **any** circuit $S$, witnessed after descent by a retained record $U$ with a third use. It cannot lie entirely on $X$: the circuit would be a three-clique there, so either bare in the sample or the nonfillable $T$. Write $\mu(V)$ for the number of incident vertices of a face set minus half its number of faces, and
$$
                       \Delta=\mu(X\cup U)-\mu(X).
$$
If there is no shared face, use [A, (6)][A] and $\mu(U)\le-1/2$, summing the size exponential and the bounded defects. This costs $O(n^{-1/2})$, since conditioning on $H$ does not increase the charge on disjoint sets, also in uniform sampling. With shared faces we have $\Delta\le0$, and the strict case costs at most $n^{-1/2}(\log n)^{O(1)}$ by the free-circuit estimate with additional loss [T, (13)][T], in the logarithmic substitution of [A, (7)][A]. Indeed $\Delta<0$ gives $\Delta\le-1/2$, and the old list has bounded binary second Betti number.

Here the equality case cannot merely be counted as rare. By [I, Lemma 3][I], at $\Delta=0$ the record consists of an old filling at an initial triangular circuit $S_0$ of $X$ and a fresh triangulated triangle on this rim with one triangular face omitted, that last face having rim $S$. In detail, in the link-split image with $S$ restored, the complement of the shared faces has loss at least $1/2$, with equality only for a triangular disc with fresh interior [F, §2][F]. Removing the cap credits $1/2$; additional name hits can only decrease $\Delta$. At equality retracting that punctured disc to its rim gives the old filling. Thus $S_0\ne T$ when $w\ne1$. But then the face $S_0$ itself is in $X$. Cap the fresh disc by it and omit the face on $S$: this fills $S$ with **no** repeated face. This argument uses the sample, not just $U$; coordinatewise irredundancy alone would not exclude an alternative bare start. This proves (7).

## 5. Reading a bit from an approximation

Assume part 2 of Theorem 1 and give the algorithm any name at the prescribed precision. On input $w$ run the ordinary positive search for $w=1$. In parallel dovetail the following tests over $m$ for which the construction fits, $j\ge J$, $\rho_m>0$ and
$$
                 \varepsilon_m\le \rho_m/16,\qquad a_m^*\le1/4 .
$$
All preliminary tests are finite. At each such $m$ enumerate successful outcomes **outside** $H$ and keep the sum $b$ of their probabilities without duplicates. Answer $w\ne1$ as soon as
$$
                      a_m+\varepsilon_m-b<\rho_m/2.                 \tag{8}
$$
The left side is an upper bound on $\Pr(\mathcal E\cap H)$ at every step. Thus when $w=1$ the first line of (7) precludes (8). When $w\ne1$, there are arbitrarily large eligible $m$ by (6) and the second line of (7). Eventually $\Pr(\mathcal E\cap H)<\rho_m/4$ among them. At such an $m$, as $b$ exhausts the positive mass outside $H$, the left side is at most $\rho_m/4+2\varepsilon_m<\rho_m/2$ in the limit. This proves termination. No decision about the exhaustion of an enumeration is needed. Theorem 1 follows.

An oracle for (1) suffices as well, but we do not posit a computable schedule of improving exponents for it. In the preceding argument dovetail over positive integers $B$ and over $m\ge M(B)$, using the guaranteed error $n^{-B}$. For any fixed input choose $B>k/2+1$, and all sufficiently large $m$ meet the precision test. Together with §2, this proves the degree assertion of Theorem 2.

## 6. Eventual domination, not just failure of a computable bound

Fix a total computable $f$. For descriptions of machines with inputs of combined length at most $s$, take a computable **strictly increasing** sequence of positive integers $b_s$ with
$$
                   b_s>|X(w)|/2+1
$$
for every resulting word. Compute all these encodings, take a running maximum of the rounded sizes and add $s+2$. No linear bound on the coding cost is being assumed.

For any $B\ge b_s$ and each such input do the following **without** a probability or halting oracle. Dovetail a positive search for the word with a search through $m\ge\max(1,f(B))$ fitting the construction, $j\ge J$, for which
$$
 \rho_m> 2n^{-B},\qquad a_m^*\le1/4,\qquad
                      \Pr(\widehat{\mathcal E}\mid H)<1/4,           \tag{9}
$$
where $\widehat{\mathcal E}$ is the computable area-truncated event. All three comparisons are decidable. Mark yes only on a positive proof, and otherwise stop on finding (9). This is total: a nontrivial word has (9) eventually by (6), (7) and $\widehat{\mathcal E}\subseteq\mathcal E$. There are never false yes answers.

**If $M(B)\le f(B)$**, this procedure is correct on the entire list: a trivial word satisfying (9) would give
$$
                    P_m-\widehat P_m\ \ge\
 \rho_m\big(\Pr(\mathcal E\mid H)-\Pr(\widehat{\mathcal E}\mid H)\big)
                 >\rho_m/2>n^{-B},
$$
contrary to (1). For each $s$ perform the finite list of procedures for **all** $b_s\le B<b_{s+1}$. Run the machines marked yes by any one of them to termination and return the maximum running time $t(s)$, or zero for an empty set. This is a total computable function. If even one $B$ in that interval violates (2), $t(s)$ bounds the running times of **all** halting descriptions of length at most $s$. This is impossible for all sufficiently large $s$: a fixed program on the binary input $s$ computes $t(s)$, then takes at least $t(s)+1$ further steps and halts. With a standard self-delimiting coding the total length is $O(\log(s+2))$. This proves (2). $\square$

The same proof through (9) shows that **any** total computable sequence of probabilities or other rational guesses which is accurate to every fixed inverse power eventually has a least starting-point function eventually dominating every total computable function: replace the third test by a computably enumerable upper test as in (8), using the guess plus $n^{-B}$ as a putative upper bound. For a nontrivial word this test succeeds for all sufficiently large $m$, since the error is then at most $n^{-B}$ and $n^{-B}=o(\rho_m)$. For a trivial word a stop is impossible whenever the assumed precision holds. The exact degree upper bound in §2 was for the specified **lower** approximant. None of these finite-size statements is used to derive a limiting rate.

## References

* W. W. Boone, [The word problem][Bo], *Proceedings of the National Academy of Sciences* **44** (1958), 1061–1065, Result b on p. 1061; full version in *Annals of Mathematics* (2) **70** (1959), 207–265, Result b on p. 208.
* [A] [A noncomputable rate function][A], §§2, 4, 5 and 7.
* [F] [When a third use is forced][F], §2, attachment fact.
* [I] [Logarithmic islands and exponential tails][I], Lemma 3.
* [T] [A third Brownian family and all the mean coefficients][T], §3, (11)–(13).

[Bo]: https://aemea.org/math/Word_Problem.pdf#page=1
[A]: a-noncomputable-rate-function.md
[F]: when-a-third-use-is-forced.md
[I]: logarithmic-islands.md
[T]: a-third-brownian-family-and-all-mean-coefficients.md
