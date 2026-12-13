# The information in one random complex
## A geometric mixture, its binary expansion and the order of precision reductions

*Research manuscript · 13 December 2026. Proposed proof, not externally refereed. No priority claim.*

**中文导读。** 先随机抽一次规模，再独立抽三角面，问两种填盘预算的判定结果是否有分歧。本文研究这个单一概率的二进制展开。固定一个充分大的重用预算时，读它的全部位恰能解决停机问题，但前 $t$ 位只含 $\Theta(t/\log t)$ 位不可压缩信息。预算改成随规模缓慢增长，就能把信息量推到线性，甚至让有效维数为零而强有效维数严格在零与一之间。我们给出适用于相当一般预算表的同一公式，并精确刻画一个这样的概率何时能以线性精度开销算出另一个。关键上界不是逐个规模计算再相加：所有规模的困难都压到同一张短问题表，长度只看反复使用区域的前沿损失。

## 1. One experiment

Take an integer $m\ge3$ with probability $2^{2-m}$. Put
$$
              n=4^m,\qquad N=\binom n3,\qquad p=2^{-m-2}.
$$
Use the complete graph on $[n]$. Take triples independently with probability $p$, or take a uniformly chosen set of exactly $Np$ triples, an integer. Fix the model throughout the experiment. In a triangular disc filling every triangular face maps nondegenerately to a present triple, and we prescribe three distinct boundary names. The disc itself is simplicially triangulated. With $a_e$ the number of uses of a triple, set
$$
                  s=\#\{e:a_e\ge2\},\qquad
                  r=\sum_e(a_e-1)_+ .
$$
At budget $j$ put $f_j(X)=1$ for a set $X$ of present triples if some triangular circuit has an $s\le j$ filling there but no $r\le j$ filling there; otherwise put $f_j(X)=0$. As usual, the two tests are existence tests, not tests on the same disc.

Let $j(m)$ be a computable nondecreasing sequence of nonnegative integers. Write
$$
       P_m=\Pr\big(f_{j(m)}(X)=1\mid m\big),\qquad
       \Omega_j=\sum_{m\ge3} 2^{2-m} P_m .                          \tag{1}
$$
The notation does **not** mean a halting probability of a universal machine. In the experiment neither programs nor presentations are sampled.

Use binary logarithms. There are absolute constants $J\in\mathbb N$ and rational $\beta>0$; we assume
$$
                     J\le j(m)\le 2^{\beta m}
                              \quad\text{eventually}.                \tag{2}
$$
We specify how small to take $\beta$ in §§2 and 4. No bound $j=O(m)$ is imposed. For $t\ge16$ put
$$
 u(t)=\lceil\log t\rceil,\qquad
 h_t(m)=\lceil\log(2+\min(j(m),t))\rceil,\qquad
 B_j(t)=t\max_{u(t)\le m\le t}\frac{h_t(m)}m .                      \tag{3}
$$
This rational profile is computable. A **precision $t$ answer** is any rational at distance at most $2^{-t}$ from the requested number. A simultaneous answer for the sequence $(P_m)$ is a finite rational list, continued with zeros, at this accuracy in supremum norm.

Use an optimal plain binary program machine as in [The information in a reuse budget][H], with constant-overhead compilation. Denote by $\mathcal H(l)$ the halting table for all programs of length at most $\lfloor l\rfloor$ with no auxiliary input. Use $C$ for plain description length and $K$ for prefix-free description length on fixed optimal machines.

**Theorem 1.** Under (2) in either model there are absolute positive rational constants $b,C_0$ such that for all sufficiently large $t$:

1. From $t$ and **any** precision $t$ answer for $\Omega_j$ one computes $\mathcal H(bB_j(t))$.
2. From $t$ and $\mathcal H(C_0B_j(t))$ one computes a simultaneous precision $t$ answer for $(P_m)$, hence a precision $t$ answer for $\Omega_j$.
3. The real $\Omega_j$ is left computably enumerable, non-dyadic and of exactly the halting degree. Writing $\Omega_j|t$ for its first $t$ fractional bits,
   $$
                C(\Omega_j|t)=\Theta(B_j(t)),\qquad
                K(\Omega_j|t)=\Theta(B_j(t)).                       \tag{4}
   $$
   Here the vertical bar denotes a prefix, not conditional complexity. The minimum description lengths of either kind of rational answer have this same order, also with $t$ as auxiliary input. Moreover a precision $At$ answer to $\Omega_j$ gives the **exact** first $t$ bits with no advice, for a fixed integer $A$.

Algorithms are for a fixed schedule, with its code available. Constants in the order bounds are absolute; starting points and additive machine constants may depend on the schedule. The reductions use ordinary algorithms with promises on answers. There is no running-time assertion. In particular the upper algorithm does not test all $m$-size outcomes using a separate halting table of their individual description lengths.

**Theorem 2.** Say a real $\alpha$ is obtainable from $\gamma$ at *linear precision cost* if for some positive integer $D$ there is an algorithm giving a precision $t$ answer for $\alpha$ from $t$ and **one arbitrary** precision $Dt$ answer for $\gamma$, for all sufficiently large $t$. Then, even between the two different sampling models,
$$
        \Omega_j\text{ is obtainable from }\Omega_i
         \text{ at linear precision cost}
        \quad\Longleftrightarrow\quad B_j(t)=O(B_i(t)).              \tag{5}
$$
The same order results with exact binary prefixes. For a fixed budget schedule as above, replacing the scalar output by a simultaneous answer for the entire sequence costs at most a constant factor in precision. The order (5) contains the computable subsets of $\mathbb N$ ordered by inclusion modulo finite differences.

Two conventions about (4) and (5) matter. We do not identify Cauchy answers and binary prefixes at exactly the same precision, nor assume a particular rational name transmits only the requested information. In (4) the minimum is over **all** valid answers; in the definition of reduction **every** valid input must work.

### Context

By [Mayordomo, Corollary 3.2][May] and [Athreya–Hitchcock–Lutz–Mayordomo, Corollary 6.2][AHLM], the liminf and limsup of $K(\Omega_j|t)/t$ give the constructive dimension and constructive strong dimension of the binary sequence. Prescribing information density through a weighting is an old idea. In particular [Tadaki, Theorem 3.2(a)][Ta] treats a direct sum of weights $2^{-|p|/D}$ over halting programs, giving density $D$ for computable $0<D\le1$. Here even the weighting of the sizes in (1) stays the same. Our conclusions concern the effect of varying a geometric constraint in the sampled complex. In the linear case we give constant-factor bounds, not an exact prescribed dimension.

## 2. How one answer forces many halting bits

Write $u=u(t)$. In (3) the maximum is attained at some $m\le\sqrt t$ for large $t$: the ratio at $u$ is at least $1/u$, whereas beyond $\sqrt t$ it is $O(u/\sqrt t)$. Move a maximizing index up to $Du$ if smaller, where $D$ is a sufficiently large fixed integer. By monotonicity of $j$, the new $m$ satisfies
$$
           Du\le m\le\sqrt t,\qquad
           t h_t(m)/m\ge B_j(t)/D .                                \tag{6}
$$
Use $a>0$ of [A recovery window, Theorem 1][V], taking it rational and decreasing it if needed. Take $\beta<2a$, and $D>1/a$. Put $k=\lfloor t/(4m)\rfloor$. Thus $k\le n^a$ and $j(m)\le n^a$. For **every fixed** face list $Z$ on at most $k$ faces embed one representative on $[n]$. The joint event
$$
               E_Z=\{\text{chosen index is }m,\ Z\subseteq X\}
$$
has computable rational probability $w_Z\ge 2^{2-m} (2^{-m-3})^k$. Indeed the conditional probability at each inclusion, even without replacement, is at least $p/2$ as $k=o(Np)$. Hence $2^{-t}\le w_Z/16$ for large $t$. By [V, (1)][V],
$$
       \big|\Pr\{f_{j(m)}(X)=1,\ E_Z\}-w_Z f_{j(m)}(Z)\big|
                            \le w_Z/8 .                              \tag{7}
$$
In this display the event on the left uses the indicated index $m$.

An outcome contributing to (1) is computably enumerable: test the finite $r$ question up to area $|X|+j(m)$ and search for the $s$ witness by unbounded enumeration. Dovetail all sizes and outcomes, without duplication. This gives the left enumeration of $\Omega_j$. Given a rational $z$ with $|z-\Omega_j|\le 2^{-t}$ accumulate contributions inside $E_Z$ and outside it. Answer yes when the inside sum exceeds $w_Z/2$, and no when the outside sum exceeds
$$
                         z+2^{-t}-w_Z/2 .
$$
By (7) the right test succeeds eventually and the wrong test never succeeds. No signed subtraction of unknown positive outcomes is needed. Run this operation on all lists of size at most $k$.

Take $J$ from [H, Theorem 1 and §§4–5][H]. Use its halting-input construction with budget $j'=\min(j(m),k)$. It gives a list of at most $k$ faces having only one unfilled three-clique in its generated edge graph. The designated circuit has no filling on nonhalting, and has an $s\le j'$ filling on halting. The input programs can have lengths up to $b' k\log(j'+2)$ for an absolute $b'>0$. This is the **linear input plus dictionary** assertion of [H], not just the unsolvability of the word problem. Run the finite $r$ test with the **actual** budget $j(m)$ first. If yes, the program halts. If no, use the recovered bit for the list; no other circuit can be discrepant. This works even when $j(m)>k$. Since $k\ge\sqrt t/5$ for large $t$, $\log(j'+2)$ is bounded below by a fixed positive multiple of $h_t(m)$. Equation (6) proves part 1 of Theorem 1.

This also gives the lower degree bound, since $B_j(t)\ge t/u\to\infty$. For the upper degree bound, the halting set suffices to compute every positive-outcome indicator and hence every $P_m$, and the geometric tail in (1) is effective. The noncomputability implies $\Omega_j$ is neither dyadic nor an endpoint of the unit interval.

## 3. Cutting out the only expensive question

The reverse direction needs all scales, including sizes much smaller than those in (6). The bound in [A fixed reuse budget][K] for budget $O(m)$ would not give (2). Instead we estimate a loss on the source disc and then compress the topology of the repeated image. The compression is needed even if the repeated *area* is arbitrarily large.

A filling is irredundant if no other filling of the same circuit weakly decreases all individual face counts and strictly decreases one, zeros included. One can descend to such a filling without increasing either budget. Suppose $s>0$ and form $U$ in the source out of all occurrences of the $s$ repeated face images. Write $R$ for its simplicial image, $b$ for the number of edges incident with only one face of $U$, and
$$
             g=v(U)-v(R)-r/2 ,
$$
where $v$ counts vertices and $r$ is the total excess of the disc. We need the following facts from [Polynomially many reusable faces, Lemmas 2–3][Q]:

* $g$ is a half-integer at least the number of ordinary connected components of $U$, and $b=O(g)$. In $R$ the numbers of degree-one edges, of branch incidences $\sum_{\deg e>2}\deg e$, and the binary second Betti number are $O(g)$. For the incidence version use $d\le3(d-2)$ when $d\ge3$.
* $\chi(R)\ge-O(g)$. Indeed by [Q, (4)][Q], $v(U)-f(U)/2\ge0$, where here $f$ counts faces, so $v(R)-f(R)/2\ge-g$. Use [Q, (2)][Q] and the degree-one bound.
* Cap the source by its outer triangle. Keep all triangles outside $U$, including the cap, separating visits where necessary. These exterior portions are triangulated spheres with holes, with total boundary length $b$. Their sides on these boundaries map into the edge graph of $R$. The same planar separation is available on the other side, or by taking a thin regular neighbourhood of each component of $U$ in the sphere.

Here and below degree of an edge counts incident faces, not the number of source preimages.

**Lemma 3 (short questions at loss $G$).** Let $G\ge1$ be an integer. For a finite set $X$, circuit $T$ and budget $j$ there is a test with the following properties:

* acceptance implies an $s\le j$ filling;
* it accepts whenever there is an irredundant $s\le j$ filling that is face-injective or has $g\le G$.

The test is a finite algorithm relative to the truth values of a single syntactic family of computably enumerable questions of description length at most
$$
                      C_1 G\log(2+\min(G,j)).                       \tag{8}
$$
The family uses no names of $X$ and can be taken the same for all inputs with the same bound.

**Proof.** Test face-injective fillings directly up to area $|X|$. This includes a bare face and deals with the case $j=0$. We may suppose $T$ itself is not a face. Guess $1\le s\le j$ and $R\subseteq X$ with $s$ faces. This notation also denotes the subcomplex generated by these faces. Guess exterior triangulated spheres with holes as above, their maps on vertices, the marked cap $T$, and the orientation data. The noncap triangles are required to have distinct images in $X\setminus R$. Require every boundary walk to be on the graph of $R$ and their total length at most $C_2 G$ for a sufficiently large absolute constant $C_2$. These are finite searches, since the exterior has at most $1+|X|$ triangles with no unused vertices.

Partition the boundary circles into groups to be completed by connected oriented genus-zero surfaces, one per group. Keep the gluings giving a connected oriented sphere. These checks are elementary from the boundary cycles, orientations and Euler characteristic. For each group require a continuous map from this completing surface to $R$ with the prescribed boundary walks. In one connected component of $R$ the criterion is that the oriented boundary words can be separately conjugated to give product one in its fundamental group. This follows by cutting to the boundaries along arcs, or gluing a polygon representing the product; the actual boundary paths can be retained using collars. Different connected components of $R$ cannot be used for boundaries in the same group.

No cost is imposed on the map inside $R$. A completion gives a sphere mapped into the complex with the cap restored. Remove the cap. Upon puncturing each exterior triangle once in its interior, this gives the circuit word as a product of conjugates of the other exterior words with one use each, modulo the relations of $R$. Indeed the punctured triangles retract onto their boundaries. Lifting to the free edge group permits arbitrary conjugates of the relators of $R$, in either orientation. The individual-bounds graph convention of [H, §2][H] gives a genuine triangular disc without increasing these counts. In particular no acceptance can be false. For completeness the original irredundant filling supplies such data: take the exterior of thin regular neighbourhoods in the capped sphere and retract each neighbourhood to its repeated subcomplex. On its boundary the retraction records the frontier walks, allowing pauses at vertices which do not change the test. Thus visits at an isolated vertex contact do not force arbitrary independent boundary words to have the same conjugator.

Here is a bound on the size of the group questions. Besides the $O(G)$ incidence and Betti bounds above for $R$, require $\chi(R)\ge-C_3G$, using a fixed sufficiently large constant throughout. Mark in $R$ all edges of degree different from two and also all edges used by the prescribed boundary walks. There are $O(G)$ marked incidences. Cut across the marked edges, pairing faces only along the other edges, and separate the resulting vertex fans. This produces a disjoint union $Y$ of triangulated compact surfaces with $O(G)$ boundary sides. The number of components with boundary is $O(G)$; so is the number of closed components. In fact the latter give independent binary cycles in $R$ since their face sets are nonempty and disjoint and their ordinary sides paired. Put
$$
          e^+=e(Y)-e(R),\qquad v^+=v(Y)-v(R).
$$
We have $0\le e^+=O(G)$ and $0\le v^+$. Since
$$
                 \chi(Y)=\chi(R)+v^+-e^+\le 2\,\#\pi_0(Y),
$$
both $v^+$ and the total Euler genus of the surfaces are $O(G)$. Mark all copies of any multiply lifted vertex; their number is at most $2v^+$. All these bounds hold also with $O(s)$ by the elementary simplex counts and $s=|R|$.

Keep the rim cycles of the surfaces as edge paths along with the marked interior points. Each surface has a presentation by a graph containing these paths and points and one polygon, of total size linear in
$$
    1+\text{rim length}+\text{number of marked points}
                                   +\text{Euler genus}.
$$
For example connect boundary circles and interior points by arcs forming a tree after shrinking the circles, and use a cut polygon with the usual paired handle or crosscap sides. Include a basepoint if necessary, with the constant attaching word allowed for a sphere. This is effective: one may use the standard surface model of the indicated orientability, genus and rim data. In the orientable case preserve the system of boundary orientations, and in the nonorientable case one can reverse an individual boundary parametrization by moving its disc along a one-sided loop. Alternatively enumerate finite subdivisions and piecewise linear identifications with a model relative to the marks and rims; the classification of compact triangulated surfaces supplies such an identification. The individual interior points are simply distinguished locations.

Glue these surface descriptions according to the original edge and vertex identifications. **Every boundary word in the test uses only retained edges.** This last point is why even ordinary degree-two edges used in those words were marked. We obtain presentations of the needed groups by contracting maximal trees, with total relator length and alphabet size $O(\min(G,j))$. The query words have total length $O(G)$, possibly longer than the presentation; the number of words including empty ones is also $O(G)$. Renumber letters consecutively. With inverse signs and separators, the presentation and the product-of-conjugates question together take at most (8) bits. Such positive questions are enumerable by guessing conjugators and proofs of equality. All geometric guesses were made outside the questions. One may explicitly reject descriptions exceeding the bound. This proves the lemma. $\square$

## 4. Why the short tests suffice simultaneously

For $X$ at size $m$, run Lemma 3 at every possible circuit together with the exact finite $r\le j(m)$ test. Let $P_m^{(G)}$ be the probability of finding at least one discrepancy by this procedure. It is a rational computed by finite enumeration once the short questions are answered.

**Lemma 4.** There is an absolute rational $\beta>0$ such that whenever $m$ is sufficiently large and $j(m)\le2^{\beta m}$,
$$
                     0\le P_m-P_m^{(G)}\le n^{4-G/2}
                              \qquad(G\ge1).                         \tag{9}
$$

**Proof.** An error requires an irredundant filling with $1\le s\le j(m)$ and $g>G$. In fact any positive witness to the first test can be decreased to an irredundant one, and the second test is unchanged. Count these witnesses via the **records** of [Q, Lemma 3][Q], not by summing over multiplicities. Put $c_*=\sqrt{27/256}$, $\lambda=1/(4c_*)<1$. At a fixed circuit, $s$, number $K_0$ of distinct faces, loss $g$ and number $h$ of connected components of $U$, the upper bound from [Q, (7), (11)][Q] is
$$
 C n^{-1/2}(K_0+1)^{-5/2}\lambda^{K_0}
                         \binom{C K_0}{h}(s+2)^{C g} n^{-g}.         \tag{10}
$$
Although [Q] formulates its main result in a moving window, its count before probabilities is independent of the density. The only probability used for (10) is at most $p^{K_0}$ for the $K_0$ distinct required faces, in either model. Thus the change from critical probability gives exactly the factor $\lambda^{K_0}$, as also used in [A third Brownian family, §2, Long records][T].

Take $C$ an integer, increasing it if needed. For some constant $C_4$,
$$
                 \sum_{K_0\ge1}\lambda^{K_0}
                            \binom{C K_0}{h}\le C_4^{h+1}.
$$
Indeed take $z>0$ small with $\lambda(1+z)^C<1$ and use $(1+z)^{C K_0}z^{-h}$. Now $1\le h\le g$; sum $h$ too. Choose $\beta<\min(1/4,2a)$ sufficiently small that the remaining factors of the form $C_5^g(s+2)^{Cg}$ are at most $n^{g/4}$ uniformly for $1\le s\le n^{\beta/2}$ and large $n$. In particular we can take $\beta<1/(4C)$. Sum the half-integer tail over $g>G$, at most $2n^{-3G/4}$, then the choices of $s$ and at most $n^3$ circuits. This proves (9), with room to spare. $\square$

### One table for all sizes

Work at large $t$, $u=\lceil\log t\rceil$. The finitely many initial exceptions to (2) and the large-size bounds below may be handled by hard-coding their exact rational $P_m$. This affects only an additive constant for the fixed schedule and requires no uniform detection of the start in (2). We describe all the other sizes.

* If $m<u/12$, then $N\le n^3=2^{6m}=O(\sqrt t)$. Ask directly, for each outcome, if $f_{j(m)}=1$, at description cost $O(\sqrt t+\log t)$ bits per question. Encode the face incidence vector and the budget as well as $m$.
* If $u/12\le m\le2t$, use
  $$
                         G=\lceil 10+2t/m\rceil.
  $$
  The error in (9) is less than $2^{-t}$. Each question costs at most
  $$
              C_6 (1+t/m)\log(2+\min(j(m),1+t/m))
                              =O(B_j(t)).                           \tag{11}
  $$
  For $m<u$ compare with index $u$ in (3), using monotonicity. For $u\le m\le t$ use index $m$ itself; for $m>t$ the bound is constant.
* For $m>2t$ use zero. Apply [V, (1)][V] with the empty old set: $P_m\le n^{-1/3}=2^{-2m/3}<2^{-t}$.

All the questions are positive searches in a fixed syntax. Thus $\mathcal H(C_0 B_j(t))$, with $C_0$ sufficiently large, answers all of them. Self-delimiting encoding of the inputs and any fixed interpreter overhead fit the same bound. No factor for the number of outcomes, sizes, or geometric choices appears. This proves Theorem 1, part 2: a finite list continued by zero is an approximation at every size. Averaging this list with (1) gives the scalar at the same accuracy.

## 5. Information and the issue of carries

For an integer $l$, the plain description length of $\mathcal H(l)$ is at least $l-O(1)$. Indeed from the table run all the halting programs and output the first string of length $l+1$ they miss. Conversely the **number** that halt, written in at most $l+1$ bits together with a self-delimiting encoding of $l$, gives the whole table by dovetailing until that count is attained.

Applying the two parts already proved gives
$$
          b_1 B_j(t)-O(\log t)\ \le\ C(z)\
                   \le C_7 B_j(t)+O(\log t)                         \tag{12}
$$
for a shortest rational answer $z$ at precision $t$ and also for a shortest simultaneous answer. To see the lower bound for a simultaneous answer first take its weighted sum. The lower bound applies to every valid answer; the upper bound requires only one. Supplying $t$ if needed costs $O(\log t)$ bits. Recall $B_j(t)\ge t/u$.

The first $t$ bits give a precision $t$ answer by truncation. In the opposite direction a rational within $2^{-t}$ leaves at most three possibilities for $\lfloor 2^t\Omega_j\rfloor$, so at most two extra advice bits suffice for a description, not yet for a uniform computation. Thus (12) holds also for the exact prefix, with adjusted constants. Changing plain to prefix-free descriptions costs at most $O(\log t)$ more by self-delimiting the short programs, while plain machines simulate prefix-free machines with constant overhead. This proves (4) and the stated conditional complexity bounds.

For every fixed positive integer $D$ we have for large $t$
$$
              \tfrac D2 B_j(t)\le B_j(Dt)\le 2D B_j(t).              \tag{13}
$$
For the first inequality raise the maximizing index for $t$ to $u(Dt)$ if necessary. The ratio of the indices is at most two, and the numerator in (3) cannot decrease. For the second use the maximizing index at $Dt$, which lies below $\sqrt{Dt}\le t$. At that index either $j(m)\le t$, or $h_{Dt}(m)\le2h_t(m)$, for large $t$.

Now choose a fixed $A$ so large that $b_1 A/2>C_7+1$ in the prefix version of (12). For all large $t$,
$$
          \operatorname{dist}(\Omega_j,2^{-t}\mathbb Z)>2^{1-At}.
                                                                        \tag{14}
$$
Otherwise the first $t$ bits leave a bounded number of candidates for the $At$ bits: one of the two endpoints of their dyadic interval lies within $2^{1-At}$, hence only a bounded number of final grid cells are possible. Encoding the endpoint and offset would contradict (12)–(13). Thus from **any** precision $At$ answer the correct dyadic interval at depth $t$ is determined directly, with no advice. This rules out a carry obstruction at the cost of a constant factor, proving Theorem 1. $\square$

## 6. Comparing two probabilities

Suppose a precision $Dt$ answer for $\Omega_i$ always suffices for a precision $t$ answer for $\Omega_j$. Feed a shortest eligible input description to the decoder. By (12) and (13) one must have $B_j(t)=O(B_i(t))$. Conversely, given this domination choose $D$ large enough that
$$
                          b B_i(Dt)\ge C_0 B_j(t)
$$
eventually, by (13). Theorem 1 gives a decoder through the finite halting table. One obtains even the simultaneous answer for schedule $j$. Truncating or using (14) gives the same equivalence for prefixes. In particular the scalar and all-size versions are equivalent at linear precision cost. This proves (5).

Here is the embedding assertion. Fix a small rational $0<\rho<\beta$ and put $r_l=2^{2^l}$, $l=1,2,\ldots$. For a computable subset $S$ of the positive integers take
$$
           j_S(m)=J+\max\big(\{2^{\lfloor\rho r_l\rfloor}:
                                  l\in S,\ r_l\le m\}\cup\{0\}\big).
$$
This is computable and nondecreasing and satisfies (2). Up to constant factors
$$
 \frac{B_{j_S}(t)}{t}
       \asymp \frac1u+
          \sup_{l\in S}\frac{\min(\rho r_l,u)}{\max(r_l,u)},
          \qquad u=\lceil\log t\rceil .                             \tag{15}
$$
An empty supremum here means zero. Indeed a single rise in the budget makes its largest contribution at $\max(r_l,u)$. Indices $r_l>t$ contribute at most $u/t$, absorbed by the first term. The constants in (15) can be taken independent of $\rho$, with the additive $O(1)$ in the logarithms absorbed in $O(1/u)$.

If $S\setminus S'$ is finite, (15) gives $B_{j_S}(t)=O(B_{j_{S'}}(t))$. If it is infinite, take $t=2^{r_l}$ along its indices. The left side of (15) for $S$ is bounded below by a positive multiple of $\rho$. For $S'$ it tends to zero, since $r_{l-1}/r_l\to0$ and $r_l/r_{l+1}\to0$. This gives precisely inclusion modulo finite differences as claimed. It completes Theorem 2. $\square$

## 7. Examples and limits

* **Fixed large budget.** For $j(m)\equiv j_0\ge J$ the information in the first $t$ bits has order $t/\log t$. Thus even the constructive strong dimension is zero, despite the full halting degree. The same order describes one uniform approximation of the entire sequence of finite-size probabilities at error $2^{-t}$.
* **A graded family.** For rational $0<\theta\le1$ and $0<\rho<\beta$ rational take $j(m)=J+2^{\lfloor \rho m^\theta\rfloor}$. This is computable by integer comparisons. Up to absolute factors the information order for sufficiently large $t$ is
  $$
                      \rho\, t/(\log t)^{1-\theta}.
  $$
  Indeed evaluate (3) at $u$ and use that $m^{\theta-1}$ is nonincreasing. For $\theta=1$ and sufficiently small fixed $\rho$ both dimensions are strictly between zero and one. This does not assert that they coincide.
* **Sparse rises.** For any infinite $S$ above, (15) gives a positive strong dimension, less than one for sufficiently small $\rho$. The dimension is zero by taking $u$ near $\sqrt{r_l r_{l+1}}$. There are incomparable examples even with these same qualitative dimension properties, for example the odd and the even indices.

These are bounds on description length and oracle precision, not estimates for feasible running times. In particular, an approximation to a probability is not obtained by sampling and recognizing a quick positive witness. The positive search may take an unbounded amount of time, and the reductions use the numeric answers with their promised errors.

## 8. One-sided reductions with no precision supplied

The order (5) has a standard interpretation. In [Kumabe–Miyabe–Mizusawa–Suzuki, Definition 6][KMMS], $\alpha\le_{\mathrm{qS}}\gamma$ (quasi-Solovay reducibility) means that a partial computable rational function $F$ halts on every rational $q<\gamma$, with $F(q)<\alpha$ and
$$
                   (\alpha-F(q))^d<D(\gamma-q)
$$
for some fixed positive integers $d,D$. Ordinary Solovay reducibility uses $d=1$. Here $q$ has **no promised precision**. Consequently (5) on its own would not give the next result.

For the indicated mixtures let $\eta(j,i)$ be the supremum of positive real $r$ for which one such partial computable function, with $F(q)<\Omega_j$ on every rational $q<\Omega_i$, satisfies
$$
          \Omega_j-F(q)=O((\Omega_i-q)^r)\qquad(q\uparrow\Omega_i).
$$
Use supremum zero for the empty set. Capping outputs below by zero costs nothing, so a positive exponent implies quasi-Solovay reducibility even with its global strict inequality.

**Theorem 5.** With absolute comparison constants, including the cases zero and infinity,
$$
                 \eta(j,i)\asymp
                    \liminf_{t\to\infty}\frac{B_i(t)}{B_j(t)} .     \tag{16}
$$
In particular $\Omega_j\le_{\mathrm{qS}}\Omega_i$ is equivalent to (5). If $B_j=o(B_i)$, **one** program attains every fixed positive exponent. The probability $\Omega_i$ is quasi-Solovay complete among left-c.e. reals precisely when $B_i(t)\asymp t$. By taking $\beta$ in (2) sufficiently small none of the probabilities is Solovay complete.

The existence of partially random quasi-Solovay complete reals is not the point here; compare [KMMS, Lemma 6][KMMS]. We identify which schedules give completeness for this one experiment and how the information profiles compare.

**Proof.** For every fixed $s>0$ the profile satisfies, for all sufficiently large $t$,
$$
          \tfrac{s}{3} B_i(t)\le B_i(\lfloor st\rfloor)
                                    \le 3s B_i(t).                  \tag{17}
$$
Indeed for $s\ge1$ the proof of (13) still works up to rounding. For $s<1$ interchange the two arguments: the maximizing index for the larger argument lies below the smaller, the two $u$'s have ratio tending to one, and the two $h$'s at any common index have ratio tending uniformly to one. In the last assertion the only possible change is when the smaller cap on $i(m)$ is already reached, and the difference of the logarithms is then bounded with $s$ fixed.

Suppose $F$ achieves $r>0$. From a precision $t$ answer for $\Omega_i$ subtract $2^{1-t}$ to give a rational strictly below it. Applying $F$ supplies a precision $\lfloor st\rfloor$ answer for $\Omega_j$ eventually for every fixed rational $0<s<r$. By (12) and (17), $s\le C_8 \liminf B_i/B_j$ for an absolute $C_8$. Fixed algorithm costs vanish after division by $B_j(t)$, even if $F$ and its constants depend on $r$.

For the converse we need two one-sided features of our algorithms.

1. Given any **finite** part of the positive mass enumeration for $\Omega_i$ and a large integer $k$, we can mark a subset of the halting programs in $\mathcal H(bB_i(k))$, **without false marks**. Indeed do the finite $r$ test of §2 and, in the remaining cases, mark on seeing more than $w_Z/2$ in the corresponding inside event. By (7) this test is sound regardless of the unobserved mass. If the unobserved mass is at most $2^{-k}$, all positive programs in that range are marked.
2. At output precision $l$, giving only a subset of the positive programs in $\mathcal H(C_0 B_j(l))$ to §4, with the others treated as negative, produces a rational at most $\Omega_j$. This uses the exact $r$ test and the fact that all the short questions in the finite search for an $s$ witness are used **positively**. For the direct small-size questions keep only the marked positive outcomes. Hard-coded initial values, if used, are exact. With a complete table the error is at most $2^{-l}$.

Here $k,l$ may start at fixed sufficiently large integers for the two schedules. Given $q<\Omega_i$, enumerate its positive outcomes until the partial sum $p_0$ exceeds $q$. Choose a positive integer $M$ with $2^{-M}<p_0-q$. Use that finite enumeration in step 1 at **every** allowed $k\le M$. For each, run step 2 at every allowed $l$ satisfying
$$
                          C_0 B_j(l)\le b B_i(k).                   \tag{18}
$$
The search is effectively bounded since $B_j(l)\ge l/\lceil\log l\rceil$. Take the maximum of zero and all outputs. This is strictly below $\Omega_j$ because it is rational. It defines a single partial computable $F$.

For $q$ sufficiently close, $k=\lfloor-\log(\Omega_i-q)\rfloor$ is included, even though it was never identified. Indeed $p_0-q<\Omega_i-q$ and the residual is less than $2^{-k}$. Thus all $l$ satisfying (18) at this $k$ give error at most $2^{-l}$ for the final maximum. If $s>0$ is less than $b\liminf(B_i/B_j)/(3C_0)$, (17) makes $l=\lfloor sk\rfloor$ eligible for large $k$. This proves (16) and the simultaneous assertion when the liminf is infinite.

Finally take any left-c.e. real $\alpha$ in the open interval $(0,1)$. Dyadic comparisons $a2^{-l}<\alpha$, $0\le a\le 2^l$, are positive searches with descriptions of length $l+O(\log l)$, using the fixed left enumeration. Their maximum confirmed dyadic, with $-2^{-l}$ as a fallback, is strictly below $\alpha$ and within $2^{-l}$ when all positives are supplied. This can replace step 2 above. Thus $B_i(t)\asymp t$ suffices for quasi-Solovay completeness by taking $l$ a small positive fraction of $k$. Every left-c.e. real, including either endpoint, can first be shifted and rescaled by rationals into this open interval. Conversely take the ordinary prefix-free universal halting probability, a left-c.e. real of prefix complexity at least $t-O(1)$ by [Ta, Theorem 3.2(a) at $D=1$][Ta]. Any quasi-Solovay reduction of it to $\Omega_i$ would, by the subtraction argument, require $B_i(t)\gtrsim t$. In a Solovay reduction the same argument gives an answer to precision $t-O(1)$, hence its prefix to that depth with at most two advice bits. It would require $K(\Omega_i|t)\ge t-O(\log t)$. But (3) gives
$$
                         B_i(t)\le t(\beta+O(1/\log t))
$$
under (2). The upper constant in (12) was fixed independently of any further decrease of $\beta$. Thus for $\beta$ sufficiently small such a reduction is impossible. $\square$

## References

* [AHLM] K. B. Athreya, J. M. Hitchcock, J. H. Lutz and E. Mayordomo, [Effective strong dimension, algorithmic information, and computational complexity][AHLM], Corollary 6.2, preprint p. 13.
* [KMMS] M. Kumabe, K. Miyabe, Y. Mizusawa and T. Suzuki, [Solovay reduction and continuity][KMMS], Definition 6 and Lemma 6.
* [May] E. Mayordomo, [A Kolmogorov complexity characterization of constructive Hausdorff dimension][May], Corollary 3.2.
* [Ta] K. Tadaki, [A generalization of Chaitin's halting probability $\Omega$ and halting self-similar sets][Ta], Theorem 3.2.
* [H] [The information in a reuse budget][H], §§2–5.
* [K] [A fixed reuse budget and a sharp precision test][K], Theorem 1, for comparison.
* [Q] [Polynomially many reusable faces in a random filling][Q], Lemmas 2–3.
* [T] [A third Brownian family and all the mean coefficients][T], §2.
* [V] [A recovery window for small complexes][V], Theorem 1.

[AHLM]: https://arxiv.org/pdf/cs/0211025#page=13
[KMMS]: https://arxiv.org/pdf/1903.08625#page=5
[May]: https://webdiis.unizar.es/~elvira/publicaciones/ipl02.pdf#page=2
[Ta]: https://arxiv.org/pdf/nlin/0212001#page=7
[H]: the-information-in-a-reuse-budget.md
[K]: a-fixed-reuse-budget.md
[Q]: polynomial-reuse.md
[T]: a-third-brownian-family-and-all-mean-coefficients.md
[V]: a-recovery-window-for-small-complexes.md
