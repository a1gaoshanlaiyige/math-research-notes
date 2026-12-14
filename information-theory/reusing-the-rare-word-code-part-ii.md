# Reusing the rare-word code, Part II
## Interference and the final list

*Research draft; proposed proof, not externally reviewed or formalized. This continues [Part I, §§1–7](reusing-the-rare-word-code.md). Notation, references and equation numbers continue without change.*

### 8. How much interference passes to the next window?

Fix the public tree but average over one message's path assignments and private endings. Our reference experiment generates outputs by $`Q`$ except on the adjusted gaps, where it uses (12). It follows the **same** detector on those outputs, recording all reports and guards. Write $`\mathbb E_{\rm ref}`$ for expectation including initial random public trees as well. Up to state $`t`$ the likelihood ratio of any compatible fixed assignment to the reference is exactly $`e^{S_t}`$ by singularity; all other assignments have ratio zero. Thus
$$
 Z_t=e^{S_t}\Pr_{\rm assignment}\{\text{compatible through }t\}
                                                                    \tag{31}
$$
is the true prefix density for that tree against the reference. This remains valid at stopping states, by summing over disjoint prefix events. In particular (19) bounds the **first** moment integrated over an entry interval. For interference we will need a second moment, but one that is allowed to grow.

At a record let $`X_l`$ be the normalized mass of compatible saved vertices of tag $`l`$, that is, the sum of their masses times $`e^{S_s}`$. Put
$$
 \mathcal B_s=
 \begin{cases}
 Z_s=X_o+X_r,&\text{ring},\\
 X_o+p^{-1} X_r,&\text{no ring},
 \end{cases}
 \quad
 m_i=\sqrt n\,\mathbb E_{\rm ref}[\mathcal B_s^2 W_s\,
                                 1_{\{\text{window }i\text{ reached}\}}].
                                                                    \tag{32}
$$
At the root use $`\mathcal B_n=1`$ and $`m_0=\sqrt n K_n(x_n)`$. Take $`i`$ to be the incoming window. Given the previous record with its saved masses, generate its reference gap to $`T`$ ignoring the guard for the moment. Do **not** draw the new public edges yet. Put $`U=1`$ at the root, and use
$$
    U=Z_s \quad\text{after a ring},\qquad
    U=X_o L_o+X_r L_r\quad\text{after no ring},                       \tag{33}
$$
where $`L_l`$ is the output likelihood of the gap law specified by tag $`l`$ relative to its reference, on the given gap outputs. The formula for $`U`$ is an average over fresh edges, not the density for the realized tree. It holds on partial gaps also, using the corresponding partial likelihoods. Keep surviving entries only and regard $`U`$ as zero on other paths below. Then
$$
 \begin{split}
 \sqrt n\,\mathbb E_{\rm ref}[U\,1_{\{x_T\in[y,y+1]\}}]
                     &\le L_* e^{N^{-4}y^2/T},\\
 \sqrt n\,\mathbb E_{\rm ref}[U^2\,1_{\{x_T\in[y,y+1]\}}]
                     &\le C_1 m_{i-1}e^{N^{-4}y^2/T}.
 \end{split}                                                        \tag{34}
$$
For the first line use the exact averaged prefix identity (31) and (19). A gap edge starts with an arbitrary saved vertex and its independent draws depend on the previous tag only on no ring. Since the guard is decided by reference outputs, averaging next-level edges on a surviving prefix gives exactly $`U`$. For the second line, (16) suffices at the root and after a ring. For a no-ring partition gap, $`L_l\le1/p_l`$ by the defining bounded density. For a no-ring shift gap, $`L_o=1`$ but $`L_r`$ is not pointwise bounded. Instead $`L_r^2`$ times the gap reference has mass
$$
       (1+\delta_J^2)^{s-T}\le N^{1-u}\le p^{-2}.
$$
After normalization its letters have law proportional to $`Q(1+\delta_J D_-)^2`$. The normalized score sum still has mean $`O(h)`$, since $`Q(AD_-)=0`$, and variance comparable to $`s`$. Thus (14) and the wide-weight argument in (16) still apply. Bounding the two squared terms separately proves (34). No information about future gap outcomes was inserted into the earlier record.

**Likelihoods within the new window.** Generate an auxiliary continuation from $`T`$ with independent reference letters $`Q`$ through zero, using ordinary score throughout. This continuation agrees with the reference up to the first ring or no-ring record. In this experiment write $`L_{j,l}(v')`$ for the likelihood against $`Q`$ of the first $`v'`$ outputs on a stage following tag $`l`$ at level $`j`$. Use these likelihoods only up through the end of stage $`J`$, so $`1\le j<J`$. Define $`F_j(v')=\sum_l p_l L_{j,l}(v')`$. Multiply these factors in time, completing earlier factors and including only the currently observed part of the last one. The resulting running product $`F(t)`$ starts at one, and is a nonnegative martingale. Denote its maximum, including the initial value, by $`F_*`$. We will also use the deliberately crude product
$$
        P=\prod_{j=1}^{J-1}\left(1+\sum_l \max_{v'}L_{j,l}(v')\right).
$$
Uniformly under the auxiliary continuation,
$$
               E F_*^2\le C_1,\qquad E P^8\le N^{100J},
                  \qquad F_*\le P.                                   \tag{35}
$$
In partition mode $`F_j=1`$ identically and $`L_{j,l}\le 1/p_l`$. In shift mode the rare likelihood at a completed stage has second moment at most $`N^{1-u}`$. The terminal product of the mixtures thus has second moment at most $`\exp(Jp^2 N^{1-u})=O(1)`$ by (6). Use Doob's inequality. Each completed rare likelihood has eighth moment at most $`\exp((28+o(1))h)`$ by the bounded Taylor expansion of $`Q(1+\delta_jD_-)^8`$. Another application of Doob and independence of disjoint stages gives (35). In particular $`N^{100J}\le \exp(10^{-4}N)\le n^{0.0001}`$. The bound for $`F_*^2`$ permits extension 2 of (18) without a loss in $`N`$.

**Conditional variances.** Given the incoming reference history including earlier public draws through the preceding record, fix the auxiliary outputs for this window. Reveal the new tree one level at a time, independently of these auxiliary outputs. Write $`\mathbf E`$ for averaging the new tree, and $`\mathbf E_{j-1}`$ for conditioning also on its first $`j-1`$ levels. On a prefix of stage $`j`$ let $`Z_{j,l}(t)`$ be the mass of compatible children of tag $`l`$ multiplied by $`e^{S_t}`$, deleting all descendants of a completed vertex of tag $`l'`$ at level $`k<j`$ if $`S_{t_k}\ge\lambda_k^{l'}`$. Set
$$
 X_{j,l}=1_{\{S_{t_j}<\lambda_j^l\}} Z_{j,l}(t_j),\qquad
 U_1(t)=U,\qquad
 U_j(t)=\sum_l X_{j-1,l} L_{j-1,l}(t_{j-1}-t)\quad (j>1).
$$
As in [E, §5], the masks do not delete any path compatible with silence. A previously reached rare gate in a completed stage without a ring had no compatible rare child there; an ordinary gate ended the window. At an actual first rare ring $`Z_s=Z_{j,o}(s)+Z_{j,r}(s)`$, at an actual first ordinary ring $`Z_s=Z_{j,o}(s)`$ only, and at an actual no-ring record $`X_l=X_{J,l}`$.

For a full or partial edge the chance of matching the given outputs is the edge's relative likelihood times the exponential of the negative score increment on the edge, by singularity. This covers **the joint first edge**, whose match probability contains the previous gap likelihood from (33) and the independent stage-one multiplier. Thus at each prefix the two tag masses are conditionally independent and satisfy
$$
 \mathbf E_{j-1} Z_{j,l}(t)=p_l U_j(t),\qquad
 \operatorname{Var}_{j-1} Z_{j,l}(t)\le
                 (e^{S_t}/n_j^l)p_l U_j(t),\qquad
 \mathbf E U_j(t)\le U F(t).                                        \tag{36}
$$
The variance bound sums independent weighted indicators; the last bound follows by induction dropping masks in the conditional means. These formulas apply before restricting to a first ring, which could depend on both tag groups.

Define $`E_{j,l}=X_{j,l}-\mathbf E_{j-1}X_{j,l}`$ and
$$
       \mathcal A_{<j}=P\sum_{k<j,l}|E_{k,l}|,\qquad
       \mathcal A_{\le J}=P\sum_{k\le J,l}|E_{k,l}|.
$$
Inducting through the linear recursions with masks bounded by one gives
$$
 U_j(t)\le U F(t)+\mathcal A_{<j},\qquad
 \mathcal B_{t_J}\le 2 U F(t_J)+2p^{-1}\mathcal A_{\le J}
                                  \quad\text{on no ring}.             \tag{37}
$$
In fact a centered error is multiplied first by its individual likelihood and thereafter by a product of mixture likelihoods, dominated by $`P`$. For the no-ring inequality the final two mean multipliers sum to $`1-p+p^{-1}p\le2`$. Keeping the small factors $`p_l`$ on the means here is essential.

### 9. Why centered errors from completed stages are small

In this section use the auxiliary output continuation of §8, and average its law together with the incoming reference history and the new public draws. We denote this combined expectation by $`\mathbb E_{\rm aux}`$. For each $`j,l`$ let $`\mathcal I_{j,l}`$ be the set of $`t`$ in stage $`j`$ passing the candidate interval test of §4, with no selection among them. For some fixed $`\beta>0`$,
$$
 \sqrt n\,\mathbb E_{\rm aux}\left[
      \sum_{j,l}\sum_{t\in\mathcal I_{j,l}} J_t\,\mathcal A_{<j}^2
       +p^{-2}J_{t_J}\mathcal A_{\le J}^2\right]
                              \le D^{(i)} n^{-\beta}.                 \tag{38}
$$
In particular, there is **no factor $`m_{i-1}`$ on the right**. To prove this, at a completed stage $`k`$ of tag $`l'`$ use (10), (36) and the mask to obtain
$$
    \mathbf E E_{k,l'}^2\le
      2D^{(i)}\, U P\,\exp(-\sigma|x_{t_k}-w_{l'}\sqrt{t_k}|).
                                                                         \tag{39}
$$
Here we bounded the masked exponential $`1_{\{S_{t_k}<\lambda\}}e^{S_{t_k}-\lambda}`$ by a two-sided exponential. After squaring the sum in (37) by Cauchy–Schwarz it suffices to integrate $`U P^3`$ times the exponential in (39), the indicated Gaussian weight and any candidate interval. Factors polynomial in $`J,p^{-1}`$ cost at most fixed powers of $`H`$.

For a later candidate $`j>k`$ and fixed $`t`$ put $`Y_{\rm mid}=x_t-x_{t_k}`$, which in the auxiliary experiment uses $`t_k-t`$ independent centered increments. Integrate $`x_T`$ first by the **first** line of (34). As in (18), the factor $`J_t`$ on the candidate interval leaves a bound
$$
 \frac{C_1}{\sqrt t}e^{-c_1 d_t^2/t}
 E\!\left[
  P^3 \exp(C_1 N^{-4} Y(t)^2/T)
       \exp(-\sigma |d_t-Y_{\rm mid}-w_{l'}\sqrt{t_k}|)
       \right],                                                     \tag{40}
$$
where $`Y(t)=x_t-x_T`$. All fixed powers of the middle exponential inside the expectation have uniformly bounded mean eventually by bounded centered increments. If $`t\le t_k/2`$, the last exponential has fourth moment $`O(1/\sqrt{t_k})`$ by the unit-interval bound on $`Y_{\rm mid}`$ and summation over unit intervals. By Hölder with exponents $`2,4,4`$ and (35), the expectation in (40) is $`O(n^{0.0001}t_k^{-1/8})=O(n^{-0.06})`$. If $`t>t_k/2`$ we have $`t_j\le 2N^{-12}t_k`$ and $`d_t\ge c_1t`$; this gives exponential decay in $`n^{1/2}`$ even without the last factor. Summing uses the mesh estimate of (18).

At the deterministic final level replace the candidate interval by unit intervals in $`x_{t_J}`$ and sum with $`J_{t_J}`$. For $`k<J`$ the same proof applies to each interval with $`t=t_J`$, using its lower endpoint in place of $`d_t`$. For $`k=J`$, after integrating $`x_T`$ the extra exponential directly localizes the sum to bounded total interval weight times $`O(1/\sqrt{t_J})`$, using that the $`O(N^{-4})`$ correction to the Gaussian is absorbed. The remaining expectation is at most $`C_1n^{0.0001}`$ by (35) and the bounded exponential moment. This proves (38), for instance with $`\beta=0.02`$ after all polynomial factors. It is important here that (39) follows from a conditional **variance**, not from the square of a propagated upper bound on the mass.

### 10. Separating affordable collisions from false reports

We claim
$$
        m_i\le C_1 m_{i-1}+ C_1 D^{(i)} h^{1/8},
       \qquad m_i\le C_2 D^{(i)}h^{1/8}.                              \tag{41}
$$
These are reference second moments, distinct from the true weights of §5. The second estimate follows from the first since $`D^{(i)}/D^{(i-1)}=h^{10}`$, with $`D^{(0)}=1`$.

On a no-ring record use (37), (38), and extension 2 of (18) with $`F_*^2`$ and the **second** line of (34). The contribution is $`O(m_{i-1})+O(D^{(i)}n^{-\beta})`$. At rings, split each tag mass into its conditional mean and centered term using the inequality $`(a+b)^2\le2a^2+2b^2`$. For the means coming from $`\mathcal A_{<j}`$, (38) again suffices. For the other means we charge $`U^2 F(s)^2`$ on the actual first ring. For nonclose rings use (18) with extension 2 and (34), costing $`O(m_{i-1}J e^{-c_1L_0^2 h})=o(m_{i-1})`$. For close rings a sum over candidate intervals would waste a factor potentially as large as $`1/p`$. Instead note that in the auxiliary silent continuation the conditional expectation of
$$
                    \psi_0=h^{-1}1_{\{0\le\sigma x_0\le h\}}
$$
given such a prefix is at least $`c_1 K_s`$ by [G, (8)]. Indeed the continuation has $`s`$ iid reference letters, $`|z_s|\le L_2\sqrt h`$ and $`s\ge n^{1/2}`$, so the tilted interval estimate there has relative error $`o(1)`$ even in the lattice case. At this step $`F(s)`$ includes only the observations up to $`s`$ and is prefix measurable; neither $`\mathcal A`$ nor $`F_*`$ needs to be used before substituting the terminal test. Having substituted it, bound $`F(s)^2`$ by $`F_*^2`$ and sum disjoint actual first-ring events of this window on the auxiliary path. This costs at most
$$
             C_1\sqrt n\,\mathbb E_{\rm aux}[U^2 F_*^2\psi_0]
                                      \le C_1 m_{i-1}
$$
by (34), (35) and the terminal part of extension 2. There is no fresh decision in this comparison between the first ring and the end of the auxiliary continuation.

For the squared centered terms of the **current** stage, drop the first-ring restrictions after splitting, charging only the actual tag groups that could contribute. At a rare candidate $`e^{S_t}/n_j^r\le C_1 D^{(i)}`$, whereas $`e^{S_t}/n_j^o\le C_1e^{-\sigma(w_o-w)\sqrt{t_j}}`$. At an ordinary candidate only the ordinary tag mass contributes and its ratio is bounded. By (36) the averaged variance terms are bounded by $`C_1 p D^{(i)} U F(t)`$ at a rare candidate, and $`C_1 U F(t)`$ at an ordinary one. Now the **first** line of (34), (18), and (35) bound their total normalized weight by
$$
 C_1 J [pD^{(i)}\overline\Phi(w)+\overline\Phi(w_o)]
        + C_1 J(1+pD^{(i)})e^{-c_1 L_0^2h}
                          \le C_1 D^{(i)} h^{1/8}.
$$
The replacement of the actual reference by auxiliary outputs through each first report is valid because the two experiments agree up to that report and use the same earlier public levels. The enlarged candidate sums are taken only on auxiliary paths. This proves (41).

Finally, at an actual first rare ring in this window with an ordinary true tag, the prefix probability for that tag relative to the reference is $`Z_{j,o}(t)`$ at the crossing. A rare witness means $`Z_{j,r}(t)\ge D^{(i)}`$. Conditional on prior levels and auxiliary outputs, bound the mass of these false reports at a potential rare crossing by
$$
   \mathbf E_{j-1}\!\left[Z_{j,o}(t)
                 1_{\{Z_{j,r}(t)\ge D^{(i)}\}}\right]
                        \le \frac{p}{D^{(i)}} U_j(t)^2,               \tag{42}
$$
using conditional independence in (36). Use (37), (38), (34) and (18) with $`F_*^2`$. Summing with $`K_t`$, the normalized **true** weight of false reports is at most
$$
       C_1\frac{p}{D^{(i)}}\left(
           J \overline\Phi(w)m_{i-1}+D^{(i)}n^{-\beta}\right)
       \le C_1 h^{1/4-10}+O(n^{-\beta})=o(1)                          \tag{43}
$$
uniformly in $`i`$, also for $`i=1`$ by $`m_0=O(1)`$. This completes (25) and hence (28). The growing witness threshold in (10) is what makes (43) compatible with (41).

### 11. The final list and maximal error

Use the full adaptive reference through the final state, and let
$$
                   \psi_1=e^{R-S_0}1_{\{S_0\ge R\}} .
$$
We show
$$
         \sqrt n\,\mathbb E_{\rm ref}[Z_0^2\psi_1]
                       \le C_1 m_B+o(1).                             \tag{44}
$$
If no guard ever fired, the last record has no further public children. The ending is privately assigned. After a ring $`Z_0=Z_s`$ since the new mixture gives the reference itself; at a no-ring record it is the expression (33) with the full final gap likelihoods. At a close ring the conditional expectation of $`\psi_1`$ is $`O(K_s)`$ by [G, (8)]. For the other records repeat the argument for (34) on the gap to zero with unit bins $`y\le x_0<y+1`$, $`y=0,1,2,\ldots`$, weighting by $`e^{-\sigma y}`$. Use (14) directly for each bin, with normalized squared rare law in the shift case. For $`x_s\le0`$ this gives $`O(J_s)`$ times the squared record envelope. For $`x_s>0`$ split at $`y=x_s/2`$: the upper range has an exponentially decaying factor in $`x_s`$, also bounded by $`C_1e^{-c_2 x_s^2/s}`$ since $`x_s\le C_1s`$ on these records. This last bound follows from (11) at a nonclose ring or the unreached ordinary threshold at $`t_J`$ on no ring. We may shrink $`c_2`$ from the start. This proves the desired contribution on paths without a guard.

At a guard firing at $`t\ge T`$, the privately assigned ending has mixture $`Q`$, so $`Z_0=Z_t`$. Given the prefix, $`x_t\ge c_1t`$ gives $`E_{\rm ref}(\psi_1\mid\text{prefix})\le C_1 e^{-c_1 t}`$ by bounded concentration. We spell out why even the crude **unweighted** mass estimate suffices here. Averaged second moments of the saved envelopes and of the density at a guard, with their respective path indicators, are bounded by $`\exp(C_1(1+H)^4)`$. One proof iterates as follows.

* Given the preceding record and auxiliary gap outputs, a guard time in that gap is specified without inspecting any child. The partial version of (33) is the mean of the two masses summed; as in (36) their total variance is at most $`C_1 D^{(i)}`$ times that mean, by the bounded overshoot at the incoming rare threshold. At a surviving gap end use the full (33). In either case the integrated second moment of this **mean** is at most $`C_1\mathcal B_s^2`$ for a full deterministic gap, by the calculation in (34) without an interval restriction. For the partial version one can pay an extra factor $`n`$ by summing the same bound over all possible times. This gives a bound $`C_1 n(1+D^{(i)})(1+\mathcal B_s^2)`$ for that guard's second moment conditional on the preceding record.
* Within a surviving window, for fixed auxiliary outputs, (36) at a completed masked stage or on the relevant tag groups at a candidate has ratio $`e^{S_t}/n_j^l\le C_1 D^{(i)}`$ whenever the mass is retained. The conditional second moment of its normalized mass is bounded by $`C_1(1+D^{(i)})(1+U_j(t)^2)`$. From (39), (37), or their direct conditional-mean recursion, integrating all fresh draws costs at most
$$
     C_1 n (1+J)^3 p^{-2}(1+D^{(i)})^2 E[P^4](1+U^2)
$$
for the record's second moment given the gap. Indeed each squared earlier error is bounded by $`2D^{(i)} U P`$ after tree averaging; charge the squared sum with $`P^2`$ as in §9, now dropping its localization. One may sum all candidate times, at most $`2n`$ counting both types, and use (37) for no ring.
* The full-gap $`U^2`$ estimate in the first step and (35) now iterate over at most $`B\le H`$ windows. All factors above have logarithm $`O((1+H)^2)`$, proving the stated crude estimate, even after summing guard locations.

Since every guard has $`t\ge n^{1/2}`$, this proves its negligible contribution to (44), including the factor $`\sqrt n`$.

Given the output and the tree, a different message is compatible with probability $`e^{-S_0}Z_0`$ by (31), independently of the true assignment. The decoder returns compatible messages, truncating to $`d`$ by a fixed order. On own success $`S_0\ge R`$ use Markov's inequality on the count of compatible competitors. Integrating the density of the true prefix, now the full observation, the average charge for having at least $`d`$ competitors on that event is bounded by
$$
 \frac{M}{d} e^{-R}\mathbb E_{\rm ref}[Z_0^2\psi_1]
     \le \frac{e^{-\ell_*}}{\sqrt n}
                       \left(C_1 D^{(B)} h^{1/8}+o(1)\right)
                                 = o(1/\sqrt n)                       \tag{45}
$$
by (9), (41), (44). The factor $`\ell_*`$ was reserved **once** in the entire message, not once for each candidate path.

To finish, fix $`\eta>0`$, put $`z=\Phi^{-1}(\varepsilon)`$ and take
$$
       M=\left\lfloor d\,\exp\{nC+\sigma\sqrt n z+
                             (g_*-\eta)Bh-\ell_*\}\right\rfloor .
$$
Then $`\Phi(z_n)=1-\varepsilon-(g_*-\eta)\varphi(z)Bh/(\sigma\sqrt n)+o(Bh/\sqrt n)`$. By (27)–(28) and (45) each message's error is bounded above by
$$
             \varepsilon-\frac{\eta\varphi(z)Bh}{\sigma\sqrt n}
                   +o(Bh/\sqrt n)+\text{a nonnegative charge}
$$
with the last charge of outer mean $`o(Bh/\sqrt n)`$. Markov's inequality gives a deterministic realization with at least half the messages meeting the target. Delete the others without changing the tree used for gates, the thresholds, or the surviving transmissions. Removing competitors cannot hurt the retained messages. The losses $`\log 2`$ and $`\ell_*`$ are $`o(Bh)`$. Using the no-feedback $`O(1)`$ comparison in [P] and letting $`\eta`$ decrease to zero proves the two lower bounds from (4) and hence (2).

In (3), even returning all previous observations at every chosen event makes no difference to this leading coefficient compared with returning no payload at all. The protocol still uses the time information in those empty events. The proof does not provide an efficient implementation; the branching trees and detector here serve as a coding existence argument.
