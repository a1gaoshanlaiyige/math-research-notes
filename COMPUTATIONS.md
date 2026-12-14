# 正文中的计算附录

[复算记录](REPRODUCE.md) · [全部原稿](CATALOG.md)

本批 52 份稿件共有 54 段标作 Python 或 JavaScript 的代码。下面链接到相应源行。各段已按文中衔接方式在独立进程中运行，均正常退出。含断言的程序通过了执行到的断言。仅打印数据或定义函数的代码不因此获得数学证明。

有两处需要组合运行。

- [105 与 210 的首次失败](cyclotomic/first-holes-105-and-210.md)先用附录 A 生成相位清单，再把标准输出交给附录 B。分母 2 到 15 的 14 行与稿内逐项一致，16 到 28 的统计均为零。
- [两条标记线](cyclotomic/two-marks.md)的两段是对[五种价格的附录](cyclotomic/five-prices.md)的替换指令。按正文修改副本后，分母 3 时两种三元组各出现 4 次，分母 4 时为空。

使用 Python 3.12、NumPy、SciPy、SymPy、mpmath 和 Node.js 24。涉及数值求解的步骤应对照各文中的取整、复核和误差要求。

| 稿件 | 源代码 |
| --- | --- |
| [Commutation and the last plateau of a group tensor](arithmetic-tensors/commutation-and-the-plateau.md) | [Python L207–228](arithmetic-tensors/commutation-and-the-plateau.md?plain=1#L207-L228) |
| [An exact plateau from one commutator](arithmetic-tensors/one-commutator-plateau.md) | [Python L139–202](arithmetic-tensors/one-commutator-plateau.md?plain=1#L139-L202) |
| [The last plateau of the Heisenberg tensor](arithmetic-tensors/the-heisenberg-plateau.md) | [Python L190–249](arithmetic-tensors/the-heisenberg-plateau.md?plain=1#L190-L249) |
| [Two groups of order $p^3$: the same first variation, different prices](arithmetic-tensors/two-groups-of-order-p-cubed.md) | [Python L170–179](arithmetic-tensors/two-groups-of-order-p-cubed.md?plain=1#L170-L179) |
| [A fifth circle for one-sided triangles](combinatorics/a-fifth-circle-for-one-sided-triangles.md) | [Python L128–192](combinatorics/a-fifth-circle-for-one-sided-triangles.md?plain=1#L128-L192) |
| [BCK non-redundancy is not linear](combinatorics/bck-is-not-linear.md) | [Python L157–184](combinatorics/bck-is-not-linear.md?plain=1#L157-L184) |
| [占盒问题：只告诉你每个球落在哪一半](combinatorics/conditioning-on-one-bit-in-the-occupancy-problem.md) | [Python L196–229](combinatorics/conditioning-on-one-bit-in-the-occupancy-problem.md?plain=1#L196-L229) |
| [Counting the first negative level](combinatorics/counting-the-first-negative-level.md) | [Python L367–467](combinatorics/counting-the-first-negative-level.md?plain=1#L367-L467) |
| [Finite certificates for essential triangles on a surface](combinatorics/finite-certificates-for-essential-triangles.md) | [Python L146–322](combinatorics/finite-certificates-for-essential-triangles.md?plain=1#L146-L322) |
| [How far the mirror bound is sharp at a birthday collision](combinatorics/how-far-the-mirror-bound-is-sharp-at-a-birthday-collision.md) | [Node.js L293–404](combinatorics/how-far-the-mirror-bound-is-sharp-at-a-birthday-collision.md?plain=1#L293-L404) |
| [Multiple caps on a five-cycle](combinatorics/multiple-caps-on-a-five-cycle.md) | [Python L257–347](combinatorics/multiple-caps-on-a-five-cycle.md?plain=1#L257-L347) |
| [偶校验平台后的第一段斜率](combinatorics/the-first-rising-segment-after-the-parity-plateau.md) | [Python L240–340](combinatorics/the-first-rising-segment-after-the-parity-plateau.md?plain=1#L240-L340) |
| [The projective triangle polynomial](combinatorics/the-projective-triangle-polynomial.md) | [Python L310–472](combinatorics/the-projective-triangle-polynomial.md?plain=1#L310-L472) |
| [The second coefficient at one birthday collision](combinatorics/the-second-coefficient-at-one-birthday-collision.md) | [Node.js L214–277](combinatorics/the-second-coefficient-at-one-birthday-collision.md?plain=1#L214-L277) |
| [少查两行：偶校验平台的精确右端](combinatorics/two-hidden-rows-and-a-sharp-parity-plateau.md) | [Python L224–269](combinatorics/two-hidden-rows-and-a-sharp-parity-plateau.md?plain=1#L224-L269) |
| [First holes at orders 105 and 210, and along both prime families](cyclotomic/first-holes-105-and-210.md) | [Node.js L206–312](cyclotomic/first-holes-105-and-210.md?plain=1#L206-L312) · [Python L316–491](cyclotomic/first-holes-105-and-210.md?plain=1#L316-L491) |
| [Five prices for the positive first hole on a cone of nearby primes](cyclotomic/five-prices.md) | [Python L239–315](cyclotomic/five-prices.md?plain=1#L239-L315) |
| [A volume-two face and the normality of cyclotomic polytopes](cyclotomic/normality.md) | [Python L115–163](cyclotomic/normality.md?plain=1#L115-L163) |
| [Interior holes and seminormality of cyclotomic polytopes](cyclotomic/seminormality.md) | [Python L122–177](cyclotomic/seminormality.md?plain=1#L122-L177) |
| [210 阶圆分格：加入所有负列后，次数 13 的见证仍不可分解](cyclotomic/signed-210-degree-thirteen.md) | [Python L72–122](cyclotomic/signed-210-degree-thirteen.md?plain=1#L72-L122) |
| [At most ten lines: the signed first hole without prime separation](cyclotomic/ten-lines-signed.md) | [Python L205–276](cyclotomic/ten-lines-signed.md?plain=1#L205-L276) |
| [The two-block signed margin problem has minimum 36](cyclotomic/two-block-minimum.md) | [Node.js L90–132](cyclotomic/two-block-minimum.md?plain=1#L90-L132) |
| [105 与 210 阶圆分格：同为次数 12，为什么要换一个点？](cyclotomic/two-degree-twelve-witnesses.md) | [Python L65–162](cyclotomic/two-degree-twelve-witnesses.md?plain=1#L65-L162) |
| [Two marked lines and the exceptional nine-line patterns](cyclotomic/two-marks.md) | [Python L345–347](cyclotomic/two-marks.md?plain=1#L345-L347) · [Python L351–356](cyclotomic/two-marks.md?plain=1#L351-L356) |
| [A four-excursion test for the marked germ of a convex billiard](dynamical-systems/a-four-excursion-test-for-the-marked-germ-of-a-convex-billiard.md) | [Node.js L652–683](dynamical-systems/a-four-excursion-test-for-the-marked-germ-of-a-convex-billiard.md?plain=1#L652-L683) |
| [A Lamé spectrum for elliptic billiard comparisons](dynamical-systems/a-lame-spectrum-for-elliptic-billiard-comparisons.md) | [Python L365–429](dynamical-systems/a-lame-spectrum-for-elliptic-billiard-comparisons.md?plain=1#L365-L429) |
| [An arbitrarily sparse family of maximal stars determines every noncircular ellipse locally](dynamical-systems/an-arbitrarily-sparse-family-of-maximal-stars-determines-every-noncircular-ellipse-locally.md) | [Python L473–529](dynamical-systems/an-arbitrarily-sparse-family-of-maximal-stars-determines-every-noncircular-ellipse-locally.md?plain=1#L473-L529) |
| [High-order odd relations for twenty and forty edges](dynamical-systems/high-order-odd-relations-for-twenty-and-forty-edges.md) | [Python L266–502](dynamical-systems/high-order-odd-relations-for-twenty-and-forty-edges.md?plain=1#L266-L502) |
| [The critical order 39/40 for a twelve-edge polygon paired with eight or twenty-four edges](dynamical-systems/the-critical-order-39-over-40-for-twelve-edges-paired-with-eight-or-twenty-four.md) | [Python L353–478](dynamical-systems/the-critical-order-39-over-40-for-twelve-edges-paired-with-eight-or-twenty-four.md?plain=1#L353-L478) |
| [Finite p-groups violating the Ingleton inequality](information-theory/finite-p-groups-violating-the-ingleton-inequality.md) | [Python L79–111](information-theory/finite-p-groups-violating-the-ingleton-inequality.md?plain=1#L79-L111) |
| [Fixed score bins in a rare feedback event](information-theory/fixed-score-bins-in-a-rare-feedback-event.md) | [Python L282–335](information-theory/fixed-score-bins-in-a-rare-feedback-event.md?plain=1#L282-L335) |
| [One cut or two in a rare feedback event](information-theory/one-cut-or-two-in-a-rare-feedback-event.md) | [Python L417–445](information-theory/one-cut-or-two-in-a-rare-feedback-event.md?plain=1#L417-L445) |
| [Counting the fully faithful orders of binary jet algebras](k-theory/counting-fully-faithful-binary-jets-v2.md) | [Node.js L204–269](k-theory/counting-fully-faithful-binary-jets-v2.md?plain=1#L204-L269) |
| [The first useful transfer on the genus-five pair](k-theory/first-useful-transfer-on-the-genus-five-pair.md) | [Node.js L191–254](k-theory/first-useful-transfer-on-the-genus-five-pair.md?plain=1#L191-L254) |
| [Genus eight after taking quotients, and examples in every genus at least 25](k-theory/genus-eight-after-normalizer-quotients.md) | [Node.js L132–226](k-theory/genus-eight-after-normalizer-quotients.md?plain=1#L132-L226) |
| [Genus sixteen is the first collision for tame cyclic three-point covers](k-theory/genus-sixteen-three-point-minimum.md) | [Node.js L86–187](k-theory/genus-sixteen-three-point-minimum.md?plain=1#L86-L187) |
| [The last fully faithful binary jet, and the density of good orders](k-theory/the-last-fully-faithful-binary-jet.md) | [Node.js L122–136](k-theory/the-last-fully-faithful-binary-jet.md?plain=1#L122-L136) |
| [One large-prime band for every fixed pair](number-theory/one-large-prime-band-for-every-fixed-pair.md) | [Node.js L175–191](number-theory/one-large-prime-band-for-every-fixed-pair.md?plain=1#L175-L191) |
| [One shared relation and the cost of sparsity](number-theory/one-shared-relation-and-the-cost-of-sparsity.md) | [Node.js L98–106](number-theory/one-shared-relation-and-the-cost-of-sparsity.md?plain=1#L98-L106) |
| [Simultaneously primitive for three divisor weights](number-theory/simultaneously-primitive-for-three-divisor-weights.md) | [Node.js L89–98](number-theory/simultaneously-primitive-for-three-divisor-weights.md?plain=1#L89-L98) |
| [The two extreme phases of primitive weird pairs](number-theory/the-two-extreme-phases-of-primitive-weird-pairs.md) | [Node.js L120–143](number-theory/the-two-extreme-phases-of-primitive-weird-pairs.md?plain=1#L120-L143) |
| [A cubic pencil and four elementary divisors](pro-p/congruence-towers/cubic-pencil-at-the-first-four-levels.md) | [Python L183–202](pro-p/congruence-towers/cubic-pencil-at-the-first-four-levels.md?plain=1#L183-L202) |
| [A 2048-coordinate certificate at half rank](tate/a-2048-coordinate-certificate-at-half-rank.md) | [Node.js L76–108](tate/a-2048-coordinate-certificate-at-half-rank.md?plain=1#L76-L108) |
| [A cubic extension can have the full square-root cost in dimension prime to three](tate/coprime-cubic-full-jump.md) | [Node.js L383–434](tate/coprime-cubic-full-jump.md?plain=1#L383-L434) |
| [An entire interval of Tate source powers over one endomorphism field](tate/full-interval-on-one-endomorphism-field.md) | [Node.js L389–468](tate/full-interval-on-one-endomorphism-field.md?plain=1#L389-L468) |
| [A cubic extension of a geometrically simple abelian variety](tate/geometrically-simple-cubic-amplification.md) | [Node.js L186–240](tate/geometrically-simple-cubic-amplification.md?plain=1#L186-L240) |
| [A quadratic jump in every characteristic, without a product decomposition](tate/geometrically-simple-quadratic-all-characteristics.md) | [Node.js L260–318](tate/geometrically-simple-quadratic-all-characteristics.md?plain=1#L260-L318) |
| [A square-root jump in odd dimension](tate/odd-dimension-nonsolvable-jump.md) | [Node.js L416–553](tate/odd-dimension-nonsolvable-jump.md?plain=1#L416-L553) |
| [The complete rank transition for abelian Tate source powers](tate/rank-transition.md) | [Node.js L359–414](tate/rank-transition.md?plain=1#L359-L414) |
| [Switch circuits and their shadows](tate/switch-circuits.md) | [Node.js L251–289](tate/switch-circuits.md?plain=1#L251-L289) |
| [The exact quadratic laws for three relations](tate/three-relations-exact.md) | [Node.js L236–282](tate/three-relations-exact.md?plain=1#L236-L282) |
| [A cubic jump with just two simple factors](tate/two-factor-cubic-amplification.md) | [Node.js L203–246](tate/two-factor-cubic-amplification.md?plain=1#L203-L246) |
