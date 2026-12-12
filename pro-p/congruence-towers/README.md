# 同余商中的持久有限类 / Persistent classes in congruence towers

**先看一个反常的例子。** 对每个素数 p，可以构造一个十维、一致的二步幂零 pro-p 群 G。它本身的二阶连续同调在除去交换对生成的环面类之后为零，但它的每个非交换幂商在做同样的商之后都不为零。甚至可以让后面的每层都是同一个 $`C_{p^s}`$。这和逆极限为零并不矛盾：层与层之间的映射是乘 p，不是恒等。

关键在于两种看似相同的操作。对一个 Lie 格 L，把所有括号的和一起饱和，得到 $`\bar Y`$；把每条单括号所在的直线分别饱和，再相加，得到 S。有限商里多出来而无法兼容提升的部分，最终恰是 $`\bar Y/S`$。

**读法。** 四篇均为研究手稿，不是已发表的定论。有限层例子可从第一篇第 5 节直接读起；群与 Lie 的一般比较在最后一篇证明。素数 2 的修正不可略去。

1. [Persistent finite-level classes with zero inverse limit](persistent-classes.md) **[F]**：结构定理及任意有限阿贝尔 p 群的构造。充分深时有同时分解

```math
                 B_m\simeq (B_\infty/N_m)\oplus(\bar Y/S),
                 \qquad \text{reduction}=(\text{quotient},p).
```

   分解本身不必典范。这里 $`N_m`$ 是极限对象到第 m 层的核。
2. [Ten dimensions and only one rational nilpotent algebra](nilpotent-threshold.md) **[N]**：若极限有限，在任意幂零类中出现额外部分至少要十维。十维唯一可能的有理代数是四生成元自由二步 Lie 代数。核心是研究单个括号值的 p 进闭包。
3. [Missing commutator directions and the exact range of finite-level discrepancies](missing-directions.md) **[W]**：不限制极限时最低维数降到八。固定有理代数，改变整格，额外部分所需的最少生成元数上界，恰好等于与上述闭包仅交于零的线性子空间的最大维数；界内一切有限阿贝尔 p 群都可以实现。给出十维以内的幂零分类。
4. [Schur multipliers of scaled Lie modules with torsion](schur-comparison.md) **[T]**：独立的比较证明，适用于有限生成 $`\mathbf Z_p`$ 模上的 Lie 代数，允许扭元，不限幂零类。群律按通用系数先作 BCH 缩放，尺度为 $`p^a`$，奇素数 $`a\ge1`$，二进 $`a\ge2`$。这不是说每个有限强 p 群都有这种表示。

**Dependency guide.** [T] proves the group comparison; the Lie calculation in [F] does not require it. [N] proves a rational density theorem independently and uses [F] for the congruence consequence. [W] uses the descent and pencil arguments of [N], the finite-level interpretation of [F], and the commuting-symbol rule of [T]. The dimension bounds concern nilpotent rational Lie algebras with the stated integral models, not all finite groups or arbitrary compact open subgroups.
