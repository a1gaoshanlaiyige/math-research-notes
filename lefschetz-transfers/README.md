# 三维 Lefschetz 标准猜想与非零迹对应

给定复光滑射影三维簇 $X$ 和光滑充足截面 $i:S\hookrightarrow X$，能否构造一张支配两边的图

$$
X\xleftarrow{\ p\ }Y\xrightarrow{\ q\ } S,\qquad
\dim Y=3,\quad 0<\deg p<\infty ,
$$

使 $p_*q^*i^*$ 在 $H^{2,0}(X)$ 上非零？当 $h^{2,0}(X)=1$ 时，这与 $B(X)$ 等价。二形式空间维数更大时，一般需要一组像能张满的对应，单个非零算子不够。

**研究状态。** 各篇是供核查的证明稿，未经同行评审。这里没有证明一般的 $B(X)$，也没有给出对一般 $X$ 保证成功的搜索次数上界。2026 年 12 月增补包含重新推导的稿件及新结果。各章保留各自的假设和记号。

## 从哪里开始

| 想核查的问题 | 建议阅读顺序 |
| --- | --- |
| 如何构造第一条非零迹 | [有限群与一形式](families.md) → [投影真因子与割线](pencil.md) → [任意光滑截面与最小范数](spectrum.md) |
| 对应最少需要多少张分支 | [曲线族](slope.md) → [四次 K3 几何](geometry.md) → [Hilbert 函数](q14.md) → [十次和十一次](q10addon.md) → [九次](q9.md) |
| 孤立的函数数据能否拼成一个对应 | [Witt 分量](witt.md) → [可数域与网格](countable.md) → [范数除子](norm.md) → [逐次插值](interpolation.md) |
| 如何从点集恢复曲线 | [Picoco 短证与临界分类](picoco-short.md) → [统一二次界](uniform-quadratic.md)，另见 [平面投影](projection.md) 和 [多纤维估计](quadratic.md) |
| 如何选到确知 Picard 数为一的四次 K3 | [同余类、点数与显式序列](quartic-certificate.md) → [截面的 Hodge 与 Tate 类](quartic-transfer.md) |
| 如何检验代数性 | [等权 Segre 判据](segre-line.md) · [有界变形、一形式与模二 Milnor 数据](section-tests.md) |

## 本轮补充的结论和依赖

**点集和 Gysin 核。** [短证](picoco-short.md) 用 Macaulay 增长定理与 Bigatti–Geramita–Migliore 定理逐项控制 Hilbert 函数的一阶差分。它给出 Picoco Question 1.1 的特征零互异点证明稿、临界完全交分类及张成维数修正。[统一二次界](uniform-quadratic.md) 先用次数 $O(m^{2/3})$ 的一个方程消去辅助纤维。对于任意光滑截面，若迹在二形式的 Gysin 核上非零，则 $d\ge m^2/4-O_{X,H}(m^{5/3})$。该界不适用于只在旧二形式上非零的迹。

**四次 K3。** 对 [Zheng 铅笔](https://hexagonmath.org/2612.07734v1)，[参数证书](quartic-certificate.md) 以模 5、7 的点数证明整数 $t\equiv2,17,32\bmod35$ 时 Picard 数一及完整的 $SO_{21}$ Hodge 群。由此可将下面几何篇的 $T$ 具体取为 $T_2$ 或 $T_{-3}$。证书另给出两列可递归计算、各自两两无非零超越 Hodge 态射的参数。没有使用 Zheng 的非有效例外集。

[截面篇](quartic-transfer.md) 区分基域上的 Tate 固定类与复数上的 Hodge 类。对 $t=2$、在 $\mathbf Q$ 上定义的光滑 Plücker 截面 $X$，完整线性系的函数域上泛截面的所有自乘幂满足指定基域的 Tate 满射。很一般复截面的全部自乘幂仍有行列式问题。取 $H=2A-\epsilon$、$m=1$，前 20 幂不需要外部行列式循环，采用 Zheng 的 Theorem B 所蕴含的假设 (Z) 后可推到前 542 幂。该外部假设未在本项目中独立验证。

**其他检验。** [等权 Segre 稿](segre-line.md) 用 $X\times\mathbf P^1$ 上的一个逆像分量检验 $B(X)$，当 $\dim X\le4$ 时可直接在 $X^2$ 上使用等权对角检验。[截面检验稿](section-tests.md) 给出单个混合交数有界的变形判据、任意曲面覆盖的一形式迹判据及依赖模二重建预印本的双有理不变量。这些判据都保留存在性条件。

## 有限概形、二次界和四素数证书

下列是待复核的研究稿。各篇把引用的外部输入和本文推导分开，尚未完成优先权调查。

| 研究问题 | 新稿的结论与范围 |
|---|---|
| [Picoco 的有限概形版本](picoco-schemes.md) | 对所有余长一子概形要求 Cayley–Bacharach 条件。给出任意特征的临界完全交分类。在 $a+b=l+3,\ 3\le a\le b$ 且无低于 $a$ 次的纯曲线时，长度至多 $ab+a-2$ 仍强制共面。 |
| [曲面次数与二次界](gysin-surfaces.md) | 对不能在全纯二形式上整系数地经 Gysin 分解的对应，当源与承载截面的三维簇相同时给出 $\liminf d/m^2\ge (33+12\sqrt6)/100$。证明也处理不同源。 |
| [标点模型](zheng-transfer.md)与[显式起点](gysin-effective.md) | 给出 Chow 对应等式。$N=2$、Picard 数一等假设下，$m\ge110$ 且 $d\le m^2$ 可统一分解。表中参数同一时作用是标准迹的整数倍，不同且超越 Hodge 同态为零时在全部全纯二形式上消失。 |
| [四个小素数](zheng-residues.md) | 查模 $5,7,11,13$ 的判别式平方类，覆盖 $2261/5005$ 的整数余数，给出 Picard 数一和 $\mathrm{SO}_{21}$ Hodge 群。 |
| [局部惯性](zheng-inertia.md) | 显式选出同密度的两两不同源正整数集。有理数版本另用 Zheng 的无穷远单值谱。 |
| [混合乘积极值](zheng-products.md) | 在该整数证书内，求出全正交群直积可用的最多参数数目。上界 $5005$ 时为 $503$，一般首项为 $(31723/43200)N/\log N$。给出行列式关系何时在混合乘积中出现。 |

## 从构造到标准猜想

**有限覆盖。** [有限群篇 §6](families.md) 在椭圆曲线四重积的光滑除子上取阶 24 的群商，再解消。例中 $q(X)=0$、$h^{2,0}(X)=1$，没有到正几何亏格曲面的占优有理映射。覆盖上到同一张曲面的两个映射分别取 $(x_1,x_2-x_3)$ 和 $(x_1,x_2+x_3)$，迹从零变成 $8\omega$。借中间商对任意光滑充足截面得到整对应，迹系数恰为第一投影次数的一半。

[分歧篇](ramification.md) 进一步讨论有限覆盖。对光滑三维簇间次数 $r$ 的有限 Galois 覆盖 $p$，写 $R$ 为分歧除子。若正规整充足截面满足 $2(p_*R)S^2<rS^3$，则 $p^*S$ 整。该篇还在给定几何整泛纤维的曲面纤维化时计算联合像的精确重数。

**投影的真因子。** [铅笔篇 P1](pencil.md) 让固定曲面 $P$ 与 $X$ 的泛面同时投向同一个平面。若前者的 $n$ 张分支上单值双传递，后者投影次数为 $d$，纤维积的各支配分量在一行里分别选择 $a_i$ 个点，则超越上同调上的作用满足

$$
A_i^\dagger A_j=\frac{d}{n-1}
\left(\delta_{ij}a_i-\frac{a_i a_j}{n}\right)1_{T_P}.
$$

故出现两个或更多算术分量时，每个分量都给出单射。§2 给出两个条件失效的反例。§§3–7 以割线与 Segre 三维簇的关联构造非零迹，随后计算交换铅笔参数的转移。四次 K3 取 $L=5h$ 时 $n=100$。无序点对的泛面投影次数为 $4950$，这个数的极小性只针对文中指定的投影问题。§7.1 中即使旧部分作用模二为零，完整几何 Brauer 层上仍得到非零平方零算子。

**每个正次数的光滑截面。** [范数篇 §4](spectrum.md) 用分歧除子和 Hodge 指数定理把 P4 的构造推广到任意光滑 $S_m$。在上述 $n=100$ 的例子中，对每个 $m\ge1$ 都有次数恰为 $1188m$、迹系数 $588m$ 的整对应。当 $P$ 的 Picard 数为一且 $S_m$ 很一般时，$588m$ 还是作用在整个超越部分上的最小非零算子范数。这里未证明 $1188m$ 是最低覆盖次数。

**回到 $B(X)$。** [双有理篇](birational.md) 给出从函数域和开子群到代数对应的比较与逆向构造。[高次截面篇](frontier.md) 研究固定部分、变化部分、整格和曲面纤维化。[铅笔篇附录](pencil.md) 分别用固定截面和一条铅笔、交换双参数给出存在性判据。逆向存在证明用到了所假设的逆对应，不能直接为未知的 $X$ 提供第一条非零迹。

## 另一族四次 K3 例子

此处改用 [几何篇](geometry.md) 的三维簇。令 $T$ 为 Picard 群由超平面类生成的光滑四次 K3，取 $T^{[2]}$ 中由一般非退化交替形式定义的光滑 Plücker 截面 $X$。这里 $H=2A-\epsilon$，$i:S_m\hookrightarrow X$ 为任意光滑 $mH$ 截面。设 $\gamma_m$ 是使 $\Gamma^*i^*\omega\ne0$ 的整双支配对应中第一投影次数的最小值。

| 结论 | 证明依赖 |
| --- | --- |
| 显式次数 $14m$，迹 $6m\omega$，并给出 $m\ge208$ 时的极小性 | [几何篇](geometry.md)，另见[次数间隔及分类](quartic.md) |
| $\gamma_m=14m$，$m\ge14$，另处理 $m=12,13$ | [Hilbert 函数篇 §§1–7](q14.md)，使用几何篇的低次曲线族估计 |
| 同一公式延伸到 $m=10,11$ | [补稿](q10addon.md)，使用两次线性截断、稳定域、二次和四次方程 |
| $\gamma_9=126$ 及等号情形 | [九次补稿](q9.md)，另用 $A$ 坐标的 Hilbert 函数与次数十八的特殊曲线分类 |
| 由像为三维的点对映射 $f$ 给出的整性和迹公式适用于所有 $m\ge1$、$N\ge2$，$H=NA-\epsilon$ | [标点对应篇](allstars.md)，主结论取光滑截面。这一方向本身不证明极小性 |

这条候选证明链给出的统一范围为 $m\ge9$。等号恢复的是两条标点曲线的截面。仅从这个形状不能指定唯一的点对映射，也不能认定每条极小对应都有相同迹。$1\le m\le8$ 的完整极小性仍待解决。

另有一条独立路线。[Picoco 问题的投影稿](projection.md) 提出特征零互异点情形的证明及临界完全交分类。最值得核查的是 (P8) 如何把点上的关系延拓到可约曲线，以及 (P10)–(P11) 如何在每个奇点分支消去分母。[五十次界](threshold.md) 和 [Gysin 核的二次界](quadratic.md) 原用这份候选证明。它们所需的点集结论现在也可改用 [Hilbert 函数短证](picoco-short.md)。上表中的九次界独立于它们。对一般三维簇，[曲线族篇](slope.md) 的线性范围也有独立论证。

## 有限信息能做什么

1. **给出对应，检验迹。** [有限迹检验](trace.md) 在文中假设下用 $\ell^a>\sqrt{de}$ 的一层几何 Brauer 群挠元判定作用。[两种次数](degrees.md) 区分第一投影次数、另一投影的纤维次数与超越作用。
2. **给出测试，识别对应。** [障碍](obstructions.md)、[固定源](one-character.md) 与 [有界覆盖](bounded-source.md) 分别讨论先固定有限商、先固定源和先限制次数时的量词。[一次式范数](norm.md) 对带符号及取模的除子给出碰撞与容错界。[插值篇](interpolation.md) 使用完整整数除子，丢掉每个函数的独立乘法常数仍可恢复零周。射影平面中总次数至多三时，无误用 24 个测试，$9\times27$ 个测试可保证纠正任意 71 个错误。一个测试给出整份除子，数据量没有固定的比特上界。
3. **给出矩或泛函，判定能否拼合。** [有限矩](moments.md) 处理隐微分和迹。[Witt 篇](witt.md) 给出全局表示判据。[可数域篇](countable.md) 构造在每个曲线子域上都可表示、整体却无有限表示的泛函，并给出归一化平均次数上极限小于 $1/4$ 的充分条件。是否最优仍未知。

## 复算

下列脚本在本目录使用 Python 3.10 或更新版本，无第三方依赖。

```sh
python3 verify.py
python3 checks.py
python3 decode.py
python3 picoco_checks.py
python3 segre_checks.py
```

- [verify.py](verify.py) 检查 Frobenius 展开、交数和二次迹中根的导数项。
- [checks.py](checks.py) 检查九次在内的 Hilbert 函数数值归约、阶 24 群的表示、无序点对发生矩阵、算子范数的数值估计、Hankel 样本、取模范数及次数不等式。
- [decode.py](decode.py) 以有理数线性代数恢复二元多项式和错误位置，覆盖重合投影、带重数、空周、成片替换与缺失并存的情形。它没有实现任意簇上的主除子求解和几何分解。
- [picoco_checks.py](picoco_checks.py) 检查逐项下界所用的系数和、相等项的数值条件及二次界的取整。
- [segre_checks.py](segre_checks.py) 在原基上解算子方程，复核 2,080 个正系数。

四次 K3 的计数另用支持 128 位整数的 C++17 编译器。完整命令与精度说明见 [参数证书 §5](quartic-certificate.md)。[quartic_count.cpp](quartic_count.cpp) 输出两素数至十次扩域的迹，[quartic_verify.py](quartic_verify.py) 独立枚举小域、检验分圆因子、判别式和平行构造的两列参数。

四素数与几何界脚本另需 SymPy。在本目录运行 `python3 check_gysin.py` 与 `python3 check_zheng.py`。前者还检查平面单项式概形，后者使用[已保存的 280 行迹表](zheng_traces.txt)。加 `--recount` 可用支持 OpenMP 的 g++ 从头运行[计数器](zheng_count.cpp)，说明见[四素数篇 §5](zheng-residues.md)。

要直接尝试参数，用 [quartic_parameters.py](quartic_parameters.py)。例如 `python3 quartic_parameters.py 2 3 6 7 17 7/2` 输出通过的约化和两个惯性集合的成员资格，未通过表示本表无法判定。执行 `python3 quartic_parameters.py --bound 5005 --list` 会列出实现正交群直积极值的 $503$ 个参数。

复算只核对指定的恒等式、有限枚举与算法样本。几何上的存在性、消没、下降和单值论证仍需逐项审阅。
