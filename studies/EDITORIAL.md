# 校订与复算范围 · Editorial notes

**a1gaoshanlaiyige · 1.0.0 · 2026-12-28（北京时间）**

[原稿导读](notes/README.md) · [来源清单](FILES.tsv) · [复算入口](checks/Replay.py) · [结果样本](checks/Example.txt)

59 份文字包括一份索引，另有两个程序。它们之间有前后版本、证明片段及对旧稿的审查。文件数与独立结果数不能等同。49 个文件与原件逐字节相同。其余 12 个去掉了工作编号、旧发布状态等内部记录，保留数学正文、内嵌程序和审查限制。每个文件的版本状态和本版 SHA-256 见 FILES.tsv。以下校订单列，阅读相应原稿时请同时采用。

## 1. 泛多项式的系数理想

[普通幂交式](notes/algebra/cvv-ordinary-power-intersection-proof.md)中的列表有限且非空，系数是互相独立的变量，次数为正，幂次为整数 $s\ge 1$。这里取系数理想的普通幂。含零次因子的情形另见[常数因子](notes/algebra/cvv-constant-factors-boundary.md)。融合时以原始因子标签打破并列，合并块继承其中最小标签，整个对角平移中使用同一约定。迹公式的形式根和构造检测乘子所用的独立参数应先分开，最后再作代入。

三因子一次幂的具体分解已有文献。分量商的 Gorenstein 性和普通幂版本是另外的问题。[文献辨析](notes/algebra/cvv-primary-source-comparison.md)所称早稿为 *A basis and a circular count for generic Gaussian ideals*，本辑保存的是复核与重构。关于三因子，参见 [Corso、Vasconcelos 与 Villarreal 的 Theorem 7 和 Remark 8](https://arxiv.org/pdf/math/0210073#page=8)。

[独立计算](checks/Ideals.py)在模 2、3、4 三个底环上从生成元出发，核对 4,101 个多重次数中的交式，另核对 42 个不属于指定分量的单项式。模 4 的测试涉及零因子。四份稿中的五段 JavaScript 也逐段复跑，输出见 [embedded.json](checks/embedded.json)。三个泛一次因子的指定分量商在一、二、三次幂的样例中长度依次为 96、660、2,610，socle 维数依次为 1、4、10。有限计算没有证明一般交式。

## 2. 标星与圆度

- [联合极限](notes/geometry/disk-odd-star-joint-hausdorff-limit.md)的恢复结论应读作对任意给定的奇数 $q_j\to\infty$ 和正数 $\eta_j\to 0$，**对所有充分大的 $j$** 精确命中相对超额。有限前缀可以超出可达范围。面积为 $\pi$、等宽为 $d$ 的凸体，用一条直径和其两侧的支撑点作三角形，合计面积为 $d^2/2$，故 $d\le\sqrt{2\pi}$。各弦长不超过 $d$，所以 $L_q/M_q\le\sqrt{2\pi/3}<2$。若取 $\eta_1=1$，该项就不能命中。渐近常数 1 与极限论证不受影响。
- [固定阶恢复](notes/geometry/disk-odd-star-sharp-hausdorff-constant.md)第 3 节的实 Fourier 多项式取频率 $n\ge 2$ 且 $q\nmid n$，去掉一次谐波以保持 Steiner 定心。[一阶变分](notes/geometry/disk-star-length-variation-and-area-rigidity.md)第 1 节将每个正向角增量限制为 $0\le\Delta_i\le2\pi$。按凸序跳步和给定绕数的自由闭链有不同的可行域，使用近圆等价时要固定阶数。
- [平均支撑线比较](notes/geometry/odd-star-perimeter-mean-support-gap.md)固定阶最优性针对 Fourier 乘子。几何最佳系数给出两侧界，随奇数阶升高渐近于 $\pi^2/(2q)$。[Roundness.py](checks/Roundness.py) 则核对另一个量，即等面积圆度系数。它把七个奇数阶的闭式与截至频率 250,000 的求和及余项界作浮点比较。
- [椭圆识别](notes/geometry/ellipse-triangle-pentagram-all-axis-ratios.md)是 [Fierobe 定理 1](https://arxiv.org/html/2603.09439v1#S1) 的特例，本辑保留直接论证及误差分析。

## 3. 球面能量

[阈值稿](notes/geometry/spherical-energy-one-simplex-antipodal-thresholds.md)及其后续使用 $M$ 个正则单形顶点和 $k$ 对对跖点，环境维数恰为 $M-1+k$。固定这两个整数，考察 $0<\alpha<2$。有首次失稳阈值的情形为 $k=1,M\ge6$ 或 $k\ge2,M\ge4$。稳定侧接近临界值时，$k=2$ 的最小暂时损失为二次阶，其余上述情形为三次阶。这里研究局部失稳与离开邻域的路径。[受限分类](notes/geometry/spherical-chord-energy.md)的分组论证中，单点组的组内贡献和基准修正均定义为零，Jensen 步骤用于至少两个点的组。

[Hessian.py](checks/Hessian.py) 在 12 个维数组合上重建切空间 Hessian 和相关高阶系数。[Paths.py](checks/Paths.py) 用 58 位十进制精度检查共 36 个具体路径样例。两倍预测峰位处均已有严格改善。最优性还需稿件中的全路径论证。

## 4. 两项复核

[位置密度](notes/probability/chernoff-location-audit-appendix.md)的 0.54191270787096 是高斯因子临界标准差的近似值。随机变量取布朗运动减抛物线的最大点位置。该数值不代表位置本身的标准差。[Curvature.py](checks/Curvature.py) 重跑附录所述六行整数输出，再以有理数核对端点、替换误差和正尾裕量。解析尾界与连续误差的推导仍需纸面证明。引用的 11 页稿 *The Curvature of Chernoff’s Density* 未收入此辑。附录说明了 JavaScript 证书的来源。

[八字节核对](notes/logic/pa-eight-byte-audit.md)中的[独立脚本](notes/logic/pa-wire-audit8-standalone.py)按语法生成指定编码中长度不超过 8 的 2,358 条成功串，恰长 8 的有 1,702 条，对应 1,272 个不同判断。两条用到旧行。结论仅限该有限范围。本版没有重跑 Lean，也不包括旧版检查器 ZIP。需要该 ZIP 的嵌入示例与独立脚本有不同的依赖。此项不能推出 PA 的一致性或不一致性。

## English reading notes

The collection contains overlapping drafts, short proofs, a reading index and computational audits. Twelve files have editorial changes to status and internal identifiers. Mathematical changes are stated here separately. Use ordinary powers in the coefficient-ideal notes. The positive-degree list is finite with independent coefficients. In the joint star limit the prescribed excess is attained for **all sufficiently large indices**. In fixed-order recovery remove the first harmonic and resonant frequencies. Take each directed angular increment in $[0,2\pi]$. The sharp fixed-order multiplier bound and the asymptotic geometric optimum concern distinct constants.

In the sphere studies take ambient dimension exactly $M-1+k$ and assign zero internal contribution to a singleton group. The computations test specific escape paths. The probability program checks a certificate for the location density and requires the analytic arguments in the paper. The logic program enumerates accepted strings only through eight bytes in one encoding. The earlier source packages discussed in the audits are outside this edition. See README.txt for execution, credit and terms.
