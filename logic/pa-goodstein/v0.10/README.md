# 有限步 Goodstein 计算：一份对象 PA 证书（0.10）

**要核对的是两个不同的断言。** 第一份是空前提的 PA 自然演绎，证明一阶公式 G 对每个起点和每个指定步数都有唯一输出。第二份是 Lean 中的标准自然数解释，证明这个输出就是先前按完全遗传进位制定义的第 i 项。二者都没有假设序列终止，也都没有证明每个起点最终取零。

[下载 v0.10 源码及证书](PA-Goodstein-v0.10.tar.gz) · SHA-256：`cec7e6358dca3478c88e330e249827d74c76b9564a6db109710e881f899a1064`。

## 1　复验

使用 Linux、Bash、GNU coreutils、gzip、Python 3 标准库和官方 Lean 4.26.0（不需要 Mathlib、Lake 或网络）。在源码包根目录执行：

```sh
sha256sum -c SHA256SUMS
sha256sum -c SOURCE.sha256
export LEAN=lean                 # 或填写该版本 lean 的绝对路径
bash verify_iteration.sh all
bash verify_iteration.sh regenerate
```

每次脚本运行都新建独立工作目录，从源码编译，不读旧 olean；控制台第一行给出目录，留存供检查。若内存盘较小，可把 TMPDIR 指向有足够空间的目录。字节流展开约 142 MB；生成器、Lean 和 Python 还需要额外空间。第二个命令重新生成 18 个证明模块和原始证书，逐字节比较。源码包所附两份日志仅替换了首行随机工作路径。

- `quick`：独立生成结论、运行冻结的 Python 规则检查器与负例，不编译展开的 PA 证明。
- `proof`：只编译 PA 的对象推导，直到 PAArithmeticProof.lean；不调用标准自然数解释。
- `all`：含以上两路，另编译逐项对应、正反例与常量依赖审计。
- `regenerate`：重现证明材料。生成器本身不是可信前提；不想运行它时，前三种模式直接用包内冻结材料。

## 2　实际结论

`PAArithmeticLanguage.lean` 是独立的公式说明，不导入生成器或任何生成证明。自然数的项只有变量、0、S、加和乘；公式只有等式、⊥、→、∀。否定缩写为到 ⊥ 的蕴涵；合取为 ¬(P→¬Q)，析取为 ¬P→Q，存在为 ¬∀x ¬P。用层数转 de Bruijn 下标。`PAInduction.lean` 的 ND 是本包的经典一阶自然演绎，含带参数的归纳公理模式、等式替换、后继非零和单射、加乘在第二元上的递归方程。这里没有断言已与所有文献证明编码逐位相同。

`PAArithmeticProof.lean` 在命名空间 `PAProof.Numeric` 中检查下列类型。下标是签名层的记号；真正的语法对象由上面的 Kit 构造：

```text
table    : ND [] tableExtension
total    : ND [] goodTotal
unique   : ND [] goodUnique
combined : ND [] iteration
```

其中

- `goodTotal`：∀m ∀i ∃r G(m,i,r)。
- `goodUnique`：∀m ∀i ∀r ∀s (G(m,i,r) → G(m,i,s) → r=s)。
- `iteration`：二者的合取。**一份**对象推导同时覆盖所有 m、i，不是为每个标准 i 生成一份证明。
- 另有取余、乘方和遗传换底图的全定义和唯一性、选位存在等对象引理。G 不使用任何一个新增的原始函数符号。输入 i 是正好走几步的参数，并非一个声称足够到零的时间上界。

## 3　编码及容易错的几处

用 ∃w(a+w=b) 和 ∃w(a·w=b) 定义 a≤b 与 a∣b。令

```text
V(b,c,r)      := r≤c ∧ ∃q(r+(c+1)q=b)
C(b,d,i,r)    := V(b,(i+1)d,r)
A(b,d,x,y,n)  := ∀i (i+1≤n → ∀r (C(b,d,i,r) → C(x,y,i,r)))
tableExtension := ∀b d n a ∃x y (A(b,d,x,y,n) ∧ C(x,y,n,a)).
```

这里 C 的模是 **1+(i+1)d**。扩表时可更换两个表参数，不能直接假设原来的模已经大于新值。扩表的对象证明先取 D>b+a 且 D 被 1,…,n 各数整除。相应新模 Mᵢ=1+ID、Mⱼ=1+JD，I=i+1、J=j+1、I<J≤n+1。写 D=(J−I)h、r+1=JD，直接得到

```text
Mᵢ·J²h = Mⱼ·IJh + JD,
Mᵢ·(J²h·JD) = 1 + Mⱼ·(IJh·JD + r).
```

各逆元可相乘。若 v 是先前各模的倍数且 vx=1+(c+1)y，则用 a₀+vx(t+a₀c) 替换旧码 a₀ 可写入余数 t≤c：该数等于 t+(c+1)(a₀+y(t+a₀c))，并保留旧余数。由此按位置归纳复制、再增写一格。对象推导不是调用 Lean 的中国剩余定理。

`trace(step,a,b,d,n)` 写 C(b,d,0,a) 和每个 i<n 的下一项约束 ∃r (C(b,d,i+1,r) ∧ step(b,d,i,r))。`graph` 对两表参数取存在，并读取第 n 格。只看前一项的递推通过 `readStep` 读取第 i 格。

1. `power(h,n,r)`：初值 1，每步右乘 h。
2. 对 n+1，`candidate(h,n,e,w)` 要求 w≤n 且存在 t 使 power(h,e,t)、w+t=n+1、t∣w。`digit` 取 e≤n 中最大的可行者。e=0、w=n 总可行；有界寻找最大项本身也在对象推导内。
3. 换底表 `change`：零项为零，第 n+1 项为第 w 项加上以 h+1 为底、以第 e 项为指数的幂。w 和 e 都不超过 n，可直接读已有表格。总定义对 h=0,1 也成立；与普通遗传进位制的对应只断言 h≥2。不同表码无需相等，唯一性由对既有各格数值相符的归纳证明。
4. `goodStep(i,x,y)` 取 change(i+2,x,v)，再要求 S(y)=v 或 (v=0 且 y=0)。因此首步把底 2 换为 3 再减一，零不变。`good(m,i,r)` 以 m 为初值按这个关系走 i 步。

定位生成的封闭引理可从 PAGenerated18.lean 末尾的别名开始，再按行号回查 h0,…,h11126；生成器 make_tables.py 保留构造过程的分组和等式。部分关键行（从 0 计）：

| 名称 | 行号 | 意义 |
|---|---:|---|
| commonMultiple / writeEntry | 660 / 1596 | 足够大的公倍数、保持旧值写新格 |
| valueUnique / laterInverse | 2355 / 3861 | 余数唯一、后续模的显式逆元 |
| copyTable / betaAppend | 4024 / 4291 | 改码与任意扩表 |
| digitTotal / powerTotal | 4992 / 5842 | 有界选位、幂表 |
| changeStable / changeTotal | 6505 / 6880 | 原表值迁移、双查表换底 |
| goodTotal / powerUnique | 7712 / 9798 | 迭代存在、幂值唯一 |
| digitUnique / changeUnique | 9915 / 10647 | 选位唯一、换底唯一 |
| goodUnique / iteration | 11123 / 11126 | 迭代唯一、合取 |

## 4　两条独立的语法检查路径

```text
ProofSharing → PACore → PAInduction
                              ├─ PAArithmeticLanguage ─┬─ PAIterationStatement → goal.json
                              └─ PAGenerated01 … 18 ───┴─ PAArithmeticProof → combined
Goodstein.pawb.gz → 解压 → pa_check.py → (空上下文，完整公式) ↔ goal.json
```

生成规格的 Lean 模块与 Python 生成器分开书写。两份推导材料共享同一个作者生成器，不是两份独立发现的数学证明。可以不信任生成器，分别用内核和字节检查器审计：

- 18 个 Lean 模块是共享行的显式对象语法推导，按 PAInduction 中由对象规则导出的引理连接。PAArithmeticProof 将最后的类型与独立写出的公式作定义性匹配。
- Python 检查器 `pa_check.py` 使用此前冻结的 v0.2 语法规则。`verify_wire.py` 对每一行检查，末行既要没有开放假设，也要等于独立 Lean 声明导出的 **全部 3,684 个前缀记号**，而不只检查摘要或末标签。输入损坏的两个小负例也必须拒绝。解压后字节流 SHA-256 为 `b4dd9fb9533ff7597b1ce9c4b247eb1cda95c4e28d87cc753e96a6334c194193`，goal.json 为 `ca1551a2d3ef18539426667d97c94769abfe48654f7e979ba972123fcc85aa98`。
- `PAIterationSmoke.lean` 中的 `some_wire`（所在命名空间为 PAProof.Numeric）通过旧的 `Wire.bytes_iff_nd` 证明存在某串字节能通过 Lean 检查器。**不是** Lean 内核对这条特定的 141,570,847 字节流求值；这条具体流由 Python 实跑。压缩不是推理规则。
- 11,127 是具体共享证明行数，其中 23 行使用 v0.2 的归纳规则。141,570,847 是采用该格式、显式上下文和一元引用等的 **原始字节数**。两者都不是最短证明下界、算法大 O 阶或 Goodstein 到零时间。

## 5　标准自然数上如何知道公式没有写错

`PARawInterpretation` 展开缩写；`PAIterationCorrect` 对原有 `PAGoodstein.term` 验算。核心是 `last_digit`：将 n+1 的标准 b 进位表示写成非增指数表，每个指数按系数重复。在 b≥2 时，若 b^e 整除 n+1，所有占用的指数都至少为 e（给 b 倍数的每个指数加一，再用规范表示唯一性）。反过来，删去表尾的一个 b^j，剩余部分仍被 b^j 整除，且 j≤n，因此 j 给出可行候选。最大性迫使 e=j。这样做正好剥下**最低非零位的一份**，而不是最高位或整个系数。剩余数和指数都严格小于 n+1，强归纳便把数表的双查表递推与完全遗传换底逐项对齐。

`PAIterationLink` 的 `actual` 用旧的 `tree_sound` 解释封闭的 PA 推导，给出幂表和 G 表的存在性；正确性与存在性合成

```lean
exact_formula (a i r : Nat) (ρ : Env) :
  openGood.Holds (push a (push i (push r ρ))) ↔
  r = Front.Goodstein.term a i

scope (ρ : Env) :
  zeroEventually.Holds ρ ↔ ∀ a, ∃ i, Front.Goodstein.term a i = 0
```

右边的 `term` 是原版 PAGoodstein.lean 的位置表示定义，没有改成新数表定义。标准语义回归：G(4,4,83) 真、G(4,4,0) 假；G(3,5,0) 真、G(3,4,0) 假。这些是 Lean 对标准解释的检验，不把它们称为另四份对象 PA 数字实例推导。

`PAIterationAudit` 跟踪定义、类型和递归声明的依赖。combined 可达 45,917 个声明，包含全部 11,127 个对象行；exact_formula 和 scope 分别为 33,906 和 33,907 个声明，各使用 7,712 个对象行。后两者只需对象存在性及外部逐项正确性，不需对象唯一性。若要导出逐边依赖表，在完成 all 后运行：

```sh
bash extras/verify_edges.sh /path/to/the/work-directory-printed-by-all
```

每个根输出一个 TSV，每行是模块、声明名、直接引用的常量列表；依赖闭包可能有递归自环。附校验和基于指定 Lean 版本。节点计数与 `#print axioms` 只用于检查误依赖，**不是**估计证明论强度的工具。对象结论的 Lean 依赖有 propext、Quot.sound；标准解释还用到 Classical.choice。语法侧没有从标准真值、PA 一致性、序数良基性或 Goodstein 全终止推回语法可证性。

## 6　边界与文献

本包把经典的 β 编码和有界递推真正落到上述对象 PA 演算，不把经典方法本身宣称为新结果。主要区别为：

- 已有对象推导：∀m ∀i ∃!r G(m,i,r)。
- 只有标准语义的双向对照：∀m ∃i G(m,i,0) 与特殊 Goodstein 全终止。`scope` 没有证明其中任意一边。
- Kirby–Paris 的 [Theorem 1(ii)，印刷页 285](https://www.cs.tau.ac.il/~nachumd/term/Kirbyparis.pdf#page=1) 以及 Rathjen 的 [Definition 2.4](https://arxiv.org/pdf/1405.4484#page=7)、[Corollary 3.7](https://arxiv.org/pdf/1405.4484#page=14) 是特殊 Goodstein 序列的文献基线。在通常一致性前提下的 PA 不可证结论不能仅凭两个公式在标准模型中同真就转移到这个精确编码。要用这条路线，还需证明对象内部的表示转换或另行证明还原。
- 这里没有把先前时钟、seed、stamp 和相互支配证明全部译为对象 PA，也没有在对象 PA 中证明某种统一无界求值全定义。PA 可以对有限初段作参数归纳，并不因此拥有统一的终止时间函数。ZFC 中可按通常数学构造自然数模型并讨论 ε₀ 的良序；本包没有给对象 ZFC 推导，更不证明 ZFC 本身的一致或不一致。

