# PA Wire v0.2：四字节有限审计复核

**内部复核笔记。** 对既有编码，长恰为 4 字节的证书中，10 条得到无未卸除假设的判断，1 条得到带假设判断，没有一条得到 `[] ⊢ ⊥`。这里的“无假设”指上下文 `[]`，不意味着结论公式没有自由变量；例如 `0b 00 02 14` 证明 `[] ⊢ v₀ = v₀`，右边并非闭句。结论仅适用于这套编码、这个长度界。

## 依据与手算

来源是早期原包 `PA-finite-consistency-v0.2.zip` 内的 `WIRE.zh.md`、`PABytes.lean`、`PAAudit.lean`、`pa_check.py`。一个指令占一个八位字节，只有 `00` 至 `1e` 有定义。没有头、填充或嵌入的原始字节数据。故任何含 `1f` 至 `ff` 的候选串都拒绝：要么更早已失败，要么到该字节即失败。Lean 中 `PAAudit.lean` 的 `dead_opcode` 和 `dead_suffix` 对应此剪枝；Python 的 `check` 遇到这类字节会拒绝。

1. 一行至少花 3 字节：一个上下文、至少一个参数、一个终行规则码（Lean 封装中对应 `row_min`）。因此长至多 4 的成功串只能有一行，而且不可能引用旧行。写非空上下文的最短编码需要一个公式字节、空表 `0b`、合成 `0c` 共至少 3 字节，再加本行参数和行尾至少 5。本界内的任何成功串，其**编码出的**上下文均为空，以 `0b` 开头。注意 `hyp` 会把它的公式参数再加入**输出的**上下文。
2. 无前提规则只有 `0d`（假设）、`14/18/1a/1c`（各一项）、`1b/1d`（各两项）。恰 4 字节时，除 `0b` 和行尾，还有两个操作数字节。假设的公式恰为 `07 0a`（`∀⊥`），产生 `[∀⊥] ⊢ ∀⊥`。一项规则的两字节项仅有 `00 02`（自由变量 `v₀`）与 `03 04`（`S(0)`），共 `2×4=8` 条。两项规则只能用 `03 03`（两个 `0`），共 2 条。没有规则产生空上下文中的裸 `⊥`。
3. 恰 3 字节时只有 `03`（`0`）配四条一项规则，或 `07`（`⊥`）配假设，得到 `[⊥] ⊢ ⊥`。0、1、2 字节均无法写完一行。

| 字节长度 | 原始字节串 | 实际枚举的定义码串 | 全域拒绝 | 无未卸除假设（非 `⊥`） | 带假设 | 闭矛盾 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 | 0 | 0 | 0 |
| 1 | 256 | 31 | 256 | 0 | 0 | 0 |
| 2 | 65,536 | 961 | 65,536 | 0 | 0 | 0 |
| 3 | 16,777,216 | 29,791 | 16,777,211 | 4 | 1 | 0 |
| 4 | 4,294,967,296 | 923,521 | 4,294,967,285 | 10 | 1 | 0 |
| ≤4 合计 | 4,311,810,305 | 954,305 | 4,311,810,289 | 14 | 2 | 0 |

四字节带假设串为 `0b070a0d`。十个无假设串是 `0b000214`、`0b000218`、`0b00021a`、`0b00021c`、`0b03031b`、`0b03031d`、`0b030414`、`0b030418`、`0b03041a`、`0b03041c`。

## 可复算脚本

用 Python ≥3.10，只需原 ZIP（本辑未收录）；不解压、不导入 Lean、不改任何原文件。把以下保存为 `audit4.py`，运行 `python3 -B audit4.py /路径/PA-finite-consistency-v0.2.zip`。脚本对源码做哈希核对，从 ZIP 直接导入既有独立 Python 复核器；它穷举所有定义码组成的串，再将每条接受结果与上面的手算全集一一对比。

```python
from collections import Counter
from hashlib import sha256
from itertools import product
import sys
from zipfile import ZipFile

archive = sys.argv[1]
with ZipFile(archive) as source:
    assert sha256(source.read('pa_check.py')).hexdigest() == (
        '7decaaa93f69dd2ab8484d7927e77989504ac474cdc290073cce60c4bff84c7f'
    )
sys.path.insert(0, archive)
import pa_check

expect = {
    bytes((11, *term, op)): 'THEOREM'
    for term in [(3,), (0, 2), (3, 4)]
    for op in (20, 24, 26, 28)
}
expect.update({bytes((11, 3, 3, op)): 'THEOREM' for op in (27, 29)})
expect.update({bytes((11, *f, 13)): 'OPEN' for f in [(7,), (7, 10)]})

for length in range(5):
    seen = {}
    for digits in product(range(31), repeat=length):
        wire = bytes(digits)
        result = pa_check.classify(wire)
        if result != 'REJECT':
            seen[wire] = result
    assert seen == {b: r for b, r in expect.items() if len(b) == length}
    counts = Counter(seen.values())
    print(length, 256**length, 256**length - len(seen),
          counts['THEOREM'], counts['OPEN'], counts['CONTRADICTION'])
```

本辑未收录原 ZIP。脚本仍核对包内 pa_check.py 的摘要。

## 核验口径

原包的 Lean `finite_three` 以 `decide` 核验 **≤3 字节**，不靠 `native_decide`。原包的 173,986 条 Lean/Python 差分测试是另一个工程口径。这次 **≤4** 是手算穷尽加独立 Python 验算，没有新增或重跑 Lean 核验证书。原包另有依标准自然数模型的外部全称可靠性论证；本有限结果不借用该语义结果，也不等价于 PA 在内部自证一致，不排除更长的证书，更没有找出矛盾。
