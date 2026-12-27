# PA Wire v0.2：五字节有限审计

独立手算封闭以下候选集合，并用原包的独立 Python 检查器逐个复核语法候选。本次未新增或重跑 Lean 五字节证书。原包 `PA-finite-consistency-v0.2.zip` 的 `finite_three` 只核验至三字节。

**恰好五字节：**原串数 `256^5 = 1,099,511,627,776`。36 个接受：28 个上下文空，其中有 16 个结论是闭公式、12 个含自由变量；8 个输出上下文非空，其结论都是闭公式。无 `[] ⊢ ⊥`。其余 1,099,511,627,740 个拒绝。这里闭判断（无未卸除假设）与结论没有自由变量是两个不同指标。可验范围仅为指定编码与长度。

**覆盖证明。** 这套编码指令占用完整的一个八位字节，没有附加字节，任一 `1f` 至 `ff` 均失败。每行至少三字节，故五字节只可能有一行，前四字节都是原子操作（`00`–`0c`），末字节是规则（`0d`–`1e`）。若四字节原子前缀有类型错误，该串不可能通过。用 `WIRE.zh.md` 的有序类型栈从空状态推进四步，只有 569 个无类型错误的前缀；逐个尝试全部 18 个规则收尾，共 10,242 次 Python 检查调用。每个前缀仍按原串独立保留，没有仅按类型合并而忽略公式内容。任一成功串必在此范围；检查程序的末行规则验证实际参数和结果。

**独立逐类手算。** 以 `0b` 编写空上下文后，三个操作数字节分别可以是以下几种：

- 一项规则 `14/18/1a/1c` 所需的长三项只有 `00 01 02`（`v₁`）、`00 02 04`（`S(v₀)`）、`03 04 04`（`S(S(0))`）、`03 03 05`（`0+0`）、`03 03 06`（`0×0`）；得到 20 个空上下文，其中 12 个结论公式闭合。
- 两项规则 `1b/1d` 的两项长度必须一短一长，短项只能 `03`，长项为 `00 02` 或 `03 04`。两种顺序产生四个串，每个配两条规则，得到 8 个空上下文，其中 4 个结论公式闭合。
- 假设码 `0d` 的长三公式只有 `07 0a 0a`（`∀∀⊥`）、`03 03 08`（`0=0`）、`07 07 09`（`⊥⇒⊥`）；产生 3 个带假设判断。

若编写非空上下文，至少占三个字节。还要留至少一个操作数与一个规则码，所以必恰是 `[⊥]` 的三字节编码 `07 0b 0c`，剩一个操作数。从 `03` 配四条一项规则、`07` 配一条假设规则，得到余下 5 个带假设判断。无旧行，所以所有其余规则都不能成功。以上仅用语法，不用自然数标准模型。

**独立交叉核验。** 第二套枚举不做类型前缀剪枝，将全部 13⁴×18=514,098 个单行候选交给原 Python 检查器，接受集合与逐类手算完全相同。唯一带假设的 ⊥ 为 `07 0b 0c 07 0d`，保留 `[⊥]`，不是无假设矛盾。

**复算。** 把下面代码存为 `audit5.py`，用 Python ≥3.10 运行 `python3 -B audit5.py /路径/PA-finite-consistency-v0.2.zip`。脚本比对每个接受串和手算全集，并遍历检查结论中的自由变量。预期 `typed prefixes 569 Python calls 10242`、`THEOREM: 28`、`OPEN: 8`、`raw rejected 1099511627740`；空上下文和非空上下文的闭公式计数分别为 16、8。

```python
from collections import Counter
from itertools import product
from hashlib import sha256
from zipfile import ZipFile
import sys

archive = sys.argv[1]
with ZipFile(archive) as source:
    assert sha256(source.read("pa_check.py")).hexdigest() == (
        "7decaaa93f69dd2ab8484d7927e77989504ac474cdc290073cce60c4bff84c7f"
    )
sys.path.insert(0, archive)
import pa_check

# Typed opcodes 00..0c, independently transcribed from WIRE.zh.md.
atoms = [("", "i"), ("i", "i"), ("i", "t"), ("", "t"),
         ("t", "t"), ("tt", "t"), ("tt", "t"), ("", "f"),
         ("tt", "f"), ("ff", "f"), ("f", "f"), ("", "g"), ("fg", "g")]
frontier = [(b"", "")]
for _ in range(4):
    frontier = [
        (bs + bytes([op]), (stack[:-len(need)] if need else stack) + out)
        for bs, stack in frontier
        for op, (need, out) in enumerate(atoms)
        if stack.endswith(need)
    ]

seen = {}
for bs, _ in frontier:
    for op in range(13, 31):
        wire = bs + bytes([op])
        status = pa_check.classify(wire)
        if status != "REJECT":
            seen[wire] = status

b = bytes.fromhex
one = ["000102", "000204", "030404", "030305", "030306"]
two = ["030002", "000203", "030304", "030403"]
closed = {b("0b" + t + op) for t, op in product(one, ["14", "18", "1a", "1c"])}
closed |= {b("0b" + ts + op) for ts, op in product(two, ["1b", "1d"])}
opened = {b("0b" + p + "0d") for p in ["070a0a", "030308", "070709"]}
opened |= {b("070b0c07" + "0d")}
opened |= {b("070b0c03" + op) for op in ["14", "18", "1a", "1c"]}
assert seen == ({wire: "THEOREM" for wire in closed} |
                {wire: "OPEN" for wire in opened})

def is_sentence(formula):
    todo = [0]
    arity = {3: 0, 4: 1, 5: 2, 6: 2, 7: 0, 8: 2, 9: 2, 10: 1}
    for token in formula:
        depth = todo.pop()
        if token < 0:
            if -1 - token >= depth:
                return False
        else:
            todo.extend([depth + (token == 10)] * arity[token])
    assert not todo
    return True

print("typed prefixes", len(frontier), "Python calls", len(frontier) * 18)
print("outcome", Counter(seen.values()), "raw rejected", 256**5 - len(seen))
print("empty context, closed conclusion formula",
      sum(is_sentence(pa_check.check(wire)[1]) for wire in closed))
print("nonempty context, closed conclusion formula",
      sum(is_sentence(pa_check.check(wire)[1]) for wire in opened))
print("opened", [wire.hex() for wire in sorted(opened)])
```
