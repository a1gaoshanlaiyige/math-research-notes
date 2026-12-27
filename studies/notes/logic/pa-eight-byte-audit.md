# PA Wire v0.2：严格八字节全量语法复核

**结论：** 八字节首次必须跨行的新判断只有 `[] ⊢ (⊥⇒⊥)`，不是矛盾。[七字节审计与最早引用](pa-seven-byte-audit.md)给出前一阶段结果。

**范围**：既有 v0.2 编码，严格 8 字节。独立文法穷尽及既有 Python 检查器复算，不添加或重跑 Lean 内核证书；原有 `finite_three` 只覆盖 ≤3 字节。闭公式指目标无自由变量，和上下文是否为空是两回事。有限范围没有 `[] ⊢ ⊥`，不把它外推到其他长度。

| 成功串 | 空上下文、闭目标 | 空上下文、目标含自由变量 | 有假设、闭目标 | 有假设、目标含自由变量 | 总计 |
|---|---:|---:|---:|---:|---:|
| 单行 | 374 | 520 | 219 | 106 | 1,219 |
| 双行，不引用 | 290 | 104 | 87 | 0 | 481 |
| 双行，实际引用 | 2 | 0 | 0 | 0 | 2 |
| 全部 | 666 | 624 | 306 | 106 | 1,702 |

空上下文共 1,290，带假设共 412。`256^8=18,446,744,073,709,551,616` 条原始串中，18,446,744,073,709,549,914 条拒绝。

## 一、单行手算

每字节一条指令，无填充或头部。不定义的 `1f`–`ff` 均直接失败，原始字节不可能隐含数据。每行至少上下文、参数、规则各一字节，所以八字节证书至多两行。没有旧行时只可能用 `0d`（hyp）、四条单项规则 `14/18/1a/1c`、两条双项规则 `1b/1d`。

设 Tₙ 和 Cₙ 分别为长度 n 的项与无自由变量的项数。按项的最后构造符分解：T₁=1；n≥2 时 Tₙ=1+Tₙ₋₁+2∑₍ᵢ₊ⱼ₌ₙ₋₁₎ TᵢTⱼ，三项分别贡献变量、后继、两个二元运算；Cₙ 去掉变量项。长度 1 到 6 分别得到：

- T=(1,2,5,14,43,140)，C=(1,1,3,7,21,61)。
- 公式总数 F=(1,1,3,9,30,102)，由 ⊥ 和量词、等式、蕴含的同样分解得到。闭公式数为 (1,1,3,7,23,68)。其中长 6 的全称公式从 30 个长 5 公式出发，只有两个含 `v₁` 的等式加量词后仍不闭，故得 28 个；等式与蕴含各另得 20 个。

令 g 为操作码实际输入的上下文（hyp 的输出上下文还额外加一条假设），长度 k 留出 7−k 个操作数字节。表格括号内为目标是闭公式的数量。

| k | 上下文选择与其数目 | 四条单项规则合计 | 两条双项规则合计 | hyp |
|---:|---|---:|---:|---:|
| 1 | `[]`，1 | 560 (244) | 334 (130) | 102 (68) |
| 3 | `[⊥]`，1 | 56 (28) | 28 (14) | 9 (7) |
| 4 | `[∀⊥]`，1 | 20 (12) | 8 (4) | 3 (3) |
| 5 | 长 3 的单公式上下文 3 个；`[⊥,⊥]` 1 个 | 32 (16) | 8 (8) | 4 (4) |
| 6 | 长 4 的单公式上下文 9 个；`[⊥,∀⊥]` 和 `[∀⊥,⊥]` 2 个 | 44 (44) | 0 (0) | 11 (11) |

仅 k=1、且不是 hyp 时输出空上下文。每个单项列按 `4T₍₇₋ₖ₎`，双项列按 `2∑₍ᵢ₊ⱼ₌₇₋ₖ₎TᵢTⱼ`，假设列按 `F₍₇₋ₖ₎`，再乘相应上下文数；闭目标同理使用闭项/闭公式。上下文任一输入公式是否闭合不影响目标计数。不能生成空上下文的裸 ⊥。

## 二、双行分拆及实际引用

分拆只能 `3+5`、`4+4`、`5+3`。无引用时两行可各自验过，末行给结果：

| 分拆 | 无引用总数 | 空上下文、闭目标 | 空上下文、目标含自由变量 | 带假设（目标均闭） | 真引用 |
|---|---:|---:|---:|---:|---:|
| 3+5 | 5×36=180 | 80 | 60 | 40 | 2 |
| 4+4 | 11×11=121 | 66 | 44 | 11 | 0 |
| 5+3 | 36×5=180 | 144 | 0 | 36 | 0 |

三字节次行无引用空间；四字节次行只能放 `00 0b 07` 后接需要单引用、一个公式的 DNE/全称引入，这两个在四字节旧行均无相应前提。五字节次行只能用空上下文（非空至少另加两字节）。单个长两字节的引用码只能表示不存在的旧行 1。若用两个引用（只能都是 `00`），剩一个公式参数，只有归纳规则，缺少 `[] ⊢ ⊥` 基例。若用一个 `00` 加一个长度 2 的公式参数，仍只有 DNE/全称引入，参数为 `∀⊥`，缺前提。剩下一个引用、两个长度 1 参数，形状可写的操作是弱化、蕴含引入、全称消去、后继同余、后继单射，只有下面两条匹配三字节旧行：

- `0b 03 14 | 00 0b 03 03 16`：首行 `[] ⊢ 0=0`，用后继同余得 `[] ⊢ S(0)=S(0)`；目标已有四字节单行写法。
- `0b 07 0d | 00 0b 07 07 0f`：首行 `[⊥] ⊢ ⊥`，用蕴含引入卸假设，得 `[] ⊢ (⊥⇒⊥)`。这是本界唯一必须实际跨行的首次出现判断（不是闭矛盾）。无引用双行可删掉首行；单行中唯一能给空上下文蕴含的是非零公理，前件不是 ⊥。

## 三、不同语法判断与旧判断

一行的六条算术规则结论可从形式反读规则与参数：自反左右字面相同；非零公理给蕴含；加、乘四条可从左侧顶层运算与第二项 `0/S` 分出。hyp 由输出的首假设和尾上下文反读。算术行与 hyp 若给同一判断，算术行的输入上下文必须首位就是目标 p，故在 ≤8 时要求 p 长至多 4；六条规则中仅 `0=0` 可那么短，且该冲突固定发生在七字节算术行与五字节假设行，不含八字节行。故八字节 1,219 个单行判断全部不同且首次出现。481 条无引用双行共重现 5+11+36=52 种旧判断；真引用中新增一个。因此本界共 1,272 种不同判断，1,220 种首次出现。

## 四、无需原包的独立复算

[下载 Python 脚本](pa-wire-audit8-standalone.py)，以 Python 3.10+ 执行：

    python3 -IB pa-wire-audit8-standalone.py

不需要原 ZIP、第三方库、联网或 Lean。这个版本重新生成项、公式和上下文，并用本长度预算允许的规则匹配跨行引用；不是把两条成功串硬编码为结果。与原包检查器逐条对照，≤8 字节的 2,358 个成功串及其语法判断完全一致。它刻意不实现一般长证书检查，不能调大限制就当通用检查器。脚本的八字节输出为：1,702 成功串，1,272 种判断，其中 1,220 种首次出现。

## 五、复用原检查器的交叉验证

以下复算脚本依赖 Python 3.10+ 和原 `PA-finite-consistency-v0.2.zip`；脚本会校验其中 `pa_check.py` 的哈希，不解包或改写原件。保存为 `audit8.py` 后运行 `python3 -B audit8.py /路径/PA-finite-consistency-v0.2.zip`。正文统计不把抽样当穷尽：递归文法先独立生成单行全集；第二路径用有序类型栈列出 90,954 个无前缀类型错误的七字节原子串，各试全部 18 个行尾码（1,637,172 次）。任何越界字节、在行尾前不合法、或行尾不正确的单行已由结构排除。双行分开复核 481 个有效无引用拼接；另对含剩余编号的合法类型候选逐个调 Python，七字节测试 2,250 个，八字节测试 16,740 个，结果恰为 0 和 2。

```python
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import product
from zipfile import ZipFile
import sys

archive = sys.argv[1]
with ZipFile(archive) as src:
    assert sha256(src.read("pa_check.py")).hexdigest() == (
        "7decaaa93f69dd2ab8484d7927e77989504ac474cdc290073cce60c4bff84c7f"
    )
sys.path.insert(0, archive)
import pa_check

b = bytes.fromhex

# One independent grammar, transcribed from WIRE.zh.md.
@cache
def terms(n):
    if n <= 0:
        return set()
    if n == 1:
        return {b("03")}
    out = {b("00") + b("01") * (n - 2) + b("02")}
    out |= {t + b("04") for t in terms(n - 1)}
    for i in range(1, n - 1):
        out |= {
            s + t + b(op)
            for s, t, op in product(terms(i), terms(n - 1 - i), ["05", "06"])
        }
    return out

@cache
def formulas(n):
    if n <= 0:
        return set()
    if n == 1:
        return {b("07")}
    out = {f + b("0a") for f in formulas(n - 1)}
    for i in range(1, n - 1):
        j = n - 1 - i
        out |= {s + t + b("08") for s, t in product(terms(i), terms(j))}
        out |= {s + t + b("09") for s, t in product(formulas(i), formulas(j))}
    return out

@cache
def contexts(n):
    if n <= 0:
        return set()
    if n == 1:
        return {b("0b")}
    return {
        p + g + b("0c")
        for i in range(1, n - 1)
        for p, g in product(formulas(i), contexts(n - 1 - i))
    }

def one_row(n):
    out = {}
    for k in range(1, n - 1):
        a = n - 1 - k
        for g in contexts(k):
            out.update({g + p + b("0d"): "OPEN" for p in formulas(a)})
            status = "THEOREM" if g == b("0b") else "OPEN"
            for t, op in product(terms(a), ["14", "18", "1a", "1c"]):
                out[g + t + b(op)] = status
            for i in range(1, a):
                for s, t, op in product(terms(i), terms(a - i), ["1b", "1d"]):
                    out[g + s + t + b(op)] = status
    return out

# Independent type-valid prefix enumeration, followed by original Python.
atoms = [("", "i"), ("i", "i"), ("i", "t"), ("", "t"),
         ("t", "t"), ("tt", "t"), ("tt", "t"), ("", "f"),
         ("tt", "f"), ("ff", "f"), ("f", "f"), ("", "g"), ("fg", "g")]
prefixes = {0: [(b"", "")]}
for n in range(1, 8):
    prefixes[n] = [
        (bs + bytes([op]), (stack[:-len(need)] if need else stack) + out)
        for bs, stack in prefixes[n - 1]
        for op, (need, out) in enumerate(atoms)
        if stack.endswith(need)
    ]

verified = {}
for n in range(2, 9):
    seen = {}
    for bs, _ in prefixes[n - 1]:
        for op in range(13, 31):
            wire = bs + bytes([op])
            result = pa_check.classify(wire)
            if result != "REJECT":
                seen[wire] = result
    assert seen == one_row(n)
    verified[n] = seen

def no_ref_pairs(n):
    out = {}
    for k in range(3, n - 2):
        for s, (t, status) in product(verified[k], verified[n-k].items()):
            wire = s + t
            assert wire not in out
            assert pa_check.classify(wire) == status
            assert pa_check.check(wire) == pa_check.check(t)
            out[wire] = status
    return out

def ref_pairs(n):
    seen = {}
    checks = 0
    # The suffix consumes >= 4 bytes: reference, context, argument, rule.
    for k in range(3, n - 3):
        for s, (atom_string, stack) in product(verified[k], prefixes[n-k-1]):
            # A first row has been checked and resets the stack. A reference
            # in the suffix is legal only if its residual stack starts with i.
            if not stack.startswith("i"):
                continue
            for op in range(13, 31):
                checks += 1
                wire = s + atom_string + bytes([op])
                status = pa_check.classify(wire)
                if status != "REJECT":
                    seen[wire] = status
    return checks, seen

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

preceding = set().union(*(set(map(pa_check.check, verified[k])) for k in range(2, 8)))
no_ref = no_ref_pairs(8)
num7, ref7 = ref_pairs(7)
num8, ref8 = ref_pairs(8)
assert not ref7 and set(ref8) == {b("0b0314000b030316"), b("0b070d000b07070f")}
assert len(verified[8]) == 1219 and len(no_ref) == 481
assert verified[8].keys().isdisjoint(no_ref.keys()) and verified[8].keys().isdisjoint(ref8.keys())
assert no_ref.keys().isdisjoint(ref8.keys())
print("strict 8 single-row typed prefixes:", len(prefixes[7]), "calls:", len(prefixes[7])*18)
print("ref candidates tested", num7, num8, "accepted", [x.hex() for x in sorted(ref8)])
for name, seen in [("one row", verified[8]), ("two rows, no ref", no_ref),
                   ("two rows, actual ref", ref8), ("total", verified[8] | no_ref | ref8)]:
    distinct = set(map(pa_check.check, seen))
    shape = Counter((not ctx, is_sentence(goal)) for ctx, goal in map(pa_check.check, seen))
    print(name, "passes", len(seen), Counter(seen.values()), shape, "distinct", len(distinct),
          "new", len(distinct - preceding))
    if name == "one row":
        print("first previously available with identical judgement",
              sorted(x.hex() for x in seen if pa_check.check(x) in preceding))
        print("within one row duplication", len(seen) - len(distinct))
    if name == "two rows, actual ref":
        print("new ref wire", [x.hex() for x in seen if pa_check.check(x) not in preceding])
assert shape == Counter({(True, True): 666, (True, False): 624,
                         (False, True): 306, (False, False): 106})
assert len(distinct) == 1272 and len(distinct - preceding) == 1220
assert len(set(map(pa_check.check, ref8)) - preceding) == 1
assert pa_check.check(b("0b070d000b07070f")) == ((), (9, 7, 7))
print("all eight-byte raw rejected", 256**8 - len(verified[8]) - len(no_ref) - len(ref8))
```
