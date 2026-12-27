"""Build the GitHub reading index with Python 3.9+ and the standard library."""
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
AREAS = {
    "combinatorics": ("组合数学与拓扑", "BCK、随机复形、Walsh 采样、独立性与零一矩阵", "discrete"),
    "information-theory": ("信息论", "Ingleton、信道编码、反馈、名单与检验", "information"),
    "number-theory": ("数论", "原始怪数、素数链、Pratt 树、短区间与逼近", "number"),
    "cyclotomic": ("圆分算术", "单位根的长度、多面体的整数分解与首次失效", "number"),
    "dynamical-systems": ("动力系统", "凸台球、标长谱、椭圆与解析障碍物", "billiards"),
    "probability": ("概率", "有界鞅、临界解析性与 Fredholm Pfaffian", "billiards"),
    "arithmetic-tensors": ("算术张量", "稳定子态、线性码、交比与有限群张量", "groups"),
    "groups": ("群论", "混特征 pro-2 恒等式及指数二子群", "groups"),
    "pro-p": ("pro-p 群与同余塔", "有限商、持久类、交换对与可检测性", "groups"),
    "k-theory": ("K 理论与形式群", "Newton 多边形、亏格五、推前与截断加法律", "ktheory"),
    "gersten": ("Gersten 复形", "横截消去、可逆有限系数与三维正合性", "geometry"),
    "tate": ("算术 Tate 类", "生成门槛、扩域倍数与维数界", "geometry"),
    "lefschetz-transfers": ("Lefschetz 对应", "从截面恢复曲线、迹、四次 K3 与有限探针", "geometry"),
    "logic": ("逻辑与计算", "参数 Büchi 算术、取值、PA 与有限步 Goodstein 计算", "discrete"),
    "beyond-arithmetic": ("开放问题探索", "环面秩、辛配对着色、接吻构型等八条路线", "explorations"),
}
EDITORIAL = {"lefschetz-transfers/projection.md"}
CAUTION = {
    "number-theory/the-fifth-divisor.md": "式 (9) 的转写待核，见复算记录末节",
    "tate/quartic-characters-at-half-rank.md": "矩阵 H 的换行待核，见复算记录末节",
    "lefschetz-transfers/threshold.md": "条件加强，增补含点集候选证明",
    "information-theory/the-exact-nilpotency-class-threshold-for-the-ingleton-inequality.md": "最小类 4 的修订稿另有 Lean 证明",
    "information-theory/finite-p-groups-violating-the-ingleton-inequality.md": "部分结论另附 Lean",
    "number-theory/tight-links-in-pratt-trees.md": "有分布假设",
    "number-theory/the-lower-tail-of-the-full-pratt-height.md": "有分布假设",
    "combinatorics/exact-private-after-one-erasure.md": "大规模稿，全规模版见 Lean",
    "groups/index-two-shared-power-tower.md": "另有同题的 pro-p 稿",
    "pro-p/dyadic-index-two-towers.md": "另有同题的群论稿",
    "cyclotomic/two-degree-twelve-witnesses.md": "次数 12 的见证，最小性另文论证",
    "cyclotomic/signed-210-degree-thirteen.md": "210 阶见证，未附完整 Lean 工程",
}
LEAN = {
    "combinatorics/bck-erasure-lean/all/README.md",
    "cyclotomic/formalization/degree-13-105/lean/README.md",
    "logic/pa-goodstein/v0.10/README.md",
    "logic/pa-goodstein/README.md",
}
def items():
    records = []
    for field in AREAS:
        for doc in sorted((ROOT / field).rglob("*.md")):
            path = doc.relative_to(ROOT).as_posix()
            if path in EDITORIAL or doc.is_symlink() or any(p.startswith(".") for p in doc.relative_to(ROOT).parts):
                continue
            text = doc.read_text(encoding="utf-8").strip()
            if not text.startswith("# "):
                raise ValueError("Missing heading in " + path)
            title = text.splitlines()[0][2:].strip()
            lean = path in LEAN or path.startswith("information-theory/lean/")
            languages = set(re.findall(r"(?m)^\x60{3}(python|js|javascript)\s*$",text))
            checks = []
            if lean:
                checks.append("Lean 复算入口")
            if "python" in languages:
                checks.append("Python")
            if languages & {"js", "javascript"}:
                checks.append("Node.js")
            if path in CAUTION:
                checks.append(CAUTION[path])
            if doc.name == "README.md" and not lean:
                checks.append("系列说明")
            records.append(dict(field=field, path=path, title=title, notes=checks))
    return records

def render(records):
    main = [
        "# 数学研究分科目录", "",
        "[仓库首页](README.md) · [八篇导读](guide/README.md) · [复算记录](REPRODUCE.md) · [分批记录](research-releases/README.md) · [快照与检索页](https://github.com/a1gaoshanlaiyige/math-research-notes/releases/tag/archive-2026-12-15)", "",
        f"下列 {len(AREAS)} 个方向共列出 **{len(records)} 份 Markdown 正文和配套说明**。每个文件计一次。上下篇、早期版本、系列说明和复算指南分别列出，数量不能当作独立定理或论文的篇数。", "",
        "分科页按原题排列。点击题名打开原文，点击导读了解前后篇关系和适用条件。程序标签说明正文附有哪些语言的代码。每份手稿的验证边界见原文，复算记录另列本次实际运行的项目。", "",
        "| 方向 | 文件数 | 主题 | 阅读路线 |", "| --- | ---: | --- | --- |",
    ]
    out = {}
    for field,(name,topics,guide) in AREAS.items():
        docs = [d for d in records if d["field"]==field]
        articles = sorted(docs,key=lambda d:(d["title"].casefold(),d["path"]))
        main.append(f"| [{name}](catalog/{field}.md) | {len(docs)} | {topics} | [导读](guide/{guide}.md) |")
        lines=[
            "# " + name, "",
            f"[分科目录](../CATALOG.md) · [专题导读](../guide/{guide}.md) · [源文件与附件](../{field}/) · [复算记录](../REPRODUCE.md)", "",
            f"{topics}。按题名排列，共 {len(docs)} 项。", "",
        ]
        if field=="lefschetz-transfers":
            lines+=["[旧快照的引用说明](../lefschetz-transfers/projection.md)记录了 P50 的前提。[增补](../supplement/README.md)收录相应候选证明和后续 K3 稿件。", ""]
        if field=="beyond-arithmetic":
            lines+=["[第五轮记录](../beyond-arithmetic/README.md)与[第六轮至第九轮增补](../supplement/README.md)分开列出。各篇讨论特例、充分条件和方法局限。", ""]
        if field=="combinatorics":
            lines+=["八位擦除以[全规模分类](../combinatorics/bck-erasure-lean/all/README.md)为准。早期范围保留作对照。", ""]
        for d in articles:
            extra=" · "+" / ".join(d["notes"]) if d["notes"] else ""
            lines.append("- ["+d["title"]+"](../"+d["path"]+")"+extra)
        out[f"catalog/{field}.md"]="\n".join(lines)+"\n\n[返回分科目录](../CATALOG.md)\n"
    main += ["","## 不随题名重复计数的材料","",
        "- [Lean、压缩包和有限计算](REPRODUCE.md)按实验分组，源文件保留原路径。",
        "- [旧选集与第一代 BCK 证明](https://github.com/a1gaoshanlaiyige/bck-nonredundancy)保留原来的公开链接，部分论文与归档重叠。",
        "- [十二月增补](supplement/README.md)的 84 份新增或修订文字另列，含[点集命题](lefschetz-transfers/projection.md)的候选证明。",
    ]
    out["CATALOG.md"]="\n".join(main)+"\n"
    return out
if __name__=="__main__":
    records=items()
    for path,body in render(records).items():
        target=ROOT/path
        target.parent.mkdir(exist_ok=True)
        target.write_text(body,encoding="utf-8")
    print(f"{len(AREAS)} areas, {len(records)} documents.")
