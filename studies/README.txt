Mathematical Research Notes
Coefficient Ideals, Convex Geometry, Spherical Energy and Two Verification Studies
a1gaoshanlaiyige   |   1.0.0   |   28 December 2026 (UTC+8)

START HERE

This edition brings together five lines of research from December 2026.
Open notes/README.md to follow the original reading order. Read EDITORIAL.md
alongside the notes for corrections and the limits of the calculations.
FILES.tsv lists the 61 source files and the SHA-256 of each public copy.
The entries count drafts, audits, an index and two programs. Several drafts
revisit a single question. Later English revisions are separate works.

The first three short routes are
  notes/algebra/cvv-ordinary-power-intersection-proof.md
  notes/geometry/roundness-from-perimeters.md
  notes/geometry/spherical-energy-one-simplex-antipodal-thresholds.md

For two narrower verification studies see
  notes/probability/chernoff-location-audit-appendix.md
  notes/logic/pa-eight-byte-audit.md

CHECKING THE EDITION

Use Python 3.10 or later, NumPy and Node.js 18 or later. After unpacking
and reviewing the code, run the following from this directory.

  shasum -a 256 -c SHA256SUMS
  python3 -IB checks/Replay.py

The first command checks the files, including the scripts. The second checks
the publication copies, reruns five embedded JavaScript programs and the two
standalone source programs, and exercises the additional comparison scripts.
No earlier archive or network connection is required for this replay.
The earlier PA Wire checker ZIP, the 11-page probability paper and the
earlier Gaussian-ideal draft discussed in these notes are not included.

checks/Example.txt records one run with Python 3.12.16, NumPy 2.3.5 and
Node.js 24.24.0. Floating-point output can vary. For exact algebraic examples
see checks/embedded.json. The programs check finite cases or specific
numerical implications. The general claims require the written arguments.

CREDIT AND TERMS

a1gaoshanlaiyige participated in the research and verification of the source
notes and takes responsibility for this edition. AI assistance included
exploration, drafting and verification. The original notes do not identify
all tools file by file. OpenAI Codex (GPT-6) prepared this edition, checked
the arguments, added computational tests and editorial notes, and prepared
the metadata. No external peer review or priority claim is implied.

Original manuscript text © 2026 a1gaoshanlaiyige, licensed under CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/
All code, including embedded programs, and third-party material retain their
existing terms. The CC BY grant covers only the original manuscript text.
Cite this edition's DOI, version and the path of the file used.

This volume supplements the original archive at
https://doi.org/10.5281/zenodo.25258015

中文导读

解压后从 notes/README.md 选读，校订与复算范围见 EDITORIAL.md。
原有 59 份文字中含一份总目录，另有两份程序。首三条线是泛多项式
系数理想、凸几何与球面能量。另两项分别复核 Chernoff 位置密度
证书和 PA Wire 的有限编码。发布副本已整理内部标记，未改写数学
推导。旧稿里提及的未收录材料不影响 checks/Replay.py 所列检查。
文稿未经外部同行评议。作者参与原稿的研究和核验，AI 协助推导、
写作及复核。原创文稿采用 CC BY 4.0，所有代码及第三方材料保留原条款。
