# 第三辑复算说明 · Reproduction guide

[导读及文献](README.md) · [固定版本和附件](https://github.com/a1gaoshanlaiyige/math-research-notes/releases/tag/third-look-2026-12-16) · [第二辑的复核范围](../second-look/VERIFY.md)

Run the following from the repository root. Use Python 3.10 or later. All Python checks in this supplement use only the standard library. CSV and HTML output paths must be new. A single check can be run without the others.

```sh
python3 tools/check_archive.py
cd third-look
python3 check_tables.py
python3 verify_bck.py
python3 check_slim.py
python3 verify_facet.py
python3 check_star.py --csv polar105-star.csv
python3 check_valuation.py
python3 check_triangles.py
```

The last command reads the [archived face tables](../combinatorics/finite-certificates-for-essential-triangles.md). With a separate copy of that file, pass its path as the first argument. It reads data and never runs the code in the manuscript.

## 105 阶的邻域与离线检查

[verify_facet.py](verify_facet.py) forms the active columns in a tensor basis, checks the basis determinant and computes the relation matrix by rational elimination. With opposite generic choices it gets 2,221 unit simplices in one direction and 2,093 unit simplices plus 64 of volume two in the other. The two normalized volumes agree.

[check_star.py](check_star.py) computes the positive circuits of the 52 relation rows, the first blocking cell on each ray, and canonical representatives under independent permutation of all three axes. It uses fraction-free elimination and both lifting directions for each nonintegral orbit. The table excludes the centre unless stated otherwise.

| Support size | 1 | 2 | 3 | 4 | 5 | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Row-type selections | 1 | 6 | 10 | 14 | 9 | 40 |
| Cell supports | 10 | 44 | 232 | 664 | 874 | 1,824 |

Each data row is one vertex. Row IDs start at 0 after the CSV header. The 105 integer coordinates are slack numerators.

| Field | Meaning |
| --- | --- |
| `orbit` | A label for an equivalence class. Only the centre has label 0. |
| `support` | Count of central zero cells that become positive. |
| `denominator` | Least common denominator $b$ of the slacks. |
| `stabilizer` | Order of the stabilizer. Orbit size is $3!\,5!\,7!$ divided by this number. |
| `active` | Number of zero slacks. The excess in the paper is this count minus 48. |
| `normalized_volume` | Normalized 47-volume of the dual facet. Omitted for $b=1$, whose weight is zero. |
| `n0` through `n104` | Slack $w_{ijk}=n_t/b$ for $t=35i+7j+k$. The corresponding root has exponent $35i+21j+15k$ modulo 105. |

**怎样避免重复计数。** 先去掉中心和分母一的行。对每个轨道只取一行。分母二的 917 个邻居里，有两个轨道各出现两次。按分母和超出 48 的零格数分组，可得论文末表。

| $b$ | 0 | 1 | 2 | 3 | 4 | 5 | Sum |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 235 | 2,395 | 13,577 | 41,986 | 37,760 | 10,469 | 106,422 |
| 3 | 71 | 391 | 481 | 0 | 0 | 0 | 943 |
| 4 | 10 | 35 | 0 | 0 | 0 | 0 | 45 |

The centre contributes 2,221 separately. All the nonintegral representatives have trivial stabilizer. Their contribution to the lower bound is
$$
3\,628\,800(2221+106422+2\cdot943+3\cdot45)=401\,577\,523\,200 .
$$

### A second check in a browser

```sh
python3 build_view.py polar105-star.csv polar105.html
```

Open `polar105.html` locally, or use the [prebuilt page](https://github.com/a1gaoshanlaiyige/math-research-notes/releases/download/third-look-2026-12-16/polar105.html). It includes the data. The page performs every check offline. Click a cell to inspect its three lines, or switch to changes relative to row 0. Row 800 exhibits a nonintegral facet of normalized volume 10,469 and row 1810 has denominator four.

Select **Check all 1,825 tables** or, optionally, use Node.js.

```sh
node polar.js polar105-star.csv
```

[polar.js](polar.js) verifies all 71 line sums, common denominators, exact support counts and distinctness. Rank 48 over the prime field of order 65,521 implies rank 48 over the rationals. Two distinct feasible vertices with common active columns of rank at least 47 in dimension 48 lie on a common edge. For each table the program tries all 720 permutations of the first two axes before sorting columns, recalculates each stabilizer, and checks the partition into 1,806 classes including the centre. It reads facet volumes from the CSV. Use the Python enumeration for the volume computations and for exhaustion of the neighbours of this particular vertex. No computation here enumerates the entire polar.

## Other finite checks

- [check_tables.py](check_tables.py) reads the three TeX files. It checks the BCK tables and all 48 lookup digits, the port table and denominator-seven example, and the central array, six marking rounds, 16-cell chain, 52 Gale rows and hand-volume subtotals. It does not interpret mathematical prose.
- [verify_bck.py](verify_bck.py) tests 27 colour words, 512 bit words, the two six-cycle certificates and five products. In each product it constructs one satisfying assignment and a private witness for every constraint. The run covers 3,259 private witnesses and 4,530,368 clause checks per predicate. For the original integer bounds see the [companion repository](https://github.com/a1gaoshanlaiyige/bck-nonredundancy/tree/fba399f2293135bff9d5c30a7f2acdfb17201c41).
- [check_slim.py](check_slim.py) reconstructs all allowed cells from margins and projects the complete line system by rational elimination. Five instances have dimensions 0, 1, 2, 0 and 1. The fourth has 324 two-cell lines, 18 three-cell lines, rank 234 and the six nonzero multiples of $1/7$ below one as weights. The general polynomial-time transformation requires the paper argument.
- [check_valuation.py](check_valuation.py) scans six parameter triples. For each of the 5,330 input tables it tests the first two periods of the proposed exponent spectrum. Exactly 86 tables are valid. This includes composite base four.
- [check_triangles.py](check_triangles.py) checks 52 irreducible triangulations for topology, irreducibility and distinctness. It solves a mod-two boundary system and transports local orientations. It directly reclassifies the children of 2,886 torus, 138 projective-plane and 4,163 Klein-bottle splits and compares with the link rule. Later splits use the link rule. Forward order gives 37, 5 and 315 distinct certificates. After pairwise domination the two type orders both reproduce the printed 2, 2 and 20 rows. Exhaustion uses the published classification counts. The proof of the general interchange lemma is separate.

## Lean 4.26.0

Use the official distribution with Std. The working directory is still `third-look`. No Mathlib dependency is needed here.

```sh
python3 check_certificate.py --negative
```

The checker pins the SHA-256 of [ArithmeticCertificate.lean](ArithmeticCertificate.lean), runs Lean with `--trust=0 -DwarningAsError=true` in a fresh directory and checks seven axiom reports. Their union is `propext`, `Classical.choice` and `Quot.sound`. Two altered copies must fail with the expected diagnostics. One changes the atom count from one to zero and the other swaps the valuation arguments. The checked declaration [Flat.theorem_one](ArithmeticCertificate.lean#L773) quantifies over the base after choosing the formula. [Flat.matrix_spectrum](ArithmeticCertificate.lean#L779) gives the exponent spectrum. The file reconstructs the argument of the [archived manuscript](../logic/one-valuation-and-a-product-table.md) and does not cover its Theorem 2, the DPRM reduction or elimination without a valuation.

## BCK asymptotic bounds in Lean and Mathlib

The [follow-up note](RealBounds.md) gives the statements, proof outline and commands for [RealBounds.lean](RealBounds.lean) and [its checker](check_real_bounds.py). It uses the pinned Mathlib project in the second supplement and eleven files from the companion repository. It checks the natural-logarithm constants for both predicates, strict prefix chains and necessary support for the complemented costs. This addition postdates the third release. The PDF uses a different choice of field order.

## Natural densities of radix spectra

The [later paper and proof guide](radix/) include commands for [the Lean checker](radix/check_lean.py) and [independent checks of the numerical table](radix/check_rows.py). The Lean development uses the same product-table certificate and the second collection's locked Mathlib. It constructs one formula for each finite system of equations and proves its density. The [fourth-power example](radix/Examples.lean#L94) has density one with unbounded gaps. Applying the general result to a universal system and deriving the Turing-degree theorem use paper arguments. This follow-up is outside the fixed third release.

## Building the three manuscripts

Each source is self-contained. Compile each twice with pdfLaTeX for references. The checks above are independent of TeX. PDF bytes can vary with the TeX distribution and build date.

```sh
for doc in bck slim facet105
do
  pdflatex -no-shell-escape -halt-on-error "$doc.tex"
  pdflatex -no-shell-escape -halt-on-error "$doc.tex"
done
```

Tested on macOS arm64 with Python 3.12.16, Node.js 24.24.0 and Lean 4.26.0. All new Python checks were also run with optimization enabled.
