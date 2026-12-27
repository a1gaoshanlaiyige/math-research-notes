# 辛配对着色中的单色团概率

[中英试算页](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/cliques.html) · [分类工作稿](https://a1gaoshanlaiyige.github.io/math-research-notes/supplement/read.html#r9-ramsey-classification) · [原始研究归档](https://doi.org/10.5281/zenodo.25696114) · [精确计数](cliques.js) · [复核程序](CheckCliques.py)

四个点，固定均匀独立标签。参数从 $d=3$ 变到 $d=4$ 时，哪一种规则更少出现单色团？

| $k,d$ | 公平随机 | 椭圆二次型 | 较小者 |
| --- | --- | --- | --- |
| 4, 3 | $134/4096$ | $145/4096$ | 公平 |
| 4, 4 | $1036/32768$ | $1029/32768$ | 椭圆 |
| 5, 2 | $64/16384$ | $49/16384$ | 椭圆 |

## 模型与结论范围

每个顶点独立地抽取 $(X,S)$。$X=(a,b)$ 在 $\mathbf F_2^{2d}$ 上均匀，给定 $X$ 后用同一条条件分布抽取翻色位 $S$。允许标签重复。配对为 $B((a,b),(c,e))=a\cdot e+b\cdot c$。边色为 $B(X_i,X_j)+S_i+S_j$，零表示红色，一表示蓝色。

- **公平随机**。每个标签上取 $S=0,1$ 的概率各为一半。
- **椭圆规则**。用 $Q(a,b)=a\cdot b+a_1+b_1$，令 $S=Q(X)$。整体翻转所有位不改变边色。

[CLASSIFICATION.md](https://github.com/a1gaoshanlaiyige/math-research-notes/blob/fec9a0538e28425622a81530cf5c28e23cf70267/beyond-arithmetic/ramsey/CLASSIFICATION.md) 主张全部极小规则如下。$k=2$ 时任意。$k=3$ 或 $k=4,d\le3$ 时逐标签公平。其他情形为极化到 $B$ 的椭圆二次型及其整体取补。分类结论依赖该稿列出的各篇证明。下述计数仅比较两条具体规则，不能据此排除其他条件分布，也没有给出一般 Ramsey 数的新界。

## 分母为什么不同

固定第一个标签，记 $n=k-1$、$N=4^d$，差向量 $v_i=X_{i+1}+X_1$ 仍独立均匀。以下均数有序元组。

公平规则下，给定第一点的翻色位，为使连到第一点的边全为颜色 $c$，其余 $n$ 个翻色位已唯一确定。剩余边满足要求当且仅当 $B(v_i,v_j)=c$ 对一切 $i<j$ 成立。每个颜色计数除以 $(2N)^n$。

椭圆规则下边色是差向量的 $Q$ 值。现在还需 $Q(v_i)=c$，其余条件仍为 $B(v_i,v_j)=c$。每个颜色计数除以 $N^n$。

## 红色的另一种递推

两个模型都令 $C_{0,0}=1$，其他初值为零。设前 $j$ 个差向量张成 $r$ 维全迷向空间 $U$，在椭圆模型还要求 $Q$ 在 $U$ 上恒为零。下一个向量取自 $U^\perp$。商 $U^\perp/U$ 的维数为 $2(d-r)$。令 $t=2^{d-r}$，商上允许的向量数为

$$
A_r=\begin{cases}
t^2 & \text{fair},\\
(t^2-t)/2 & \text{elliptic}.
\end{cases}
$$

第二行来自二次型的符号和。全空间的符号和为 $-2^d$。把符号按 $U$ 的陪集相加，$U^\perp$ 之外的每个陪集总和为零，之内的每个陪集贡献其符号乘 $2^r$。所以商的符号和为 $-2^{d-r}$。零陪集给出 $2^r$ 种保秩选择，其余选择升秩。每个 $C_{j,r}$ 对下一行给出

$$
C_{j+1,r}\mathrel{+}=2^r C_{j,r},
\qquad
C_{j+1,r+1}\mathrel{+}=2^r(A_r-1) C_{j,r}.
$$

最后对秩求和。椭圆规则到 $r=d-1$ 停止升秩。原版 [minimum.py](https://github.com/a1gaoshanlaiyige/math-research-notes/blob/fec9a0538e28425622a81530cf5c28e23cf70267/beyond-arithmetic/ramsey/minimum.py) 经另一组秩分布计算椭圆红团数。

## 蓝色计数

公平规则下，前 $2m$ 个向量的配对矩阵对角为零，其他元素为一。该矩阵非退化，取辛基后可逐对选择。第 $i$ 对有 $(4^{d-i}-1)4^{d-i}/2$ 种选法，$0\le i<m$。若还剩一个向量，乘 $4^{d-m}$。若 $m=\lfloor n/2\rfloor>d$，总数为零。见 [NOTE §5](https://github.com/a1gaoshanlaiyige/math-research-notes/blob/fec9a0538e28425622a81530cf5c28e23cf70267/beyond-arithmetic/ramsey/NOTE.md)。

椭圆规则按 [SECOND §4](https://github.com/a1gaoshanlaiyige/math-research-notes/blob/fec9a0538e28425622a81530cf5c28e23cf70267/beyond-arithmetic/ramsey/SECOND.md) 的有序计数，每次续接两点。给定前 $2m$ 个向量，$m<d$，新向量等于旧向量之和加正交补中的 $w$，需 $Q(w)=b$，其中 $b=(m+1)\bmod2$。令 $t=2^{d-m}$、$G=-t\epsilon_m$，$\epsilon_m$ 按 $1,-1,-1,1$ 循环。正交补的符号和为 $G$。取一点的选择数为 $U=(t^2+(-1)^bG)/2$。若要续接两点，先排除 $w=0$，再在 $B(w,w')=1$ 上数 $Q(w')=b$。两点总乘数为

$$
(U-\mathbf1_{b=0})(t^2/2-bG)/2.
$$

满 $2d$ 个向量之后，若 $d$ 为奇数还允许唯一的末向量。超过 $2d+1$ 个差向量时没有蓝团。

## 复算

解压十二月增补，找到 `r9/beyond-arithmetic/ramsey`。下载当前目录的 `CheckCliques.py` 和 `cliques.js` 到同一个文件夹，在该文件夹运行下列命令。将末尾目录替换为解压后的真实位置。

```sh
python3 -S CheckCliques.py /path/to/r9/beyond-arithmetic/ramsey
```

需要 Python 3.10 以上、Node.js 18 以上，无须其他依赖。程序校验原版 [check.py](https://github.com/a1gaoshanlaiyige/math-research-notes/blob/fec9a0538e28425622a81530cf5c28e23cf70267/beyond-arithmetic/ramsey/check.py) 和 minimum.py 的 SHA-256。核对 $2\le k\le64,\ 1\le d\le16$ 的全部 1,008 组分数、颜色计数、候选规则和小数近似，另在 $d\le3,\ N^{k-1}\le262144$ 的 16 组上直接穷举差向量。试算页输入范围只限制浏览器的显示。

**来源和署名。** a1gaoshanlaiyige 参与原稿研究和核验。原稿 NOTE 第 6 节注明，五维接吻数方向的合作者提出了五点问题的四次型半正定证书。此处保留该贡献说明。OpenAI Codex（GPT-6）整理本页、商空间递推及交互复算程序。未经外部同行评议，不主张优先权。文稿采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)，代码及第三方资料保留原条款。
