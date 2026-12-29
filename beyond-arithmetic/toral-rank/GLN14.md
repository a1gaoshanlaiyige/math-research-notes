# 读 constantterm/gln 时可以单独核对的两个秩计算

阅读版本固定为 [9924a353](https://github.com/constantterm/gln/tree/9924a353b78b2920c20fdf585ae0e302d6206451)。这里分开记录源码入口、在给定公理下能直接推导的式子，以及本项目用到的有限维情形。

## 1　先区分命题和证明入口

[comparator.json](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/comparator.json) 将 [Challenge](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean) 指为题面模块，将 [Results.All](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Results/All.lean) 指为解答模块。后者导入主结果、定义、扩展结果，以及 Statement、Shtuka、Lefschetz 三个条款定义文件。

本次仅做文本核对。配置列出 3858 个不同名字，其中 29 个以 `Results.` 开头。题面末尾这 29 处均有证明占位。对照 [Main](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Results/Main.lean)、[Definitions](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Results/Definitions.lean)、[Beyond](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Results/Beyond.lean) 中分别 24、3、2 个定理，从行首的 theorem 至首个赋值符截取声明并合并空白，按名字逐一比较，29 份声明文本均匹配。这不能代替 Lean 展开依赖、比较类型和审查公理。本次没有运行 Lean 构建或 comparator，不能据此判定仓库所列大定理的证明状态。

例如 Definitions 中的 shtukas_definition 引用 [AbelianMotives.shtukas](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Motives/AbelianVarieties/ClassicalResults/Assembly/MainTheorems/Shtukas.lean)。后者先取底与一套满足计数条件的数据，再调用 Shtuka.theoremD、Lang.theoremE 和正性结果。研究存在性时需要逐层检查这些依赖。以下只拆解另一个文件中的条件秩命题。

## 2　如何避免对无穷秩作减法

在 [Shtuka 条款](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Results/Clauses/Defs/Shtuka.lean) 中，St_shtuka_rank 是命题的定义。给定该文件的 TensorPowers 和 Shtuka 数据，取合法的非负函数 $\varphi$，记 $w_0=\int\varphi\,d\mu$。

首先，$\varphi\le\psi$ 时，对非零 $l$ 由 s2 有
$$
 K(l,\psi)=K(l,\varphi\vee\psi)=K(l,\varphi)\wedge K(l,\psi).
$$
故 $K(l,\psi)\le K(l,\varphi)$。

再取一变量的 $l=1$，写 $K=K(1,\varphi)$，$T(w)=T_1(w)$。单元素指标集上的自嵌入是恒等，故 ext_refl 把 s1_compl 化为 $T(w_0)$ 与 $K$ 互补。若 $w\ge w_0$，单调性与模律给出
$$
 T(w)= T(w)\wedge(T(w_0)\vee K)
     = T(w_0)\vee(T(w)\wedge K).
$$
末式两个因子的交为底元。于是由秩的模恒等式及底元秩为零，
$$
 w=w_0+\operatorname{rk}(T(w)\wedge K).
$$
这里 $0\le w_0\le w$，两端给定数均有限，故交的秩为 $w-w_0$。整个推导无需从顶元的秩中减去 $K$ 的秩。这个区别在秩取值为扩展非负实数时有用。

## 3　在本项目里怎样使用

[Statement 条款](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Results/Clauses/Defs/Statement.lean) 中的 subDist 以和与交的长度之差度量两个子对象。在有限维空间中，令 $Z=X\cap Y$，有
$$
 \dim(X+Y)-\dim Z=\dim(X/Z)+\dim(Y/Z)
 \ \ge\ |\dim X-\dim Y|.
$$
三角不等式也可直接核对。对第三个空间 $U$，有
$\dim(X\cap U)\ge\dim(X\cap Y)+\dim(Y\cap U)-\dim Y$，因为右边至多为三重交的维数。将各距离写成两维数之和减去交维数的两倍即可。

在[第四列稿第 5 节](WINDOWBLOCK.md)中，把 $X,Y$ 换成真实收缩与分块收缩在同一外次数的像。若只知道一个过滤，就将像与过滤相交，再与各层实际贡献比较。这样可以逐项计算误差，不需要两个矩阵的像有同一组基。这里用到的有限维公式已有直接证明，主丛的推导不依赖上述仓库的算术结论。
