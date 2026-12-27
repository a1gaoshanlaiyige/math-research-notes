# 对称映射的半单位缺口与低维最优值

沿用[对称双线性映射](SYMMETRIC.md)的记号。设 $\mu:W\times W\to B$ 为实或复对称双线性映射，$n=\dim W$，$s$ 为全部像的线性包维数，$d=\max_y\operatorname{rank}\mu(y,-)$，$H$ 为[秩锥定理](RANKCONE.md)式 (3) 右端。

**定理（工作稿）。** 若 $s>d$，则
$$
 d-H\ \ge\
 \begin{cases}
  1/3 & n=2,\\
  11/18 & n=3,\\
  13/20 & n=4,\\
  1/2 & n\ge5 .
 \end{cases} \tag{1}
$$
前三个常数分别最优。因此不分维数的 $1/3$ 取等，当且仅当 $n=2$ 且缩小目标至全部像张成的空间后，$\mu$ 等价于 $\operatorname{Sym}^2W$ 的自然乘法。这里不主张 $n\ge5$ 的常数最优。

## 1　限制方向时保留完整的系数

取一般的 $k$ 维子空间 $P\subset W$，记
$$
 V_j(k)=\operatorname{rank}\left(
 W\otimes\Lambda^j P\longrightarrow B\otimes\Lambda^{j-1}P\right),\qquad
 H_k=\frac2{k(k+1)}\sum_{j=1}^k\frac{k+1-j}{\binom kj}V_j(k).
$$
这里 $V_j(k)$ 对应 $\mu$ 的 Koszul 收缩。缩小的是参数方向，源系数始终取整个 $W$。记 $L_y=\mu(y,W)$，$K_y=\ker\mu(y,-)$，$p_k=V_1(k)$，$q_k=V_k(k)$。于是 $p_k$ 是一般 $k$ 个 $L_y$ 的和的维数，$q_k$ 是相应 $K_y$ 的交的余维。由[一般子空间定理](RANKCONE.md)或其超平面递推，
$$
 d=H_1\ge H_2\ge H_3\ge\cdots\ge H_n=H.
$$
事实上，将从 $k$ 到 $k-1$ 的归一化递推式按 $H_{k-1}$ 的权重相加即可。所用的有限多个一般位置条件可在同一组一般向量上满足。

由[二平面上的损失](SYMMETRIC.md)知
$$
 3(d-H_2)=3d-p_2-q_2\ge 1.
$$
若这个整数至少为 2，就有 $d-H\ge2/3$，已足以推出 (1)。下文均设其等于 1。记
$$
 e=p_2-d,\qquad t=q_2-d,\qquad e+t=d-1.
$$
这里 $e\ge1$，否则一般两个 $L_y$ 相同，迫使 $s=d$。

## 2　两个方向的公共像

对一般的 $y,z$，有
$$
 \boxed{\displaystyle
 D_{yz}:=\mu(z,K_y)=\mu(y,K_z)=L_y\cap L_z\cap L_{y+z},\qquad \dim D_{yz}=t.} \tag{2}
$$
确实，$\mu(z,K_y)$ 与 $\mu(y,K_z)$ 都有维数 $t$。由最大秩的切空间条件 $\mu(W,K_y)\subset L_y$，它们都位于 $L_y\cap L_z$，又都位于 $L_{y+z}$。但 $\dim(L_y\cap L_z)=2d-p_2=t+1$，其中的 $\mu(y,z)$ 对一般的 $y,z$ 不属于 $L_{y+z}$。否则 $\mu(y,y)=\mu(y,y+z)-\mu(y,z)\in L_{y+z}$，而 $y$ 和 $y+z$ 可独立取一般值，固定后者再极化即得 $s=d$。由此得 (2)，并有直和
$$
 L_y\cap L_z=D_{yz}\oplus\mathbb F\mu(y,z).
$$

## 3　三平面上的额外损失

设 $n\ge3$，取一般的 $y,z,w$。记 $K_{yz}=K_y\cap K_z$，其余类似。设
$$
 m=q_3-q_2,\qquad I=D_{yz}\cap D_{yw}\cap D_{zw},\qquad h=\dim I.
$$
三个空间
$$
 C_y=\mu(y,K_{zw}),\qquad C_z=\mu(z,K_{yw}),\qquad C_w=\mu(w,K_{yz})
$$
均有维数 $m$，且都位于 $I$。以 $C_y$ 为例，显然它位于 $D_{yz}\cap D_{yw}$。由 $K_{zw}\subset K_{z+w}$ 和切空间条件，它也在 $L_{z+w}$ 中，故由 (2) 在 $D_{zw}$ 中。于是 $m\le h\le t$。

令 $u=V_2(3)$。将第三个外方向 $w$ 分出后，两个对角块的秩和为 $p_2+q_2$。非对角块的额外秩等于下列映射的秩，
$$
 \{(a,b):\mu(y,a)=\mu(z,b)\}
 \longrightarrow
 \frac{B\oplus B}{\{(\mu(z,c),\mu(y,c)):c\in W\}},
 \qquad (a,b)\longmapsto(\mu(w,a),\mu(w,b)). \tag{3}
$$
这是按 $y\wedge z,y\wedge w,z\wedge w$ 分解外幂后消去两个对角块的结果，第二份系数已作符号调整。

- 先取 $a\in K_y,b=0$。第一分量落在 $D_{yw}$，模掉的空间含 $D_{yz}\oplus0$，故至多贡献 $t-h$ 维。$a=0,b\in K_z$ 同理。
- 模掉上面两部分的源后，剩余的参数为共同值 $\mu(y,a)=\mu(z,b)\in L_y\cap L_z$。共同值为 $\mu(y,z)$ 时取 $(a,b)=(z,y)$，在 (3) 中为零。共同值属于 $C_y\cap C_z$ 时可取 $a\in K_{zw},b\in K_{yw}$，也映到零。由于 $\dim(C_y\cap C_z)\ge2m-h$，剩余部分至多贡献 $t-2m+h$ 维。

相加得到
$$
 u\le 3d-1+3t-2m-h\le 3d-1+3(t-m).
$$
从三维到二维的两个[超平面不等式](HYPERPLANE.md)的非负整数余量为
$$
 a=6p_2-3p_3-u,\qquad c=6q_2-3q_3-u .
$$
因 $q_2=d+t,\ q_3=q_2+m$，上面的计算给出 $c\ge1$。又 $a\equiv c\pmod3$，故 $a+c\ge2$。于是
$$
 \boxed{\displaystyle d-H_3=d-H_2+\frac{a+c}{18}\ge\frac49.} \tag{4}
$$
本步若只要求 $n\ge3$，则 $4/9$ 已经最优，例子见第 5 节。

## 4　四个方向的整除限制

设 $n\ge4$。因为
$$
 H_4=\frac{2V_1(4)+V_2(4)+V_3(4)+2V_4(4)}{20},
$$
由 (4) 得 $d-H_4\ge9/20$。若达到 $9/20$，由于 $H_3$ 是 $1/18$ 的整数倍，必有 $d-H_3=4/9$。写出从四维到三维的三个超平面余量，
$$
 \begin{aligned}
 A&=20p_3-12V_1(4)-2V_2(4),\\
 B'&=20u-6V_2(4)-6V_3(4),\\
 C&=20q_3-2V_3(4)-12V_4(4).
 \end{aligned}
$$
这些都是非负偶数。但取等将要求
$$
 A+C+\frac23 B'=120(H_3-H_4)=\frac23,
$$
不可能。因此 $d-H_4\ge10/20=1/2$。这就给出了全部 $n\ge4$ 的半单位缺口。

## 5　完整源在低维的最优值

只剩 $n=2,3,4$ 的精确常数。式 (2) 下有 $e\ge1,t\ge0,e+t=d-1,d+t=q_2\le n$。故 $d\ge2$，且在这三个维数中，$t>0$ 的可能性只有 $n=4,d=3,e=t=1$。

### 公共核情形

若 $t=0$，对一般的 $y,z$ 有 $K_y=K_z$，因而存在维数 $n-d$ 的公共核。对称性给出分解
$$
 W\times W\longrightarrow U\times U\longrightarrow
 \operatorname{Sym}^2 U\longrightarrow B,\qquad \dim U=d .
$$
去掉最后的线性映射只会增加各个收缩秩。记 $\operatorname{Sym}^2 U$ 的自然乘法在 $U$ 上给出的第 $j$ 个收缩秩为 $R_j$。有
$$
 R_j=d\binom dj-\binom d{j+1},\qquad 1\le j\le d .
$$
事实上，源 $U\otimes\Lambda^j U$ 看作 $j+1$ 个张量因子中后 $j$ 个交替的空间。收缩矩阵的核条件为前两个因子对称化给零，恰使全部 $j+1$ 个因子交替。令其他 $R_j$ 为零。将公共核中的外方向重新计入后，得到
$$
 V_j(n)\le\sum_{i=0}^{n-d}\binom{n-d}i R_{j-i}.
$$
右端在没有最后映射损失时实现。直接计算如下。

| $n$ | $d$ | 各次秩上界 | $d-H$ 下界 |
|---:|---:|---|---:|
| 2 | 2 | $3,2$ | $1/3$ |
| 3 | 2 | $3,5,2$ | $11/18$ |
| 3 | 3 | $6,8,3$ | $11/18$ |
| 4 | 2 | $3,8,7,2$ | $3/4$ |
| 4 | 3 | $6,14,11,3$ | $17/20$ |
| 4 | 4 | $10,20,15,4$ | $17/20$ |

当 $n=2$ 时，$s>d=2$ 已迫使到像空间的最后映射为同构。

### 四维的其余情形

设 $n=4,d=3,e=t=1$。对一般 $y$ 把 $\mu$ 模掉 $L_y$，得到对称映射 $\nu$，其最大秩为 $e=1$。此时其像张成一条直线。事实上，一般 $z$ 的 $\nu(z,z)\ne0$，$\ker\nu(z,-)$ 是超平面。由切空间条件及对称性，模掉 $\operatorname{im}\nu(z,-)$ 后，$z$ 和该超平面均在根基中。因此 $s=d+1=4$。由目标维数和对称性得到
$$
 (V_1(4),V_2(4),V_3(4),V_4(4))\le(4,16,15,4).
$$
其中 $V_3(4)\le15$ 使用了上文全交替核的一维子空间。代入即得 $d-H\ge13/20$。

取二维空间 $U,V$，以 $W=U\oplus V$ 和 $B=U\otimes V$ 定义对称乘法
$$
 \mu((x,y),(x',y'))=x\otimes y'+x'\otimes y.
$$
对 $x,y$ 均非零的一般参数，像为 $x\otimes V+U\otimes y$，故 $d=3$。其四个收缩秩正好为 $4,16,15,4$。在坐标基下取前三个方向为
$$
 (1,2,1,-1),\qquad(2,3,0,1),\qquad(1,-2,3,0).
$$
该三平面的秩为 $4,11,4$，故其 $H_3=23/9$ 达到 (4) 的上界。一般三平面上的 $H_3$ 只能更大，由 (4) 仍等于此值。四维完整源同时达到 $13/20$ 的下界。

[复算程序](planes_check.py)只用标准库，直接构造上述例子的收缩矩阵并作有理数消元。它还核对表中的公共核扩张、每次限制的余量和三维、四维之间的整除计算。一般映射的估计依赖第 2、3 节的论证。
