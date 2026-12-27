# 最大内接三角形周长：圆盘附近的定量稳定性

**独立内审，未外审。** 设 \(K\) 是面积 \(\pi\) 的凸体，以形心为原点。若其径向函数 \(r\) 在 \(C^2\) 范数中充分接近 1，令
\[
 r=\frac{1+f}{\sqrt{1+\langle f^2\rangle}},\qquad \langle f\rangle=0
\]
（\(\langle\cdot\rangle\) 表示均匀角平均）。令 \(p\) 是 \(f\) 的三倍频投影（旋转 \(0,2\pi/3,4\pi/3\) 后取平均），\(P=\max p\)，\(h\) 是剔掉 \(p\) 和一阶谐波后的 \(f\)。记 \(D=L_3(K)-3\sqrt3\)。存在统一常数 \(c>0\) 使
\[
 D\ \ge\ c\bigl(P+\langle |h'|^2\rangle\bigr)\
 \ge\ c'\|f\|_{H^1}^2\
 \ge\ c'' d_H(K,\mathbb D)^2 .
\]
圆盘 \(\mathbb D\) 与 \(K\) 同形心。结论是局部的，不只沿固定扰动方向有效；不主张这里的常数最优。

## 1. 三倍频项由固定角捕捉

写 \(A=\langle f^2\rangle,\ \epsilon=\|f\|_{C^2},\ s=\sqrt3/2,\ c_0=1/2\)。相差 \(2\pi/3\) 的两条半径端点，其弦长至少是 \(s\) 乘两半径之和。三条边相加，在 \(p=P\) 的相位给 \(D\ge 6s[(1+P)/\sqrt{1+A}-1]\)。又 \(\langle p\rangle=0\) 蕴含 \(\langle |p|\rangle\le2P\)，故
\[
 \langle p^2+(p')^2\rangle
 \le (\|p\|_\infty+\|p''\|_\infty)\langle |p|\rangle
 \le C\epsilon P.
\]
形心条件 \(\langle (1+f)^3 e^{i\theta}\rangle=0\) 给一阶谐波 \(l\) 的 \(H^1\) 范数平方至多 \(CA^2\)（取一阶系数并用 \(|f|\le\epsilon\)），故由正交分解和小 \(\epsilon\) 得 \(A\le C(\epsilon P+X)\)，其中 \(X=\langle (h')^2\rangle\)。于是 \(D\ge aP-bX\) 对固定 \(a>0,b>0\) 成立。

## 2. 显式角度微调与统一误差

在相位 \(\phi\) 的三个等分角 \(\theta_j=\phi+2\pi j/3\) 写 \(f_j=f(\theta_j)\)，令 \(\mathcal L\) 为三点循环拉普拉斯，在零和子空间上等于 \(3I\)。试验顶点角为 \(\theta_j+v_j\)，其中
\[
 B_j=2sf'_j+\frac{c_0}{2}(f_{j-1}-f_{j+1}),\qquad
 v=\frac2s\,\mathcal L^{-1}B_0,
\]
\(B_0\) 表示去掉三坐标均值。整体转角已由 \(\phi\) 参数化。直接展开边长并相加，超额周长为
\[
 2s\sum_j f_j-3sA
 +\frac{c_0^2}{4s}\sum_j(f_j-f_{j+1})^2
 +B_0^\top v-\frac{s}{4}v^\top\mathcal Lv+\mathcal R.
\]
交叉项来自每条边的 \(\frac{c_0}{2}(f_j+f_{j+1})(v_{j+1}-v_j)\)，角动带来的径向一阶变化另给 \(2s\sum f'_jv_j\)。所选 \(v\) 将最后的显式角度项变为 \(B_0^\top\mathcal L^{-1}B_0/s\)。

逐相位 \(\|v\|_\infty\le C\epsilon\)，并且
\(r(\theta_j+v_j)=1+f_j+f'_jv_j-A/2+e_j\)，
\(|e_j|\le C\epsilon(A+v_j^2)\)，用二阶 Taylor 和 \(A\le\epsilon^2\) 即得。边长函数在等边数据附近光滑且三阶导有界；所有展开中被丢掉的混合项及余项由 \(C\epsilon[A+\sum_j(f_j^2+v_j^2)]\) 逐相位控制。\(p\) 对 \(B_j\) 的贡献为常向量，所以 \(v\) 只依赖 \(g=h+l\)；平均误差因而至多 \(C\epsilon(A+\langle (g')^2\rangle)\)。这一步给出邻域内统一余项，而不是以某个固定扰动方向为常数。

## 3. 控制二次量与锋利指数

相位平均让线性项消失。对任意相位，非三倍频 \(g\) 的三个取值和为零，这也适用于其导数。\(B_0\) 的贡献在 \(h,l\) 间正交，边差平方项非负。令 \(U\) 为移相 \(2\pi/3\) 的酉算子。对 \(h\)，\(U^{-1}-U\) 的 \(L^2\) 算子范数至多 \(\sqrt3\)，且 \(\|h\|_2\le\|h'\|_2/2\)（最低频 2）。因而
\[
 \left\|2sh'+\frac{c_0}{2}(U^{-1}-U)h\right\|_2
 \ \ge\ (2s-c_0\sqrt3/4)\|h'\|_2.
\]
平均角度增益至少是此平方除以 \(s\)，大于 \(3sX/4\)，后者已覆盖 \(-3s\langle h^2\rangle\)。剩下的负项与统一误差均至多 \(C\epsilon P+C\epsilon X\)，借助第一节的 \(l,p\) 控制可得 \(D\ge a'X-C\epsilon P\)（缩小邻域）。和 \(D\ge aP-bX\) 取合适固定权重的凸组合，得 \(D\ge c(X+P)\)。

圆上一维 Sobolev 不等式和零均值条件给 \(\|r-1\|_\infty\le C\|f\|_{H^1}\)，径向对应点又给 \(d_H(K,\mathbb D)\le\|r-1\|_\infty\)。二次指数不能换成更小的幂：[保面积的 \(\cos2\theta\) 方向](disk-maximal-triangle-second-variation.md) 给 \(D=\Theta(t^2)\)，而 \(H^1\) 与 Hausdorff 距离均为 \(\Theta(|t|)\)。该方向中心对称，形心条件自动成立；取向外的径向端点也直接给同阶 Hausdorff 下界。
