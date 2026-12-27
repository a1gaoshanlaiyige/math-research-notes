# 最大内接三角周长的全局误差界：不要求光滑

**独立内审，未外审；不作优先权声明。** 设 \(K\subset\mathbb R^2\) 为面积 \(\pi\) 的凸体，\(\mathbb D\) 为单位圆盘，\(d=d_H(K,\mathbb D)\) 在把 \(K\) 的 Steiner 点移至原点后计算。若 \(L_3(K)\) 为最大内接三角形周长，则
\[
 L_3(K)-3\sqrt3
 \ \ge\
 3\sqrt3\,\frac{2d^2}{\sqrt{(2d+3)^2+2d^2}+2d+3}.
\]
尤其小误差时下界为二次阶，大距离时为线性阶，两阶都不能提高。若改用到所有平移单位圆盘的最小 Hausdorff 距离，仍有同一下界和尖锐阶。允许角点，不要求靠近圆。这比[光滑局部稿](disk-triangle-local-quantitative-stability.md)的 Hausdorff 结论适用范围更宽，但不替代其对径向模态的细分控制。

## 周长读数至少是等平均支撑圆的读数

取单位圆上的等边三角形顶点 \(n_1,n_2,n_3\)，沿边的单位方向 \(e_j=(n_{j+1}-n_j)/\sqrt3\)，下标循环。令 \(x_j\in K\) 为法向 \(n_j\) 的支撑点。因为 \(e_{j-1}-e_j=\sqrt3 n_j\)，
\[
 \sum_j\|x_{j+1}-x_j\|
 \ \ge\ \sum_j e_j\cdot(x_{j+1}-x_j)
 \ =\ \sqrt3\sum_j h_K(n_j).
\]
支撑点在边界上；若点组退化，可保留极端点并把第三点移到线外，周长只会增大。三角形整体旋转后对相位取平均，得到 \(L_3(K)\ge3\sqrt3\,\rho\)，其中 \(\rho=\langle h_K\rangle\)。在圆盘上等边三角形取等；上界由三段弧角的正弦凹性给出。另一等价做法是对旋转取 Minkowski 平均，使用 \(L_3(K+K')\le L_3(K)+L_3(K')\)，这是逐边三角不等式。

## 支撑函数面积恒等式与距离

平移不改 \(\rho\)。Steiner 点是 \(\pi^{-1}\int_0^{2\pi}h_K(\theta)(\cos\theta,\sin\theta)\,d\theta\)，故移到原点后，\(h_K=\rho+u\) 中 \(u\) 只有绝对频率至少二的项。凸体支撑函数是 Lipschitz。对光滑严格凸支撑函数，由法线参数边界 \(x=h n+h'n'\) 和面积积分得到
\[
 |K|=\frac12\int_0^{2\pi}(h^2-(h')^2)\,d\theta .
\]
对一般凸体，可用正的圆周卷积核平滑支撑函数，再加趋零的正常数（相当于 Minkowski 加小圆）；平滑仍是旋转的 Minkowski 平均，且加常数使 \(h+h''>0\)。平滑支撑函数一致且在 \(H^1\) 中收敛，凸体面积也随 Hausdorff 收敛，公式保留。

按 \(u(\theta)=\sum_n\widehat u(n)e^{in\theta}\) 的均匀平均归一化，面积 \(\pi\) 给
\[
 \rho^2-1=\sum_{|n|\ge2}(n^2-1)|\widehat u(n)|^2 .
\]
因此 \(\rho\ge1\)，Cauchy–Schwarz 和 \(\sum_{|n|\ge2}(n^2-1)^{-1}=3/2\) 给 \(\|u\|_\infty^2\le(3/2)(\rho^2-1)\)（同一估计也保证 Fourier 级数绝对收敛）。凸体的 Hausdorff 距离等于支撑函数差的无穷范数。令 \(t=\rho-1\ge0\)，从而
\[
 d\le t+\sqrt{3t+\tfrac32t^2}.
\]
右边严格递增；反解为 \(t\ge 2d^2/[\sqrt{(2d+3)^2+2d^2}+2d+3]\)。代回 \(L_3(K)\ge3\sqrt3(1+t)\) 得所述界。

## 两端阶不能提高

小距离：以形心为原点、面积精确保留的径向扰动
\(r_\varepsilon=(1+\varepsilon\cos2\theta)/\sqrt{1+\varepsilon^2/2}\)
在 \(\varepsilon>0\) 足够小时严格凸且中心对称。[二阶计算](disk-maximal-triangle-second-variation.md)给 \(L_3(K)-3\sqrt3=\Theta(\varepsilon^2)\)；\(d=\Theta(\varepsilon)\) 来自径向上、下界，向外端点距单位圆盘已至少 \(c\varepsilon\)。中心对称又使平移不能改善支撑函数的无穷范数误差：对反向角取平均即可。
大距离：长边 \(2R\)、短边 \(\pi/(2R)\) 的中心矩形有面积 \(\pi\)；当 \(R\to\infty\)，其 \(d\asymp R\)，且周长读数至多三倍直径 \(O(R)\)。此处只主张两端的指数，不主张给出的常数在 \(L_3\) 不等式中最优。
