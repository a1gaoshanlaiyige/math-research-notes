# 最大内接三角周长与平均支撑线的定量差

**独立内审，未外审。** 对任意有内点的平面紧凸体 \(K\)，令 \(h=h_K\) 为支撑函数，\(\rho=\langle h\rangle\) 为平均支撑线距离，\(u\) 为 \(h\) 去掉常数项和一阶谐波后的函数。平均用 \(d\theta/(2\pi)\) 归一。则
\[
 L_3(K)-3\sqrt3\,\rho\ \ge\
 \frac{81}{128\,\operatorname{diam}(K)}\langle |u'|^2\rangle.
\]
特别地，平均支撑线下界仅圆盘（允许平移）取等，不要求固定面积或光滑性。系数来自证明中的统一估计，不主张在这个不等式中最优。

## 支撑接点的逐边误差

在 \(h\) 可导的角度 \(\theta\)，支撑点为 \(x(\theta)=h(\theta)n(\theta)+h'(\theta)n^\perp(\theta)\)，其中 \(n=(\cos\theta,\sin\theta)\)，\(n^\perp=(-\sin\theta,\cos\theta)\)。这是因为支撑点沿法向的分量为 \(h\)，沿切向的分量在可导时唯一为 \(h'\)。\(h\) Lipschitz，故公式适用于几乎处处；三等分相位只需排除三个平移后的零测集合。

取一条基准等边边，其两端法向角为 \(\phi\pm\pi/3\)，理论边方向为 \(e=n^\perp(\phi)\)。支撑点差向量 \(y=x(\phi+\pi/3)-x(\phi-\pi/3)\) 的横分量（在 \(n(\phi)\) 上）为
\[
 T h(\phi)=\tfrac12[h(\phi+\pi/3)-h(\phi-\pi/3)]
 -\tfrac{\sqrt3}{2}[h'(\phi+\pi/3)+h'(\phi-\pi/3)].
\]
由
\[
 (|y|-e\cdot y)(|y|+e\cdot y)=|Th(\phi)|^2,\qquad
 0\le |y|+e\cdot y\le 2\operatorname{diam}(K)
\]
得逐边缺口至少为 \(|Th(\phi)|^2/[2\operatorname{diam}(K)]\)，包括 \(y=0\) 的情况，无需除以某条具体边长。三条投影之和为三条支撑距离之和乘 \(\sqrt3\)，见[全局圆盘误差界](disk-triangle-global-nonsmooth-stability.md)。将三条边都代入，整体旋转后取平均，得
\[
 L_3(K)-3\sqrt3\,\rho
 \ \ge\ \frac{3}{2\,\operatorname{diam}(K)}\langle |Th|^2\rangle.
\]

## Fourier 估计

\(T\) 在 \(e^{in\theta}\) 上的乘子为
\[
 2i\left[\tfrac12\sin(n\pi/3)-\tfrac{\sqrt3}{2}n\cos(n\pi/3)\right].
\]
它在 \(n=0,\pm1\) 为零。记 \(s=\sqrt3/2\)。对正 \(n\ge2\)，按 \(n\bmod 3=0,1,2\)，乘子模除以 \(n\) 分别是 \(2s,s(1-1/n),s(1+1/n)\)。最小值 \(3s/4=3\sqrt3/8\) 在 \(n=4\) 达到；负频率的模相同。由 Parseval，
\[
 \langle|Th|^2\rangle\ge \tfrac{27}{64}\langle|u'|^2\rangle .
\]
等号刚性随即成立：若周长没有超过等平均支撑圆的基准，则 \(u'=0\)，支撑函数只有常数与平移项。这里的 \(n=4\) 只达到 Fourier 子估计中的最佳比，不代表它达到整体不等式的常数。
