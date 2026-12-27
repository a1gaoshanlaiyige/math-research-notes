# 两对对跖点：四次势垒的精确变分常数

**独立内审，未外审。** 取 \(M\ge4\) 个正则单形顶点和恰好两对正交对跖点，沿用[三次势垒稿](spherical-energy-cubic-barrier-leading-constant.md)的弦长和 \(S_\alpha\)、实际稳定阈值 \(\alpha_*\)、\(\delta=\alpha_*-\alpha>0\)、\(t_*=\alpha_*/2,\ u_*=1-t_*\) 以及归一化局部能量 \(F_\delta\)。弦长和的损失等于 \(t2^t F_\delta\)，其中 \(t=t_*-\delta/2\)。此处只求稳定侧最小路径损失的领先项，不判断全局最优。

在整体旋转的正交切片中写 \(v=x+y\)，\(x\in K\) 属于临界 Hessian 核，\(y\in Y=K^\perp\) 属于稳定方向。令 \(H=D^2F_0(0)|_Y>0\)（完整 Hessian，不是其一半），并定义硬向量 \(\ell(x)\) 使 \(\langle\ell(x),y\rangle=D^3F_0(0)[x,x,y]\)。设
\[
 Q_{\rm eff}(x)=\frac{D^4F_0(0)[x,x,x,x]}{24}
 -\frac18\langle\ell(x),H^{-1}\ell(x)\rangle,\qquad
 L_4=\max_{\|e\|=1,e\in K}[-Q_{\rm eff}(e)] .
\]
这个四次多项式包括稳定方向的松弛，通常不等于只沿核计算的原始四次项。[临界点的显式四次下降路径](spherical-energy-instability-at-criticality.md)给 \(L_4>0\)。令 \(a=\gamma'(0)>0\)，其中 \(\gamma(\delta)\|x\|^2\) 是未消去硬方向前的二次项在 \(K\) 上的限制。则
\[
 B(\delta)=t_*2^{t_*}\frac{a^2}{4L_4}\,\delta^2+O(\delta^3).
\]
这里 \(B\) 是连续路径到达任一严格更好构型前，沿途最大暂时弦长和损失的下确界。

## 稳定方向的消去

相对内积在基准附近远离碰撞值，所以能量和球面坐标图在小邻域解析。隐函数定理解 \(\partial_y F_\delta(x,y)=0\) 为 \(y=\psi_\delta(x)\)。有 \(\psi_\delta(0)=0\)、\(\psi_\delta(x)=O(\delta\|x\|+\|x\|^2)\)，由稳定块的一致正定性得
\[
 F_\delta(x+y)\ge f_\delta(x)+b\|y-\psi_\delta(x)\|^2,\qquad f_\delta(x)=F_\delta(x+\psi_\delta(x)),\quad b>0.
\]
交换两对对跖组（同时置换基准坐标与点标签）在线性球面图上保持正交切片，在全部 \(K\) 上是 \(-I\)。硬临界点的局部唯一性给 \(f_\delta(-x)=f_\delta(x)\)。在 \(\delta=0\)，隐函数展开的首项是 \(\psi_0(x)=-H^{-1}\ell(x)/2+O(\|x\|^3)\)；将它代入 \(\frac12\langle y,Hy\rangle+\frac12\langle\ell(x),y\rangle\) 得上述负改正项。二次项由硬块消去改变 \(O(\delta^2)\)，因为软硬耦合在 \(\delta=0\) 消失。故
\[
 f_\delta(x)=a\delta\|x\|^2+Q_{\rm eff}(x)
 +O(\delta^2\|x\|^2+\delta\|x\|^4+\|x\|^6).
\]
偶性是将余项压到六次而不是五次的关键；并不假定 \(\psi_\delta\) 自身是偶函数。先前的四次下降路径在该切片中的软初速度非零，且能量已有负的四次首项；局部硬最小化不会抬高它，故 \(L_4>0\)。

## 所有改进路径必过的壳与匹配上界

令 \(r_*^2=a/(2L_4)\)。距基准轨道 \(D\le r_*\sqrt\delta\) 时，最近对齐给 \(v\) 在切片中、\(\|v\|\le D\)。此时
\(f_\delta(x)\ge [a-L_4r_*^2-O(\delta)]\delta\|x\|^2\)，故没有严格改进点。任何改进路径必过 \(D=r_*\sqrt\delta\)；不需要沿路径选择连续的对齐。此壳上前稿的投影恒等式
\(\|v\|^2=D^2-\sum_i d_i^4/4\)（\(d_i\) 为对齐后各点弦距）给
\[
 0\le r_*-\|x\|/\sqrt\delta\le C(\|y\|^2/\delta+\delta).
\]
\(g(r)=ar^2-L_4r^4\) 在 \([0,r_*]\) 上 Lipschitz，于是壳上
\(f_\delta(x)\ge\delta^2g(r_*)-C\delta\|y\|^2-O(\delta^3)\)。
用 \(\|y\|^2\le2\|y-\psi_\delta(x)\|^2+2\|\psi_\delta(x)\|^2\)，前项被硬罚吸收，后项乘 \(\delta\) 后为 \(O(\delta^3)\)。因此所有路径的壳损失至少为 \(\delta^2 a^2/(4L_4)-O(\delta^3)\)。

选单位 \(e\) 达到 \(Q_{\rm eff}(e)=-L_4\)。以 \(x=\sqrt\delta\,r e,\ y=\psi_\delta(x)\) 走到任一固定 \(r>\sqrt{a/L_4}\)，则终点严格改善，沿路 \(F_\delta=\delta^2g(r)+O(\delta^3)\) 一致成立。其最大值在领先阶恰匹配壳下界。再乘 \(t2^t=t_*2^{t_*}+O(\delta)\) 得实际弦长和势垒。

这里的 \(L_4\) 是可用有限维导数和正定线性方程计算的变分式，不声称原始四次项已经足够，也不声称已对每个 \(M\) 求出其闭式。
