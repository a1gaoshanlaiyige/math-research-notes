# 恰一对对跖点：真实 Schur 边界的三次势垒常数

**独立内审，未外审。** 局部连续球面几何证明，不主张优先权或全局最优。固定 \(n=M\ge6\)，基准 \(P_0\) 由一个 \(n\) 点正则单形和一个正交对跖点对组成。设 \(\alpha_*\in(0,2)\) 为其实际局部稳定阈值，\(\delta=\alpha_*-\alpha>0\)。势垒 \(B(\delta)\) 指以乘积球面上的连续路径从基准到任意弦长幂和严格更高的端点时，途中弦长幂和损失峰值的下确界；同样的公式适用于正交及重标号商。记 \(t=\alpha/2,u=1-t=u_*+\delta/2\)，以
\[
 f(g)=\frac{1-(1-g)^t}{t},\qquad E=\sum_{i<j}f(X_i\cdot X_j)
\]
为待最小化的能量。真实弦长和损失等于归一化能量增量乘 \(t2^t\)。

## 1. Schur 软核：含单形的真实随动，并取旋转正交代表

写 \(m=n-1\)、\(W=\mathbf1^\perp\subset\mathbb R^n\)、\(P=I-\mathbf1\mathbf1^\top/n\)，大单形顶点 \(p_j=cPe_j\)，\(c^2=\beta=n/(n-1)\)。对跖轴与 \(W\) 正交。此前 [Hessian 精确分块](spherical-energy-one-simplex-antipodal-thresholds.md)只可能在 \(W\) 的目标块上退化。令
\[
 A=\frac{n}{2(n-1)},\quad J_B(u)=\int_0^{\log2}e^{-us}ds,\quad
 \gamma=u(A-J_B(u)),\quad
 a(u)=y^u(1+u/(n-2))-1,\quad y=(n-1)/n .
\]
此块对大单形、对跖组的切向质心和 \(H,Z\in W\) 恰为
\[
 (1+a)\left|H+\frac{Z}{1+a}\right|^2+\sigma_1 |Z|^2,\qquad
 \sigma_1=\gamma+\frac{a}{1+a}.
\]
实际阈值由 \(\sigma_1(u_*)=0\) 定义，记 \(\kappa=1+a(u_*)>0\)。其余硬块与平方残差均非负，临界额外核由 \(H=-Z/\kappa\) 且残差全零描述。

给定 \(z\in W\)，让对跖两点各取速度 \(z\)，故 \(Z=2z\)。定义
\[
 H=-2z/\kappa,\qquad e=H/n,\qquad
 D=-\frac{P\operatorname{diag}(H)P}{c(n-2)},\qquad
 w_j=D p_j+e .
\]
这是大组的真实随动：
- \(D\) 对称，\(\operatorname{diag}D=-H/(nc)\)、\(\operatorname{tr}D=0\)，从而 \(p_j\cdot w_j=0\)。自然 \(\sum_jw_j=H\)。
- 大组的一阶 Gram 变化 \(L_{ij}\)（\(i\ne j\)）恰为 \((r_i+r_j)/(n-2)\)，其中 \(r_i=p_i\cdot H\)。理由：\(p_i^\top Dp_j=c^2D_{ij}\)，且 \(D_{ij}=(H_i+H_j)/(nc(n-2))\) 对 \(i\ne j\)，再加 \((p_i+p_j)\cdot e\) 即得。它正是给定行和的最小平方矩阵。跨组两行相同，亦恰取最小平方矩阵；其他块没有贡献。因此是 Hessian 的零残差方向。
- 对跖两点的旋转速度相反，故与公共速度 \(z\) 的配对抵消；大组配对
\(\sum_jw_j\cdot\Omega p_j=\beta\langle D,\Omega|_W\rangle_F=0\)
因 \(D\) 对称、\(\Omega|_W\) 的压缩反对称且 \(\sum p_j=0\)。所以这些向量与所有整体旋转正交。

因此 \(z\mapsto x(z)\) 参数化整个旋转商临界核 \(K_0\)，不是只在某条纬度路径成立。由紧框架，\(\sum_j\|w_j\|^2=n\|e\|^2+\beta\|D\|_F^2\)。标准部分的 Frobenius 恒等式给 \(\beta\|D\|_F^2=\|H\|^2/[n(n-2)]\)，于是
\[
 \|x(z)\|^2=N_*\|z\|^2,\qquad N_*=2+\frac{4(n-1)}{\kappa^2 n(n-2)}. \tag{1}
\]
特别地不能用独立对跖轴平移的范数 \(2\|z\|^2\) 代替。

## 2. 全软核的对称三次式和实际系数

在乘积球面规范切向图 \(\Phi(v)_i=\sqrt{1-\|v_i\|^2}(P_0)_i+v_i\) 写 \(F_\delta(v)=E_\delta(\Phi(v))-E_\delta(P_0)\)。软三次项定义为 \(c_3(x)=D^3 F_0(0)[x,x,x]/6\)。任意单形顶点排列均可由 \(W\) 中对应的正交变换及标签重排实现，且固定对跖轴。由上节式子，\(x(z)\) 对这些操作等变，因此 \(c_3(x(z))\) 是 \(z\in W\) 上的对称三次齐次式。预合成 \(P\) 可把它延拓成 \(\mathbb R^n\) 上的对称三次式；此类三次式张成于 \((\sum z_i)^3,\ (\sum z_i)(\sum z_i^2),\ \sum z_i^3\)。前两项在 \(W\) 上为零。故 \(c_3(x(z))\) 唯一需定一个系数。

在 \(z=p_1\) 上，设 \(\eta=-2/(m\kappa)<0\)，\(q=-1/m\)。由 \(D\) 的明式可见 \(w_1=0\)，其余 \(w_j\) 位于 \(\operatorname{span}(p_j,z)\)，且 \(w_j\cdot z=\eta\)。因此有如下真实曲线与该切向一致：让对跖组的两点沿 \(h z\pm\sqrt{1-h^2}\,p_{\rm axis}\) 移动，大单形极点 \(z\) 固定，其余 \(m\) 个保持正则方位、将纬度改作 \(b=q+\eta h\)。即便该纬度曲线不是切向图中的直线，也可用于计算同一个三次系数：一阶导为零且其切向属于整个 Hessian 核，任何二阶弯曲对三次项的混合作用为零。

对跖组内部是偶函数；与大组的贡献为 \(2f(h)+2m f(qh+\eta h^2)\)；大组自身贡献为
\[
 m f(q+\eta h)+\frac{m(m-1)}2
 f\left(q-\frac{2\eta}{m-1}h+\frac{m\eta^2}{m-1}h^2\right)
\]
（底点间内积 \((m b^2-1)/(m-1)\)）。把三次项相加得到
\[
 D_3=
 \frac{u_*(1+u_*)}{3}(1-m^{-2})-2u_*\eta+
 \eta^3\left[-K_2\frac{m^2}{m-1}
 +\frac{K_3 m}{6}\left(1-\frac4{(m-1)^2}\right)\right],\tag{2}
\]
其中 \(K_2=f''(q)=u_*y^{1+u_*}\)、\(K_3=f'''(q)=u_*(1+u_*)y^{2+u_*}<2K_2\)。方括号严格负，\(\eta<0\)，且前两项严格正，所以 \(D_3>0\)。由 \(p_1\) 的标准零和坐标 \(\sum_i(p_1)_i^3=\lambda_n=(n-2)/\sqrt{n(n-1)}\)，得到整个软核的精确式
\[
 c_3(x(z))=(D_3/\lambda_n)\sum_i z_i^3 . \tag{3}
\]

零和实单位向量的立方和绝对最大是 \(\lambda_n\)，只在单异常坐标方向 \(p_j,-p_j\)。亦可独立复核：Lagrange 方程为二次，极值坐标至多两种，重数 \(i,n-i\) 给绝对值 \(|n-2i|/\sqrt{n\,i(n-i)}\)，其平方 \(n/[i(n-i)]-4/n\) 只在 \(i=1,n-1\) 最大。因此由 (1)，实际**单位切向核**的 \(L_3=\max(-c_3)=D_3/N_*^{3/2}\)，最负方向为 \(-p_j\)。

## 3. 软线性抬升、匹配壳证明、原弦长和常数

所有参数邻近阈值时，固定旧软切向的残差仍为零（残差的零条件与指数无关）。完全平方给半个 Hessian
\[
 \tfrac12 D^2F_\delta[x(z),x(z)]
 =\big(2\dot{\sigma}_1(0)\delta+O(\delta^2)\big)\|z\|^2
 = (a_{\rm loc}\delta+O(\delta^2))\|x(z)\|^2,
\quad a_{\rm loc}=2\dot{\sigma}_1(0)/N_* .
\]
点表示对稳定侧 \(\delta\) 求导；原 Schur 平方中 \(H+Z/(1+a)\) 因 \(H=-Z/\kappa\) 只产生 \(O(\delta^2)\)。此前严格阈值证明给 \(\dot{\sigma}_1(0)>0\)：令 \(C=a/u\)，
\(K_n(u)=(J_B(u)-A)(1/C+u)\)，则 \(\sigma_1=uC(1-K_n(u))/(1+uC)\)，在 \(u_*\) 有 \(K_n=1,\ K_n'(u_*)<0\)；\(u-u_*=\delta/2\)。若需直接算数值，\(\dot{\sigma}_1(0)=[A-J_B-u_*J_B'+a_u'/(1+a)^2]_{u_*}/2\)，\(a_u'=y^u[\log(y)(1+u/(n-2))+1/(n-2)]\)。

\(V\) 为旋转正交切片，令 \(V=K_0\oplus Y\) 正交分解，硬块 \(Y\) 临界正定，混合 Hessian 为 \(O(\delta)\)。由 Taylor 和 Young（将 \(\delta\|x\|\|w\|\)、\(\|x\|^2\|w\|\) 吸收到正硬代价），一致有
\[
 F_\delta(x+w)\ge a_{\rm loc}\delta\|x\|^2+c_3(x)+b\|w\|^2
 -C_0(\delta^2\|x\|^2+\delta\|x\|^3+\|x\|^4),\quad b>0;
\]
若 \(w=0\) 则给出带该余项的双边等式。与一般三次势垒证明采用同一个壳论证：设 \(r_*=2a_{\rm loc}/(3L_3)\)，球 \(D(X)\le r_*\delta\) 没有改进点，因为 \(c_3(x)\ge -L_3\|x\|^3\)。所以任一路径必过该壳。最近对齐后，\(\|v\|^2=D(X)^2-\sum_i d_i^4/4\)，其中 \(d_i\) 是对齐后的逐点距离；\(v\in V\) 由最近旋转的一阶条件得到。在壳上令 \(\rho=\|x\|/\delta\)，则 \(r_*-\rho\le C(\|w\|^2/\delta^2+\delta^2)\)，故将 \(g(\rho)=a_{\rm loc}\rho^2-L_3\rho^3\) 替换为 \(g(r_*)\) 只需吸收 \(O(\delta\|w\|^2+\delta^5)\)，且壳上其余误差为 \(O(\delta^4)\)。不必沿整条路径持续选取最近对齐，也不必让路径留在小邻域内。

匹配上界沿达到 \(c_3(e)=-L_3\) 的纯核射线 \(\Phi(\delta s e)\) 到固定 \(s>a_{\rm loc}/L_3\)。整段归一化势均为 \(\delta^3g(s)+O(\delta^4)\)，其最大值正好匹配壳上 \(g(r_*)=4a_{\rm loc}^3/(27L_3^2)\)。因此实际弦长和损失势垒是
\[
 \boxed{\displaystyle
 B(\delta)=t_*2^{t_*}
 \frac{32[\dot{\sigma}_1(0)]^3}{27D_3^2}\,\delta^3+O(\delta^4).}
\]
从实际软模范数来的 \(N_*\) 在 \(a_{\rm loc}^3/L_3^2\) 中完全消掉，但必须先正确计入。此结果和多个对跖组的普遍平移软核不同，不曾把那种模式直接套到这里。
