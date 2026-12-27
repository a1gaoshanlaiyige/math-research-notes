# 两对对跖点的临界势垒：任意 M≥4 的完整约化四次式

**独立内审，未外审。** 只涉及连续球面弦长幂和，不主张优先权或全局最优。以下在首个实际稳定性阈值计算，结合[通用过壳证明](spherical-energy-quartic-barrier-leading-constant.md)给出完整 minimax 常数。

## 1. 记号和结论

令 \(n=M\ge4\)，\(d_0=n-2\)，\(H=\mathbf1^\perp\subset\mathbb R^n\)，\(P=I-\mathbf1\mathbf1^\top/n\)。将大单形的单位顶点置为
\[
 p_j=c\,P e_j,\qquad \beta=c^2=n/(n-1).
\]
采用待最小化势 \(f(g)=[1-(1-g)^t]/t\)，\(t=\alpha_*/2=1-u\)，临界条件 \(r=2^{-u}=1-u\beta/2\)，\(0<u<1\)。记
\[
 s=\beta^{-u},\quad K=f''(-1/(n-1))=us/\beta,\quad
 U=f''''(0)=u(1+u)(2+u),\quad
 J=s(1+u/d_0)-1 .
\]
\(J>0\)，因为 \(1-s\le us/(n-1)<us/d_0\)；前一不等式由 \(\int_{(n-1)/n}^{1}u x^{u-1}dx\) 用左端上界直接得出。另 \(J\le 2u/[n(n-2)]\)，因为 \(s\le1-u/n\)（凸函数关于 \(u\) 落在端点连线下）。

对软切向 \(x(z)\)，\(z\in H\)，两对跖组速度为 \(z,z,-z,-z\)、大组静止，\(\|x(z)\|=2\|z\|\)。置
\[
 R=\sum_i z_i^2,\quad Q=\sum_i z_i^4,\quad
 C=\frac{u^2(1+u)^2\beta^3}{8}
  +\frac{u^2\beta}{2J}\left(\frac4{d_0}+\frac{(1+u)\beta}{2}\right)^2 .
\]
**完整消去硬方向后**
\[
 Q_{\mathrm{eff}}(x(z))=
 2u(1+r)R^2+\frac{U\beta^2}{6}Q-C(Q-R^2/n)
 -\frac{4u^2}{K}\!\left[\left(1-\frac1{n-1}+\frac1{d_0}\right)R^2-\frac n{d_0}Q\right].
 \tag{1}
\]
所以明确是 \(A_M(\sum z_i^2)^2+B_M\sum z_i^4\)。本稿证明 **\(B_M<0\)** 对所有 \(M\ge4\)，故单位软球上的最负方向都恰沿大单形顶点或反向，包括 \(M=5\)。

## 2. 不遗漏任何硬自由度的对称规约

在球面乘积切向图 \(\Phi(v)_i=\sqrt{1-|v_i|^2}P_i+v_i\) 上已商去旋转。临界 Hessian 在硬方向正定，故固定软向 \(x\) 的最优二阶硬修正，是由 \(D^3F_0[x,x,\cdot]\) 唯一确定的线性方程解。分别反射两对跖轴（各附对应标签交换）皆固定整块软空间；对换两根轴并交换其标签在软空间上为 \(-I\)。势函数和切向图对这些操作等变。因此 \(D^3F_0[x,x,\cdot]\) 与 Hessian 逆均保留共同固定空间，最优硬修正在这个空间中。

硬方向于是只有：（i）两个对跖组的四点同一平移 \(v\in H\)；（ii）大单形的各顶点切向 \(w_j\in H\)、满足 \(p_j\cdot w_j=0\)。大单形仿射独立，故可唯一写 \(w_j=D p_j+e\)，去掉大跨度内的整体旋转后 \(D\) 对称（也正交于旋转，因为 \(\sum p_jp_j^\top=\beta P\)）。用行列和为零的对称 \(n\times n\) 矩阵表示 \(D:H\to H\)，令 \(d=\operatorname{diag}D\)。切向条件 \(p_j^\top Dp_j+p_j\cdot e=0\) 等价于
\[
 e=-c d,\qquad \operatorname{tr}D=0,\qquad d\in H.
\]

在内积为 Frobenius 的对称矩阵空间上，可以用下面三个完全显式的正交成分，不用假设表示的不可约性：
- 平凡部分是标量 \(P\)，由 \(\operatorname{tr}D=0\) 被排除；
- 标准部分 \(S(d)=\frac n{n-2}P\operatorname{diag}(d)P\)，有 \(\operatorname{diag} S(d)=d\)、\(\|S(d)\|_F^2=\frac n{n-2}|d|^2\)；
- 零对角部分 \(D_0=D-S(d)\)，也满足行列和零，即通常的 \((n-2,2)\) 矩阵块。它和 \(S(d)\) 正交：\(\langle D_0,P\operatorname{diag}(d)P\rangle=\sum_j(D_0)_{jj}d_j=0\)。

因此只需分别消去两个耦合的标准块 \(v,d\) 和无耦合的 \(D_0\)；平凡块不能被偷偷当成可自由优化的硬变量。

## 3. 精确能量展开和三个平方配方

沿切向图 \(h x(z)+h^2 y(v,D)\) 展开。纯软四次系数为
\[
 2u(1+r)R^2 + (U/6)\sum_j(z\cdot p_j)^4
 =2u(1+r)R^2+(U\beta^2/6)Q .
\]
前两项来自对跖组自己的两条弦和两组间四条弦；\(z\cdot p_j=c z_j\) 给出最后一项。

令 \(W_0=\sum_j w_j=n e\)，大组 Gram 的一阶变化 \(L_{ij}=p_i\cdot w_j+p_j\cdot w_i\)。其对角为零。利用 \(\sum p_j=0\)、\(\sum p_jp_j^\top=\beta P\)，以及两个矩阵成分的内积为零，
\[
 \sum_{i<j}L_{ij}^2=2\beta^2\|D\|_F^2+n\beta|e|^2.
\]
具体可将 \(L\) 写为 \(2P_0^\top D P_0 + (P_0^\top e)\mathbf1^\top+\mathbf1(P_0^\top e)^\top\)，\(P_0\) 的列是 \(p_j\)，对整个矩阵平方范数除以 2。大组自身硬能为 \((s/2)|W_0|^2+(K/2)\sum_{i<j}L_{ij}^2\)。四个对跖点的共同平移硬系数 \(4r+4+2u\beta=8\)；与大组硬交叉为 \(4v\cdot W_0=-4nc\,v\cdot d\)。于是完成第一个平方后（\(\zeta=v-nc\, d/4\)），总硬二次式化为
\[
 8|\zeta|^2+\frac{n^2\beta}{2}J|d|^2+K\beta^2\|D_0\|_F^2. \tag{2}
\]
其中 \(d\) 系数用 \(\|S(d)\|_F^2=n|d|^2/(n-2)\) 和 \(K=us/\beta\) 合并得到。

二软一硬的混合项只来自对跖组与大组的互弦：
\[
 4u\sum_j (z\cdot p_j)(z\cdot w_j)+
 2u(1+u)\sum_j (z\cdot p_j)^2(v\cdot p_j)
 =4u\beta z^\top D z + 2u(1+u)c^3\langle b,v\rangle ,
 \qquad b=P(z_i^2)_i .
\]
故对 \(\zeta,d,D_0\) 的线性项分别为
\[
 \begin{split}
 &2u(1+u)c^3\langle b,\zeta\rangle,\quad
 n u\beta\left(\tfrac4{d_0}+\tfrac{(1+u)\beta}{2}\right)\langle b,d\rangle,\quad
 4u\beta\langle zz^\top,D_0\rangle .
 \end{split}
\]
其中 \(\langle b,b\rangle=Q-R^2/n\)。对照 (2) 配平方，前两项的损失相加精确为 \(C(Q-R^2/n)\)。第三项的损失为 \((4u^2/K)\|\Pi_0(zz^\top)\|_F^2\)，其中 \(\Pi_0\) 投到零对角余块。其范数平方可由上述正交分解直接算出：
\[
 \|\Pi_0(zz^\top)\|_F^2=
 \|zz^\top\|_F^2-\left\|\frac R{n-1}P\right\|_F^2-\|S(b)\|_F^2
 =\left(1-\frac1{n-1}+\frac1{d_0}\right)R^2-\frac n{d_0}Q .
\]
所有损失可同时取到，因为 (2) 的三个变量完全独立。故得到 (1) 的准确约化值。

## 4. 四次方向的严格比较和参数化势垒常数

式 (1) 的 \(Q\) 系数为 \(B_M=U\beta^2/6-C+4u^2 n/(K d_0)\)。除以 \(u\)，其两个正项总和至多 \(\beta^2(1+4n/d_0)\)，用 \(U/u\le6,\ s\ge1/\beta\)。仅 \(C/u\) 的第二项就至少有
\[
 D_{\min}=\frac{\beta n d_0}{4}\left(\frac4{d_0}+\frac{\beta}{2}\right)^2 .
\]
因为 \(J\le2u/(n d_0)\)。将此式展开并除 \(\beta^2\)，再减 \(1+4n/d_0\)，得到
\[
 n-1+\frac{n d_0\beta}{16}-\frac4{d_0}>0.
\]
所以 \(B_M<0\) 对所有 \(n\ge4\) 成立。固定 \(R\) 时，最负软方向因此恰好最大化 \(Q\)；[实零和四次引理](spherical-energy-cubic-constant-all-pair-counts.md#零和向量的四次极值)表明，\(Q\le H_n R^2\)，其中
\[
 H_n=\frac{n^2-3n+3}{n(n-1)}
\]
且等号只在单异常坐标向量（即 \(p_j\) 或 \(-p_j\) 方向）。这些方向的零对角硬投影范数正好为零，可在上式直接代入 \(Q=H_nR^2\) 核验。

设 \(\lambda_n^2=H_n-1/n=(n-2)^2/[n(n-1)]\)，则在 \(\|x(z)\|=1\)（\(R^2=1/16\)）时，
\[
 \boxed{\displaystyle
 L_4=\max(-Q_{\mathrm{eff}})=
 \frac{C\lambda_n^2-2u(1+r)-U\beta^2H_n/6}{16}.}
\]
严格正性也可独立于先前显式路径：\(C\lambda_n^2/u\) 至少为 \(\frac{\beta d_0}{4(n-1)}(4+d_0\beta/2)^2\ge512/81\)（两个因子随 \(n\ge4\) 非降）；两项被减去的部分除 \(u\) 后合计至多 \(4+\beta^2\le52/9<512/81\)。取 \(n=4\) 后，\(J=s(1+u/2)-1,\ \lambda_4^2=1/3,\ H_4=7/12\)，与分别用四面体三个笛卡尔坐标得到的前稿公式一致。

再以已经证明的统一距离壳下界、硬模强凸吸收及最优方向路径，可用此显式 \(L_4\) 给出所有 \(M\ge4\) 的实际弦长和损失 \(B(\delta)=t_*2^{t_*}a^2\delta^2/(4L_4)+O(\delta^3)\)，其中 \(a=\gamma'(0)>0\)。这里最大/最小方向只针对约化四次项，不宣称有限 \(\delta\) 下真实最优路径逐点固定在这些方向。
