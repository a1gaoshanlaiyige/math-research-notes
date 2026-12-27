# 四次铅笔的 Chow 投影、整倍数与跨参数消失

*研究稿。这里把 [截面与行列式 §2](quartic-transfer.md) 的上同调公式提升为 Chow 群中的等式，并用[曲面次数给出的二次界](gysin-surfaces.md)处理特殊光滑截面。第 1–3 节不依赖 Zheng 关于 Dwork 动机的结论。第 4 节单独说明采用其定理 B 可得什么。*

## 1　计算整条对应

令 $T\subset\mathbf P^3$ 为不含直线的光滑四次 K3，$M=T^{[2]}$。如[几何篇 §2](geometry.md)，记 $A$ 为超平面类 $h$ 诱导的类，$2\epsilon$ 为 Hilbert–Chow 例外除子，
$$
L=A-\epsilon,\qquad H=NA-\epsilon,\qquad z=4N-2,\qquad N\ge2.
$$
取一般 Plücker 光滑截面 $j:X\hookrightarrow M$ 和任意光滑截面 $i:S\hookrightarrow X$，$S\in|mH|$，$m\ge1$。用 $U:T\to X$ 表示限制到 $X$ 的万有标点对应，$B=i^*U$，$L_H$ 表示与 $H$ 相交的对角对应。对应按从右到左复合。则在 $\mathrm{CH}^2(T\times T)$ 中，整系数成立
$$
{}^t U L_H U=z\Delta_T+N(h_1+h_2)^2,\qquad
{}^t B B=m\left(z\Delta_T+N(h_1+h_2)^2\right).
\tag{1}
$$

事实上，取 $\rho:\widetilde M=\mathrm{Bl}_\Delta(T^2)\to T^2$，$E$ 为例外除子，$\pi:\widetilde M\to M$ 为交换两点的商。写 $D=\pi^{-1}X$，$a:D\to X$，$b,c:D\to T$ 取两个标记，则 $U=a_*b^*$。取 $X$ 一般使 $D$ 光滑。有限平坦二重覆盖给 $a^*a_*=1+\tau_*$，这是图对应的等式，因为纤维积在一般点为两张图且没有附加的顶维分量。于是

- 不交换两点的项是 $b_*(a^*H\cdot b^*(-))$。一般 $b$ 纤维上 $a^*H$ 的次数为 $4N-1$，故此项为 $(4N-1)\Delta_T$。
- 交换项由 $(c,b)_*(a^*H)$ 给出。写 $P=\rho^*(h_1+h_2)$，有 $[D]=P-E$、$\pi^*H=NP-E$，故此项为
  $$
  \rho_*((P-E)(NP-E))=N(h_1+h_2)^2-\Delta_T .
  $$
  用到了 $\rho_*E=0,\ \rho_*E^2=-\Delta_T$。

相加得第一式。第二式由图复合 $i_*i^*=mL_H$ 得到，允许 $a^{-1}S$ 有奇点。计算在定义这些数据的特征零域上成立，无须将同调等价替换为有理等价。

取 $o=h^2/4$，在有理 Chow 对应中置
$$
\pi_T=\Delta_T-o\times T-T\times o-h\times h/4,\quad
P_X=z^{-1}U\pi_T{}^t U L_H,\quad
P_S=(mz)^{-1}B\pi_T{}^t B .
\tag{2}
$$
$\pi_T$ 是自对偶幂等元，同时消去 $(h_1+h_2)^2$ 的两端作用。故 $P_X^2=P_X,\ P_S^2=P_S$。三份 Chow 动机直和项彼此同构，正向箭头分别是 $U\pi_T$ 和 $B\pi_T$，回缩是 $z^{-1}\pi_T{}^t U L_H$ 和 $(mz)^{-1}\pi_T{}^t B$。这里的乘法恒等式是对 Chow 对应本身的断言，未用幂零性。

## 2　为什么可取曲面次数下界 100

以下固定 $N=2$，假设 $\operatorname{Pic}(T)=\mathbf Zh$。由弱 Lefschetz 和 Hilbert 平方的二次整上同调，$\operatorname{Pic}(X)=\mathbf ZA\oplus\mathbf Z L$。在 $X$ 上
$$
(A^3,A^2L,AL^2,L^3)=(48,40,24,12),\qquad H=A+L.
$$
可将[几何篇 (G4)](geometry.md) 的交数代入，或用 Fujiki 极化式。若整曲面 $\Sigma=a_0 A+b_0 L$，则
$$
H^2\Sigma=152a_0+100b_0,\qquad
L^2\Sigma=24a_0+12b_0>0 .
$$

若 $\Sigma$ 为一般 $X$ 上的整分歧曲面 $2\epsilon$，则 $H^2\Sigma=104$。否则由 $A$ nef 以及 $\Sigma$ 与分歧曲面的有效交，
$$
0\le A\epsilon\Sigma=8a_0+16b_0 .
$$
当 $a_0>0$ 时，$H^2\Sigma\ge102a_0$。$a_0=0$ 时 $b_0\ge1$。$a_0<0$ 时，由 $L^2\Sigma>0$ 和整性有 $b_0\ge1-2a_0$，故 $H^2\Sigma\ge100-48a_0$。总之最低次数为 $100$，取 $L$ 的一般截面可达。由此在[二次界 (U)](gysin-surfaces.md) 中可取
$$
\delta=100,\qquad \kappa=\alpha_{100}^2=\left(\frac{100+\sqrt{20200}}{204}\right)^2\simeq 1.40872.
\tag{3}
$$

## 3　同一参数的迹和不同参数之间的消失

令 $T=T_t$ 取自[参数证书](quartic-certificate.md)或[四素数补充](zheng-residues.md)，$X=X_t$ 如上。任取固定 $0<c_0<\kappa$。以下结论对**充分大**的 $m$、每个光滑 $S\in|mH|$ 和所有 $d\le c_0m^2$ 的双支配整对应成立。充分大可依赖固定三维簇、嵌入和 $c_0$，不依赖所选截面。

**同一参数。** 对 $\Gamma\subset X\times S$，存在 $k\in\mathbf Z$ 使
$$
\Gamma^* i^*|_{\mathbb T_X}=6mk\,1,\qquad
\Gamma^*|_{\mathbb T_S}=k\,\Gamma_0^*|_{\mathbb T_S}.
\tag{4}
$$
$\mathbb T$ 表示二次上同调的超越有理 Hodge 结构，$\Gamma_0$ 为[几何篇 §3](geometry.md) 的标准标点对应。因此，在此次数范围内，非零标量的绝对值最小值恰为 $6m$。若只取对应作用生成的加法群，则恰为 $\mathbf Z\Gamma_0^*$。这里没有断言每个整数都由单个整子簇实现。

**证明。** 由 (U)，有整系数 $Z$ 使 $\Gamma^*=Z^*i_*$ 在全纯二形式上成立，因而在超越部分也成立。理由是有理 Hodge 映射之差的像是纯 $(1,1)$ 型，而超越部分没有此型的非零有理商。于是 $\Gamma^*i^*=m Z^*L_H$。由 $U$ 的识别及证书，$\operatorname{End}_{\rm HS}(\mathbb T_X)=\mathbf Q$。

还需说明为什么有因子六。$U:H^2(T,\mathbf Z)\to H^2(X,\mathbf Z)$ 是 Hilbert 平方的自然直和项再作弱 Lefschetz 限制，另一项为 $\mathbf Z\epsilon$。对 $\alpha\in h^\perp\cap H^2(T,\mathbf Z)$，Fujiki 极化或 (1) 给
$$
\int_X H\,U\alpha\,U\beta=6\int_T\alpha\beta
\quad(\beta\in H^2(T,\mathbf Z)),\qquad
\int_X H\,U\alpha\,\epsilon=0 .
$$
因此 $L_H U\alpha$ 在 $H^4(X,\mathbf Z)/\mathrm{tors}$ 中被六整除，这是 Poincaré 对偶给出的整配对。$Z^*$ 保持无挠整格，所以在本原超越格上 $(Z^*L_H)/6$ 既是有理标量又保格，必为整数。第一式得证。

$\Gamma_0$ 的作用为 $U{}^t B$，由 (1) 得 $\Gamma_0^*i^*=6m$ 于 $\mathbb T_X$。它也通过 $i_*$ 分解。由硬 Lefschetz，$i_*i^*=mL_H$ 是同构，故在 $\mathbb T_S$ 上，两个通过 $i_*$ 的映射只需比较在 $i^*\mathbb T_X$ 上的值。其余正交部分落在 Gysin 核。得到第二式。$\deg(\Gamma_0/X)=14m$，最终落入次数限制。$\square$

以上也适用于[割线三维簇](spectrum.md) 那条路线中的算子分解思路。两种三维簇的交数不同，$588m$ 与 $6m$ 分属两个模型。

**跨参数。** 取两张上述四次曲面 $T_u,T_t$，且 $\operatorname{Hom}_{\rm HS}(V_t,V_u)=0$。令 $Y=X_u$，$S\subset X_t$ 如前。则所有满足本节次数限制的 $\Gamma\subset X_u\times S$ 都在 $H^{2,0}(S)$ 上给出零映射。确实，(U) 把作用写成 $Z^*i_*$，而 $Z^* L_H$ 在超越部分恰给出一个从 $V_t$ 到 $V_u$ 的 Hodge 映射。由硬 Lefschetz 及假设即得结论。在单独的 $i^* H^{2,0}(X_t)$ 上，跨参数消失根本不需要次数限制。二次界新控制的是截面额外出现的形式。

例如取 $u=2,t=17$，两者在模七处的 Frobenius 平方迹不同。也可取[四素数补充](zheng-residues.md)中 $1+r$ 素数族的任意不同两项。对任意固定的 $c_0<\kappa$，渐近论证按每对固定参数取极限。特别地，$c_0=1$ 时，[显式起点篇](gysin-effective.md) 给出整个族统一适用的 $m\ge110$。还可选取[惯性篇](zheng-inertia.md)中正密度集合内的任意不同两项。

## 4　动机输入的精确范围

对每个正整数 $m$，(2) 在 Chow 动机范畴内识别三个直和项。若使用 [Zheng 定理 B](https://hexagonmath.org/pdf/2612.07734v1#page=3) 对 $T_t$ 原始 Chow 动机的断言，则对 $W=(X_t,P_X)$ 或 $(S,P_S)$，有
$$
\bigwedge^{22}W=0,\qquad
\bigwedge^{21}W\simeq\mathbb L^{21}\otimes\mathcal A(1-t).
$$
$\mathcal A(1-t)$ 指二次 étale 代数 $y^2=1-t$ 的反不变 Artin 直和项，$\mathbb L$ 为 Lefschetz 动机。这一步只对指定直和项。它不处理 $\ker i_*$ 的行列式，也不能把 $X$ 的三次上同调归入同一结论。若只用该预印本的上同调循环输入，所得是[截面与行列式](quartic-transfer.md)的上同调传递，不在这里推出 Chow 版本。本文对该预印本所引用的 Dwork 动机论证未作独立验证。
