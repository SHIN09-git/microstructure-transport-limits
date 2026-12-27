# 交错棱展开的下一项与有限部公式

沿用[交错棱证明](edge-limit.md)。对每个固定的三维周期图和固定方向，存在有限的 $D_e$ 使

$$
 K_e(\eta)=K_e(0)+C_e\sqrt\eta+D_e\eta+o(\eta).
$$

以下给出 $D_e$ 的两种等价表示。第二种仅需计算两个分开的调和问题，适于[规则棋盘](chessboard.md)。本文中积分和内积均未作体积归一化。

## 1. 变分余项的极限

写 $P_H,P_L$ 为主文第 3 节令指数因子为 1 的形式场。它们不一定属于 $L^2$。$G_H,G_L$ 则是已证明的 $L^2$ 强极限。取实 Hilbert 空间
$$
 \mathcal X=L^2(H;\mathbb R^3)\oplus L^2(L;\mathbb R^3).
$$
以周期 $H^1$ 扰动 $v$ 定义子空间
$$
 X_\epsilon=\{(\nabla v|_H,\epsilon\nabla v|_L)\}.
$$
对 $\epsilon>0$ 该空间闭。极限空间为 $X_0=Y\oplus Z$，其中
$$
 \begin{aligned}
 Y&=\overline{\{\nabla v|_H:v\in H^1_{\rm per}\}},\\
 Z&=\{\nabla v|_L:v\in H^1_{\rm per},\ \nabla v|_H=0\}.
 \end{aligned}
$$
$Z$ 的闭性由全胞 Poincaré 不等式得到。主文的 $\Lambda$ 在 $Y$ 上定义连续线性泛函，写作 $\Lambda(y)$，其中 $y=\nabla v|_H$。每个分量的常数已消去。定义
$$
 \mathcal F(y,z)=\langle G_H,y\rangle_H+\Lambda(y)+\langle G_L,z\rangle_L.
$$

由主文第 4 节，半个变分除以 $\epsilon$ 与 $\mathcal F$ 在 $X_\epsilon$ 上的差的算子范数趋零。关键是角平均替换误差除以 $\epsilon$ 仍为 $O(\sqrt\epsilon)$。$\mathcal F$ 在这些子空间上的范数趋于它在 $X_0$ 上的范数，理由如下。

* 若 $X_\epsilon$ 中的单位球向量弱收敛，第一分量极限在 $Y$ 中。对相应势 $v$ 减去全胞均值，$\epsilon v$ 在全胞 $H^1$ 有界，高导区的梯度趋于零，故第二分量极限在 $Z$ 中。这给上极限界。
* 任意 $(\nabla v|_H,z)$，其中 $z=\nabla w|_L\in Z$，可用 $v+w/\epsilon$ 强逼近这对向量。再用 $Y$ 的定义取稠密极限，给下极限界。

配方给出能量的精确下降量是半个变分的对偶范数平方。主文的试探能量中两相主项已精确积分。扣除极小化的下降量得

$$
 V D_e=\|G_H\|^2+\|G_L\|^2+
       2\int_L P_L\cdot G_L-\|\mathcal F|_{X_0}\|^2. \tag{1}
$$
积分为普通绝对收敛积分，因低导角向余项在半径 $R$ 的棱管中为 $O(1/R)$。强收敛和该交叉项的极限都见主文第 3 节。这里不需要以 $L^2$ 范数控制发散的 $P_L$。

## 2. 用两侧的有限部表示

令 $y_*\in Y,z_*\in Z$ 为 $-\mathcal F|_{X_0}$ 的 Riesz 代表。即
$$
 \langle G_H+y_*,y\rangle=-\Lambda(y),\qquad
 \langle G_L+z_*,z\rangle=0 .
$$
记 $R_H=G_H+y_*,\ R_L=G_L+z_*$。形式场
$$
 W_H=P_H+R_H,\qquad W_L=P_L+R_L
$$
分别是两相的调和梯度，边界含棱奇性。设 $\mathcal D_M$ 为全胞去掉每条交错棱上 $r<R(s)e^{-M}$ 的管，所有交错棱都用同一 $M$。则
$$
 \boxed{V D_e=\lim_{M\to\infty}
 \left[\int_{L\cap\mathcal D_M}|W_L|^2-
       \int_{H\cap\mathcal D_M}|W_H|^2\right].} \tag{2}
$$
两边的发散项须用配对的管扣除。分别随意扣去两个常数可能改变答案。

**低导侧。** $z_*$ 来自全胞 $H^1$ 函数，且在各高导分量为常数。每条交错棱的两侧常数必须相同，否则仅角向梯度能就按 $dr/r$ 发散。沿角度积分得 $\int_{L\cap\mathcal D_M}P_L\cdot z_*=0$。因此低导侧扣掉 $\int |P_L|^2$ 后的极限为
$$
 \|R_L\|^2+2\int_L P_L\cdot G_L
 =\|G_L\|^2-\|z_*\|^2+2\int_L P_L\cdot G_L .
$$

**高导侧。** 用在棱管内为 $\mp d(s)\min(t,M)/a$、外面为零的截断对数作高导测试势 $v_M$。它的梯度在 $Y$ 中。一般地，共面匹配的周期分格 $H^1$ 势均可用于 $Y$。先对值作有界截断，再按[绝缘端延拓](reverse-zero.md)将有限条棱邻域按对数截断消掉。乘积在高导侧强逼近原势，各低导格可用分离的面迹单独作 $H^1$ 延拓。对 $v_M$，在 $r=R$ 上值为零，故 $\Lambda(\nabla v_M)=0$。其径向梯度恰为 $P_H\mathbf1_{\mathcal D_M}$，轴向梯度在 $L^2$ 中趋于 $G_H$，用主文的 $(1+t)/R$ 界支配即可。因而
$$
 \lim_M\int_{H\cap\mathcal D_M}P_H\cdot R_H=-\langle G_H,R_H\rangle .
$$
高导侧扣掉 $\int |P_H|^2$ 后的极限为
$$
 \|R_H\|^2-2\langle G_H,R_H\rangle=\|y_*\|^2-\|G_H\|^2 .
$$
两相扣掉的量逐棱相等，故相减给出 (1)。特别注意高导修正前的**负号**。

## 3. 直接识别 $W_H,W_L$

对光滑周期测试势，$P_H$ 沿半径的积分给
$$
 \int_H W_H\cdot\nabla v
 =-\sum_j\int_0^1 d_j(s)\,[v_{j,+}(s)-v_{j,-}(s)]\,ds.
$$
此处测试势可以仅在高导侧分格光滑、共面匹配，不要求跨低导区延拓后仍光滑。等式右侧在普通全胞光滑测试下可能为零，故**区分两支的分格测试**很重要。对核验显式场，可先在高导格上取这些测试，减去 $P_H$ 后检验 $\langle R_H,\nabla v\rangle=-\Lambda(v)$ 及 $R_H-G_H\in Y$ 即够。规则棋盘中高导格互不共面，逐格光滑测试的稠密性直接由立方体上的光滑逼近得到。

低导侧 $W_L$ 是高导棱值已匹配的奇异 Dirichlet 问题的解梯度。具体说，取 $\ell$ 加上允许的低导扰动，其梯度与 $P_L$ 相差 $L^2$ 场，再使这一余项正交于 $Z$。若 $Z$ 只含逐格零边界势的梯度，则只需验证开格内调和，因对紧支撑测试 $P_L$ 的角向积分为零。

上述论证也适用于二维方格。交错角用固定小圆，去掉轴向导数，(1) 中 $C_e$ 的棱积分改为按角点求和。此时截断使用点的对数容量。每个交错角周围的径向和角向能量计算不变。
