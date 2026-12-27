# 测到所有方向后，分辨一个体素和判断电导率需要不同精度

在单位立方体内取 $L^3$ 个等边体素。两幅二元图的高相指示函数之差记为 $f$，外面延拓为零。用 $H=\int |f|^2$ 表示不同体素所占比例。对单位方向 $u$、$y\in u^\perp$，令

$$
 R_u f(y)=\int_{\mathbb R} f(y+tu)\,dt,\quad
 D=\sup_{u,y}|R_u f(y)|,\qquad
 B^2=\int_{S^2}\int_{u^\perp}|R_u f(y)|^2\,dy\,\frac{du}{4\pi}.
$$

$D$ 是最坏一条射线的弦长差。$B$ 是对各探测平面作平方积分、对方向取平均后开方。平面面积以单位立方体的面为单位，没有按每个方向的投影面积重新归一。均比较同一已配准射线，误差按**绝对长度**计。

任何不同图对有以下限制。

$$
 D\ge\frac{1-1/\sqrt2}{L},\qquad
 \sqrt3\,D^2\ \ge\ B^2\ \ge\
       \left(\frac2\pi\right)^6\frac{H}{\sqrt3 L}.                    \tag{1}
$$

因此逐射线绝对误差严格小于 $0.14644/L$ 时，所有方向的数据最多兼容一幅图。若目标只是区分给定正反差下有固定非零电导率差的图对，必要的投影分离至少是 $L^{-1/2}$ 量级。第二项比一个体素的分辨要求宽松。下面分别证明。

## 1. 最小的局部改变也需要可见的弦长差

取一处不同体素的中心与过它的水平截面。交换两图次序后，该截面的 $f$ 在半径 $r=1/(2L)$ 的圆盘内等于 1。绕此点作平面旋转平均，得到径向函数 $a(s)$。其距中心为 $t$ 的直线积分 $g(t)$ 是原来若干射线积分的平均，故绝对值不超过 $D$。直接积分有

$$
 g(t)=2\int_t^\infty a(s)\frac{s\,ds}{\sqrt{s^2-t^2}},\qquad
 \int_0^\infty\frac{g(0)-g(t)}{t^2}\,dt=\pi .                          \tag{2}
$$

第二式可以不调用反演定理。将 $a$ 分为单位高度半径 $r$ 的圆盘和 $s\ge r$ 的外部。圆盘部分 $g(t)=2\sqrt{(r^2-t^2)_+}$，分部积分给出 $\pi$。外部每个 $s$ 的贡献为零，因为

$$
 \int_0^s\frac{s/\sqrt{s^2-t^2}-1}{t^2}\,dt=\frac1s
       =\int_s^\infty\frac{dt}{t^2}.
$$

第一等式代 $t=s\sin\theta$ 即得。外部径向支撑有界且避开原点，以上两个绝对积分可先相加再对 $s$ 积分。

在 $0<t<r$ 时，圆盘对 $g(0)-g(t)$ 贡献 $2(r-\sqrt{r^2-t^2})$，外部绝对贡献至多同一数，因为 $|a|\le1$。任取 $0<\alpha<1$，在 $\alpha r$ 处分开 (2)，后半用 $2D$ 控制，得

$$
 \pi\le4\left(\arcsin\alpha-\frac{1-\sqrt{1-\alpha^2}}{\alpha}\right)
               +\frac{2D}{\alpha r}.
$$

取 $\alpha=1/\sqrt2$ 恰好消去反正弦项，得到第一条界。相同读数分别容许绝对误差 $\epsilon$ 时，两真值的距离至多 $2\epsilon$，给出开头的精度保证。

## 2. 不同体积越大，平均投影差就越大

傅里叶变换用 $e^{-2\pi i x\cdot\xi}$。对射线积分在横向作变换就是把 $\widehat f$ 限制到 $u^\perp$，直接换元可得，背景见 [Bal，Introduction to Inverse Problems](https://galton.uchicago.edu/~guillaumebal/PAPERS/IntroductionInverseProblems.pdf#page=28)。在探测平面用 Plancherel，再在平面内用极坐标，方向平均给出

$$
 B^2=\frac12\int_{\mathbb R^3}\frac{|\widehat f(\xi)|^2}{|\xi|}\,d\xi .
$$

系数 $1/2$ 来自单位圆周长 $2\pi$ 与单位球面积 $4\pi$ 的比值。平面方向均匀后，平面内的均匀单位向量在球面也均匀。

在 $[-L/2,L/2]^3$ 内，单体素变换的绝对值至少是 $L^{-3}(2/\pi)^3$。去掉这单体素因子，各平移相位在这个频率盒子中正交，积分得 $\int_{\rm box}|\widehat f|^2\ge(2/\pi)^6H$。再用 $|\xi|\le\sqrt3 L/2$ 得到 (1) 的右端。单位立方体的投影面积为 $\sum_i|u_i|\le\sqrt3$，给出左端。

例如 [iso10](one-ray.md) 有 $H=192/1000$，故 $B>0.026$。这只是对所有方向的平均平方探测量的下界，不能推出某个预定方向有正差。

## 3. 两个图像分辨率的幂次都是必要的

任取只不同一个体素的图对，立刻有 $D\le\sqrt3/L$ 和 $B=O(L^{-2})$，后者用不同体素投影支撑面积 $O(L^{-2})$。反向对不同图有 $H\ge L^{-3}$，故 (1) 给出相同的两个幂次。若要求各半体积，可以交换一高一低两个体素。这是对最坏情形的**图像恢复**结论，未要求电导率差有正下界。

## 4. 从检测图像转为检测能量

取任意固定 $0<\eta<1$，相导电率 $1,\eta$。记 $\rho=(1-\eta)/(1+\eta)$。任意单位平均电场方向 $e$ 上，两种几何的周期电导率满足

$$
 |K_A(e)-K_B(e)|\le (1-\eta)
 \left[H^{1/4}\sum_{j=0}^{m-1}(32\rho)^j+\frac{\rho^m}{1-\rho}\right]^2
 \qquad(m=0,1,\ldots).                                                \tag{3}
$$

因而给定一个正的能量差，先取 $m$ 足够大，再取 $H$ 足够小就会矛盾。结合 (1)，这样的图对必有 $B,D\ge c/\sqrt L$，常数可依赖反差与要求的能量差。也可直接用 $H\le\min(1,\sqrt3(\pi/2)^6 L B^2)$ 代入 (3) 给出稳定性上界。

**证明。** 将系数除以 $(1+\eta)/2$ 写作 $1+\beta$，$|\beta|=\rho$。对周期零均值梯度正交投影 $P$，极小场满足 $E=e-P(\beta E)$。它的 $L^2$ 展开第 $m$ 项起的尾和范数至多 $\rho^m/(1-\rho)$。前 $m$ 项在不同区域上用 Hölder 估计，若 $\|P\|_{4\to4}\le32$，就得到方括号内的界。以任一图的最优场试探另一图，得到 (3)。

为核对常数，先对实三角多项式，取避开所有非零格频正交平面的方向 $u$。令 $H_u$ 的乘子为 $-i\operatorname{sgn}(u\cdot k)$。$f+iH_u f$ 只含正半空间与常数，故其四次方的平均是 $\langle f\rangle^4$。取实部，用 $\langle f\rangle^4\le\langle f^4\rangle$，得到 $\|H_u f\|_4\le\sqrt6\|f\|_4$。三维 Riesz 变换 $R_j$ 是 $2u_j H_u$ 的球面平均，因为 $\mathbb E|u_j|=1/2$。故它也有同一界，$P_{ij}=-R_i R_j$ 的范数至多 6。逐分量估计再合并，向量范数至多 $18\sqrt3<32$。稠密性给出一般情况。可对照[二维方窗稿的连续性证明](https://github.com/SHIN09-git/square-lattice-seven-site-bound/blob/3a046fa9c25015c304639a0dca0393ad9658b623/conductivity-window-bounds/anchor-recovery/THEOREM.md)。

这里没有把 $\eta\downarrow0$ 与尺寸极限交换，式 (3) 在绝缘端不作一致保证。运行 `python -B noisy_rays.py` 可核对有理常数和有限例子，解析推导仍需审阅。
