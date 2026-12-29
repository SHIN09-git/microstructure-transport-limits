# 不相减两个近似电导率，直接包围三阶和四阶系数

给 [iso10 两件周期材料](one-ray.md)的 436 个标记格赋电导率 $1+\delta$，其余格赋 1。从任一侧趋近 $\delta=0$ 时，

$$
K_A(1+\delta,1)-K_B(1+\delta,1)
=\gamma\delta^3+\kappa\delta^4+O(\delta^5).
$$

| 全胞多项式次数 | $\gamma$ 的严格包围 | $\kappa$ 的严格包围 |
|---|---|---|
| 16 | (0.0012638, 0.0012815) | (−0.0008334, −0.0007915) |
| 20 | (0.0012686, 0.0012767) | (−0.0008223, −0.0008026) |

这些是连续周期问题的泰勒系数。不能把截断多项式本身当作有限反差下的误差界。下面的计算还给出 $N_A$ 和 $N_B$，它们决定了固定两相数值、只交换位置时两次差距的首个不同项，见[全反差下的赋值比较](assignment.md)。

## 两个需要计算的量

沿用[正交投影记号](contrast.md)。$b$ 在标记格为 $+1$，其余为 $-1$。$P$ 投影到周期梯度，$Q=I-P$ 投影到无散场，后者包含常向量。令 $e$ 为第一轴单位向量，$G=P(be)$，$T=Pb$ 限制在梯度空间，$H=TG$。内积取全胞平均。$T$ 自伴且范数不超过 1。需要的两个量为

$$
m=\langle bG,G\rangle,\qquad N=\|H\|^2.
$$

令 $t=\delta/(2+\delta)$，局部系数为 $(1+\delta/2)(1+tb)$。电场校正为 $-t(I+tT)^{-1}G$，故有效电导率为

$$
 (1+\delta/2)\left[1+t\langle b\rangle
 -t^2\langle G,(I+tT)^{-1}G\rangle\right].
$$

两图的 $\langle b\rangle$ 和 $d=\|G\|^2=4(0.436)(0.564)/3$ 一致。$|t|<1$ 时按幂展开，记 $\Delta$ 为 A 减 B，得

$$
\gamma=\Delta m/8,\qquad
\kappa=-(\Delta m+\Delta N/2)/8.
$$

## 残差为何只造成二阶误差

任取周期梯度 $g,h,k$ 与无散场 $s,q,v$。它们的目标分别为 $G,H,TH$ 与 $Qbe,QbG,QbH$。定义

$$
 F=be-g-s,\quad W=g+F/2,\quad E=G-W=(P-Q)F/2,\quad
 \epsilon=\|F\|/2,
$$
$$
 R=bW-h-q,\quad r=\|R\|,\qquad \rho=\|bh-k-v\|.
$$

$P-Q$ 等距，故 $\|E\|=\epsilon$。梯度与无散场正交，因而 $2\langle E,h+q\rangle=\langle F,h-q\rangle$。展开 $G=W+E$ 即有

$$
 C_3=\langle bW,W\rangle+\langle F,h-q\rangle,\qquad
 |m-C_3|\le 2\epsilon r+\epsilon^2 .
$$

再用 $N=2\langle bG,h\rangle-\|h\|^2+\|H-h\|^2$。将 $b h$ 分解为 $k+v$ 加残差，且 $\|H-h\|=\|P(R+bE)\|\le r+\epsilon$，得

$$
 C_4=\|W\|^2-\|bW-h\|^2+\langle F,k-v\rangle,
$$
$$
 C_4-2\epsilon\rho\le N\le
 C_4+2\epsilon\rho+(r+\epsilon)^2.
$$

所以求解器的迭代容差不充当误差界。16 阶时直接核验得
$0.083175<N_A<0.083370$，$0.090539<N_B<0.090733$。20 阶将 $(N_B-N_A)/8$ 包围到 $(0.0009087,0.0009321)$。

## 从浮点搜索到整数核验

[weak_series.py](weak_series.py)在全胞上各做三次近似投影，得到梯度 $g,h,k$ 和近似 $(Qb)^i e$ 的无散场 $s,w,w_3$。取 $q=e-w$、$v=w_3-s$，因为 $b^2=1$、$Qe=e$ 和 $QG=0$ 给出 $QbG=e-(Qb)^2e$ 及 $QbH=(Qb)^3e-Qbe$。

* 搜索结束后，将势和通量取整到 $2^{-24}$，修复相邻面及单元内散度，再分别检查周期势逐面相等、法向通量逐面相等和散度逐系数为零。这里的周期势不含外加仿射场。
* 把每个分量转到同一局部勒让德基，计算时将整数再乘 8。沿一轴的 [lift](hpcheck.py) 中，系数由两项之差或半和、半差得到。两次向下取整误差相减后绝对值至多 1，单轴变换的行绝对和至多 $7/6$。所以梯度两次变换后每个系数误差至多 3，通量一次至多 1，单位均为 $2^{-27}$。
* 每个内积用 $4\langle a,b\rangle=\|a+b\|^2-\|a-b\|^2$ 计算。对整数系数 $z$ 及误差 $w$，用 $\max(|z|-w,0)^2$ 和 $(|z|+w)^2$ 包住平方，再乘正的精确权重。输入整数绝对值小于 $2^{46}$，中间线性组合小于 $2^{56}$。平方前另查上限 $2^{30}$，分块使各项累加不超过 $2^{62}$，其后用任意精度整数。平方根用 [root](wedge.py) 向上取有理数。

## 复算

在本目录运行，保留 Python 断言。20 阶比 16 阶需要更多内存和时间。

```sh
python -B -m unittest test_weak_series -v
python -B weak_series.py
python -B weak_series.py --order 20
```

[解析层状对照](test_weak_series.py)取沿电流方向分层、$\langle b\rangle=1/2$ 的材料。此时 $G=(b-1/2)e$、$H=-G/2$，故 $m=-3/8$、$N=3/16$。测试检查精确试探场和故意缩小的梯度场都能包住这两个值，并分别注入势跳跃、通量跳跃和内部散度错误。
