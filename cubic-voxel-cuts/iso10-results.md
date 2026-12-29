# 两件同投影材料，怎样用导电率区分

[iso10.mask](iso10.mask) 给出两件周期为 $10\times10\times10$ 的样品。A、B 各有 436 个标记格。13 个标准方向上的逐线投影、1000 个周期位移的二点统计全部相同。[几何和对称性核验](one-ray.md)还说明两件样品的连续有效电导张量都是标量乘单位阵。

高相电导率归一化为 1，低相为 $1/c$。记标记格高导时的读数为 $X$，另外 564 格高导时为 $Y$。下表针对已知身份仅有 A、B 两种可能的情形。读数可沿任一单位方向取得。使用实数、非负的局部标量电导率。

## 选哪种测量

| 已知条件 | 可复核的选择 | 结论及入口 |
|---|---|---|
| 只能测一次，反差准确已知，两种赋值均可 | 选 $X$ | 任意 $c>1$，$X_A-X_B>Y_B-Y_A>0$。[差距之间的四次幂界](assignment.md)有最佳常数 |
| 只能测 $Y$，可以准确设定反差 | 取 $c=70$ | 间距超过全局峰值的 94%。峰值在 0.004831 与 0.005138 之间，全部最大点在 $(31.5,180)$。[收紧后的峰值和图](calibration.md) |
| 测 $Y$，反差有标定误差 | 70 和 350 之间按偏差选择 | 在 0 至 30% 的误差范围内，最坏间距的唯一交点在 2% 至 4.6% 之间。偏差 ±10% 时 350 较好。[固定阈值](window.md) |
| 测 $Y$，反差允许偏差 ±30% | 取标称 2000，阈值 0.363693 | 容许绝对读数误差 0.000329。所有精确标定时的最优点在此条件下都可能混淆。[区间相交证明](peak.md) |
| 能做两种赋值，只知两次反差相同且至少为 30 | 比较 $Y-0.37X$ 与 0.35138 | 小于阈值为 A，大于为 B。每次容许绝对读数误差 0.005。[五档判据和命令行工具](paired.md) |

以上都是连续周期模型的界。峰值指换相后的两件样品读数差，不能当作材料的电导率峰值。各项容错量是充分条件。实际应用还需检查高相标定、边界条件与几何保真度。这里没有假定能够从任意样品制备一份导电相互换的副本。

![换相后的读数差与反差不确定度](peak.png)

## 证明之间的关系

1. [全反差判序](joined.md)用弱反差投影、整格多项式、[交错棱函数](edge-band.md)和分层延拓处理同一对几何。结合[标记格高导时的界](contrast.md)，给出[只用投影和二点统计必然存在的估计误差](two-values.md)。
2. [弱反差的三阶与四阶系数](weak-series.md)直接估计投影矩。将两次读数相加消去奇次项，用谱函数的凹性[比较两种赋值](assignment.md)。
3. [混合两端的场](window.md)把有限个能量界扩展到连续区间。交换电势和通量的样品顺序，可以同时[排除峰值所在范围以外的点](peak.md)。
4. [割线导数界](calibration.md)证明两个标称方案只交换一次优劣。[绝缘端的最优性](insulation-threshold.md)由一元函数在闭区间上的最大值决定。全局临界误差超过 35%，数值仍未精确定位。
5. [双读数判别](paired.md)将两个实验的界合并，允许反差未知，或两次反差之比存在有界偏差。

## 复算层次

**快速检查。** 切换到本目录，运行 `python -B replay_iso10.py`。只用 Python 标准库。它从掩码核对几何和既有整数场，随后以已列出的弱反差包围和场能量表为条件核验分数不等式。最后输出每档双读数阈值的覆盖段数。

**重建试探场。** 以下是跨页去重后的命令。保留 Python 断言。线性求解依赖 NumPy、SciPy，旧的弱反差场还用 Numba。20 阶脚本需要较多内存，建议顺序运行。PowerShell 下可先设 `$env:OPENBLAS_NUM_THREADS=3`，类 Unix 环境可设 `export OPENBLAS_NUM_THREADS=3`。

```sh
python -B check10.py
python -B topology10.py
python -B test_integrate10.py
python -B weak10.py
python -B enclosure10.py
python -B phase10.py
python -B band.py
python -B edge_bounds.py
python -B edge_join.py
python -B assignment.py
python -B weak_series.py --order 20
python -B window_fields.py
python -B peak_fields.py
python -B switch_fields.py
python -B edge_gap.py
python -B paired_fields.py
python -B -m unittest test_edge_modes test_weak_series test_mix_trials test_paired -v
```

`assignment.py` 包含默认 16 阶系数检查。制图另需 Matplotlib，运行 `python -B plot_peak.py`。中文版可用 `python -B plot_peak.py --zh peak-zh.png`，需中文字体。

这些计算核验的是试探场的可行性、积分和区间覆盖。连续变分原理、奇异场的可容许性以及从区间到判别规则的推导写在相应页面，仍需审阅。
