# 如何复算这些结论

保留整个 [cubic-voxel-cuts](../README.md) 目录，在 `cubic-voxel-cuts/ray-design` 下运行。投影方向、差分阵和连续场核验会调用上一层目录的程序。只下载本子目录会缺少依赖。程序不要求联网或下载额外的样品数据。

[replay.py](replay.py) 的三个入口按需选一个。都要保留 Python 断言。不要使用 `-O` 或 `PYTHONOPTIMIZE`。

|入口|检查范围|依赖|
|---|---|---|
|`python -B -S replay.py`|6 个进程。核对代表样品、局部图案、补测、导电判别与离线页|Python 3.10 以上标准库|
|`python -B -S replay.py --standard`|35 个进程。增加直接三点计数、整数枚举、部分解析界、射线定位、全部测点设计等|同上|
|`python -B replay.py --full`|50 个进程。包括上一项，再加非平移排除、全方向上界、连续电导率区间、上层弱反差单元测试等|NumPy、SciPy、Numba|

完整计算在 64 位 Python 3.12.10、NumPy 2.4.4、SciPy 1.18.1、Numba 0.67.0 环境下测试。需要安装依赖时，可在独立的 Python 3.12 环境中使用下面这条命令。

```sh
python -m pip install numpy==2.4.4 scipy==1.18.1 numba==0.67.0
```

脚本在独立子进程中串行运行各项，清除外部 `PYTHONPATH` 并显示当前检查及用时。`weak_windows.py` 的 20 阶计算需要数 GB 可用内存，宜单独运行。脚本在任一检查失败时以非零状态停止。`PASS all 50 processes` 表示完整清单中的程序都正常退出。浮点试探场的末位可因线性代数库而变动，判定使用各检查器中的条件。

## 可以单独复核的关键步骤

|要检查的结论|程序或入口|
|---|---|
|13 个方向的差阵是否列全|[两种枚举](counts.md)，`fibres.py` 与 `verify_fibres.py`|
|周期两点下四件上限及体积下界|[圆约束和体积证书](pairs.md)，`circles.py`、`same_pairs.py`、`conditioned.py`|
|三点双解为什么只需 1 个相标签|[平移枚举](triple-size.md)与[非平移差阵](unique-triplet.md)，`triple_size.py`、`unique_triplet.py`|
|恢复原点的读数数目和容错|[测点枚举和整数权重](readout.md)，`check_readout.py`|
|恢复原点的最优射线与定位界|[有理数容限和连续方向上界](registered-ray.md)，`registered_ray.py`、`registered_bound.py`|
|W73 的 2,985,984 个有序位移对|`python -B -S local_windows.py --full`，每一对样品均直接计数|
|弱、强反差的严格次序|[反转的证书](reversal.md)，`weak_windows.py` 与 `strong_windows.py`|
|网页数据及样品是否一致|`python -B -S build_explorer.py`，核对模板和全部内嵌数据|

默认完整清单不安装或启动浏览器，也不修改研究数据。可另按[实验台说明](explorer.md)使用 Playwright 做浏览器核验，或用 Matplotlib 重绘三张图。研究中非程序化的部分仍需数学审阅，例如级数余项的论证、连通与输运秩的关系以及连续参数域划分的完备性。程序执行成功不能代替这些审阅。

## 从原始样品另做交叉检查

以下程序不计入上面的 50 个进程。保留完整目录时，`python -B -S export_samples.py` 会把 [CSV 中的 29,376 个标签](samples.csv)与原始构造逐格比较。

若要独立核对具体样品和图案计数，只需要 [samples.csv](samples.csv)、[check_samples.py](check_samples.py) 和 [motifs.py](motifs.py) 三个文件。把它们放在同一目录，进入该目录执行下列命令。

```sh
python -B -S check_samples.py
python -B -S motifs.py --count 128
python -B -S motifs.py --full
```

第一条不调用样品构造程序，直接检查[格线、周期相关表、绕数和窗口](samples.md)。第二条示范如何在这 15 种材料间判读一次计数，输出应指向 W73_0。最后一条会先重复独立核验，再枚举[四点图案的最优间距](motifs.md)。

若要检查[朝向未知时的正方形计数](poses.md)，在以上三个文件旁加入 [poses.py](poses.py)，运行 `python -B -S poses.py --full`。此项独立于主清单，覆盖 24 种旋转和包含镜像的 48 种带符号坐标置换。

若要直接在 59 对平移样品上复核 228 套容错方案，请按[测点导出说明](readout.md)运行 `python -B -S export_probes.py plans`。输出文件夹可离线核对全部 13,452 个距离。这项交叉检查也不计入主清单。
