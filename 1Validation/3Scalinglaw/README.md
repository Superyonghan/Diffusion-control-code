# 3Scalinglaw · 液滴聚并后的铺展标度律

两颗初始静止、半径均为 35 μm 的可混溶液滴聚并后，低表面张力液体沿另一颗液滴的表面铺展。目录名 **2** 和 **5** 表示表面张力比 $\sigma_2/\sigma_1$，与图例一致。

| 表面张力比 | $\sigma_1$ | $\sigma_2$ | 模拟代码与运行脚本 | 原始场数据 | 横纵坐标 |
| ---: | ---: | ---: | --- | --- | --- |
| 2 | 20 mN/m | 40 mN/m | [Code/2/](Code/2/) | [VTK/2/](VTK/2/) · 13 帧 | [sigma2_over_sigma1_2.csv](data/sigma2_over_sigma1_2.csv) |
| 5 | 20 mN/m | 100 mN/m | [Code/5/](Code/5/) | [VTK/5/](VTK/5/) · 9 帧 | [sigma2_over_sigma1_5.csv](data/sigma2_over_sigma1_5.csv) |

## 目录

| 目录 | 内容 |
| --- | --- |
| [Code/](Code/) | 每个算例包含独立的 Basilisk 源码和 Slurm 运行脚本 `run.sh`。 |
| [VTK/](VTK/) | 由 GFS 转换得到的场数据。文件名末尾的数字除以 1000 得到 $t/\tau_1$。 |
| [Scripts/](Scripts/) | Python 前沿提取、绘图和复核脚本，以及绘图样式。 |
| [data/](data/) | 两份横纵坐标 CSV、[前沿提取明细](data/fronts_portable.csv) 和 [Excel 存档](data/Scalinglawdata.xls)。 |
| [figure/](figure/) | 标度律图 [PNG](figure/scaling_law.png) 和 [PDF](figure/scaling_law.pdf)。文件名带 `_matlab` 的图片为历史版本。 |

## 横纵坐标

| CSV 列名 | 物理量 | 定义 |
| --- | --- | --- |
| `t_hat` | 横坐标 · 无量纲时间 | $\hat t=t/[\mu^3/(\rho_l\,\Delta\sigma^2)]$ |
| `length_hat` | 纵坐标 · 无量纲铺展长度 | $\hat L=L(t)/[\mu^2/(\rho_l\,\Delta\sigma)]$ |

$\Delta\sigma=\sigma_2-\sigma_1$。提取明细中的 `case` 为表面张力比 2 或 5，`gamma_tilde` 为 $\Delta\sigma/\sigma_1$，对应 1 或 4。

[前沿提取程序](Scripts/extract_fronts.py) 在 VTK 中用 `f = 0.5` 确定液气界面，沿射线向液相内采样 `C = comp/f`，取与液桥相连且满足 $C\geq 10^{-3}$ 的覆盖区终点。铺展长度 $L=R\theta_{\mathrm{front}}$ 从初始液桥边缘沿高表面张力液滴的初始球面量取。液桥半径由 C 程序另行记录。

## 后处理

在 `3Scalinglaw/` 下运行，需要 Python 3、NumPy 和 Matplotlib。

| 命令 | 输入与输出 |
| --- | --- |
| `python3 Scripts/plot.py` | 读取两份横纵坐标 CSV，更新 `figure/scaling_law.png`、`figure/scaling_law.pdf` 和 `data/power_law_diagnostic.csv`。 |
| `python3 Scripts/extract_fronts.py` | 从 22 帧 VTK 重新计算两份坐标 CSV 和前沿明细，更新 `data/` 中的同名文件，并在 `figure/` 输出前沿检查图和长度示意图。 |
| `python3 Scripts/reextract_vtk.py` | 在 `data/reextracted/` 和 `figure/reextracted/` 中另存提取及绘图结果，保留原有数据和图片。 |

[绘图程序](Scripts/plot.py) 在双对数坐标上显示 20 个正值点，两组零时刻记录保留在 CSV 中。虚线的指数固定为 $3/4$，系数由两组正值点联合拟合。[绘图样式](Scripts/publication_style.py) 控制字体、线宽和导出尺寸。

## 数值模拟

将 [Code/2/](Code/2/) 或 [Code/5/](Code/5/) 单独上传至集群，在对应目录执行 `sbatch run.sh`。可通过环境变量 `BASILISK_ENV` 指定集群的 `env.sh` 路径。模拟输出 GFS 快照，当前目录提供了已转换的 VTK 文件，未包含 GFS 转 VTK 工具。
