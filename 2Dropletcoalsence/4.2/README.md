# 4.2 · 相同初温、不同参考表面张力

两颗直径均为 1.45 mm 的液滴初始静止、相切，$We=0$。燃料液滴与氧化剂液滴的参考表面张力比为 $\sigma_F^0/\sigma_O^0=0.5$，初温分别为 298 K 和 298 K，初始温差为 0 K。三个算例改变热 Marangoni 系数，比较聚并过程中的混合和累计放热。

## 目录

| 目录 | 文件与用途 |
| --- | --- |
| [Code/](Code/) | 三个可单独上传的 Basilisk 算例，物性参数和事件在各自的 `drop.c` 内 |
| [data/](data/) | [绘图数据](data/MsZ_Qr.csv)、各工况的原始日志及 [MATLAB 数据](data/matlab/) |
| [VTK/](VTK/) | 每个工况 31 帧场数据，$t^*=0,0.5,\ldots,15$ |
| [Scripts/](Scripts/) | [定量绘图](Scripts/plot_MsZ_Qr.py)、[场图渲染](Scripts/render_fields.py) 和 [MATLAB 脚本](Scripts/matlab/) |
| [figure/](figure/) | [混合指数](figure/Ms.png)、[无量纲放热量](figure/Qr.png)、[MATLAB 图](figure/matlab/) 和 [原演示文稿](figure/presentation/fields_Ms_Qr.pptx) |
| [1-Surface tension fields/](1-Surface%20tension%20fields/) | [表面张力分布](1-Surface%20tension%20fields/figure/surface_tension.png) 和 [界面弧长示意图](1-Surface%20tension%20fields/figure/diagrams/) |
| [2-Velocity vector/](2-Velocity%20vector/) | [局部流场](2-Velocity%20vector/figure/velocity_t3.png)、[独立速度色条](2-Velocity%20vector/figure/velocity_colorbar.png) 和 [独立组分色条](2-Velocity%20vector/figure/Z_colorbar.png) |

| 原算例 ID | 论文图例 $Ma_T$ | 计算代码 | 原始日志 | 场数据 |
| --- | ---: | --- | --- | --- |
| MaT0 | 0 | [drop.c](Code/MaT0/drop.c) | [logs](data/MaT0/logs/) | [VTK](VTK/MaT0/) |
| MaT300 | 0.5 | [drop.c](Code/MaT300/drop.c) | [logs](data/MaT300/logs/) | [VTK](VTK/MaT300/) |
| MaT900 | 1.5 | [drop.c](Code/MaT900/drop.c) | [logs](data/MaT900/logs/) | [VTK](VTK/MaT900/) |

文件夹名保留原计算编号。图例沿用论文的名义值。代码中定义热 Marangoni 数所用的参考温差为 1 K，与两滴初始温差分开设置。

## 重画图片

在 `4.2/` 下使用 Python 3、NumPy 和 Matplotlib。直接运行 `python3 Scripts/plot_MsZ_Qr.py` 读取已有 CSV，更新 `figure/Ms.png` 和 `figure/Qr.png`。加上 `--from-logs` 会先从三个工况的 `data/MaT*/logs/chemistry_conservation.dat` 重新生成 CSV。

| 横纵坐标 | CSV 列 | 原始日志及处理 |
| --- | --- | --- |
| 横坐标 $t^*$ | `t_star` | 第 4 列，保留至 $t^*=15$ |
| 混合指数 $M_s$ | `MsZ_MaT*` | 第 5–7 列的燃料、氧化剂和产物积分量，$M_s=M_P/(M_F+M_O+M_P)$ |
| 无量纲累计放热 $Q_r^*$ | `Qr_mJ_MaT*` | 第 11 列 `Q_release_J` 乘 1000 存成 mJ。绘图时换回 J，再除以 $\rho_l V_l q_F$ |

$V_l=2\pi D_0^3/6$ 为两滴初始总体积，$\rho_l=1500\,\mathrm{kg/m^3}$，$q_F=5\times10^5\,\mathrm{J/kg}$。归一化能量约为 2.39438 J。在当前化学计量质量比 $s=1$ 的无限快反应模型中，产物质量分数满足 $Y_P=1-2\lvert Z-0.5\rvert$。历史混合日志里的 `Ms_article_L1` 使用独立的来源标记 `comp`，两者不能互换。

安装 ParaView 后运行 `python3 Scripts/render_fields.py`，输出到 `figure/field_images/`。脚本从 PATH 或 macOS 的 `/Applications` 查找 `pvpython`，也可通过 `PVPYTHON` 指定。默认绘制 $t^*=0,1.5,3,6,9,12,15$，左半为 $Z$、右半为温度。只画一帧可运行 `python3 Scripts/render_fields.py --case 300 --time 3`。

## 数值模拟

每个 `Code/MaT*/` 均包含以下五个文件。以 MaT0 为例。

| 文件 | 职责 |
| --- | --- |
| [drop.c](Code/MaT0/drop.c) | 工况参数、边界条件、初始化、Basilisk 事件和自适应网格 |
| [chemistry.h](Code/MaT0/chemistry.h) | 组分与焓扩散、平衡重构、物性与界面表面张力 |
| [diagnostics.h](Code/MaT0/diagnostics.h) | 守恒检查、混合指数、反应放热、场图和日志 |
| [filter.h](Code/MaT0/filter.h) | 小气泡和孤立液滴过滤及其引起的守恒量变化 |
| [run.sh](Code/MaT0/run.sh) | Slurm 运行脚本，单节点 32 个 MPI 进程 |

在集群上进入单个算例目录，执行 `sbatch run.sh`。通过 `BASILISK_ENV_FILE` 指定所用的环境脚本。重新计算的日志和 GFS 快照写在作业目录的 `logs/`、`output/` 等位置，与这里的归档数据分开。仓库保留了转换后的 VTK，未附 GFS 转换工具。

本节沿用各组分和温度分别延拓的界面处理。MaT0 和 MaT300 直接指定 `gammaT_phys`，MaT900 从 `CASE_MAT` 换算。MaT300 源码及表面张力提取沿用 `9.8484e-5` N/(m·K)，[旧参数记录](data/MaT300/parameters.json) 为理论换算值。

## 4.2 专题绘图

两个专题各自包含 `scripts/`、`data/`、`figure/`。每个 `data/VTK/` 都带有 MaT0、MaT300、MaT900 在 $t^*=3,6,9$ 的九帧输入，可单独复制整个专题目录使用。以下命令以 `4.2/` 为工作目录。

### 1-Surface tension fields

[唯一的 Python 脚本](1-Surface%20tension%20fields/scripts/surface_tension.py) 负责读取 [VTK](1-Surface%20tension%20fields/data/VTK/)、生成 [九份 CSV](1-Surface%20tension%20fields/data/profiles/) 并导出 [三联图](1-Surface%20tension%20fields/figure/surface_tension.png)、三张单图和[独立图例](1-Surface%20tension%20fields/figure/surface_tension_legend.png)。依赖 NumPy、Matplotlib 和 VTK。

```bash
python3 "1-Surface tension fields/scripts/surface_tension.py"
```

- 默认按 [manifest.json](1-Surface%20tension%20fields/data/manifest.json) 校验输入，提取 $f=0.5$ 的最长连续界面，从上极点沿右侧母线到下极点等弧长采样 1601 点。每帧独立计算，运行后会更新 `data/profiles/` 和 [提取报告](1-Surface%20tension%20fields/data/extraction_report.json)。
- 横坐标 `s_a_over_R` 为累计弧长 $s_a/R$。纵坐标 `sigma_over_sigma_B` 为 $\sigma/\sigma_B=1+(\sigma_A/\sigma_B-1)Y_F-\gamma_T(T-T_0)/\sigma_B$。其中 $Y_F$ 和 $T$ 分别由 `YF/f`、`temp/f` 还原，$\sigma_B=0.0586\,\mathrm{N/m}$，$T_0=298\,\mathrm{K}$。图例使用名义值 0、0.5、1.5。
- 加 `--plot-only` 直接用 CSV 重画，无需 VTK 库。加 `--diagrams` 只用[历史界面坐标](1-Surface%20tension%20fields/data/surface_feedback/) 重画[弧长定义及轮廓图](1-Surface%20tension%20fields/figure/diagrams/)。
- [原始曲线](1-Surface%20tension%20fields/data/archive/data_csv/) 和[历史图片](1-Surface%20tension%20fields/figure/archive/) 单独保留。同一环境下，新旧脚本提取结果一致。与存档相比，仅 MaT0 在 $t^*=9$ 的无量纲表面张力最大绝对差约 $1.02\times10^{-7}$。

### 2-Velocity vector

在 MATLAB 中进入 [scripts/](2-Velocity%20vector/scripts/) 运行 [plot_velocity_vectors](2-Velocity%20vector/scripts/plot_velocity_vectors.m)。默认绘制 $t^*=3$ 的三个工况，标题沿用原算例编号。要画全部三个时刻，可用 `plot_velocity_vectors([0 300 900],[3 6 9])`。

- 主图读取 [VTK](2-Velocity%20vector/data/VTK/) 的 `f`、`mixture_fraction_vis`、`u_x`、`u_y`。底色表示混合分数 $Z$，箭头方向表示速度方向，长度与速率成正比。箭头灰度采用原图的 0–0.72 色标，超过上限的箭头显示为黑色。
- [采样 CSV](2-Velocity%20vector/data/vectors/) 记录箭头位置 `x,z`、混合分数 `Z`、速度分量 `u_x,u_y` 和速率 `speed`。速度分量沿用 VTK 数值，镜像后径向分量变号。图中的箭头长度另按画幅缩放。
- [三联图和单幅图](2-Velocity%20vector/figure/)、[速度色条](2-Velocity%20vector/figure/velocity_colorbar.png) 和 [Z 色条](2-Velocity%20vector/figure/Z_colorbar.png) 均输出 PNG、PDF。两条独立色条与主图使用相同的颜色和刻度。[之前的局部图](2-Velocity%20vector/figure/archive/) 单独保留。
