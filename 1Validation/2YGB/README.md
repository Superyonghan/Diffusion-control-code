# 2YGB · 液滴热毛细迁移验证

四组算例分别记录液滴与外部流体的热扩散率比 $\alpha_d/\alpha_o$ 为 0.1、1、10 和 100 时的迁移过程。每个算例的 `ygb_progress.csv` 都包含 14 列、61 个采样时刻。

## 监测数据

| 热扩散率比 | 监测文件 | 模拟源码 | 文件首行的 `UYGB` |
| ---: | --- | --- | ---: |
| 0.1 | [alpha_0p1/ygb_progress.csv](alpha_0p1/ygb_progress.csv) | [ygb_alpha_ratio_0p1.c](alpha_0p1/ygb_alpha_ratio_0p1.c) | +0.01257143 |
| 1 | [alpha_1/ygb_progress.csv](alpha_1/ygb_progress.csv) | [ygb_alpha_ratio_1.c](alpha_1/ygb_alpha_ratio_1.c) | +0.00880000 |
| 10 | [alpha_10/ygb_progress.csv](alpha_10/ygb_progress.csv) | [ygb_alpha_ratio_10.c](alpha_10/ygb_alpha_ratio_10.c) | −0.00220000 |
| 100 | [alpha_100/ygb_progress.csv](alpha_100/ygb_progress.csv) | [ygb_alpha_ratio_100.c](alpha_100/ygb_alpha_ratio_100.c) | −0.00025882 |

CSV 第 1 行以 `# YGB` 开头，记录理论迁移速度 `UYGB`、特征速度 `U0` 和算例参数。**第 2 行是列名，第 3 行起是数据。** 表中理论速度已四舍五入，计算时请使用 CSV 首行的数值。

## `ygb_progress.csv` 字段说明

各物理量沿用模拟代码的无量纲尺度。四组算例的初始液滴半径 $R=1$，特征速度 $U_0=0.066$，迁移时间尺度 $t_0=R/U_0\approx15.1515$。轴向坐标为 $x$，负方向指向高温侧。

| 列名 | 含义 | 计算方法或读法 |
| --- | --- | --- |
| `t` | 模拟时间 | 求解器写入该行时的实际模拟时刻，起点为 0。 |
| `t_over_t0` | 归一化迁移时间 | $t/t_0$。从 0 到 3，目标采样间隔为 0.05，实际时刻随求解步长略有偏移。 |
| `cells` | 当前网格单元总数 | 全计算域内所有并行进程的有效网格单元数之和，随自适应加密和粗化而变化。 |
| `dt` | 当前求解时间步长 | 求解器单步推进的时间。相邻两行的采样间隔需用两行的 `t` 相减。 |
| `drop_volume` | 液滴体积 | 对液滴相体积分数做轴对称积分，得到完整三维体积 $V=2\pi\sum_i w_i$。 |
| `drop_volume_rel_error` | 液滴体积相对误差 | $(V-V_0)/V_0$，其中 $V_0$ 为初始网格上计算的液滴体积。正值表示体积增加，负值表示减少，乘以 100 后为百分数。 |
| `x_center` | 液滴质心的轴向坐标 | $x_c=\sum_i x_i w_i/\sum_i w_i$。数值减小表示液滴向高温侧移动。 |
| `u_center_fd` | 质心差分速度 | 用相邻两条记录的质心位置和模拟时间计算 $\Delta x_c/\Delta t$，初始时刻记为 0。 |
| `u_drop_volume_mean` | 液滴体积平均轴向速度 | 当前时刻液滴内轴向速度的加权平均 $U_d=\sum_i u_{x,i}w_i/\sum_i w_i$，保留方向。 |
| `u_over_UYGB` | 模拟速度与 YGB 理论速度之比 | `u_drop_volume_mean / UYGB`，分母取自该文件首行，保留正负号。 |
| `T_interface_min` | 界面最低温度 | 当前时刻所有界面采样点中的最低温度，即液滴冷端温度。 |
| `T_interface_max` | 界面最高温度 | 当前时刻所有界面采样点中的最高温度，即液滴热端温度。 |
| `sigma_min` | 界面最小表面张力 | 当前时刻界面采样点中最小的表面张力，对应最高温度。 |
| `sigma_max` | 界面最大表面张力 | 当前时刻界面采样点中最大的表面张力，对应最低温度。 |

体积权重 $w_i=(1-f_i)\,\mathrm{d}v_i$。这里 $f_i$ 是外部流体的体积分数，计算时限制在 0 到 1 之间，$1-f_i$ 是液滴所占比例。Basilisk 的轴对称体积元 $\mathrm{d}v_i$ 已包含径向权重，计算质心和平均速度时分子、分母中的 $2\pi$ 相互抵消。

## 四组算例如何比较

### 迁移方向与速率

四组液滴都向负 $x$ 方向迁移。热扩散率比为 0.1 和 1 时，`UYGB` 取正值，稳定后 `u_over_UYGB` 接近 −1。热扩散率比为 10 和 100 时，`UYGB` 取负值，稳定后该列接近 +1。

- 判断迁移方向时，看 `u_drop_volume_mean` 的正负号。
- 比较模拟速率与理论速率时，看 `abs(u_over_UYGB)`。该值越接近 1，两者越一致。

### 界面温度与表面张力

界面温差为 `T_interface_max - T_interface_min`。四组均采用 $\sigma=0.11-0.066(T-T_{\mathrm{ref}})$，其中 $T_{\mathrm{ref}}$ 表示表面张力公式中的参考温度 `T_SIGMA_REF`。

| 热扩散率比 | 参考温度 `T_SIGMA_REF` | 界面极值的采样方法 |
| --- | ---: | --- |
| 0.1、1 | 16 | 在满足 `1e-6 < f < 1 - 1e-6` 的两相混合单元中心读取温度和表面张力。 |
| 10、100 | 8 | 将重构的界面温度线性插值到距离函数 `d = 0` 的交点，再由该温度计算表面张力。 |

### 速度验证图

[绘图脚本](figures/validation/plot_ygb_origin_style.py) 从四份 CSV 中读取时间和速度，生成两张图。

| 对比项 | [第一张图 · 速率随时间的变化](figures/validation/YGB_velocity_time_origin.png) | [第二张图 · 终端速率与理论解的对比](figures/validation/YGB_terminal_vs_theory_origin.png) |
| --- | --- | --- |
| 横坐标 | $t^*$ | $\alpha_d/\alpha_o$ |
| 纵坐标 | $\lvert U_d\rvert/\lvert U_{\mathrm{YGB}}\rvert$ | $\lvert U_d\rvert/U_0$ |
| 原始数据 | `u_over_UYGB` 的绝对值 | `u_drop_volume_mean` |
| 数据处理 | 每个时刻的瞬时值 | 取终端时间段的平均速率，再除以 $U_0$ |

**第一张图**的时间换算为 $t^*=(t/t_0)/\sqrt{\mathrm{Re}\,\mathrm{Ca}}$，其中 $\mathrm{Re}=0.066$，$\mathrm{Ca}=0.6$。脚本用 `abs(u_drop_volume_mean) / abs(UYGB)` 计算纵坐标，等价于 `abs(u_over_UYGB)`。

**第二张图**的每个模拟点取 `2.5 ≤ t_over_t0 ≤ 3` 内 `abs(u_drop_volume_mean)` 的算术平均值，再除以 $U_0=0.066$。C 程序输出的 `ygb_summary.txt` 从 `t_over_t0 = 2` 开始统计带符号的速度，复现图中数据时应使用绘图脚本的区间和取值方式。
