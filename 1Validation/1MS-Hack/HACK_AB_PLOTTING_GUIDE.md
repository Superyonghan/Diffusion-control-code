# Hack A/B 三维旋转与场图绘制说明

## 1. 这里的“三维旋转”是什么

Hack A/B 的计算仍然是 Basilisk 轴对称计算，不是重新进行三维 CFD。

VTK 中：

- `x` 是径向坐标；
- `y` 是碰撞轴方向；
- `f = 0.5` 是液滴的子午面界面线。

三维图的构造方法是：提取轴对称半域的 `f = 0.5` 子午线，将其绕碰撞轴
`y` 旋转 (360^\circ)，形成三维液滴表面。这是轴对称结果的三维可视化，
并没有添加新的三维物理自由度。

主要脚本：

- 二维组分场与表面张力边缘线：
  - `HackA/Compcode.py`
  - `HackB/Compcode.py`
- 三维旋转与加粗表面张力轮廓：
  - `render_3d_thick_outline.py`
- 可选的 PNG 边缘进一步加厚：
  - `thicken_gamma_outline.py`

## 2. 二维组分场图的绘制思路

脚本 `Compcode.py` 的处理顺序如下。

1. 根据论文实验时刻选择对应的 `tecdata-*.vtk`。
2. 读取 `f`、`comp` 和 `sigmaf`。
3. 计算液相内部的真实组分：

   \[
   C=\min\!\left[1,\max\!\left(0,\frac{\mathrm{comp}}{f+10^{-12}}\right)\right].
   \]

4. 使用 `f >= 0.5` 仅保留液相区域。
5. 将轴对称半域关于对称轴反射，恢复完整液滴截面。
6. 组分场使用 Basilisk `bview/output.h` 的固定 127 色 `jet` 色图，范围固定为
   `0 <= C <= 1`。
7. 提取 `f = 0.5` 界面，并先裁掉对称轴上的人工闭合线，再镜像为完整界面。
8. 将无量纲表面张力换算为 mN/m：

   \[
   \gamma=72.49486745964316\,\mathrm{sigmaf}\quad[\mathrm{mN/m}].
   \]

9. 表面张力色标固定为 `20--70 mN/m`，颜色取自 Hack et al. (2021)
   Fig. 3。先画宽度 32 的黑色 halo，再画宽度 28 的彩色界面线。
10. 所有时刻使用同一个相机范围和绝对尺寸；碰撞轴在屏幕中保持水平。
11. 输出 `1700 x 1050` 的透明背景 PNG。

输出文件夹：

- `HackA/experiment_times_comp_gamma/`
- `HackB/experiment_times_comp_gamma/`

## 3. 三维旋转图的绘制思路

脚本 `render_3d_thick_outline.py` 的处理顺序如下。

1. 从 VTK 中提取 `f = 0.5` 的轴对称子午线。
2. 用平面裁剪去除位于对称轴上的人工界面段。
3. 将径向坐标平移，使旋转轴位于 `x = 0`。
4. 使用 ParaView `RotationalExtrusion` 将子午线绕 `y` 轴旋转：
   - 旋转角：`360 deg`；
   - 周向分辨率：`128`；
   - `Capping = 1`。
5. 用 `SurfaceNormals` 生成连续法向量，关闭法向分裂，使表面光照平滑。
6. 液滴主体使用中性浅灰色，并加入 diffuse/specular 光照；组分场不显示。
7. 将原始子午线镜像为完整的可见轮廓，在表面前方分别偏移：
   - 黑色 halo：`z = 0.015`，线宽 `82`；
   - 表面张力线：`z = 0.025`，线宽 `72`。
8. 表面张力仍使用与二维图相同的 `20--70 mN/m` Hack 色标。
9. Hack A 或 Hack B 的十个时刻共用同一个相机尺度，保证形状和绝对尺寸可比较。
10. 输出 `1700 x 1050` 的透明背景 PNG。

输出文件夹：

- `HackA/experiment_times_3d_gamma_outline_thick/`
- `HackB/experiment_times_3d_gamma_outline_thick/`

归档 PNG 中，HackA 的 0、8、10 µs 三帧采用粗轮廓，其余 17 帧的轮廓较细。脚本重画时统一使用上述线宽（黑边 82、彩线 72），会覆盖同名 PNG。

## 4. 实验时间与 VTK 对应关系

### Hack A，对应实验 panel (c)

| 实验时间 (µs) | VTK |
|---:|---|
| 0 | `tecdata-0.vtk` |
| 8 | `tecdata-0.383393.vtk` |
| 10 | `tecdata-0.479223.vtk` |
| 14 | `tecdata-0.670769.vtk` |
| 18 | `tecdata-0.8625.vtk` |
| 22 | `tecdata-1.05415.vtk` |
| 26 | `tecdata-1.24577.vtk` |
| 30 | `tecdata-1.4375.vtk` |
| 42 | `tecdata-2.0125.vtk` |
| 52 | `tecdata-2.49179.vtk` |

### Hack B，对应实验 panel (e)

| 实验时间 (µs) | VTK |
|---:|---|
| 0 | `tecdata-0.vtk` |
| 3.5 | `tecdata-0.150704.vtk` |
| 7 | `tecdata-0.301228.vtk` |
| 10 | `tecdata-0.430385.vtk` |
| 12.5 | `tecdata-0.537917.vtk` |
| 15 | `tecdata-0.645625.vtk` |
| 17 | `tecdata-0.731735.vtk` |
| 20.5 | `tecdata-0.882321.vtk` |
| 24 | `tecdata-1.03308.vtk` |
| 27 | `tecdata-1.16208.vtk` |

## 5. 重画命令

以下命令从包含 `render_3d_thick_outline.py` 的目录运行。安装 ParaView 6.x（已验证 6.1.1），并将自带的 `pvpython` 加入 `PATH`。macOS 上，脚本也会查找安装在 `/Applications` 下的 ParaView。

### 重新生成二维组分场图

```bash
python3 HackA/Compcode.py
python3 HackB/Compcode.py
```

若每张图都需要显示表面张力色标，添加 `--show-colorbar`。

```bash
python3 HackA/Compcode.py --show-colorbar
python3 HackB/Compcode.py --show-colorbar
```

默认读取对应算例的 `output/`。读取其他 VTK 目录时，将路径作为位置参数传入。

```bash
python3 HackA/Compcode.py /path/to/vtk
```

### 重新生成三维旋转图

直接运行会生成 HackA 与 HackB 各十个时刻的图。

```bash
python3 render_3d_thick_outline.py
```

只生成 HackB 时，指定算例名。

```bash
python3 render_3d_thick_outline.py HackB
```

`--index` 的取值为 `0` 到 `9`，顺序与各算例的时间表一致。例如只绘制 HackB 的第 5 帧（12.5 µs）：

```bash
python3 render_3d_thick_outline.py HackB --index 4
```

### 一次生成两组二维图和三维图

```bash
python3 HackA/Compcode.py
python3 HackB/Compcode.py
python3 render_3d_thick_outline.py
```

## 6. 可选的表面张力边缘加厚后处理

`render_3d_thick_outline.py` 已经直接生成粗边缘，一般不需要再次处理。若在 PPT
缩小时仍觉得表面张力线太细，可以另外生成一套更粗的图片：

```bash
python3 thicken_gamma_outline.py \
  HackA/experiment_times_3d_gamma_outline_thick \
  HackA/experiment_times_3d_gamma_outline_extra_thick

python3 thicken_gamma_outline.py \
  HackB/experiment_times_3d_gamma_outline_thick \
  HackB/experiment_times_3d_gamma_outline_extra_thick
```

该后处理只向液滴内部扩展已有彩色线，不改变液滴外轮廓和透明背景。

## 7. VTK 临时文件

二维和三维绘图脚本均在系统临时目录中生成 VTK 副本，将单值行中的 `-0`、非有限值和绝对值小于 `1e-30` 的数值归零，供 ParaView 的 legacy VTK 读取器使用。脚本退出时会清理临时副本。
