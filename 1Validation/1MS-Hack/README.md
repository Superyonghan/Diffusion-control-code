# 1MS-Hack · 液滴碰撞验证

[HackA/](HackA/) 和 [HackB/](HackB/) 分别对应 Hack et al. (2021) 的图 3(c) 和图 3(e)。每个算例都有独立的模拟代码和绘图脚本，包含 10 个实验时刻的数据与图片。

## 代码与脚本

| 用途 | 文件名 | HackA | HackB |
| --- | --- | --- | --- |
| Basilisk 轴对称液滴碰撞模拟 | `drop.c` | [源码](HackA/drop.c) | [源码](HackB/drop.c) |
| 编译与集群运行 | `run.sh` | [脚本](HackA/run.sh) | [脚本](HackB/run.sh) |
| 绘制二维组分场与表面张力轮廓 | `Compcode.py` | [脚本](HackA/Compcode.py) | [脚本](HackB/Compcode.py) |
| 将轴对称界面旋转 360°，绘制三维液滴与表面张力轮廓 | `Redner3Dsurfacetension.py` | [脚本](HackA/Redner3Dsurfacetension.py) | [脚本](HackB/Redner3Dsurfacetension.py) |

## 图片与后处理数据

| 内容 | 文件夹名称 | HackA | HackB |
| --- | --- | --- | --- |
| 二维组分场图 | `experiment_times_comp_gamma/` | [10 张 PNG](HackA/experiment_times_comp_gamma/) | [10 张 PNG](HackB/experiment_times_comp_gamma/) |
| 三维旋转图 | `experiment_times_3d_gamma_outline_thick/` | [10 张 PNG](HackA/experiment_times_3d_gamma_outline_thick/) | [10 张 PNG](HackB/experiment_times_3d_gamma_outline_thick/) |
| VTK 后处理数据 | `output/` | [10 个 VTK](HackA/output/) | [10 个 VTK](HackB/output/) |

两个绘图脚本都读取本算例 `output/` 下的 `tecdata-*.vtk`。每个图片目录中的 `render_settings.txt` 记录绘图参数及实验时刻与 VTK 文件的对应关系。

## 其他文件

- [`Redner3Dsurfacetension.py`](Redner3Dsurfacetension.py) 位于根目录，可一次绘制 A、B 两组的三维旋转图。
- [`thicken_gamma_outline.py`](thicken_gamma_outline.py) 可对已有 PNG 的表面张力轮廓进一步加粗。
- [`HACK_AB_PLOTTING_GUIDE.md`](HACK_AB_PLOTTING_GUIDE.md) 介绍绘图方法和实验时刻。
- [`Hack.pptx`](Hack.pptx) 为演示文稿，[`HackA/Validatedcase.pdf`](HackA/Validatedcase.pdf) 为验证算例的参考论文。
