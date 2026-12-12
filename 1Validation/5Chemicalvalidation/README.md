# 5Chemicalvalidation · 甲烷与空气的平面扩散火焰验证

本算例检验混合分数 $Z$ 和守恒标量 $H$ 能否正确预测组分与温度。左侧为 300 K 的纯甲烷，右侧为 600 K 的空气，氧气质量分数为 0.23。两侧初始静止，燃料和氧化剂通过扩散接触，按无限快反应模型生成产物并放热。

## 目录

| 目录 | 内容 |
| --- | --- |
| [Code/](Code/) | [Basilisk 求解程序](Code/user_h_conserved_scalar_le1.c)、[编译运行脚本](Code/run_validation.sh)、[公式推导](Code/model_derivation.md) 和 [参考文献](Code/poinsot_veynante.bib) |
| [data/](data/) | $512\times64$ 网格的 16 个原始 `.dat` 文件，包含数值解和解析解 |
| [Scripts/](Scripts/) | [plot_validation.py](Scripts/plot_validation.py) 读取数据并绘图 |
| [figure/](figure/) | 已生成的 PNG 图片和矢量 PDF |

## 复现图片

在 `5Chemicalvalidation/` 下运行以下命令。绘制归档数据只需 Python 3、NumPy 和 Matplotlib 3.7 或更高版本。

```bash
python3 -m pip install numpy "matplotlib>=3.7"
python3 Scripts/plot_validation.py
```

| 图 | 数据来源 | 输出 |
| --- | --- | --- |
| 20 s 的混合分数、组分和温度对比 | [centerline.dat](data/centerline.dat) | [PNG](figure/user_h_profiles.png) · [PDF](figure/user_h_profiles.pdf) |
| 0.1–20 s 内 12 个时刻的自相似性对比 | [time_profiles/](data/time_profiles/) | [PNG](figure/user_h_similarity_collapse_0p1_20s.png) · [PDF](figure/user_h_similarity_collapse_0p1_20s.pdf) |

![20 s 时的中心线剖面，虚线为解析解，空心符号为数值解](figure/user_h_profiles.png)

## 数据与坐标

C 程序在二维矩形域内求解。由于横向初始条件和边界条件均匀，可以沿中心线 $y=0$ 与一维解析解比较。取 $Le=1$、$D=\alpha=10^{-5}\,\mathrm{m^2/s}$，无对流时两个守恒标量满足

$$
\frac{\partial Z}{\partial t}=D\nabla^2 Z,\qquad
\frac{\partial H}{\partial t}=D\nabla^2 H,\qquad
H=Y_F+\frac{c_p(T-T_{\mathrm{ref}})}{q_F}.
$$

每个时间步由 $Z$ 重构燃料、氧化剂和产物的质量分数，再用 $T=T_{\mathrm{ref}}+q_F(H-Y_F)/c_p$ 恢复温度，取 $T_{\mathrm{ref}}=600\,\mathrm{K}$。

两张图的横坐标均为第 2 列 `eta`，即 $\eta=x/(2\sqrt{Dt})$。解析解满足 $Z_{\mathrm{exact}}=\tfrac12\operatorname{erfc}(\eta)$ 和 $H_{\mathrm{exact}}=H_F Z_{\mathrm{exact}}$。虚线表示解析解，空心符号表示数值解。图中只展示 $-4\leq\eta\leq4$，符号取自该范围内的原始网格点。

| 三联图 | 纵坐标 | 数值解 | 解析解 |
| --- | --- | --- | --- |
| (a) | 混合分数 $Z$ | 第 3 列 `Z_num` | 第 4 列 `Z_exact` |
| (b) | 燃料质量分数 $Y_F$ | 第 7 列 `YF_num` | 第 8 列 `YF_exact` |
| (b) | 氧气质量分数 $Y_O$ | 第 9 列 `YO_num` | 第 10 列 `YO_exact` |
| (b) | 产物质量分数 $Y_P$ | 第 11 列 `YP_num` | 第 12 列 `YP_exact` |
| (c) | 温度 $T$（K） | 第 13 列 `T_num_K` | 第 14 列 `T_exact_K` |

各中心线文件均有 512 个采样点。第 1 列 `x` 是位置（m），第 5、6 列 `H_num` 和 `H_exact` 是守恒标量的数值解和解析解。[多时刻对比图](figure/user_h_similarity_collapse_0p1_20s.png) 读取同样的列，比较 $Z$ 和 $T$。文件名中的时间以毫秒为单位，例如 [centerline_t00100ms.dat](data/time_profiles/centerline_t00100ms.dat) 对应 0.1 s。

| 其他原始文件 | 记录内容 |
| --- | --- |
| [fields_2d.dat](data/fields_2d.dat) | 20 s 时全部 32,768 个网格单元的坐标、数值解与解析解 |
| [history.dat](data/history.dat) | 9,110 个时间步的反应面位置、燃料通量、累计燃料消耗量、累计放热量及反应物重叠量 |
| [summary.dat](data/summary.dat) | 网格与物理参数、终态反应面位置、通量和各变量的误差 |

## 重新求解与网格收敛

归档只包含 $512\times64$ 网格。要绘制网格收敛图，还需 $128\times16$ 和 $256\times32$ 两套网格的结果。

在已配置 Basilisk、`qcc`、视频编码工具和上述 Python 环境的计算节点，从本算例根目录执行 `sh Code/run_validation.sh`。脚本串行运行三套网格至 20 s，再调用 `python3 Scripts/plot_validation.py --rerun`。可用环境变量 `QCC_BIN` 和 `PYTHON_BIN` 指定可执行文件。

新计算结果写入 `data/results/`，图片写入 `figure/rerun/`，与归档分开保存。网格收敛图使用三份 `summary.dat`，横坐标为 $N_x$，纵坐标为 $L_1(Z)$、$L_1(T)/1000$ 和累计反应燃料相对误差的绝对值。重新绘图时还会在 `data/results/` 输出 `similarity_time_errors.dat` 和 `convergence_table.dat`。
