# Diffusion-control code

本仓库汇集五组验证算例与四组液滴聚并模拟。各目录包含相应的求解代码、数据、绘图脚本和结果图。点击下表中的目录名可查看每组算例的运行方法和数据说明。

## 1Validation

| 目录 | 验证内容 |
| --- | --- |
| [1MS-Hack](1Validation/1MS-Hack/) | Hack A、B 两种液滴碰撞的组分场与表面张力 |
| [2YGB](1Validation/2YGB/) | 不同热扩散率比下的液滴热毛细迁移速度 |
| [3Scalinglaw](1Validation/3Scalinglaw/) | 两种表面张力比下的液滴铺展标度律 |
| [4Mixingindex](1Validation/4Mixingindex/) | 组分场、混合指数与网格收敛性 |
| [5Chemicalvalidation](1Validation/5Chemicalvalidation/) | 甲烷与空气平面扩散火焰的组分和温度分布 |

## 2Dropletcoalsence

每组均包含 `MaT0`、`MaT300` 和 `MaT900` 三个算例。表中温度按燃料液滴和氧化剂液滴的顺序列出。

| 章节 | 参考表面张力比 | 初始温度 | 混合指数和累计放热 |
| --- | ---: | --- | --- |
| [4.1](2Dropletcoalsence/4.1/) | 1.0 | 298 K / 298 K | [CSV](2Dropletcoalsence/4.1/data/MsZ_Qr.csv) |
| [4.2](2Dropletcoalsence/4.2/) | 0.5 | 298 K / 298 K | [CSV](2Dropletcoalsence/4.2/data/MsZ_Qr.csv) |
| [4.3](2Dropletcoalsence/4.3/) | 1.0 | 318 K / 298 K | [CSV](2Dropletcoalsence/4.3/data/MsZ_Qr.csv) |
| [4.4](2Dropletcoalsence/4.4/) | 0.5 | 318 K / 298 K | [CSV](2Dropletcoalsence/4.4/data/MsZ_Qr.csv) |

第 4.2 节另有两组独立的后处理文件，分别用于绘制[沿界面的表面张力分布](2Dropletcoalsence/4.2/1-Surface%20tension%20fields/)和[速度矢量图](2Dropletcoalsence/4.2/2-Velocity%20vector/)。

## 从已有数据重画曲线

在仓库根目录运行以下命令。Python 需要安装 NumPy 和 Matplotlib。

```bash
python3 2Dropletcoalsence/4.1/Scripts/plot_MsZ_Qr.py
```

运行后会更新 [Ms.png](2Dropletcoalsence/4.1/figure/Ms.png) 和 [Qr.png](2Dropletcoalsence/4.1/figure/Qr.png)。其余章节可直接替换目录编号。重新提交模拟前，请根据本机或集群环境调整 Basilisk 路径与 Slurm 参数。
