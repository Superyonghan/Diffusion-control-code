# Diffusion-control code

**反应液滴聚并 · Reactive droplet coalescence**

## 控制方程 · Governing equations

### 1. 质量守恒与界面输运 · Mass conservation and interface transport

```math
\nabla\cdot\mathbf{u}=0,
\qquad
\frac{\partial f}{\partial t}+\nabla\cdot(f\mathbf{u})=0
```

```math
\rho=f\rho_\ell+(1-f)\rho_g,
\qquad
\mu=f\mu_\ell+(1-f)\mu_g
```

### 2. 动量守恒 · Momentum conservation

```math
\rho\left(\frac{\partial\mathbf{u}}{\partial t}
+\mathbf{u}\cdot\nabla\mathbf{u}\right)
=-\nabla p+\nabla\cdot\left[\mu\left(\nabla\mathbf{u}
+(\nabla\mathbf{u})^{\mathsf T}\right)\right]
+\mathbf{f}_\Gamma
```

```math
\mathbf{f}_\Gamma
=\left(\sigma\kappa\mathbf{n}+\nabla_s\sigma\right)\delta_\Gamma,
\qquad
\nabla_s=(\mathbf I-\mathbf n\otimes\mathbf n)\nabla,
\qquad
\kappa=-\nabla_s\cdot\mathbf n
```

### 3. 混合分数与总焓输运 · Mixture fraction and total enthalpy transport

```math
Z=\frac{1+sY_F-Y_O}{1+s},
\qquad
H=Y_F+\frac{c_p(T-T_0)}{q_F},
\qquad
\alpha=\frac{k}{\rho_\ell c_p}
```

```math
\begin{aligned}
\frac{\partial(fZ)}{\partial t}+\nabla\cdot(f\mathbf{u}Z)
&=\nabla\cdot(fD\nabla Z),\\[6pt]
\frac{\partial(fH)}{\partial t}+\nabla\cdot(f\mathbf{u}H)
&=\nabla\cdot\left[f\alpha\nabla(H-Y_F)+fD\nabla Y_F\right].
\end{aligned}
```

### 4. 无限快反应 · Infinite-rate reaction

```math
F+sO\longrightarrow(1+s)P,
\qquad Da\to\infty,
\qquad s=1,
\qquad Z_{\mathrm{st}}=\frac{1}{1+s}=\frac{1}{2}
```

```math
Y_F=\max(2Z-1,0),
\qquad
Y_O=\max(1-2Z,0),
\qquad
Y_P=1-\lvert 2Z-1\rvert
```

```math
Y_F Y_O=0,
\qquad
Y_F+Y_O+Y_P=1,
\qquad
T=T_0+\frac{q_F}{c_p}(H-Y_F)
```

### 5. 表面张力与 Marangoni 应力 · Surface tension and Marangoni stress

```math
\sigma=Y_F\sigma_F^0+Y_O\sigma_O^0+Y_P\sigma_P^0-\gamma_T(T-T_0),
\qquad \sigma_P^0=\sigma_O^0
```

```math
\nabla_s\sigma
=(\sigma_F^0-\sigma_O^0)\nabla_s Y_F-\gamma_T\nabla_s T,
\qquad
\gamma_T=-\left(\frac{\partial\sigma}{\partial T}\right)_{Y_i}
```

### 6. 混合指数与累计放热 · Mixing index and cumulative heat release

```math
t^*=\frac{t}{\sqrt{\rho_\ell R^3/\sigma_O^0}},
\qquad
M_s=\frac{\int_\Omega fY_P\,\mathrm{d}V}{\int_\Omega f\,\mathrm{d}V}
```

```math
Q_r=q_F m_{F,\mathrm{reacted}},
\qquad
Q_r^*=\frac{Q_r}{\rho_\ell V_{\ell,0}q_F},
\qquad
V_{\ell,0}=2\left(\frac{4\pi R^3}{3}\right)
```

## 物理参数 · Physical parameters

| 符号 · Symbol | 物理量 | Physical quantity | 数值 · Value |
| --- | --- | --- | ---: |
| $f$ | 液相体积分数 | Liquid volume fraction | $0\le f\le 1$ |
| $2R$ | 初始液滴直径 | Initial droplet diameter | 1.45 mm |
| $We$ | 碰撞韦伯数 | Impact Weber number | 0 |
| $\rho_\ell$ | 液相密度 | Liquid density | 1500 kg/m³ |
| $D$ | 组分扩散系数 | Species diffusivity | $10^{-9}$ m²/s |
| $k$ | 液相热导率 | Liquid thermal conductivity | 0.35 W/(m·K) |
| $c_p$ | 定压比热容 | Specific heat at constant pressure | 1750 J/(kg·K) |
| $q_F$ | 单位质量燃料放热量 | Heat release per unit mass of fuel consumed | 500 kJ/kg |
| $T_0$ | 参考温度 | Reference temperature | 298 K |
| $\sigma_O^0$ | 氧化剂参考表面张力 | Reference surface tension of the oxidizer | 58.6 mN/m |

## 初始条件与算例 · Initial conditions and cases

| 算例 · Case | $\sigma_F^0/\sigma_O^0$ | 燃料 · Fuel $T_{F,0}$ (K) | 氧化剂 · Oxidizer $T_{O,0}$ (K) | 数据与曲线 · Data and curves |
| --- | ---: | ---: | ---: | --- |
| [4.1](2Dropletcoalsence/4.1/) | 1.0 | 298 | 298 | [CSV](2Dropletcoalsence/4.1/data/MsZ_Qr.csv) · [混合 · Mixing](2Dropletcoalsence/4.1/figure/Ms.png) · [放热 · Heat release](2Dropletcoalsence/4.1/figure/Qr.png) |
| [4.2](2Dropletcoalsence/4.2/) | 0.5 | 298 | 298 | [CSV](2Dropletcoalsence/4.2/data/MsZ_Qr.csv) · [混合 · Mixing](2Dropletcoalsence/4.2/figure/Ms.png) · [放热 · Heat release](2Dropletcoalsence/4.2/figure/Qr.png) |
| [4.3](2Dropletcoalsence/4.3/) | 1.0 | 318 | 298 | [CSV](2Dropletcoalsence/4.3/data/MsZ_Qr.csv) · [混合 · Mixing](2Dropletcoalsence/4.3/figure/Ms.png) · [放热 · Heat release](2Dropletcoalsence/4.3/figure/Qr.png) |
| [4.4](2Dropletcoalsence/4.4/) | 0.5 | 318 | 298 | [CSV](2Dropletcoalsence/4.4/data/MsZ_Qr.csv) · [混合 · Mixing](2Dropletcoalsence/4.4/figure/Ms.png) · [放热 · Heat release](2Dropletcoalsence/4.4/figure/Qr.png) |

| 工况 · Run | `MaT0` | `MaT300` | `MaT900` |
| --- | ---: | ---: | ---: |
| 热毛细系数 · Thermocapillary coefficient $\gamma_T$ (mN m⁻¹ K⁻¹) | 0 | 0.0985 | 0.2955 |
| 图例 · Plot label $Ma_T$ | 0 | 0.5 | 1.5 |

**4.2**　[界面表面张力分布 · Interfacial surface tension profiles](2Dropletcoalsence/4.2/1-Surface%20tension%20fields/)　·　[速度矢量 · Velocity vectors](2Dropletcoalsence/4.2/2-Velocity%20vector/)

## 验证算例 · Validation cases

| 算例 · Case | 验证内容 | Physical problem |
| --- | --- | --- |
| [1MS-Hack](1Validation/1MS-Hack/) | 水与乙醇液滴碰撞中的组分分布与表面张力 | Composition and surface tension in water–ethanol droplet collisions |
| [2YGB](1Validation/2YGB/) | 不同热扩散率比下的热毛细迁移速度 | Thermocapillary migration speed at varying thermal diffusivity ratios |
| [3Scalinglaw](1Validation/3Scalinglaw/) | 可混溶液滴聚并后的铺展标度律 | Spreading law for coalescing miscible droplets |
| [4Mixingindex](1Validation/4Mixingindex/) | 非反应液滴的组分场与混合指数 | Composition field and mixing index in nonreacting droplets |
| [5Chemicalvalidation](1Validation/5Chemicalvalidation/) | 甲烷与空气平面扩散火焰的组分和温度剖面 | Species and temperature profiles in a planar methane–air diffusion flame |
