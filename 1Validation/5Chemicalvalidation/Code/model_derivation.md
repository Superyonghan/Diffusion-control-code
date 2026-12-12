# 用户代码守恒标量 H 的平面无限快反应验证（Le = 1）

## 1. 验证目的

本文件夹不使用投影反应，也不使用相邻文件夹中包含燃料与氧化剂归一化项的
Liñán 焓变量，而是直接验证液滴主代码采用的守恒标量

\[
\theta=\frac{c_p(T-T_{\rm ref})}{q_F},
\qquad
H=Y_F+\theta .
\]

物理问题为二维平面、无速度、常密度、无限快反应：

\[
F+sO\longrightarrow(1+s)P,
\qquad Da\rightarrow\infty .
\]

虽然数值区域为二维，初始条件和边界条件沿横向完全均匀，因此解析解是一维的。

## 2. 一般控制方程

液相体积分数为 \(f\) 时，用户代码的两个守恒标量方程为

\[
\frac{\partial(fZ)}{\partial t}
+\nabla\cdot(f\boldsymbol u Z)
=\nabla\cdot(fD\nabla Z),
\]

\[
\frac{\partial(fH)}{\partial t}
+\nabla\cdot(f\boldsymbol u H)
=\nabla\cdot\left[f\alpha\nabla\theta+fD\nabla Y_F\right].
\]

利用 \(\theta=H-Y_F\)，第二式等价为

\[
\frac{\partial(fH)}{\partial t}
+\nabla\cdot(f\boldsymbol u H)
=\nabla\cdot\left[f\alpha\nabla H+f(D-\alpha)\nabla Y_F\right].
\]

本验证取

\[
f=1,\qquad \boldsymbol u=0,\qquad \alpha=D,
\]

所以数值求解的控制方程严格退化为

\[
\boxed{\frac{\partial Z}{\partial t}=D\nabla^2Z},
\qquad
\boxed{\frac{\partial H}{\partial t}=D\nabla^2H}.
\]

代码中真正推进的只有 \(Z,H\)。组分与温度均在每个时间步后代数重构。

为使 \(20\ {\rm s}\) 时的扩散层仍远离边界，计算域取
\(-0.12\le x\le0.12\ {\rm m}\)，总长度为 \(0.24\ {\rm m}\)。

## 3. 参数与初始条件

采用甲烷/空气平面扩散算例：

\[
s=4,\quad Y_{F,0}=1,\quad Y_{O,0}=0.23,
\quad T_F=300\ {\rm K},\quad T_O=600\ {\rm K},
\]

\[
D=\alpha=10^{-5}\ {\rm m^2/s},\quad
c_p=1400\ {\rm J/(kg\,K)},\quad
q_F=50.1\times10^6\ {\rm J/kg}.
\]

取 \(T_{\rm ref}=T_O\)。左侧纯燃料流为

\[
Z=1,\qquad
H_F=Y_{F,0}+\frac{c_p(T_F-T_O)}{q_F}
=0.9916167665.
\]

右侧空气流为

\[
Z=0,\qquad H_O=0.
\]

因此初始条件为

\[
Z(x,0)=
\begin{cases}
1,&x<0,\\
0,&x>0,
\end{cases}
\]

\[
H(x,0)=
\begin{cases}
H_F,&x<0,\\
0,&x>0.
\end{cases}
\]

左右边界固定为相应流股值，上下边界对 \(Z,H\) 均采用零法向梯度。

## 4. 无限快平衡重构

定义

\[
S=\frac{sY_{F,0}}{Y_{O,0}}=17.39130435,
\qquad
Z_{\rm st}=\frac{1}{1+S}=0.05437352246.
\]

归一化反应物为

\[
\widehat Y_F=
\begin{cases}
0,&Z\le Z_{\rm st},\\
\dfrac{Z-Z_{\rm st}}{1-Z_{\rm st}},&Z>Z_{\rm st},
\end{cases}
\]

\[
\widehat Y_O=
\begin{cases}
1-\dfrac{Z}{Z_{\rm st}},&Z\le Z_{\rm st},\\
0,&Z>Z_{\rm st}.
\end{cases}
\]

物理质量分数为

\[
Y_F=Y_{F,0}\widehat Y_F,
\qquad
Y_O=Y_{O,0}\widehat Y_O.
\]

空气中的惰性质量分数为

\[
Y_I=(1-Y_{O,0})(1-Z)=0.77(1-Z),
\]

因此生成物由完整质量守恒重构：

\[
Y_P=1-Y_F-Y_O-Y_I.
\]

温度严格按照用户代码定义恢复：

\[
\boxed{T=T_O+\frac{q_F}{c_p}(H-Y_F)}.
\]

上述分段映射保证 \(Y_FY_O=0\)，没有有限速率反应项，也没有
\(\min(Y_F,Y_O/s)\) 投影。

## 5. 解析解

混合分数的无限域解析解为

\[
Z_a(x,t)=\frac12\operatorname{erfc}
\left(\frac{x}{2\sqrt{Dt}}\right).
\]

因为 \(H\) 与 \(Z\) 满足相同扩散方程，且两侧边界值成比例，故

\[
\boxed{H_a(x,t)=H_FZ_a(x,t)}.
\]

将 \(Z_a,H_a\) 代入第 4 节的平衡映射即可得到
\(Y_F,Y_O,Y_P,T\) 的解析解。

## 6. 数值结果

程序计算 \(128\times16\)、\(256\times32\) 和 \(512\times64\) 三套网格，
终止时间为 \(20\ {\rm s}\)。对于 \(512\times64\)：

- 数值反应片位置：\(32.07635\ {\rm mm}\)；
- 解析反应片位置：\(32.07701\ {\rm mm}\)；
- 累计反应燃料相对误差：\(+0.00621\%\)；
- \(L_1(Z)=1.33125\times10^{-6}\)；
- \(L_1(H)=1.32009\times10^{-6}\)；
- \(L_1(T)=6.97038\times10^{-3}\ {\rm K\,m}\)；
- \(\max(Y_FY_O)=0\)；
- \(H-[Y_F+c_p(T-T_O)/q_F]\) 的最大残差小于 \(10^{-15}\)；
- 包括惰性组分后的总质量残差小于 \(1.4\times10^{-15}\)。

在此前相同的 \(0.12\ {\rm m}\)、\(256\times32\)、\(10\ {\rm s}\)
条件下，与原归一化 Liñán-H 程序直接比较，最终场最大差为

\[
\Delta Z=0,\quad \Delta Y_F=0,\quad \Delta Y_O=0,
\]

\[
\Delta Y_P<10^{-15},\qquad
\Delta T<1.8\times10^{-10}\ {\rm K}.
\]

这说明两种守恒标量选取在当前 \(Le=1\) 问题上给出相同物理解；新程序则
直接验证了液滴主代码实际采用的 \(H=Y_F+\theta\) 定义。

## 7. 文件与运行

[求解程序](user_h_conserved_scalar_le1.c) 计算并输出数值解与解析解。
[原始数据](../data/) 包含最高分辨率的中心线、二维场、时间历史和误差汇总。
[绘图脚本](../Scripts/plot_validation.py) 从这些文件读取结果。
目录、绘图列名与重新求解步骤见 [README](../README.md)。

最高分辨率重新求解时，程序还会尝试在
`data/results/user_h_ch4_air_N0512/` 中生成 `temperature.mp4`
和 `mixture_fraction_Z.mp4`。视频需要 Basilisk 的视频编码工具。
