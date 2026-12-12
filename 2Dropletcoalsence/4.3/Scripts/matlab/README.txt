在 MATLAB 中进入本目录，运行 run_all 依次导出数据和绘图。
export_data 从 ../../data/MaT*/logs/chemistry_conservation.dat 读取数据。
plot_results 读取 ../../data/matlab/ 的 CSV，更新 ../../figure/matlab/ 中的图。
section_config 设置归一化参数、图例和坐标轴范围。

每个算例对应一份 CSV，另有汇总表 Ms_Q_all_cases.csv。
time_s 为物理时间，单位为秒。t_star 为无量纲时间，保留至 15。
Ms = MP/(MF+MO+MP)，根据日志中的组分积分量计算。
Q_J 和 Q_mJ 分别以 J 和 mJ 记录累计放热，保留首行初值。
Q_star = Q_J/(rho*V*qA)，其中 V 为两滴初始总体积。
算例编号 0、300、900 对应图例中的名义值 0、0.5、1.5。

输出 Ms、Qr（无量纲）、Qr_dimensional（mJ）的 PNG 和 PDF。
重新运行会更新 MATLAB 专用目录中的同名文件。
