import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

# --- 1. 设置参数 ---
filename = "diffusion_zsm5.txt"  # 你的数据文件名
start_fit_time = 10.0            # 拟合起始时间 (ps)，跳过开头的弹道运动
end_fit_time = 40.0              # 拟合结束时间 (ps)，如果有的话，默认取到最后

# --- 2. 读取数据 ---
# 跳过以 # 开头的注释行
# 假设数据格式是：Step  MSD
try:
    data = pd.read_csv(filename, comment='#', delim_whitespace=True, names=['Step', 'MSD'])
    print(f"成功读取文件: {filename}, 共 {len(data)} 行数据")
except FileNotFoundError:
    print(f"错误: 找不到文件 {filename}")
    exit()

# --- 3. 数据处理 ---
# Step -> Time (ps)
# LAMMPS 的 timestep = 1.0 fs = 0.001 ps
data['Time_ps'] = data['Step'] * 0.001
data['Time_fs'] = data['Step']  # 用于计算斜率，保持单位一致 (Angstrom^2/fs)

# --- 4. 截取拟合区间 ---
# 只选取稳定扩散的段落（比如 10ps 以后）
mask = (data['Time_ps'] >= start_fit_time) & (data['Time_ps'] <= end_fit_time)
df_fit = data[mask]

if len(df_fit) < 5:
    print("警告: 拟合区间内的数据点太少，请检查 start_fit_time 设置")
    exit()

# --- 5. 计算扩散系数 (D) ---
# 线性回归: y = kx + b
slope, intercept, r_value, p_value, std_err = stats.linregress(df_fit['Time_fs'], df_fit['MSD'])

# Einstein 关系式: MSD = 6 * D * t
# 所以 D = slope / 6
D_sim = slope / 6.0  # 单位: A^2/fs

# 换算为国际单位 m^2/s
# 1 A^2/fs = 1e-20 m^2 / 1e-15 s = 1e-5 m^2/s
D_si = D_sim * 1.0e-5

# --- 6. 计算扩散指数 (alpha) ---
# Log-Log 检测: log(MSD) = alpha * log(t) + c
log_time = np.log10(df_fit['Time_ps'])
log_msd = np.log10(df_fit['MSD'])
alpha, log_intercept, r_val_log, _, _ = stats.linregress(log_time, log_msd)

# --- 7. 输出结果 ---
print("-" * 30)
print(f"拟合时间段: {start_fit_time} ps - {df_fit['Time_ps'].max()} ps")
print(f"线性拟合优度 (R^2): {r_value**2:.5f} (越接近1越直)")
print("-" * 30)
print(f"拟合斜率 (Slope): {slope:.6f} A^2/fs")
print(f"扩散系数 (D):     {D_si:.4e} m^2/s")
print("-" * 30)
print(f"扩散指数 (alpha): {alpha:.4f}")
if alpha > 0.95:
    print(">> 判定: 正常扩散 (Fickian Diffusion)")
elif alpha > 0.5:
    print(">> 判定: 受限扩散 (Sub-diffusion)")
else:
    print(">> 判定: 单列扩散或严重受阻 (Single-file/Blocked)")

# --- 8. 绘图 ---
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

# 左图: 线性坐标 (MSD vs Time)
ax1.plot(data['Time_ps'], data['MSD'], 'o', color='lightgray', markersize=3, label='Raw Data')
ax1.plot(df_fit['Time_ps'], df_fit['MSD'], 'b-', linewidth=2, label='Fit Region')
# 绘制拟合直线
fit_y = slope * df_fit['Time_fs'] + intercept
ax1.plot(df_fit['Time_ps'], fit_y, 'r--', linewidth=1.5, label=f'Linear Fit ($R^2$={r_value**2:.3f})')

ax1.set_xlabel('Time (ps)', fontsize=12)
ax1.set_ylabel('MSD ($\AA^2$)', fontsize=12)
ax1.set_title(f'MSD vs Time\n$D = {D_si:.2e}\ m^2/s$', fontsize=14)
ax1.legend()
ax1.grid(True, linestyle='--', alpha=0.6)

# 右图: 双对数坐标 (Log MSD vs Log Time)
ax2.loglog(data['Time_ps'], data['MSD'], 'g-', linewidth=2, label='Simulation Data')
# 在右图 (ax2) 的代码里加入这两行：

# 计算拟合线的 Y 值 (在 log 空间拟合，转回普通空间画图)
fit_y_log = 10**(alpha * log_time + log_intercept)

# 用红色虚线画出实际拟合的那一段
ax2.loglog(df_fit['Time_ps'], fit_y_log, 'r--', linewidth=2, label=f'Fit (Slope={alpha:.3f})')
# 绘制参考斜率 (Slope=1)
ref_x = np.linspace(min(data['Time_ps']), max(data['Time_ps']), 10)
# 让参考线通过最后一个点
ref_y = ref_x * (data['MSD'].iloc[-1] / data['Time_ps'].iloc[-1])
ax2.loglog(ref_x, ref_y, 'k:', linewidth=1.5, label='Reference slope=1 (Fickian)')

ax2.set_xlabel('Time (ps)', fontsize=12)
ax2.set_ylabel('MSD ($\AA^2$)', fontsize=12)
ax2.set_title(f'Log-Log Plot\nExponent $\\alpha = {alpha:.3f}$', fontsize=14)
ax2.legend()
ax2.grid(True, which="both", linestyle='--', alpha=0.4)

plt.tight_layout()
#plt.savefig('msd_analysis.png', dpi=300) # 保存图片
plt.show() # 显示图片