import numpy as np
import matplotlib.pyplot as plt

# 读取数据并拟合
data = np.loadtxt('diffusion_zsm5.txt', skiprows=2)
x, y = data[:, 0], data[:, 1]
coeffs = np.polyfit(x, y, 1)
k, b = coeffs[0], coeffs[1]
y_fit = np.poly1d(coeffs)(x)
r_squared = 1 - np.sum((y - y_fit)**2) / np.sum((y - np.mean(y))**2)

# 设置样式
plt.rcParams.update({'font.family': 'Arial', 'font.size': 12,
                      'axes.linewidth': 1.2})

# 创建图形
fig, ax = plt.subplots(figsize=(6, 4.5), dpi=150)

# 先绘制数据点（在底层）
step = max(1, len(x) // 50)  # 最多显示50个点
ax.plot(x[::step], y[::step], 'o', markersize=6, color='#00509E',
        markerfacecolor='white', markeredgewidth=1.2,
        markeredgecolor='#00509E', label='Data', zorder=1, alpha=0.6)

# 后绘制拟合曲线（在上层）
ax.plot(x, y_fit, '-', linewidth=2.5, color='#C41E3A',
        label='Linear fit', zorder=2)

# 坐标轴设置
ax.set_xlabel('Timestep', fontsize=14, fontweight='bold')
ax.set_ylabel('MSD', fontsize=14, fontweight='bold')
ax.tick_params(direction='in', length=6, width=1.2, labelsize=12)
ax.legend(loc='upper left', frameon=False, fontsize=11)

# 简洁的参数标注
textstr = f'$y$ = {k:.4f}$x$ + {b:.4f}\n$R^{{2}}$ = {r_squared:.4f}'
ax.text(0.97, 0.05, textstr, transform=ax.transAxes, fontsize=11,
        verticalalignment='bottom', horizontalalignment='right',
        bbox=dict(boxstyle='round,pad=0.5', facecolor='white',
                  alpha=0.85, edgecolor='gray', linewidth=1))

plt.tight_layout()
# plt.savefig('MSD_vs_Timestep.png', dpi=150, bbox_inches='tight')
plt.show()