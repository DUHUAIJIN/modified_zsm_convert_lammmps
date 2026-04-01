# ZSM-5 / 乙烯扩散模拟工具说明

这个项目是一套“从结构文件到扩散分析结果”的小工具集合，适合把含有 ZSM-5 骨架和乙烯占位点的 `.xyz` 文件转换成 LAMMPS 输入文件，完成一次扩散模拟，并对输出的 MSD 数据进行分析和绘图。

它不是一个需要安装后运行的完整软件，更像是一个按顺序使用的脚本工具箱。

如果你不熟悉分子模拟原理，也可以把它理解成下面这条流程：

1. 准备一个符合格式的 `.xyz` 结构文件
2. 用 Python 脚本把它转换成 LAMMPS 能读的 `.data` 文件
3. 用 LAMMPS 跑扩散模拟
4. 用 Python 脚本读取输出结果，计算扩散系数并画图

## 1. 项目能做什么

这个项目主要解决下面几件事：

- 读取一个包含 ZSM-5 骨架和乙烯分子中心点的 `.xyz` 文件
- 自动把 `.xyz` 中的乙烯占位点展开成完整乙烯分子
- 生成 LAMMPS 可直接使用的 `full atom_style` 数据文件
- 用 LAMMPS 进行简单的乙烯扩散模拟
- 输出乙烯的 MSD 数据
- 对 MSD 数据做线性拟合和 log-log 拟合，得到扩散系数和扩散类型判断

## 2. 项目文件说明

下面是仓库里主要文件的用途。

### 核心输入文件

- [`Rank_0_Model_ZSM5_lx_20_ly_10_lz_12_epsilon_0.3920.xyz`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/Rank_0_Model_ZSM5_lx_20_ly_10_lz_12_epsilon_0.3920.xyz)
  - 原始结构文件。
  - 里面包含 ZSM-5 骨架原子坐标，以及用特殊标记表示的乙烯放置位置。
  - 这是整个流程最上游的输入。

### 结构转换脚本

- [`xyz2lmp_full.py`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/xyz2lmp_full.py)
  - 把 `.xyz` 文件转换成 LAMMPS 的 `.data` 文件。
  - 会把 `.xyz` 中元素标记为 `0` 的位置，当作“乙烯分子中心”。
  - 每个中心点会被展开成一个完整乙烯分子，共 6 个原子。
  - 同时为乙烯自动生成键信息、角信息和二面角信息。
  - `Si` 和 `O` 会保留为骨架原子。

### LAMMPS 数据文件

- [`zsm5_ethylene_full.data`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/zsm5_ethylene_full.data)
  - 由 `xyz2lmp_full.py` 生成。
  - 是 LAMMPS 真正读取的结构文件。
  - 包含原子、分子编号、原子类型、电荷、坐标、键、角、二面角等信息。

### LAMMPS 输入脚本

- [`in.zsm5_diffusion`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/in.zsm5_diffusion)
  - 控制 LAMMPS 如何读取数据、使用什么力场、如何热化和运行生产模拟。
  - 还定义了如何输出 MSD 数据。
  - 如果你想改变温度、步数、输出频率、力场参数，通常都要改这个文件。

### LAMMPS 输出文件

- [`log.lammps`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/log.lammps)
  - LAMMPS 的运行日志。
  - 用来检查模拟有没有正常开始、是否报错、原子数是否合理、运行了多少步等。

- [`diffusion_zsm5.txt`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/diffusion_zsm5.txt)
  - LAMMPS 输出的 MSD 数据文件。
  - 后处理脚本会读取这个文件做分析。

### 后处理脚本

- [`plot.py`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/plot.py)
  - 一个较简单的绘图脚本。
  - 主要做基本线性拟合和可视化。
  - 适合快速看趋势。

- [`plot_modifyed.py`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/plot_modifyed.py)
  - 主要的分析脚本。
  - 可以读取 MSD 数据，计算扩散系数 `D`，并通过 log-log 拟合估计扩散指数 `alpha`。
  - 支持保存图片、导出 JSON/CSV、手动指定拟合区间、自动搜索拟合区间。

### 其他文件

- [`.gitignore`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/.gitignore)
  - Git 忽略规则。
  - 当前主要忽略 `.idea/`、`.xyz`、`.txt`、`log.lammps` 等文件。

## 3. 使用流程

建议严格按下面的顺序使用。

### 第一步：准备 `.xyz` 文件

你需要有一个符合本项目要求的 `.xyz` 文件。

当前脚本默认读取的是：

```text
Rank_0_Model_ZSM5_lx_20_ly_10_lz_12_epsilon_0.3920.xyz
```

如果你换了文件名，需要修改 [`xyz2lmp_full.py`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/xyz2lmp_full.py) 里的 `input_file`。

### 第二步：生成 LAMMPS 数据文件

在项目目录下运行：

```powershell
python xyz2lmp_full.py
```

运行成功后，会生成：

```text
zsm5_ethylene_full.data
```

这一步的作用是把原始 `.xyz` 转成 LAMMPS 可读的结构文件。

### 第三步：运行 LAMMPS 扩散模拟

在项目目录下运行：

```powershell
lmp -in in.zsm5_diffusion
```

注意：

- 你的电脑上必须已经正确安装 LAMMPS
- 具体命令名可能不是 `lmp`，有些环境里可能是 `lmp_serial`、`lmp_mpi` 或安装目录下的可执行文件

运行后通常会得到：

- `log.lammps`
- `diffusion_zsm5.txt`

### 第四步：分析并绘图

#### 简单绘图

```powershell
python plot.py
```

#### 推荐分析方式

```powershell
python plot_modifyed.py
```

如果你想把图直接保存为文件：

```powershell
python plot_modifyed.py --save msd_analysis.png
```

如果你还想导出分析结果：

```powershell
python plot_modifyed.py --save msd_analysis.png --export-json result.json --export-csv result.csv
```

如果你想自动搜索拟合区间：

```powershell
python plot_modifyed.py --auto-fit --min-fit-points 8 --save msd_analysis.png
```

## 4. 脚本的正确使用方式

这一部分很重要，特别适合不熟悉原理、只想正确把工具跑起来的使用者。

### `xyz2lmp_full.py` 应该怎么用

这个脚本的核心假设是：

- `.xyz` 文件中的 `Si` 是 ZSM-5 骨架硅原子
- `.xyz` 文件中的 `O` 是 ZSM-5 骨架氧原子
- `.xyz` 文件中的 `0` 不是原子，而是“一个乙烯分子的中心点”

脚本会把每个 `0` 自动扩展成一个乙烯分子：

- 2 个碳原子
- 4 个氢原子

并自动补全：

- 键
- 角
- 二面角

也就是说，这个脚本并不是“读取任意 xyz 分子结构”，而是“读取一种带特殊标记的 xyz 模板文件”。

如果你的 `.xyz` 文件里没有 `0`，那就不会生成乙烯分子。

如果你的 `.xyz` 文件里用了别的元素符号来表示乙烯中心，这个脚本也不会自动识别。

### `in.zsm5_diffusion` 应该怎么用

这个文件定义了模拟条件，默认包括：

- `units real`
- `atom_style full`
- 周期性边界 `p p p`
- 读取 `zsm5_ethylene_full.data`
- 把 `type 1 2` 作为气体乙烯
- 把 `type 3 4` 作为沸石骨架
- 先升温和平衡，再进行生产模拟
- 输出 MSD 到 `diffusion_zsm5.txt`

通常情况下，你只需要在生成 `.data` 文件后直接运行它。

如果 LAMMPS 报错，首先检查：

- `.data` 文件是否已经生成
- 文件名是否与 `read_data zsm5_ethylene_full.data` 一致
- 你的 LAMMPS 是否支持当前脚本里使用的样式，例如 `lj/cut/coul/long`、`pppm`、`opls`

### `plot_modifyed.py` 应该怎么用

这个脚本是给“已经拿到 MSD 文件”的情况用的。

它默认读取：

```text
diffusion_zsm5.txt
```

最常见的使用方式是：

```powershell
python plot_modifyed.py --save msd_analysis.png
```

如果你知道应该拟合哪个时间段，可以手动指定：

```powershell
python plot_modifyed.py --start-fit-time 10 --end-fit-time 40 --save msd_analysis.png
```

如果你不确定拟合区间，可以先试：

```powershell
python plot_modifyed.py --auto-fit --save msd_analysis.png
```

但要注意：

- 自动搜索只是“辅助功能”，不是绝对正确答案
- 最终是否选择了合理的线性区间，最好还是结合图像判断

## 5. 输入数据需要满足什么要求

### 对 `.xyz` 文件的要求

这是最关键的一部分。

本项目默认认为 `.xyz` 文件应满足以下规则：

1. 第一行是总行数或原子数
2. 第二行是说明信息
3. 从第三行开始，每一行至少有 4 列
4. 格式类似：

```text
元素符号   x坐标   y坐标   z坐标
```

例如：

```text
Si  52.4490  1.2770  0.4370
O   51.0000  2.0000  1.2000
0   40.0000  30.0000  20.0000
```

在当前脚本中：

- `Si` 会被当作骨架硅
- `O` 会被当作骨架氧
- `0` 会被当作乙烯中心点

如果你的数据不满足这些规则，转换结果就可能错误。

### 对坐标和盒子尺寸的要求

[`xyz2lmp_full.py`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/xyz2lmp_full.py) 里写死了盒子尺寸：

```python
xlo, xhi = 0.0, 451.4
ylo, yhi = 0.0, 199.2
zlo, zhi = 0.0, 161.04
```

这意味着：

- 你的坐标应该与这套盒子尺寸匹配
- 如果你换了别的模型尺寸，必须同步修改这里

否则可能出现：

- 原子落在盒子外
- 模拟意义不正确
- 周期边界解释错误

### 对 MSD 数据文件的要求

[`plot_modifyed.py`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/plot_modifyed.py) 默认读取的 MSD 文件应满足：

- 可以包含以 `#` 开头的注释行
- 实际数据行应至少包含两列
- 第一列是 Step
- 第二列是 MSD

类似：

```text
# Time-averaged data for fix 2
# TimeStep c_myMSD[4]
1000 18.9885
2000 88.2508
3000 184.812
```

如果列顺序不一样，脚本的分析结果会出错。

## 6. 常见自定义方式

这一部分适合想“稍微改一下就继续用”的人。

### 情况 1：想换输入的 `.xyz` 文件

修改 [`xyz2lmp_full.py`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/xyz2lmp_full.py) 顶部的：

```python
input_file = "你的文件名.xyz"
```

如果输出文件名也想改，同时修改：

```python
output_file = "你的输出名.data"
```

然后记得在 [`in.zsm5_diffusion`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/in.zsm5_diffusion) 里同步修改：

```text
read_data   你的输出名.data
```

### 情况 2：想换盒子大小

修改 [`xyz2lmp_full.py`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/xyz2lmp_full.py) 中的：

```python
xlo, xhi = ...
ylo, yhi = ...
zlo, zhi = ...
```

只有在你确认新结构文件确实属于新的模拟盒子时才建议这样改。

### 情况 3：想改模拟温度

修改 [`in.zsm5_diffusion`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/in.zsm5_diffusion) 中的温度设置，例如：

```text
velocity    gas create 30.0 12345 dist gaussian rot yes mom yes
fix         1 gas nvt temp 30.0 300.0 100.0
fix         1 gas nvt temp 300.0 300.0 100.0
```

如果你想直接在 350 K 运行，就要相应改成新的目标温度。

### 情况 4：想改模拟步数

修改 [`in.zsm5_diffusion`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/in.zsm5_diffusion) 中的：

```text
run 20000
run 10000
run 50000
```

分别对应：

- 升温阶段步数
- 平衡阶段步数
- 生产阶段步数

### 情况 5：想改 MSD 输出频率

修改 [`in.zsm5_diffusion`](D:/Users/YOUNG/Desktop/modified_zsm_convert_lammmps/in.zsm5_diffusion) 中这行：

```text
fix 2 gas ave/time 10 100 1000 c_myMSD[4] file diffusion_zsm5.txt
```

这会影响：

- 输出文件中的 Step 间隔
- 后处理时每个数据点对应的时间

如果你改了 LAMMPS 的 `timestep`，分析脚本运行时要同时指定新的步长，例如：

```powershell
python plot_modifyed.py --timestep-fs 2.0 --save msd_analysis.png
```

### 情况 6：想改拟合区间

直接在分析时通过命令行传入：

```powershell
python plot_modifyed.py --start-fit-time 15 --end-fit-time 35 --save msd_analysis.png
```

如果不确定，就先画图观察，再决定区间。

## 7. 推荐的最小使用示例

如果你只是想尽快跑通一次，推荐按下面做。

### 生成结构

```powershell
python xyz2lmp_full.py
```

### 跑 LAMMPS

```powershell
lmp -in in.zsm5_diffusion
```

### 做分析并保存图片

```powershell
python plot_modifyed.py --save msd_analysis.png --export-json result.json --export-csv result.csv
```

## 8. 常见问题

### 没有生成 `zsm5_ethylene_full.data`

请检查：

- 是否成功运行了 `python xyz2lmp_full.py`
- `.xyz` 文件名是否和脚本里写的一致
- `.xyz` 文件是否真的存在于当前目录

### LAMMPS 提示读不到 `.data` 文件

请检查：

- 是否已经先运行 `xyz2lmp_full.py`
- `in.zsm5_diffusion` 中的 `read_data` 文件名是否正确

### 分析脚本打不开 `diffusion_zsm5.txt`

请检查：

- 是否已经完成 LAMMPS 计算
- `fix ave/time` 是否确实写出了这个文件
- 当前目录是否正确

### 结果图看起来不对

常见原因包括：

- 拟合区间选得不好
- LAMMPS 的 `timestep` 与分析脚本里使用的不一致
- MSD 数据本身还没进入稳定扩散阶段

## 9. 使用时要特别注意的限制

这个项目目前适合“特定格式的数据和流程”，不适合直接拿来处理任意分子体系。

特别要注意以下限制：

- `xyz2lmp_full.py` 只认识 `Si`、`O` 和 `0`
- 乙烯模板是写死的
- 盒子尺寸是写死的
- 力场参数是写死在 `in.zsm5_diffusion` 里的
- 当前分析脚本默认处理的是 MSD 两列数据

如果体系、分子类型、原子类型或文件格式发生了较大变化，就不能只改文件名，通常还要改脚本逻辑。

## 10. 给第一次使用这个项目的人

如果你完全不懂原理，建议先不要急着改参数，先按默认流程跑通一遍：

1. 先确认 `.xyz` 文件在目录里
2. 运行 `python xyz2lmp_full.py`
3. 确认生成了 `zsm5_ethylene_full.data`
4. 运行 `lmp -in in.zsm5_diffusion`
5. 确认生成了 `diffusion_zsm5.txt`
6. 运行 `python plot_modifyed.py --save msd_analysis.png`

只要这 6 步能顺利走完，就说明这套工具基本可用。

之后再逐步修改：

- 输入文件名
- 盒子尺寸
- 模拟温度
- 运行步数
- 拟合区间

这样最不容易出错。
