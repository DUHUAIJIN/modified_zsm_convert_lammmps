import sys
import numpy as np
# Version 1.1: Optimized for ZSM-5 structure
# --- 1. 参数设置 ---
input_file = "Rank_0_Model_ZSM5_lx_20_ly_10_lz_12_epsilon_0.3920.xyz"
output_file = "zsm5_ethylene_full.data"

# 盒子尺寸 (根据你的确认)
xlo, xhi = 0.0, 451.4
ylo, yhi = 0.0, 199.2
zlo, zhi = 0.0, 161.04

# --- 2. 定义乙烯分子的模板 (相对于中心 0,0,0) ---
# 这是一个标准的乙烯构型 (单位: Angstrom)
# 顺序: C1, C2, H1, H2, H3, H4
ethylene_coords = np.array([
    [0.6695, 0.0000, 0.0000],  # C1
    [-0.6695, 0.0000, 0.0000],  # C2
    [1.2320, 0.9289, 0.0000],  # H1 (连 C1)
    [1.2320, -0.9289, 0.0000],  # H2 (连 C1)
    [-1.2320, 0.9289, 0.0000],  # H3 (连 C2)
    [-1.2320, -0.9289, 0.0000]  # H4 (连 C2)
])

# 乙烯的拓扑结构 (原子索引偏移量, 从0开始)
# 键 (Bond): Type 1=C=C, Type 2=C-H
bonds_template = [
    (1, 0, 1),  # C1-C2 (Type 1)
    (2, 0, 2),  # C1-H1 (Type 2)
    (2, 0, 3),  # C1-H2
    (2, 1, 4),  # C2-H3
    (2, 1, 5)  # C2-H4
]

# 角 (Angle): Type 1=H-C-C, Type 2=H-C-H
angles_template = [
    (1, 2, 0, 1),  # H1-C1-C2 (Type 1)
    (1, 3, 0, 1),  # H2-C1-C2
    (1, 4, 1, 0),  # H3-C2-C1
    (1, 5, 1, 0),  # H4-C2-C1
    (2, 2, 0, 3),  # H1-C1-H2 (Type 2)
    (2, 4, 1, 5)  # H3-C2-H4
]

# 二面角 (Dihedral): Type 1 (OPLS)
dihedrals_template = [
    (1, 2, 0, 1, 4),  # H1-C1-C2-H3
    (1, 2, 0, 1, 5),  # H1-C1-C2-H4
    (1, 3, 0, 1, 4),  # H2-C1-C2-H3
    (1, 3, 0, 1, 5)  # H2-C1-C2-H4
]

# --- 3. 读取和处理 ---
atoms_output = []  # 存储所有原子数据字符串
bonds_output = []  # 存储键
angles_output = []  # 存储角
dihedrals_output = []  # 存储二面角

atom_id_counter = 1
bond_id_counter = 1
angle_id_counter = 1
dihedral_id_counter = 1
mol_id_counter = 1  # 分子ID

# 计数器
counts = {"C": 0, "H": 0, "Si": 0, "O": 0}

print("正在处理，请稍候...")

with open(input_file, 'r') as f:
    lines = f.readlines()

# 跳过前2行
for line in lines[2:]:
    parts = line.split()
    if len(parts) < 4: continue

    element = parts[0]
    # 坐标解析
    x, y, z = float(parts[1]), float(parts[2]), float(parts[3])

    if element == '0':  # 发现乙烯中心！
        # 扩展为 6 个原子
        current_mol_id = mol_id_counter
        base_atom_id = atom_id_counter  # 这一组分子的起始原子ID

        # 1. 添加原子 (Type 1=C, Type 2=H)
        for i, coord in enumerate(ethylene_coords):
            # 新坐标 = 中心坐标 + 模板偏移
            nx, ny, nz = x + coord[0], y + coord[1], z + coord[2]

            if i < 2:  # 前两个是 C
                atype = 1
                charge = -0.230  # OPLS 乙烯C电荷
                counts["C"] += 1
            else:  # 后四个是 H
                atype = 2
                charge = 0.115  # OPLS 乙烯H电荷
                counts["H"] += 1

            atoms_output.append(f"{atom_id_counter} {current_mol_id} {atype} {charge:.4f} {nx:.4f} {ny:.4f} {nz:.4f}")
            atom_id_counter += 1

        # 2. 添加拓扑 (利用 base_atom_id 进行偏移)
        for b_type, idx1, idx2 in bonds_template:
            bonds_output.append(f"{bond_id_counter} {b_type} {base_atom_id + idx1} {base_atom_id + idx2}")
            bond_id_counter += 1

        for a_type, idx1, idx2, idx3 in angles_template:
            angles_output.append(
                f"{angle_id_counter} {a_type} {base_atom_id + idx1} {base_atom_id + idx2} {base_atom_id + idx3}")
            angle_id_counter += 1

        for d_type, idx1, idx2, idx3, idx4 in dihedrals_template:
            dihedrals_output.append(
                f"{dihedral_id_counter} {d_type} {base_atom_id + idx1} {base_atom_id + idx2} {base_atom_id + idx3} {base_atom_id + idx4}")
            dihedral_id_counter += 1

        mol_id_counter += 1

    elif element == 'Si':
        # 骨架 Si (Type 3), 刚体不需要 mol_id, 设为 0 或独立
        atoms_output.append(f"{atom_id_counter} {mol_id_counter} 3 0.0 {x} {y} {z}")
        atom_id_counter += 1
        mol_id_counter += 1  # 每个骨架原子作为独立分子，方便管理
        counts["Si"] += 1

    elif element == 'O':
        # 骨架 O (Type 4)
        atoms_output.append(f"{atom_id_counter} {mol_id_counter} 4 0.0 {x} {y} {z}")
        atom_id_counter += 1
        mol_id_counter += 1
        counts["O"] += 1

# --- 4. 写入文件 ---
with open(output_file, 'w') as f:
    f.write(f"LAMMPS data file for ZSM-5 + Ethylene validation\n\n")
    f.write(f"{len(atoms_output)} atoms\n")
    f.write(f"{len(bonds_output)} bonds\n")
    f.write(f"{len(angles_output)} angles\n")
    f.write(f"{len(dihedrals_output)} dihedrals\n\n")

    f.write(f"4 atom types\n")
    f.write(f"2 bond types\n")
    f.write(f"2 angle types\n")
    f.write(f"1 dihedral types\n\n")

    f.write(f"{xlo} {xhi} xlo xhi\n")
    f.write(f"{ylo} {yhi} ylo yhi\n")
    f.write(f"{zlo} {zhi} zlo zhi\n\n")

    f.write("Masses\n\n")
    f.write("1 12.011 # C_ethylene\n")
    f.write("2 1.008  # H_ethylene\n")
    f.write("3 28.086 # Si_zeolite\n")
    f.write("4 15.999 # O_zeolite\n\n")

    f.write("Atoms # full\n\n")
    f.write("\n".join(atoms_output) + "\n\n")

    if bonds_output:
        f.write("Bonds\n\n")
        f.write("\n".join(bonds_output) + "\n\n")

    if angles_output:
        f.write("Angles\n\n")
        f.write("\n".join(angles_output) + "\n\n")

    if dihedrals_output:
        f.write("Dihedrals\n\n")
        f.write("\n".join(dihedrals_output) + "\n\n")

print(f"完成！生成了 {output_file}")
print(f"统计: {counts['C'] // 2} 个乙烯分子 (生成的 C={counts['C']}, H={counts['H']})")
print(f"骨架: Si={counts['Si']}, O={counts['O']}")



