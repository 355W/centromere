import os
import glob
import numpy as np
from collections import defaultdict
from Bio.PDB import MMCIFParser


def process_cif_file(cif_path, output_dir, id_name):
    """
    处理单个 CIF 文件，提取 pLDDT 并保存为 NPY 格式

    参数:
        cif_path (str): CIF 文件的路径
        output_dir (str): 输出目录
        id_name (str): 复合体ID（用于命名输出文件）
    """
    # 从文件名提取真实链标识符（例如从 "complex_UR.cif" 提取 "UR"）
    base_name = os.path.basename(cif_path)
    real_chains_str = base_name.split('_')[1].split('.')[0]
    real_chains = list(real_chains_str)  # 转换为列表 ['U', 'R']

    print(f"处理文件: {base_name}")
    print(f"检测到的真实链: {real_chains}")

    # 解析 CIF 文件
    parser = MMCIFParser(QUIET=True)
    try:
        structure = parser.get_structure('structure', cif_path)
        model = structure[0]
    except Exception as e:
        print(f"解析文件 {cif_path} 时出错: {e}")
        return

    # 获取文件中所有链的ID（按字母顺序排列）
    file_chain_ids = sorted([chain.id for chain in model])
    print(f"文件中的链ID (字母顺序): {file_chain_ids}")

    # 检查链数量是否匹配
    if len(real_chains) != len(file_chain_ids):
        print(f"警告: 文件 {base_name} 中检测到 {len(file_chain_ids)} 条链，但文件名表明应有 {len(real_chains)} 条链")
        return

    # 创建映射: 文件链ID -> 真实链ID
    chain_mapping = {}
    for file_chain_id, real_chain_id in zip(file_chain_ids, real_chains):
        chain_mapping[file_chain_id] = real_chain_id

    print(f"链映射: {chain_mapping}")

    # 收集每个残基的所有原子 pLDDT
    residue_plddt_dict = defaultdict(lambda: defaultdict(list))

    for chain in model:
        file_chain_id = chain.id
        real_chain_id = chain_mapping[file_chain_id]

        for residue in chain:
            # 跳过非标准残基（水、离子等）
            if residue.id[0] != " ":
                continue

            residue_seq_id = residue.id[1]
            for atom in residue:
                atom_plddt = atom.bfactor  # pLDDT 存储在 bfactor 属性中
                residue_plddt_dict[real_chain_id][residue_seq_id].append(atom_plddt)

    # 计算每个残基的平均 pLDDT，并按真实链顺序拼接
    chain_plddt_arrays = {}

    for real_chain_id in real_chains:  # 按照文件名中的顺序
        if real_chain_id not in residue_plddt_dict:
            print(f"警告: 链 {real_chain_id} 在 residue_plddt_dict 中未找到")
            continue

        residue_means = []
        # 获取该链的所有残基序号并排序
        sorted_residues = sorted(residue_plddt_dict[real_chain_id].keys())
        for res_id in sorted_residues:
            mean_plddt = np.mean(residue_plddt_dict[real_chain_id][res_id])
            residue_means.append(mean_plddt)

        chain_plddt_arrays[real_chain_id] = np.array(residue_means)
        print(f"链 {real_chain_id} 有 {len(residue_means)} 个残基")

    # 按照真实链的顺序拼接数组
    full_plddt_array = np.concatenate([chain_plddt_arrays[chain_id] for chain_id in real_chains])

    # 生成输出文件名
    source_name = f"{id_name}_{real_chains_str}"
    output_path = os.path.join(output_dir, f"{source_name}.npy")

    # 保存为 .npy 文件
    np.save(output_path, full_plddt_array)
    print(f"已保存: {output_path}")
    print(f"数组形状: {full_plddt_array.shape}\n")


# 在 PyCharm 中直接设置这些参数
if __name__ == "__main__":
    # 设置参数 - 在这里修改为您实际的路径和ID
    INPUT_DIR = "data/mmCIF"  # 包含CIF文件的目录
    COMPLEX_ID = "5LSK"  # 复合体ID
    OUTPUT_DIR = "content/" + COMPLEX_ID + "/plddt"  # 输出NPY文件的目录
    # 创建输出目录（如果不存在）
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    INPUT_DIR = os.path.join(INPUT_DIR, COMPLEX_ID)
    # 获取所有CIF文件
    cif_files = glob.glob(os.path.join(INPUT_DIR, COMPLEX_ID+"_*.cif"))
    print(f"找到 {len(cif_files)} 个CIF文件")

    # 处理每个文件
    for cif_file in cif_files:
        process_cif_file(cif_file, OUTPUT_DIR, COMPLEX_ID)

    print("所有文件处理完成!")