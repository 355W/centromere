from Bio.PDB import MMCIFParser, PDBIO
import os

# 创建解析器和写入器
parser = MMCIFParser()
io = PDBIO()

# 输入和输出目录
mmcif_dir = r"D:\学习资料\大创\model\MoLPC-master\data\mmCIF"
id = '5LSK'
pdb_dir = r"D:\学习资料\大创\model\MoLPC-master\content"

mmcif_dir = os.path.join(mmcif_dir, id)
pdb_dir = os.path.join(pdb_dir, id)
os.makedirs(pdb_dir, exist_ok=True)

for filename in os.listdir(mmcif_dir):
    if filename.endswith(".cif"):
        # 构建完整路径
        cif_path = os.path.join(mmcif_dir, filename)
        # 生成输出文件名（将.cif替换为.pdb）
        pdb_filename = filename.replace(".cif", ".pdb")
        pdb_path = os.path.join(pdb_dir, pdb_filename)

        # 解析mmCIF文件
        structure = parser.get_structure("structure", cif_path)

        # 保存为PDB文件
        io.set_structure(structure)
        io.save(pdb_path)

        print(f"Converted: {filename} -> {pdb_filename}")
