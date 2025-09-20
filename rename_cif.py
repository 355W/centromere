import os,shutil
def rename_cif_files(source_dir,out_dir,ID):
    second_dir = os.path.join(source_dir, ID)
    out_dir = os.path.join(out_dir, ID)
    os.makedirs(out_dir, exist_ok=True)

    for second_level_dir in os.listdir(second_dir):
        print(second_level_dir)
        for filename in os.listdir(os.path.join(second_dir, second_level_dir)):
            if filename.startswith('fold_') and filename.endswith('_model_0.cif'):
                parts = filename.split('_')
                new_name = f"{parts[1]}_{parts[2]}"
                new_name = new_name.upper()
                new_name = new_name + '.cif'
                source_path = os.path.join(second_dir, second_level_dir, filename)
                target_path = os.path.join(out_dir, new_name)
                try:
                    shutil.copy(source_path, target_path)
                    print(f"成功复制: {source_path} -> {target_path}")

                except Exception as e:
                    print(f"复制失败: {e}")

source_dir = r'D:\学习资料\大创\model\MoLPC-master\database\subcomplex'
out_dir = r'D:\学习资料\大创\model\MoLPC-master\data\mmCIF'
ID = '5LSK'
rename_cif_files(source_dir,out_dir,ID)