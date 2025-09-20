def find_protein_fragment(full_sequence, fragment):
    """
    在完整蛋白质序列中查找片段的起始和终点位置

    参数:
    full_sequence: 完整的蛋白质序列字符串
    fragment: 要查找的蛋白质片段字符串

    返回:
    如果找到，返回(起始位置, 终点位置)，否则返回None
    """
    # 查找片段在完整序列中的起始位置
    start_index = full_sequence.find(fragment)

    # 如果找到
    if start_index != -1:
        end_index = start_index + len(fragment) - 1
        return (start_index, end_index)
    else:
        return None


# 使用示例
full_protein = "GPLGSMAASGLDHLKNGYRRRFCRPSRARDINTEQGQNVLEILQDCFEEKSLANDFSTNSTKSVPNSTRKIKDTCI"
fragment = "LDHLKNGYRRRFC"

result = find_protein_fragment(full_protein, fragment)
if result:
    start, end = result
    print(f"片段在完整序列中的位置: 起点={start+1}, 终点={end+1}")
    print(f"验证: {full_protein[start:end + 1]}")
else:
    print("未找到片段")