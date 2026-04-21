def calculate_gene_length(gff_file):
    """计算所有基因的长度并加和"""
    total_gene_length = 0
    with open(gff_file) as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            feature_type = parts[2]
            if feature_type == 'gene':
                start = int(parts[3])
                end = int(parts[4])
                total_gene_length += (end - start + 1)
    return total_gene_length

# 文件路径
gff_file = "B.pyrosoma.genome.gff"  # 请替换为您实际的文件路径

# 计算基因长度总和
total_length = calculate_gene_length(gff_file)
print(f"所有基因的总长度为: {total_length}")

