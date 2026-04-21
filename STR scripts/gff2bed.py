def gff_to_bed(gff_file, bed_file):
    with open(gff_file, 'r') as gff, open(bed_file, 'w') as bed:
        for line in gff:
            # 跳过注释行
            if line.startswith('#'):
                continue
            
            # 分割每一行
            fields = line.strip().split('\t')
            
            # 确保有9列
            if len(fields) < 9:
                continue

            chrom = fields[0]   # 序列名称（染色体）
            start = int(fields[3]) - 1  # GFF文件的起始位置是1-based，需要减去1转换为0-based
            end = int(fields[4])  # GFF文件的结束位置已经是1-based，无需调整
            strand = fields[6]  # 链（+ 或 -）

            # 提取基因名或其他信息作为特征名称
            attributes = fields[8]
            feature_name = None
            for attribute in attributes.split(';'):
                if attribute.startswith('ID='):
                    feature_name = attribute.split('=')[1]
                    break

            # 输出转换后的BED格式行
            if feature_name:
                bed.write(f"{chrom}\t{start}\t{end}\t{feature_name}\t.\t{strand}\n")
            else:
                bed.write(f"{chrom}\t{start}\t{end}\t.\t.\t{strand}\n")

# 示例用法
gff_file = 'B.pyrosoma.genome.gff'  # 替换为实际的GFF文件路径
bed_file = 'B.pyrosoma.genome.bed'         # 输出的BED文件路径
gff_to_bed(gff_file, bed_file)

