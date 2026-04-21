#!/usr/bin/env python3
# -*- coding: utf-8 -*-

estr_file = "pSTR_tab.txt"
gff_file = "B.pyrosoma.genome.gff"
out_file = "pSTR_annotated.txt"

# ------------------------
# 1. 读取 GFF 文件
# ------------------------
genes = []   # [scaffold, start, end, strand, gene_id]
features = []  # [scaffold, start, end, strand, feature_type, gene_id]

with open(gff_file) as f:
    for line in f:
        if line.startswith("#"): 
            continue
        arr = line.strip().split("\t")
        if len(arr) < 9:
            continue
        chrom, source, ftype, start, end, score, strand, phase, attr = arr
        start, end = int(start), int(end)

        # 获取 gene ID
        gene_id = "NA"
        for field in attr.split(";"):
            if field.startswith("ID="):
                gene_id = field[3:]
            elif field.startswith("Parent="):
                gene_id = field[7:]
        # 保存 gene
        if ftype == "gene":
            genes.append([chrom, start, end, strand, gene_id])
        # 保存功能区
        if ftype in ["CDS", "five_prime_UTR", "three_prime_UTR"]:
            if ftype == "five_prime_UTR":
                ftype = "5UTR"
            if ftype == "three_prime_UTR":
                ftype = "3UTR"
            features.append([chrom, start, end, strand, ftype, gene_id])

# ------------------------
# 2. 区间判断函数
# ------------------------
def in_region(pos, f_start, f_end):
    """判断一个点是否落在区间内"""
    return f_start <= pos <= f_end

# ------------------------
# 3. 读取 eSTR 并注释
# ------------------------
results = []
with open(estr_file) as f:
    header = f.readline()  # 跳过表头
    for line in f:
        chrom, start, end = line.strip().split()
        start, end = int(start), int(end)
        midpoint = (start + end) // 2  # 用中心点判断

        annotation = "intergenic"
        gene_id = "NA"

        # 先看是否在 CDS/UTR
        for (c, s, e, strand, ftype, gid) in features:
            if c == chrom and in_region(midpoint, s, e):
                annotation = ftype
                gene_id = gid
                break

        # 如果没有命中 CDS/UTR，检查是否在基因区内 → intron
        if annotation == "intergenic":
            for (c, s, e, strand, gid) in genes:
                if c == chrom and in_region(midpoint, s, e):
                    annotation = "intron"
                    gene_id = gid
                    break

        # 如果还没有命中，检查 promoter（基因上游 2kb）
        if annotation == "intergenic":
            for (c, s, e, strand, gid) in genes:
                if c != chrom:
                    continue
                if strand == "+":
                    promoter_start = max(0, s - 2000)
                    promoter_end = s - 1
                else:  # 负链
                    promoter_start = e + 1
                    promoter_end = e + 2000
                if in_region(midpoint, promoter_start, promoter_end):
                    annotation = "promoter"
                    gene_id = gid
                    break

        results.append([chrom, start, end, midpoint, gene_id, annotation])

# ------------------------
# 4. 输出结果
# ------------------------
with open(out_file, "w") as out:
    out.write("scaffold\tstart\tend\tmidpoint\tgene_id\tannotation\n")
    for r in results:
        out.write("\t".join(map(str, r)) + "\n")

print(f"✅ 注释完成（用 midpoint 判断），结果已保存到 {out_file}")

