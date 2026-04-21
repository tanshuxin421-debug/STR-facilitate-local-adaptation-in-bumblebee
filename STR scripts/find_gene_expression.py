import pandas as pd

# 读取两个文件
estr_df = pd.read_csv("eSTR_with_repeat_info.txt", sep="\t")
expr_df = pd.read_csv("gene_rna_seq.txt", sep="\t")

# 确保命名一致（匹配字段为 gene ↔ Geneid）
expr_df = expr_df.rename(columns={'Geneid': 'gene'})

# 合并：以 gene 为键
merged_df = pd.merge(estr_df, expr_df, on='gene', how='left')

# 输出到新文件
merged_df.to_csv("eSTR_with_repeat_repeat_expr.txt", sep="\t", index=False)

print("✅ 成功！新文件包含重复次数 + 表达量数据，已保存为 eSTR_with_repeat_repeat_expr.txt")

