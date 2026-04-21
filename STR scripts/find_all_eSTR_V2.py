import pandas as pd
from scipy.stats import pearsonr

# 读取pSTR文件
pstr_df = pd.read_csv('pSTR.txt', sep='\t')

# 读取基因表达量文件
gene_df = pd.read_csv('gene_rna_seq.txt', sep='\t')

# 存储显著相关结果
significant_results = []

# 遍历pSTR文件中的每一行
for _, pstr_row in pstr_df.iterrows():
    chrom = pstr_row['chrom']
    start = pstr_row['start']
    end = pstr_row['end']
    
    # 提取该pSTR位点的表达量数据
    pstr_values = pstr_row[['DB-1', 'DB-2', 'DB-3', 'DB-5', 'JZ-1', 'JZ-2', 'JZ-3', 'JZ-4', 'JZ-5',
                            'WL-1', 'WL-2', 'WL-3', 'WL-4', 'WL-5', 'TZ-1', 'TZ-2', 'TZ-4', 'TZ-5',
                            'SN-1', 'SN-2', 'SN-3', 'SN-4', 'SN-5', 'MJ-2', 'MJ-3', 'HL-1', 'HL-3',
                            'HL-4', 'HL-5', 'TR-2', 'TR-3', 'TR-5']].values
    
    # 如果pSTR值列是常数，跳过该行
    if pstr_values.std() == 0:
        continue
    
    # 遍历基因表达量文件
    for _, gene_row in gene_df.iterrows():
        gene_id = gene_row['Geneid']
        
        # 提取该基因的表达量数据
        gene_values = gene_row[['DB-1', 'DB-2', 'DB-3', 'DB-5', 'JZ-1', 'JZ-2', 'JZ-3', 'JZ-4', 'JZ-5',
                                'WL-1', 'WL-2', 'WL-3', 'WL-4', 'WL-5', 'TZ-1', 'TZ-2', 'TZ-4', 'TZ-5',
                                'SN-1', 'SN-2', 'SN-3', 'SN-4', 'SN-5', 'MJ-2', 'MJ-3', 'HL-1', 'HL-3',
                                'HL-4', 'HL-5', 'TR-2', 'TR-3', 'TR-5']].values
        
        # 如果基因表达量列是常数，跳过该基因
        if gene_values.std() == 0:
            continue
        
        # 计算相关性和p值
        corr, p_value = pearsonr(pstr_values, gene_values)
        
        # 如果p值小于0.05，认为是显著相关
        if p_value < 0.05:
            significant_results.append({
                'chrom': chrom,
                'start': start,
                'end': end,
                'gene': gene_id,
                'correlation_coefficient': corr,
                'p_value': p_value
            })

# 将显著相关的结果保存到DataFrame
significant_df = pd.DataFrame(significant_results)

# 输出到文件
significant_df.to_csv('significant_pSTR_gene_correlation.txt', sep='\t', index=False)

print("显著相关的pSTR位点已经输出到文件 'significant_pSTR_gene_correlation.txt'.")

