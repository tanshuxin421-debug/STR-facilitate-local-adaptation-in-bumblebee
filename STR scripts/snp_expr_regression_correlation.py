import pandas as pd
import statsmodels.api as sm
from scipy.stats import pearsonr
import warnings

# 可选：屏蔽 warning 输出（安静执行）
warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)

input_file = "snp_with_expression_merged.txt"
output_file = "snp_expression_full_analysis_optimized.txt"

results = []

with open(input_file, 'r') as f:
    for line in f:
        line = line.strip()
        if not line:
            continue
        parts = line.split('\t')

        # 最少结构判断（防止空行或极短行）
        if len(parts) < 6:
            continue

        try:
            chr_name = parts[0]
            pos = parts[1]

            # 识别 gene_id 所在列
            gene_idx = None
            for i in range(2, len(parts)):
                if parts[i].startswith("Bombus_"):
                    gene_idx = i
                    break

            if gene_idx is None:
                print(f"⚠️ 无法识别 gene_id：{line[:50]}...")
                continue

            snp_values = list(map(float, parts[2:gene_idx]))
            gene_id = parts[gene_idx]
            expr_values = list(map(float, parts[gene_idx + 1:]))

            # 自动对齐
            min_len = min(len(snp_values), len(expr_values))
            snp_values = snp_values[:min_len]
            expr_values = expr_values[:min_len]

            # 跳过少于3个样本 or 常数列
            if min_len < 3:
                continue
            if len(set(snp_values)) == 1 or len(set(expr_values)) == 1:
                continue

            # Pearson 相关性
            corr, corr_p = pearsonr(snp_values, expr_values)

            # 线性回归
            X = sm.add_constant(snp_values)
            y = expr_values
            model = sm.OLS(y, X).fit()
            beta = model.params[1]
            reg_p = model.pvalues[1]
            r_squared = model.rsquared

            # 结果记录
            results.append([
                chr_name, pos, gene_id, min_len,
                beta, r_squared, reg_p,
                corr, corr_p
            ])

        except Exception as e:
            print(f"❌ 错误处理行: {line[:60]}... -> {e}")
            continue

# 保存输出
df = pd.DataFrame(results, columns=[
    "CHR", "POS", "Gene_ID", "N_Pairs",
    "Beta", "R_squared", "Regression_P",
    "Correlation", "Corr_P"
])
df.to_csv(output_file, sep="\t", index=False)

print(f"✅ 分析完成，输出有效 SNP-gene 对：{len(df)} 条")
print(f"📄 输出文件：{output_file}")

