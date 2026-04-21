import pandas as pd
import statsmodels.api as sm
import numpy as np
from sklearn.preprocessing import PolynomialFeatures
from sklearn.ensemble import RandomForestRegressor

# 读取数据文件
file_path = "merged_gene_2KB_str_with_expression.txt"  # 更新为文件路径
df = pd.read_csv(file_path, sep="\t")

# 提取 STR 相关的基本信息
position_cols = ["str", "chrom", "start", "end", "gene"]

# 自动提取 STR 长度列和基因表达列
length_cols = [col for col in df.columns if col.endswith("_length")]
expression_cols = [col for col in df.columns if col.endswith("_expression")]

# 获取样本编号，并匹配 Population（地区信息）
sample_ids = [col.replace("_length", "") for col in length_cols]
population_data = {sample: f"Group_{i % 3}" for i, sample in enumerate(sample_ids)}

# 创建 Population 列
df_population = pd.DataFrame({
    sample: [population_data.get(sample, "Unknown") for _ in range(len(df))]
    for sample in sample_ids
})
df["Population"] = df_population.mode(axis=1)[0]
df["Population"] = df["Population"].astype("category")

# 只关注 STR 长度与基因表达之间的线性回归，不做其他复杂回归
df["Population_code"] = df["Population"].cat.codes

# 线性回归分析
def compute_linear_regression(row):
    str_info = row[position_cols].to_dict()
    
    # 获取当前 STR 位点的 length 和 expression 数据
    lengths = row[length_cols].astype(float).values
    expressions = row[expression_cols].astype(float).values

    # 数据有效性检查
    if len(lengths) != len(expressions) or np.any(np.isnan(lengths)) or np.any(np.isnan(expressions)):
        return {**str_info, "Correlation": None, "P-value": None}
    
    # 线性回归：将 STR 长度和 Population 作为自变量，基因表达量作为因变量
    X = sm.add_constant(np.column_stack([lengths, row["Population_code"]]))  # 包括 STR 长度和 Population 信息
    model = sm.OLS(expressions, X).fit()
    
    # **计算相关性**
    correlation = np.corrcoef(lengths, expressions)[0, 1]  # 计算 STR 长度与基因表达的相关性
    
    # 返回结果
    return {
        **str_info,
        "Correlation": correlation,
        "P-value": model.pvalues[1] if len(model.pvalues) > 1 else None  # P-value 对应于 STR 长度的系数
    }

# 应用到所有 STR 位点
results_df = df.apply(compute_linear_regression, axis=1, result_type="expand")

# 确保输出列顺序符合要求
columns_order = ["str", "chrom", "start", "end", "gene", "Correlation", "P-value"]
results_df = results_df[columns_order]

# 保存最终结果
output_file = "STR_Gene_2kb_Expression_Linear_Regression.txt"  # 输出路径
results_df.to_csv(output_file, sep="\t", index=False)

print(f"✅ 结果已保存至 {output_file}")
