import pandas as pd
import statsmodels.api as sm
import numpy as np
import scipy.stats as stats

# 读取数据
df = pd.read_csv("pSTR_length_expression_v2.txt", sep="\t")

# 提取STR编号、基因和基因特征
str_list = df.iloc[:, 0]
gene_list = df.iloc[:, 1]
gene_features = df.iloc[:, 2]

# 提取八个地区的数据
regions = ["DB", "HL", "JZ", "MJ", "SN", "TR", "TZ", "WL"]
length_cols = [f"{region}_length" for region in regions]
expression_cols = [f"{region}_expression" for region in regions]

# 存储结果
results = []

for i in range(len(df)):
    str_id = str_list[i]
    gene = gene_list[i]
    feature = gene_features[i]
    
    # 获取当前STR位点的length和expression数据
    lengths = df.iloc[i][length_cols].astype(float).values
    expressions = df.iloc[i][expression_cols].astype(float).values
    
    # 使用地区变量作为种群结构协变量
    pop_factors = np.arange(len(regions))  # 用索引表示不同地区

    # 跳过NaN值过多的情况
    if np.any(np.isnan(lengths)) or np.any(np.isnan(expressions)):
        print(f"Skipping {str_id} due to NaN values")
        continue
    
    # 检查是否所有length值都一样（无法做回归）
    if np.unique(lengths).size == 1:
        print(f"Skipping {str_id} due to constant length values")
        results.append([str_id, gene, feature, None, None, None, None, None])
        continue

    # 线性回归分析（包含地区索引作为协变量）
    X = np.column_stack((lengths, pop_factors))
    X = sm.add_constant(X)  # 添加截距项
    model = sm.OLS(expressions, X).fit()
    
    # 获取回归结果
    try:
        slope = model.params[1]  # 斜率
    except IndexError:
        print(f"Skipping {str_id} due to insufficient data for regression")
        results.append([str_id, gene, feature, None, None, None, None, None])
        continue

    intercept = model.params[0]  # 截距
    p_value = model.pvalues[1] if len(model.pvalues) > 1 else None  # p值
    r_squared = model.rsquared  # R²值
    correlation = np.corrcoef(lengths, expressions)[0, 1]  # 计算相关性

    # 存储结果
    results.append([str_id, gene, feature, slope, intercept, p_value, r_squared, correlation])

# 计算基因特征对length-expression关系的影响
feature_groups = pd.DataFrame(results, columns=["STR", "Gene", "Feature", "Slope", "Intercept", "P-value", "R-squared", "Correlation"])
features_unique = feature_groups["Feature"].dropna().unique()

# 仅对有效斜率数据进行ANOVA分析
valid_slopes = feature_groups.dropna(subset=["Slope"])
if len(valid_slopes) > 1 and len(features_unique) > 1:
    anova_pval = stats.f_oneway(*[valid_slopes[valid_slopes["Feature"] == f]["Slope"] for f in features_unique])[1]
    feature_groups["Feature_Impact_Pval"] = anova_pval
else:
    feature_groups["Feature_Impact_Pval"] = None  # 数据不足，无法进行ANOVA

# 计算不同基因特征对length-expression相关性的解释度
feature_explained_variance = feature_groups.groupby("Feature")["Correlation"].mean().reset_index()
feature_explained_variance.rename(columns={"Correlation": "Feature_Explained_Correlation"}, inplace=True)
feature_groups = feature_groups.merge(feature_explained_variance, on="Feature", how="left")

# 保存结果（使用tab分隔）
target_file = "STR_regression_results_V2.txt"
feature_groups.to_csv(target_file, sep="\t", index=False)
print(f"回归分析完成，结果已保存至 {target_file}")
