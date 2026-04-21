import pandas as pd
import statsmodels.api as sm
from scipy.stats import pearsonr

# 输入文件
env_file = "26_sample_huanjing.txt"
str_file = "26_caiyangdian_all_STR_meanLegth.txt"
out_file = "STR_env_linear_regression_with_corr.txt"

# 读入数据
env_df = pd.read_csv(env_file, sep="\t")
str_df = pd.read_csv(str_file, sep="\t")

# 环境因子：以采样点为索引
env_data = env_df.set_index("regsion")

results = []

# 找到两个文件都共有的样本列
common_samples = list(set(env_data.index) & set(str_df.columns))
common_samples.sort()  # 排序，保持一致

print("共有样本点：", common_samples)

for idx, row in str_df.iterrows():
    chrom, start, end = row["chrom"], row["start"], row["end"]

    # 取出共有样本的 STR 长度
    str_values = row[common_samples].astype(float)

    for factor in env_data.columns:
        X = env_data.loc[common_samples, factor].astype(float)
        y = str_values.loc[common_samples]

        if len(set(y)) <= 1:
            continue

        # 回归
        X_const = sm.add_constant(X)
        model = sm.OLS(y, X_const).fit()

        beta = model.params[factor]
        pval = model.pvalues[factor]
        r2 = model.rsquared

        # Pearson 相关系数
        corr, _ = pearsonr(X, y)

        results.append([chrom, start, end, factor, beta, pval, r2, corr])

res_df = pd.DataFrame(results, 
                      columns=["chrom", "start", "end", "env_factor", 
                               "beta", "p_value", "R2", "correlation"])
res_df.to_csv(out_file, sep="\t", index=False)

print(f"分析完成！结果已保存到 {out_file}")

