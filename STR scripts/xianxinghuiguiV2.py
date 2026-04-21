import pandas as pd
import statsmodels.api as sm
from sklearn.preprocessing import StandardScaler

# 读取数据
file = "normalized_result.txt"
df = pd.read_csv(file, sep="\t", header=None)
df.columns = ["Name", "RepeatCount", "Distance", "Expression", "GeneID"]

# 转换为数值类型
df["RepeatCount"] = pd.to_numeric(df["RepeatCount"], errors='coerce')
df["Distance"] = pd.to_numeric(df["Distance"], errors='coerce')
df["Expression"] = pd.to_numeric(df["Expression"], errors='coerce')

# 去掉缺失值
df.dropna(subset=["RepeatCount", "Distance", "Expression"], inplace=True)

# 标准化：对 RepeatCount 和 Distance
scaler = StandardScaler()
X_raw = df[["RepeatCount", "Distance"]]
X_scaled = scaler.fit_transform(X_raw)

# 加入常数项（截距）
X = sm.add_constant(X_scaled)
y = df["Expression"]

# 回归模型
model = sm.OLS(y, X).fit()

# 输出回归结果
print(model.summary())

