import pandas as pd

# 读取两个表格
estr_df = pd.read_csv("eSTR_min_with_seq_ATCG.txt", sep="\t")
repeat_df = pd.read_csv("all_str_repeat_times.txt", sep="\t")

# 统一列名以便合并（确保三列名一致）
repeat_df = repeat_df.rename(columns={
    'chrom': 'STR_scaffold',
    'start': 'start',
    'end': 'end'
})

# 确保 start/end 为整数类型（有些可能被识别成 float）
estr_df[['start', 'end']] = estr_df[['start', 'end']].astype(int)
repeat_df[['start', 'end']] = repeat_df[['start', 'end']].astype(int)

# 合并：以 scaffold + start + end 为键进行 inner join（只保留能匹配到的）
merged_df = pd.merge(estr_df, repeat_df, on=['STR_scaffold', 'start', 'end'], how='inner')

# 输出新文件
merged_df.to_csv("eSTR_with_repeat_info.txt", sep="\t", index=False)

print("✅ 匹配完成，已保存到：eSTR_with_repeat_info.txt")

