import re

# 输入文件
input_file = "B.pyrosoma.genome.all.dat"
# 输出文件
output_file = "filtered_output_with_sequence.dat"

# 打开文件进行读取
with open(input_file, 'r') as infile, open(output_file, 'w') as outfile:
    sequence_found = False
    
    for line in infile:
        # 如果是 Sequence 行
        if line.startswith("Sequence:"):
            # 写入 Sequence 行
            outfile.write(line)
            sequence_found = True
        elif sequence_found:
            # 分割数据行
            columns = line.split()
            if len(columns) > 2:
                # 判断第三列是否在1到6之间
                try:
                    third_column = float(columns[2])
                    if 1 <= third_column <= 6:
                        # 将符合条件的数据行写入输出文件
                        outfile.write(line)
                except ValueError:
                    pass  # 如果转换第三列为数字时出错，跳过此行

print(f"筛选完成！结果已保存至 {output_file}")

