input_file = "hipstr_all_tr_regions.bed"
output_file = "hipstr_9_tr_regions.bed"

with open(input_file, "r") as infile, open(output_file, "w") as outfile:
    for line in infile:
        columns = line.strip().split()  # 使用空白字符分割列
        if len(columns) >= 4 and columns[3].isdigit():  # 确保至少有4列且第四列是数字
            period = int(columns[3])
            if period <= 9:
                outfile.write(line)  # 符合条件的行写入新文件

print(f"筛选完成，结果已保存至 {output_file}")

