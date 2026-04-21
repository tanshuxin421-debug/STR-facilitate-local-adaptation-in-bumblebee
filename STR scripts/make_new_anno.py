# 输入文件路径
input_file = 'T2T_STR_with_annotation.dat'
output_file = 'processed_T2T_STR_with_annotation.dat'

# 打开并读取输入文件
with open(input_file, 'r') as infile:
    lines = infile.readlines()

# 打开输出文件准备写入
with open(output_file, 'w') as outfile:
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        
        # 处理当前行的列（将空格替换为 Tab）
        columns = line.split()
        
        # 如果当前行的下一行是注释行（即文本行），则将其移到当前行的最后
        if i + 1 < len(lines) and not lines[i + 1].strip().replace('.', '', 1).isdigit():
            annotation = lines[i + 1].strip()  # 获取注释行
            columns.append(annotation)  # 将注释添加到当前行的最后

            # 跳过下一行，因为它已经被处理了
            i += 1

        # 将列数据用 Tab 分隔并写入输出文件
        outfile.write("\t".join(columns) + "\n")
        i += 1

print(f"Processing completed. The results are saved in '{output_file}'.")

