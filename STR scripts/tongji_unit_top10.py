#!/usr/bin/env python3
from collections import Counter

def main():
    # 指定文件名
    filename = "B.pyrosoma.genome.STR_with_chromosome_column.dat"
    
    # 创建一个 Counter 对象用于统计第15列的字母组合
    counter = Counter()
    
    # 逐行读取文件内容
    with open(filename, 'r') as f:
        for line in f:
            # 去除空白字符，跳过空行
            if not line.strip():
                continue
            
            # 按空白符分割每一行数据
            parts = line.strip().split()
            
            # 确保数据行有至少 15 列
            if len(parts) < 15:
                continue
            
            # 获取第 15 列（索引 14）
            letter_combination = parts[14]
            
            # 统计字母组合的出现次数
            counter[letter_combination] += 1
    
    # 获取出现次数最多的前 10 个字母组合
    top10 = counter.most_common(10)
    
    # 输出结果
    print("Top 10 最常见的字母组合及其出现次数：")
    for combo, count in top10:
        print(f"{combo}: {count}")

if __name__ == "__main__":
    main()

