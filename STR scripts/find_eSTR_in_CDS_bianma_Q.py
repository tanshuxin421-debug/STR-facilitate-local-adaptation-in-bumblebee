import csv
import re

# 反向互补函数
complement = str.maketrans('ACGT', 'TGCA')

def reverse_complement(seq):
    return seq.upper().translate(complement)[::-1]

# 匹配连续的 CAA/CAG 重复（最少重复2次）
pattern_cag = re.compile(r'(CAA|CAG){2,}', re.IGNORECASE)

# 加载 TR 数据：键为 (scaffold, start) → repeat_seq
tr_data = {}

with open("B.pyrosoma.genome.all_TR_with_chromosome_column.dat", "r") as tr_file:
    for line in tr_file:
        parts = line.strip().split()
        if len(parts) < 15:
            continue
        scaffold = parts[0]
        start = int(parts[1])
        repeat_seq = parts[-1]
        tr_data[(scaffold, start)] = repeat_seq

# 处理主文件并输出
input_file = "eSTR_in_CDS_uniq_with_strand.txt"
output_file = "eSTR_CDS_repeat_and_flag.txt"

# 统计
pos_count = 0
neg_count = 0

with open(input_file, "r") as infile, open(output_file, "w", newline='') as outfile:
    reader = csv.reader(infile, delimiter="\t")
    writer = csv.writer(outfile, delimiter="\t")

    for row in reader:
        scaffold = row[0]
        start = int(row[1])
        strand = row[4]
        repeat_seq = tr_data.get((scaffold, start), "NA")
        motif_flag = "NA"

        if repeat_seq != "NA":
            seq_to_check = repeat_seq
            if strand == "-":
                seq_to_check = reverse_complement(repeat_seq)
            if pattern_cag.search(seq_to_check):
                motif_flag = "YES"
                if strand == "+":
                    pos_count += 1
                elif strand == "-":
                    neg_count += 1
            else:
                motif_flag = "NO"

        row.append(repeat_seq)
        row.append(motif_flag)
        writer.writerow(row)

print("✅ 处理完成：", output_file)
print(f"📊 正链（+）匹配 CAA/CAG 重复：{pos_count} 条")
print(f"📊 负链（-）匹配 CAA/CAG（经反向互补）：{neg_count} 条")

