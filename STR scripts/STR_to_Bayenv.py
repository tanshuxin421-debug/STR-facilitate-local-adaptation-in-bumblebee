import gzip
from collections import defaultdict, Counter

#-------------------
# 输入文件
#-------------------
vcf_file = "pyrosomasHiSTRDeleteLowDepthSameCol.Filtered.vcf.gz"
pop_file = "sample-site1.txt"
output_file = "bayenv_snpsfile.txt"
missing_code = None

#-------------------
# 读取 population 信息
#-------------------
sample_to_pop = {}
pop_list = []

with open(pop_file) as f:
    next(f)
    for line in f:
        s, p = line.strip().split()
        sample_to_pop[int(s)] = p
        if p not in pop_list:
            pop_list.append(p)

pop_to_idx = defaultdict(list)

#-------------------
# 解析 VCF 头部，找到样本列号
#-------------------
with gzip.open(vcf_file, 'rt') as f:
    for line in f:
        if line.startswith("#CHROM"):
            header = line.strip().split("\t")
            sample_names = header[9:]
            for idx, name in enumerate(sample_names):
                sid = int(name)
                pop = sample_to_pop[sid]
                pop_to_idx[pop].append(9 + idx)
            break

#-------------------
# 安全的 GT 解析器
#-------------------
def parse_GT(gt):
    """以最高容错精度解析 HipSTR GT 字段，返回两个 allele 或 None"""

    if gt is None:
        return None, None

    # 提取 GT 主字段：“A|B:...” → "A|B"
    if ":" in gt:
        gt = gt.split(":")[0]

    # 缺失格式
    if gt in ["./.", ".|.", ".", "./", ".|"]:
        return None, None

    # 统一分隔符
    gt = gt.replace("|", "/")

    parts = gt.split("/")

    # 必须是两个等位基因
    if len(parts) != 2:
        return None, None

    # 转换为整数失败也视为缺失
    try:
        return int(parts[0]), int(parts[1])
    except:
        return None, None

#-------------------
# 主解析程序
#-------------------
with gzip.open(vcf_file, 'rt') as f, open(output_file, "w") as out:

    for line in f:
        if line.startswith("#"):
            continue

        fields = line.strip().split("\t")
        fmt = fields[8].split(":")
        GT_index = fmt.index("GT")

        # 收集所有 allele
        allele_list = []
        for sample_field in fields[9:]:
            arr = sample_field.split(":")
            if GT_index >= len(arr):
                continue
            a1, a2 = parse_GT(arr[GT_index])
            if a1 is not None:
                allele_list.extend([a1, a2])

        if len(allele_list) == 0:
            continue

        # 选出现频率最高的两个 allele
        cnt = Counter(allele_list)
        common_two = [x for x, _ in cnt.most_common(2)]
        if len(common_two) < 2:
            continue

        major, minor = common_two[0], common_two[1]

        # 汇总每个群体
        pop_major, pop_minor = [], []

        for pop in pop_list:
            major_c = 0
            minor_c = 0
            for idx in pop_to_idx[pop]:
                arr = fields[idx].split(":")
                if GT_index >= len(arr):
                    continue
                a1, a2 = parse_GT(arr[GT_index])
                for a in (a1, a2):
                    if a == major:
                        major_c += 1
                    elif a == minor:
                        minor_c += 1
            pop_major.append(str(major_c))
            pop_minor.append(str(minor_c))

        out.write("\t".join(pop_major) + "\n")
        out.write("\t".join(pop_minor) + "\n")

