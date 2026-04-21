import pandas as pd

def parse_gff(gff_file):
    """解析GFF文件，提取基因和区域信息"""
    genes = {}
    for line in open(gff_file):
        if line.startswith('#'):
            continue
        parts = line.strip().split('\t')
        scaffold = parts[0]
        feature_type = parts[2]
        start = int(parts[3])
        end = int(parts[4])
        strand = parts[6]
        attributes = dict([attr.split('=') for attr in parts[8].split(';') if '=' in attr])
        
        # 只筛选gene, exon, CDS, UTR等，忽略mRNA
        if feature_type in ['gene', 'exon', 'CDS', 'three_prime_UTR', 'five_prime_UTR']:
            if scaffold not in genes:
                genes[scaffold] = []
            genes[scaffold].append({
                'type': feature_type,
                'start': start,
                'end': end,
                'strand': strand,
                'ID': attributes.get('ID', '')
            })
    
    return genes

def is_within_region(pos, start, end):
    """判断位置是否在某个区域内"""
    return start <= pos <= end

def analyze_str_position(STR_data, gff_data):
    """分析STR的位置并标注其区域"""
    results = []
    for line in STR_data:
        fields = line.strip().split()
        scaffold = fields[0]
        start = int(fields[1])
        end = int(fields[2])
        
        if scaffold not in gff_data:
            results.append(line + " not_in_gff")
            continue

        # 判断STR是否在基因区域内
        gene_info = gff_data[scaffold]
        gene_found = False
        region_type = ''
        
        for region in gene_info:
            if is_within_region(start, region['start'], region['end']) or is_within_region(end, region['start'], region['end']):
                gene_found = True
                if region['type'] in ['CDS', 'five_prime_UTR', 'three_prime_UTR', 'exon']:
                    region_type = region['type']
                    break
                else:
                    region_type = 'intron'
                    break
        
        if gene_found:
            results.append(line + " " + region_type)
        else:
            # 判断是否在基因上游2KB
            promoter_region = False
            for region in gene_info:
                if region['type'] == 'gene':
                    gene_start = region['start']
                    gene_end = region['end']
                    gene_strand = region['strand']
                    
                    # 处理正链和负链
                    if gene_strand == '+':
                        if start >= (gene_start - 2000) and start < gene_start:
                            promoter_region = True
                    elif gene_strand == '-':
                        if end <= (gene_end + 2000) and end > gene_end:
                            promoter_region = True
                        
            if promoter_region:
                results.append(line + " promoter")
            else:
                results.append(line + " intergenic")
    
    return results

def save_results(results, output_file):
    """保存结果到新文件"""
    with open(output_file, 'w') as f:
        for result in results:
            f.write(result + "\n")

def main():
    # 文件路径
    str_file = "B.pyrosoma.genome.STR_with_chromosome_column.dat"
    gff_file = "B.pyrosoma.genome.gff"
    output_file = "STR_with_annotation.dat"
    
    # 读取STR文件
    with open(str_file) as f:
        STR_data = f.readlines()
    
    # 解析GFF文件
    gff_data = parse_gff(gff_file)
    
    # 分析STR位置
    results = analyze_str_position(STR_data, gff_data)
    
    # 保存结果
    save_results(results, output_file)
    print(f"结果已保存到 {output_file}")

if __name__ == "__main__":
    main()

