import pandas as pd
import numpy as np
from scipy.stats import pearsonr

# Load data
gene_rna_df = pd.read_csv('gene_rna_seq.txt', sep='\t', index_col=0)
pSTR_df = pd.read_csv('pSTR.txt', sep='\t', index_col=None)

# Initialize a list to hold results
results = []

# Loop through each pSTR site
for idx, pstr_row in pSTR_df.iterrows():
    pstr_chrom = pstr_row['chrom']  # Get the chrom info
    pstr_start = pstr_row['start']
    pstr_end = pstr_row['end']
    
    # Select the pSTR values for all individuals, and ensure all are numeric
    pstr_values = pd.to_numeric(pstr_row[3:], errors='coerce').values  # Coerce invalid values to NaN
    pstr_values = np.nan_to_num(pstr_values, nan=0.0)  # Replace NaNs with zeros (or another strategy)
    
    # Loop through each gene to run the Pearson correlation
    for gene in gene_rna_df.index:
        # Select the gene expression for all individuals, and ensure all are numeric
        gene_expression = pd.to_numeric(gene_rna_df.loc[gene].values, errors='coerce')
        gene_expression = np.nan_to_num(gene_expression, nan=0.0)  # Replace NaNs with zeros (or another strategy)
        
        # Calculate the Pearson correlation coefficient and p-value
        correlation_coeff, p_value = pearsonr(pstr_values, gene_expression)
        
        # If the p-value is significant (e.g., < 0.05), store the results
        if p_value < 0.05:
            results.append({
                'chrom': pstr_chrom,  # Add chromosome information
                'pSTR_start': pstr_start,
                'pSTR_end': pstr_end,
                'STR_gene': f'{gene}_pSTR_{idx}',
                'correlation_coefficient': correlation_coeff,
                'p_value': p_value
            })

# Convert the results to a DataFrame
results_df = pd.DataFrame(results)

# Save the results to a CSV file
results_df.to_csv('STR_gene_correlation.csv', index=False)

print("Analysis complete. Results saved to STR_gene_correlation_results_with_chr.csv")

