import pandas as pd
import matplotlib.pyplot as plt
import os

# Load file
MAF = pd.read_csv('merged_gnomad_nonfilt.csv', sep=',', low_memory=False)

# Initial count
initial_count = len(MAF)

# Convert frequency columns to numeric
MAF['popmax_genome_af'] = pd.to_numeric(MAF['popmax_genome_af'], errors='coerce')
MAF['gnomAD_NFE_AF'] = pd.to_numeric(MAF['gnomAD_NFE_AF'], errors='coerce')

# First filter: popmax_genome_af < 0.001
after_popmax_filter = MAF[MAF['popmax_genome_af'] < 0.001]
popmax_filtered_count = initial_count - len(after_popmax_filter)

# Second filter: gnomAD_NFE_AF < 0.01
final_filtered = after_popmax_filter[after_popmax_filter['gnomAD_NFE_AF'] < 0.01]
nfe_filtered_count = len(after_popmax_filter) - len(final_filtered)

# Final count
final_count = len(final_filtered)

# Rerank for mutational load
MAF_sorted = final_filtered.sort_values(by="Mutation_load", ascending=False).reset_index(drop=True)

# Save the filtered file
MAF_sorted.to_csv('ranked_filtered_maf_popmax_nfe.csv', index=False)

# Report
print(f"Initial variant count: {initial_count}")
print(f"Filtered out due to popmax_genome_af >= 0.001: {popmax_filtered_count}")
print(f"Filtered out due to gnomAD_NFE_AF >= 0.01: {nfe_filtered_count}")
print(f"Final variant count after all filters: {final_count}")
print(f"Final gene count after all filters: {final_filtered['Hugo_Symbol'].nunique()}")
