import pandas as pd
import matplotlib.pyplot as plt
import os

# Load the input file
MAF = pd.read_csv('filtered_maf_prot_existence.csv', sep=',', low_memory=False)

############### Sorting the DataFrame by 'Mutation_load' ####################

# Sort the entire DataFrame by 'Mutation_load' in descending order
MAF_sorted = MAF.sort_values(by="Mutation_load", ascending=False).reset_index(drop=True)

# Save the sorted DataFrame as a CSV
MAF_sorted.to_csv('ranked_filtered_maf_prot_existence.csv', index=False)

# Group the DataFrame by "Hugo_Symbol" and take the max of "Mutation_load" for each group
grouped = MAF.groupby("Hugo_Symbol")["Mutation_load"].max().reset_index()

# Sort the DataFrame by mutational load in descending order
sorted_df = grouped.sort_values(by='Mutation_load', ascending=False)

# Select the top 25 genes
top_25_groups = sorted_df.head(25).reset_index(drop=True)

# Create a bar plot for the top 25 rows with better aesthetics
plt.figure(figsize=(12, 8))
bars = plt.bar(
    top_25_groups['Hugo_Symbol'], 
    top_25_groups['Mutation_load'], 
    color='#55A868', 
    edgecolor='black', 
    alpha=0.7
)

plt.xlabel('Gene Name', fontsize=12)
plt.ylabel('Mutational Load', fontsize=12)
plt.title('Top 25 Genes with Highest Mutational Load', fontsize=15)

# Rotate the x-axis labels for readability
plt.xticks(rotation=45,ha='right', fontsize=8)

# Add gridlines for better readability
plt.grid(axis='y', linestyle='--', alpha=0.6)

# Save the bar plot in the output directory
plt.tight_layout()
plt.savefig('top_25_mutational_load.png', dpi=300)

# Save the sorted top 25 genes as CSV
top_25_groups.to_csv('top_25_ranked_filtered_maf_prot_existence.csv', index=False)

