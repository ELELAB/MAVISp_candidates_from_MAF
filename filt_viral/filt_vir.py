import pandas as pd

# Load the MAF file
MAF = pd.read_csv('ranked_filtered_maf_prot_existence.csv', sep=',', low_memory=False)

# Load the Uniprot ACs to be filtered
filter_file = pd.read_csv('uniprot_acs.csv', header=None)
uniprot_list = set(filter_file.iloc[:, 0].astype(str))

# Filter 
MAF['uniprotswissprot'] = MAF['uniprotswissprot'].astype(str)
filtered_MAF = MAF[~MAF['uniprotswissprot'].isin(uniprot_list)]  

# Sort the entire df by 'Mutation_load' in descending order
MAF_sorted = MAF.sort_values(by="Mutation_load", ascending=False).reset_index(drop=True)

# Save the filtered data
filtered_MAF.to_csv('ranked_filtered_imm_viral_maf_prot_existence.csv', index=False)
missing_uniprots = MAF['uniprotswissprot'].isna().sum()

#unique_uniprots = MAF['uniprotswissprot'].nunique()
#print(missing_uniprots, 'missing')
#print(unique_uniprots, 'unique')