import pandas as pd
import matplotlib.pyplot as plt
import os

# Load the input file
MAF = pd.read_csv('ranked_mutation_load.csv', sep=',', low_memory=False)

# Filter out genes related to the immune system (at least the obvious ones)
# those after muc are new 
immune_genes = ['HLA', 'IGH', 'IGLV','TRB', 'TAS', 'OR', 'MUC', 'MT', 'LILR', 'TRGV', 'CTAGE', 'GAGE', 'PAGE', 'ERV', 'TRAV', 'ENST0',  'IGKV']

filtered_MAF = MAF[~MAF['Hugo_Symbol'].str.startswith(tuple(immune_genes))]

# Sort the entire DataFrame by 'Mutation_load' in descending order
MAF_sorted = MAF.sort_values(by="Mutation_load", ascending=False).reset_index(drop=True)

filtered_MAF.to_csv('ranked_filt_immune_mutation_load.csv', index=False)
