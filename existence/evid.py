import pandas as pd
import requests
from tqdm import tqdm

# Function to get the protein existence level from UniProt API
def get_existence(uniprot_id):
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json"
    try:
        response = requests.get(url)
        if response.status_code == 200:
            data = response.json()
            # Print response structure for debugging
            if "proteinExistence" not in data:
                print(f"Warning: No 'proteinExistence' found for {uniprot_id}. Full response: {data}")
                return "Unknown"
            return data["proteinExistence"]
        else:
            print(f"Failed to retrieve {uniprot_id}: HTTP {response.status_code}")
    except Exception as e:
        print(f"Error retrieving data for {uniprot_id}: {e}")
    return "Unknown"

# Load the MAF file
MAF = pd.read_csv('ranked_filt_immune_mutation_load.csv', sep=',', low_memory=False)

# Ensure UniProt_ID column exists
if 'uniprotswissprot' not in MAF.columns:
    raise KeyError("The column 'uniprotswissprot' is missing from the input file.")

# Get unique UniProt IDs
unique_ids = MAF['uniprotswissprot'].dropna().unique()

# Retrieve existence levels for unique UniProt IDs
existence_dict = {uid: get_existence(uid) for uid in tqdm(unique_ids)}

# Map retrieved existence levels 
MAF['Existence Level'] = MAF['uniprotswissprot'].map(existence_dict)

# Save the full file with new column
MAF.to_csv('maf_prot_existence.csv', index=False)

# Filter to retain only rows where Protein Existence is '1: Evidence at protein level'
filtered_MAF = MAF[MAF['Existence Level'] == '1: Evidence at protein level'].copy()

# Rename values 
filtered_MAF['Existence Level'] = 'protein'

# Sort the entire DataFrame by 'Mutation_load' in descending order
MAF_sorted = filtered_MAF.sort_values(by="Mutation_load", ascending=False).reset_index(drop=True)

# Save the filtered file
MAF_sorted.to_csv('ranked_filtered_maf_prot_existence.csv', index=False)

