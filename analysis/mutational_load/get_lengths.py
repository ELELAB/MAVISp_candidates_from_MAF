import pandas as pd
import requests

def from_uniprot_ac_to_length(uniprot_ac_list):
    '''
    Retrieve the protein lengths associated with a list of UniProt ACs.

    Parameters
    ----------
    uniprot_ac_list: list of strings
        List of UniProt ACs of proteins of interest.

    Returns
    -------
    dict
        Dictionary with UniProt ACs as keys and protein lengths as values.
    '''
    # Remove duplicates
    uniprot_ac_list = list(set(uniprot_ac_list))  
    lengths = {}
    for uniprot_ac in uniprot_ac_list:
        uniprot_ac = uniprot_ac.strip()
        uniprot_url = f"https://rest.uniprot.org/uniprotkb/{uniprot_ac}.json"
        try:
            # Send request to UniProt API
            uniprot_response = requests.get(uniprot_url)
            # Raise HTTPError for bad responses
            uniprot_response.raise_for_status()  
        except requests.exceptions.RequestException as e:
            print(f"Error fetching data for UNIPROT AC '{uniprot_ac}': {e}")
            continue

        if uniprot_response.status_code == 200:
            uniprot_entry_information = uniprot_response.json()
            try:
                # Check if 'sequence' key is present + fetch  'length' value
                if 'sequence' in uniprot_entry_information and 'length' in uniprot_entry_information['sequence']:
                    lengths[uniprot_ac] = uniprot_entry_information['sequence']['length']
                else:
                    # No length found 
                    lengths[uniprot_ac] = None  
            except KeyError:
                print(f"KeyError: The structure of the UniProt Database changed for {uniprot_ac}.")
                lengths[uniprot_ac] = None
        else:
            print(f"Error: Received unexpected status code {uniprot_response.status_code} for UNIPROT AC '{uniprot_ac}'")
            lengths[uniprot_ac] = None

    return lengths

# Load the CSV file into a DataFrame
MAF = pd.read_csv('maf_swissprot.csv', sep=',', low_memory=False)

# Clean the DataFrame by dropping rows where 'uniprotswissprot' is missing
MAF_cleaned = MAF.dropna(subset=['uniprotswissprot'])

# Step 1: Identify all unique UniProt ACs
unique_uniprot_ac = MAF_cleaned['uniprotswissprot'].unique()

# Step 2: Retrieve protein lengths for all unique UniProt ACs
lengths_dict = from_uniprot_ac_to_length(unique_uniprot_ac)

# Step 3: Map the retrieved lengths back to the DataFrame
MAF_cleaned['retrieved_protein_length'] = MAF_cleaned['uniprotswissprot'].map(lengths_dict)

# Step 4: Calculate mutation counts per gene
nr_mut_per_gene = MAF_cleaned["Hugo_Symbol"].value_counts()

# Step 5: Calculate mutation load
mutation_loads = []

for index, row in MAF_cleaned.iterrows():
    hugo_symbol = row['Hugo_Symbol']
    
    # Map gene name to mutation count
    mutation_count = nr_mut_per_gene.get(hugo_symbol, 0)
    
    length = row['retrieved_protein_length']
    
    # Calculate mutation load
    if length and length != 0:
        mutation_load = mutation_count / length
    else:
        mutation_load = 0
    
    mutation_loads.append(mutation_load)

# Add the mutation loads to the DataFrame
MAF_cleaned['Mutation_load'] = mutation_loads

# Save the updated DataFrame to a new CSV file
MAF_cleaned.to_csv('maf_mutation_load.csv', index=False)
