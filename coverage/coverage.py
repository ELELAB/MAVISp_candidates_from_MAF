import os
import argparse
import pandas as pd
import requests
import json

def from_uniprot_ac_to_gene_name(uniprot_ac):
    '''
    Retrieve the gene name associated with the input uniprot AC.

    Parameters
    ----------
    uniprot_ac: string
        Uniprot AC of the protein of interest

    Returns
    -------
    genes: string
        Gene names associated with the uniprot AC
    no_genes: string
        Uniprot AC provided as input in case there are no gene names
        associated with it
    '''
    uniprot_ac = uniprot_ac.strip() 
    uniprot_url = f"https://rest.uniprot.org/uniprotkb/{uniprot_ac}.json"
    try:
        uniprot_response = requests.get(uniprot_url)
        uniprot_response.raise_for_status()  # Raise HTTPError for bad responses
    except requests.exceptions.RequestException as e:
        print(f"Error fetching data for UNIPROT AC '{uniprot_ac}': {e}")
        return "", uniprot_ac

    genes_name = []
    no_genes_name = ""

    if uniprot_response.status_code == 200:
        uniprot_entry_information = uniprot_response.json()
        if "genes" in uniprot_entry_information.keys():
            try:
                for gene in uniprot_entry_information['genes']:
                    if 'geneName' not in gene.keys():
                        no_genes_name = uniprot_ac
                        continue
                    genes_name.append(gene['geneName']['value'])
            except KeyError:
                raise KeyError("The structure of the UniProt Database changed. Please update the code")
        else:
            no_genes_name = uniprot_ac
        genes = "_".join(genes_name)
        return genes, no_genes_name
    else:
        print(f"Error: Received unexpected status code {uniprot_response.status_code} for UNIPROT AC '{uniprot_ac}'")
        return "", uniprot_ac

def load_files(mavisp_file, all_file):
    mavisp_df = pd.read_csv(mavisp_file, sep='\t')
    all_genes_df = pd.read_csv(all_file, sep='\t')
    return mavisp_df['Uniprot_AC'].tolist(), all_genes_df['Hugo_Symbol'].tolist()

def convert_uniprot_to_genes(uniprot_ac_list):
    gene_names = []
    for uniprot_ac in uniprot_ac_list:
        genes, no_genes = from_uniprot_ac_to_gene_name(uniprot_ac)
        if genes:
            gene_names.append(genes)
        else:
            print(f"WARNING: The UNIPROT AC '{uniprot_ac}' could not be converted to a gene name.")
    return gene_names

def compare_gene_lists(all_genes, mavisp_genes):
    common_genes = set(all_genes).intersection(set(mavisp_genes))
    missing_in_mavisp = set(all_genes).difference(set(mavisp_genes))
    return common_genes, missing_in_mavisp

def save_results(common_genes, missing_genes):
    pd.DataFrame(list(common_genes), columns=['Gene_name']).to_csv("common_genes.csv", sep=";", index=False)
    pd.DataFrame(list(missing_genes), columns=['Gene_name']).to_csv("missing_genes.csv", sep=";", index=False)
    
    print(f"Number of common genes: {len(common_genes)}")
    print(f"Number of genes missing in MAVISP: {len(missing_genes)}")

def main():
    # Define input files
    mavisp_file = "MAVISp.csv"
    all_file = "ALL_geneSummary.txt"
    
    # Load data from files
    mavisp_uniprot_ac_list, all_genes = load_files(mavisp_file, all_file)
    
    # Convert UNIPROT ACs to gene names
    mavisp_genes = convert_uniprot_to_genes(mavisp_uniprot_ac_list)
    
    # Compare gene lists
    common_genes, missing_genes = compare_gene_lists(all_genes, mavisp_genes)
    
    # Save results
    save_results(common_genes, missing_genes)

if __name__ == "__main__":
    main()