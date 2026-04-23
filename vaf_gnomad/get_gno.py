#!/usr/bin/env python

import argparse
import requests
import json
import pandas as pd
import re
import os

description = "dummy description"
epilog = "dummy epilog"

gnomad_endpoint = "https://gnomad.broadinstitute.org/api"

base_query = """query getGene($geneSymbol : String!, 
                              $refBuild : ReferenceGenomeId!,
                              $dataset : DatasetId!) {
                gene(gene_symbol : $geneSymbol, reference_genome: $refBuild) {
                    gene_id
                    symbol
      	            hgnc_id
                    variants(dataset : $dataset) {
                        variant_id
                        reference_genome
                        chrom
                        pos
                        ref
                        alt
                        rsids
                        exome { 
                            ac
                            an
                            populations {
                                id
                                ac
                                an
                            }
                        }
                        genome {
                            ac
                            an
                            populations {
                                id
                                ac
                                an
                            }
                        }
                        transcript_consequence {
		            hgvs
                            hgvsc
                            hgvsp
                            is_canonical
                            major_consequence
                            transcript_id
                            transcript_version
                        }
                    }
                }
            }"""


final_col_order = ['variant_id',
                   'reference_genome',
                   'chrom',
                   'pos',
                   'ref',
                   'alt',
                   'rsids',
                   'transcript_id',
                   'transcript_version',
                   'is_canonical',
                   'hgvs',
                   'hgvsc',
                   'hgvsp',
                   'major_consequence',
                   'wt_residue',
                   'protein_position',
                   'mutated_residue',
                   'genome_ac',
                   'genome_an',
                   'genome_af',
                   'exome_ac',
                   'exome_an',
                   'exome_af',
                   'total_ac',
                   'total_an',
                   'total_af',
                   'popmax_exome_ac',
                   'popmax_exome_an',
                   'popmax_exome_af',
                   'popmax_genome_ac',
                   'popmax_genome_an',
                   'popmax_genome_af',
                   'popmax_tot_ac',
                   'popmax_tot_an',
                   'popmax_tot_af']

p_regexp = 'p\.([A-Z][a-z][a-z])([0-9]+)([A-Za-z?*0-9]+)'
p_prog = re.compile(p_regexp)
p_multi_regexp = 'p\.([A-Z][a-z][a-z])([0-9]+)_([A-Z][a-z][a-z])([0-9]+)([A-Za-z?*0-9]+)'
p_multi_prog = re.compile(p_multi_regexp)

available_genome_builds = ['GRCh37',
                           'GRCh38']

available_frequencies = ['genome',
                         'exome',
                         'total',
                         'popmax_genome',
                         'popmax_exome',
                         'popmax_total']

default_build = 'GRCh37'

available_gnomad_datasets = ['gnomad_r3',
                             'gnomad_r3_controls_and_biobanks',
                             'gnomad_r3_non_cancer',
                             'gnomad_r3_non_neuro',
                             'gnomad_r3_non_topmed',
                             'gnomad_r3_non_v2',
                             'gnomad_r2_1',
                             'gnomad_r2_1_controls',
                             'gnomad_r2_1_non_neuro',
                             'gnomad_r2_1_non_cancer',
                             'gnomad_r2_1_non_topmed']

gnomad_available_datasets = { 'gnomad_r3' :                       ['genome'],
                              'gnomad_r3_controls_and_biobanks' : ['genome'],
                              'gnomad_r3_non_cancer' :            ['genome'],
                              'gnomad_r3_non_neuro' :             ['genome'],
                              'gnomad_r3_non_topmed' :            ['genome'],
                              'gnomad_r3_non_v2' :                ['genome'],
                              'gnomad_r2_1' :                     ['genome', 'exome'],
                              'gnomad_r2_1_controls' :            ['genome', 'exome'],
                              'gnomad_r2_1_non_neuro' :           ['genome', 'exome'],
                              'gnomad_r2_1_non_cancer' :          ['genome', 'exome'],
                              'gnomad_r2_1_non_topmed' :          ['genome', 'exome'] }

gnomad_supported_genome_build = { 'gnomad_r3' :                       ['GRCh38'],
                                  'gnomad_r3_controls_and_biobanks' : ['GRCh38'],
                                  'gnomad_r3_non_cancer' :            ['GRCh38'],
                                  'gnomad_r3_non_neuro' :             ['GRCh38'],
                                  'gnomad_r3_non_topmed' :            ['GRCh38'],
                                  'gnomad_r3_non_v2' :                ['GRCh38'],
                                  'gnomad_r2_1' :                     ['GRCh37', 'GRCh38'],
                                  'gnomad_r2_1_controls' :            ['GRCh37', 'GRCh38'],
                                  'gnomad_r2_1_non_neuro' :           ['GRCh37', 'GRCh38'],
                                  'gnomad_r2_1_non_cancer' :          ['GRCh37', 'GRCh38'],
                                  'gnomad_r2_1_non_topmed' :          ['GRCh37', 'GRCh38'] }

default_dataset = 'gnomad_r2_1_non_cancer'

def gnomad_query(gnomad_endpoint, base_query, gene_symbol, ref_genome, dataset, req_datasets):
    try:
        response = requests.post(gnomad_endpoint,
        data=json.dumps({
                                "query": base_query,
                                "variables": { "geneSymbol": gene_symbol,
                                            "refBuild"  : ref_genome,
                                            "dataset"   : dataset }
                            }),
        headers={"Content-Type": "application/json"})
        
        data = response.json()
        if 'data' not in data or 'gene' not in data['data'] or data['data']['gene'] is None:
            return pd.DataFrame() 
        
        variants = pd.json_normalize(response.json()['data']['gene']['variants'])
        
        for data_type in [('exome', 'ac'), ('exome','an'), ('genome','ac'), ('genome','an')]:
            data_type_str = f"{data_type[0]}.{data_type[1]}"
            if not data_type_str in variants.columns:
                variants[data_type_str] = pd.NA
                if data_type[0] in req_datasets:
                    print(f"WARNING: {data_type} not found in dataset")
        
        for col in ['exome', 'genome']:
            if col in variants.columns:
                variants = variants.drop(columns=[col])
        
        variants = variants.rename(columns={'transcript_consequence.hgvs':              'hgvs',
                                            'transcript_consequence.hgvsc':             'hgvsc',
                                            'transcript_consequence.hgvsp':             'hgvsp',
                                            'transcript_consequence.is_canonical':      'is_canonical',
                                            'transcript_consequence.major_consequence': 'major_consequence',
                                            'transcript_consequence.transcript_id':     'transcript_id',
                                            'transcript_consequence.transcript_version':'transcript_version',
                                            'exome.ac':'exome_ac',
                                            'exome.an':'exome_an',
                                            'genome.ac':'genome_ac',
                                            'genome.an':'genome_an'})

        variants.is_canonical = variants.is_canonical.fillna(False)
    
        variants[['wt_residue', 'protein_position', 'mutated_residue']] = variants.apply(split_hgvsp, axis=1, p_prog=p_prog)

        variants[['popmax_exome_ac',  'popmax_exome_an',  'popmax_exome_af',
                'popmax_genome_ac', 'popmax_genome_an', 'popmax_genome_af',
                'popmax_tot_ac',    'popmax_tot_an',    'popmax_tot_af']] = variants.apply(get_popmax_af, axis=1)
    
        return variants
    except requests.exceptions.RequestException as e:
        # Handle network or request-related issues
        print(f"ERROR: Failed to fetch data for gene {gene_symbol}. Error: {e}")
        return pd.DataFrame()  

'''
def get_popmax_af(variants, pops=['afr', 'eas', 'nfe', 'amr', 'sas']):

# from https://gnomad.broadinstitute.org/help/popmax

# This annotation contains allele frequency information (AC, AN, AF, homozygote
# count) for the non-bottlenecked population with the highest frequency.

# For gnomAD v2, this excludes
#   Ashkenazi Jewish (asj),
#   European Finnish (fin),
#   and "Other" (oth) populations.
# 
# For gnomAD v3, this excludes
#   Amish (ami),
#   Ashkenazi Jewish (asj),
#   European Finnish (fin),
#   Middle Eastern (mid), and
#   "Other" (oth) populations.

 # gnomAD version                  2    3
 ############################################################
 # afr: african/african american   +    +   
 # ami: Amish                      NA   -
 # amr: latino/admixed american    +    +
 # asj: ashkenazi jews             -    -
 # eas: east asian                 +    +
 # fin: european (finnish)         -    -
 # nfe: european (non-finnish)     +    +
 # mid: middle eastern             NA   -
 # oth: other                      -    -
 # sas: south asian                +    +

    popmax_allowed_pops = ['afr', 'amr', 'eas', 'nfe', 'sas']

    popmax_exome = pd.NA
    if 'exome.populations' in variants.keys().tolist():
        if type(variants['exome.populations']) == list:
            do_exome = True
            popmax_exome = pd.DataFrame(variants['exome.populations']).set_index('id').loc[popmax_allowed_pops,:]
            popmax_exome['af'] = popmax_exome['ac'] / popmax_exome['an']
            popmax_exome = popmax_exome.loc[popmax_exome['af'].idxmax()]

            popmax_exome_af = popmax_exome.af
            popmax_exome_ac = popmax_exome.ac
            popmax_exome_an = popmax_exome.an
        else:
            do_exome = False
    else:
        do_exome = False

    if do_exome == False:
        popmax_exome_ac = pd.NA
        popmax_exome_an = pd.NA
        popmax_exome_af = pd.NA

       
    popmax_genome = pd.NA
    if 'genome.populations' in variants.keys().tolist():
        if type(variants['genome.populations']) == list:
            do_genome = True
            popmax_genome = pd.DataFrame(variants['genome.populations']).set_index('id').loc[['afr', 'eas', 'nfe', 'amr', 'sas'],:]
            popmax_genome['af'] = popmax_genome['ac'] / popmax_genome['an']
            popmax_genome = popmax_genome.loc[popmax_genome['af'].idxmax()]

            popmax_genome_af = popmax_genome.af
            popmax_genome_ac = popmax_genome.ac
            popmax_genome_an = popmax_genome.an
 
        else:
            do_genome = False
    else:
        do_genome = False

    if do_genome == False:
            popmax_genome_ac = pd.NA
            popmax_genome_an = pd.NA
            popmax_genome_af = pd.NA


    if do_exome and do_genome:
        popmax_tot_ac = popmax_exome_ac + popmax_genome_ac
        popmax_tot_an = popmax_exome_an + popmax_genome_an
        popmax_tot_af = popmax_tot_ac / popmax_tot_an

    else:
        popmax_tot_ac = pd.NA
        popmax_tot_an = pd.NA
        popmax_tot_af = pd.NA

    return pd.Series([popmax_exome_ac,  popmax_exome_an,  popmax_exome_af,
                      popmax_genome_ac, popmax_genome_an, popmax_genome_af,
                      popmax_tot_ac,    popmax_tot_an,    popmax_tot_af])

'''
def get_popmax_af(variants, pops=['afr', 'eas', 'nfe', 'amr', 'sas']):
    """
    Calculates the maximum allele frequency (AF) for the allowed populations.

    Parameters:
        variants (dict): Dictionary containing variant data for exome and genome populations.
        pops (list): List of allowed populations.

    Returns:
        pd.Series: A series containing AC, AN, and AF for exome, genome, and combined populations.
    """
    popmax_allowed_pops = ['afr', 'amr', 'eas', 'nfe', 'sas']

    def calculate_popmax(data, allowed_pops):
        """
        Calculates the popmax metrics for a given data set and allowed populations.

        Parameters:
            data (list): List of population data dictionaries.
            allowed_pops (list): Allowed population IDs.

        Returns:
            tuple: (ac, an, af) values for the population with the highest AF.
        """
        try:
            df = pd.DataFrame(data).set_index('id')
            df = df.loc[allowed_pops, :]
            df['af'] = df['ac'] / df['an'].replace(0, pd.NA)
            max_af_row = df.loc[df['af'].idxmax()]
            return max_af_row.ac, max_af_row.an, max_af_row.af
        except (KeyError, ZeroDivisionError, ValueError) as e:
            # Handle missing keys, division by zero, or invalid operations
            return pd.NA, pd.NA, pd.NA

    # Initialize variables
    popmax_exome_ac, popmax_exome_an, popmax_exome_af = pd.NA, pd.NA, pd.NA
    popmax_genome_ac, popmax_genome_an, popmax_genome_af = pd.NA, pd.NA, pd.NA
    
    # Process exome data
    if 'exome.populations' in variants:
        exome_data = variants['exome.populations']
        if isinstance(exome_data, list):
            popmax_exome_ac, popmax_exome_an, popmax_exome_af = calculate_popmax(exome_data, popmax_allowed_pops)

    # Process genome data
    if 'genome.populations' in variants:
        genome_data = variants['genome.populations']
        if isinstance(genome_data, list):
            popmax_genome_ac, popmax_genome_an, popmax_genome_af = calculate_popmax(genome_data, popmax_allowed_pops)

    # Calculate combined metrics
    if pd.notna(popmax_exome_ac) and pd.notna(popmax_genome_ac):
        try:
            popmax_tot_ac = popmax_exome_ac + popmax_genome_ac
            popmax_tot_an = popmax_exome_an + popmax_genome_an
            popmax_tot_af = popmax_tot_ac / popmax_tot_an if popmax_tot_an else pd.NA
        except (ZeroDivisionError, TypeError):
            popmax_tot_ac, popmax_tot_an, popmax_tot_af = pd.NA, pd.NA, pd.NA
    else:
        popmax_tot_ac, popmax_tot_an, popmax_tot_af = pd.NA, pd.NA, pd.NA

    return pd.Series([
        popmax_exome_ac, popmax_exome_an, popmax_exome_af,
        popmax_genome_ac, popmax_genome_an, popmax_genome_af,
        popmax_tot_ac, popmax_tot_an, popmax_tot_af
    ])

def split_hgvsp(variants, p_prog):
    out = []

    if variants.hgvsp is None:
        vals = [None, None, None]
    else:
        vals = p_multi_prog.findall(variants.hgvsp)

        if vals:
            vals = vals[0]
            vals = ('multiple', f"{vals[1]}-{vals[3]}", vals[4])
        else:
            vals = p_prog.findall(variants.hgvsp)
            if not vals:
                vals = ('complex', 'complex', 'complex')
            else:
                vals = vals[0]

    assert len(vals) == 3

    return pd.Series(vals)

ap = argparse.ArgumentParser()
ap.add_argument("-i" ,"--input", 
                type=str, 
                dest="input",
                help="Input text file containing gene names (one per line)")
ap.add_argument('-b', '--genome-build',
        dest='ref_genome',
        type=str, 
        choices=available_genome_builds,
        help="reference genome build",
        default='GRCh37')
ap.add_argument('-g', '--gnomad-dataset',
        dest='gnomad_dataset',
        type=str,
        choices=available_gnomad_datasets,
        help="gnomAD dataset of choice (default: gnomad_r2_1_non_cancer)",
        default='gnomad_r2_1_non_cancer')
ap.add_argument('-t', '--threshold',
        dest='frequency_thres',
        type=float,
        help="Frequency filtering threshold for exome or genome frequency (range 0-1, not percentage; default 1.0)",
        default=1.0)
ap.add_argument('-T', '--frequency-type',
        dest='frequency_type',
        choices=available_frequencies,
        help="Frequency type to be considered for filtering, default exome",
        default='exome')
ap.add_argument('-p', '--protein-only',
        dest='protein_only',
        default=False,
        action='store_true',
        help='Filter out variants with no specified HGVSp (default: do not filter)')
ap.add_argument('-c', '--canonical-only',
        dest='canonical_only',
        default=False,
        action='store_true',
        help='Only keep variants specified in the canonical transcript (default: keep all)')
ap.add_argument('-o', '--output_dir',
        dest='output_dir',
        type=str,
        default='output')

args = ap.parse_args()

# check requested genome build is supported by gnomAD version
if args.ref_genome not in gnomad_supported_genome_build[args.gnomad_dataset]:
    print("ERROR: the requested genome version is not supported by the selected version of gnomAD. Exiting...")
    exit(1)

# check requested filtering is supported by gnomAD version
if args.frequency_type == 'exome':
    if 'exome' not in gnomad_available_datasets[args.gnomad_dataset]:
        print("ERROR: filtering by exome data requested, but exome data not available in this version of gnomAD. Exiting..." )
        exit(1)
    filt_type = 'exome_af'

elif args.frequency_type == 'genome':
    if 'genome' not in gnomad_available_datasets[args.gnomad_dataset]:
        print("ERROR: filtering by genome data requested, but genome data not available in this version of gnomAD. Exiting..." )
        exit(1)
    filt_type = 'genome_af'

elif args.frequency_type == 'total':
    if 'genome' not in gnomad_available_datasets[args.gnomad_dataset] or 'exome' not in gnomad_available_datasets[args.gnomad_dataset]:
        print("ERROR: filtering by total data requested, but genome or exome data not available in this verison of gnomAD. Exiting..." )
        exit(1)
    filt_type = 'total_af'

elif args.frequency_type == 'popmax_exome':
    if 'exome' not in gnomad_available_datasets[args.gnomad_dataset]:
        print("ERROR: filtering by exome data requested, but exome data not available in this version of gnomAD. Exiting..." )
        exit(1)
    filt_type = 'popmax_exome_af'

elif args.frequency_type == 'popmax_genome':
    if 'genome' not in gnomad_available_datasets[args.gnomad_dataset]:
        print("ERROR: filtering by genome data requested, but genome data not available in this version of gnomAD. Exiting..." )
        exit(1)
    filt_type = 'popmax_genome_af'

elif args.frequency_type == 'popmax_total':
    if 'genome' not in gnomad_available_datasets[args.gnomad_dataset] or 'exome' not in gnomad_available_datasets[args.gnomad_dataset]:
        print("ERROR: filtering by total data requested, but genome or exome data not available in this verison of gnomAD. Exiting..." )
        exit(1)
    filt_type = 'popmax_tot_af'

def process_genes(input_file, output_dir, ref_genome, gnomad_dataset, frequency_thres, frequency_type, protein_only, canonical_only):
    all_variants = pd.DataFrame()  # Initialize an empty DataFrame to collect all variants

    with open(input_file, 'r') as f:
        genes = f.readlines()
    
    # Ensure output directory exists
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
    
    # Remove any trailing newlines or spaces
    genes = [gene.strip() for gene in genes]

    for gene in genes:
        print(f"Processing gene: {gene}")

        variants = gnomad_query(gnomad_endpoint,
                                base_query,
                                gene,
                                ref_genome,
                                gnomad_dataset,
                                gnomad_available_datasets[gnomad_dataset])
        if variants.empty:
            print(f"WARNING: No data for gene {gene}. Skipping...")
            continue 
        variants['gene_name'] = gene

        variants['total_ac'] = variants['exome_ac'] + variants['genome_ac']
        variants['total_an'] = variants['exome_an'] + variants['genome_an']

        variants['exome_af']  = variants['exome_ac']  / variants['exome_an']
        variants['genome_af'] = variants['genome_ac'] / variants['genome_an']
        variants['total_af']  = variants['total_ac']  / variants['total_an']

        variants = variants[variants[filt_type] <= frequency_thres]

        variants[['wt_residue', 'protein_position', 'mutated_residue']] = variants.apply(split_hgvsp, axis=1, p_prog=p_prog)

        if protein_only:
            variants = variants[~ variants['hgvsp'].isna()]

        if canonical_only:
            variants = variants[variants['is_canonical']]
        
        final_columns = ['gene_name'] + final_col_order 

#variants[final_col_order].to_csv(args.output, index=False, na_rep='NA') 
 # Append the current gene's variants to the all_variants DataFrame
        # Define the output file path for the gene
        output_file = os.path.join(output_dir, f"{gene}.csv")

        # Save the variants to the file for the current gene
        variants[final_columns].to_csv(output_file, index=False, na_rep='NA')

process_genes(args.input, args.output_dir, args.ref_genome, args.gnomad_dataset, args.frequency_thres, args.frequency_type, args.protein_only, args.canonical_only)
