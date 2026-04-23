# ELEGANT MAF Processing Pipeline
## Table of Contents
# 1. Initial Exploration
# 2. Mutational Load Calculation
# 3. Filtering (Immune, Evidence, Viral)
# 4. GNOMAD Annotation
# 5. Final Merging and Filtering
# 6. IDP Annotation (MobiDB)

# Original File: /data/user/shared_projects/mavisp_elegant/merged_maftools_missense_OK.maf

# Working Directory:
cd /data/user/shared_projects/mavisp_elegant/analysis/

# Quality Control + Initial Exploration
# Query to retrieve Swiss-Prot IDs and CDS length based on Ensembl Transcript IDs
cd initial_exploration
Rscript exploration.R

# Output: 
# maf_swissprot.csv

# Calculate Mutational Load
cd ../mutational_load
ln -s ../initial_exploration/maf_swissprot.csv

# This script will first query UniProt based on the previously retrieve UniProt ACs
# and retrieve the CDS lengths of the protein
# Then it will calculate the mutational load of each gene in the file
# New columns: 'retrieved_protein_length' and 'Mutation_load'
python get_lengths.py
# Output: 
# maf_mutation_load.csv

# Now we rank the file on mutational load and plot the top
# 25 proteins
python sort_plot.py
# Outputs: 
# ranked_mutation_load.csv
# top_25_mutational_load.csv
# top_25_mutational_load.png

# Filter out proteins 
# We filter out proteins using a dictionary
# The aim is to filter out hypervariable, oral receptors, mitochondrial
# and others
# the file will also be reranked for mutational_load
cd ../filt_prot
ln -s ../mutational_load/ranked_mutation_load.csv
python filt_imm.py
# Output 
# ranked_filt_immune_mutation_load.csv

# Filtering for protein existence evidence
# UniProt API was queried to retrieve the protein existence evidence
# File was filtered to retain only rows where Protein Existence is '1: Evidence at protein level'
cd ../existence/
ln -s ../filt_prot/ranked_filt_immune_mutation_load.csv 
python evid.py

# Output:
# filtered_maf_prot_existence.csv

# Filter out viral proteins
# Proteins belonging to the Retroviridae taxonomy and human host, 
# at protein existence level were retrieved from UniProt on 25/03/2025.
# The full file is uniprot_retroviridae.csv
# UniProt ACs of those are stored in uniprot_acs.csv
# This file was used as input to further filter the MAF file to exclude retroviral proteins.
cd ../filt_viral
ln -s ../existence/ranked_filtered_maf_prot_existence.csv
python filt_vir.py

# Output:
# ranked_filtered_imm_viral_maf_prot_existence.csv

########## DO NOT RERUN ##########
# GNOMAD Genome-wide
# cd ../vaf_gnomad

# Concurrently to this filtering GNOMAD annoations were being retrieved
# Gene IDs were retrieved from ranked_mutation_load.csv and used as input
# in get_gno.py
# In retrospect this was a time-consuming and inefficient approach
# As the script queried genes and not variants 
# Annotations were retrieved in batches 
# Some proteins could not be found
# They are listed in ./logs
# Raw output (individual CSVs per protein) are deposited in ./output

# The data was aggregated and variants in input file were annotated
# Input file:
# ranked_filtered_imm_viral_maf_prot_existence.csv

# cd aggregate
# ln -s ../../filt_viral/ranked_filtered_imm_viral_maf_prot_existence.csv
# python aggregate.py

# Output:
# annotated_maf_with_gnomad.csv

# GNOMAD NFE-specific annotation
# The previous approach unfortunately did not retrieve
# NFE annotations specifically
# So we retrieved these using a variant-specific approach
# This was much more efficient

# cd ../../gnomad_nfe
# ln -s ../filt_viral/ranked_filtered_imm_viral_maf_prot_existence.csv
# python gnomad_nfe.py

# Input file: 
# ranked_filtered_imm_viral_maf_prot_existence.csv
# Output:
# maf_with_gnomad_nfe.csv


# Merging of Final File 
cd ../merge
# Link genome-wide gnomad file
ln -s ../vaf_gnomad/aggregate/annotated_maf_with_gnomad.csv
ln -s ../maf_with_gnomad_nfe.csv
python merge.py
# Output file:
# merged_gnomad_nonfilt.csv

# Applying double filter for rare variants
cd ../filter_gnomad
ln -s ../merge/merged_gnomad_nonfilt.csv 
# Filtering for rare variants genome-wide < 0.001
# Filtering for rare variants in NFE pop < 0.01
# + ranking on mutational load

python filter.py

# Output:
# ranked_filtered_maf_popmax_nfe.csv

# Initial variant count in merged file: 57797
# Filtered out due to popmax_genome_af >= 0.001: 46943
# Filtered out due to gnomAD_NFE_AF >= 0.01: 15
# Final variant count after all filters: 10839
# Final gene count after all filters: 6544

# MobiDB annotations
# Querying the MobiDB to retrieve 'prediction-disorder-priority' content fraction
# which is the annotation with the highest confidence
# see Documentation https://mobidb.org/help#vocabulary 
cd ../idp_annot
ln -s ../filter_gnomad/ranked_filtered_maf_popmax_nfe.csv
python mobi.py
# Output:
# ranked_filtered_maf_popmax_nfe_idp.csv