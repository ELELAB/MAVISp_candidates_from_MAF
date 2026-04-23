import pandas as pd
# Load the MAF files
maf1 = pd.read_csv("annotated_maf_with_gnomad.csv", low_memory=False)
maf2 = pd.read_csv("maf_with_gnomad_nfe.csv", low_memory=False)
# Normalize chromosome naming i.e. remove 'chr' prefix
def normalize_chromosome(chrom):
    return chrom.astype(str).str.replace("^chr", "", regex=True).str.strip()

maf1["Chromosome"] = normalize_chromosome(maf1["Chromosome"])
maf2["Chromosome"] = normalize_chromosome(maf2["Chromosome"])

# Drop empty leftover column
maf2 = maf2.drop(columns=['variant_id'])

# Create unique row identifier
def create_id(df):
    return (
        df["Transcript_ID"].astype(str).str.strip()
        + "_"+ df["Chromosome"].astype(str).str.strip()
        + "_" + df["Start_Position"].astype(str).str.strip()
        + "_" + df["HGVSp_Short"].fillna("").astype(str).str.strip()
        + "_" + df["Source_MAF"].astype(str).str.strip()
        + "_" + df["Tumor_Seq_Allele2"].astype(str).str.strip()
    )

maf1["row_id"] = create_id(maf1)
maf2["row_id"] = create_id(maf2)

assert maf1["row_id"].is_unique, "Duplicates in file1 row_id"
assert maf2["row_id"].is_unique, "Duplicates in file2 row_id"


# Find common columns
common_cols = [col for col in maf1.columns if col in maf2.columns and col != "row_id"]
# Merge with suffixes 
merged_diff_check = pd.merge(maf1, maf2, on="row_id", how="inner", suffixes=("_file1", "_file2"))

# Check differences in overlapping columns
for col in common_cols:
    col1 = f"{col}_file1"
    col2 = f"{col}_file2"
    
    diffs = merged_diff_check[
        ~((merged_diff_check[col1].isna()) & (merged_diff_check[col2].isna())) &  # not both NaN
        (merged_diff_check[col1] != merged_diff_check[col2])                      # actually different
    ]
    
    for _, row in diffs.iterrows():
        val1 = row[col1]
        val2 = row[col2]
        print(f"Row {row['row_id']} differs for column '{col}': file1 has '{val1}' and file2 has '{val2}'")

# Clean and merged
maf2_new_cols = [col for col in maf2.columns if col not in maf1.columns and col != "row_id"]
merged_final = maf1.merge(maf2[["row_id"] + maf2_new_cols], on="row_id", how="inner")
merged_final = merged_final.drop(columns=['row_id'])
merged_final.to_csv("test_merged.csv", index=False)
