library(maftools)
library(biomaRt)
library(data.table)
library(dplyr)
library(ggplot2)
library(reshape2)
library(BSgenome.Hsapiens.NCBI.GRCh38)
library(NMF)
library(MafH5.gnomAD.v4.0.GRCh38)
library(SNPlocs.Hsapiens.dbSNP149.GRCh38)

# Read MAF file 
missense_all <- read.maf(maf='/Users/karolinakrzesinska/Documents/ALL_maf/merged_maftools_missense_OK.maf')
maf_data<-missense_all@data

###### QUALITY CHECK ######

# Define the correct columns to check
columns_to_check <- c("t_alt_count", "t_ref_count", "t_depth", "n_depth", "tumor_vaf", "normal_vaf",
                      "n_ref_count", "n_alt_count", "FILTER", "vcf_qual", "dbSNP_RS", "GDC_FILTER")

# Check if these columns exist and contain non-NA values
column_check <- sapply(columns_to_check, function(col) {
  if (col %in% colnames(maf_data)) {
    # Return TRUE if there are non-NA values, otherwise FALSE
    any(!is.na(maf_data[[col]]))
  } else {
    # Return NA if the column does not exist
    NA
  }
})

print(column_check)

# Filter the data based on the conditions:
filtered_maf_data <- maf_data[
  maf_data$FILTER == "PASS" & 
    maf_data$vcf_qual > 20 & 
    maf_data$dbSNP_RS == "novel", ]

# Check for difference after filtering 
cat("Original number of variants: ", nrow(maf_data), "\n")
cat("Number of filtered variants: ", nrow(filtered_maf_data), "\n")

##### NO difference, working with missense_all  #####

### CHECK SAMPLES ####
sample_sum <- getSampleSummary(missense_all)

###### RETRIEVE PROTEIN IDs ######
# Connect to Ensembl using biomaRt
ensembl = useMart("ensembl", dataset="hsapiens_gene_ensembl")

# Extract the 'Transcript_ID' column from the MAF file
ensembl_transcripts <- missense_all@data$Transcript_ID
ensembl_transcripts <- ensembl_transcripts[!is.na(ensembl_transcripts) & ensembl_transcripts != ""]

unique_ensembl_transcripts <- unique(ensembl_transcripts)

# Connect to Ensembl using biomaRt
ensembl = useMart("ensembl", dataset="hsapiens_gene_ensembl")
listAttributes(mart=ensembl)

# Query to retrieve Swiss-Prot IDs and CDS length based on Ensembl Transcript IDs
results <- getBM(
  attributes = c('ensembl_transcript_id', 'uniprotswissprot'), 
  filters = 'ensembl_transcript_id', 
  values = ensembl_transcripts, 
  mart = ensembl)
results_dt <- as.data.table(results)
results_unique <- unique(results_dt, by = "ensembl_transcript_id")

merged_data <- merge(maf_data, results_unique, by.x = 'Transcript_ID', by.y = 'ensembl_transcript_id', all.x = TRUE)

unique_names<-unique(filtered_data$uniprotswissprot)
unique_genes<-unique(filtered_data$Hugo_Symbol)

# Write data to csv for length retrieval in python
write.csv(merged_data, file='maf_siwssprot.csv', row.names = FALSE)

print(paste("Number of matching transcripts: ", nrow(results)))
missing_transcripts <- setdiff(ensembl_transcripts, results$ensembl_transcript_id)
print(paste("Number of missing transcripts: ", length(missing_transcripts)))

####### OTHER ANALYSIS ######
plotmafSummary(maf = missense_all, rmOutlier = TRUE, addStat = 'median', dashboard = TRUE)

### ONCO DRIVERS ####
missense.sig = oncodrive(maf = missense_all, AACol='HGVSp_Short', minMut = 5, pvalMethod = 'zscore')
head(missense.sig)
plotOncodrive(res = missense.sig, fdrCutOff = 0.1, useFraction = TRUE, labelSize = 0.8)

#### PFAM ######
missense.pfam = pfamDomains(maf = missense_all, AACol = 'HGVSp_Short', top = 10)
#Protein summary 
missense.pfam$proteinSummary[,1:7, with = FALSE]
#Domain summary 
missense.pfam$domainSummary[,1:3, with = FALSE]

#all_data<-missense_all@data
#write.csv(all_data, file = 'missense_all_data.csv', row.names = FALSE)

# Find points of Katageisis 
p1<- rainfallPlot(maf = missense_all, detectChangePoints = TRUE, pointSize = 0.4)

# Substitutions 
missense.titv = titv(maf = missense_all, useSyn = TRUE)
plotTiTv(res = missense.titv, plotType = 'both')
oncoplot(maf = missense_all,top=20,draw_titv = TRUE,showTitle = FALSE,removeNonMutated=T)

# Signatures
extractSignatures(mat,)
missense.se = signatureEnrichment(maf = missense_all, sig_res = )

## PATHWAYS ###
# Pathway analysis + custom plot 
p1= pathways(maf=missense_all, pathdb='smgbp')
plotPathways(maf=missense_all, pathlist = p1)
p2=pathways(maf=missense_all, pathdb='sigpw', plotType = 'treemap')
plotPathways(maf=missense_all, pathlist = p2)

# Custom Plotting of Bar [1]
plot_pathways_bar <- function(data, col = "#f39c12", fontSize = 1) {
  # Ensure data is in the correct format
  if (!("fraction_affected" %in% colnames(data)) || !("n_affected_genes" %in% colnames(data)) || !("N" %in% colnames(data)) || !("Pathway" %in% colnames(data))) {
    stop("Data must contain columns: fraction_affected, n_affected_genes, N, and Pathway")
  }
  
  # Order the data by fraction_affected
  data <- data %>%
    arrange(desc(fraction_affected))
  
  # Create the bar plot
  ggplot(data, aes(x = fraction_affected, y = reorder(Pathway, N))) +
    geom_bar(stat = "identity", fill = col) +
    geom_text(aes(x = 1, label = paste(n_affected_genes, "/", N)), 
              hjust = -0.1, size = fontSize * 3, vjust = 0.5) + # Set x to 1 for all labels
    scale_x_continuous(limits = c(0, 1)) + # Limit x-axis to 1
    theme_minimal() +
    theme(panel.grid.major = element_blank(), 
          panel.grid.minor = element_blank(),
          axis.text.y = element_text(size = fontSize * 10),
          axis.title.x = element_text(size = fontSize * 12),
          axis.title.y = element_text(size = fontSize * 12),
          plot.title = element_text(size = fontSize * 14, face = "bold")) +
    labs(x = "Fraction Affected", y = "Pathway", 
         title = "Fraction of Affected Genes by Pathway")
}
plot_pathways_bar(p1)
plot_pathways_bar(p2)

## COMPARE COHORT to tcga 
mutload = tcgaCompare(maf = missense_all, cohortName = 'ALL', logscale = TRUE, capture_size = 50)

### DRUGGABILIY
dgi = drugInteractions(maf = missense_all, top = 100, fontSize = 0.75)
ttn.dgi = drugInteractions(genes = "TTN", drugs = TRUE)
ttn.dgi[,.(Gene, interaction_types, drug_name, drug_claim_name)]

