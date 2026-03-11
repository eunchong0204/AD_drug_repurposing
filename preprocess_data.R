# Microglia Gene Expression Preprocessing
# - Import disease genes (Yang et al.), DrugBank, and Mathys 2023 scRNA-seq
# - Filter samples/genes, compute CPM, subset protein-coding genes, filter AD genes and Drug targets
# - Output: mic_gene_mathys, mic_ad_gene_yang, mic_drugbank_data_filtered, mic_gene_mean_cpm



##########
# 0. Setup
##########
library(tidyverse)
library(readxl)
library(ggplot2)
library(patchwork)
library(igraph)
library(biomaRt)
library(purrr)

# Version Check
sessionInfo()
packageVersion("biomaRt")

# Base directory
dir <- "path/to/AD_Drug_Repurposing_project"


################
# 1. Import Data
################

data_dir <- file.path(dir, "0. data")

############################
## 1-1. Import Disease Genes
# Read the Yang's supplementary table
yang_data <- read_excel(
  file.path(data_dir, "disease_genes/41588_2023_1506_MOESM3_ESM.xlsx"),
  sheet = "Supplementary Table 6c",
  skip = 1
)

# Keep only the specified columns
ad_gene_yang_df <- yang_data %>%
  dplyr::select(
    `microglia eQTL genes (RASQUAL$)`,
    `microglia eQTL genes (LMM#)`,
    `microglia eQTL genes (Kosoy et al. 2022)`
  ) %>%
  dplyr::mutate(
    across(everything(), ~ ifelse(.x == "NA", NA, .x))
  )

# Extract all unique genes
ad_gene_yang <- ad_gene_yang_df %>%
  pivot_longer(cols = everything(), values_to = "genes") %>%
  filter(!is.na(genes)) %>%
  separate_rows(genes, sep = ";") %>%
  mutate(genes = trimws(genes)) %>%
  pull(genes) %>%
  unique()

#########################
## 1-2. Import Drug Genes
# Import the drugbank Excel file
drugbank_data <- read_excel(file.path(data_dir, "drug_genes/drugbank_full_database_02jan2025.xlsx"))

# Keep only specific columns
drugbank_data <- drugbank_data %>%
  dplyr::select(name, groups, target_organism, target_actions, target_known_action, polypeptide_name, polypeptide_gene_name)

# Get filtered data (approved, no withdrawn, neither NA nor unknown in target_actions)
## Include Masitinib for further validation, but Masitinib was excluded for the main validation
drugbank_data_filtered <- drugbank_data %>%
  dplyr::filter((target_organism == "Humans" &
                   grepl("\\bapproved\\b", groups, ignore.case = TRUE) &
                   !grepl("withdrawn", groups, ignore.case = TRUE) &
                   !is.na(target_actions) &
                   !grepl("unknown", target_actions, ignore.case = TRUE)) |
                  name %in% c("Masitinib")) %>%
  dplyr::mutate(drug_name = name)

###################################
## 1-3. Import & filter RNAseq Data
# Import the microglia gene expression data from mathys_2023
mic_expression_mathys <- read.csv(file.path(data_dir, "rnaseq_data/Mic_expression.csv"))
rownames(mic_expression_mathys) <- mic_expression_mathys[,1]
mic_expression_mathys <- mic_expression_mathys[,-1]

# Create metadata from mic_expression_mathys
mic_expression_mathys_meta <- data.frame(
  id = colnames(mic_expression_mathys),
  total_counts = colSums(mic_expression_mathys, na.rm = TRUE),
  detected_genes = colSums(mic_expression_mathys > 0, na.rm = TRUE)
)

# Plot - total counts
p1 <- ggplot(mic_expression_mathys_meta, aes(x = "", y = total_counts)) +
  geom_violin(fill = "lightblue", alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.6, color = "red", size = 1) +
  scale_y_log10() +
  labs(title = "Distribution of Total Counts",
       y = "Total Counts (log10 scale)",
       x = "") +
  theme_minimal()

# Plot - detected genes
p2 <- ggplot(mic_expression_mathys_meta, aes(x = "", y = detected_genes)) +
  geom_violin(fill = "lightgreen", alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.6, color = "blue", size = 1) +
  labs(title = "Distribution of Detected Genes",
       y = "Number of Detected Genes",
       x = "") +
  theme_minimal()

# Display
p1 + p2

# Filter samples
keep <- mic_expression_mathys_meta$total_counts >= 100000 & mic_expression_mathys_meta$detected_genes >= 10000
mic_expression_mathys <- mic_expression_mathys[, keep]
mic_expression_mathys_meta <- mic_expression_mathys_meta[keep,]

# Compute CPM
mic_cpm_mathys <- sweep(mic_expression_mathys, 2, colSums(mic_expression_mathys), "/") * 1e6

# Filter genes: keep genes with CPM > 5 in at least 80% of samples
min_samples <- ceiling(0.8 * ncol(mic_cpm_mathys))
keep_genes <- rowSums(mic_cpm_mathys > 5) >= min_samples

# Apply gene filter
mic_expression_mathys_filtered <- mic_expression_mathys[keep_genes, ]
mic_cpm_mathys_filtered <- mic_cpm_mathys[keep_genes, ]

# Subset for protein coding genes
# Connect to Ensembl
mart <- useEnsembl(biomart = "ensembl", dataset = "hsapiens_gene_ensembl", version = 113)
# Query for gene symbols + biotype
allGenes <- rownames(mic_expression_mathys_filtered)
annot <- getBM(attributes = c("hgnc_symbol", "gene_biotype"), filters = "hgnc_symbol", values = allGenes, mart = mart)
write.csv(annot, file.path(data_dir, "etc/gene_annotations.csv"), row.names = FALSE)

# Read annotation: "biomaRt_2.64.0, Ensemble v10.113, Aug 21, 2025"
annot <- read.csv(file.path(data_dir, "etc/gene_annotations.csv"))

# Keep only protein_coding
protein_coding <- annot$hgnc_symbol[annot$gene_biotype == "protein_coding"]

# Subset
mic_expression_mathys_filtered_pc <- mic_expression_mathys_filtered[rownames(mic_expression_mathys_filtered) %in% protein_coding, ]

# microglial genes, AD genes, filtered drugbank data
mic_gene_mathys <- rownames(mic_expression_mathys_filtered_pc)
mic_ad_gene_yang <- ad_gene_yang[ad_gene_yang %in% mic_gene_mathys]
mic_drugbank_data_filtered <- drugbank_data_filtered %>%
  dplyr::filter(polypeptide_gene_name %in% mic_gene_mathys)

# mean CPM per gene
mean_cpm_df <- data.frame(
  gene = rownames(mic_expression_mathys_filtered_pc),
  mean_cpm = rowMeans(mic_cpm_mathys_filtered[rownames(mic_expression_mathys_filtered_pc), ])
)
mean_cpm_df$rank <- rank(-mean_cpm_df$mean_cpm)
mic_gene_mean_cpm <- mean_cpm_df[order(mean_cpm_df$rank), ]

# Check mic_genes
marker_genes <- read_excel(file.path(data_dir, "etc/Supplementary_Data_19_ssREAD_Wang_2023_nature_comms.xlsx"),
                           col_names = TRUE,
                           skip = 1)
marker_list <- setNames(strsplit(marker_genes$Genes, ", "), marker_genes$`Cell type`)

# View marker genes for microglia
marker_list$Microglia
marker_list$Microglia %in% mic_gene_mathys
# Check the ranking of mean cpm for each markers
mic_gene_mean_cpm$rank[mic_gene_mean_cpm$gene == marker_list$Microglia[1]]/nrow(mic_gene_mean_cpm)
mic_gene_mean_cpm$rank[mic_gene_mean_cpm$gene == marker_list$Microglia[2]]/nrow(mic_gene_mean_cpm)
mic_gene_mean_cpm$rank[mic_gene_mean_cpm$gene == marker_list$Microglia[3]]/nrow(mic_gene_mean_cpm)
mic_gene_mean_cpm$rank[mic_gene_mean_cpm$gene == marker_list$Microglia[4]]/nrow(mic_gene_mean_cpm)

###################
## 1-4. SCENIC Data
# Output expression data for SCENIC
# Calculate CPM
library_sizes <- colSums(mic_expression_mathys_filtered_pc)
cpm_matrix <- sweep(mic_expression_mathys_filtered_pc, 2, library_sizes, "/") * 1e6
# Apply log(CPM + 1) transformation
log_cpm_plus1 <- log(cpm_matrix + 1)
# Check the result
mic_logcpm_expression_mathys_filtered_pc <- log_cpm_plus1
# Write table
write.table(mic_logcpm_expression_mathys_filtered_pc,
            file = file.path(dir, "1-1. pyscenic/resource/mic_logcpm_expression_mathys_filtered_pc.csv"),
            sep = "\t", row.names = TRUE, col.names = TRUE, quote = FALSE)


###########
# 2. Output
###########
out_dir <- file.path(dir, "1-2. graph/data")

saveRDS(mic_gene_mathys, file.path(out_dir, "mic_gene_mathys.rds"))
saveRDS(mic_ad_gene_yang, file.path(out_dir, "mic_ad_gene_yang.rds"))
saveRDS(mic_drugbank_data_filtered, file.path(out_dir, "mic_drugbank_data_filtered.rds"))
saveRDS(mic_gene_mean_cpm, file.path(out_dir, "mic_gene_mean_cpm.rds"))
