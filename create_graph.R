# Microglia Gene Regulatory Network Construction
# - Import SCENIC regulons and OmniPath interactions
# - Build edge list (PPI + regulon + complex), process HLA-CLASS2
# - Output: mic_g_edges_all, mic_g_nodes_all, mic_g_gene_mathys, mic_g_ad_gene_yang, mic_g_drugbank_data_filtered, mic_g_gene_mean_cpm



##########
# 0. Setup
##########
library(tidyverse)
library(OmnipathR)
library(igraph)
library(purrr)

# Version Check
sessionInfo()
packageVersion("OmnipathR")

# Base directory
dir <- "path/to/AD_Drug_Repurposing_project"


##########
# 1. Input
##########
data_dir <- file.path(dir, "1-2. graph/data")

mic_gene_mathys <- readRDS(file.path(data_dir, "mic_gene_mathys.rds"))
mic_ad_gene_yang <- readRDS(file.path(data_dir, "mic_ad_gene_yang.rds"))
mic_drugbank_data_filtered <- readRDS(file.path(data_dir, "mic_drugbank_data_filtered.rds"))
mic_gene_mean_cpm <- readRDS(file.path(data_dir, "mic_gene_mean_cpm.rds"))


################
# 2. Import Data
################

##############
## 2-1. SCENIC
# SCENIC Result Import
# import & filter
mic_regulon_mathys <- read_csv(file.path(dir, "1-1. pyscenic/data/gene_regulon_df_long.csv"))
mic_regulon_mathys <- mic_regulon_mathys[mic_regulon_mathys$transcription_factor %in% mic_gene_mathys & mic_regulon_mathys$target_gene %in% mic_gene_mathys,]

# # Check
# dim(mic_regulon_mathys)
# length(unique(mic_regulon_mathys$transcription_factor))
# sort(table(mic_regulon_mathys$transcription_factor), decreasing = TRUE)
# head(mic_regulon_mathys)

###########################################
## 2-2. Import Omnipath & Initial Filtering
# Get interactions with curation
pathways <- omnipath()
write.csv(pathways, file.path(data_dir, "omnipath_pathways.csv"), row.names = FALSE)

# Read annotation: "OmnipathR_3.16.0 omnipath() with , Oct 29, 2025"
pathways <- read.csv(file.path(data_dir, "omnipath_pathways.csv"))

# Subset by mic_gene_mathys
mic_interaction_mathys <- pathways %>%
  dplyr::filter(
    map_lgl(source_genesymbol, ~all(strsplit(.x, "_")[[1]] %in% mic_gene_mathys)) &
      map_lgl(target_genesymbol, ~all(strsplit(.x, "_")[[1]] %in% mic_gene_mathys)) &
      is_directed == 1 &
      curation_effort >= 1
  )

# All complexes
mic_cplx_all <- unique(c(
  mic_interaction_mathys$source_genesymbol[grepl("_", mic_interaction_mathys$source_genesymbol)],
  mic_interaction_mathys$target_genesymbol[grepl("_", mic_interaction_mathys$target_genesymbol)]
))

# Exclude ligand-receptor interactions
# Get intercellular data with curation
icn <- intercell_network(high_confidence = TRUE)
write.csv(icn, file.path(data_dir, "omnipath_icn.csv"), row.names = FALSE)

# Read annotation: "OmnipathR_3.16.0 omnipath() with , Oct 29, 2025"
icn <- read.csv(file.path(data_dir, "omnipath_icn.csv"))
mic_interaction_mathys_filtered <- mic_interaction_mathys %>%
  anti_join(icn, by = c("source_genesymbol", "target_genesymbol"))

# Get the rows that were removed (those that ARE in icn)
removed_intercell_interaction <- mic_interaction_mathys %>%
  semi_join(icn, by = c("source_genesymbol", "target_genesymbol"))


#####################
# 3. Create Edge Data
#####################

################################
## 3-1. Combine All Interactions
# Interaction
edges_interaction <- mic_interaction_mathys_filtered %>%
  dplyr::select(source = source_genesymbol, target = target_genesymbol)

# Regulon
edges_regulon <- mic_regulon_mathys %>%
  dplyr::select(source = transcription_factor, target = target_gene)

# Complex
## Build a named list: complex -> its vector of subunits
comp_list <- setNames(
  lapply(mic_cplx_all, function(z) strsplit(z, "_")[[1]]),
  mic_cplx_all
)

## Initialize an empty tibble for edges
edges_complex <- tibble(source = character(), target = character())

## Iterate complexes in order of increasing size
for (parent in names(sort(sapply(comp_list, length)))) {
  parent_subs <- comp_list[[parent]]
  
  children <- names(comp_list)[
    sapply(names(comp_list), function(c) {
      c_subs <- comp_list[[c]]
      length(c_subs) < length(parent_subs) && all(c_subs %in% parent_subs)
    })
  ]
  
  if (length(children) == 0) {
    # Minimal complex: connect subunits
    edges_complex <- bind_rows(
      edges_complex,
      tibble(source = parent_subs, target = parent)
    )
  } else {
    # Find Maximal children (not contained in other children)
    maximal_children <- children[
      sapply(children, function(c1) {
        !any(sapply(children, function(c2) {
          c1 != c2 && all(comp_list[[c1]] %in% comp_list[[c2]])
        }))
      })
    ]
    
    # Connect all maximal children
    for (child in maximal_children) {
      edges_complex <- bind_rows(
        edges_complex,
        tibble(source = child, target = parent)
      )
      
      # Add edges for new subunits
      new_subs <- setdiff(parent_subs, comp_list[[child]])
      if (length(new_subs) > 0) {
        edges_complex <- bind_rows(
          edges_complex,
          tibble(source = new_subs, target = parent)
        )
      }
    }
  }
}

## Deduplicate
edges_complex <- edges_complex %>% distinct()

# Combine both edge lists
edges_all <- rbind(edges_interaction, edges_regulon, edges_complex)
edges_ppi <- rbind(edges_interaction, edges_complex)

# Remove any duplicate edges and self loop
mic_edges_all <- edges_all %>%
  filter(source != target) %>%
  distinct()
mic_edges_ppi <- edges_ppi %>%
  filter(source != target) %>%
  distinct()

#############
## 3-2. Check
nrow(mic_edges_all)
nrow(mic_edges_ppi)
length(unique(union(edges_interaction$source, edges_interaction$target)))
length(unique(union(edges_regulon$source, edges_regulon$target)))
length(unique(union(edges_complex$source, edges_complex$target)))
length(unique(union(mic_edges_all$source, mic_edges_all$target)))


###################
## 3-1. HLA Class 2
# Define the HLA genes
hla_genes <- c("HLA-DPA1", "HLA-DRA", "HLA-DOA", "HLA-DMB", "HLA-DPB1")

# Work with a copy
mic_edges_processed <- mic_edges_all

# Function to check if a node contains HLA genes
has_hla <- function(node) {
  genes <- unlist(strsplit(node, "_"))
  any(genes %in% hla_genes)
}

# Replace any node containing HLA genes with "HLA-CLASS2"
mic_edges_processed$source <- ifelse(sapply(mic_edges_processed$source, has_hla),
                                     "HLA-CLASS2", mic_edges_processed$source)
mic_edges_processed$target <- ifelse(sapply(mic_edges_processed$target, has_hla),
                                     "HLA-CLASS2", mic_edges_processed$target)

# Remove self-loops (HLA-CLASS2 -> HLA-CLASS2) and duplicates
mic_edges_processed <- mic_edges_processed %>%
  filter(source != target) %>%
  distinct()

# Replace in mic_ad_gene_yang
mic_ad_gene_yang <- ifelse(mic_ad_gene_yang %in% hla_genes, "HLA-CLASS2", mic_ad_gene_yang)
mic_ad_gene_yang <- unique(mic_ad_gene_yang)

# Keep first HLA occurrence per drug, then replace with "HLA-CLASS2"
mic_drugbank_data_filtered <- mic_drugbank_data_filtered %>%
  group_by(name) %>%
  dplyr::filter(!(polypeptide_gene_name %in% hla_genes) |
                  !duplicated(polypeptide_gene_name %in% hla_genes)) %>%
  ungroup() %>%
  dplyr::mutate(polypeptide_gene_name = ifelse(polypeptide_gene_name %in% hla_genes,
                                               "HLA-CLASS2",
                                               polypeptide_gene_name)) %>%
  dplyr::mutate(drug = name, target = polypeptide_gene_name)


# Filter for microglial gene network
mic_g_edges_all <- mic_edges_processed
mic_g_nodes_all <- unique(union(mic_g_edges_all$source, mic_g_edges_all$target))
mic_g_gene_mathys <- mic_gene_mathys[mic_gene_mathys %in% mic_g_nodes_all]
mic_g_ad_gene_yang <- mic_ad_gene_yang[mic_ad_gene_yang %in% mic_g_nodes_all]
mic_g_drugbank_data_filtered <- mic_drugbank_data_filtered[mic_drugbank_data_filtered$polypeptide_gene_name %in% mic_g_nodes_all,]
mic_g_gene_mean_cpm <- mic_gene_mean_cpm[mic_gene_mean_cpm$gene %in% mic_g_nodes_all,]


#############################
# 4. Output for Infomap & RWR
#############################
infomap_dir <- file.path(dir, "2. infomap/data")

write.csv(mic_g_edges_all, file.path(infomap_dir, "mic_g_edges_all.csv"), row.names = FALSE)
write.csv(mic_g_nodes_all, file.path(infomap_dir, "mic_g_nodes_all.csv"), row.names = FALSE)
write.csv(mic_g_gene_mathys, file.path(infomap_dir, "mic_g_gene_mathys.csv"), row.names = FALSE)
write.csv(mic_g_gene_mean_cpm, file.path(infomap_dir, "mic_g_gene_mean_cpm.csv"), row.names = FALSE)
write.csv(mic_g_ad_gene_yang, file.path(infomap_dir, "mic_g_ad_gene_yang.csv"), row.names = FALSE)
write.csv(mic_g_drugbank_data_filtered, file.path(infomap_dir, "mic_g_drugbank_data_filtered.csv"), row.names = FALSE)
