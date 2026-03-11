# Microglial Network Drug Repurposing — Infomap, RWR, and Drug Similarity
# - Infomap clustering with Reactome ORA and network/enrichment visualization
# - RWR scoring, shortest path annotation, heatmaps, cumulative plots
# - Drug similarity heatmap with combination threshold (Dabrafenib/Trametinib ref)
# - Output: fig_infomap_clusters.pdf, fig_rwr_*, fig_bc_heatmap_*, fig_drug_sim_heatmap.pdf, Supplementary_data.xlsx



##########
# 0. Setup
##########
library(ggplot2)
library(patchwork)
library(igraph)
library(tidyverse)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ReactomePA)
library(openxlsx)
library(ggraph)
library(gridExtra)
library(reshape2)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(ggrepel)

# Version Check
sessionInfo()
packageVersion("clusterProfiler")
packageVersion("ReactomePA")

dir <- "path/to/AD_Drug_Repurposing_project"


################
# 1. Import Data
################
data_dir    <- file.path(dir, "3. pyrwr/data")
pyrwr_dir   <- file.path(dir, "3. pyrwr/results")
infomap_dir <- file.path(dir, "2. infomap/results")
result_dir  <- file.path(dir, "5. results")
figure_dir  <- file.path(dir, "5. results/figures")

# Data
mic_g_ad_gene_yang <- read.csv(file.path(data_dir, "mic_g_ad_gene_yang.csv"))
mic_g_nodes_all <- read.csv(file.path(data_dir, "mic_g_nodes_all.csv"))
mic_g_edges_all <- read.csv(file.path(data_dir, "mic_g_edges_all.csv"))
mic_g_drugbank_data_filtered <- read.csv(file.path(data_dir, "mic_g_drugbank_data_filtered.csv"))

# Infomap
infomap_result <- read.csv(file.path(infomap_dir, "infomap_result.csv"))

# RWR
rwr_l0_m3 <- read.csv(file.path(pyrwr_dir, "rwr_score_matrix_level0_module3_c_010_perm_1000_seed_42.csv"))
rwr_l0_m1 <- read.csv(file.path(pyrwr_dir, "rwr_score_matrix_level0_module1_c_010_perm_1000_seed_42.csv"))
rwr_gene_bc_cntrbs_l0_m3 <- read.csv(file.path(pyrwr_dir, "rwr_gene_bc_contributions_level0_module3_c_010_perm_1000_seed_42.csv"))
rwr_gene_bc_cntrbs_l0_m1 <- read.csv(file.path(pyrwr_dir, "rwr_gene_bc_contributions_level0_module1_c_010_perm_1000_seed_42.csv"))
rank_l0_m3 <- read.csv(file.path(pyrwr_dir, "rwr_ranking_level0_module3_c_010_perm_1000_seed_42.csv"))
rank_l0_m1 <- read.csv(file.path(pyrwr_dir, "rwr_ranking_level0_module1_c_010_perm_1000_seed_42.csv"))
rwr_sim_matrix <- read.csv(file.path(pyrwr_dir, "rwr_similarity_matrix_level0_module3_c_010_perm_1000_seed_42.csv"))


###################
# 2. PA for Infomap
###################

###########################
# 2-1. Run pathway analysis
# Set background
background <- mic_g_nodes_all$x

# Function to clean gene names (remove complexes with "_")
clean_gene_names <- function(gene_string) {
  genes <- strsplit(gene_string, ";")[[1]]
  genes <- trimws(genes)
  clean_genes <- genes[!grepl("_", genes)]
  return(clean_genes)
}

# Convert background to Entrez IDs (needed for Reactome)
background_entrez <- bitr(background,
                          fromType = "SYMBOL",
                          toType = "ENTREZID",
                          OrgDb = org.Hs.eg.db,
                          drop = TRUE)$ENTREZID

# Initialize list
pa_results_list <- list()

# Loop through each row
for (i in 1:nrow(infomap_result)) {
  module_name <- infomap_result$module[i]
  print(paste("Processing:", module_name))

  # Clean gene list
  gene_list <- clean_gene_names(infomap_result$cluster_gene_names[i])

  # Convert to Entrez IDs for Reactome
  gene_list_entrez <- bitr(gene_list,
                           fromType = "SYMBOL",
                           toType = "ENTREZID",
                           OrgDb = org.Hs.eg.db,
                           drop = TRUE)

  # Run Reactome enrichment
  reactome_result <- enrichPathway(
    gene          = gene_list_entrez$ENTREZID,
    universe      = background_entrez,
    organism      = "human",
    pAdjustMethod = "BH",
    pvalueCutoff  = 1,
    qvalueCutoff  = 1,
    readable      = TRUE,
    minGSSize     = 15,
    maxGSSize     = 500
  )

  # Store results
  pa_results_list[[module_name]] <- list()

  # Store Reactome results
  if (!is.null(reactome_result) && nrow(reactome_result) > 0) {
    pa_results_list[[module_name]]$reactome <- reactome_result
    pa_results_list[[module_name]]$n_mapped_genes <- nrow(gene_list_entrez)

  } else {
    pa_results_list[[module_name]]$reactome <- NULL
    pa_results_list[[module_name]]$n_mapped_genes <- nrow(gene_list_entrez)
  }
}

# Save
saveRDS(pa_results_list, file.path(result_dir, "pa_results_ad_cluster.rds"))

# Load
pa_results_list <- readRDS(file.path(result_dir, "pa_results_ad_cluster.rds"))

########################################
# 2-2. Calculate average -log10(q-value)
# Initialize a vector
avg_neg_log_adjp <- numeric(nrow(infomap_result))
names(avg_neg_log_adjp) <- infomap_result$module

for (i in 1:length(pa_results_list)) {
  module_name <- names(pa_results_list)[i]
  
  if (!is.null(pa_results_list[[module_name]]$reactome)) {
    # Get sig pathways
    sig_pathways <- pa_results_list[[module_name]]$reactome[
      pa_results_list[[module_name]]$reactome$p.adjust < 0.05, ]
    
    # Calculate avg
    if (nrow(sig_pathways) > 0) {
      avg_neg_log_adjp[module_name] <- mean(-log10(sig_pathways$p.adjust))
    } else {
      avg_neg_log_adjp[module_name] <- 0
    }
  } else {
    # No Reactome results, set to 0
    avg_neg_log_adjp[module_name] <- 0
  }
}

# Add to Infomap_result
infomap_result$avg_neg_log_adjp <- avg_neg_log_adjp[infomap_result$module]


########################
# 3. Figures for Infomap
########################

########################
# 3-1. Graph for modules
# Create the full graph
g_full <- graph_from_data_frame(mic_g_edges_all, directed = TRUE)

# Plotting function
plot_network <- function(module_name, g_full, infomap_result) {
  
  # Extract module data
  module_data <- infomap_result[infomap_result$module == module_name, ]
  ad_genes <- trimws(strsplit(module_data$ad_gene_names, ";")[[1]])
  cluster_genes <- trimws(strsplit(module_data$cluster_gene_names, ";")[[1]])
  
  # Create subgraph
  g <- induced_subgraph(g_full, V(g_full)[V(g_full)$name %in% cluster_genes])
  
  # Simple color scheme
  V(g)$color <- ifelse(V(g)$name %in% ad_genes, "#E74C3C", "#AED6F1")
  V(g)$label <- ifelse(V(g)$name %in% ad_genes, V(g)$name, NA)
  V(g)$size <- ifelse(V(g)$name %in% ad_genes, 2.5, 1.5)
  
  n_ad <- sum(V(g)$name %in% ad_genes)
  n_total <- length(V(g))
  
  set.seed(42)
  ggraph(g, layout = "fr") +
    geom_edge_link(color = "gray70", width = 0.2, alpha = 0.3,
                   arrow = arrow(length = unit(1, 'mm'), type = "closed"),
                   end_cap = circle(1.5, 'mm')) +
    geom_node_point(aes(color = color, size = size)) +
    geom_node_text(aes(label = label), size = 3, repel = TRUE,
                   max.overlaps = Inf, fontface = "bold",
                   segment.size = 0.2, segment.color = "gray40") +
    scale_color_identity() +
    scale_size_identity() +
    theme_void() +
    labs(title = module_name,
         subtitle = paste0(n_ad, " AD genes / ", n_total, " total genes")) +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray30"),
          plot.margin = margin(20, 20, 20, 20),
          plot.background = element_rect(fill = "white", color = NA))
}

# Usage:
p0_3 <- plot_network("level0_module3", g_full, infomap_result)
p0_1 <- plot_network("level0_module1", g_full, infomap_result)
p1_1_26 <- plot_network("level1_module1:26", g_full, infomap_result)
p1_1_1 <- plot_network("level1_module1:1", g_full, infomap_result)
p1_3_6 <- plot_network("level1_module3:6", g_full, infomap_result)
p1_3_3 <- plot_network("level1_module3:3", g_full, infomap_result)

########################
# 3-2. Enrichment figure

# 3-2-1. Dotplots
# level0_module3
reactome_l0_m3 <- pa_results_list$level0_module3$reactome

# Define pathways to present
selected_pathways_l0_m3 <- c(
  "Programmed Cell Death",
  "Apoptosis",
  "Intrinsic Pathway for Apoptosis",
  "Macroautophagy",
  "Autophagy",
  "Pyroptosis",
  "Inflammasomes",
  "Cytokine Signaling in Immune system",
  "TNF signaling",
  "NOD1/2 Signaling Pathway",
  "Nucleotide-binding domain, leucine rich repeat containing receptor (NLR) signaling pathways"
)

# Subset selected pathways
idx_l0_m3 <- which(reactome_l0_m3$Description %in% selected_pathways_l0_m3)
reactome_filtered_l0_m3 <- reactome_l0_m3
reactome_filtered_l0_m3@result <- reactome_l0_m3@result[idx_l0_m3, ]

# Shorten the pathway name
reactome_filtered_l0_m3@result$Description <- gsub(
  "Nucleotide-binding domain, leucine rich repeat containing receptor \\(NLR\\) signaling pathways",
  "NLR signaling pathways",
  reactome_filtered_l0_m3@result$Description
)

# Plot
p3_l0_m3 <- dotplot(reactome_filtered_l0_m3,
                    showCategory = length(idx_l0_m3),
                    title = "level0_module3") +
  scale_x_continuous(limits = c(0, 0.2))


# level0_module1
reactome_l0_m1 <- pa_results_list$level0_module1$reactome
selected_pathways_l0_m1 <- c(
  "Signaling by Receptor Tyrosine Kinases",
  "GPCR downstream signalling",
  "MAPK family signaling cascades",
  "Signalling to ERKs",
  "Negative regulation of the PI3K/AKT network",
  "Integrin signaling",
  "Signaling by Interleukins",
  "DAP12 signaling",
  "Signaling by Non-Receptor Tyrosine Kinases"
)
idx_l0_m1 <- which(reactome_l0_m1$Description %in% selected_pathways_l0_m1)
reactome_filtered_l0_m1 <- reactome_l0_m1
reactome_filtered_l0_m1@result <- reactome_l0_m1@result[idx_l0_m1, ]
reactome_filtered_l0_m1@result$Description <- gsub(
  "Nucleotide-binding domain, leucine rich repeat containing receptor \\(NLR\\) signaling pathways",
  "NLR signaling pathways",
  reactome_filtered_l0_m1@result$Description
)
p3_l0_m1 <- dotplot(reactome_filtered_l0_m1, 
                    showCategory = length(idx_l0_m1),
                    title = "level0_module1") +
  scale_x_continuous(limits = c(0, 0.15))

# 3-2-2. cnet
plot_pathway_gene_network <- function(module_name, reactome_filtered, infomap_result) {
  
  # Get AD genes for a module
  module_data <- infomap_result[infomap_result$module == module_name, ]
  ad_genes_in_cluster <- trimws(unlist(strsplit(module_data$ad_gene_names, ";")))

  # Prepare edge data (pathway-gene connections)
  edges_list <- list()
  for (i in 1:nrow(reactome_filtered@result)) {
    pathway <- reactome_filtered@result$Description[i]
    genes <- unlist(strsplit(reactome_filtered@result$geneID[i], "/"))
    
    # Keep ALL genes
    edges_list[[i]] <- data.frame(
      from = pathway,
      to = genes,
      stringsAsFactors = FALSE
    )
  }
  
  edges_df <- do.call(rbind, edges_list)

  # Create nodes data
  all_genes_in_edges <- unique(edges_df$to)
  all_pathways_in_edges <- unique(edges_df$from)
  
  pathway_nodes <- data.frame(
    name = all_pathways_in_edges,
    type = "pathway",
    stringsAsFactors = FALSE
  )
  
  gene_nodes <- data.frame(
    name = all_genes_in_edges,
    type = "gene",
    stringsAsFactors = FALSE
  )
  
  nodes_df <- rbind(pathway_nodes, gene_nodes)

    # Create igraph object
  g <- graph_from_data_frame(edges_df, directed = FALSE, vertices = nodes_df)
  
  # Set node attributes
  V(g)$is_ad <- V(g)$name %in% ad_genes_in_cluster
  V(g)$color <- ifelse(V(g)$type == "pathway", "#3498DB",
                       ifelse(V(g)$is_ad, "#E74C3C", "#AED6F1"))
  V(g)$size <- ifelse(V(g)$type == "pathway", 6,
                      ifelse(V(g)$is_ad, 4, 3))
  V(g)$shape <- ifelse(V(g)$type == "pathway", "square", "circle")
  V(g)$label <- ifelse(V(g)$type == "pathway" | V(g)$is_ad, V(g)$name, NA)
  
  # Create the plot
  set.seed(1234)
  p <- ggraph(g, layout = "fr") +
    geom_edge_link(color = "gray70", width = 0.5, alpha = 0.5) +
    geom_node_point(aes(color = color, size = size, shape = shape)) +
    geom_node_text(aes(label = label), size = 3, repel = TRUE,
                   max.overlaps = Inf, fontface = "bold",
                   segment.size = 0.2, segment.color = "gray50") +
    scale_color_identity() +
    scale_size_identity() +
    scale_shape_identity() +
    theme_void() +
    labs(title = paste0("Reactome Pathways - ", module_name)) +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
          plot.margin = margin(20, 20, 20, 20))
  
  return(p)
}

p_cnet_l0_m1 <- plot_pathway_gene_network("level0_module1", reactome_filtered_l0_m1, infomap_result)
p_cnet_l0_m3 <- plot_pathway_gene_network("level0_module3", reactome_filtered_l0_m3, infomap_result)

#############
# 3-3. Output
# Row 1: A | A_sub | B | C
col_A_main <- p0_3
col_A_sub  <- p1_3_6 / p1_3_3

row1 <- col_A_main + col_A_sub + p3_l0_m3 + p_cnet_l0_m3 +
  plot_layout(widths = c(3, 1.5, 1.2, 2.5), nrow = 1)

# Row 2: D | D_sub | E | F
col_D_main <- p0_1
col_D_sub  <- p1_1_26 / p1_1_1

row2 <- col_D_main + col_D_sub + p3_l0_m1 + p_cnet_l0_m1 +
  plot_layout(widths = c(3, 1.5, 1.2, 2.5), nrow = 1)

# Combine
final_figure <- row1 / row2 +
  plot_annotation(tag_levels = list(c("A", "", "", "B", "C", "D", "", "", "E", "F")))

# Save
ggsave(file.path(figure_dir, "fig_infomap_clusters.pdf"),
       final_figure, width = 24, height = 16)


########
# 4. RWR
########

######################################
# 4-1. Data import and Add information 

# Extract AD genes for module 3
ad_genes_mod3 <- infomap_result$ad_gene_names[infomap_result$module == "level0_module3"]
ad_genes_mod3 <- unlist(strsplit(ad_genes_mod3, ";"))
ad_gene_col <- ifelse(rwr_l0_m3$gene %in% ad_genes_mod3, "yes", "no")
rwr_l0_m3 <- cbind(rwr_l0_m3[, "gene", drop = FALSE],
                   ad_gene = ad_gene_col,
                   rwr_l0_m3[, -1])
rwr_l0_m3 <- rwr_l0_m3 %>% dplyr::arrange(-AD)

# For module 1
ad_genes_mod1 <- infomap_result$ad_gene_names[infomap_result$module == "level0_module1"]
ad_genes_mod1 <- unlist(strsplit(ad_genes_mod1, ";"))
ad_gene_col <- ifelse(rwr_l0_m1$gene %in% ad_genes_mod1, "yes", "no")
rwr_l0_m1 <- cbind(rwr_l0_m1[, "gene", drop = FALSE],
                   ad_gene = ad_gene_col,
                   rwr_l0_m1[, -1])
rwr_l0_m1 <- rwr_l0_m1 %>% dplyr::arrange(-AD)

###########################
# 4-2. Path to non AD genes
# Function to find paths from AD genes to non-AD genes
find_ad_paths <- function(rwr_data, edge_data, top_n = 100) {
  
  g <- graph_from_data_frame(edge_data, directed = FALSE)
  
  top_genes    <- rwr_data[1:min(top_n, nrow(rwr_data)), ]
  non_ad_genes <- top_genes[top_genes$ad_gene == "no", "gene"]
  ad_genes     <- rwr_data[rwr_data$ad_gene == "yes", "gene"]
  
  path_list <- list()
  
  for (target in non_ad_genes) {
    if (!(target %in% V(g)$name)) next
    
    min_length   <- Inf
    target_paths <- character()
    
    for (ad_gene in ad_genes) {
      if (!(ad_gene %in% V(g)$name)) next
      
      # Get ALL shortest paths
      all_paths <- all_shortest_paths(g, from = ad_gene, to = target)$res
      
      if (length(all_paths) > 0) {
        path_length <- length(all_paths[[1]]) - 1
        path_strings <- sapply(all_paths, function(p) paste(V(g)[p]$name, collapse = ">"))
        
        if (path_length < min_length) {
          min_length   <- path_length
          target_paths <- path_strings
        } else if (path_length == min_length) {
          target_paths <- c(target_paths, path_strings)
        }
      }
    }
    
    if (length(target_paths) > 0) {
      path_list[[target]] <- paste(unique(target_paths), collapse = ";")
    }
  }
  
  return(path_list)
}

# Run for modules
path_list_l0_m1 <- find_ad_paths(rwr_l0_m1, mic_g_edges_all, top_n = 25)
path_list_l0_m3 <- find_ad_paths(rwr_l0_m3, mic_g_edges_all, top_n = 25)

# Process module 3 & 1
rwr_l0_m3_subset <- rwr_l0_m3 %>%
  mutate(path = ifelse(ad_gene == "no" & gene %in% names(path_list_l0_m3),
                       sapply(gene, function(g) {
                         if (g %in% names(path_list_l0_m3)) path_list_l0_m3[[g]] else ""
                       }), "")) %>%
  dplyr::select(gene, ad_gene, path, AD, Edaravone, Minocycline, Glycyrrhizic.acid, Sirolimus, Dimethyl.fumarate)

rwr_l0_m1_subset <- rwr_l0_m1 %>%
  mutate(path = ifelse(ad_gene == "no" & gene %in% names(path_list_l0_m1),
                       sapply(gene, function(g) {
                         if (g %in% names(path_list_l0_m1)) path_list_l0_m1[[g]] else ""
                       }), "")) %>%
  dplyr::select(gene, ad_gene, path, AD, Dasatinib, Leflunomide, Regorafenib)

# output
wb <- createWorkbook()
addWorksheet(wb, "level0_module3")
addWorksheet(wb, "level0_module1")
writeData(wb, sheet = "level0_module3", rwr_l0_m3_subset[1:25, ])
writeData(wb, sheet = "level0_module1", rwr_l0_m1_subset[1:25, ])
saveWorkbook(wb, file.path(result_dir, "rwr_score_path_subset.xlsx"), overwrite = TRUE)

########################
# 4-3. RWR score heatmap
plot_rwr_heatmap <- function(rwr_data, module_name, n_genes = 20) {
  
  drug_cols <- setdiff(colnames(rwr_data), c("gene", "ad_gene", "path"))
  
  mat <- as.matrix(rwr_data[1:n_genes, drug_cols])
  rownames(mat) <- rwr_data$gene[1:n_genes]
  ad_flag <- rwr_data$ad_gene[1:n_genes]
  
  # Log10 transform
  mat_log <- log10(mat + 1e-10)
  
  left_anno <- rowAnnotation(
    ADgene = ad_flag,
    col = list(ADgene = c("yes" = "#FB6A4A", "no" = "grey80")),
    width = unit(4, "mm"),
    annotation_name_gp = gpar(fontsize = 8),
    annotation_name_rot = 45,
    border = TRUE
  )
  
  # Linear breaks on log-transformed values
  ## The color scale is log10-transformed for visualization purposes
  bk <- seq(min(mat_log), max(mat_log), length.out = 5)
  col_fun <- colorRamp2(bk, c("white", "#FEE5D9", "#FCBBA1", "#FC9272", "#FB6A4A"))
  
  ht <- Heatmap(
    mat_log,                        
    name = "log10(RWR)",            
    col = col_fun,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    rect_gp = gpar(col = "grey90"),
    left_annotation = left_anno,
    column_names_rot = 45,
    column_names_gp = gpar(fontsize = 9, fontface = "bold"),
    row_names_gp = gpar(fontsize = 8),
    heatmap_legend_param = list(
      title = "RWR Score",
      title_gp = gpar(fontsize = 10, fontface = "bold"),
      labels_gp = gpar(fontsize = 8),
      border = "black",
      # The labels show original RWR scores in scientific notation
      at = bk,
      labels = formatC(10^bk, format = "e", digits = 1)
      
    ),
    column_title = module_name,
    column_title_gp = gpar(fontsize = 12, fontface = "bold"),
    row_title = "Genes",
    row_title_gp = gpar(fontsize = 12, fontface = "bold"),
    border = TRUE
  )
  
  return(ht)
}

################################
# 4-4. RWR score Cumulative dist
plot_cumulative <- function(values, title, line_color, tick_step = 500, max_show = 1500) {
  
  df <- data.frame(
    rank  = seq_along(values),
    score = sort(values, decreasing = TRUE)
  )
  
  xticks <- seq(0, max_show, by = tick_step)
  
  ggplot(df[df$rank <= max_show, ], aes(rank, score)) +
    geom_line(color = line_color, size = 1.2) +
    theme_bw(base_size = 14) +
    
    scale_x_continuous(
      breaks = xticks,
      limits = c(0, max_show),
      minor_breaks = NULL,
      labels = c(xticks[-length(xticks)], "...")  # last tick shows "2000+"
    ) +
    
    ggtitle(title) +
    xlab("Gene rank") +
    ylab("RWR Score") +
    
    theme(
      plot.title       = element_text(face = "bold", size = 16),
      panel.grid.major = element_line(color = "grey85"),
      panel.grid.minor = element_blank(),
      axis.text.x      = element_text(size = 10)
    )
}

#############
# 4-5. Output
# Generate cumulative plots
cum_m3 <- plot_cumulative(rwr_l0_m3$AD, "level0_module3", "#FB6A4A")
cum_m1 <- plot_cumulative(rwr_l0_m1$AD, "level0_module1", "#FB6A4A")

# Cumulative plots
ggsave(file.path(figure_dir, "fig_rwr_cum_m3.pdf"),  cum_m3, width = 4, height = 6)
ggsave(file.path(figure_dir, "fig_rwr_cum_m1.pdf"),  cum_m1, width = 4, height = 6)

# Heatmaps
pdf(file.path(figure_dir, "fig_rwr_heatmap_m3.pdf"), width = 4, height = 6)
draw(plot_rwr_heatmap(rwr_l0_m3_subset, "level0_module3"))
dev.off()

pdf(file.path(figure_dir, "fig_rwr_heatmap_m1.pdf"), width = 4, height = 6)
draw(plot_rwr_heatmap(rwr_l0_m1_subset, "level0_module1"))
dev.off()


################
# 5. RWR - graph
################
# Function
plot_rwr_network_pub <- function(module_name, g_full, infomap_result, rwr_data,
                                 score_ad, score_drug1, score_drug2,
                                 n_genes = 50, n_label_drug = 25) {
  
  module_data   <- infomap_result[infomap_result$module == module_name, ]
  ad_genes      <- trimws(strsplit(module_data$ad_gene_names, ";")[[1]])
  cluster_genes <- trimws(strsplit(module_data$cluster_gene_names, ";")[[1]])
  
  # Nodes: top n by AD RWR score
  top_genes <- rwr_data %>%
    arrange(desc(!!sym(score_ad))) %>%
    head(n_genes) %>%
    pull(gene)
  
  # Build subgraph
  g_sub <- induced_subgraph(g_full, V(g_full)[V(g_full)$name %in% top_genes])
  
  # Add scores
  for (col in c(score_ad, score_drug1, score_drug2)) {
    vertex_attr(g_sub, col) <- rwr_data[[col]][match(V(g_sub)$name, rwr_data$gene)]
  }
  vertex_attr(g_sub, "ad_gene") <- rwr_data$ad_gene[match(V(g_sub)$name, rwr_data$gene)]
  
  # Labels
  # Panel 1: label all top n genes
  vertex_attr(g_sub, "label_ad") <- V(g_sub)$name
  
  # Panel 2 & 3: label only if in top n_label_drug by that drug score
  top_drug1 <- rwr_data %>%
    arrange(desc(!!sym(score_drug1))) %>%
    head(n_label_drug) %>% pull(gene)
  
  top_drug2 <- rwr_data %>%
    arrange(desc(!!sym(score_drug2))) %>%
    head(n_label_drug) %>% pull(gene)
  
  vertex_attr(g_sub, "label_drug1") <- ifelse(V(g_sub)$name %in% top_drug1, V(g_sub)$name, NA)
  vertex_attr(g_sub, "label_drug2") <- ifelse(V(g_sub)$name %in% top_drug2, V(g_sub)$name, NA)
  
  # Shared color scale across all three panels
  all_scores    <- c(rwr_data[[score_ad]], rwr_data[[score_drug1]], rwr_data[[score_drug2]])
  # Compresses the top 1% of scores all to the same dark red color
  shared_limits <- c(0, quantile(all_scores, 0.99, na.rm = TRUE))
  
  # Layout
  set.seed(1234)
  layout <- create_layout(g_sub, layout = "fr")
  
  color_palette <- colorRampPalette(c(
    "white", "#FEE5D9", "#FCBBA1", "#FC9272", "#FB6A4A"))(100)
  
  common_theme <- theme_void() +
    theme(
      plot.title      = element_text(hjust = 0.5, size = 15, face = "bold",
                                     margin = margin(t = 10, b = 20)),  # t = above title, b = below title (gap to graph)
      plot.margin     = margin(20, 20, 30, 20),
      legend.position = "right",
      legend.title    = element_text(size = 9, face = "bold"),
      legend.text     = element_text(size = 8),
      plot.background = element_rect(fill = "white", color = NA)
    )
  
  edge_layer <- geom_edge_link(
    alpha = 0.3, color = "grey60", width = 0.25,
    arrow = arrow(length = unit(1, 'mm'), type = "closed"),
    end_cap = circle(1.2, 'mm')
  )
  
  make_panel <- function(score_col, label_col, title, show_legend = FALSE) {
    ggraph(layout) +
      edge_layer +
      geom_node_point(
        aes(fill  = !!sym(score_col),
            shape = ad_gene,
            size  = !!sym(score_col)),
        stroke = 0.4, color = "grey40"
      ) +
      scale_fill_gradientn(
        colors   = color_palette,
        name     = "RWR Score",
        limits   = shared_limits,
        oob      = scales::squish,
        na.value = "grey90"
      ) +
      scale_shape_manual(
        values = c("yes" = 21, "no" = 23),
        name   = "AD Gene",
        labels = c("No", "Yes")
      ) +
      scale_size_continuous(range = c(1.5, 5), guide = "none") +
      geom_node_text(
        aes(label = !!sym(label_col)),
        size = 2.5, repel = TRUE, max.overlaps = Inf,
        color = "black", fontface = "bold",
        segment.size = 0.2, segment.color = "grey40",
        box.padding = 0.2, point.padding = 0.15
      ) +
      labs(title = title) +
      common_theme +
      if (!show_legend) {
        theme(legend.position = "none")
      } else {
        guides(fill = guide_colorbar(order = 1), shape = guide_legend(order = 2))
      }
  }
  
  # Cleaning functions
  clean_name <- function(x) gsub("\\.", " ", x)
  clean_module_name <- function(x) {
    paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x)))
  }
  
  p1 <- make_panel(score_ad, "label_ad", paste0(clean_module_name(module_name), ": AD"), show_legend = FALSE)
  p2 <- make_panel(score_drug1, "label_drug1", clean_name(score_drug1), show_legend = FALSE)
  p3 <- make_panel(score_drug2, "label_drug2", clean_name(score_drug2), show_legend = TRUE)
  
  return(list(p1 = p1, p2 = p2, p3 = p3))
}

# level0_module3
plots_m3 <- plot_rwr_network_pub(
  "level0_module3", g_full, infomap_result, rwr_l0_m3,
  score_ad = "AD", score_drug1 = "Minocycline", score_drug2 = "Dimethyl.fumarate",
  n_genes = 100, n_label_drug = 100
)

# level0_module1
plots_m1 <- plot_rwr_network_pub(
  "level0_module1", g_full, infomap_result, rwr_l0_m1,
  score_ad = "AD", score_drug1 = "Dasatinib", score_drug2 = "Regorafenib",
  n_genes = 100, n_label_drug = 100
)

# Save
p_rwr_net_m3 <- gridExtra::arrangeGrob(plots_m3$p1, plots_m3$p2, plots_m3$p3, ncol = 3)
p_rwr_net_m1 <- gridExtra::arrangeGrob(plots_m1$p1, plots_m1$p2, plots_m1$p3, ncol = 3)
ggsave(file.path(figure_dir, "fig_rwr_network_m3.pdf"), p_rwr_net_m3, width = 15, height = 6)
ggsave(file.path(figure_dir, "fig_rwr_network_m1.pdf"), p_rwr_net_m1, width = 15, height = 6)


####################
# 6. BC contribution
####################
# Rename the complex in the dataframe
rwr_gene_bc_cntrbs_l0_m3_short <- rwr_gene_bc_cntrbs_l0_m3

rwr_gene_bc_cntrbs_l0_m3_short$gene <- gsub(
  "AMBRA1_BECN1_PIK3C3_PIK3R4_SH3GLB1_UVRAG",
  "PI3KC3-Complex",
  rwr_gene_bc_cntrbs_l0_m3_short$gene
)

# Function
plot_drug_heatmap <- function(rwr_data, drug_name, module, n_genes = 20) {
  
  # Sort by the drug column
  rwr_sorted <- rwr_data %>%
    arrange(desc(!!sym(drug_name))) %>%
    head(n_genes)
  
  # Extract the drug column as a matrix
  mat <- as.matrix(rwr_sorted[[drug_name]])
  rownames(mat) <- rwr_sorted$gene
  colnames(mat) <- drug_name
  
  # Color breaks (quantile-based)
  bk <- quantile(mat, probs = c(0, 0.25, 0.50, 0.75, 1), na.rm = TRUE)
  
  # 5-color scale
  cols5 <- c("white", "#FEE5D9", "#FCBBA1", "#FC9272", "#FB6A4A")
  col_fun <- colorRamp2(bk, cols5)
  
  # Heatmap
  ht <- Heatmap(
    mat,
    name = drug_name,
    col = col_fun,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    rect_gp = gpar(col = "grey90"),
    
    column_names_rot = 0,
    column_names_centered = TRUE,
    column_names_gp = gpar(fontsize = 10, fontface = "bold"),
    row_names_gp = gpar(fontsize = 9),
    
    heatmap_legend_param = list(
      title = "RWR Score",
      title_gp = gpar(fontsize = 10, fontface = "bold"),
      labels_gp = gpar(fontsize = 8),
      border = "black"
    ),
    
    column_title = paste0(module),
    column_title_gp = gpar(fontsize = 12, fontface = "bold"),
    row_title = "Genes",
    row_title_gp = gpar(fontsize = 12, fontface = "bold"),
    border = TRUE,
    
    width = unit(2, "cm"),
    row_names_side = "left"
  )
  
  return(ht)
}

# Module 3
pdf(file.path(figure_dir, "fig_bc_heatmap_m3_minocycline.pdf"), width = 4, height = 6)
draw(plot_drug_heatmap(rwr_gene_bc_cntrbs_l0_m3_short, "Minocycline", "level0_module3", n_genes = 20))
dev.off()

pdf(file.path(figure_dir, "fig_bc_heatmap_m3_dimethyl.pdf"), width = 4, height = 6)
draw(plot_drug_heatmap(rwr_gene_bc_cntrbs_l0_m3_short, "Dimethyl.fumarate", "level0_module3", n_genes = 20))
dev.off()

# Module 1
pdf(file.path(figure_dir, "fig_bc_heatmap_m1_dasatinib.pdf"), width = 4, height = 6)
draw(plot_drug_heatmap(rwr_gene_bc_cntrbs_l0_m1, "Dasatinib", "level0_module1", n_genes = 20))
dev.off()

pdf(file.path(figure_dir, "fig_bc_heatmap_m1_regorafenib.pdf"), width = 4, height = 6)
draw(plot_drug_heatmap(rwr_gene_bc_cntrbs_l0_m1, "Regorafenib", "level0_module1", n_genes = 20))
dev.off()


###########################
# 7. RWR - Pathway analysis
###########################
# Clean both datasets (remove complexes with "_")
rwr_l0_m3_clean <- rwr_l0_m3[!grepl("_", rwr_l0_m3$gene), ]
rwr_l0_m1_clean <- rwr_l0_m1[!grepl("_", rwr_l0_m1$gene), ]

# Extract gene lists
gene_list_l0_m3 <- rwr_l0_m3_clean$AD
names(gene_list_l0_m3) <- rwr_l0_m3_clean$gene
gene_list_l0_m1 <- rwr_l0_m1_clean$AD
names(gene_list_l0_m1) <- rwr_l0_m1_clean$gene

# Function
run_ora_analysis <- function(gene_list) {
  
  ora_gene_list <- names(gene_list)[gene_list > 0.0005]
  ora_background <- names(gene_list)
  
  ora_genes_entrez <- bitr(ora_gene_list, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  ora_background_entrez <- bitr(ora_background, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  
  ora_reactome <- enrichPathway(
    gene          = ora_genes_entrez$ENTREZID,
    universe      = ora_background_entrez$ENTREZID,
    organism      = "human",
    pAdjustMethod = "BH",
    pvalueCutoff  = 1,
    qvalueCutoff  = 1,
    readable      = TRUE,
    minGSSize     = 15,
    maxGSSize     = 500
  )
  
  # Store sizes
  attr(ora_reactome, "n_gene_list")  <- length(ora_gene_list)
  attr(ora_reactome, "n_background") <- length(ora_background)
  
  return(ora_reactome)
}

# Run for Modules
ora_results <- list()
ora_results$l0_m3 <- run_ora_analysis(gene_list_l0_m3)
ora_results$l0_m1 <- run_ora_analysis(gene_list_l0_m1)
attr(ora_results$l0_m3, "n_gene_list")
attr(ora_results$l0_m3, "n_background")


#####################
# 8. Drug Combination
#####################
# Set row names from the first column and remove the "AD" column
rownames(rwr_sim_matrix) <- rwr_sim_matrix$X
rwr_sim_matrix$X <- NULL
rwr_sim_matrix$AD <- NULL

# Standardize row names to match column names (replace spaces with dots)
rownames(rwr_sim_matrix) <- gsub(" ", ".", rownames(rwr_sim_matrix))

# Define a drug subset
drug_subset <- c(
  "Edaravone", "Venetoclax", "Rasagiline", "Paclitaxel", "Estradiol", "Minocycline", 
  "Acetylsalicylic.acid", "Carfilzomib", "Pamidronic.acid", "Tasonermin", "Dexibuprofen", 
  "Glycyrrhizic.acid", "Chloroquine", "Isoprenaline", "Everolimus", "Sirolimus", 
  "Temsirolimus", "Glasdegib", "Dimethyl.fumarate",
  "Masitinib", "Dasatinib", "Bosutinib", "Fostamatinib", "Ponatinib", "Leflunomide", 
  "Nintedanib", "Alpelisib", "Inavolisib", "Pegademase", "Midostaurin", "Zanubrutinib", "Tamoxifen", 
  "Insulin.glulisine", "Brigatinib", "Ingenol.mebutate", "Tirbanibulin", "Regorafenib", 
  "Gilteritinib"
)

# Define module groups
module3_drugs <- c(
  "Edaravone", "Venetoclax", "Rasagiline", "Paclitaxel", "Estradiol", "Minocycline",
  "Acetylsalicylic.acid", "Carfilzomib", "Pamidronic.acid", "Tasonermin", "Dexibuprofen",
  "Glycyrrhizic.acid", "Chloroquine", "Isoprenaline", "Everolimus", "Sirolimus",
  "Temsirolimus", "Glasdegib", "Dimethyl.fumarate"
)

# Get the reference threshold
threshold <- rwr_sim_matrix["Dabrafenib", "Trametinib"]
print(threshold)

# Subset the matrix
rwr_sim_sub <- rwr_sim_matrix[drug_subset, drug_subset]

# Convert to long format
rwr_sim_sub_long <- melt(as.matrix(rwr_sim_sub))
colnames(rwr_sim_sub_long) <- c("Drug1", "Drug2", "Similarity")

# Add threshold indicator
rwr_sim_sub_long$above_threshold <- rwr_sim_sub_long$Similarity >= threshold & 
  rwr_sim_sub_long$Drug1 != rwr_sim_sub_long$Drug2

# Convert Drug1 and Drug2 to factors with specified order
rwr_sim_sub_long$Drug1 <- factor(rwr_sim_sub_long$Drug1, levels = drug_subset)
rwr_sim_sub_long$Drug2 <- factor(rwr_sim_sub_long$Drug2, levels = rev(drug_subset))

# Calculate quantile breaks for color scale
sim_values <- rwr_sim_sub_long$Similarity[rwr_sim_sub_long$Drug1 != rwr_sim_sub_long$Drug2]
quantile_breaks <- quantile(sim_values, probs = c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE)

# Create heatmap
# Axis text colors
x_colors <- ifelse(drug_subset %in% module3_drugs, "#D55E00", "#009E73")
y_colors <- ifelse(rev(drug_subset) %in% module3_drugs, "#D55E00", "#009E73")

# Create heatmap
ht_drug_sim <- ggplot(rwr_sim_sub_long, aes(x = Drug1, y = Drug2, fill = Similarity)) +
  geom_tile(color = "grey90", linewidth = 0.2) +
  
  # Add X markers for similarities ABOVE threshold (excluding diagonal)
  geom_point(data = subset(rwr_sim_sub_long, above_threshold), 
             aes(x = Drug1, y = Drug2), 
             shape = 4, size = 1.5, color = "black", stroke = 0.8) +
  
  # Quantile-based color scale
  scale_fill_gradientn(
    colors = c("white", "#DEEBF7", "#9ECAE1", "#4292C6", "#08519C"),
    values = scales::rescale(quantile_breaks),
    name = "Similarity",
    limits = range(rwr_sim_sub_long$Similarity),
    na.value = "white"
  ) +
  
  theme_minimal(base_size = 11) +
  
  labs(
    title = "Drug Similarity Heatmap",
    x = "",
    y = ""
  ) +
  
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8, color = x_colors),
    axis.text.y = element_text(size = 8, color = y_colors),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    legend.title = element_text(face = "bold", size = 10),
    legend.text = element_text(size = 9),
    legend.position = "right",
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(10, 10, 40, 10)
  ) +
  
  coord_fixed()

# Save
ggsave(file.path(figure_dir, "fig_drug_sim_heatmap.pdf"), ht_drug_sim, width = 10, height = 10)


###########
# 9. Output
###########
# l0_m3: Edaravone, Venetoclax, Rasagiline, Paclitaxel, Estradiol, Carfilzomib, Acetylsalicylic acid, Minocycline, Tasonermin, Dexibuprofen, Pamidronic acid, Chloroquine, Isoprenaline, Ibuprofen, Glycyrrhizic acid, Glasdegib, Temsirolimus, Sirolimus, Everolimus, Fostamatinib, Tamoxifen, Dimethyl fumarate, Cromoglicic acid, Capivarsertib, Pimecrolimus
# l0_m1: Dasatinib, Masitinib, Bosutinib, Fostamatinib, Ponatinib, Nintedanib, Leflunomide, Pegademase, Alpelisib, Inavolisib, Gilteritinib, Midostaurin, Zanubrutinib, Insulin glulisine, Brigatinib, Tamoxifen, Ingenol mebutate, Regorafenib, Chlortetracycline, Tirbanibulin, Entrectinib, Asenapine, Iloperidone, Amitriptyline, Azathioprine

# Infomap
infomap_result_output <- infomap_result

# ORA_modules
ORA_Module3_output <- as.data.frame(pa_results_list$level0_module3$reactome) %>% dplyr::filter(p.adjust < 0.05)
ORA_Module1_output <- as.data.frame(pa_results_list$level0_module1$reactome) %>% dplyr::filter(p.adjust < 0.05)

# Top drugs
drug_subset_l0_m3 <- c(
  "Edaravone", "Venetoclax", "Rasagiline", "Paclitaxel", "Estradiol", "Minocycline", 
  "Acetylsalicylic.acid", "Carfilzomib", "Pamidronic.acid", "Tasonermin", "Dexibuprofen", 
  "Glycyrrhizic.acid", "Chloroquine", "Fostamatinib", "Isoprenaline", "Everolimus", "Sirolimus", 
  "Temsirolimus", "Glasdegib", "Dimethyl.fumarate"
)

drug_subset_l0_m1 <- c(
  "Masitinib", "Dasatinib", "Bosutinib", "Fostamatinib", "Ponatinib", "Leflunomide", 
  "Nintedanib", "Inavolisib", "Alpelisib", "Pegademase", "Midostaurin", "Zanubrutinib", "Tamoxifen", 
  "Insulin.glulisine", "Brigatinib", "Ingenol.mebutate", "Tirbanibulin", "Regorafenib", 
  "Gilteritinib", "Human.calcitonin"
)

# RWR
rwr_l0_m3_output <- rwr_l0_m3 %>% dplyr::select("gene", "ad_gene", "AD", all_of(drug_subset_l0_m3))
rwr_l0_m1_output <- rwr_l0_m1 %>% dplyr::select("gene", "ad_gene", "AD", all_of(drug_subset_l0_m1))
ora_m3_df_output <- ora_results$l0_m3@result %>% 
  dplyr::filter(p.adjust < 0.05) %>%
  as.data.frame()
ora_m1_df_output <- ora_results$l0_m1@result %>% 
  dplyr::filter(p.adjust < 0.05) %>%
  as.data.frame()

# Rank
rank_l0_m3_output <- rank_l0_m3 %>% dplyr::arrange(desc(bc_vs_AD))
rank_l0_m1_output <- rank_l0_m1 %>% dplyr::arrange(desc(bc_vs_AD))

# BC
rwr_gene_bc_cntrbs_l0_m3_output <- rwr_gene_bc_cntrbs_l0_m3 %>% dplyr::select("gene", "ad_gene", all_of(drug_subset_l0_m3))
rwr_gene_bc_cntrbs_l0_m1_output <- rwr_gene_bc_cntrbs_l0_m1 %>% dplyr::select("gene", "ad_gene", all_of(drug_subset_l0_m1))

# Drug combination
rwr_sim_sub_output <- rwr_sim_sub

# Output
wb <- createWorkbook()

addWorksheet(wb, "Supp.1-1.Infomap_Result")
writeData(wb, "Supp.1-1.Infomap_Result", infomap_result_output)
addWorksheet(wb, "Supp.1-2.ORA_Module3")
writeData(wb, "Supp.1-2.ORA_Module3", ORA_Module3_output)
addWorksheet(wb, "Supp.1-3.ORA_Module1")
writeData(wb, "Supp.1-3.ORA_Module1", ORA_Module1_output)

addWorksheet(wb, "Supp.2-1.RWR_score_Module3")
writeData(wb, sheet = "Supp.2-1.RWR_score_Module3", rwr_l0_m3_output)
addWorksheet(wb, "Supp.2-2.RWR_score_Module1")
writeData(wb, sheet = "Supp.2-2.RWR_score_Module1", rwr_l0_m1_output)
addWorksheet(wb, "Supp.2-3.ORA_RWR_score_Module3")
writeData(wb, sheet = "Supp.2-3.ORA_RWR_score_Module3", ora_m3_df_output)
addWorksheet(wb, "Supp.2-4.ORA_RWR_score_Module1")
writeData(wb, sheet = "Supp.2-4.ORA_RWR_score_Module1", ora_m1_df_output)

addWorksheet(wb, "Supp.3-1.Drug_ranking_Module3")
writeData(wb, sheet = "Supp.3-1.Drug_ranking_Module3", rank_l0_m3_output)
addWorksheet(wb, "Supp.3-2.Drug_ranking_Module1")
writeData(wb, sheet = "Supp.3-2.Drug_ranking_Module1", rank_l0_m1_output)
addWorksheet(wb, "Supp.3-3.Gene_contrib_Module3")
writeData(wb, sheet = "Supp.3-3.Gene_contrib_Module3", rwr_gene_bc_cntrbs_l0_m3_output)
addWorksheet(wb, "Supp.3-4.Gene_contrib_Module1")
writeData(wb, sheet = "Supp.3-4.Gene_contrib_Module1", rwr_gene_bc_cntrbs_l0_m1_output)

addWorksheet(wb, "Supp.5.Top_drug_similarity")
writeData(wb, sheet = "Supp.5.Top_drug_similarity", rwr_sim_sub_output, rowNames = TRUE)

saveWorkbook(wb, file.path(result_dir, "Supplementary_data.xlsx"), overwrite = TRUE)