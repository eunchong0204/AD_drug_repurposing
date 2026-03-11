# Validation, Benchmarking, and Figure Generation
# - Load clinical trials data (CADRO) and match to DrugBank drug targets
# - Benchmark shortest path and RWR methods via Fisher's enrichment, recovery curves, and rolling Spearman correlation
# - Generate all main validation figures: enrichment bar plots, recovery curves, cumulative correlation, Jaccard similarity, 2D bin heatmap
# - Output: Supplementary_data.xlsx (sheets 4-1, 4-2), fig_*.pdf



##########
# 0. Setup
##########
library(tidyverse)
library(readxl)
library(patchwork)
library(openxlsx)
library(ggrepel)
library(scales)

# Base directory
dir <- "path/to/AD_Drug_Repurposing_project"


##########################################
# 1. Load and Process Clinical Trials Data
##########################################
load_clinical_trials <- function(file_path) {
  sheets <- excel_sheets(file_path)
  df_list <- list()
  
  target_cols <- c("phase", "year", "agent", "therapeutic_purpose", "CADRO", 
                   "mechanism_of_action", "clinical_trial", "lead_sponsor", 
                   "start_date", "primary_completion_date")
  
  for (sheet in sheets) {
    temp_df <- read_excel(file_path, sheet = sheet)
    temp_df <- temp_df %>% fill(everything(), .direction = "down")
    
    phase_info <- str_extract(sheet, "phase\\d+")
    year_info <- as.integer(str_extract(sheet, "\\d{4}$"))
    
    temp_df <- temp_df %>%
      mutate(phase = phase_info, year = year_info, .before = 1)
    
    if (year_info >= 2023) {
      colnames(temp_df) <- target_cols
    } else {
      temp_df <- temp_df %>%
        dplyr::select(phase, year, agent = 3, therapeutic_purpose = 6, 
               CADRO = 4, mechanism_of_action = 5, clinical_trial = 7,
               lead_sponsor = 8, start_date = 9, primary_completion_date = 10)
    }
    
    temp_df <- temp_df %>% mutate(across(everything(), as.character))
    df_list[[sheet]] <- temp_df
  }
  
  return(bind_rows(df_list))
}

# Import
data_dir   <- file.path(dir, "4. validation/data")
clinical_trials_data <- load_clinical_trials(file.path(data_dir, "drugs_in_clinical_trials.xlsx"))


################################
# 2. Split and Clean Agent Names
################################
split_agents <- function(agent_string) {
  if (is.na(agent_string) || agent_string == "") return(NA_character_)
  
  if (str_detect(agent_string, "\\(")) {
    main_drug <- str_trim(str_extract(agent_string, "^[^(]+"))
    paren_content <- str_trim(str_extract(agent_string, "(?<=\\()[^)]+(?=\\))"))
    all_drugs <- c(main_drug, paren_content)
  } else {
    all_drugs <- agent_string
  }
  
  split_drugs <- unlist(lapply(all_drugs, function(drug) {
    if (is.na(drug)) return(NULL)
    parts <- str_split(drug, "\\s*[+&]\\s*|\\s+and\\s+")[[1]]
    str_trim(parts)
  }))
  
  split_drugs <- split_drugs[split_drugs != "" & !is.na(split_drugs)]
  return(split_drugs)
}

clinical_trials_clean <- clinical_trials_data %>%
  mutate(agent_split = map(agent, split_agents)) %>%
  unnest(agent_split) %>%
  dplyr::select(agent = agent_split, therapeutic_purpose, CADRO, 
         mechanism_of_action, year, phase) %>%
  filter(!is.na(agent), agent != "") %>%
  distinct() %>%
  arrange(agent, year, phase)


############################
# 3. Standardize Agent Names
############################
clinical_trials_clean <- clinical_trials_clean %>%
  mutate(agent = case_when(
    # Remove spaces in specific codes
    agent == "AL 001" ~ "AL001",
    agent %in% c("ANAVEX 2-73", "Anavex 2-73") ~ "ANAVEX2-73",
    agent == "BXCL-501" ~ "BXCL501",
    agent == "IGC AD1" ~ "IGC-AD1",
    
    # Standardize capitalization
    agent == "Brain Shuttle Gantenerumab" ~ "Brain shuttle gantenerumab",
    agent == "Chinese Traditional Medicine" ~ "Chinese traditional medicine",
    agent == "Grapeseed Extract" ~ "Grapeseed extract",
    agent == "Hydroxypropyl Beta Cyclodextrin" ~ "Hydroxypropyl beta-cyclodextrin",
    agent == "Octohydro-aminoacridine Succinate" ~ "Octohydro-aminoacridine succinate",
    
    # Simplify names
    agent == "Tdap vaccine" ~ "Tdap",
    agent == "Trehalose injection" ~ "Trehalose",
    agent == "Yangxue Qingnao pills" ~ "Yangxue Qingnao",
    
    # Change to names in DrugBank
    agent == "cromolyn" ~ "Cromoglicic acid",
    agent == "Nicotinic acid" ~ "Niacin",
    agent == "Proleukin" ~ "Aldesleukin",
    agent == "Valacyclovir" ~ "Valaciclovir",

    # Capitalize first letter for lowercase drugs
    agent %in% c("aerobic yoga", "amlodipine", "anle138b", "atorvastatin",
                 "bioactive dietary polyphenol preparation", "blarcamesine",
                 "brain shuttle gantenerumab", "donanemab", "donepezil",
                 "edonerpic", "empagliflozin", "exercise", "exercised plasma",
                 "ibuprofen", "leuprolide acetate depot", "low-dose levetiracetam",
                 "perindopril", "quercetin", "sirolimus", "solanezumab",
                 "troriluzole", "vafidemstat", "zagotenemab", "zoplicone") ~ 
      str_to_sentence(agent),
    
    # Keep everything else as is
    TRUE ~ agent
  )) %>%
  distinct()

clinical_trials_clean %>% filter(phase == "phase3" & str_detect(CADRO, regex("inflammation|immunity", ignore_case = TRUE)))


####################################
# 4. Load Required Data for Analysis
####################################
# Load DrugBank data
mic_g_drugbank_data_filtered <- read.csv(file.path(dir, "3. pyrwr/data/mic_g_drugbank_data_filtered.csv"))

# Remove Masitinib
mic_g_drugbank_data_filtered <- mic_g_drugbank_data_filtered %>%
  filter(drug_name != "Masitinib")

# Load proximity results
shortest_results <- readRDS(file.path(data_dir, "proximity_all_methods_results_2d_bin_pool_seed_42_dmax.rds"))


#################################
# 5. Extract CT Drugs in DrugBank
#################################
clinical_trial_drugs <- unique(clinical_trials_clean$agent)
ct_drugs_drugbank <- clinical_trial_drugs[clinical_trial_drugs %in% mic_g_drugbank_data_filtered$drug_name]

clinical_trial_drugs_immunity <- clinical_trials_clean %>%
  filter(str_detect(CADRO, regex("inflammation|immunity", ignore_case = TRUE))) %>%
  pull(agent) %>%
  unique()

ct_drugs_immunity_drugbank <- clinical_trial_drugs_immunity[
  clinical_trial_drugs_immunity %in% mic_g_drugbank_data_filtered$drug_name
]

# Check
length(ct_drugs_drugbank)
length(ct_drugs_immunity_drugbank)

##########################################################
# 6. Process Proximity Results with Target Gene Collapsing
##########################################################
process_shortest_with_targets <- function(results_df, drug_data) {
  results_df %>%
    left_join(
      drug_data %>%
        mutate(target_genes = sapply(targets, function(x) paste(sort(unique(x)), collapse = ";"))) %>%
        dplyr::select(drug_name, target_genes),
      by = "drug_name"
    ) %>%
    group_by(target_genes) %>%
    summarise(
      drug_name = paste(sort(unique(drug_name)), collapse = ";"),
      n_drugs_collapsed = n(),
      n_targets_total = first(n_targets_total),
      n_targets_valid = first(n_targets_valid),
      targets_in_network = first(targets_in_network),
      proximity_score = first(proximity_score),
      proximity_p_value = first(proximity_p_value),
      proximity_z_score = first(proximity_z_score),
      n_valid_permutations = first(n_valid_permutations),
      n_excluded_permutations = first(n_excluded_permutations),
      mean_fake_genes_excluded = first(mean_fake_genes_excluded),
      .groups = "drop"
    ) %>%
    dplyr::select(where(~ !all(is.na(.)))) %>%
    arrange(proximity_z_score) %>%
    mutate(rank = row_number()) %>%
    dplyr::select(rank, drug_name, n_drugs_collapsed, target_genes, everything())
}

# Create drug_data using 'target' column
drug_data <- mic_g_drugbank_data_filtered %>%
  group_by(drug_name) %>%
  summarise(
    targets = list(unique(target)),
    n_targets = n_distinct(target),
    .groups = "drop"
  )

# Remove Masitinib (not necessary)
drug_data <- drug_data %>% filter(drug_name != "Masitinib")

# Collapse
shortest_collapsed <- list(
  module_l0_m3 = list(
    method1_min_undirected = process_shortest_with_targets(
      shortest_results$module_l0_m3$method1_min_undirected, drug_data),
    method2_min_directed = process_shortest_with_targets(
      shortest_results$module_l0_m3$method2_min_directed, drug_data),
    method3_mean_undirected = process_shortest_with_targets(
      shortest_results$module_l0_m3$method3_mean_undirected, drug_data),
    method4_mean_directed = process_shortest_with_targets(
      shortest_results$module_l0_m3$method4_mean_directed, drug_data)
  ),
  module_l0_m1 = list(
    method1_min_undirected = process_shortest_with_targets(
      shortest_results$module_l0_m1$method1_min_undirected, drug_data),
    method2_min_directed = process_shortest_with_targets(
      shortest_results$module_l0_m1$method2_min_directed, drug_data),
    method3_mean_undirected = process_shortest_with_targets(
      shortest_results$module_l0_m1$method3_mean_undirected, drug_data),
    method4_mean_directed = process_shortest_with_targets(
      shortest_results$module_l0_m1$method4_mean_directed, drug_data)
  )
)

####################################################
# 7. Process RWR Results with Target Gene Collapsing
####################################################
# Import
rwr_l0_m3 <- read.csv(file.path(dir, "3. pyrwr/results/rwr_ranking_level0_module3_c_010_perm_1000_seed_42.csv"),
                      stringsAsFactors = FALSE)
rwr_l0_m1 <- read.csv(file.path(dir, "3. pyrwr/results/rwr_ranking_level0_module1_c_010_perm_1000_seed_42.csv"),
                      stringsAsFactors = FALSE)

# Remove Masitinib
rwr_l0_m3 <- rwr_l0_m3 %>% filter(drug != "Masitinib")
rwr_l0_m1 <- rwr_l0_m1 %>% filter(drug != "Masitinib")

# Function
process_rwr_with_targets <- function(rwr_df, drug_data, score_col, ascending = FALSE) {
  p_col <- switch(score_col,
                  "bc_vs_AD" = "bc_p_value",
                  "jsd_vs_AD" = "jsd_p_value",
                  "cosine_vs_AD" = "cosine_p_value",
                  "bc_undirected_vs_AD" = NA_character_)
  z_col <- switch(score_col,
                  "bc_vs_AD" = "bc_z_score",
                  "jsd_vs_AD" = "jsd_z_score",
                  "cosine_vs_AD" = "cosine_z_score",
                  "bc_undirected_vs_AD" = NA_character_)
  
  rwr_df %>%
    left_join(
      drug_data %>%
        mutate(target_genes = sapply(targets, function(x) paste(sort(unique(x)), collapse = ";"))) %>%
        dplyr::select(drug_name, target_genes),
      by = c("drug" = "drug_name")
    ) %>%
    filter(!is.na(target_genes)) %>%
    group_by(target_genes) %>%
    summarise(
      drug_name = paste(sort(unique(drug)), collapse = ";"),
      n_drugs_collapsed = n(),
      n_targets = length(strsplit(first(target_genes), ";")[[1]]),
      score = first(.data[[score_col]]),
      p_value = if (!is.na(p_col) && p_col %in% colnames(rwr_df)) first(.data[[p_col]]) else NA_real_,
      z_score = if (!is.na(z_col) && z_col %in% colnames(rwr_df)) first(.data[[z_col]]) else NA_real_,
      .groups = "drop"
    ) %>%
    arrange(if (ascending) score else desc(score)) %>%
    mutate(rank = row_number()) %>%
    dplyr::select(rank, drug_name, n_drugs_collapsed, target_genes, n_targets, score, p_value, z_score)
}

# Define how to rank drugs 
rwr_spec <- list(
  RWR_directed_BC = list(score_col = "bc_vs_AD", ascending = FALSE),
  RWR_directed_JSD = list(score_col = "jsd_vs_AD", ascending = TRUE),
  RWR_directed_Cosine = list(score_col = "cosine_vs_AD", ascending = FALSE),
  RWR_undirected_BC = list(score_col = "bc_undirected_vs_AD", ascending = FALSE)
)

# Collapse
rwr_collapsed <- list()
for (module in c("module_l0_m3", "module_l0_m1")) {
  rwr_raw <- if (module == "module_l0_m3") rwr_l0_m3 else rwr_l0_m1
  rwr_collapsed[[module]] <- list()
  
  for (key in names(rwr_spec)) {
    spec <- rwr_spec[[key]]
    rwr_collapsed[[module]][[key]] <- process_rwr_with_targets(
      rwr_raw, drug_data,
      score_col = spec$score_col,
      ascending = spec$ascending
    )
  }
}


################################################
# 8. Create Combined Summary Table
################################################
all_levels <- c("method1_min_undirected", "method2_min_directed",
                "method3_mean_undirected", "method4_mean_directed",
                "RWR_directed_BC", "RWR_directed_JSD", "RWR_directed_Cosine",
                "RWR_undirected_BC")

get_ct_overlap <- function(top_drugs_df, ct_drugs) {
  all_drugs <- top_drugs_df$drug_name %>% strsplit(";") %>% unlist() %>% unique()
  overlap <- intersect(all_drugs, ct_drugs)
  list(
    n_overlap = length(overlap),
    overlap_drugs = paste(sort(overlap), collapse = ";")
  )
}

build_summary_rows <- function(approach, module_name, metric_name, results_df) {
  lapply(c(10, 25, 50), function(top_n) {
    top_drugs_df <- results_df %>% head(top_n)
    n_total_drugs <- top_drugs_df$drug_name %>% strsplit(";") %>% unlist() %>% unique() %>% length()
    overlap_db <- get_ct_overlap(top_drugs_df, ct_drugs_drugbank)
    overlap_imm <- get_ct_overlap(top_drugs_df, ct_drugs_immunity_drugbank)
    
    data.frame(
      approach = approach,
      module = module_name,
      metric = metric_name,
      top_n = top_n,
      n_total_drugs = n_total_drugs,
      n_ct_drug = overlap_db$n_overlap,
      ct_drugs = overlap_db$overlap_drugs,
      n_ct_immune_drug = overlap_imm$n_overlap,
      ct_immune_drugs = overlap_imm$overlap_drugs,
      stringsAsFactors = FALSE
    )
  })
}

# Proximity
shortest_row <- list()
for (module_name in names(shortest_collapsed)) {
  for (method_name in names(shortest_collapsed[[module_name]])) {
    results_df <- shortest_collapsed[[module_name]][[method_name]] %>%
      arrange(proximity_z_score) %>%
      mutate(rank = row_number())
    
    shortest_row <- c(shortest_row,
                        build_summary_rows("Shortest_path", module_name, method_name, results_df))
  }
}

# RWR
rwr_rows <- list()
for (module_name in names(rwr_collapsed)) {
  for (met_key in names(rwr_collapsed[[module_name]])) {
    rwr_rows <- c(rwr_rows,
                  build_summary_rows("Diffusion_profile", module_name, met_key, rwr_collapsed[[module_name]][[met_key]]))
  }
}

# Combine and sort
summary_table <- bind_rows(c(shortest_row, rwr_rows)) %>%
  mutate(metric = factor(metric, levels = all_levels)) %>%
  arrange(module, top_n, metric)

# Print
summary_table

################################################
# 8b. Combined Modules Summary Table
################################################
build_combined_summary_rows <- function(approach, metric_name, df_m3, df_m1, score_col, ascending = TRUE) {
  lapply(c(10, 25, 50), function(top_n) {
    
    # Step 1: Take top N from each module independently
    top_m3 <- df_m3 %>% head(top_n)
    top_m1 <- df_m1 %>% head(top_n)
    
    # Step 2: Pool and deduplicate by target_genes
    combined <- bind_rows(top_m3, top_m1) %>%
      group_by(target_genes) %>%
      summarise(
        drug_name = paste(sort(unique(unlist(strsplit(drug_name, ";")))), collapse = ";"),
        n_drugs_collapsed = n_distinct(unlist(strsplit(drug_name, ";"))),
        .groups = "drop"
      )
    
    # Step 3: Count total unique drugs across all target sets
    n_total_drugs <- combined$drug_name %>% strsplit(";") %>% unlist() %>% unique() %>% length()
    overlap_db <- get_ct_overlap(combined, ct_drugs_drugbank)
    overlap_imm <- get_ct_overlap(combined, ct_drugs_immunity_drugbank)
    
    data.frame(
      approach = approach,
      module = "module_combined",
      metric = metric_name,
      top_n = top_n,
      n_total_drugs = n_total_drugs,
      n_ct_drug = overlap_db$n_overlap,
      ct_drugs = overlap_db$overlap_drugs,
      n_ct_immune_drug = overlap_imm$n_overlap,
      ct_immune_drugs = overlap_imm$overlap_drugs,
      stringsAsFactors = FALSE
    )
  })
}

# Combined Proximity rows
shortest_combined_rows <- list()
for (method_name in names(shortest_collapsed$module_l0_m3)) {
  shortest_combined_rows <- c(shortest_combined_rows,
                              build_combined_summary_rows(
                                approach = "Shortest_path",
                                metric_name = method_name,
                                df_m3 = shortest_collapsed$module_l0_m3[[method_name]],
                                df_m1 = shortest_collapsed$module_l0_m1[[method_name]],
                                score_col = "proximity_z_score",
                                ascending = TRUE
                              ))
}

# Combined RWR rows
rwr_combined_rows <- list()
for (met_key in names(rwr_collapsed$module_l0_m3)) {
  rwr_combined_rows <- c(rwr_combined_rows,
                         build_combined_summary_rows(
                           approach = "Diffusion_profile",
                           metric_name = met_key,
                           df_m3 = rwr_collapsed$module_l0_m3[[met_key]],
                           df_m1 = rwr_collapsed$module_l0_m1[[met_key]],
                           score_col = "score",
                           ascending = rwr_spec[[met_key]]$ascending
                         ))
}

# Combined-only summary table
combined_summary_table <- bind_rows(c(shortest_combined_rows, rwr_combined_rows)) %>%
  mutate(metric = factor(metric, levels = all_levels)) %>%
  arrange(top_n, metric)

# Print
combined_summary_table

# Output for supplementary data
# Combine both summary tables
full_summary <- bind_rows(summary_table, combined_summary_table) %>%
  arrange(module, top_n, metric)

# Load existing workbook and add new sheet
result_dir <- file.path(dir, "5. results")

wb <- loadWorkbook(file.path(result_dir, "Supplementary_data.xlsx"))
# Remove existing sheet if present
if ("Supp.4-1. Method_Comparison" %in% names(wb)) {
  removeWorksheet(wb, "Supp.4-1. Method_Comparison")
}
addWorksheet(wb, sheetName = "Supp.4-1. Method_Comparison")
writeData(wb, sheet = "Supp.4-1. Method_Comparison", full_summary)
saveWorkbook(wb, file.path(result_dir, "Supplementary_data.xlsx"), overwrite = TRUE)


################################################
# 9. Collapse Clinical Trial drugs by targets
################################################
get_ct_collapsed <- function(ct_drugs) {
  mic_g_drugbank_data_filtered %>%
    filter(drug_name %in% ct_drugs) %>%
    group_by(drug_name) %>%
    summarise(targets = list(unique(target)), .groups = "drop") %>%
    mutate(target_genes = sapply(targets, function(x) paste(sort(unique(x)), collapse = ";"))) %>%
    group_by(target_genes) %>%
    summarise(
      drug_name = paste(sort(unique(drug_name)), collapse = ";"),
      n_drugs_collapsed = n(),
      n_targets = length(strsplit(first(target_genes), ";")[[1]]),
      .groups = "drop"
    ) %>%
    dplyr::select(drug_name, n_drugs_collapsed, target_genes, n_targets)
}

ct_drugs_targets_collapsed <- get_ct_collapsed(ct_drugs_drugbank)
ct_drugs_immunity_targets_collapsed <- get_ct_collapsed(ct_drugs_immunity_drugbank)


#################################################################
# 10. Cumulative Spearman Correlation: Score vs Number of Targets
#################################################################

##################################
# 10-1. Get cumulative correlation
# Function
rolling_cor <- function(x, y) {
  n_max <- length(x)
  ns <- 10:n_max
  res <- t(sapply(ns, function(n) {
    ct <- cor.test(x[1:n], y[1:n], method = "spearman", exact = FALSE)
    c(r = ct$estimate, p = ct$p.value)
  }))
  data.frame(n = ns, r = res[, 1], p = res[, 2])
}

# Shortest Methods
shortest_rc_list <- list()
for (module_name in names(shortest_collapsed)) {
  for (method_name in names(shortest_collapsed[[module_name]])) {
    df <- shortest_collapsed[[module_name]][[method_name]]
    
    # Z-score
    df_z <- df %>% arrange(proximity_z_score)
    num_targets_z <- sapply(strsplit(df_z$target_genes, ";"), length)
    rc <- rolling_cor(num_targets_z, df_z$proximity_z_score)
    rc$module <- module_name
    rc$metric <- method_name
    rc$score_type <- "Z_score"
    rc$approach <- "Shortest_path"
    shortest_rc_list[[paste(module_name, method_name, "zscore", sep = "_")]] <- rc
    
    # Raw score
    df_raw <- df %>% arrange(proximity_score)
    num_targets_raw <- sapply(strsplit(df_raw$target_genes, ";"), length)
    rc_raw <- rolling_cor(num_targets_raw, df_raw$proximity_score)
    rc_raw$module <- module_name
    rc_raw$metric <- method_name
    rc_raw$score_type <- "Raw_score"
    rc_raw$approach <- "Shortest_path"
    shortest_rc_list[[paste(module_name, method_name, "raw", sep = "_")]] <- rc_raw
  }
}
proximity_rc_all <- bind_rows(shortest_rc_list)

# RWR Methods
rwr_rc_list <- list()
for (module_name in names(rwr_collapsed)) {
  for (method_name in names(rwr_collapsed[[module_name]])) {
    df <- rwr_collapsed[[module_name]][[method_name]]
    
    rc <- rolling_cor(df$score, df$n_targets)
    rc$module <- module_name
    rc$metric <- method_name
    rc$score_type <- paste0(method_name, "_score")
    rc$approach <- "Diffusion_profile"
    rwr_rc_list[[paste(module_name, method_name, sep = "_")]] <- rc
  }
}
rwr_rc_all <- bind_rows(rwr_rc_list)

# Combine
rc_combined <- bind_rows(proximity_rc_all, rwr_rc_all)


######################################
# 10-2. Figure for Shortest path-based
# Labeling
module_labels <- c("module_l0_m1" = "Level0_module1", "module_l0_m3" = "Level0_module3")
module_colors <- c("Level0_module1" = "#009E73", "Level0_module3" = "#D55E00")
proximity_methods <- c("method1_min_undirected", "method2_min_directed",
                       "method3_mean_undirected", "method4_mean_directed")
method_labels <- c("method1_min_undirected" = "Min_undirected",
                   "method2_min_directed" = "Min_directed",
                   "method3_mean_undirected" = "Mean_undirected",
                   "method4_mean_directed" = "Mean_directed")

sig_line <- -log10(0.05)

cum_cor_shortest <- lapply(seq_along(proximity_methods), function(i) {
  m <- proximity_methods[i]
  show_ylabel <- i %in% c(1, 3)
  show_xlabel <- i %in% c(3, 4)
  
  rc_df <- rc_combined %>%
    filter(metric == m, score_type %in% c("Raw_score", "Z_score")) %>%
    mutate(
      module_label = recode(module,
                            "module_l0_m1" = "Level0_module1",
                            "module_l0_m3" = "Level0_module3"),
      score_type = factor(score_type, levels = c("Raw_score", "Z_score"))
    )
  
  y_label_r <- if (show_ylabel) expression("Spearman " * rho) else NULL
  y_label_p <- if (show_ylabel) expression(-log[10](italic(p))) else NULL
  
  p1 <- ggplot(rc_df, aes(x = n, y = r, color = module_label, fill = module_label)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.5) +
    geom_line(linewidth = 0.75) +
    facet_wrap(~score_type, nrow = 1) +
    scale_color_manual(values = module_colors, name = "Module") +
    scale_fill_manual(values = module_colors, name = "Module") +
    labs(x = NULL, y = y_label_r, title = method_labels[m]) +
    theme_classic(base_size = 11) +
    theme(
      strip.background = element_rect(fill = "grey94", color = NA),
      strip.text = element_text(size = 8.5, face = "bold"),
      panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3),
      plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
      legend.position = "none",
      plot.margin = margin(8, 20, 0, 8),
      axis.title.x = element_blank()
    )
  
  p2 <- ggplot(rc_df, aes(x = n, y = -log10(p), color = module_label, fill = module_label)) +
    geom_hline(yintercept = sig_line, linetype = "dashed", color = "#CC0000", linewidth = 0.9) +
    geom_line(linewidth = 0.75) +
    annotate("text", x = -Inf, y = sig_line, label = "p = 0.05",
             hjust = -0.1, vjust = -0.5, size = 3, color = "#CC0000", fontface = "bold") +
    facet_wrap(~score_type, nrow = 1) +
    scale_color_manual(values = module_colors, name = "Module") +
    scale_fill_manual(values = module_colors, name = "Module") +
    labs(x = "Top n Target Sets (ranked)", y = y_label_p) +
    theme_classic(base_size = 11) +
    theme(
      strip.background = element_blank(),       # remove strip background
      strip.text       = element_blank(),       # remove strip labels
      panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3),
      legend.position = "none",
      plot.margin = margin(0, 20, 8, 8),
      axis.title.x = if (show_xlabel) element_text() else element_blank()
    )
  
  p1 / p2
})

# Arrange into 2x2 with single legend and margins
cum_cor_shortest_combined <- (cum_cor_shortest[[1]] | cum_cor_shortest[[2]]) / (cum_cor_shortest[[3]] | cum_cor_shortest[[4]]) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "right",
    plot.margin = margin(20, 20, 20, 20)
  )

# Save
figure_dir <- file.path(dir, "5. results/figures")

ggsave(file.path(figure_dir, "fig_cumulative_cor_shortest.pdf"),
       cum_cor_shortest_combined, width = 10, height = 8)

##################################
# 10-3. Figure for RWR_directed_BC
rc_df_rwr_bc <- rc_combined %>%
  filter(metric == "RWR_directed_BC") %>%
  mutate(
    module_label = recode(module, "module_l0_m1" = "Level0_module1", "module_l0_m3" = "Level0_module3")
  )

cum_cor_rwr_bc_coef <- ggplot(rc_df_rwr_bc, aes(x = n, y = r, color = module_label, fill = module_label)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.5) +
  geom_line(linewidth = 0.75) +
  facet_wrap(~"BC_Score") +
  scale_color_manual(values = module_colors, name = "Module") +
  scale_fill_manual(values = module_colors, name = "Module") +
  labs(x = NULL, y = expression("Spearman " * rho), title = "RWR_directed_BC") +
  theme_classic(base_size = 11) +
  theme(
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(size = 8.5, face = "bold"),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3),
    plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
    legend.position = "none",
    plot.margin = margin(8, 20, 2, 8),
    axis.title.x = element_blank()
  )

cum_cor_rwr_bc_pval <- ggplot(rc_df_rwr_bc, aes(x = n, y = -log10(p), color = module_label, fill = module_label)) +
  geom_hline(yintercept = sig_line, linetype = "dashed", color = "#CC0000", linewidth = 0.9) +
  geom_line(linewidth = 0.75) +
  annotate("text", x = -Inf, y = sig_line, label = "p = 0.05",
           hjust = -0.1, vjust = -0.5, size = 3, color = "#CC0000", fontface = "bold") +
  scale_color_manual(values = module_colors, name = "Module") +
  scale_fill_manual(values = module_colors, name = "Module") +
  labs(x = "Top n Target Sets (ranked)", y = expression(-log[10](italic(p)))) +
  theme_classic(base_size = 11) +
  theme(
    strip.background = element_blank(),
    strip.text = element_blank(),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3),
    legend.position = "right",
    plot.margin = margin(2, 20, 8, 8)
  )

# Combine
cum_cor_rwr_bc_combined <- cum_cor_rwr_bc_coef / cum_cor_rwr_bc_pval +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "right",
    plot.margin = margin(16, 20, 16, 20)
  )

# Save
ggsave(file.path(figure_dir, "fig_cumulative_cor_rwr_bc.pdf"),
       cum_cor_rwr_bc_combined, width = 6, height = 6)


########################################################################
# 11. Fisher's Exact Test Enrichment
########################################################################

#############
# 11-1. Setup
all_methods <- c("method1_min_undirected", "method2_min_directed",
                 "method3_mean_undirected", "method4_mean_directed",
                 "RWR_directed_BC", "RWR_directed_JSD", "RWR_directed_Cosine", "RWR_undirected_BC")

method_labels_all <- c(
  "method1_min_undirected" = "Min_undirected",
  "method2_min_directed" = "Min_directed",
  "method3_mean_undirected" = "Mean_undirected",
  "method4_mean_directed" = "Mean_directed",
  "RWR_directed_BC" = "RWR_directed_BC",
  "RWR_directed_JSD" = "RWR_directed_JSD",
  "RWR_directed_Cosine" = "RWR_directed_Cosine",
  "RWR_undirected_BC" = "RWR_undirected_BC"
)

bar_colors_all <- c(
  "method1_min_undirected" = "#4E79A7",
  "method2_min_directed" = "#F28E2B",
  "method3_mean_undirected" = "#E15759",
  "method4_mean_directed" = "#76B7B2",
  "RWR_directed_BC" = "#59A14F",
  "RWR_directed_JSD" = "#FF9DA7",
  "RWR_directed_Cosine" = "#BAB0AC",
  "RWR_undirected_BC" = "#B07AA1"
)

# Universe
universe_target_genes <- rwr_collapsed$module_l0_m3$RWR_directed_BC$target_genes
total_targets_universe <- length(universe_target_genes)
n_ct_universe <- sum(universe_target_genes %in% ct_drugs_targets_collapsed$target_genes)
n_ct_imm_universe <- sum(universe_target_genes %in% ct_drugs_immunity_targets_collapsed$target_genes)

# Helper functions
get_results_df <- function(met_key, module) {
  if (grepl("^RWR", met_key)) {
    rwr_collapsed[[module]][[met_key]]
  } else {
    shortest_collapsed[[module]][[met_key]]
  }
}

get_unique_targets <- function(met_key, top_n_val) {
  unique(c(
    head(get_results_df(met_key, "module_l0_m3")$target_genes, top_n_val),
    head(get_results_df(met_key, "module_l0_m1")$target_genes, top_n_val)
  ))
}

run_fisher <- function(a, top_n_combined, n_ct, total) {
  b <- top_n_combined - a
  c <- n_ct - a
  d <- max(total - top_n_combined - c, 0)
  fisher.test(matrix(c(a, b, c, d), nrow = 2), alternative = "greater")$p.value
}

######################################
# 11-2. Run enrichment for ALL methods
enrich_df_all <- map_dfr(c(10, 25, 50), function(top_n) {
  map_dfr(all_methods, function(met_key) {
    unique_targets <- get_unique_targets(met_key, top_n)
    top_n_combined <- length(unique_targets)
    n_overlap_all  <- sum(unique_targets %in% ct_drugs_targets_collapsed$target_genes)
    n_overlap_imm  <- sum(unique_targets %in% ct_drugs_immunity_targets_collapsed$target_genes)
    tibble(
      metric = met_key,
      top_n = top_n,
      top_n_combined = top_n_combined,
      n_overlap_all = n_overlap_all,
      n_overlap_imm = n_overlap_imm,
      p_all = run_fisher(n_overlap_all, top_n_combined, n_ct_universe,     total_targets_universe),
      p_imm = run_fisher(n_overlap_imm, top_n_combined, n_ct_imm_universe, total_targets_universe)
    )
  })
}) %>%
  mutate(
    log10p_all = -log10(p_all),
    log10p_imm = -log10(p_imm),
    metric = factor(metric, levels = all_methods),
    x_label = factor(method_labels_all[metric], levels = method_labels_all)
  )

# Save to supplementary
wb <- loadWorkbook(file.path(result_dir, "Supplementary_data.xlsx"))
if ("Supp.4-2. Enrichment_Test_All" %in% names(wb)) removeWorksheet(wb, "Supp.4-2. Enrichment_Test_All")
addWorksheet(wb, "Supp.4-2. Enrichment_Test_All")
writeData(wb, "Supp.4-2. Enrichment_Test_All", enrich_df_all)
saveWorkbook(wb, file.path(result_dir, "Supplementary_data.xlsx"), overwrite = TRUE)


############################################
# 11-3. Figure: All methods (top 10, 25, 50)
sig_line <- -log10(0.05)
y_max    <- max(enrich_df_all$log10p_all, enrich_df_all$log10p_imm, na.rm = TRUE) * 1.1

make_panel <- function(df_sub, y_col, label_col, title, bar_colors, method_levels) {
  df_sub <- df_sub %>% mutate(facet_title = title)
  ggplot(df_sub, aes(x = x_label, y = .data[[y_col]], fill = metric)) +
    geom_bar(stat = "identity", width = 0.55, color = "black", linewidth = 0.25) +
    geom_hline(yintercept = sig_line, linetype = "dashed", color = "#CC0000", linewidth = 0.6) +
    geom_text(aes(label = paste0(.data[[label_col]], "/", top_n_combined)),
              vjust = -0.4, size = 2.8, fontface = "bold", color = "grey20") +
    scale_fill_manual(values = bar_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, y_max)) +
    facet_wrap(~facet_title) +
    labs(x = NULL, y = expression(-log[10](italic(p)))) +
    theme_classic(base_size = 11) +
    theme(
      axis.text.x        = element_text(angle = 40, hjust = 1, color = "black", size = 7.5),
      axis.text.y        = element_text(color = "black", size = 9),
      axis.title.y       = element_text(size = 10, margin = margin(r = 8)),
      strip.background   = element_rect(fill = "grey94", color = NA),
      strip.text         = element_text(size = 6.5, face = "bold", color = "black"),
      panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3),
      panel.grid.major.x = element_blank(),
      legend.position    = "none"
    )
}

# Subset to methods used in main comparison (shortest + RWR BC)
methods_main <- c("method1_min_undirected", "method2_min_directed",
                  "method3_mean_undirected", "method4_mean_directed",
                  "RWR_directed_BC", "RWR_undirected_BC")

enrich_df_main <- enrich_df_all %>% filter(metric %in% methods_main) %>%
  mutate(metric  = factor(metric,  levels = methods_main),
         x_label = factor(method_labels_all[as.character(metric)],
                          levels = method_labels_all[methods_main]))

# Build panels for top 10, 25, 50
make_grp <- function(top_n_val, label) {
  p_all <- make_panel(enrich_df_main %>% filter(top_n == top_n_val),
                      "log10p_all", "n_overlap_all", "All CADRO Drugs",
                      bar_colors_all, methods_main)
  p_imm <- make_panel(enrich_df_main %>% filter(top_n == top_n_val),
                      "log10p_imm", "n_overlap_imm", "Immune-related CADRO Drugs",
                      bar_colors_all, methods_main)
  wrap_elements(
    (p_all + p_imm) + plot_annotation(
      title = label,
      theme = theme(plot.title = element_text(size = 11, face = "bold", hjust = 0.5))
    )
  )
}

grp10 <- make_grp(10, "Combined Top 10 Target Sets")
grp25 <- make_grp(25, "Combined Top 25 Target Sets")
grp50 <- make_grp(50, "Combined Top 50 Target Sets")

fig_enrich_main <- grp10 | grp25 | grp50

# Save
ggsave(file.path(figure_dir, "fig_enrichment_benchmark.pdf"),
       fig_enrich_main, width = 15, height = 5)

###############################################################
# 11-4. Figure: RWR directed methods ablation (BC, JSD, Cosine)
rwr_directed_methods <- c("RWR_directed_BC", "RWR_directed_JSD", "RWR_directed_Cosine")

enrich_df_rwr <- enrich_df_all %>%
  filter(metric %in% rwr_directed_methods) %>%
  mutate(metric  = factor(metric,  levels = rwr_directed_methods),
         x_label = factor(method_labels_all[as.character(metric)],
                          levels = method_labels_all[rwr_directed_methods]))

make_grp_rwr <- function(top_n_val, label) {
  p_all <- make_panel(enrich_df_rwr %>% filter(top_n == top_n_val),
                      "log10p_all", "n_overlap_all", "All CADRO Drugs",
                      bar_colors_all, rwr_directed_methods)
  p_imm <- make_panel(enrich_df_rwr %>% filter(top_n == top_n_val),
                      "log10p_imm", "n_overlap_imm", "Immune-related CADRO Drugs",
                      bar_colors_all, rwr_directed_methods)
  wrap_elements(
    (p_all + p_imm) + plot_annotation(
      title = label,
      theme = theme(plot.title = element_text(size = 11, face = "bold", hjust = 0.5))
    )
  )
}

grp10_rwr <- make_grp_rwr(10, "Combined Top 10 Target Sets")
grp25_rwr <- make_grp_rwr(25, "Combined Top 25 Target Sets")
grp50_rwr <- make_grp_rwr(50, "Combined Top 50 Target Sets")

fig_enrich_rwr <- grp10_rwr | grp25_rwr | grp50_rwr

# Save
ggsave(file.path(figure_dir, "fig_enrichment_ablation.pdf"),
       fig_enrich_rwr, width = 14.5, height = 5)


######################################################
# 12. Recovery / Hit Curve: Immune CT Drug Target Sets
######################################################

#############
# 12-1. Setup
max_rank <- 100

line_colors <- c(
  "method1_min_undirected" = "#4E79A7",
  "method2_min_directed" = "#F28E2B",
  "method3_mean_undirected" = "#E15759",
  "method4_mean_directed" = "#76B7B2",
  "RWR_directed_BC" = "#59A14F",
  "RWR_directed_JSD" = "#EDC948",
  "RWR_directed_Cosine" = "#B07AA1",
  "RWR_undirected_BC" = "#FF9DA7"
)

line_types <- c(
  "method1_min_undirected" = "dashed",
  "method2_min_directed" = "dashed",
  "method3_mean_undirected" = "dashed",
  "method4_mean_directed" = "dashed",
  "RWR_directed_BC" = "solid",
  "RWR_directed_JSD" = "solid",
  "RWR_directed_Cosine" = "solid",
  "RWR_undirected_BC" = "solid"
)

line_labels <- c(
  "method1_min_undirected" = "Min undirected",
  "method2_min_directed" = "Min directed",
  "method3_mean_undirected" = "Mean undirected",
  "method4_mean_directed" = "Mean directed",
  "RWR_directed_BC" = "RWR directed BC",
  "RWR_directed_JSD" = "RWR directed JSD",
  "RWR_directed_Cosine" = "RWR directed Cosine",
  "RWR_undirected_BC" = "RWR undirected BC"
)

module_facet_labels <- c(
  "module_l0_m3" = "Level0_module3",
  "module_l0_m1" = "Level0_module1"
)

#################################
# 12-2. Build recovery curve data
get_recovery_curve <- function(met_key, module, max_rank) {
  df <- get_results_df(met_key, module)  # reuse helper from section 11
  targets_ranked <- df$target_genes[1:min(max_rank, nrow(df))]
  tibble(
    rank = seq_along(targets_ranked),
    cumulative = cumsum(targets_ranked %in% ct_drugs_immunity_targets_collapsed$target_genes),
    metric = met_key,
    module = module
  )
}

recovery_df <- map_dfr(all_methods, function(m) {
  bind_rows(
    get_recovery_curve(m, "module_l0_m3", max_rank),
    get_recovery_curve(m, "module_l0_m1", max_rank)
  )
}) %>%
  mutate(
    metric = factor(metric, levels = all_methods),
    facet_label = factor(module_facet_labels[module], levels = module_facet_labels)
  )

###########################
# 12-3. Plot recovery curve
endpoint_df <- recovery_df %>%
  group_by(metric, module) %>%
  slice_max(rank, n = 1) %>%
  ungroup() %>%
  mutate(method_label = line_labels[as.character(metric)])

p_recovery <- ggplot(recovery_df, aes(x = rank, y = cumulative,
                                      color = metric, linetype = metric)) +
  # Reference lines
  geom_vline(xintercept = c(10, 25, 50), linetype = "dotted",
             color = "grey40", linewidth = 0.4) +
  # Recovery curves
  geom_step(linewidth = 0.8) +
  # Endpoint labels
  geom_text_repel(
    data = endpoint_df,
    aes(x = rank, y = cumulative, label = method_label, color = metric),
    size = 2.8,
    fontface = "bold",
    nudge_x = 3,
    direction = "y",
    hjust = 0,
    segment.size = 0.3,
    segment.color = "grey60",
    box.padding = 0.2,
    show.legend = FALSE,
    xlim = c(NA, max_rank * 1.6)
  ) +
  scale_color_manual(values = line_colors, guide = "none") +
  scale_linetype_manual(values = line_types, guide = "none") +
  scale_x_continuous(
    breaks = c(1, 10, 25, 50, 100),
    limits = c(1, max_rank * 1.55)
  ) +
  scale_y_continuous(
    breaks = 0:6,
    limits = c(0, 6),
    expand = expansion(mult = c(0, 0.05))
  ) +
  facet_wrap(~facet_label, ncol = 2) +
  labs(
    x = "Top n ranked target sets",
    y = "Cumulative immune CT drug target sets recovered",
    title = ""
  ) +
  theme_classic(base_size = 11) +
  theme(
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(size = 10, face = "bold"),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3),
    panel.grid.major.x = element_blank(),
    legend.position = "none",
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
    axis.text = element_text(color = "black", size = 9),
    plot.margin = margin(t = 10, r = 20, b = 20, l = 20)
  )

# Save
ggsave(file.path(figure_dir, "fig_recovery_curve.pdf"),
       p_recovery, width = 10, height = 5)


##################################################################
# 13. RWR Directed Methods: Score Correlation & Jaccard Similarity
##################################################################

#############
# 13-1. Setup
module_label <- c("module_l0_m3" = "Level0_module3", "module_l0_m1" = "Level0_module1")

#########################################
# 13-2. Score Correlation (BC vs JSD/Cosine)
# Merge scores per module
spearman_df <- map_dfr(c("module_l0_m3", "module_l0_m1"), function(mod) {
  bc <- rwr_collapsed[[mod]]$RWR_directed_BC %>% dplyr::select(target_genes, BC = score)
  jsd <- rwr_collapsed[[mod]]$RWR_directed_JSD %>% dplyr::select(target_genes, JSD = score)
  cosine <- rwr_collapsed[[mod]]$RWR_directed_Cosine %>% dplyr::select(target_genes, Cosine = score)
  bc %>%
    inner_join(jsd, by = "target_genes") %>%
    inner_join(cosine, by = "target_genes") %>%
    mutate(module = mod)
})

# Compute correlations per module
cor_df <- map_dfr(c("module_l0_m3", "module_l0_m1"), function(mod) {
  df <- spearman_df %>% filter(module == mod)
  cor_jsd <- cor.test(df$BC, df$JSD, method = "spearman", exact = FALSE)
  cor_cosine <- cor.test(df$BC, df$Cosine, method = "spearman", exact = FALSE)
  tibble(
    module = mod,
    comparison = c("JSD", "Cosine"),
    rho = c(cor_jsd$estimate, cor_cosine$estimate),
    pval = c(cor_jsd$p.value, cor_cosine$p.value)
  )
})

# Scatter plot function
make_cor_plot <- function(df_points, x_col, y_col, rho, pval, color, strip_title) {
  label <- paste0("rho == ", round(rho, 3), "~~italic(p) == ", format(pval, digits = 2))
  df_points <- df_points %>% mutate(facet_title = strip_title)
  ggplot(df_points, aes(x = .data[[x_col]], y = .data[[y_col]])) +
    geom_point(alpha = 0.4, size = 1.2, color = color) +
    annotate("text", x = -Inf, y = Inf, label = label, parse = TRUE,
             hjust = -0.1, vjust = 1.4, size = 3.5) +
    facet_wrap(~facet_title) +
    labs(x = x_col, y = y_col) +
    theme_classic(base_size = 11) +
    theme(
      axis.text = element_text(color = "black", size = 9),
      axis.title = element_text(size = 10),
      strip.background = element_rect(fill = "grey94", color = NA),
      strip.text = element_text(size = 9, face = "bold", color = "black"),
      panel.grid.major.y = element_line(color = "grey92", linewidth = 0.3)
    )
}

# Build rows per module
row_list <- map(c("module_l0_m3", "module_l0_m1"), function(mod) {
  df <- spearman_df %>% filter(module == mod)
  cors <- cor_df %>% filter(module == mod)
  
  p_jsd <- make_cor_plot(
    df, "BC", "JSD",
    rho = cors %>% filter(comparison == "JSD") %>% pull(rho),
    pval = cors %>% filter(comparison == "JSD") %>% pull(pval),
    color = "#4E79A7",
    strip_title = "BC vs JSD"
  )
  p_cosine <- make_cor_plot(
    df, "BC", "Cosine",
    rho = cors %>% filter(comparison == "Cosine") %>% pull(rho),
    pval = cors %>% filter(comparison == "Cosine") %>% pull(pval),
    color = "#F28E2B",
    strip_title = "BC vs Cosine"
  )
  
  wrap_elements(
    (p_jsd + p_cosine) + plot_annotation(
      title = module_label[mod],
      theme = theme(plot.title = element_text(size = 11, face = "bold", hjust = 0.5))
    )
  )
})

fig_A <- row_list[[1]] / row_list[[2]]

###############################################
# 13-3. Jaccard Similarity of Top-n Target Sets
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))

method_pairs <- list(
  c("RWR_directed_BC", "RWR_directed_JSD"),
  c("RWR_directed_BC", "RWR_directed_Cosine")
)

jaccard_df <- map_dfr(c(10, 25, 50), function(top_n) {
  map_dfr(method_pairs, function(pair) {
    
    # Per module rows
    per_module <- map_dfr(c("module_l0_m3", "module_l0_m1"), function(mod) {
      t1 <- head(rwr_collapsed[[mod]][[pair[1]]]$target_genes, top_n)
      t2 <- head(rwr_collapsed[[mod]][[pair[2]]]$target_genes, top_n)
      tibble(
        comparison = paste0(pair[1], " vs ", pair[2]),
        module = mod,
        top_n = top_n,
        jaccard = jaccard(t1, t2),
        n_intersect = length(intersect(t1, t2)),
        n_union = length(union(t1, t2))
      )
    })
    
    # Combined row
    t1_combined <- unique(c(
      head(rwr_collapsed$module_l0_m3[[pair[1]]]$target_genes, top_n),
      head(rwr_collapsed$module_l0_m1[[pair[1]]]$target_genes, top_n)
    ))
    t2_combined <- unique(c(
      head(rwr_collapsed$module_l0_m3[[pair[2]]]$target_genes, top_n),
      head(rwr_collapsed$module_l0_m1[[pair[2]]]$target_genes, top_n)
    ))
    combined <- tibble(
      comparison = paste0(pair[1], " vs ", pair[2]),
      module = "Combined",
      top_n = top_n,
      jaccard = jaccard(t1_combined, t2_combined),
      n_intersect = length(intersect(t1_combined, t2_combined)),
      n_union = length(union(t1_combined, t2_combined))
    )
    
    bind_rows(per_module, combined)
  })
})

comparison_labels <- c(
  "RWR_directed_BC vs RWR_directed_JSD"    = "BC vs JSD",
  "RWR_directed_BC vs RWR_directed_Cosine" = "BC vs Cosine"
)

########################
# 13-4. Combine and save
fig_A <- row_list[[1]] / row_list[[2]]

fig_B <- jaccard_df %>%
  mutate(
    comparison = comparison_labels[comparison],
    facet = factor(paste0("Top ", top_n), levels = c("Top 10", "Top 25", "Top 50")),
    module = recode(module,
                    "module_l0_m1" = "Level0_module1",
                    "module_l0_m3" = "Level0_module3",
                    "Combined"     = "Combined"),
    module = factor(module, levels = c("Level0_module3", "Level0_module1", "Combined")),
    comparison = factor(comparison, levels = c("BC vs JSD", "BC vs Cosine"))
  ) %>%
  ggplot(aes(x = comparison, y = module, fill = jaccard)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = paste0(round(jaccard, 2), "\n(", n_intersect, "/", n_union, ")")),
            size = 3, color = "black") +
  scale_fill_gradient(low = "#f7fbff", high = "#2171b5", limits = c(0, 1), name = "Jaccard") +
  scale_y_discrete(limits = rev) +
  facet_wrap(~facet, ncol = 3) +   # ncol=3 puts all three top-n side by side
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(color = "black", size = 9),
    axis.text.y = element_text(color = "black", size = 9),
    strip.background = element_rect(fill = "grey94", color = NA),
    strip.text = element_text(size = 10, face = "bold")
  )

fig_13 <- (wrap_elements(fig_A) | wrap_elements(fig_B)) +
  plot_layout(widths = c(1, 1.2)) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.tag = element_text(size = 14, face = "bold"))
  )

# Save
ggsave(file.path(figure_dir, "fig_rwr_similarity.pdf"),
       fig_13, width = 15, height = 6)


###################################################
# 14. 2D Binning of In- and out-degree distribution
###################################################
# Load pooling data
rwr_result_dir <- file.path(dir, "3. pyrwr/results")

node_bins_df <- read_csv(file.path(rwr_result_dir, "node_bins_pool_size_100.csv"))
bin_edges_df <- read_csv(file.path(rwr_result_dir, "bin_edges_pool_size_100.csv"))

in_bin_edges <- bin_edges_df$in_bin_edges
out_bin_edges <- bin_edges_df$out_bin_edges

# Build tick labels
make_tick_labels <- function(bin_edges) {
  n <- length(bin_edges)
  labels <- character(n)
  for (i in seq_len(n)) {
    if (i == 1) {
      labels[i] <- "0"
    } else {
      low <- as.integer(bin_edges[i - 1]) + 1L
      high <- as.integer(bin_edges[i])
      labels[i] <- if (low == high) as.character(low) else paste0(low, "-", high)
    }
  }
  labels
}

in_tick_labels <- make_tick_labels(in_bin_edges)
out_tick_labels <- make_tick_labels(out_bin_edges)

# Aggregate counts per 2D bin
grid_df <- node_bins_df %>%
  group_by(in_bin, out_bin) %>%
  summarise(
    total_count  = n(),
    target_count = sum(is_target),
    .groups = "drop"
  ) %>%
  mutate(
    label = ifelse(target_count >= 0, paste0(target_count, "/", total_count), ""),
    in_bin_f = factor(in_bin, levels = sort(unique(in_bin)), labels = in_tick_labels[sort(unique(in_bin)) + 1]),
    out_bin_f = factor(out_bin, levels = sort(unique(out_bin)), labels = out_tick_labels[sort(unique(out_bin)) + 1])
  )

# Plot
fig_2d_bin_dist <- ggplot(grid_df, aes(x = out_bin_f, y = in_bin_f)) +
  geom_tile(aes(fill = total_count), color = "white", linewidth = 0.4) +
  geom_text(aes(label = label), size = 3, fontface = "bold", color = "white") +
  scale_fill_gradient(
    low      = "#dce9f5",
    high     = "#08519C",
    trans    = "log10",
    breaks   = 10^(0:3),
    labels   = scales::label_comma(),
    na.value = "white",
    name     = "Number of Genes"
  ) +
  labs(
    title    = "",
    x        = "Out-degree",
    y        = "In-degree"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title       = element_text(face = "bold", size = 13, hjust = 0.5),
    axis.text        = element_text(size = 9),
    axis.title       = element_text(size = 12),
    legend.title     = element_text(size = 10),
    legend.text      = element_text(size = 8),
    panel.grid       = element_blank()
  )

# Save
ggsave(
  file.path(figure_dir, paste0("fig_2d_bin_dist_heatmap.pdf")),
  fig_2d_bin_dist, width = 7, height = 7, dpi = 300
)
