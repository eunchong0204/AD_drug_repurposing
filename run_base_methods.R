# Shortest Path Proximity Drug Repurposing — 4-Method Analysis with Permutation Testing
# - Build directed/undirected graphs; compute shortest path proximity for 4 methods:
#   Min (undirected/directed) and D_max-capped Mean (undirected/directed)
# - Collapse drugs by identical target sets; 2D degree-bin matched permutation (n=1000)
# - Output: proximity_all_methods_results_2d_bin_pool_seed_42_dmax.rds



##########
# 0. Setup
##########
library(igraph)
library(dplyr)
library(digest)
library(tidyr)

# Base directory
dir <- "path/to/AD_Drug_Repurposing_project"


################
# 1. Settings
################
N_PERMUTATIONS <- 1000
DO_PERMUTATION <- TRUE
RANDOM_SEED <- 42
OUTPUT_SUFFIX <- paste0("seed_", RANDOM_SEED, "_dmax")

set.seed(RANDOM_SEED)


################
# 2. Load Data
################
data_dir <- file.path(dir, "3. pyrwr/data")

mic_g_ad_gene_yang <- read.csv(file.path(data_dir, "mic_g_ad_gene_yang.csv"))
mic_g_nodes_all <- read.csv(file.path(data_dir, "mic_g_nodes_all.csv"))
mic_g_edges_all <- read.csv(file.path(data_dir, "mic_g_edges_all.csv"))
mic_g_drugbank_data_filtered <- read.csv(file.path(data_dir, "mic_g_drugbank_data_filtered.csv"))
infomap_result <- read.csv(file.path(dir, "2. infomap/results/infomap_result.csv"))


###########################
# 3. Load gene pool mapping
###########################
pool_mapping_df <- read.csv(file.path(data_dir, "target_gene_pool_mapping_2d_bins_pool_size_100.csv"), stringsAsFactors = FALSE)

# Convert to list format: pool_mapping[[target_gene]] = c(pool genes)
pool_mapping <- list()
for (i in seq_len(nrow(pool_mapping_df))) {
  target_gene <- pool_mapping_df$target_gene[i]
  pool_genes  <- strsplit(pool_mapping_df$pool_genes[i], ";")[[1]]
  pool_mapping[[target_gene]] <- pool_genes
}

# Precompute pool_id lookup for efficiency
pool_id_map <- setNames(pool_mapping_df$pool_id, pool_mapping_df$target_gene)


################
# 4. Build graphs
################
# Undirected graph
g_undirected <- graph_from_data_frame(mic_g_edges_all, directed = FALSE)
# Directed graph
g_directed   <- graph_from_data_frame(mic_g_edges_all, directed = TRUE)


#####################
# 5. Helper functions
#####################

###########################################################
# 5-1. Proximity calculation (using pre-computed distances)
# Method 1 & 2: Min shortest path
compute_min_proximity_from_matrix <- function(dist_matrix, target_indices, ad_indices, Dmax) {
  if (length(target_indices) == 0 || length(ad_indices) == 0) {
    return(NA_real_)
  }
  sub_matrix <- dist_matrix[target_indices, ad_indices, drop = FALSE]
  # Replace Inf with Dmax
  sub_matrix[is.infinite(sub_matrix)] <- Dmax
  return(min(sub_matrix, na.rm = TRUE))
}

# Method 3 & 4: Mean shortest path with capped distance
compute_mean_proximity_from_matrix_capped <- function(dist_matrix, target_indices, ad_indices, Dmax) {
  if (length(target_indices) == 0 || length(ad_indices) == 0) {
    return(list(proximity_score = NA_real_, n_reachable = 0, frac_reachable = 0))
  }
  
  sub_matrix <- dist_matrix[target_indices, ad_indices, drop = FALSE]
  
  # For each drug target (row), find minimum distance to any AD gene
  min_dist_per_target <- apply(sub_matrix, 1, function(row) {
    finite_vals <- row[is.finite(row)]
    if (length(finite_vals) > 0) {
      return(min(finite_vals))
    } else {
      return(Inf)
    }
  })
  
  # Count reachable targets (before capping)
  n_reachable    <- sum(is.finite(min_dist_per_target))
  frac_reachable <- n_reachable / length(min_dist_per_target)
  
  # Cap unreachable distances at Dmax
  min_dist_per_target[is.infinite(min_dist_per_target)] <- Dmax
  
  # Compute mean over ALL targets (with capped distances)
  mean_proximity <- mean(min_dist_per_target)
  
  return(list(
    proximity_score = mean_proximity,
    n_reachable     = n_reachable,
    frac_reachable  = frac_reachable
  ))
}

######################################################
# 5-2. drug-level no-replacement sampling with restart
sample_perm_targets_drug_noreplace <- function(valid_targets, pool_mapping, max_attempts = 100) {
  # Sample one fake gene per target, without replacement across the drug
  # Process targets with smallest pool first (greedy algorithm)
  # Restart if sampling fails (strict no-replacement)
  
  for (attempt in seq_len(max_attempts)) {
    used         <- character(0)
    perm_targets <- character(length(valid_targets))
    names(perm_targets) <- valid_targets
    failed <- FALSE
    
    # Order targets by pool size (smallest first)
    pool_sizes  <- sapply(valid_targets, function(t) length(pool_mapping[[t]]))
    ord         <- order(pool_sizes)
    targets_ord <- valid_targets[ord]
    
    for (t in targets_ord) {
      candidates <- setdiff(pool_mapping[[t]], used)
      if (length(candidates) == 0) {
        # No candidates available - restart this permutation
        failed <- TRUE
        break
      }
      pick <- sample(candidates, 1)
      perm_targets[t] <- pick
      used <- c(used, pick)
    }
    
    if (!failed) {
      # Success! Return the sampled genes
      return(unname(perm_targets))
    }
    # If we reach here, sampling failed - try again
  }
  
  # If we've exhausted max_attempts, warn and return NA
  warning(paste("Failed to sample without replacement after", max_attempts, "attempts. Returning NAs."))
  return(rep(NA_character_, length(valid_targets)))
}


###########################
# 6. Main Analysis Function
###########################
analyze_module_all_methods <- function(row_index) {
  
  module_name <- infomap_result$module[row_index]
  
  # Get AD genes for this module
  ad_genes      <- unique(unlist(strsplit(infomap_result$ad_gene_names[row_index], ";")))
  ad_in_network <- intersect(ad_genes, V(g_undirected)$name)
  
  # Prepare drug data
  drug_data <- mic_g_drugbank_data_filtered %>%
    group_by(drug_name) %>%
    summarise(
      targets   = list(sort(unique(target))),
      n_targets = n_distinct(target),
      .groups   = "drop"
    )
  total_drugs <- nrow(drug_data)
  
  #############################################
  # 6.1 Collapse drugs by identical target sets
  drug_data <- drug_data %>%
    mutate(
      target_signature = sapply(targets, function(t) digest(t, algo = "md5"))
    )
  
  # Group drugs with identical targets
  # NOTE: targets is a list column, so we must wrap first(targets) in list()
  # to prevent dplyr from unnesting it into multiple rows per gene
  drug_groups <- drug_data %>%
    group_by(target_signature) %>%
    summarise(
      drug_names = list(drug_name),
      n_drugs    = n(),
      targets    = list(first(targets)),
      n_targets  = first(n_targets),
      .groups    = "drop"
    )
  
  ###########################
  # 6-2. Pre-compute distance
  # Collect all possible genes (real targets + all pool genes)
  all_real_targets  <- unique(unlist(drug_groups$targets))
  all_pool_genes    <- unique(unlist(pool_mapping))
  all_possible_genes <- unique(c(all_real_targets, all_pool_genes))
  
  # Filter to genes in network
  all_genes_in_network <- intersect(all_possible_genes, V(g_undirected)$name)
  
  dist_matrix_undirected <- distances(g_undirected, v = all_genes_in_network, to = ad_in_network)
  rownames(dist_matrix_undirected) <- all_genes_in_network
  colnames(dist_matrix_undirected) <- ad_in_network
  
  dist_matrix_directed <- distances(g_directed, v = all_genes_in_network, to = ad_in_network, mode = "out")
  rownames(dist_matrix_directed) <- all_genes_in_network
  colnames(dist_matrix_directed) <- ad_in_network
  
  # COMPUTE D_MAX (99th percentile of finite distances)
  finite_dists_undirected <- dist_matrix_undirected[is.finite(dist_matrix_undirected)]
  Dmax_undirected <- max(finite_dists_undirected)
  
  finite_dists_directed <- dist_matrix_directed[is.finite(dist_matrix_directed)]
  Dmax_directed   <- max(finite_dists_directed)
  
  # Storage for results - one list per method
  results_method1 <- list()  # Min undirected
  results_method2 <- list()  # Min directed (out)
  results_method3 <- list()  # Mean undirected (capped)
  results_method4 <- list()  # Mean directed (out) (capped)
  
  #####################################
  # 6-3. Process each unique target set
  for (group_idx in seq_len(nrow(drug_groups))) {
    
    # Progress indicator every 10 unique target sets
    if (group_idx %% 10 == 0) {
      cat("  Processing target set", group_idx, "out of", nrow(drug_groups),
          "(", round(group_idx / nrow(drug_groups) * 100, 1), "%)\n")
    }
    
    drug_targets <- drug_groups$targets[[group_idx]]
    drug_names   <- drug_groups$drug_names[[group_idx]]
    
    # Step 1: targets with pool mappings
    valid_targets <- drug_targets[drug_targets %in% names(pool_mapping)]
    if (length(valid_targets) == 0) next
    
    # Step 2: of those, targets that are also in the network (have distance info)
    targets_in_network <- intersect(valid_targets, all_genes_in_network)
    if (length(targets_in_network) == 0) next
    
    targets_not_in_network <- setdiff(valid_targets, all_genes_in_network)
    n_targets_not_in_network <- length(targets_not_in_network)
    
    # Get indices in distance matrix for targets that ARE in network
    target_indices <- match(targets_in_network, rownames(dist_matrix_undirected))
    ad_indices     <- seq_len(ncol(dist_matrix_undirected))
    
    # Calculate REAL proximity for Methods 1 & 2 (min-based)
    real_prox_min_undirected <- compute_min_proximity_from_matrix(
      dist_matrix_undirected, target_indices, ad_indices, Dmax_undirected)
    real_prox_min_directed   <- compute_min_proximity_from_matrix(
      dist_matrix_directed, target_indices, ad_indices, Dmax_directed)
    
    # Calculate REAL proximity for Methods 3 & 4 (mean-based, capped)
    mean_result_undirected <- compute_mean_proximity_from_matrix_capped(
      dist_matrix_undirected, target_indices, ad_indices, Dmax_undirected)
    
    # Adjust mean to include targets not in network (they get Dmax)
    n_in_network  <- length(targets_in_network)
    n_total_valid <- length(valid_targets)  # = n_in_network + n_targets_not_in_network
    
    if (n_total_valid > n_in_network) {
      # Weighted average: existing mean over in-network targets + Dmax for out-of-network
      real_prox_mean_undirected <- (mean_result_undirected$proximity_score * n_in_network +
                                      Dmax_undirected * n_targets_not_in_network) / n_total_valid
      n_reachable_undirected    <- mean_result_undirected$n_reachable
      frac_reachable_undirected <- n_reachable_undirected / n_total_valid
    } else {
      real_prox_mean_undirected <- mean_result_undirected$proximity_score
      n_reachable_undirected    <- mean_result_undirected$n_reachable
      frac_reachable_undirected <- mean_result_undirected$frac_reachable
    }
    
    mean_result_directed <- compute_mean_proximity_from_matrix_capped(
      dist_matrix_directed, target_indices, ad_indices, Dmax_directed)
    
    if (n_total_valid > n_in_network) {
      real_prox_mean_directed <- (mean_result_directed$proximity_score * n_in_network +
                                    Dmax_directed * n_targets_not_in_network) / n_total_valid
      n_reachable_directed    <- mean_result_directed$n_reachable
      frac_reachable_directed <- n_reachable_directed / n_total_valid
    } else {
      real_prox_mean_directed <- mean_result_directed$proximity_score
      n_reachable_directed    <- mean_result_directed$n_reachable
      frac_reachable_directed <- mean_result_directed$frac_reachable
    }
    
    # Skip if any method returns NA
    if (is.na(real_prox_min_undirected) || is.na(real_prox_min_directed) ||
        is.na(real_prox_mean_undirected) || is.na(real_prox_mean_directed)) {
      next
    }
    
    # Permutation test
    if (DO_PERMUTATION) {
      
      perm_prox_min_undirected  <- numeric(N_PERMUTATIONS)
      perm_prox_min_directed    <- numeric(N_PERMUTATIONS)
      perm_prox_mean_undirected <- numeric(N_PERMUTATIONS)
      perm_prox_mean_directed   <- numeric(N_PERMUTATIONS)
      
      n_fake_genes_excluded <- integer(N_PERMUTATIONS)
      
      for (perm_idx in seq_len(N_PERMUTATIONS)) {
        
        # Sample from pools for ALL valid_targets (consistent with real score)
        perm_targets_all <- sample_perm_targets_drug_noreplace(valid_targets, pool_mapping)
        
        # Remove NAs (from failed sampling)
        perm_targets_all <- perm_targets_all[!is.na(perm_targets_all)]
        n_perm_total     <- length(perm_targets_all)
        
        # Split into in-network and not-in-network
        perm_targets_in_network     <- intersect(perm_targets_all, all_genes_in_network)
        perm_targets_not_in_network <- setdiff(perm_targets_all, all_genes_in_network)
        n_perm_in_network     <- length(perm_targets_in_network)
        n_perm_not_in_network <- length(perm_targets_not_in_network)
        
        n_fake_genes_excluded[perm_idx] <- n_perm_not_in_network
        
        if (n_perm_total == 0) {
          perm_prox_min_undirected[perm_idx]  <- NA_real_
          perm_prox_min_directed[perm_idx]    <- NA_real_
          perm_prox_mean_undirected[perm_idx] <- NA_real_
          perm_prox_mean_directed[perm_idx]   <- NA_real_
          next
        }
        
        if (n_perm_in_network > 0) {
          perm_target_indices <- match(perm_targets_in_network, rownames(dist_matrix_undirected))
          
          # Method 1: Min undirected
          perm_prox_min_undirected[perm_idx] <- compute_min_proximity_from_matrix(
            dist_matrix_undirected, perm_target_indices, ad_indices, Dmax_undirected)
          
          # Method 2: Min directed
          perm_prox_min_directed[perm_idx] <- compute_min_proximity_from_matrix(
            dist_matrix_directed, perm_target_indices, ad_indices, Dmax_directed)
          
          # Method 3: Mean undirected (capped) - include out-of-network as Dmax
          perm_mean_und <- compute_mean_proximity_from_matrix_capped(
            dist_matrix_undirected, perm_target_indices, ad_indices, Dmax_undirected)
          
          if (n_perm_not_in_network > 0) {
            perm_prox_mean_undirected[perm_idx] <-
              (perm_mean_und$proximity_score * n_perm_in_network +
                 Dmax_undirected * n_perm_not_in_network) / n_perm_total
          } else {
            perm_prox_mean_undirected[perm_idx] <- perm_mean_und$proximity_score
          }
          
          # Method 4: Mean directed (capped) - include out-of-network as Dmax
          perm_mean_dir <- compute_mean_proximity_from_matrix_capped(
            dist_matrix_directed, perm_target_indices, ad_indices, Dmax_directed)
          
          if (n_perm_not_in_network > 0) {
            perm_prox_mean_directed[perm_idx] <-
              (perm_mean_dir$proximity_score * n_perm_in_network +
                 Dmax_directed * n_perm_not_in_network) / n_perm_total
          } else {
            perm_prox_mean_directed[perm_idx] <- perm_mean_dir$proximity_score
          }
          
        } else {
          # All permuted targets are outside the network
          # Min methods: score = Dmax (since all targets get Dmax)
          perm_prox_min_undirected[perm_idx] <- Dmax_undirected
          perm_prox_min_directed[perm_idx]   <- Dmax_directed
          
          # Mean methods: score = Dmax (all targets contribute Dmax)
          perm_prox_mean_undirected[perm_idx] <- Dmax_undirected
          perm_prox_mean_directed[perm_idx]   <- Dmax_directed
        }
      }
      
      # Calculate statistics for Method 1 (Min undirected)
      perm_valid <- perm_prox_min_undirected[!is.na(perm_prox_min_undirected)]
      n_valid_perms_min_undirected   <- length(perm_valid)
      n_excluded_perms_min_undirected <- N_PERMUTATIONS - n_valid_perms_min_undirected
      mean_fake_genes_excluded_val   <- mean(n_fake_genes_excluded)
      
      if (length(perm_valid) > 0) {
        p_val_min_undirected <- (1 + sum(perm_valid <= real_prox_min_undirected)) / (length(perm_valid) + 1)
        z_score_min_undirected <- if (length(perm_valid) > 1 && sd(perm_valid) > 0) {
          (real_prox_min_undirected - mean(perm_valid)) / sd(perm_valid)
        } else { NA_real_ }
      } else {
        p_val_min_undirected   <- NA_real_
        z_score_min_undirected <- NA_real_
      }
      
      # Calculate statistics for Method 2 (Min directed out)
      perm_valid <- perm_prox_min_directed[!is.na(perm_prox_min_directed)]
      n_valid_perms_min_directed    <- length(perm_valid)
      n_excluded_perms_min_directed <- N_PERMUTATIONS - n_valid_perms_min_directed
      
      if (length(perm_valid) > 0) {
        p_val_min_directed <- (1 + sum(perm_valid <= real_prox_min_directed)) / (length(perm_valid) + 1)
        z_score_min_directed <- if (length(perm_valid) > 1 && sd(perm_valid) > 0) {
          (real_prox_min_directed - mean(perm_valid)) / sd(perm_valid)
        } else { NA_real_ }
      } else {
        p_val_min_directed   <- NA_real_
        z_score_min_directed <- NA_real_
      }
      
      # Calculate statistics for Method 3 (Mean undirected - capped)
      perm_valid <- perm_prox_mean_undirected[!is.na(perm_prox_mean_undirected)]
      n_valid_perms_mean_undirected    <- length(perm_valid)
      n_excluded_perms_mean_undirected <- N_PERMUTATIONS - n_valid_perms_mean_undirected
      
      if (length(perm_valid) > 0) {
        p_val_mean_undirected <- (1 + sum(perm_valid <= real_prox_mean_undirected)) / (length(perm_valid) + 1)
        z_score_mean_undirected <- if (length(perm_valid) > 1 && sd(perm_valid) > 0) {
          (real_prox_mean_undirected - mean(perm_valid)) / sd(perm_valid)
        } else { NA_real_ }
      } else {
        p_val_mean_undirected   <- NA_real_
        z_score_mean_undirected <- NA_real_
      }
      
      # Calculate statistics for Method 4 (Mean directed out - capped)
      perm_valid <- perm_prox_mean_directed[!is.na(perm_prox_mean_directed)]
      n_valid_perms_mean_directed    <- length(perm_valid)
      n_excluded_perms_mean_directed <- N_PERMUTATIONS - n_valid_perms_mean_directed
      
      if (length(perm_valid) > 0) {
        p_val_mean_directed <- (1 + sum(perm_valid <= real_prox_mean_directed)) / (length(perm_valid) + 1)
        z_score_mean_directed <- if (length(perm_valid) > 1 && sd(perm_valid) > 0) {
          (real_prox_mean_directed - mean(perm_valid)) / sd(perm_valid)
        } else { NA_real_ }
      } else {
        p_val_mean_directed   <- NA_real_
        z_score_mean_directed <- NA_real_
      }
      
    } else {
      # No permutation
      p_val_min_undirected   <- NA_real_;  z_score_min_undirected   <- NA_real_
      n_valid_perms_min_undirected   <- NA_integer_;  n_excluded_perms_min_undirected <- NA_integer_
      mean_fake_genes_excluded_val   <- NA_real_
      
      p_val_min_directed     <- NA_real_;  z_score_min_directed     <- NA_real_
      n_valid_perms_min_directed     <- NA_integer_;  n_excluded_perms_min_directed  <- NA_integer_
      
      p_val_mean_undirected  <- NA_real_;  z_score_mean_undirected  <- NA_real_
      n_valid_perms_mean_undirected  <- NA_integer_;  n_excluded_perms_mean_undirected <- NA_integer_
      
      p_val_mean_directed    <- NA_real_;  z_score_mean_directed    <- NA_real_
      n_valid_perms_mean_directed    <- NA_integer_;  n_excluded_perms_mean_directed  <- NA_integer_
    }
    
    # Store results for ALL drugs in this group
    for (drug in drug_names) {
      
      results_method1[[drug]] <- data.frame(
        drug_name              = drug,
        n_targets_total        = length(drug_targets),
        n_targets_valid        = length(valid_targets),
        targets_in_network     = length(targets_in_network),
        proximity_score        = real_prox_min_undirected,
        proximity_p_value      = p_val_min_undirected,
        proximity_z_score      = z_score_min_undirected,
        n_valid_permutations   = n_valid_perms_min_undirected,
        n_excluded_permutations = n_excluded_perms_min_undirected,
        mean_fake_genes_excluded = mean_fake_genes_excluded_val,
        stringsAsFactors = FALSE
      )
      
      results_method2[[drug]] <- data.frame(
        drug_name              = drug,
        n_targets_total        = length(drug_targets),
        n_targets_valid        = length(valid_targets),
        targets_in_network     = length(targets_in_network),
        proximity_score        = real_prox_min_directed,
        proximity_p_value      = p_val_min_directed,
        proximity_z_score      = z_score_min_directed,
        n_valid_permutations   = n_valid_perms_min_directed,
        n_excluded_permutations = n_excluded_perms_min_directed,
        mean_fake_genes_excluded = mean_fake_genes_excluded_val,
        stringsAsFactors = FALSE
      )
      
      results_method3[[drug]] <- data.frame(
        drug_name              = drug,
        n_targets_total        = length(drug_targets),
        n_targets_valid        = length(valid_targets),
        targets_in_network     = length(targets_in_network),
        n_reachable_targets    = n_reachable_undirected,
        frac_reachable         = frac_reachable_undirected,
        proximity_score        = real_prox_mean_undirected,
        proximity_p_value      = p_val_mean_undirected,
        proximity_z_score      = z_score_mean_undirected,
        n_valid_permutations   = n_valid_perms_mean_undirected,
        n_excluded_permutations = n_excluded_perms_mean_undirected,
        mean_fake_genes_excluded = mean_fake_genes_excluded_val,
        stringsAsFactors = FALSE
      )
      
      results_method4[[drug]] <- data.frame(
        drug_name              = drug,
        n_targets_total        = length(drug_targets),
        n_targets_valid        = length(valid_targets),
        targets_in_network     = length(targets_in_network),
        n_reachable_targets    = n_reachable_directed,
        frac_reachable         = frac_reachable_directed,
        proximity_score        = real_prox_mean_directed,
        proximity_p_value      = p_val_mean_directed,
        proximity_z_score      = z_score_mean_directed,
        n_valid_permutations   = n_valid_perms_mean_directed,
        n_excluded_permutations = n_excluded_perms_mean_directed,
        mean_fake_genes_excluded = mean_fake_genes_excluded_val,
        stringsAsFactors = FALSE
      )
    }
  }
  
  # Combine results for each method
  results_df_method1 <- bind_rows(results_method1) %>%
    arrange(if (DO_PERMUTATION) proximity_z_score else proximity_score) %>%
    mutate(rank = row_number())
  
  results_df_method2 <- bind_rows(results_method2) %>%
    arrange(if (DO_PERMUTATION) proximity_z_score else proximity_score) %>%
    mutate(rank = row_number())
  
  results_df_method3 <- bind_rows(results_method3) %>%
    arrange(if (DO_PERMUTATION) proximity_z_score else proximity_score) %>%
    mutate(rank = row_number())
  
  results_df_method4 <- bind_rows(results_method4) %>%
    arrange(if (DO_PERMUTATION) proximity_z_score else proximity_score) %>%
    mutate(rank = row_number())
  
  return(list(
    method1_min_undirected   = results_df_method1,
    method2_min_directed = results_df_method2,
    method3_mean_undirected  = results_df_method3,
    method4_mean_directed = results_df_method4,
    dmax_undirected = Dmax_undirected,
    dmax_directed   = Dmax_directed
  ))
}


#################
# 7. Run Analysis
#################
# Analyze module 1 and 2
results_module1 <- analyze_module_all_methods(1)
results_module2 <- analyze_module_all_methods(2)


###########
# 8. Output
###########
all_results  <- list(module_l0_m3 = results_module1, module_l0_m1 = results_module2)
data_dir <- file.path(dir, "4. validation/data")
rds_filename <- paste0("proximity_all_methods_results_2d_bin_pool_", OUTPUT_SUFFIX, ".rds")
saveRDS(all_results, file.path(data_dir, rds_filename))
