# Microglia Gene Regulatory Network - Infomap Clustering and AD Gene Enrichment
# - Build directed igraph network from edge/node lists
# - Run Infomap clustering (multi-level, directed flow)
# - Fisher's exact test for AD gene enrichment per module
# - Choose the first two clusters by p-value
# - Output: mic_g_cluster_enriched, mic_g_edges_all, mic_g_nodes_all, mic_g_ad_gene_yang, mic_g_drugbank_data_filtered



##########
# 0. setup
##########
import pandas as pd
import numpy as np
import igraph as ig
from infomap import Infomap
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
import os

# Base directory
dir <- "path/to/AD_Drug_Repurposing_project"


##############
# 1. Load data
##############
input_dir = f"{base_dir}/2. infomap/data"

mic_g_edges_all = pd.read_csv(f"{input_dir}/mic_g_edges_all.csv")
mic_g_nodes_all = pd.read_csv(f"{input_dir}/mic_g_nodes_all.csv")
mic_g_ad_gene_yang = pd.read_csv(f"{input_dir}/mic_g_ad_gene_yang.csv")
mic_g_drugbank_data_filtered = pd.read_csv(f"{input_dir}/mic_g_drugbank_data_filtered.csv")


###################
# 2. Create network
###################
# Use source and target
edge_df = mic_g_edges_all.iloc[:, :2].copy()
edge_df.columns = ['source', 'target']

# Change mic_g_nodes_all
all_genes = mic_g_nodes_all.iloc[:, 0].values

gene_to_id = {gene: i for i, gene in enumerate(all_genes)}
edge_df['source_id'] = edge_df['source'].map(gene_to_id)
edge_df['target_id'] = edge_df['target'].map(gene_to_id)

g = ig.Graph.DataFrame(edge_df[['source_id', 'target_id']], directed=True)
g.vs['name'] = all_genes.tolist() 


###########################
# 3. Run Infomap clustering
###########################
im = Infomap(two_level=False, flow_model="directed", to_nodes=True, seed=5959)

# Add edges
for edge in g.es:
    im.add_link(edge.source, edge.target)

# Run clustering
im.run(num_trials=25)


#################################
# 4. Aggragate cluster infomation
#################################
id_to_gene = {i: gene for gene, i in gene_to_id.items()}

def get_modules_all_levels():
    modules_by_level = {}
    
    for node in im.tree:
        if node.is_leaf:
            path = node.path
            gene_name = id_to_gene[node.node_id]
            
            # For leaf nodes, the last element is just node numbering, not a module
            # So we only consider path[:-1] for module membership
            module_path_length = len(path) - 1
            
            # For each level, use the path PREFIX as the module ID
            for level in range(module_path_length):
                if level not in modules_by_level:
                    modules_by_level[level] = {}
                
                # Use tuple of path up to this level as the key
                module_path = path[:level+1]
                
                if module_path not in modules_by_level[level]:
                    modules_by_level[level][module_path] = []
                modules_by_level[level][module_path].append(gene_name)
    
    return modules_by_level

# Get all modules
all_modules = get_modules_all_levels()

# Store all modules with correct names
all_module_data = {}
for level in sorted(all_modules.keys()):
    for module_path in sorted(all_modules[level].keys()):
        genes = all_modules[level][module_path]
        # Create proper module name using the path tuple
        path_str = ':'.join(map(str, module_path))
        module_name = f"level{level}_module{path_str}"
        all_module_data[module_name] = genes


#########################
# 5. Analyze each cluster
#########################
# Get AD genes union
ad_genes_all = set(mic_g_ad_gene_yang.iloc[:, 0].tolist())

# Analyze each module
results = []
for module_name, genes in all_module_data.items():
    # Filter out genes with "_" (complex names)
    clean_genes = [g for g in genes if '_' not in g]
    
    if len(clean_genes) == 0:
        continue
    
    # Find AD genes in this module
    ad_genes_in_module = [g for g in clean_genes if g in ad_genes_all]
    ad_in_module = len(ad_genes_in_module)
    
    # Fisher's exact test
    total_clean_genes = len([g for g in id_to_gene.values() if '_' not in g])
    total_ad_genes = len([g for g in ad_genes_all if '_' not in g])
    
    # 2x2 contingency table
    a = ad_in_module                           # AD genes in module
    b = len(clean_genes) - ad_in_module        # non-AD genes in module  
    c = total_ad_genes - ad_in_module          # AD genes not in module
    d = total_clean_genes - total_ad_genes - b # non-AD genes not in module
    
    # Apply filters: at least 1 AD gene AND at least 15 clean genes in the module
    if a >= 1 and len(clean_genes) >= 15:
        # Fisher exact test
        _, p_value = fisher_exact([[a, b], [c, d]], alternative='greater')
        
        # Compute Enrichment Factor 
        expected_prop = (a + c) / (a + b + c + d)
        observed_prop = a / (a + b)
        enrichment_factor = observed_prop / expected_prop if expected_prop > 0 else float('nan')

        # Parse module name
        parts = module_name.split('_module')
        level_num = int(parts[0].replace('level', ''))
        module_path_str = parts[1]

        results.append({
            'module': module_name,
            'level': level_num,
            'module_path': module_path_str,
            'original_size': len(genes),
            'clean_size': len(clean_genes),
            'ad_genes': ad_in_module,
            'ad_proportion': ad_in_module / len(clean_genes),
            'p_value': p_value,
            'enrichment_factor': enrichment_factor,  # <-- added
            'ad_gene_names': ';'.join(sorted(ad_genes_in_module)),
            'cluster_gene_names': ';'.join(sorted(genes))
        })

# Convert to DataFrame and add BH correction
df_results = pd.DataFrame(results)
if len(df_results) > 0:
    # BH
    _, df_results['bh_p_value'], _, _ = multipletests(df_results['p_value'], method='fdr_bh')
    
    # Sort by p-value
    df_results = df_results.sort_values('p_value')
else:
    print("No modules found with AD gene enrichment")


###########
# 6. Output
###########
# Save full results and top 2 enriched modules
output_dir = f"{base_dir}/3. pyrwr/data"
result_dir = f"{base_dir}/2. infomap/results"
df_results.to_csv(f"{result_dir}/infomap_result.csv", index=False)

mic_g_cluster_enriched = df_results.iloc[[0, 1]]
mic_g_cluster_enriched.to_csv(f"{output_dir}/mic_g_cluster_enriched.csv", index=False)
mic_g_edges_all.to_csv(f"{output_dir}/mic_g_edges_all.csv", index=False)
mic_g_nodes_all.to_csv(f"{output_dir}/mic_g_nodes_all.csv", index=False)
mic_g_ad_gene_yang.to_csv(f"{output_dir}/mic_g_ad_gene_yang.csv", index=False)
mic_g_drugbank_data_filtered.to_csv(f"{output_dir}/mic_g_drugbank_data_filtered.csv", index=False)
