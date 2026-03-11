# Generate Gene Pool Mapping (2D Binning with Collapsed Bins)
# - Calculate in/out degree for all network nodes
# - Assign nodes to 2D degree bins (quantile-based, duplicate-collapsed)
# - For each drug target, find matched non-target pool by expanding Manhattan radius
# - Output: target_gene_pool_mapping csv, node_bins csv, bin_edges csv



##########
# 0. Setup
##########
import pandas as pd
import numpy as np
from collections import defaultdict

# Base directory
base_dir = "/work/users/e/u/eunchong/AD_Drug_Repurposing/final_13Feb2026"


#############
# 1. Settings
#############
MIN_POOL_SIZE = 100
MAX_MERGE_RADIUS = 4
OUTPUT_SUFFIX = f"pool_size_{MIN_POOL_SIZE}"


##############
# 2. Load Data
data_dir = f"{base_dir}/3. pyrwr/data"

edges_df = pd.read_csv(f"{data_dir}/mic_g_edges_all.csv")
drug_targets_df = pd.read_csv(f"{data_dir}/mic_g_drugbank_data_filtered.csv")


#######################################
# 3. Calculate in-degree and out-degree
in_degree = defaultdict(int)
out_degree = defaultdict(int)

for _, row in edges_df.iterrows():
    source = row['source']
    target = row['target']
    
    out_degree[source] += 1
    in_degree[target] += 1

# Get all unique nodes
all_nodes = set(in_degree.keys()) | set(out_degree.keys())

node_degrees = {}
for node in all_nodes:
    node_degrees[node] = {
        'in_degree': in_degree[node],
        'out_degree': out_degree[node]
    }

# Separate drug targets vs non-targets
drug_targets_set = set(drug_targets_df['target'].unique())
# Targets should be proteins/genes only (exclude complexes)
targets_in_network = [node for node in all_nodes if (node in drug_targets_set) and ('_' not in node)]
# Pool candidates should also be proteins/genes only (exclude complexes)
non_targets_in_network = [node for node in all_nodes if (node not in drug_targets_set) and ('_' not in node)]


##################################################
# 4. Create IN-DEGREE bins with duplicate collapse
##################################################
all_in_degrees = [node_degrees[n]['in_degree'] for n in all_nodes]
in_zeros = sum(1 for d in all_in_degrees if d == 0)
in_positive = [d for d in all_in_degrees if d > 0]

# Bin 0: in-degree = 0
# Bins 1+: quantiles of positive in-degrees, collapsed for duplicates
in_bin_edges = [0]
if len(in_positive) > 0:
    in_quantiles = np.percentile(in_positive, np.linspace(0, 100, 10))
    # Remove duplicates while preserving order
    seen = {0}  # Already have 0
    for edge in in_quantiles[1:]:  # Skip first quantile (0%)
        if edge not in seen:
            in_bin_edges.append(edge)
            seen.add(edge)


###################################################
# 5. Create OUT-DEGREE bins with duplicate collapse
###################################################
all_out_degrees = [node_degrees[n]['out_degree'] for n in all_nodes]
out_zeros = sum(1 for d in all_out_degrees if d == 0)
out_positive = [d for d in all_out_degrees if d > 0]

# Bin 0: out-degree = 0
# Bins 1+: quantiles of positive out-degrees, collapsed for duplicates
out_bin_edges = [0]
if len(out_positive) > 0:
    out_quantiles = np.percentile(out_positive, np.linspace(0, 100, 10))
    # Remove duplicates while preserving order
    seen = {0}  # Already have 0
    for edge in out_quantiles[1:]:  # Skip first quantile (0%)
        if edge not in seen:
            out_bin_edges.append(edge)
            seen.add(edge)


############################
# 6. Assign nodes to 2D bins
############################
def assign_bin(degree, bin_edges):
    """Assign a degree to a bin based on bin edges"""
    if degree == 0:
        return 0
    for i in range(1, len(bin_edges)):
        if degree <= bin_edges[i]:
            return i
    return len(bin_edges) - 1

node_bins = {}
for node in all_nodes:
    in_deg = node_degrees[node]['in_degree']
    out_deg = node_degrees[node]['out_degree']
    
    in_bin = assign_bin(in_deg, in_bin_edges)
    out_bin = assign_bin(out_deg, out_bin_edges)
    
    node_bins[node] = (in_bin, out_bin)

# Group non-target nodes by bin
bin_to_non_targets = defaultdict(list)
for node in non_targets_in_network:
    bin_to_non_targets[node_bins[node]].append(node)

# Get max bin indices for radius expansion
max_in_bin = len(in_bin_edges) - 1
max_out_bin = len(out_bin_edges) - 1


####################################
# 7. Helper function for bin merging
####################################
def get_bins_at_radius(center_bin, radius, max_in_bin, max_out_bin):
    """
    Get all bins within Manhattan distance <= radius from center_bin.
    
    Args:
        center_bin: (in_bin, out_bin) tuple
        radius: Manhattan distance threshold
        max_in_bin: maximum in_bin index
        max_out_bin: maximum out_bin index
    
    Returns:
        list of (in_bin, out_bin) tuples
    """
    in_center, out_center = center_bin
    bins_at_radius = []
    
    for in_bin in range(max(0, in_center - radius), min(max_in_bin + 1, in_center + radius + 1)):
        for out_bin in range(max(0, out_center - radius), min(max_out_bin + 1, out_center + radius + 1)):
            manhattan_dist = abs(in_bin - in_center) + abs(out_bin - out_center)
            if manhattan_dist <= radius:
                bins_at_radius.append((in_bin, out_bin))
    
    return bins_at_radius


def find_pool_for_target(target_bin, bin_to_non_targets, min_pool_size, max_radius, max_in_bin, max_out_bin):
    """
    Find non-target pool for a target gene by expanding bin radius.
    
    Args:
        target_bin: (in_bin, out_bin) for the target gene
        bin_to_non_targets: dict mapping bins to list of non-target genes
        min_pool_size: minimum acceptable pool size
        max_radius: maximum Manhattan radius to expand
        max_in_bin: maximum in_bin index
        max_out_bin: maximum out_bin index
    
    Returns:
        pool: list of non-target genes
        radius_used: radius at which sufficient pool was found
        bins_used: list of bins included in the pool
    """
    for radius in range(max_radius + 1):
        bins_at_radius = get_bins_at_radius(target_bin, radius, max_in_bin, max_out_bin)
        
        pool = []
        for bin_coord in bins_at_radius:
            if bin_coord in bin_to_non_targets:
                pool.extend(bin_to_non_targets[bin_coord])
        
        if len(pool) >= min_pool_size:
            return pool, radius, bins_at_radius
    
    # If we reach here, we didn't find enough genes even at max_radius
    # Return what we have
    bins_at_max = get_bins_at_radius(target_bin, max_radius, max_in_bin, max_out_bin)
    pool = []
    for bin_coord in bins_at_max:
        if bin_coord in bin_to_non_targets:
            pool.extend(bin_to_non_targets[bin_coord])
    
    return pool, max_radius, bins_at_max


###############################################
# 8. Generate pool mapping for all target genes
###############################################
all_target_genes = drug_targets_df['target'].unique()
targets_to_process = [t for t in all_target_genes if t in node_bins]

mapping_records = []
radius_distribution = defaultdict(int)

for idx, target in enumerate(targets_to_process):
    if (idx + 1) % 100 == 0:
        print(f"  Processing target {idx + 1}/{len(targets_to_process)}")
    
    target_bin = node_bins[target]
    
    # Find pool for this target
    pool, radius_used, bins_used = find_pool_for_target(
        target_bin, bin_to_non_targets, MIN_POOL_SIZE, MAX_MERGE_RADIUS,
        max_in_bin, max_out_bin
    )
    
    if len(pool) == 0:
        print(f"  Warning: No pool found for {target} in bin {target_bin}, skipping")
        continue
    
    # Sort pool for determinism and remove duplicates
    pool = sorted(set(pool))
    
    # Create pool_id from sorted bin coordinates
    bins_used_sorted = sorted(bins_used)
    pool_id = '_'.join([f'in{b[0]}_out{b[1]}' for b in bins_used_sorted])
    
    radius_distribution[radius_used] += 1
    
    # Create record for CSV
    record = {
        'target_gene': target,
        'in_degree': node_degrees[target]['in_degree'],
        'out_degree': node_degrees[target]['out_degree'],
        'in_bin': target_bin[0],
        'out_bin': target_bin[1],
        'pool_size': len(pool),
        'radius_used': radius_used,
        'num_bins_used': len(bins_used),
        'pool_id': pool_id,
        'pool_genes': ';'.join(pool)  # Store pool genes as semicolon-separated string
    }
    
    mapping_records.append(record)

mapping_df = pd.DataFrame(mapping_records)


############################
# 9. Save the mapping to CSV
############################
# Pooling data
mapping_df.to_csv(f"{data_dir}/target_gene_pool_mapping_2d_bins_{OUTPUT_SUFFIX}.csv", index=False)

# Node bins — needed for figure (2D heatmap)
result_dir = f"{base_dir}/3. pyrwr/results"

node_bins_df = pd.DataFrame([
    {'gene': node,
     'in_degree': node_degrees[node]['in_degree'],
     'out_degree': node_degrees[node]['out_degree'],
     'in_bin': node_bins[node][0],
     'out_bin': node_bins[node][1],
     'is_target': node in set(targets_in_network)}
    for node in all_nodes
])
node_bins_df.to_csv(f"{result_dir}/node_bins_{OUTPUT_SUFFIX}.csv", index=False)

# (3) Bin edges — needed for axis labels in figure
bin_edges_df = pd.DataFrame({
    'in_bin_edges': pd.Series(in_bin_edges),
    'out_bin_edges': pd.Series(out_bin_edges)
})
bin_edges_df.to_csv(f"{result_dir}/bin_edges_{OUTPUT_SUFFIX}.csv", index=False)


###############################
# 10. Print pooling information
###############################
# Report radius distribution
print("\n" + "="*80)
print("RADIUS DISTRIBUTION")
print("="*80)
print("Radius | Count | Percentage")
print("-" * 40)
for radius in sorted(radius_distribution.keys()):
    count = radius_distribution[radius]
    pct = 100 * count / len(mapping_records)
    print(f"  r={radius}  | {count:5d} | {pct:5.1f}%")

# Pool size statistics
pool_sizes = mapping_df['pool_size'].values
print("\n" + "="*80)
print("POOL SIZE STATISTICS")
print("="*80)
print(f"Min: {pool_sizes.min()}")
print(f"Max: {pool_sizes.max()}")
print(f"Mean: {pool_sizes.mean():.1f}")
print(f"Median: {np.median(pool_sizes):.1f}")
print(f"Targets with pool < {MIN_POOL_SIZE}: {sum(pool_sizes < MIN_POOL_SIZE)}")

# Report pool sharing
unique_pools = mapping_df['pool_id'].nunique()
print("\n" + "="*80)
print("POOL SHARING STATISTICS")
print("="*80)
print(f"Unique pools: {unique_pools}")
print(f"Total targets: {len(mapping_records)}")
print(f"Average targets per pool: {len(mapping_records)/unique_pools:.2f}")

# Saved CSV infomation
print(f"CSV shape: {mapping_df.shape}")
