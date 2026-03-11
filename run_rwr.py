# RWR-Based Drug Repurposing Scoring
# - Run directed and undirected RWR from drug and AD meta-nodes
# - Compute BC, JSD, Cosine similarity between drug and AD score vectors
# - Permutation testing using 2D degree-bin matched gene pools
# - Output: rwr_ranking, rwr_similarity_matrix, rwr_score_matrix, rwr_gene_bc_contributions




###########
# 0. setup
###########
import pandas as pd
import numpy as np
from pyrwr.rwr import RWR
from scipy.spatial.distance import jensenshannon
import tempfile
import os
import random
from collections import defaultdict
import hashlib
import json

# Base directory
dir <- "path/to/AD_Drug_Repurposing_project"


############
# 1. Setting
############
RWR_RESTART_PROB = 0.10
N_PERMUTATIONS = 1000
DO_PERMUTATION = True
RANDOM_SEED = 42
OUTPUT_SUFFIX = "c_010_perm_1000_seed_42"


##############
# 2. Load Data
##############
data_dir = f"{base_dir}/3. pyrwr/data"

edges_df = pd.read_csv(f"{data_dir}/mic_g_edges_all.csv")
modules_genes_df = pd.read_csv(f"{data_dir}/mic_g_cluster_enriched.csv")
ad_genes_df = pd.read_csv(f"{data_dir}/mic_g_ad_gene_yang.csv")
drug_targets_df = pd.read_csv(f"{data_dir}/mic_g_drugbank_data_filtered.csv")
nodes_df = pd.read_csv(f"{data_dir}/mic_g_nodes_all.csv")
pool_mapping_df = pd.read_csv(f"{data_dir}/target_gene_pool_mapping_2d_bins_pool_size_100.csv")


###################################
# 3. preprocess 2D-bin pool mapping
###################################
# Convert to dict: target_gene -> list of pool genes
pool_mapping = {}
for _, row in pool_mapping_df.iterrows():
    target_gene = row['target_gene']
    pool_genes = [g.strip() for g in row['pool_genes'].split(';') if g.strip()]
    pool_mapping[target_gene] = pool_genes


#####################
# 4. Helper functions
#####################
def split_clean(s):
    return [g.strip() for g in s.split(';') if g and g.strip()]

def bhattacharyya_coefficient(p, q):
    """
    BC(P,Q) = sum(sqrt(P_i * Q_i))
    Higher BC = more similar (range 0 to 1)
    """
    return np.sum(np.sqrt(p * q))

def cosine_similarity(p, q):
    """
    Cosine similarity = (p . q) / (||p||_2 * ||q||_2)
    Higher = more similar (range -1 to 1, but 0 to 1 for non-negative vectors)
    """
    dot = np.dot(p, q)
    norm_p = np.linalg.norm(p)
    norm_q = np.linalg.norm(q)
    if norm_p == 0 or norm_q == 0:
        return 0.0
    return dot / (norm_p * norm_q)

def jensen_shannon_distance(p, q):
    """
    Jensen-Shannon Distance = sqrt(JSD(P || Q))
    Lower = more similar (range 0 to 1)
    Uses scipy's jensenshannon which already returns the distance (sqrt of divergence).
    """
    return jensenshannon(p, q)

def compute_target_signature(targets):
    """Compute MD5 hash of sorted target list - matches R proximity script's approach."""
    sorted_targets = sorted(set(targets))
    return hashlib.md5(json.dumps(sorted_targets).encode()).hexdigest()

def sample_perm_targets_drug_noreplace(valid_targets, pool_mapping, max_attempts=100):
    """
    Sample one fake gene per target, without replacement across the drug.
    Process targets with smallest pool first (greedy algorithm).
    Restart if sampling fails (strict no-replacement).
    Matches the R proximity script's sampling strategy.
    """
    for attempt in range(max_attempts):
        used = set()
        perm_targets = {}
        failed = False

        # Order targets by pool size (smallest first)
        targets_sorted = sorted(valid_targets, key=lambda t: len(pool_mapping.get(t, [])))

        for t in targets_sorted:
            pool = pool_mapping.get(t, [])
            candidates = [g for g in pool if g not in used]
            if len(candidates) == 0:
                failed = True
                break
            pick = random.choice(candidates)
            perm_targets[t] = pick
            used.add(pick)

        if not failed:
            return list(perm_targets.values())

    print(f"  WARNING: Failed to sample without replacement after {max_attempts} attempts")
    return [None] * len(valid_targets)

def write_graph(edges, node_to_id):
    """Write edge list to a temp TSV file and return the file path."""
    with tempfile.NamedTemporaryFile(mode='w', suffix='.tsv', delete=False) as f:
        for source, target in edges:
            f.write(f"{node_to_id[source]}\t{node_to_id[target]}\n")
        return f.name


########################
# 5. Process each module
########################
random.seed(RANDOM_SEED)
np.random.seed(RANDOM_SEED)

# BUILD BASE NETWORK EDGES ONCE (OUTSIDE THE LOOP)
base_edges = []
for _, row in edges_df.iterrows():
    base_edges.append((row['source'], row['target']))

# Deduplicated base edges for undirected graphs
seen = set()
base_edges_undirected = []
for source, target in base_edges:
    key = frozenset({source, target})
    if key not in seen:
        seen.add(key)
        base_edges_undirected.append((source, target))

# Lock gene universe to original network genes (no META nodes)
base_genes = sorted(set(edges_df['source']).union(set(edges_df['target'])))
base_gene_set = set(base_genes)

# Collapse drugs by identical target sets
drug_data = drug_targets_df.groupby('drug_name')['target'].apply(lambda x: sorted(x.unique().tolist())).reset_index()
drug_data.columns = ['drug_name', 'targets']
drug_data['n_targets'] = drug_data['targets'].apply(len)
drug_data['target_signature'] = drug_data['targets'].apply(compute_target_signature)

# Group drugs with identical targets
drug_groups = drug_data.groupby('target_signature').agg(
    drug_names=('drug_name', list),
    n_drugs=('drug_name', 'count'),
    targets=('targets', 'first'),
    n_targets=('n_targets', 'first')
).reset_index()

N_GROUPS = len(drug_groups)

for module_idx in range(len(modules_genes_df)):
    selected_module = modules_genes_df.iloc[module_idx]
    module_name = selected_module['module']

    cluster_ad_genes = split_clean(selected_module['ad_gene_names']) if pd.notna(selected_module['ad_gene_names']) else []

    # Gene names are fixed to base network genes
    gene_names = base_genes

    # Initialize storage
    ad_vec_directed   = None
    ad_vec_undirected = None

    # Store results per unique target set, keyed by group index
    group_results = {}
    # Store real drug probability vectors for similarity matrix (directed)
    group_prob_vectors = {}
    group_raw_vectors  = {}

    #####################################
    # 5-1. Process each unique target set
    for group_idx in range(N_GROUPS):
        if (group_idx + 1) % 50 == 0:
            print(f"  Processing target set {group_idx + 1}/{N_GROUPS}")

        row = drug_groups.iloc[group_idx]
        drug_targets = row['targets']
        drug_names   = row['drug_names']
        group_sig    = row['target_signature']

        # Filter to targets that have pool mappings
        valid_targets = [t for t in drug_targets if t in pool_mapping]
        if len(valid_targets) == 0:
            continue

        # Use first drug name as representative for meta-node naming
        rep_drug = drug_names[0]

        # Pre-sample all permutation target sets (used for directed only)
        perm_target_sets = []
        if DO_PERMUTATION:
            for perm_idx in range(N_PERMUTATIONS):
                perm_targets = sample_perm_targets_drug_noreplace(valid_targets, pool_mapping)
                perm_targets = [t for t in perm_targets if t is not None]
                perm_target_sets.append(perm_targets)

        # =====================================================
        # BLOCK A: DIRECTED RWR (real drug + AD + permutations)
        # =====================================================

        edges_directed = base_edges.copy()

        # AD meta-node
        for gene in cluster_ad_genes:
            if gene:
                edges_directed.append(("META_AD", gene))

        # Real drug meta-node
        for target in valid_targets:
            edges_directed.append((f"META_{rep_drug}", target))

        # Permutation meta-nodes
        if DO_PERMUTATION:
            for perm_idx in range(N_PERMUTATIONS):
                perm_drug_name = f"PERM_{rep_drug}_{perm_idx}"
                for fake_target in perm_target_sets[perm_idx]:
                    edges_directed.append((f"META_{perm_drug_name}", fake_target))

        nodes_directed    = sorted(set([n for edge in edges_directed for n in edge]))
        node_to_id_d      = {node: i for i, node in enumerate(nodes_directed)}

        missing = [g for g in base_genes if g not in node_to_id_d]
        assert len(missing) == 0, f"Missing base genes in directed graph: {missing[:10]}"

        gene_indices_d   = [node_to_id_d[g] for g in base_genes]
        real_drug_id_d   = node_to_id_d[f"META_{rep_drug}"]
        ad_id_d          = node_to_id_d['META_AD']

        graph_file_d = write_graph(edges_directed, node_to_id_d)

        rwr_d = RWR()
        rwr_d.read_graph(graph_file_d, 'directed')
        os.unlink(graph_file_d)

        # Real drug - directed
        real_drug_scores_d = rwr_d.compute(real_drug_id_d, c=RWR_RESTART_PROB)
        real_drug_vec_d    = real_drug_scores_d[gene_indices_d]

        # AD - directed
        ad_scores_d    = rwr_d.compute(ad_id_d, c=RWR_RESTART_PROB)
        ad_vec_d       = ad_scores_d[gene_indices_d]
        if ad_vec_directed is None:
            ad_vec_directed = ad_vec_d

        # Permutations - directed
        perm_vecs_d = []
        if DO_PERMUTATION:
            for perm_idx in range(N_PERMUTATIONS):
                perm_drug_name = f"PERM_{rep_drug}_{perm_idx}"
                perm_drug_id   = node_to_id_d[f"META_{perm_drug_name}"]
                perm_scores    = rwr_d.compute(perm_drug_id, c=RWR_RESTART_PROB)
                perm_vecs_d.append(perm_scores[gene_indices_d])

        # =====================================================
        # BLOCK B: UNDIRECTED RWR (real drug and AD separately)
        # =====================================================

        # --- Undirected: AD only ---
        edges_un_ad = base_edges_undirected.copy()
        for gene in cluster_ad_genes:
            if gene:
                edges_un_ad.append(("META_AD", gene))

        nodes_un_ad   = sorted(set([n for edge in edges_un_ad for n in edge]))
        node_to_id_ua = {node: i for i, node in enumerate(nodes_un_ad)}

        missing = [g for g in base_genes if g not in node_to_id_ua]
        assert len(missing) == 0, f"Missing base genes in undirected AD graph: {missing[:10]}"

        gene_indices_ua = [node_to_id_ua[g] for g in base_genes]
        ad_id_ua        = node_to_id_ua['META_AD']

        graph_file_ua = write_graph(edges_un_ad, node_to_id_ua)

        rwr_ua = RWR()
        rwr_ua.read_graph(graph_file_ua, 'undirected')
        os.unlink(graph_file_ua)

        ad_scores_un    = rwr_ua.compute(ad_id_ua, c=RWR_RESTART_PROB)
        ad_vec_un       = ad_scores_un[gene_indices_ua]
        if ad_vec_undirected is None:
            ad_vec_undirected = ad_vec_un

        # --- Undirected: drug only ---
        edges_un_drug = base_edges_undirected.copy()
        for target in valid_targets:
            edges_un_drug.append((f"META_{rep_drug}", target))

        nodes_un_drug  = sorted(set([n for edge in edges_un_drug for n in edge]))
        node_to_id_ud  = {node: i for i, node in enumerate(nodes_un_drug)}

        missing = [g for g in base_genes if g not in node_to_id_ud]
        assert len(missing) == 0, f"Missing base genes in undirected drug graph: {missing[:10]}"

        gene_indices_ud  = [node_to_id_ud[g] for g in base_genes]
        real_drug_id_ud  = node_to_id_ud[f"META_{rep_drug}"]

        graph_file_ud = write_graph(edges_un_drug, node_to_id_ud)

        rwr_ud = RWR()
        rwr_ud.read_graph(graph_file_ud, 'undirected')
        os.unlink(graph_file_ud)

        real_drug_scores_un = rwr_ud.compute(real_drug_id_ud, c=RWR_RESTART_PROB)
        real_drug_vec_un    = real_drug_scores_un[gene_indices_ud]

        # Compute metrics - DIRECTED
        real_drug_prob_d = real_drug_vec_d / real_drug_vec_d.sum()
        ad_prob_d        = ad_vec_d / ad_vec_d.sum()

        real_bc     = bhattacharyya_coefficient(ad_prob_d, real_drug_prob_d)
        real_jsd    = jensen_shannon_distance(ad_prob_d, real_drug_prob_d)
        real_cosine = cosine_similarity(ad_prob_d, real_drug_prob_d)

        # Compute metrics - UNDIRECTED
        real_drug_prob_un = real_drug_vec_un / real_drug_vec_un.sum()
        ad_prob_un        = ad_vec_un / ad_vec_un.sum()

        real_bc_undirected = bhattacharyya_coefficient(ad_prob_un, real_drug_prob_un)

        # Permutation statistics - DIRECTED only
        if DO_PERMUTATION:
            perm_bcs     = []
            perm_jsds    = []
            perm_cosines = []

            for perm_idx in range(N_PERMUTATIONS):
                perm_prob = perm_vecs_d[perm_idx] / perm_vecs_d[perm_idx].sum()
                perm_bcs.append(bhattacharyya_coefficient(ad_prob_d, perm_prob))
                perm_jsds.append(jensen_shannon_distance(ad_prob_d, perm_prob))
                perm_cosines.append(cosine_similarity(ad_prob_d, perm_prob))

            perm_bcs     = np.array(perm_bcs)
            perm_jsds    = np.array(perm_jsds)
            perm_cosines = np.array(perm_cosines)

            # BC: higher = more similar -> count perms >= real
            bc_p_value = (1 + np.sum(perm_bcs >= real_bc)) / (N_PERMUTATIONS + 1)
            bc_z_score = (real_bc - np.mean(perm_bcs)) / np.std(perm_bcs) if np.std(perm_bcs) > 0 else np.nan

            # JSD: lower = more similar -> count perms <= real
            jsd_p_value = (1 + np.sum(perm_jsds <= real_jsd)) / (N_PERMUTATIONS + 1)
            jsd_z_score = (real_jsd - np.mean(perm_jsds)) / np.std(perm_jsds) if np.std(perm_jsds) > 0 else np.nan

            # Cosine: higher = more similar -> count perms >= real
            cosine_p_value = (1 + np.sum(perm_cosines >= real_cosine)) / (N_PERMUTATIONS + 1)
            cosine_z_score = (real_cosine - np.mean(perm_cosines)) / np.std(perm_cosines) if np.std(perm_cosines) > 0 else np.nan

        else:
            bc_p_value = bc_z_score = np.nan
            jsd_p_value = jsd_z_score = np.nan
            cosine_p_value = cosine_z_score = np.nan

        # Store results for this group
        group_results[group_idx] = {
            'drug_targets': drug_targets,
            'valid_targets': valid_targets,
            'n_targets': len(drug_targets),
            # Directed (with permutation stats)
            'real_bc': real_bc,
            'bc_p_value': bc_p_value,
            'bc_z_score': bc_z_score,
            'real_jsd': real_jsd,
            'jsd_p_value': jsd_p_value,
            'jsd_z_score': jsd_z_score,
            'real_cosine': real_cosine,
            'cosine_p_value': cosine_p_value,
            'cosine_z_score': cosine_z_score,
            # Undirected (real score only, no permutation stats)
            'real_bc_undirected': real_bc_undirected,
        }
        group_prob_vectors[group_idx] = real_drug_prob_d
        group_raw_vectors[group_idx]  = real_drug_vec_d

    ##################################
    # 5-2. Expand results to all drugs
    ranking_data = []

    for group_idx, res in group_results.items():
        row       = drug_groups.iloc[group_idx]
        drug_names = row['drug_names']

        for drug in drug_names:
            ranking_data.append({
                'drug': drug,
                'n_targets': res['n_targets'],
                # Directed
                'bc_vs_AD': res['real_bc'],
                'bc_p_value': res['bc_p_value'],
                'bc_z_score': res['bc_z_score'],
                'jsd_vs_AD': res['real_jsd'],
                'jsd_p_value': res['jsd_p_value'],
                'jsd_z_score': res['jsd_z_score'],
                'cosine_vs_AD': res['real_cosine'],
                'cosine_p_value': res['cosine_p_value'],
                'cosine_z_score': res['cosine_z_score'],
                # Undirected (no permutation stats)
                'bc_undirected_vs_AD': res['real_bc_undirected'],
            })

    ranking_df = pd.DataFrame(ranking_data)

    # Sort by BC (primary ranking, as before)
    ranking_df = ranking_df.sort_values('bc_vs_AD', ascending=False)

    #####################################################
    # 5-3. Compute similarity matrix (BC-based, directed)
    drugs_with_results = []
    drug_to_group_idx  = {}
    for group_idx, res in group_results.items():
        row = drug_groups.iloc[group_idx]
        for drug in row['drug_names']:
            drugs_with_results.append(drug)
            drug_to_group_idx[drug] = group_idx

    column_names = ['AD'] + drugs_with_results
    n_entities   = len(column_names)

    ad_drugs_prob_matrix = np.zeros((len(gene_names), n_entities))
    ad_drugs_raw_matrix  = np.zeros((len(gene_names), n_entities))

    ad_prob_global = ad_vec_directed / ad_vec_directed.sum()
    ad_drugs_prob_matrix[:, 0] = ad_prob_global
    ad_drugs_raw_matrix[:, 0]  = ad_vec_directed

    for col_idx, drug in enumerate(drugs_with_results):
        gidx     = drug_to_group_idx[drug]
        prob_vec = group_prob_vectors[gidx]
        raw_vec  = group_raw_vectors[gidx]
        ad_drugs_prob_matrix[:, col_idx + 1] = prob_vec
        ad_drugs_raw_matrix[:, col_idx + 1]  = raw_vec

    # Compute full similarity matrix (BC between all pairs)
    similarity_matrix = np.zeros((n_entities + 1, n_entities))

    for i in range(n_entities):
        for j in range(n_entities):
            if i == j:
                similarity_matrix[i + 1, j] = 1.0
            else:
                bc = bhattacharyya_coefficient(ad_drugs_prob_matrix[:, i], ad_drugs_prob_matrix[:, j])
                similarity_matrix[i + 1, j] = bc

    # First row = n_targets
    for j in range(n_entities):
        if j == 0:
            similarity_matrix[0, j] = len(cluster_ad_genes)
        else:
            drug_name = column_names[j]
            gidx      = drug_to_group_idx[drug_name]
            similarity_matrix[0, j] = group_results[gidx]['n_targets']

    ##################################
    # 5-4. Gene-level BC contributions
    gene_contributions_matrix = np.zeros((len(gene_names), len(drugs_with_results)))

    for drug_idx_inner, drug in enumerate(drugs_with_results):
        drug_prob = ad_drugs_prob_matrix[:, drug_idx_inner + 1]
        gene_contributions_matrix[:, drug_idx_inner] = np.sqrt(ad_prob_global * drug_prob)

    gene_contributions_df = pd.DataFrame(
        gene_contributions_matrix,
        columns=drugs_with_results
    )
    gene_contributions_df.insert(0, 'gene', gene_names)
    gene_contributions_df.insert(1, 'ad_gene',
                                  gene_contributions_df['gene'].isin(cluster_ad_genes).apply(
                                      lambda x: 'yes' if x else 'no'))

    #################
    # 5-5. Save files
    result_dir = f"{base_dir}/3. pyrwr/results"
    ranking_df.to_csv(f"{result_dir}/rwr_ranking_{module_name}_{OUTPUT_SUFFIX}.csv", index=False)

    row_labels    = ['n_targets', 'AD'] + drugs_with_results
    similarity_df = pd.DataFrame(similarity_matrix, index=row_labels, columns=column_names)
    similarity_df.to_csv(f"{result_dir}/rwr_similarity_matrix_{module_name}_{OUTPUT_SUFFIX}.csv")

    rwr_score_df = pd.DataFrame(ad_drugs_prob_matrix, columns=column_names)
    rwr_score_df.insert(0, 'gene', gene_names)
    rwr_score_df.to_csv(f"{result_dir}/rwr_score_matrix_{module_name}_{OUTPUT_SUFFIX}.csv", index=False)

    gene_contributions_df.to_csv(f"{result_dir}/rwr_gene_bc_contributions_{module_name}_{OUTPUT_SUFFIX}.csv", index=False)
