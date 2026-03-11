# SCENIC
# - Run pyscenic



###########
# 1. Setup
###########
import os
import glob
import pickle
import pandas as pd
import numpy as np

from dask.diagnostics import ProgressBar

from arboreto.utils import load_tf_names
from arboreto.algo import grnboost2

from ctxcore.rnkdb import FeatherRankingDatabase as RankingDatabase
from pyscenic.utils import modules_from_adjacencies, load_motifs
from pyscenic.prune import prune2df, df2regulons
from pyscenic.aucell import aucell

import seaborn as sns


############
# 2. Setting
############
DATA_FOLDER="/data"
RESOURCES_FOLDER="/resources"
DATABASE_FOLDER = "/databases/"
DATABASES_GLOB = os.path.join(DATABASE_FOLDER, "hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather")
MOTIF_ANNOTATIONS_FNAME = os.path.join(RESOURCES_FOLDER, "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl")
MM_TFS_FNAME = os.path.join(RESOURCES_FOLDER, 'allTFs_hg38.txt')
SC_EXP_FNAME = os.path.join(RESOURCES_FOLDER, "mic_logcpm_expression_mathys_filtered_pc.csv")
REGULONS_FNAME = os.path.join(DATA_FOLDER, "regulons.pkl")
MOTIFS_FNAME = os.path.join(DATA_FOLDER, "motifs.csv")


#################
# 3. Run pyscenic
#################
# Load expression matrix
ex_matrix = pd.read_csv(SC_EXP_FNAME, sep='\t', header=0, index_col=0).T

# Load transcription factor names
tf_names = load_tf_names(MM_TFS_FNAME)

# Load ranking databases
db_fnames = glob.glob(DATABASES_GLOB)
def name(fname):
    return os.path.splitext(os.path.basename(fname))[0]
dbs = [RankingDatabase(fname=fname, name=name(fname)) for fname in db_fnames]

# Infer gene regulatory network using GRNBoost2
adjacencies = grnboost2(ex_matrix, tf_names=tf_names, seed=123, verbose=True)

# Convert adjacencies to modules
modules = list(modules_from_adjacencies(adjacencies, ex_matrix))

# Prune modules by motif enrichment to identify regulons (cis-regulatory enrichment)
with ProgressBar():
    df = prune2df(dbs, modules, MOTIF_ANNOTATIONS_FNAME)

# Convert enriched motif table to regulon
regulons = df2regulons(df)


###########
# 4. Output
###########
# Save the enriched motifs and the discovered regulons to disk.
df.to_csv(MOTIFS_FNAME)
with open(REGULONS_FNAME, "wb") as f:
    pickle.dump(regulons, f)

# Create long format: each row is a gene-regulon pair
gene_regulon_pairs = []
for regulon in regulons:
    for gene, weight in regulon.gene2weight.items():
        pair = {
            'regulon_name': regulon.name,
            'transcription_factor': regulon.transcription_factor,
            'target_gene': gene,
            'weight': weight,
            'regulon_score': regulon.score,
            'context': ', '.join(regulon.context)  # Join context items
        }
        gene_regulon_pairs.append(pair)

# Create DataFrame
gene_regulon_df_long = pd.DataFrame(gene_regulon_pairs)

# Output to CSV file
gene_regulon_df_long.to_csv('/data/gene_regulon_df_long.csv', index=False)
