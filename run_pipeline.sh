#!/bin/bash
# Usage: bash run_pipeline.sh

set -euo pipefail

# Base directory
BASE_DIR="path/to/AD_Drug_Repurposing"

cd "$BASE_DIR"

# 0. Preprocessing
Rscript preprocess_data.R

# 1-1. pySCENIC
apptainer exec \
  -B "$BASE_DIR/1-1. pyscenic/databases:/databases" \
  -B "$BASE_DIR/1-1. pyscenic/resources:/resources" \
  -B "$BASE_DIR/1-1. pyscenic/data:/data" \
  -B "$BASE_DIR:/work" \
  "$BASE_DIR/1-1. pyscenic/aertslab-pyscenic-0.12.1-1.9.1.sif" \
  python3 /work/run_pyscenic.py

# 1-2. Graph construction
Rscript create_graph.R

# 2. Infomap
conda run -n infomap python3 run_infomap.py

# 3. pyRWR
conda run -n pyrwr python3 create_pool.py
conda run -n pyrwr python3 run_rwr.py

# 4. Analyze results and create figures
Rscript analyze_results.R

# 5. Shortest path-based methods
Rscript run_base_methods.R

# 6. Validation
Rscript validate_all_methods.R
