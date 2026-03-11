#!/bin/bash
# Usage: bash setup_environment.sh

set -euo pipefail

# Base directory
BASE_DIR="path/to/AD_Drug_Repurposing"

# 1. pyscenic
cd "$BASE_DIR/1-1. pyscenic"
apptainer build aertslab-pyscenic-0.12.1-1.9.1.sif docker://aertslab/pyscenic_scanpy:0.12.1_1.9.1

# 2. Infomap
bash "$BASE_DIR/00. environment/setup_infomap.sh"

# 3. pyrwr
bash "$BASE_DIR/00. environment/setup_pyrwr.sh"
