#!/bin/bash

# Create environment
conda create -n infomap python=3.9 -y

# Activate
conda activate infomap

conda install -c conda-forge python-igraph -y
pip install infomap gseapy statsmodels seaborn jupyter
pip install --no-deps gprofiler-official
pip install charset_normalizer

conda install jupyter ipykernel -y
python -m ipykernel install --user --name infomap --display-name "infomap"
