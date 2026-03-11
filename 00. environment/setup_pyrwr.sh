#!/bin/bash

# Create environment
conda create -n pyrwr python=3.9 -y

# Activate
conda activate pyrwr

git clone https://github.com/jinhongjung/pyrwr.git
cd pyrwr
pip install -r requirements.txt
python setup.py install

conda install jupyter ipykernel openpyxl -y
python -m ipykernel install --user --name pyrwr --display-name "pyrwr"
