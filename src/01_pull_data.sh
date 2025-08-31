#!/bin/bash 
# Usage: bash 01_pull_data.sh

# Idea: download the gene expression data from Depmap and TCGA.
module load r

out_dir="../data" 


## Depmap data
release="DepMap+Public+25Q2"
file="OmicsExpressionProteinCodingGenesTPMLogp1BatchCorrected.csv"
url="https://depmap.org/portal/data_page/?file=${file}&release=${release}&tab=allData"

curl -L "$url" -o "$out_dir/DepMap_${release}_${file}"

## TCGA data
Rscript pull_TCGA.R

# compute and store checksum records
md5sum "$out_dir/DepMap_${release}_${file}" > "$out_dir/DepMap_${release}_${file}.md5"
#md5sum "$out_dir/DepMap_${release}_${file}" > "$out_dir/DepMap_${release}_${file}.md5"
