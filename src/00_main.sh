#!/bin/bash

# Script for running the entire project

module load r

Rscript 01_pull_data.R
Rscript 02_Analyze_Depmap.R