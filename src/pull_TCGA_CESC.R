#!/usr/bin/env Rscript

# pull_TCGA_CESC.R
# Purpose: Download TCGA-CESC RNA-seq counts and save to out_dir as RDS/CSV.
# Requires: TCGAbiolinks, SummarizedExperiment, readxl, tidyverse

suppressPackageStartupMessages({
  library(tidyverse)
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(readxl)
})

# Config ------------------------------------------------------------------
gdc_cache <- "/N/scratch/stevbroo/GDC" # these are huge. sorry for the hard coded file path

out_dir <- "../data"                     # where to save outputs
hpv_excel <- file.path(out_dir, "../reference/Table S1_HPV Annotation of TCGA CESC Samples.xlsx")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(gdc_cache, showWarnings = FALSE, recursive = TRUE)

set.seed(123)

# HPV annotations ---------------------------------------------------------

if (!file.exists(hpv_excel)) {
  stop("HPV annotation Excel not found at: ", hpv_excel)
}

hpv_cesc <- read_excel(hpv_excel, skip = 1) |>
  # normalize column names
  janitor::clean_names() |>
  dplyr::rename(Sample = sample, HPV_Type = hpv_type)

high_risk <- c("HPV16","HPV18","HPV31","HPV33","HPV35","HPV39",
               "HPV45","HPV51","HPV52","HPV56","HPV58","HPV59")

hpv_cesc <- hpv_cesc |>
  filter(HPV_Type %in% c(high_risk, "Negative")) |>
  mutate(high_risk_hpv_status = if_else(HPV_Type != "Negative", 1L, 0L))

# The “Sample” column should contain TCGA barcodes like TCGA-XX-XXXX.
# We pass these to GDC
cesc_cases <- unique(hpv_cesc$Sample)

# Download TCGA CESC ------------------------------------------------------
message("Building GDC query for TCGA-CESC HTSeq - Counts...")
query <- GDCquery(
  project        = "TCGA-CESC",
  data.category  = "Transcriptome Profiling",
  data.type      = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  barcode        = cesc_cases
)

message("Downloading files to cache: ", gdc_cache)
GDCdownload(query, directory = gdc_cache, files.per.chunk = 6)

message("Preparing SummarizedExperiment...")
se <- GDCprepare(query, directory = gdc_cache)


# Attach HPV status -------------------------------------------------------
# Extract the common prefix from SummarizedExperiment barcodes
experiment_barcodes <- rownames(colData(se))
truncated_barcodes <- sapply(strsplit(experiment_barcodes, "-"), function(x) paste(x[1:3], collapse = "-"))
sum(duplicated(truncated_barcodes)) # 5 duplicated barcodes

# Match clinical barcodes with experiment barcodes
match_idx <- match(truncated_barcodes, hpv_cesc$Sample)

# Create a column in colData to store HPV status with NA for unmatched samples
colData(se)$hpv_status <- ifelse(is.na(match_idx), NA, hpv_cesc$high_risk_hpv_status[match_idx])


# Save as .rds ------------------------------------------------------------
saveRDS(se, file="../data/TCGA_CESC_tpm_unstrand.rds")