#!/usr/bin/env Rscript

# pull_tcga_cesc.R
# Purpose: Download TCGA-CESC RNA-seq counts and save to out_dir as RDS/CSV.
# Requires: TCGAbiolinks, SummarizedExperiment, readxl, tidyverse

suppressPackageStartupMessages({
  library(tidyverse)
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(readxl)
})

# ----------------------------
# Config
# ----------------------------
out_dir <- "../data"                     # where to save outputs
gdc_cache <- file.path(out_dir, "gdc")   # where GDCdownload stores files
hpv_excel <- file.path(out_dir, "../reference/Table S1_HPV Annotation of TCGA CESC Samples.xlsx")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(gdc_cache, showWarnings = FALSE, recursive = TRUE)

set.seed(123)

# ----------------------------
# HPV annotation (high-risk vs negative)
# ----------------------------
if (!file.exists(hpv_excel)) {
  stop("HPV annotation Excel not found at: ", hpv_excel)
}

hpv_cesc <- read_excel(hpv_excel, skip = 1) |>
  # normalize column names
  janitor::clean_names() |>
  rename(Sample = sample, HPV_Type = hpv_type)

high_risk <- c("HPV16","HPV18","HPV31","HPV33","HPV35","HPV39",
               "HPV45","HPV51","HPV52","HPV56","HPV58","HPV59")

hpv_cesc <- hpv_cesc |>
  filter(HPV_Type %in% c(high_risk, "Negative")) |>
  mutate(high_risk_hpv_status = if_else(HPV_Type != "Negative", 1L, 0L))

# The “Sample” column should contain TCGA barcodes like TCGA-XX-XXXX.
# We pass these to GDC; they will match multiple sample aliquots if present.
cesc_cases <- unique(hpv_cesc$Sample)

# ----------------------------
# Query and download TCGA-CESC RNA-seq counts
# ----------------------------
# Harmonized GDC data; pick HTSeq Counts (most common) or STAR - Counts if your
# portal/project uses that workflow. This uses HTSeq - Counts for robustness.
message("Building GDC query for TCGA-CESC HTSeq - Counts...")
query <- GDCquery(
  project        = "TCGA-CESC",
  data.category  = "Transcriptome Profiling",
  data.type      = "Gene Expression Quantification",
  workflow.type  = "HTSeq - Counts",
  cases          = cesc_cases
)

message("Downloading files to cache: ", gdc_cache)
GDCdownload(query, directory = gdc_cache, files.per.chunk = 6)

message("Preparing SummarizedExperiment...")
se <- GDCprepare(query, directory = gdc_cache)

# ----------------------------
# Save objects
# ----------------------------
# Save the SE
se_rds <- file.path(out_dir, "TCGA-CESC_HTSeq-Counts_SE.rds")
saveRDS(se, se_rds)

# Extract assays that exist and save counts as CSV (gz)
assay_names <- assayNames(se)
message("Assays present: ", paste(assay_names, collapse = ", "))

# Prefer raw counts if present
counts_assay <- if ("HTSeq - Counts" %in% assay_names) {
  "HTSeq - Counts"
} else if ("unstranded" %in% assay_names) {
  "unstranded"     # fallback naming sometimes used
} else {
  assay_names[1]   # last resort
}

counts_mat <- as.matrix(assay(se, counts_assay))
counts_csv <- file.path(out_dir, "TCGA-CESC_counts.csv.gz")
readr::write_csv(as.data.frame(counts_mat) |>
                   rownames_to_column(var = "Ensembl_ID"),
                 file = counts_csv)

# Save colData as CSV
cd <- as.data.frame(colData(se))
cd_csv <- file.path(out_dir, "TCGA-CESC_colData.csv.gz")
readr::write_csv(cd, cd_csv)

# Save minimal mapping table for your HPV status merge later
hpv_csv <- file.path(out_dir, "TCGA-CESC_HPV_annotation_filtered.csv.gz")
readr::write_csv(hpv_cesc, hpv_csv)

# ----------------------------
# Message and exit
# ----------------------------
message("Done.")
message("Saved:")
message("  SE RDS:       ", se_rds)
message("  Counts CSV:   ", counts_csv)
message("  colData CSV:  ", cd_csv)
message("  HPV table:    ", hpv_csv)

