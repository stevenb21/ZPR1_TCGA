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




# here ----------------------------------------------------




# Attach HPV status -------------------------------------------------------


# Extract the common prefix from SummarizedExperiment barcodes
experiment_barcodes <- rownames(colData(se))
truncated_barcodes <- sapply(strsplit(experiment_barcodes, "-"), function(x) paste(x[1:3], collapse = "-"))
sum(duplicated(truncated_barcodes)) # 5 duplicated barcodes

# Match clinical barcodes with experiment barcodes
match_idx <- match(truncated_barcodes, hpv_cesc$Sample)

# Create a column in colData to store HPV status with NA for unmatched samples
colData(se)$hpv_status <- ifelse(is.na(match_idx), NA, hpv_cesc$high_risk_hpv_status[match_idx])

```

```{r, eval = FALSE} 
### Make sure the above code works correctly:
# View the updated hpv_status column, with truncated barcodes:
x <- data.frame(cbind(rownames(colData(se)),
                      truncated_barcodes,
                      colData(se)$hpv_status))

x

y <- hpv_cesc[,c("Sample", "HPV Type")]
y

inner_join(x,y, by = c("truncated_barcodes" = "Sample"))



# ----------------------------
# Save objects
# ----------------------------
# Save the SE
se_rds <- file.path(out_dir, "TCGA-CESC_STAR-Counts_SE.rds")
saveRDS(se, se_rds)

# Extract assays that exist and save counts as CSV (gz)
assay_names <- assayNames(se)
message("Assays present: ", paste(assay_names, collapse = ", "))

counts_assay <- "STAR - Counts"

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

