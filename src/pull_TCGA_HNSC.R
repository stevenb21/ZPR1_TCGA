#!/usr/bin/env Rscript
# pull_TCGA_HNSC.R: HPV mapping onto STAR counts (Primary Tumor only)

suppressPackageStartupMessages({
  library(tidyverse)
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(stringr)
})

set.seed(123)
data_dir <- "/N/scratch/stevbroo/GDC"

# ----------------------------
# 1) Clinical HPV calls
# ----------------------------
q_clin <- GDCquery(
  project = "TCGA-HNSC",
  data.format = "BCR XML",
  data.category = "Clinical"
)
GDCdownload(q_clin, directory = data_dir, method = "api")
clin_raw <- GDCprepare_clinic(q_clin, directory = data_dir, clinical.info = "patient")

clin <- clin_raw %>%
  transmute(
    patient = toupper(str_trim(bcr_patient_barcode)),
    p16 = toupper(str_trim(as.character(hpv_status_by_p16_testing))),
    ish = toupper(str_trim(as.character(hpv_status_by_ish_testing)))
  ) %>%
  # remove mixed opposite calls (Pos/Neg vs Neg/Pos)
  filter(!(p16 %in% c("POSITIVE","NEGATIVE") &
             ish %in% c("POSITIVE","NEGATIVE") & p16 != ish)) %>%
  # remove blanks/unknown when BOTH are not explicit Pos/Neg
  filter(!( !(p16 %in% c("POSITIVE","NEGATIVE")) &
              !(ish %in% c("POSITIVE","NEGATIVE")) )) %>%
  mutate(
    hpv_status = case_when(
      p16 == "POSITIVE" | ish == "POSITIVE" ~ 1L,
      p16 == "NEGATIVE" & ish == "NEGATIVE" ~ 0L,
      TRUE ~ NA_integer_
    )
  ) %>%
  filter(!is.na(hpv_status)) %>%
  distinct(patient, .keep_all = TRUE)

cat("Clinical counts (should be ~81/41):\n")
print(table(clin$hpv_status))

# ----------------------------
# 2) RNA: STAR - Counts (Primary Tumor) and robust ID mapping
# ----------------------------
q_rna <- GDCquery(
  project      = "TCGA-HNSC",
  data.category= "Transcriptome Profiling",
  data.type    = "Gene Expression Quantification",
  workflow.type= "STAR - Counts",
  sample.type  = "Primary Tumor"
)
GDCdownload(q_rna, directory = data_dir, files.per.chunk = 6)
se <- GDCprepare(q_rna, directory = data_dir)

# Derive patient IDs from column NAMES (most reliable)
patient_from_cols <- toupper(str_trim(substr(colnames(se), 1, 12)))

# Map HPV via vectorized match (guarantees 1:1 with columns)
hpv_vec <- clin$hpv_status[ match(patient_from_cols, clin$patient) ]

# Attach to SE
colData(se)$patient    <- patient_from_cols
colData(se)$hpv_status <- hpv_vec

# ----------------------------
# 3) Diagnostics
# ----------------------------
miss_in_clin <- setdiff(unique(patient_from_cols), clin$patient)
miss_in_rna  <- setdiff(clin$patient, unique(patient_from_cols))
message("Patients in RNA but not in clinical: ", length(miss_in_clin))
message("Patients in clinical but not in RNA: ", length(miss_in_rna))
if (length(miss_in_rna)) message(paste(miss_in_rna, collapse = ", "))

# Sample-level (may include >1 sample per patient)
se_samples <- se[, !is.na(colData(se)$hpv_status)]
cat("Sample-level counts (all mapped columns):\n")
print(table(colData(se_samples)$hpv_status))

# One column per patient (first occurrence) to compare to clinical counts
keep_one <- !duplicated(colData(se)$patient) & !is.na(colData(se)$hpv_status)
se_patients <- se[, keep_one]
cat("Per-patient counts (one sample each; should align with clinical ∩ RNA):\n")
print(table(colData(se_patients)$hpv_status))

# ----------------------------
# 4) Save outputs
# ----------------------------
dir.create("../data", showWarnings = FALSE, recursive = TRUE)
saveRDS(clin,         "../data/HNSC_clinical_hpv_calls.rds")
saveRDS(se_patients,  "../data/HNSC_tpm_unstrand_with_hpv_patients.rds")

# Mapping table for auditing
mapping <- tibble(
  column     = colnames(se),
  patient    = colData(se)$patient,
  hpv_status = colData(se)$hpv_status
)
write_csv(mapping, "../data/HNSC_sample_to_patient_hpv_mapping.csv")
