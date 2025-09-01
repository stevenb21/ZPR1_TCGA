library(httr2)
library(readr)
library(dplyr)
library(stringr)
library(rlang)   # for .data and .env pronouns

depmap_list_files <- function() {
  req_perform(request("https://depmap.org/portal/api/download/files")) |>
    resp_body_string() |>
    readr::read_csv(show_col_types = FALSE)
}

# Exact, case-insensitive match on release and filename
depmap_resolve_file <- function(release, filename) {
  fl <- depmap_list_files()
  
  fl %>%
    filter(
      tolower(.data$release)  == tolower(.env$release),
      tolower(.data$filename) == tolower(.env$filename)
    ) %>%
    slice_head(n = 1)
}

depmap_download <- function(release, filename, out_dir = ".") {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  
  row <- depmap_resolve_file(release, filename)
  if (nrow(row) == 0) {
    stop(sprintf("No match for filename='%s' in release='%s'. Try depmap_list_files() to explore.",
                 filename, release))
  }
  
  dest <- file.path(
    out_dir,
    paste0(gsub("[^A-Za-z0-9]+", "_", row$release), "_", row$filename)
  )
  
  # Stream directly to disk (works on older httr2 too)
  req_perform(request(row$url), path = dest)
  
  dest
}

depmap_read <- function(release, filename, out_dir = "../data") {
  path <- depmap_download(release, filename, out_dir)
  if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) {
    readr::read_csv(path, show_col_types = FALSE)
  } else if (grepl("\\.tsv(\\.gz)?$|\\.txt(\\.gz)?$", path, ignore.case = TRUE)) {
    readr::read_tsv(path, show_col_types = FALSE)
  } else {
    readr::read_delim(path, delim = ",", show_col_types = FALSE)
  }
}

release  <- "DepMap Public 24Q4"
filename <- "OmicsExpressionProteinCodingGenesTPMLogp1BatchCorrected.csv"

rna   <- depmap_read(release, filename, out_dir = "../data")
model <- depmap_read(release, "Model.csv", out_dir = "../data")





# TCGA Data Download ------------------------------------------------------

source("pull_TCGA_CESC.R")
source("pull_TCGA_HNSC.R")