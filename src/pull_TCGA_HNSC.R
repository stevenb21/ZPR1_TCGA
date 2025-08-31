library(tidyverse)
library(TCGAbiolinks)
library(SummarizedExperiment)
library(biomaRt)
set.seed(123)
data_dir <- "/N/scratch/stevbroo/GDC"

project <- 'TCGA-HNSC'


# HPV Status annotations --------------------------------------------------

# 1) Pull the clinical data
# 2) Remove tissues with uncertain and blank HPV status

# Query for clinical data
query <- GDCquery(
  project = "TCGA-HNSC",
  data.format = "BCR XML",
  data.category = "Clinical",
)

# Download data
GDCdownload(query, directory = data_dir, method = "api")


# here --------------------------------------------------------------------

# Prepare clinical data
clinical_data <- GDCprepare_clinic(query, directory = data_dir, clinical.info = "patient")

## Which indices contain mixed (pos / neg) values?
mixed_indices <- which(
  (clinical_data$hpv_status_by_p16_testing == "Positive" & clinical_data$hpv_status_by_ish_testing == "Negative") |
    (clinical_data$hpv_status_by_p16_testing == "Negative" & clinical_data$hpv_status_by_ish_testing == "Positive")
)

## remove those indices
clinical_data <- clinical_data[-mixed_indices,]

## Which indices is blank for both?
blank_indices <- which(
  (clinical_data$hpv_status_by_p16_testing != "Positive" & clinical_data$hpv_status_by_p16_testing != "Negative") &
    (clinical_data$hpv_status_by_ish_testing != "Positive" & clinical_data$hpv_status_by_ish_testing != "Negative")
)

## remove those indices
clinical_data <- clinical_data[-blank_indices,]

clinical_data$hpv_status <- ifelse(test = (clinical_data$hpv_status_by_ish_testing == "Positive" | clinical_data$hpv_status_by_p16_testing == "Positive"),
                                   yes = 1,
                                   no = 0)

table(clinical_data$hpv_status)



```{r}
#saveRDS(clinical_data, file = "../data/HNSC_clinical_data.rds") 
```



### Pull the transcript counts for those HPV status barcodes:

```{r, eval = FALSE}
# Query for mRNA expression data
query <- GDCquery(
  project = "TCGA-HNSC",  # Change to your project
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)

GDCdownload(query, directory = data_dir, files.per.chunk = 6)

expression_data <- GDCprepare(query,directory = data_dir)
expression_data
```



### Match HPV diagnosis with gene expression

```{r}
# Extract the common prefix from SummarizedExperiment barcodes
experiment_barcodes <- rownames(colData(expression_data))
truncated_barcodes <- sapply(strsplit(experiment_barcodes, "-"), function(x) paste(x[1:3], collapse = "-"))

hpv_metadata <- data.frame(Barcode = clinical_data$bcr_patient_barcode,
                           hpv_status = clinical_data$hpv_status)


# Match clinical barcodes with experiment barcodes
match_idx <- match(truncated_barcodes, hpv_metadata$Barcode)

match_idx

colData(expression_data)$hpv_status <- hpv_metadata$hpv_status[match_idx]
```


### Filter for gene.



### Cervical Project

```{r}
ZPR1 <- "ENSG00000109917"




matched_row <- grep(paste0("^", ZPR1, "\\."), rownames(expression_data), value = TRUE)

# Check if a match was found
if (length(matched_row) == 0) {
  stop("Gene ID not found in the dataset")
}




mRNA_expression <- assay(expression_data[matched_row,], "tpm_unstrand")


mRNA_expression <- data.frame(barcode = colnames(mRNA_expression), transcripts = as.numeric(mRNA_expression))
mRNA_expression$hpv_status <- colData(expression_data)$hpv_status

# Perform a t-test
t_test_result <- t.test(mRNA_expression$transcripts~ hpv_status, data = mRNA_expression)


p_value <- t_test_result$p.value


plot_b <- ggplot(mRNA_expression %>% drop_na(), aes(x = factor(hpv_status), y = transcripts, fill = factor(hpv_status))) +
  geom_dotplot(binwidth = 0.5, binaxis='y', stackdir='center') +
  stat_summary(fun = mean, geom = "crossbar", width = .75, size = 0.1, color = "black") +
  theme_minimal() +
  labs(title = "ZPR1 Expression in HNSC Patients", x = "", y = "Transcripts Per Million") +
  scale_fill_manual(values = c("blue", "red")) +
  scale_x_discrete(labels = c(paste0("HPV Negative \n n = ", sum(clinical_data$hpv_status == 0)),
                              paste0("HPV Positive \n n = ", sum(clinical_data$hpv_status == 1)))) +
  theme(legend.position = "none") +
  annotate("text", x = 1.5, y = 20, 
           label = paste0("p = ", signif(p_value, 3)))

plot_b
```


### Normal (n = 3) vs. Tumor tissue



```{r}
#Ensembl IDs
head(rownames(expression_data))
SETX <- "ENSG00000107290"



matched_row <- grep(paste0("^", SETX, "\\."), rownames(expression_data), value = TRUE)

# Check if a match was found
if (length(matched_row) == 0) {
  stop("Gene ID not found in the dataset")
}




mRNA_expression <- assay(expression_data[matched_row,], "tpm_unstrand")


mRNA_expression <- data.frame(barcode = colnames(mRNA_expression), transcripts = as.numeric(mRNA_expression))
mRNA_expression$hpv_status <- colData(expression_data)$hpv_status


tissue_metadata <- data.frame(tissue = colData(expression_data[matched_row,])$tissue_type)

mRNA_expression <- cbind(mRNA_expression, tissue_metadata)
# Perform a t-test
t_test_result <- t.test(mRNA_expression$transcripts~ hpv_status, data = mRNA_expression)


p_value <- t_test_result$p.value

plot_c <- ggplot(mRNA_expression %>% drop_na(), aes(x = factor(tissue), y = transcripts, fill = factor(tissue))) +
  geom_dotplot(binwidth = 0.5, binaxis='y', stackdir='center') +
  stat_summary(fun = mean, geom = "crossbar", width = .75, size = 0.1, color = "black") +
  theme_minimal() +
  labs(title = "SETX Expression in CESC Patients", x = "", y = "Transcripts Per Million") +
  scale_fill_manual(values = c("blue", "red")) +
  scale_x_discrete(labels = c(paste0("HPV Negative \n n = ", sum(clinical_data$hpv_status == 0)),
                              paste0("HPV Positive \n n = ", sum(clinical_data$hpv_status == 1)))) +
  theme(legend.position = "none") +
  annotate("text", x = 1.5, y = 20, 
           label = paste0("p = ", signif(p_value, 3)))

plot_c
```










