# Setup & Data Loading -------------------------------------------------------------------
library(tidyverse)
library(TCGAbiolinks)
library(SummarizedExperiment)
library(biomaRt)
set.seed(123)

# H&N cancer tissue expression data annotated w/ HPV status
hnsc <- readRDS("../data/HNSC_tpm_unstrand_with_hpv_patients.rds")

#table(hnsc$hpv_status)

# Genes of interest -------------------------------------------------------

## SETX --------------------------------------------------------------------
#Ensembl IDs
SETX <- "ENSG00000107290"

SETX_row <- grep(paste0("^", SETX, "\\."), rownames(hnsc), value = TRUE)

# Check if a match was found
if (length(SETX_row) == 0) {
  stop("Gene ID not found in the dataset")
}


SETX_hnsc_expression <- assay(hnsc[SETX_row,], "tpm_unstrand")


## ZPR1 --------------------------------------------------------------------
ZPR1 <- "ENSG00000109917"

ZPR1_row <- grep(paste0("^", ZPR1, "\\."), rownames(hnsc), value = TRUE)

# Check if a match was found
if (length(ZPR1_row) == 0) {
  stop("Gene ID not found in the dataset")
}

ZPR1_expression <- assay(hnsc[ZPR1_row,], "tpm_unstrand")


# hnsc DE Results ---------------------------------------------------------

## SETX --------------------------------------------------------------------

SETX_hnsc_expression <- data.frame(barcode = colnames(SETX_hnsc_expression), transcripts = as.numeric(SETX_hnsc_expression))
SETX_hnsc_expression$hpv_status <- colData(hnsc)$hpv_status

# Perform a t-test
t_test_result <- t.test(SETX_hnsc_expression$transcripts~ hpv_status, data = SETX_hnsc_expression)
p_value <- t_test_result$p.value

hnsc_setx_dot <- ggplot(SETX_hnsc_expression,
                        aes(x = factor(hpv_status), y = transcripts, fill = factor(hpv_status))) +
  geom_dotplot(binwidth = 0.5, binaxis='y', stackdir='center') +
  stat_summary(fun = mean, geom = "crossbar", width = .35, linewidth = 0.1, color = "black") +
  theme_minimal() +
  labs(title = "", x = "", y = "SETX Expression\nTranscripts Per Million") +
  scale_fill_manual(values = c("blue", "red")) +
  scale_x_discrete(labels = c(paste0("HPV Negative \n n = ", sum(SETX_hnsc_expression$hpv_status == 0)),
                              paste0("HPV Positive \n n = ", sum(SETX_hnsc_expression$hpv_status == 1)))) +
  theme(legend.position = "none") +
  annotate("text", x = 1.5, y = 20, 
           label = paste0("p = ", signif(p_value, 3)))

ggsave(file="../fig/TCGA_hnsc_setx_dot.png", plot = hnsc_setx_dot)



## ZPR1 --------------------------------------------------------------------

ZPR1_expression <- data.frame(barcode = colnames(ZPR1_expression), transcripts = as.numeric(ZPR1_expression))
ZPR1_expression$hpv_status <- colData(hnsc)$hpv_status

# Perform a t-test
t_test_result <- t.test(ZPR1_expression$transcripts~ hpv_status, data = ZPR1_expression)
p_value <- t_test_result$p.value


hnsc_zpr1_dot <- ggplot(ZPR1_expression, aes(x = factor(hpv_status), y = transcripts, fill = factor(hpv_status))) +
  geom_dotplot(binwidth = 0.5, binaxis='y', stackdir='center') +
  stat_summary(fun = mean, geom = "crossbar", width = .35, linewidth = 0.1, color = "black") +
  theme_minimal() +
  labs(title = "", x = "", y = "ZPR1 Expression\nTranscripts Per Million") +
  scale_fill_manual(values = c("blue", "red")) +
  scale_x_discrete(labels = c(paste0("HPV Negative \n n = ", sum(ZPR1_expression$hpv_status == 0)),
                              paste0("HPV Positive \n n = ", sum(ZPR1_expression$hpv_status == 1)))) +
  theme(legend.position = "none") +
  annotate("text", x = 1.5, y = 20, 
           label = paste0("p = ", signif(p_value, 3)))

ggsave(file="../fig/TCGA_hnsc_zpr1_dot.png", plot = hnsc_zpr1_dot)