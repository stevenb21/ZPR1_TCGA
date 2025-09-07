# Setup & Data Loading -------------------------------------------------------------------
library(tidyverse)
library(TCGAbiolinks)
library(SummarizedExperiment)
library(biomaRt)
library(readxl)
set.seed(123)

# Cervical cancer tissue expression data annotated w/ HPV status
cesc <- readRDS("../data/TCGA_CESC_tpm_unstrand.rds")

#table(cesc$hpv_status)

# Genes of interest -------------------------------------------------------

## SETX --------------------------------------------------------------------
#Ensembl IDs
SETX <- "ENSG00000107290"

SETX_row <- grep(paste0("^", SETX, "\\."), rownames(cesc), value = TRUE)

# Check if a match was found
if (length(SETX_row) == 0) {
  stop("Gene ID not found in the dataset")
}


SETX_cesc_expression <- assay(cesc[SETX_row,], "tpm_unstrand")


## ZPR1 --------------------------------------------------------------------
ZPR1 <- "ENSG00000109917"

ZPR1_row <- grep(paste0("^", ZPR1, "\\."), rownames(cesc), value = TRUE)

# Check if a match was found
if (length(ZPR1_row) == 0) {
  stop("Gene ID not found in the dataset")
}

ZPR1_expression <- assay(cesc[ZPR1_row,], "tpm_unstrand")


# CESC DE Results ---------------------------------------------------------

## SETX --------------------------------------------------------------------

SETX_cesc_expression <- data.frame(barcode = colnames(SETX_cesc_expression), transcripts = as.numeric(SETX_cesc_expression))
SETX_cesc_expression$hpv_status <- colData(cesc)$hpv_status

# Perform a t-test
t_test_result <- t.test(SETX_cesc_expression$transcripts~ hpv_status, data = SETX_cesc_expression)
p_value <- t_test_result$p.value

cesc_setx_dot <- ggplot(SETX_cesc_expression,
                        aes(x = factor(hpv_status), y = transcripts, fill = factor(hpv_status))) +
  geom_dotplot(binwidth = 0.5, binaxis='y', stackdir='center') +
  stat_summary(fun = mean, geom = "crossbar", width = .35, linewidth = 0.1, color = "black") +
  theme_minimal() +
  labs(title = "", x = "", y = "SETX Expression\nTranscripts Per Million") +
  scale_fill_manual(values = c("blue", "red")) +
  scale_x_discrete(labels = c(paste0("HPV Negative \n n = ", sum(SETX_cesc_expression$hpv_status == 0)),
                              paste0("HPV Positive \n n = ", sum(SETX_cesc_expression$hpv_status == 1)))) +
  theme(legend.position = "none") +
  annotate("text", x = 1.5, y = 20, 
           label = paste0("p = ", signif(p_value, 3)))

ggsave(file="../fig/TCGA_cesc_setx_dot.png", plot = cesc_setx_dot)



## ZPR1 --------------------------------------------------------------------

ZPR1_expression <- data.frame(barcode = colnames(ZPR1_expression), transcripts = as.numeric(ZPR1_expression))
ZPR1_expression$hpv_status <- colData(cesc)$hpv_status

# Perform a t-test
t_test_result <- t.test(ZPR1_expression$transcripts~ hpv_status, data = ZPR1_expression)
p_value <- t_test_result$p.value


cesc_zpr1_dot <- ggplot(ZPR1_expression, aes(x = factor(hpv_status), y = transcripts, fill = factor(hpv_status))) +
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

ggsave(file="../fig/TCGA_cesc_zpr1_dot.png", cesc_zpr1_dot)
