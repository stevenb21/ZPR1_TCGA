# Setup & Data Loading -------------------------------------------------------------------
library(SummarizedExperiment)  # assay(), colData()
library(dplyr)                 # mutate(), count(), filter()
library(ggplot2)               # plotting
library(ggbeeswarm)            # geom_quasirandom()
library(ragg)                  # high-quality PNG device
set.seed(123)

# H&N cancer tissue expression data annotated w/ HPV status
hnsc <- readRDS("../data/HNSC_tpm_unstrand_with_hpv_patients.rds")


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

# log(x+1) transform
SETX_hnsc_expression <- log1p(SETX_hnsc_expression)

SETX_hnsc_expression <- data.frame(barcode = colnames(SETX_hnsc_expression), transcripts = as.numeric(SETX_hnsc_expression))
SETX_hnsc_expression$hpv_status <- colData(hnsc)$hpv_status

## ZPR1 --------------------------------------------------------------------
ZPR1 <- "ENSG00000109917"

ZPR1_row <- grep(paste0("^", ZPR1, "\\."), rownames(hnsc), value = TRUE)

# Check if a match was found
if (length(ZPR1_row) == 0) {
  stop("Gene ID not found in the dataset")
}

ZPR1_hnsc_expression <- assay(hnsc[ZPR1_row,], "tpm_unstrand")

# log(x+1) transform
ZPR1_hnsc_expression <- log1p(ZPR1_hnsc_expression)

ZPR1_hnsc_expression <- data.frame(barcode = colnames(ZPR1_hnsc_expression), transcripts = as.numeric(ZPR1_hnsc_expression))
ZPR1_hnsc_expression$hpv_status <- colData(hnsc)$hpv_status

# hnsc DE Results ---------------------------------------------------------

# Viz. --------------------------------------------------------------------

## SETX --------------------------------------------------------------------

SETX_hnsc_expression <- SETX_hnsc_expression %>%
  mutate(hpv_status = factor(hpv_status, levels = c(0,1),
                             labels = c("Negative","Positive")))

n_tbl  <- dplyr::count(SETX_hnsc_expression, hpv_status)
x_labs <- with(n_tbl, paste0(hpv_status, "\n n = ", n))

# Two-sided Welch t-test 
tt    <- t.test(transcripts ~ hpv_status, data = SETX_hnsc_expression)
p_lab <- paste0("t-test\np = ", formatC(tt$p.value, format = "g", digits = 3))

# Okabe–Ito palette
pal <- c("Negative" = "#0072B2", "Positive" = "#D55E00")

# 2) Plot ---------------------------------------------------------------
hnsc_setx_pub <- ggplot(SETX_hnsc_expression,
                        aes(x = hpv_status, y = transcripts,
                            fill = hpv_status, color = hpv_status)) +
  # distribution
  geom_violin(width = 0.9, alpha = 0.25, linewidth = 0.3, trim = FALSE) +
  # raw points (better than binned dots with unequal n)
  ggbeeswarm::geom_quasirandom(width = 0.18, size = 1.2, alpha = 0.7, stroke = 0) +
  stat_summary(fun = median, geom = "point",
               shape = 95, size = 8, color = "black") +
  scale_fill_manual(values = pal, guide = "none") +
  scale_color_manual(values = pal, guide = "none") +
  scale_x_discrete(labels = x_labs) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  labs(x = NULL, y = "SETX Expression\n log(TPM + 1)") +
  annotate("text", x = 1.5, y = Inf, vjust = 1.5, label = p_lab, size = 5) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 18) +
  theme(
    axis.text.x  = element_text(margin = margin(t = 6)),
    axis.title.y = element_text(margin = margin(r = 8)),
    plot.margin  = margin(5.5, 10, 5.5, 5.5)
  )

print(hnsc_setx_pub)



## ZPR1 --------------------------------------------------------------------

ZPR1_hnsc_expression <- ZPR1_hnsc_expression %>%
  mutate(hpv_status = factor(hpv_status, levels = c(0,1),
                             labels = c("Negative","Positive")))

n_tbl  <- dplyr::count(ZPR1_hnsc_expression, hpv_status)
x_labs <- with(n_tbl, paste0(hpv_status, "\n n = ", n))

# Two-sided Welch t-test 
tt    <- t.test(transcripts ~ hpv_status, data = ZPR1_hnsc_expression)
p_lab <- paste0("t-test\np = ", formatC(tt$p.value, format = "g", digits = 3))

# Okabe–Ito palette
pal <- c("Negative" = "#0072B2", "Positive" = "#D55E00")

# 2) Plot ---------------------------------------------------------------
hnsc_zpr1_pub <- ggplot(ZPR1_hnsc_expression,
                        aes(x = hpv_status, y = transcripts,
                            fill = hpv_status, color = hpv_status)) +
  # distribution
  geom_violin(width = 0.9, alpha = 0.25, linewidth = 0.3, trim = FALSE) +
  # raw points (better than binned dots with unequal n)
  ggbeeswarm::geom_quasirandom(width = 0.18, size = 1.2, alpha = 0.7, stroke = 0) +
  stat_summary(fun = median, geom = "point",
               shape = 95, size = 8, color = "black") +
  scale_fill_manual(values = pal, guide = "none") +
  scale_color_manual(values = pal, guide = "none") +
  scale_x_discrete(labels = x_labs) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  labs(x = NULL, y = "ZPR1 Expression\n log(TPM + 1)") +
  annotate("text", x = 1.5, y = Inf, vjust = 1.5, label = p_lab, size = 5) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 18) +
  theme(
    axis.text.x  = element_text(margin = margin(t = 6)),
    axis.title.y = element_text(margin = margin(r = 8)),
    plot.margin  = margin(5.5, 10, 5.5, 5.5)
  )

print(hnsc_zpr1_pub)

