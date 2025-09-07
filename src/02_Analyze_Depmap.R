# Setup & Data Loading -------------------------------------------------------------------
library(tidyverse)
library(janitor)
library(ggpubr)

# Matrix of cells x genes. observations are gene expression
rna <- read.csv("../data/DepMap_Public_24Q4_OmicsExpressionProteinCodingGenesTPMLogp1BatchCorrected.csv") |> 
  dplyr::select(1, matches("ZPR1|SETX")) # first col is DepMap cell ID

rename_vec <- c(
  Cell_ID = "X",
  ZPR1    = "ZPR1..8882.",
  SETX    = "SETX..23064."
)

rna <- rna %>%
  dplyr::rename(!!!rename_vec)


# Annotate Cells w/ HPV status --------------------------------------------

# Filter Expression for cell lines of interest
model <- read.csv("../data/DepMap_Public_24Q4_Model.csv")
cell_lines <- read.csv(file = "../reference/HPV_lines.csv", row.names = NULL) |> 
  dplyr::select(ModelID, CellLineName, OncotreeLineage, hpv_status) |> 
  mutate(hpv_status = factor(hpv_status, levels = c(FALSE, TRUE),
       labels = c("Negative", "Positive")))



#Attach tissue and HPV status to the each cell line:
rna_annot <- inner_join(rna, cell_lines, by = c("Cell_ID" = "ModelID"))

saveRDS(head(rna_annot), file = "../fig/DepMap_head.rds")

# Save Sample Table -------------------------------------------------------


write.csv(table(rna_annot$OncotreeLineage, rna_annot$hpv_status),
          file = "../fig/DepMap_table.csv",
          row.names = TRUE)


# Differential Expression viz. -------------------------------------------------


## SETX ------------------------------------------------------------------

### SETX, cervical------------------------------------------------------------------

cervical_neg_count <- rna_annot |>
  filter(OncotreeLineage == "Cervix" & hpv_status == "Negative") |> 
  dplyr::count()

cervical_pos_count <- rna_annot |>
  filter(OncotreeLineage == "Cervix" & hpv_status == "Positive") |> 
  dplyr::count()

setx_box_cerv <- ggplot(data = rna_annot |> filter(OncotreeLineage == "Cervix"),
                        aes(x = hpv_status, y = SETX)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = .4) +
  labs(title = "", 
       y = "SETX Gene Expression\n(log(TPM+1))",
       x = "HPV Status") +
  scale_x_discrete(labels = c(paste0("Negative \n n = ", cervical_neg_count),
                              paste0("Positive \n n = ", cervical_pos_count))) +
  theme_bw() +
  stat_compare_means(method = "t.test",
                     label.x.npc = "center", label.y.npc = "bottom")

ggsave("../fig/Depmap_cervical_setx_boxplot.png", plot = setx_box_cerv)


### SETX, H&N ------------------------------------------------------------------

hn_neg_count <- rna_annot |>
  filter(OncotreeLineage == "Head and Neck" & hpv_status == "Negative") |> 
  dplyr::count()

hn_pos_count <- rna_annot |>
  filter(OncotreeLineage == "Head and Neck" & hpv_status == "Positive") |> 
  dplyr::count()

setx_box_hn <- ggplot(data = rna_annot |> filter(OncotreeLineage == "Head and Neck"),
                        aes(x = hpv_status, y = SETX)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = .4) +
  labs(title = "", 
       y = "SETX Gene Expression\n(log(TPM+1))",
       x = "HPV Status") +
  scale_x_discrete(labels = c(paste0("Negative \n n = ", hn_neg_count),
                              paste0("Positive \n n = ", hn_pos_count))) +
  theme_bw() +
  stat_compare_means(method = "t.test",
                     label.x.npc = "center", label.y.npc = "bottom")

ggsave("../fig/Depmap_HN_setx_boxplot.png", plot = setx_box_hn)

## ZPR1 ------------------------------------------------------------------

### ZPR1, cervical------------------------------------------------------------------

zpr1_box_cerv <- ggplot(data = rna_annot |> filter(OncotreeLineage == "Cervix"),
                        aes(x = hpv_status, y = ZPR1)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = .4) +
  labs(title = "", 
       y = "ZPR1 Gene Expression\n(log(TPM+1))",
       x = "HPV Status") +
  scale_x_discrete(labels = c(paste0("Negative \n n = ", cervical_neg_count),
                              paste0("Positive \n n = ", cervical_pos_count))) +
  theme_bw() +
  stat_compare_means(method = "t.test",
                     label.x.npc = "left", label.y.npc = "bottom")

print(zpr1_box_cerv)

ggsave("../fig/Depmap_cervical_zpr1_boxplot.png", plot = zpr1_box_cerv)


### ZPR1, H&N ------------------------------------------------------------------

zpr1_box_hn <- ggplot(data = rna_annot |> filter(OncotreeLineage == "Head and Neck"),
                        aes(x = hpv_status, y = ZPR1)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = .4) +
  labs(title = "", 
       y = "ZPR1 Gene Expression\n(log(TPM+1))",
       x = "HPV Status") +
  scale_x_discrete(labels = c(paste0("Negative \n n = ", hn_neg_count),
                              paste0("Positive \n n = ", hn_pos_count))) +
  theme_bw() +
  stat_compare_means(method = "t.test",
                     label.x.npc = "center", label.y.npc = "bottom")

ggsave("../fig/Depmap_HN_zpr1_boxplot.png", plot = zpr1_box_hn)