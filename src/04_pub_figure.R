source("02_Analyze_TCGA_CESC.R")
source("03_Analyze_TCGA_HNSC.R")

# assuming the following R objects exist:
#cesc_setx_pub hnsc_setx_pub
#cesc_zpr1_pub hnsc_zpr1_pub

library(ggplot2)
library(patchwork)
library(cowplot)
library(ragg)

# Strip per-panel axis titles (keep ticks)
p11 <- cesc_setx_pub + labs(x = NULL, y = NULL)
p12 <- hnsc_setx_pub + labs(x = NULL, y = NULL)
p21 <- cesc_zpr1_pub + labs(x = NULL, y = NULL)
p22 <- hnsc_zpr1_pub + labs(x = NULL, y = NULL)

# 2×2 grid; tags only on the four panels
grid_2x2 <- (p11 | p12) / (p21 | p22) +
  plot_annotation(
    tag_levels = "A", tag_suffix = ")",
    theme = theme(plot.margin = margin(20, 20, 40, 40)) # room for overlaid labels
  )

# Overlay headers + row-specific y labels + shared x label
full_plot <- ggdraw(grid_2x2) +
  draw_label("Cervical", x = 0.25, y = 1,   vjust = 1.4, fontface = "bold") +
  draw_label("Head & Neck", x = 0.75, y = 1,   vjust = 1.4, fontface = "bold") +
  draw_label("SETX Expression\nlog(TPM+1)", x = 0.04, y = 0.75, angle = 90, vjust = 0.5) +  # top row
  draw_label("ZPR1 Expression\nlog(TPM+1)", x = 0.04, y = 0.3, angle = 90, vjust = 0.5) +  # bottom row
  draw_label("HPV status",                    x = 0.50, y = 0.02, vjust = 0)

# Save as PNG
ggsave(
  filename = "../fig/TCGA_SETX_ZPR1_patchwork_shared_axes.png",
  plot     = full_plot,
  device   = ragg::agg_png,
  width    = 8.5,
  height   = 8.5,
  units    = "in",
  dpi      = 600
)


# Or if you want more detail (all attached packages and versions)
capture.output(devtools::session_info(), file = "sessionInfo.txt")


