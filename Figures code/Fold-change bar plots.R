rm(list = ls())

## =========================================================
## 1. Load required packages
## =========================================================
suppressPackageStartupMessages({
  library(ggpubr)
  library(ggprism)
  library(dplyr)
})

## =========================================================
## 2. Input data format (required)
## =========================================================
## The plotting data frame should contain:
##   Gene.Symbol : gene name
##   group       : experimental group (factor)
##   value       : fold change
##
## Statistical results should contain:
##   group1, group2, p.adj.signif, y.position, Gene.Symbol

## Example:
## plot_data <- data.frame(Gene.Symbol, group, value)
## stat_data <- data.frame(Gene.Symbol, group1, group2, p.adj.signif, y.position)

plot_data$group <- factor(
  plot_data$group,
  levels = c("Chow", "MCS", "MCD")
)

## =========================================================
## 3. Output directory
## =========================================================
out_dir <- "FC_barplots"
if (!dir.exists(out_dir)) dir.create(out_dir)

## =========================================================
## 4. Plotting
## =========================================================
for (gene in unique(plot_data$Gene.Symbol)) {
  
  df_plot <- filter(plot_data, Gene.Symbol == gene)
  df_stat <- filter(stat_data, Gene.Symbol == gene)
  
  p <- ggbarplot(
    df_plot,
    x = "group",
    y = "value",
    add = "mean_se",
    color = "group",
    palette = c("#CC79A7", "#0072B2", "#E69F00"),
    size = 1.5
  ) +
    geom_jitter(width = 0.2, size = 3, alpha = 0.6) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    stat_pvalue_manual(
      df_stat,
      label = "p.adj.signif",
      size = 6,
      bracket.size = 0.8
    ) +
    labs(
      title = gene,
      y = "Fold Change",
      x = NULL
    ) +
    theme_prism(base_size = 14) +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_text(face = "bold"),
      plot.title = element_text(hjust = 0.5),
      legend.position = "none"
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1)))
  
  ggsave(
    filename = file.path(out_dir, paste0(gene, ".png")),
    plot = p,
    width = 3,
    height = 4.5
  )
}
